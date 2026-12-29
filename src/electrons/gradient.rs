//! How the energy changes as the nuclei move: the forces that relax a
//! molecule into its shape.
//!
//! Analytic, term by term: the nuclei's repulsion; kinetic energy and
//! attraction to the nuclei, both through the basis functions moving with
//! their atoms and through each nucleus's own pull (Hellmann-Feynman); the
//! overlap term (Pulay) that a moving basis brings, weighted by the
//! energy-weighted density; the density-fitted Coulomb energy through its
//! three- and two-centre integrals; and exchange-correlation through the
//! moving basis functions, the grid's points moving with their atoms, and
//! Becke's partition changing as the atoms move. `tests/electrons.rs` checks
//! each against finite differences of its own energy.

use super::basis::{Basis, Shell};
use super::functional::evaluate;
use super::integrals::{eri_derivative, eri_three_gradient_with, one_electron_gradient, pairs as pairs_of, pairs_ext, Pair, ThreeScratch};
use super::linalg::{product_nt, transpose, DensityFactor, Matrix};
use super::linear::xc::AtPoints;
use super::scf::{parallel_in_turn, parallel_interleaved, Batches, Problem, Solution};
use std::sync::{Arc, Mutex};

/// Makes the sums over a grid that a force takes, in *double* precision: what a
/// potential's matrix may not be made of in single (`linear::follow`) a force may not
/// either, being the small remainder of large terms. The core crate carries no GPU
/// code; `phys-gpu` implements this and a program that wants it installs it.
pub trait ForceEngine: Send + Sync {
    /// Ready for one grid: its batches, the functions they name (`basis`, a box's
    /// images among them) and how many the matrix has. `None` if it cannot take
    /// them, and the processor then does.
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointForces>>;
    fn name(&self) -> &str;

    /// Ready for one grid to be asked only for [`PointForces::density_alone`] and
    /// [`PointForces::moving_by_density`], which the electrostatics want, and for a matrix
    /// without a gradient; `None` where they are the processor's.
    fn prepare_alone(&self, _basis: &Basis, _batches: &Batches, _n: usize) -> Option<Box<dyn PointForces + Send>> {
        None
    }

    /// Ready for each of `ways`, with the densities' gradient or without: as
    /// `linear::follow::MatrixEngine::prepare_ways`.
    fn prepare_ways(&self, ways: &[&Basis], batches: &Batches, n: usize, gradient: bool) -> Option<Vec<Box<dyn PointForces>>> {
        ways.iter().map(|basis| if gradient { self.prepare(basis, batches, n) } else { self.prepare_alone(basis, batches, n).map(|on| on as Box<dyn PointForces>) }).collect()
    }

    /// Whether a solve's whole matrices are worth making here too. They are products of
    /// every function with every other, which a processor does at its best, where the
    /// forces and the densities are mostly exponentials.
    fn serves_solves(&self) -> bool {
        false
    }
}

/// What [`PointForces::moving`] gives: over the points for each function of the matrix,
/// or for all of a shell's under its first; and over the functions for each point.
pub type Moving = (Vec<[f64; 3]>, [Vec<f64>; 3]);

/// One grid's sums, made by an engine, for the density matrix `L L^T`, `l` a row of `r`
/// for each of its functions. Points are in the grid's order, `points` of them.
/// `None` where the engine cannot (too wide a factor).
pub trait PointForces: Send {
    /// The density and its gradient.
    fn density(&mut self, l: &[f64], r: usize, points: usize) -> Option<AtPoints>;

    /// The functions moving with their atoms against a potential's slopes `s`, by the
    /// density and by its gradient: `sum_f z_f d_k f + x_f d_k (w . grad f)` with
    /// `x = D phi` and `z = D (v phi + w . grad phi)`, `s = (v, w)`.
    fn moving(&mut self, l: &[f64], r: usize, s: &AtPoints) -> Option<Moving>;

    /// The density by itself, for a potential that asks for no gradient of it
    /// (the electrostatics', `linear::box_coulomb`).
    fn density_alone(&mut self, _l: &[f64], _r: usize, _points: usize) -> Option<Vec<f64>> {
        None
    }

    /// [`PointForces::moving`] with slopes by the density only, `v`: first
    /// derivatives, where that takes second ones.
    fn moving_by_density(&mut self, _l: &[f64], _r: usize, _v: &[f64]) -> Option<Moving> {
        None
    }

    /// Nothing more is to be asked about the last factor: what is kept for that may go.
    /// On a card it is the grid's points times the factor's columns, most of a gigabyte
    /// for eight waters, and a box solved in four ways at once has four.
    fn rest(&mut self) {}

    /// The matrix of the slopes `s`, `linear::follow`'s, whose first one, being no
    /// change of any other, is made here. `None` if the engine makes none.
    fn matrix(&mut self, _s: &AtPoints, _gradient: bool) -> Option<Matrix> {
        None
    }
}

/// A grid's point whose share of space moves with the atoms, and what its share is worth.
#[derive(Clone, Copy)]
pub struct Moved {
    pub owner: usize,
    pub at: [f64; 3],
    pub weight: f64,
}

/// The gradient of the points' shares of space, a point moving with its owner.
pub trait SharesMoving: Sync {
    /// One point's, for each atom with a part in it.
    fn gradient(&self, owner: usize, p: [f64; 3]) -> Vec<(usize, [f64; 3])>;

    /// Many points' against their weights, for each atom, where there is a better way than
    /// one at a time.
    fn moved(&self, _of: &[Moved]) -> Option<Vec<[f64; 3]>> {
        None
    }
}

impl<F: Fn(usize, [f64; 3]) -> Vec<(usize, [f64; 3])> + Sync> SharesMoving for F {
    fn gradient(&self, owner: usize, p: [f64; 3]) -> Vec<(usize, [f64; 3])> {
        self(owner, p)
    }
}

static ENGINE: Mutex<Option<Arc<dyn ForceEngine>>> = Mutex::new(None);

/// Install an engine for this process (`None` removes it).
pub fn set_force_engine(engine: Option<Arc<dyn ForceEngine>>) {
    *ENGINE.lock().expect("the force engine") = engine;
}

pub(super) fn engine() -> Option<Arc<dyn ForceEngine>> {
    ENGINE.lock().expect("the force engine").clone()
}

/// Which nucleus each shell sits on, by position.
fn owners(shells: &[Shell], nuclei: &[(f64, [f64; 3])]) -> Vec<usize> {
    shells
        .iter()
        .map(|s| {
            nuclei
                .iter()
                .position(|(_, p)| (0..3).all(|d| (p[d] - s.centre[d]).abs() < 1e-10))
                .expect("every shell sits on a nucleus")
        })
        .collect()
}

/// The energy gradient, hartree per bohr, one vector per nucleus.
pub fn gradient(problem: &Problem, solution: &Solution) -> Vec<[f64; 3]> {
    let parts = gradient_parts(problem, solution);
    let mut g = vec![[0.0; 3]; problem.nuclei.len()];
    for part in &parts {
        for (a, b) in g.iter_mut().zip(part) {
            for k in 0..3 {
                a[k] += b[k];
            }
        }
    }
    g
}

/// The gradient's terms separately: nuclear repulsion, one-electron (with the
/// overlap term), Coulomb, exchange-correlation, non-local correlation (zero
/// without it).
pub fn gradient_parts(problem: &Problem, solution: &Solution) -> [Vec<[f64; 3]>; 5] {
    let basis = &problem.basis;
    let nuc = &problem.nuclei;
    let n = basis.size;
    let owner = owners(&basis.shells, nuc);
    let mut d = solution.density_alpha.clone();
    let mut w = solution.weighted_alpha.clone();
    for k in 0..n * n {
        d.a[k] += solution.density_beta.a[k];
        w.a[k] += solution.weighted_beta.a[k];
    }
    let mut g = vec![[0.0; 3]; nuc.len()];
    // Nuclear repulsion.
    for i in 0..nuc.len() {
        for j in 0..nuc.len() {
            if i == j {
                continue;
            }
            let r: Vec<f64> = (0..3).map(|k| nuc[i].1[k] - nuc[j].1[k]).collect();
            let r3 = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).powf(1.5);
            for k in 0..3 {
                g[i][k] -= nuc[i].0 * nuc[j].0 * r[k] / r3;
            }
        }
    }
    let nl = match problem.nonlocal {
        Some(_) => nonlocal_gradient(problem, &owner, &d),
        None => vec![[0.0; 3]; nuc.len()],
    };
    [g, one_electron(problem, &owner, &d, &w), coulomb_gradient(problem, &owner, &d, &solution.fitted), xc_gradient(problem, &owner, solution), nl]
}

/// The one-electron terms and the overlap's, with relativity where the problem has it.
fn one_electron(problem: &Problem, owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
    let mut g = one_electron_gradient(&problem.basis, &problem.nuclei, owner, d, w);
    if problem.relativistic {
        let more = super::dressed::Relativity::new(&problem.basis, &problem.nuclei, None).gradient(&[(None, d)]);
        g.iter_mut().zip(&more).for_each(|(g, m)| (0..3).for_each(|k| g[k] += m[k]));
    }
    g
}

/// [`gradient`] with the Coulomb term supplied by the caller, for a solve
/// whose Coulomb is not the density-fitted one (the linear solver's grid
/// Coulomb, `linear::forces`): nuclear repulsion, one-electron with the overlap
/// term, exchange-correlation and non-local correlation as [`gradient_parts`]
/// computes them, plus `coulomb`.
pub fn gradient_with_coulomb(problem: &Problem, solution: &Solution, coulomb: &[[f64; 3]]) -> Vec<[f64; 3]> {
    let basis = &problem.basis;
    let nuc = &problem.nuclei;
    let n = basis.size;
    let owner = owners(&basis.shells, nuc);
    let mut d = solution.density_alpha.clone();
    let mut w = solution.weighted_alpha.clone();
    for k in 0..n * n {
        d.a[k] += solution.density_beta.a[k];
        w.a[k] += solution.weighted_beta.a[k];
    }
    let mut g = coulomb.to_vec();
    for i in 0..nuc.len() {
        for j in 0..nuc.len() {
            if i == j {
                continue;
            }
            let r: Vec<f64> = (0..3).map(|k| nuc[i].1[k] - nuc[j].1[k]).collect();
            let r3 = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).powf(1.5);
            for k in 0..3 {
                g[i][k] -= nuc[i].0 * nuc[j].0 * r[k] / r3;
            }
        }
    }
    let nl = match problem.nonlocal {
        Some(_) => nonlocal_gradient(problem, &owner, &d),
        None => vec![[0.0; 3]; nuc.len()],
    };
    for part in [one_electron(problem, &owner, &d, &w), xc_gradient(problem, &owner, solution), nl] {
        for (a, b) in g.iter_mut().zip(&part) {
            for k in 0..3 {
                a[k] += b[k];
            }
        }
    }
    g
}

/// The function-to-atom map [`gradient_with_coulomb`]'s caller needs: the
/// nucleus each basis function sits on.
pub fn function_owners(basis: &Basis, nuclei: &[(f64, [f64; 3])]) -> Vec<usize> {
    let owner = owners(&basis.shells, nuclei);
    let mut f = vec![0usize; basis.size];
    for (is, sh) in basis.shells.iter().enumerate() {
        for k in 0..sh.size() {
            f[basis.offsets[is] + k] = owner[is];
        }
    }
    f
}

/// The density-fitted Coulomb energy's gradient: `c . d(mn|P) D - 1/2 c . dV c`,
/// with `c` the coefficients the solve already fitted.
fn coulomb_gradient(problem: &Problem, owner: &[usize], d: &Matrix, c: &[f64]) -> Vec<[f64; 3]> {
    let basis = &problem.basis;
    let nuc = &problem.nuclei;
    let aux = problem.auxiliary.as_ref().expect("the gradient is for density-fitted Coulomb");
    assert_eq!(c.len(), aux.size, "the solution carries no fit for this auxiliary set");
    let aux_owner = owners(&aux.shells, nuc);
    let unit = Shell::unit();
    let shells = &basis.shells;
    let n = basis.size;
    let pairs: Vec<(usize, usize)> = (0..shells.len()).flat_map(|a| (0..=a).map(move |b| (a, b))).filter(|&(a, b)| {
        let (sa, sb) = (&shells[a], &shells[b]);
        let r2: f64 = (0..3).map(|k| (sa.centre[k] - sb.centre[k]).powi(2)).sum();
        sa.exponents.iter().any(|x| sb.exponents.iter().any(|y| (-(x * y) / (x + y) * r2).exp() > 1e-14))
    }).collect();
    let kets: Vec<Vec<Pair>> = aux.shells.iter().map(|p| pairs_of(p, &unit, 0)).collect();
    let job = |indices: &mut dyn Iterator<Item = usize>| {
        let mut g = vec![[0.0; 3]; nuc.len()];
        // One worker's working space, kept across its calls (see
        // `ThreeScratch`): allocating per call made the threads queue.
        let mut scratch = ThreeScratch::new();
        for (a, b) in indices.map(|i| pairs[i]) {
            let (sa, sb) = (&shells[a], &shells[b]);
            let f = if a == b { 1.0 } else { 2.0 };
            let (na_, nb_) = (sa.size(), sb.size());
            let mut dm = vec![0.0; na_ * nb_];
            for i in 0..na_ {
                for j in 0..nb_ {
                    dm[i * nb_ + j] = d.a[(basis.offsets[a] + i) * n + basis.offsets[b] + j];
                }
            }
            if dm.iter().all(|x| *x == 0.0) {
                continue;
            }
            let bra = pairs_ext(sa, sb, 1, 1);
            for (ip, p) in aux.shells.iter().enumerate() {
                // All three centres on one atom: the three derivatives sum to
                // zero (moving the atom moves all of them together), so the
                // atom's net is nothing. These are the tightest and most
                // expensive quartets there are.
                if owner[a] == owner[b] && owner[a] == aux_owner[ip] {
                    continue;
                }
                let cp = &c[aux.offsets[ip]..aux.offsets[ip] + p.size()];
                let (ta, tb) = eri_three_gradient_with(&bra, &kets[ip], sa.l, sb.l, p.l, &dm, cp, &mut scratch);
                for dir in 0..3 {
                    g[owner[a]][dir] += f * ta[dir];
                    g[owner[b]][dir] += f * tb[dir];
                    g[aux_owner[ip]][dir] -= f * (ta[dir] + tb[dir]);
                }
            }
        }
        g
    };
    let mut g = vec![[0.0; 3]; nuc.len()];
    for part in parallel_interleaved(pairs.len(), &job) {
        for (a, b) in g.iter_mut().zip(&part) {
            for k in 0..3 {
                a[k] += b[k];
            }
        }
    }
    // -1/2 c . dV c, with d(P|Q)/dQ = -d(P|Q)/dP.
    for (ip, p) in aux.shells.iter().enumerate() {
        for (iq, q) in aux.shells.iter().enumerate() {
            if aux_owner[ip] == aux_owner[iq] {
                continue;
            }
            let dp = eri_derivative(p, &unit, q, &unit);
            for dir in 0..3 {
                let mut t = 0.0;
                for i in 0..p.size() {
                    for j in 0..q.size() {
                        t += c[aux.offsets[ip] + i] * c[aux.offsets[iq] + j] * dp[dir][i * q.size() + j];
                    }
                }
                g[aux_owner[ip]][dir] -= 0.5 * t;
                g[aux_owner[iq]][dir] += 0.5 * t;
            }
        }
    }
    g
}

/// Exchange-correlation's gradient through the moving basis functions:
/// `-2 sum_points w sum_spin sum_(mu on A) [v_rho d_d phi_mu X_mu +
/// W . (grad d_d phi_mu X_mu + d_d phi_mu Y_mu)]`, with `X = D phi` and
/// `Y = D grad phi`.
fn xc_gradient(problem: &Problem, owner: &[usize], solution: &Solution) -> Vec<[f64; 3]> {
    let basis = &problem.basis;
    let nuc = &problem.nuclei;
    let n = basis.size;
    let atoms: Vec<([f64; 3], f64)> = nuc.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let grid = super::grid::molecular_pruned(&atoms, problem.radial, problem.theta, problem.prune);
    let batches = Batches::new(basis, &grid);
    // Function index -> owning nucleus.
    let mut fowner = vec![0usize; n];
    for (is, sh) in basis.shells.iter().enumerate() {
        for k in 0..sh.size() {
            fowner[basis.offsets[is] + k] = owner[is];
        }
    }
    let positions: Vec<[f64; 3]> = nuc.iter().map(|(_, p)| *p).collect();
    let share = |own: usize, pt: [f64; 3]| super::grid::becke_share_gradient(&positions, own, pt).into_iter().enumerate().collect::<Vec<_>>();
    xc_gradient_on(basis, &batches, &grid, nuc.len(), &fowner, problem.functional, &solution.density_alpha, &solution.density_beta, 0.0, &share)
}

/// The exchange-correlation gradient on a given grid and its batches: the
/// functions moving with their atoms, each point moving with its own atom,
/// and the partition moving (`share_gradient(owner, point)` gives each atom's
/// derivative of the point's share, the point moving with its owner). The
/// batches name functions by `fowner`'s index and by the matrices' (a box's
/// name the cell functions their images stand for, `linear::periodic`), and
/// `basis` is the one their shells index.
///
/// The densities come through their factors to `cutoff` as the energy's do
/// (`linalg::DensityFactor`; 0, or a batch too small to gain, multiplies by the
/// density matrix itself). With `P = phi L` and `P_e = (d_e phi) L`, the
/// density and its gradient are sums over the factor's columns, and every
/// function's two sums, `X = P L^T` and `Z = (v P + sum_e W_e P_e) L^T`, two
/// thin products where forming `X` and `Y` took four by the whole matrix.
#[allow(clippy::too_many_arguments)]
pub fn xc_gradient_on(basis: &Basis, batches: &Batches, grid: &super::grid::Grid, atoms: usize, fowner: &[usize], f: super::functional::Functional, da: &Matrix, db: &Matrix, cutoff: f64, share_gradient: &dyn SharesMoving) -> Vec<[f64; 3]> {
    xc_gradient_of_ways(&[(basis, [da, db])], batches, grid, atoms, fowner, f, cutoff, share_gradient)
}

/// [`xc_gradient_on`] of a density that is a sum over `ways`, each a basis whose shells
/// the batches name and both spins' matrices between its functions: a box's functions
/// turning along some of its sides (`linear::periodic::Cell::turned`).
#[allow(clippy::too_many_arguments)]
pub fn xc_gradient_of_ways(ways: &[(&Basis, [&Matrix; 2])], batches: &Batches, grid: &super::grid::Grid, atoms: usize, fowner: &[usize], f: super::functional::Functional, cutoff: f64, share_gradient: &dyn SharesMoving) -> Vec<[f64; 3]> {
    let grad = f.needs_gradient();
    let work = &batches.batches;
    let same = ways.iter().all(|(_, [da, db])| da.a == db.a);
    let spins = if same { 1 } else { 2 };
    let factors: Vec<Vec<Option<DensityFactor>>> = ways.iter().map(|(_, d)| d.iter().take(spins).map(|d| DensityFactor::of(d, cutoff)).collect()).collect();
    if let Some(g) = factors.iter().map(|f| f.iter().map(|f| f.as_ref()).collect::<Option<Vec<_>>>()).collect::<Option<Vec<_>>>().filter(|_| grad).and_then(|factors| {
        let ways: Vec<(&Basis, Vec<&DensityFactor>)> = ways.iter().map(|(b, _)| *b).zip(factors).collect();
        xc_gradient_by_engine(&ways, batches, grid, atoms, fowner, f, share_gradient)
    }) {
        return g;
    }
    let job = |batch_ids: &mut dyn Iterator<Item = usize>| {
        let mut spaces: Vec<Space> = ways.iter().map(|_| Space::default()).collect();
        let mut made = Vec::new();
        for batch in batch_ids {
            let mut g = vec![[0.0; 3]; atoms];
            for (b, piece) in batches.pieces(batch) {
                let (pts, ws, funcs, shells) = &work[b];
                let shells = &shells.all();
                let (pts, ws, idx) = (&pts[piece.clone()], &ws[piece.clone()], &batches.indices[b][piece]);
                let k = funcs.len();
                let np = pts.len();
                if k == 0 {
                    continue;
                }
                let slots = batches.folds.as_ref().map(|f| &f[b][..]);
                // Each spin's half of each way's density matrix over the batch (`k` rows of
                // `r`), and the values and their gradients against its other half.
                let halves: Vec<Vec<Half>> = ways.iter().zip(&factors).zip(&mut spaces).map(|(((basis, d), factors), space)| {
                    space.fill(basis, shells, slots, pts, k);
                    let halves: Vec<Half> = d.iter().take(spins).zip(factors).map(|(dm, factor)| Half::of(dm, factor.as_ref(), funcs, np, &space.by_point)).collect();
                    // X = D phi, by function.
                    halves.iter().zip(space.xs.iter_mut()).for_each(|(h, x)| h.x(k, np, x));
                    halves
                }).collect();
                // Each spin's density and gradient at every point, of one way.
                let of_way = |halves: &[Half], space: &Space, s: usize| -> Vec<[f64; 4]> {
                    let Space { by_function: [phi, gx, gy, gz], xs, .. } = space;
                    let gr = [&gx[..], &gy[..], &gz[..]];
                    let thin: Vec<bool> = halves.iter().map(|h| h.r != k).collect();
                    if thin[s] {
                        let (r, p) = (&halves[s].r, &halves[s].against);
                        return (0..np).map(|q| {
                            let row = q * r..(q + 1) * r;
                            std::array::from_fn(|c| p[0][row.clone()].iter().zip(&p[c][row.clone()]).map(|(a, b)| a * b).sum::<f64>() * if c == 0 { 1.0 } else { 2.0 })
                        }).collect();
                    }
                    let mut d = vec![[0.0; 4]; np];
                    for i in 0..k {
                        let row = i * np..(i + 1) * np;
                        for (c, v) in [&phi[..], gr[0], gr[1], gr[2]].into_iter().enumerate() {
                            for ((d, a), b) in d.iter_mut().zip(&v[row.clone()]).zip(&xs[s][row.clone()]) {
                                d[c] += a * b;
                            }
                        }
                    }
                    d.iter_mut().for_each(|d| d[1..].iter_mut().for_each(|x| *x *= 2.0));
                    d
                };
                let dens: Vec<Vec<[f64; 4]>> = (0..spins).map(|s| {
                    halves.iter().zip(&spaces).map(|(h, space)| of_way(h, space, s)).reduce(|mut all, more| {
                        all.iter_mut().zip(&more).for_each(|(x, y)| (0..4).for_each(|c| x[c] += y[c]));
                        all
                    }).expect("a density")
                }).collect();
                // The functional at each point: minus twice its weighted slopes,
                // against the density and against the gradient, for each spin.
                let mut slope = vec![vec![0.0; np]; spins];
                let mut along = vec![[vec![0.0; np], vec![0.0; np], vec![0.0; np]]; spins];
                for (q, (pt, &wt)) in pts.iter().zip(ws).enumerate() {
                    let (a, b) = (dens[0][q], dens[spins - 1][q]);
                    if a[0] + b[0] < 1e-14 {
                        continue;
                    }
                    let (ga, gb) = ([a[1], a[2], a[3]], [b[1], b[2], b[3]]);
                    let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
                    let (e_here, de) = evaluate(f, a[0], b[0], dot(ga, ga), dot(ga, gb), dot(gb, gb));
                    // Equal spins are done once and counted twice.
                    let m = -2.0 * wt * if same { 2.0 } else { 1.0 };
                    for s in 0..spins {
                        let (v, own, mine, other) = if s == 0 { (de[0], de[2], ga, gb) } else { (de[1], de[4], gb, ga) };
                        slope[s][q] = m * v;
                        if grad {
                            for e in 0..3 {
                                along[s][e][q] = m * (2.0 * own * mine[e] + de[3] * other[e]);
                            }
                        }
                    }
                    // The partition itself moving: the share of this point changes
                    // as any atom moves.
                    let gi = idx[q];
                    for (atom, sg) in share_gradient.gradient(batches_owner(grid, gi), *pt).iter() {
                        for dir in 0..3 {
                            g[*atom][dir] += grid.raw[gi] * sg[dir] * e_here;
                        }
                    }
                }
                // The basis functions moving with their atoms, at fixed points:
                // each function's sum over the points, each point's over the
                // functions.
                let mut sums = vec![[0.0; 3]; k];
                let mut at = [vec![0.0; np], vec![0.0; np], vec![0.0; np]];
                for (((basis, _), halves), space) in ways.iter().zip(&halves).zip(&mut spaces) {
                    let Space { by_function: [_, gx, gy, gz], xs, weighed, z, .. } = space;
                    for s in 0..spins {
                        halves[s].moving(basis, shells, slots, pts, &[gx, gy, gz], &xs[s], &slope[s], &along[s], grad, weighed, z, &mut sums, &mut at);
                    }
                }
                for (sum, &fi) in sums.iter().zip(funcs) {
                    for e in 0..3 {
                        g[fowner[fi]][e] += sum[e];
                    }
                }
                // A point moving with its own atom: moving the point is moving every
                // function the other way, so it is minus the sum above.
                for (q, &gi) in idx.iter().enumerate() {
                    let own = batches_owner(grid, gi);
                    for e in 0..3 {
                        g[own][e] -= at[e][q];
                    }
                }
            }
            made.push((batch, g));
        }
        made
    };
    in_order(parallel_in_turn(work.len(), &job), atoms)
}

/// The partition of space moving, on the processor: `by[i]` times how the raw weight of
/// point `i` is shared out as each atom moves.
fn partition_moving(grid: &super::grid::Grid, atoms: usize, by: &[f64], share_gradient: &dyn SharesMoving) -> Vec<[f64; 3]> {
    let of = |i: usize| Moved { owner: grid.owner[i], at: grid.points[i], weight: grid.raw[i] * by[i] };
    if let Some(g) = share_gradient.moved(&(0..by.len()).filter(|&i| by[i] != 0.0).map(of).collect::<Vec<_>>()) {
        return g;
    }
    // A few hundred points at a time: neighbours cost alike.
    const SOME: usize = 256;
    let parts = parallel_in_turn(by.len().div_ceil(SOME), &|it: &mut dyn Iterator<Item = usize>| {
        it.map(|part| {
            let mut g = vec![[0.0; 3]; atoms];
            for i in part * SOME..((part + 1) * SOME).min(by.len()) {
                if by[i] != 0.0 {
                    for (atom, sg) in share_gradient.gradient(grid.owner[i], grid.points[i]) {
                        (0..3).for_each(|e| g[atom][e] += grid.raw[i] * sg[e] * by[i]);
                    }
                }
            }
            (part, g)
        }).collect::<Vec<_>>()
    });
    in_order(parts, atoms)
}

/// What each part of a sum gives each atom, added in the parts' order, so that the
/// sum is the same whatever the threads.
fn in_order(parts: Vec<Vec<(usize, Vec<[f64; 3]>)>>, atoms: usize) -> Vec<[f64; 3]> {
    let mut parts: Vec<_> = parts.into_iter().flatten().collect();
    parts.sort_by_key(|x| x.0);
    parts.into_iter().fold(vec![[0.0; 3]; atoms], |g, (_, part)| added(g, &part))
}

fn added(mut g: Vec<[f64; 3]>, part: &[[f64; 3]]) -> Vec<[f64; 3]> {
    for (a, b) in g.iter_mut().zip(part) {
        (0..3).for_each(|e| a[e] += b[e]);
    }
    g
}

/// What an engine's [`Moving`] is to each atom: its functions', less its own points',
/// moving a point being moving every function the other way.
fn by_atom(moving: &Moving, grid: &super::grid::Grid, atoms: usize, fowner: &[usize]) -> Vec<[f64; 3]> {
    let mut g = vec![[0.0; 3]; atoms];
    for (sum, &atom) in moving.0.iter().zip(fowner) {
        (0..3).for_each(|e| g[atom][e] += sum[e]);
    }
    for (i, &atom) in grid.owner.iter().enumerate() {
        (0..3).for_each(|e| g[atom][e] -= moving.1[e][i]);
    }
    g
}

/// The factor as an engine takes it.
pub(super) fn columns(f: &DensityFactor, n: usize) -> Vec<f64> {
    f.rows(&(0..n).collect::<Vec<_>>())
}

/// [`xc_gradient_on`] with its sums over the functions made by an engine, if there is
/// one that can: the density, then on the processor the functional and, while the
/// engine works on the rest, the partition.
#[allow(clippy::too_many_arguments)]
fn xc_gradient_by_engine(ways: &[(&Basis, Vec<&DensityFactor>)], batches: &Batches, grid: &super::grid::Grid, atoms: usize, fowner: &[usize], f: super::functional::Functional, share_gradient: &dyn SharesMoving) -> Option<Vec<[f64; 3]>> {
    let engine = engine()?;
    let (n, points, spins) = (fowner.len(), grid.points.len(), ways[0].1.len());
    let mut on = engine.prepare_ways(&ways.iter().map(|(basis, _)| *basis).collect::<Vec<_>>(), batches, n, true)?;
    // Each way's factors, a spin each.
    let ls: Vec<Vec<(Vec<f64>, usize)>> = ways.iter().map(|(_, factors)| factors.iter().map(|f| (columns(f, n), f.r)).collect()).collect();
    // One way's kept work makes its functions moving quicker; several are too much for a card.
    let several = ways.len() > 1;
    let mut dens: Vec<AtPoints> = Vec::new();
    for (on, ls) in on.iter_mut().zip(&ls) {
        for (s, (l, r)) in ls.iter().enumerate() {
            let more = on.density(l, *r, points)?;
            if several {
                on.rest();
            }
            match dens.get_mut(s) {
                Some(all) => all.iter_mut().zip(&more).for_each(|(x, y)| x.iter_mut().zip(y).for_each(|(x, y)| *x += y)),
                None => dens.push(more),
            }
        }
    }
    // Minus twice each spin's weighted slopes, equal spins counted twice, and the
    // energy density.
    let mut slopes: Vec<AtPoints> = vec![std::array::from_fn(|_| vec![0.0; points]); spins];
    let mut energy = vec![0.0; points];
    for i in 0..points {
        let at = |s: usize| (dens[s][0][i], [dens[s][1][i], dens[s][2][i], dens[s][3][i]]);
        let ((ra, ga), (rb, gb)) = (at(0), at(spins - 1));
        if ra + rb < 1e-14 {
            continue;
        }
        let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let (e, de) = evaluate(f, ra, rb, dot(ga, ga), dot(ga, gb), dot(gb, gb));
        energy[i] = e;
        let m = -2.0 * grid.weights[i] * if spins == 1 { 2.0 } else { 1.0 };
        for (s, slopes) in slopes.iter_mut().enumerate() {
            let (v, own, mine, other) = if s == 0 { (de[0], de[2], ga, gb) } else { (de[1], de[4], gb, ga) };
            slopes[0][i] = m * v;
            (0..3).for_each(|e| slopes[e + 1][i] = m * (2.0 * own * mine[e] + de[3] * other[e]));
        }
    }
    let partition = || partition_moving(grid, atoms, &energy, share_gradient);
    beside(partition, || {
        let mut g = vec![[0.0; 3]; atoms];
        for (on, ls) in on.iter_mut().zip(&ls) {
            for ((l, r), s) in ls.iter().zip(&slopes) {
                g = added(g, &by_atom(&on.moving(l, *r, s)?, grid, atoms, fowner));
            }
            if several {
                on.rest();
            }
        }
        Some(g)
    })
}

/// The processor's part and an engine's, at the same time where there are threads.
fn beside(processor: impl FnOnce() -> Vec<[f64; 3]> + Send, engine: impl FnOnce() -> Option<Vec<[f64; 3]>>) -> Option<Vec<[f64; 3]>> {
    #[cfg(not(target_arch = "wasm32"))]
    return std::thread::scope(|scope| {
        let other = scope.spawn(processor);
        let g = engine();
        let part = other.join().expect("the processor's part");
        g.map(|g| added(g, &part))
    });
    #[cfg(target_arch = "wasm32")]
    engine().map(|g| added(g, &processor()))
}

/// What a thread works in from batch to batch: ten arrays as large as a batch's
/// functions times its points, a megabyte each, whose making and clearing for every
/// 128 points was a twelfth of the forces.
#[derive(Default)]
struct Space {
    /// The functions' values and three derivatives, by function and by point.
    by_function: [Vec<f64>; 4],
    by_point: [Vec<f64>; 4],
    /// Each spin's `D phi`, by function.
    xs: [Vec<f64>; 2],
    /// [`Half::moving`]'s.
    weighed: Vec<f64>,
    z: Vec<f64>,
}

impl Space {
    /// The functions at some of a batch's points, both ways round.
    fn fill(&mut self, basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], k: usize) {
        let np = pts.len();
        self.by_function.iter_mut().chain(&mut self.by_point).for_each(|v| v.resize(np * k, 0.0));
        let [phi, gx, gy, gz] = &mut self.by_function;
        super::values::over_points(basis, shells, slots, pts, phi, Some([gx, gy, gz]));
        for (from, to) in self.by_function.iter().zip(&mut self.by_point) {
            transpose(from, k, np, to);
        }
    }
}

/// A density matrix's half over a batch, `k` rows of `r` (a factor's, or the block
/// itself), and the functions' values and gradients by point against its other half.
struct Half {
    rows: Vec<f64>,
    r: usize,
    against: [Vec<f64>; 4],
}

impl Half {
    fn of(d: &Matrix, factor: Option<&DensityFactor>, funcs: &[usize], np: usize, by_point: &[Vec<f64>; 4]) -> Half {
        let (n, k) = (d.n, funcs.len());
        match factor {
            Some(l) if l.fits(k) => {
                let rows = l.rows(funcs);
                let against = std::array::from_fn(|q| l.project(&by_point[q], np, &rows));
                Half { rows, r: l.r, against }
            }
            _ => {
                let rows = funcs.iter().flat_map(|&i| funcs.iter().map(move |&j| d.a[i * n + j])).collect();
                Half { rows, r: k, against: by_point.clone() }
            }
        }
    }

    /// `X = D phi`, by function, into `x`.
    fn x(&self, k: usize, np: usize, x: &mut Vec<f64>) {
        x.resize(np * k, 0.0);
        product_nt(&self.rows, &self.against[0], k, np, self.r, x);
    }

    /// The functions moving with their atoms at fixed points, against the weighted
    /// slopes of a potential by the density (`slope`) and by its gradient (`along`):
    /// added to each point's `at` over the functions, and over the points to `sums`,
    /// each function's or, all of a centre's together, its first function's
    /// (`values::moving_over_points`). `c` and `z` are working space.
    #[allow(clippy::too_many_arguments)]
    fn moving(&self, basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], gr: &[&[f64]; 3], x: &[f64], slope: &[f64], along: &[Vec<f64>; 3], grad: bool, c: &mut Vec<f64>, z: &mut Vec<f64>, sums: &mut [[f64; 3]], at: &mut [Vec<f64>; 3]) {
        let (k, np, r) = (sums.len(), pts.len(), self.r);
        c.resize(np * r, 0.0);
        z.resize(np * k, 0.0);
        for q in 0..np {
            let row = q * r..(q + 1) * r;
            let (v, w) = (slope[q], [along[0][q], along[1][q], along[2][q]]);
            let out = &mut c[row.clone()];
            let [p0, p1, p2, p3] = [0, 1, 2, 3].map(|c| &self.against[c][row.clone()]);
            for i in 0..r {
                out[i] = v * p0[i] + w[0] * p1[i] + w[1] * p2[i] + w[2] * p3[i];
            }
        }
        product_nt(&self.rows, c, k, np, r, z);
        if grad {
            let [ax, ay, az] = at;
            super::values::moving_over_points(basis, shells, slots, pts, [&along[0], &along[1], &along[2]], x, z, sums, [ax, ay, az]);
            return;
        }
        for (i, total) in sums.iter_mut().enumerate() {
            let row = i * np..(i + 1) * np;
            for e in 0..3 {
                let mut sum = 0.0;
                for ((t, a), b) in at[e].iter_mut().zip(&gr[e][row.clone()]).zip(&z[row.clone()]) {
                    let v = a * b;
                    *t += v;
                    sum += v;
                }
                total[e] += sum;
            }
        }
    }
}

fn batches_owner(grid: &super::grid::Grid, i: usize) -> usize {
    grid.owner[i]
}

/// Basis functions of one nucleus — kept for the geometry module.
pub fn shells_on(basis: &Basis, nuclei: &[(f64, [f64; 3])], atom: usize) -> Vec<usize> {
    owners(&basis.shells, nuclei).iter().enumerate().filter(|(_, o)| **o == atom).map(|(i, _)| i).collect()
}

/// Non-local correlation's gradient, on the grid the field was solved with
/// (PLAY.md E7: forces come from the coarse grid). Four ways a nucleus moves
/// the energy: its basis functions move, changing the density and its
/// gradient at every fixed point (the semilocal formula, with the non-local
/// term's `dE/dn` and `dE/dgrad n`); its own points move with it, which at a
/// fixed density is minus that sum; its points move relative to every other
/// atom's, which changes the distances the kernel reads; and Becke's partition
/// of every point changes, through `dE/dw`.
fn nonlocal_gradient(problem: &Problem, owner: &[usize], d: &Matrix) -> Vec<[f64; 3]> {
    let spec = problem.nonlocal.expect("non-local correlation");
    let basis = &problem.basis;
    let nuc = &problem.nuclei;
    let n = basis.size;
    let atoms: Vec<([f64; 3], f64)> = nuc.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let grid = super::grid::molecular_pruned(&atoms, spec.radial, spec.theta, false);
    let batches = Batches::new(basis, &grid);
    let dens = super::vdw::density_and_gradient_on(basis, &batches, d, grid.points.len());
    let forces = super::vdw::nonlocal_of(&grid, &dens, &spec, true);
    let mut fowner = vec![0usize; n];
    for (is, sh) in basis.shells.iter().enumerate() {
        for k in 0..sh.size() {
            fowner[basis.offsets[is] + k] = owner[is];
        }
    }
    let positions: Vec<[f64; 3]> = nuc.iter().map(|(_, p)| *p).collect();
    let share = |own: usize, pt: [f64; 3]| super::grid::becke_share_gradient(&positions, own, pt).into_iter().enumerate().collect::<Vec<_>>();
    nonlocal_gradient_on(basis, &batches, &grid, nuc.len(), &fowner, d, &dens, &forces, &share)
}

/// The non-local correlation's gradient on a given grid and its batches, from
/// its density and what its forces need (`vdw::nonlocal_for_forces`, or the
/// box's `linear::box_vdw::nonlocal_in_box`): as [`xc_gradient_on`], the
/// batches naming functions by `fowner`'s index and `basis` the one their
/// shells index, `share_gradient` the partition's.
#[allow(clippy::too_many_arguments)]
pub fn nonlocal_gradient_on(basis: &Basis, batches: &Batches, grid: &super::grid::Grid, atoms: usize, fowner: &[usize], d: &Matrix, dens: &[(f64, [f64; 3])], forces: &super::vdw::NonlocalForces, share_gradient: &dyn SharesMoving) -> Vec<[f64; 3]> {
    nonlocal_gradient_of_ways(&[(basis, d)], batches, grid, atoms, fowner, dens, forces, share_gradient)
}

/// [`nonlocal_gradient_on`] of a density that is a sum over `ways`, as
/// [`xc_gradient_of_ways`]; `dens` is the sum.
#[allow(clippy::too_many_arguments)]
pub fn nonlocal_gradient_of_ways(ways: &[(&Basis, &Matrix)], batches: &Batches, grid: &super::grid::Grid, atoms: usize, fowner: &[usize], dens: &[(f64, [f64; 3])], forces: &super::vdw::NonlocalForces, share_gradient: &dyn SharesMoving) -> Vec<[f64; 3]> {
    let work = &batches.batches;
    let factors: Vec<Option<DensityFactor>> = ways.iter().map(|(_, d)| DensityFactor::of(d, super::linalg::DENSITY_CUTOFF)).collect();
    if let Some(g) = factors.iter().map(|f| f.as_ref()).collect::<Option<Vec<_>>>().and_then(|factors| {
        let engine = engine()?;
        let by = |f: &dyn Fn(usize) -> f64| (0..grid.points.len()).map(f).collect::<Vec<f64>>();
        let slopes: AtPoints = std::array::from_fn(|c| by(&|i| match c {
            0 => -2.0 * grid.weights[i] * forces.nl.v_n[i],
            _ => -4.0 * grid.weights[i] * forces.nl.v_g2[i] * dens[i].1[c - 1],
        }));
        let of_ways = || {
            let on = engine.prepare_ways(&ways.iter().map(|(basis, _)| *basis).collect::<Vec<_>>(), batches, ways[0].1.n, true)?;
            let mut g = vec![[0.0; 3]; atoms];
            for ((mut on, (_, d)), l) in on.into_iter().zip(ways).zip(&factors) {
                g = added(g, &by_atom(&on.moving(&columns(l, d.n), l.r, &slopes)?, grid, atoms, fowner));
            }
            Some(g)
        };
        let g = beside(|| partition_moving(grid, atoms, &forces.de_dw, share_gradient), of_ways)?;
        // The points moving apart.
        Some(grid.owner.iter().zip(&forces.de_dr).fold(g, |mut g, (&own, r)| {
            (0..3).for_each(|e| g[own][e] += r[e]);
            g
        }))
    }) {
        return g;
    }
    let job = |batch_ids: &mut dyn Iterator<Item = usize>| {
        let (mut space, mut made) = (Space::default(), Vec::new());
        for batch in batch_ids {
            let mut g = vec![[0.0; 3]; atoms];
            for (b, piece) in batches.pieces(batch) {
                let (pts, ws, funcs, shells) = &work[b];
                let shells = &shells.all();
                let (pts, ws, idx) = (&pts[piece.clone()], &ws[piece.clone()], &batches.indices[b][piece]);
                let (k, np) = (funcs.len(), pts.len());
                if k == 0 {
                    continue;
                }
                let mut slope = vec![0.0; np];
                let mut along = [vec![0.0; np], vec![0.0; np], vec![0.0; np]];
                for (q, (pt, &wt)) in pts.iter().zip(ws).enumerate() {
                    let gi = idx[q];
                    let own = grid.owner[gi];
                    // The points moving apart, and the partition moving.
                    for dir in 0..3 {
                        g[own][dir] += forces.de_dr[gi][dir];
                    }
                    if forces.de_dw[gi] != 0.0 {
                        for (atom, sg) in share_gradient.gradient(own, *pt).iter() {
                            for dir in 0..3 {
                                g[*atom][dir] += grid.raw[gi] * sg[dir] * forces.de_dw[gi];
                            }
                        }
                    }
                    slope[q] = -2.0 * wt * forces.nl.v_n[gi];
                    for e in 0..3 {
                        along[e][q] = -4.0 * wt * forces.nl.v_g2[gi] * dens[gi].1[e];
                    }
                }
                // The basis functions moving with their atoms, at fixed points.
                let slots = batches.folds.as_ref().map(|f| &f[b][..]);
                let mut sums = vec![[0.0; 3]; k];
                let mut at = [vec![0.0; np], vec![0.0; np], vec![0.0; np]];
                for ((basis, d), factor) in ways.iter().zip(&factors) {
                    space.fill(basis, shells, slots, pts, k);
                    let Space { by_function: [_, gx, gy, gz], by_point, xs: [x, _], weighed, z } = &mut space;
                    let half = Half::of(d, factor.as_ref(), funcs, np, by_point);
                    half.x(k, np, x);
                    half.moving(basis, shells, slots, pts, &[gx, gy, gz], x, &slope, &along, true, weighed, z, &mut sums, &mut at);
                }
                for (sum, &fi) in sums.iter().zip(funcs) {
                    for e in 0..3 {
                        g[fowner[fi]][e] += sum[e];
                    }
                }
                // The point moving with its own atom, at the density's values.
                for (q, &gi) in idx.iter().enumerate() {
                    for e in 0..3 {
                        g[grid.owner[gi]][e] -= at[e][q];
                    }
                }
            }
            made.push((batch, g));
        }
        made
    };
    in_order(parallel_in_turn(work.len(), &job), atoms)
}
