//! A second Kohn-Sham solver, built to scale linearly with the system: Hogg
//! Method 1's inner loop (`runs/e8f/hogg-method-1.html`, owner's request of
//! 2026-12-04). It is a new method beside `scf::solve`, which it does not
//! change and which stays the engine's solver for molecules and pairs.
//!
//! The dense solver diagonalises the Fock matrix every iteration, at a cost of
//! the cube of the basis. A box of liquid water at 64 molecules is 13,696 of
//! the engine's functions, and that cube is the wall. This solver reaches the
//! same density matrix by sparse matrix products alone (`purify`), on matrices
//! stored by atom blocks with the measurably-zero blocks dropped (`sparse`),
//! and saves its whole state at breakpoints so a cut-off run resumes exactly
//! (`checkpoint`).
//!
//! Built in stages, each measured before the next:
//!
//! 1. **This stage**: no eigensolver. The overlap's inverse square root by
//!    Newton-Schulz and the density by SP2 purification, block-sparse, with
//!    the Coulomb and exchange-correlation builds taken unchanged from the
//!    dense solver. Must reproduce `scf::solve` to its convergence tolerance.
//! 2. The Coulomb and exchange-correlation builds made local (screened
//!    fitting, grid batches that see only nearby blocks), so no step is
//!    worse than linear.
//! 3. A periodic box, with exact long-range sums, for the liquid.
//!
//! Which basis the liquid uses is the owner's decision and is not taken here.

pub mod checkpoint;
pub mod coulomb;
pub mod poisson;
pub mod inverse;
pub mod purify;
pub mod box_coulomb;
pub mod box_vdw;
pub mod periodic;
pub mod sparse;
pub mod xc;

use super::grid::molecular_pruned;
use super::integrals::one_electron;
use super::linalg::Matrix;
use super::scf::{Batches, Fitted, Problem, Repulsion, Solution, COMMUTATOR_CONVERGED};
use sparse::{Layout, Sparse};
use std::path::PathBuf;

/// How the linear-scaling solve runs.
#[derive(Debug, Clone)]
pub struct Settings {
    /// Blocks whose largest element is at or below this are dropped from every
    /// product. Zero keeps every non-zero block, which is exact and not sparse.
    pub filter: f64,
    /// Where to keep the breakpoint, or `None` for none.
    pub breakpoint: Option<PathBuf>,
    /// Save at most this often, seconds; zero saves after every iteration.
    pub save_every: f64,
    /// Steps allowed to each purification and to the inverse factor.
    pub max_steps: usize,
    /// Which purification finds the density.
    pub purifier: purify::Purifier,
    /// How the overlap's inverse factor is found.
    pub inverse: Inverse,
    /// `Some(tau)`: every product in the purification and the inverse factor
    /// is error-controlled to `tau` in Frobenius norm (`Sparse::mul_bounded`)
    /// instead of filtered block by block.
    pub bound: Option<f64>,
    /// `Some((overlap, domain))`: the Coulomb matrix by local fitting, each
    /// atom pair's products fitted with the auxiliary functions within
    /// `domain` bohr of either atom, and multipoles between atoms whose most
    /// diffuse auxiliary functions overlap by less than `overlap`
    /// (`coulomb::LocalCoulomb`), instead of the dense solver's fit over the
    /// whole system. Needs an auxiliary basis.
    pub local_coulomb: Option<(f64, f64)>,
    /// `Some(spec)`: the Coulomb matrix by the multicentre Poisson solve on
    /// atom-centred grids (`poisson::GridCoulomb`), with no auxiliary
    /// functions and nothing fitted. Takes precedence over `local_coulomb`.
    pub grid_coulomb: Option<poisson::PoissonSpec>,
    /// The screening tolerance of the exchange-correlation build's density
    /// sums (its matrix sum is never screened; see `xc`) (`xc::exchange_correlation_screened`). Zero is the dense
    /// solver's build unchanged, which is the default until the error and the
    /// saving have been measured on 1, 2 and 4 waters.
    pub xc_skip: f64,
    /// The density matrix's factor cutoff, for the density on every grid (the
    /// exchange-correlation's, and the grid or box Coulomb's, whose
    /// `PoissonSpec::density_cutoff` this replaces in a solve). The density is
    /// computed through a pivoted-Cholesky factor of `D` that reproduces every
    /// element to within this times `D`'s largest diagonal element
    /// (`linalg::DensityFactor`). Zero computes it from `D` directly. Default
    /// `linalg::DENSITY_CUTOFF` (1e-10, used only where the factor verifies), where the measurements are.
    pub density_cutoff: f64,
    /// Rebuild each purified density from its projector's factor. The
    /// projector `X` is clean in the orthonormal basis; `Z X Z^T` amplifies its
    /// round-off where the basis is nearly dependent. With this set `X ~ U U^T`
    /// is factored first, at exactly the electron count's rank, and the density
    /// everywhere after is `D = (Z U)(Z U)^T`: positive semidefinite and of
    /// that rank to rounding, which is what `density_cutoff`'s factor needs.
    /// `L = Z U` is also made orthonormal in the overlap (`clean_density`).
    /// On by default, by the owner's decision of 2026-12-22: on two waters at
    /// cut 0.05 the direct product's forces were 3.9e-5 off these, and these
    /// were the ones that matched the energy's slope
    /// (`runs/e8f/perf/options/clean-factor.md`).
    pub clean_density: bool,
    /// `Some(periodic)`: the problem is one cell of a periodic box, solved at
    /// the Gamma point (`periodic`, `box_coulomb`). Needs `grid_coulomb`, whose
    /// Poisson settings the box's electrostatics use.
    pub periodic: Option<Periodic>,
}

/// A periodic box: the cell and the width of the Gaussians that split its
/// electrostatics between real and reciprocal space (`box_coulomb::BoxSpec`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Periodic {
    pub cell: periodic::Cell,
    pub width: f64,
    /// The nuclei's Gaussians' width (`box_coulomb::BoxSpec::nuclear_width`);
    /// the plan's is `width`.
    pub nuclear_width: f64,
    /// The hybrid attraction's exponent (`box_coulomb::BoxSpec::grid_below`);
    /// 0, the plan's, is analytic throughout.
    pub grid_below: f64,
}

impl Periodic {
    /// The plan's split: the nuclei's Gaussians as wide as the compensating
    /// ones, every short-range attraction analytic.
    pub fn new(cell: periodic::Cell, width: f64) -> Periodic {
        Periodic { cell, width, nuclear_width: width, grid_below: 0.0 }
    }
}

/// How the overlap's inverse factor is found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Inverse {
    /// `S^(-1/2)` by coupled Newton-Schulz (`purify::inverse_sqrt`).
    NewtonSchulz,
    /// `Z^T S Z = I` by recursive inverse factorisation (`inverse::factor`).
    Recursive,
    /// `S^(-1/2)` over the overlap's eigenvectors with eigenvalue at least this,
    /// the rest left out: combinations of functions that the others already
    /// make, to that accuracy. Every function stays, and nothing about it names
    /// a substance or a function. The dense solver's rule (`scf::solve`, 1e-8),
    /// for a basis too nearly dependent for the other two: a periodic box's
    /// diffuse functions, repeated in every cell, add up to nearly constant
    /// ones. Diagonalises the overlap, once a solve, which costs the cube of
    /// the basis. Measured in `runs/e8f/perf/options/redundant.md`.
    WithoutRedundant(f64),
}

/// The orthonormal basis the purification works in.
struct Orthonormal {
    z: Sparse,
    zt: Sparse,
    /// `Some((kept, left out))` when directions were left out: the projector
    /// onto what is kept of the space `z` maps from, and onto the rest.
    spaces: Option<(Sparse, Sparse)>,
    dropped: usize,
    /// The overlap's smallest eigenvalue, where it was diagonalised.
    smallest: f64,
}

impl Settings {
    /// The grid Coulomb's settings with the solve's density cutoff.
    fn coulomb_spec(&self) -> Option<poisson::PoissonSpec> {
        self.grid_coulomb.map(|s| poisson::PoissonSpec { density_cutoff: self.density_cutoff, ..s })
    }

    fn product(&self) -> purify::Product {
        match self.bound {
            Some(t) => purify::Product::Bound(t),
            None => purify::Product::Filter(self.filter),
        }
    }
}

impl Default for Settings {
    fn default() -> Settings {
        Settings { filter: 1e-12, breakpoint: None, save_every: 300.0, max_steps: 200, purifier: purify::Purifier::Sp2, inverse: Inverse::NewtonSchulz, bound: None, local_coulomb: None, grid_coulomb: None, xc_skip: 0.0, density_cutoff: super::linalg::DENSITY_CUTOFF, clean_density: true, periodic: None }
    }
}

/// What the linear solve reports beyond a `Solution`.
#[derive(Debug, Clone)]
pub struct Report {
    /// How the overlap's inverse factor converged (`steps` is recursion
    /// levels for the recursive factor).
    pub inverse_sqrt: purify::Iterated,
    /// The last purification of each spin.
    pub purified: [purify::Iterated; 2],
    /// Fraction of blocks stored, for the inverse square root and the last
    /// alpha density.
    pub fill: (f64, f64),
    /// The iteration this run resumed from, if it resumed.
    pub resumed_from: Option<usize>,
    /// `max |Z^T S Z - I|`: how orthonormal the basis the purification works
    /// in is, measured the same way for either inverse factor.
    pub whitening: f64,
}

enum Coulomb {
    Exact(Repulsion),
    Fitted(Fitted),
    Local(coulomb::LocalCoulomb),
    Grid(poisson::GridCoulomb, super::basis::Basis),
    Box(box_coulomb::BoxCoulomb),
}

impl Coulomb {
    fn build(&self, d: &Matrix) -> (Matrix, f64) {
        match self {
            Coulomb::Exact(r) => {
                let j = r.coulomb(d);
                let e = 0.5 * j.dot(d);
                (j, e)
            }
            Coulomb::Fitted(f) => f.coulomb_and_energy(d),
            Coulomb::Local(l) => l.build(d),
            Coulomb::Grid(g, b) => g.build(b, d),
            Coulomb::Box(c) => c.build(d),
        }
    }
}

/// The density (and energy-weighted density) for `count` electrons of one
/// spin, from an atomic-basis Fock matrix: `P = Z X Z^T`, `X` the projector of
/// `Z^T F Z`, and `W = P F P`.
fn density_of(f: &Matrix, overlap: &Matrix, o: &Orthonormal, layout: &Layout, count: f64, s: &Settings) -> (Matrix, Matrix, purify::Iterated) {
    let pr = s.product();
    let (z, zt) = (&o.z, &o.zt);
    let fs = Sparse::from_dense(f, layout, s.filter);
    let mut fo = pr.mul(&pr.mul(zt, &fs), z);
    if let Some((_, out)) = &o.spaces {
        // What was left out has no level of its own (zero, among the occupied
        // ones for all this knows): put it above every level there is.
        let top = fo.gershgorin().1;
        fo = fo.combine(1.0, out, top, 0.0);
    }
    let (x, it) = purify::project(&fo, count, s.purifier, pr, s.max_steps);
    if s.clean_density {
        if let Some((p, w)) = clean_density(&x, z, overlap, f, count) {
            return (p, w, it);
        }
    }
    let p = pr.mul(&pr.mul(z, &x), zt);
    let w = pr.mul(&pr.mul(&p, &fs), &p);
    (p.to_dense(), w.to_dense(), it)
}

/// The density and energy-weighted density from the projector's factor.
///
/// `X ~ U U^T` by pivoted Cholesky at rank `count`, `L = Z U`, and `L` made
/// orthonormal in the overlap: `Z` leaves `L^T S L` off the identity by its
/// whitening error (1e-7 at cut 0.05), and `count` by `count` Newton-Schulz
/// steps take that to rounding. Then `D = L L^T` and `W = L (L^T F L) L^T`,
/// where the direct route's `W = D F D` carries the density's noise twice.
///
/// `None` where `X` is not a projector of that rank to `ORTHONORMAL` (the
/// purification did not finish, or there is nothing to factor). What is
/// dropped is the projector's own noise, which the direct product would carry
/// into the density amplified. Measured on two waters: 1e-12 to 2.5e-11 at cut
/// 0.1, 2e-10 to 1e-9 at cut 0.05.
fn clean_density(x: &Sparse, z: &Sparse, s: &Matrix, f: &Matrix, count: f64) -> Option<(Matrix, Matrix)> {
    use super::linalg::{pivoted_factor, product_nt, transpose};
    let r = count.round() as usize;
    let (xd, zd) = (x.to_dense(), z.to_dense());
    let n = xd.n;
    let u = pivoted_factor(&xd, r)?;
    let mut back = vec![0.0; n * n];
    product_nt(&u, &u, n, n, r, &mut back);
    let left = xd.a.iter().zip(&back).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    // a (rows by k) times b (k by cols), and a^T.
    let times = |a: &[f64], b: &[f64], rows: usize, k: usize, cols: usize| {
        let mut bt = vec![0.0; k * cols];
        transpose(b, k, cols, &mut bt);
        let mut out = vec![0.0; rows * cols];
        product_nt(a, &bt, rows, cols, k, &mut out);
        out
    };
    let turned = |a: &[f64], rows: usize, cols: usize| {
        let mut out = vec![0.0; rows * cols];
        transpose(a, rows, cols, &mut out);
        out
    };
    let mut l = times(&zd.a, &u, n, n, r);
    let mut off = [0.0f64; 3];
    for step in &mut off {
        // M = L^T S L, then L (3 I - M) / 2.
        let sl = times(&s.a, &l, n, n, r);
        let mut m = times(&turned(&l, n, r), &sl, r, n, r);
        for i in 0..r {
            for j in 0..r {
                let e = m[i * r + j] - if i == j { 1.0 } else { 0.0 };
                *step = step.max(e.abs());
                m[i * r + j] = if i == j { 1.0 } else { 0.0 } - 0.5 * e;
            }
        }
        l = times(&l, &m, n, r, r);
    }
    if std::env::var_os("PHYS_PROFILE").is_some() {
        eprintln!("  clean density: projector less its rank-{r} factor {left:.1e}; L^T S L off the identity {:.1e}, {:.1e}, {:.1e}", off[0], off[1], off[2]);
    }
    if left > ORTHONORMAL || !(off[2] < ORTHONORMAL) {
        return None;
    }
    let mut d = Matrix::zeros(n);
    product_nt(&l, &l, n, n, r, &mut d.a);
    let fl = times(&f.a, &l, n, n, r);
    let e = times(&turned(&l, n, r), &fl, r, n, r);
    // The energies in the occupied space are symmetric; keep W so to the bit.
    let e: Vec<f64> = (0..r * r).map(|k| 0.5 * (e[k] + e[(k % r) * r + k / r])).collect();
    let le = times(&l, &e, n, r, r);
    let mut w = Matrix::zeros(n);
    product_nt(&le, &l, n, n, r, &mut w.a);
    Some((d, w))
}

/// The key a breakpoint of `problem` solved with `settings` carries: the
/// problem and every setting that changes the arithmetic.
pub fn breakpoint_key(problem: &Problem, settings: &Settings) -> String {
    // A screened exchange-correlation is appended only when set, so the keys of
    // breakpoints saved before it existed still match.
    let mut xc = if settings.xc_skip > 0.0 { format!(" xc_skip {:?}", settings.xc_skip.to_bits()) } else { String::new() };
    if settings.density_cutoff != super::linalg::DENSITY_CUTOFF {
        xc += &format!(" density_cutoff {:?}", settings.density_cutoff.to_bits());
    }
    // Appended when set, though it is the default: a breakpoint saved before
    // it existed holds densities from the direct product.
    if settings.clean_density {
        xc += " clean_density";
    }
    // Likewise a box.
    let xc = match settings.periodic {
        Some(p) => xc + &format!(" box {:?} {:?}", p.cell.lengths.map(f64::to_bits), p.width.to_bits()),
        None => xc,
    };
    format!("{} {:?} {:?} {:?} {:?} {:?}", checkpoint::key(problem, settings.filter), settings.purifier, settings.inverse, settings.bound.map(f64::to_bits), settings.local_coulomb.map(|(o, d)| (o.to_bits(), d.to_bits())), PoissonKey(settings.grid_coulomb)) + &xc
}

/// Solves `problem` without an eigensolver; the same answer as
/// `scf::solve(problem, max_iterations, tolerance)` to its tolerance.
///
/// `levels_alpha` and `levels_beta` come back empty (no orbitals are formed)
/// and `smallest_overlap` as zero (the overlap is not diagonalised); `timing[4]`
/// is the purification's time where the dense solver's is diagonalisation's.
pub fn solve(problem: &Problem, max_iterations: usize, tolerance: f64, settings: &Settings) -> (Solution, Report) {
    let basis = &problem.basis;
    let n = basis.size;
    let layout = Layout::of_basis(basis);
    let mut timing = [0.0f64; 5];
    let clock = std::time::Instant::now();
    let (s, t, v) = match settings.periodic {
        // In a box the attraction comes with the electrostatics, below.
        Some(p) => {
            let (s, t) = periodic::overlap_kinetic(basis, &p.cell);
            (s, t, Matrix::zeros(n))
        }
        None => one_electron(basis, &problem.nuclei),
    };
    let mut h = t.clone();
    for k in 0..n * n {
        h.a[k] += v.a[k];
    }
    // The grid Coulomb needs the exchange-correlation grid, built below.
    let eri = match (&problem.auxiliary, settings.local_coulomb) {
        _ if settings.grid_coulomb.is_some() => None,
        (Some(aux), Some((overlap, domain))) => {
            let atoms: Vec<[f64; 3]> = problem.nuclei.iter().map(|(_, p)| *p).collect();
            Some(Coulomb::Local(coulomb::LocalCoulomb::new(basis, aux, &atoms, overlap, domain)))
        }
        (None, Some(_)) => panic!("a local Coulomb fit needs an auxiliary basis"),
        (None, None) => Some(Coulomb::Exact(Repulsion::new(basis))),
        (Some(aux), None) => Some(Coulomb::Fitted(Fitted::new(basis, aux, &s))),
    };
    timing[0] = clock.elapsed().as_secs_f64();
    let clock = std::time::Instant::now();
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let (grid, batches, images) = match settings.periodic {
        Some(p) => {
            let grid = periodic::grid(&p.cell, &atoms, problem.radial, problem.theta, problem.prune);
            let (lo, hi) = periodic::extent(&grid);
            let images = periodic::box_basis(basis, &p.cell, lo, hi);
            let batches = periodic::box_batches(&images, &grid);
            (grid, batches, Some(images.basis))
        }
        None => {
            let grid = molecular_pruned(&atoms, problem.radial, problem.theta, problem.prune);
            let batches = Batches::new(basis, &grid);
            (grid, batches, None)
        }
    };
    // The functions the exchange-correlation's batches name: the cell's and
    // their images in a box.
    let xc_basis = images.as_ref().unwrap_or(basis);
    let eri = match eri {
        Some(e) => e,
        None if settings.periodic.is_some() => {
            let p = settings.periodic.expect("set");
            let spec = settings.coulomb_spec().expect("a box needs the grid Coulomb's settings");
            let egrid = if spec.matrix_radial == problem.radial { grid.clone() } else { periodic::grid(&p.cell, &atoms, spec.matrix_radial, problem.theta, problem.prune) };
            let charges: Vec<f64> = problem.nuclei.iter().map(|(z, _)| *z).collect();
            let c = box_coulomb::BoxCoulomb::new(basis, p.cell, &atoms, &charges, egrid, box_coulomb::BoxSpec { poisson: spec, width: p.width, nuclear_width: p.nuclear_width, grid_below: p.grid_below });
            let v = c.nuclear(basis);
            for k in 0..n * n {
                h.a[k] += v.a[k];
            }
            Coulomb::Box(c)
        }
        None => {
            let spec = settings.coulomb_spec().expect("set");
            let egrid = if spec.matrix_radial == problem.radial { grid.clone() } else { molecular_pruned(&atoms, spec.matrix_radial, problem.theta, problem.prune) };
            Coulomb::Grid(poisson::GridCoulomb::new(basis, &atoms, egrid, spec), basis.clone())
        }
    };
    let nonlocal = problem.nonlocal.filter(|_| settings.periodic.is_none()).map(|spec| {
        let g = molecular_pruned(&atoms, spec.radial, spec.theta, false);
        let b = Batches::new(basis, &g);
        (spec, g, b)
    });
    // In a box, its own grid with images (`box_vdw`).
    let box_nonlocal = match (problem.nonlocal, settings.periodic) {
        (Some(spec), Some(p)) => Some((spec, p.cell, box_vdw::BoxNonlocalGrid::new(basis, &p.cell, &atoms, &spec))),
        _ => None,
    };
    timing[1] = clock.elapsed().as_secs_f64();
    let mut e_nn = 0.0;
    if let Coulomb::Box(c) = &eri {
        e_nn = c.nuclear_repulsion();
    }
    for (i, (zi, pi)) in problem.nuclei.iter().enumerate().filter(|_| settings.periodic.is_none()) {
        for (zj, pj) in problem.nuclei.iter().take(i) {
            let r = ((pi[0] - pj[0]).powi(2) + (pi[1] - pj[1]).powi(2) + (pi[2] - pj[2]).powi(2)).sqrt();
            e_nn += zi * zj / r;
        }
    }
    let clock = std::time::Instant::now();
    let ss = Sparse::from_dense(&s, &layout, settings.filter);
    let (ortho, inv, whitening) = inverse_factor_checked(&s, &ss, settings);
    let key = breakpoint_key(problem, settings);
    let saved = settings.breakpoint.as_deref().and_then(|p| checkpoint::load(p, &key));
    let resumed_from = saved.as_ref().map(|st| st.iterations);
    let (ga, wa0, pa0) = density_of(&h, &s, &ortho, &layout, problem.alpha, settings);
    let (gb, wb0, pb0) = density_of(&h, &s, &ortho, &layout, problem.beta, settings);
    let mut purified = [pa0, pb0];
    let (mut wa, mut wb) = (wa0, wb0);
    let (mut da, mut db, mut hist, mut last, start) = match saved {
        Some(st) => (st.da, st.db, st.history, st.last, st.iterations),
        None => match &problem.guess {
            Some((a, b)) => (a.clone(), b.clone(), Vec::new(), f64::INFINITY, 0),
            None => (ga, gb, Vec::new(), f64::INFINITY, 0),
        },
    };
    timing[4] += clock.elapsed().as_secs_f64();
    let mut energy = 0.0;
    let mut converged = false;
    let mut iterations = start;
    let mut parts = (0.0, 0.0, 0.0);
    let mut last_nonlocal = 0.0;
    let mut history = Vec::new();
    let mut since_save = std::time::Instant::now();
    for it in start..max_iterations {
        iterations = it + 1;
        let mut dt = da.clone();
        for k in 0..n * n {
            dt.a[k] += db.a[k];
        }
        let clock = std::time::Instant::now();
        let (j, ej) = eri.build(&dt);
        timing[2] += clock.elapsed().as_secs_f64();
        let clock = std::time::Instant::now();
        let (exc, mut vxa, mut vxb, xd) = xc::exchange_correlation_factored(xc_basis, &batches, problem.functional, &da, &db, settings.xc_skip, settings.density_cutoff);
        if settings.xc_skip > 0.0 && std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("  exchange-correlation: {:.3} of the density work kept", xd.fraction());
        }
        let mut enl = 0.0;
        if let Some((spec, g, b)) = &nonlocal {
            let dens = super::vdw::density_and_gradient_on(basis, b, &dt, g.points.len());
            let nl = super::vdw::nonlocal(g, &dens, spec.z_ab, spec.floor, super::vdw::kernel_table());
            let v = super::vdw::nonlocal_matrix(basis, b, &dens, &nl);
            for k in 0..n * n {
                vxa.a[k] += v.a[k];
                vxb.a[k] += v.a[k];
            }
            enl = nl.energy;
        }
        if let Some((spec, cell, g)) = &box_nonlocal {
            let (e, v) = g.energy_and_matrix(cell, spec, &dt);
            for k in 0..n * n {
                vxa.a[k] += v.a[k];
                vxb.a[k] += v.a[k];
            }
            enl = e;
        }
        timing[3] += clock.elapsed().as_secs_f64();
        let clock = std::time::Instant::now();
        let mut fa = h.clone();
        let mut fb = h.clone();
        for k in 0..n * n {
            fa.a[k] += j.a[k] + vxa.a[k];
            fb.a[k] += j.a[k] + vxb.a[k];
        }
        let e1 = h.dot(&dt);
        energy = e1 + ej + exc + enl + e_nn;
        last_nonlocal = enl;
        parts = (e1, ej, exc);
        // The commutator FDS - SDF, by sparse products.
        let err = |f: &Matrix, d: &Matrix| {
            let fs = Sparse::from_dense(f, &layout, settings.filter);
            let ds = Sparse::from_dense(d, &layout, settings.filter);
            let fds = fs.mul(&ds, settings.filter).mul(&ss, settings.filter);
            let sdf = ss.mul(&ds, settings.filter).mul(&fs, settings.filter);
            let e = fds.combine(1.0, &sdf, -1.0, 0.0);
            // A direction left out is not solved for, so what the commutator
            // has along it is not an error.
            match &ortho.spaces {
                Some((kept, _)) => kept.mul(&e, 0.0).mul(kept, 0.0).to_dense().a,
                None => e.to_dense().a,
            }
        };
        let mut e = err(&fa, &da);
        e.extend(err(&fb, &db));
        let emax = e.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        history.push((energy, emax));
        if ((energy - last).abs() < tolerance && emax < tolerance.sqrt()) || emax < COMMUTATOR_CONVERGED {
            converged = true;
            timing[4] += clock.elapsed().as_secs_f64();
            break;
        }
        last = energy;
        hist.push((fa.clone(), fb.clone(), e));
        if hist.len() > 10 {
            hist.remove(0);
        }
        let (fa_x, fb_x) = if hist.len() >= 2 { super::scf::diis(&hist).unwrap_or((fa, fb)) } else { (fa, fb) };
        let (pa, wa_new, ia) = density_of(&fa_x, &s, &ortho, &layout, problem.alpha, settings);
        let (pb, wb_new, ib) = if problem.alpha == problem.beta && fa_x == fb_x { (pa.clone(), wa_new.clone(), ia) } else { density_of(&fb_x, &s, &ortho, &layout, problem.beta, settings) };
        da = pa;
        db = pb;
        wa = wa_new;
        wb = wb_new;
        purified = [ia, ib];
        timing[4] += clock.elapsed().as_secs_f64();
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!(
                "  linear step {}: energy {energy:.10}, commutator {emax:.1e}; so far Coulomb {:.1} s, exchange-correlation {:.1} s, purification {:.1} s",
                it + 1,
                timing[2],
                timing[3],
                timing[4]
            );
        }
        if let Some(path) = &settings.breakpoint {
            if since_save.elapsed().as_secs_f64() >= settings.save_every {
                let st = checkpoint::State { iterations: it + 1, last, da: da.clone(), db: db.clone(), history: hist.clone() };
                checkpoint::save(path, &key, &st).expect("the breakpoint can be written");
                since_save = std::time::Instant::now();
            }
        }
    }
    let fitted = match &eri {
        Coulomb::Fitted(f) => {
            let mut dt = da.clone();
            for k in 0..n * n {
                dt.a[k] += db.a[k];
            }
            f.coefficients(&dt)
        }
        Coulomb::Exact(_) | Coulomb::Local(_) | Coulomb::Grid(..) | Coulomb::Box(_) => Vec::new(),
    };
    let fill = (ortho.z.fill(), Sparse::from_dense(&da, &layout, settings.filter).fill());
    let solution = Solution {
        energy,
        converged,
        iterations,
        levels_alpha: Vec::new(),
        levels_beta: Vec::new(),
        weighted_alpha: wa,
        weighted_beta: wb,
        density_alpha: da,
        density_beta: db,
        kinetic_and_nuclear: parts.0,
        coulomb: parts.1,
        exchange_correlation: parts.2,
        nuclear_repulsion: e_nn,
        nonlocal: last_nonlocal,
        timing,
        history,
        kept: n - ortho.dropped,
        smallest_overlap: ortho.smallest,
        fitted,
    };
    (solution, Report { inverse_sqrt: inv, purified, fill, resumed_from, whitening })
}

/// How the grid Coulomb's term of the gradient is taken.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CoulombGradient {
    /// Central differences of the grid Coulomb energy `D . J(D) / 2` at the
    /// solve's density, each atom moved by `step` bohr with its basis functions
    /// and both grids: no solve is repeated, two Coulomb builds per coordinate.
    /// The derivative of the energy the solve computed, to the differences'
    /// error (the net force came out zero to 5e-8 on one water at step 1e-3,
    /// `runs/e8f/hogg/forces/coulomb-fd-w1.txt`). Slow: `6 N` builds for `N` atoms.
    Differences { step: f64 },
    /// `GridCoulomb::gradient_exact`: the analytic derivative of the same
    /// energy, the grids' and the expansion centres' motion included. The one
    /// to use: on one water it agrees with differences of the grid Coulomb
    /// energy alone to the differences' own error (2e-7 at step 2.5e-4), in
    /// 1.9 s where `Differences` took 16 s
    /// (`runs/e8f/hogg/forces/coulomb-fd-exact-w1.txt`).
    Exact,
    /// `GridCoulomb::gradient`: the exact-integral form on the matrix grid,
    /// without the grids' own response. Measured 7.9e-5 hartree/bohr off on
    /// one water's oxygen at radial 200, not shrinking with the grid (a large
    /// core term almost cancelled by the nuclear attraction), so not for use;
    /// kept as the measured counter-example in `tests/linear.rs`.
    Continuous,
}

/// The energy's gradient with respect to the nuclei, hartree per bohr (the
/// forces are its negative), for a `solution` this solver returned for
/// `problem` under `settings`. With the grid Coulomb it is
/// [`gradient::gradient_with_coulomb`] (every term of the dense gradient but
/// the Coulomb one) plus the Coulomb term taken as `coulomb` says; with the
/// density-fitted Coulomb it is the dense solver's [`gradient::gradient`],
/// whose Coulomb term reads the fit the solve returns (`coulomb` is then not
/// read). The local fit and the exact four-index Coulomb have no gradient yet.
pub fn gradient(problem: &Problem, solution: &Solution, settings: &Settings, coulomb: CoulombGradient) -> Vec<[f64; 3]> {
    use super::gradient::{function_owners, gradient as dense_gradient, gradient_with_coulomb};
    if let Some(p) = settings.periodic {
        return box_gradient(problem, solution, settings, p);
    }
    match settings.coulomb_spec() {
        Some(spec) => {
            let mut d = solution.density_alpha.clone();
            for (x, y) in d.a.iter_mut().zip(&solution.density_beta.a) {
                *x += y;
            }
            let term = match coulomb {
                CoulombGradient::Differences { step } => coulomb_differences(problem, &d, spec, step),
                CoulombGradient::Exact => {
                    let (atoms, egrid) = coulomb_grids(problem, spec);
                    let g = poisson::GridCoulomb::new(&problem.basis, &atoms, egrid, spec);
                    g.gradient_exact(&problem.basis, &d, &function_owners(&problem.basis, &problem.nuclei))
                }
                CoulombGradient::Continuous => {
                    let (atoms, egrid) = coulomb_grids(problem, spec);
                    let g = poisson::GridCoulomb::new(&problem.basis, &atoms, egrid, spec);
                    g.gradient(&problem.basis, &d, &function_owners(&problem.basis, &problem.nuclei), problem.nuclei.len())
                }
            };
            gradient_with_coulomb(problem, solution, &term)
        }
        None => {
            assert!(settings.local_coulomb.is_none(), "the local Coulomb fit has no gradient");
            assert!(problem.auxiliary.is_some(), "the exact four-index Coulomb has no gradient here");
            dense_gradient(problem, solution)
        }
    }
}

/// The atoms with their grid scales, and the matrix grid, as `solve` builds them.
fn coulomb_grids(problem: &Problem, spec: poisson::PoissonSpec) -> (Vec<([f64; 3], f64)>, super::grid::Grid) {
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let egrid = molecular_pruned(&atoms, spec.matrix_radial, problem.theta, problem.prune);
    (atoms, egrid)
}

/// The gradient in a box (`Settings::periodic`): every term of the box's
/// energy differentiated in the box, the Coulomb by
/// `box_coulomb::BoxCoulomb::gradient` (the exact form; `CoulombGradient` is
/// not read). The one-electron terms with the energy-weighted density's
/// overlap term (`BoxCoulomb::one_electron_gradient`), the grid
/// electrostatics, exchange-correlation (`periodic::xc_gradient`) and the
/// nuclei's Ewald repulsion, each checked against differences of its own
/// energy in `tests/box_coulomb.rs`.
fn box_gradient(problem: &Problem, solution: &Solution, settings: &Settings, p: Periodic) -> Vec<[f64; 3]> {
    let spec = settings.coulomb_spec().expect("a box needs the grid Coulomb's settings");
    let basis = &problem.basis;
    let n = basis.size;
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let charges: Vec<f64> = problem.nuclei.iter().map(|(z, _)| *z).collect();
    let owner: Vec<usize> = basis
        .shells
        .iter()
        .map(|sh| problem.nuclei.iter().position(|(_, x)| *x == sh.centre).expect("every shell on a nucleus"))
        .collect();
    let mut d = solution.density_alpha.clone();
    let mut w = solution.weighted_alpha.clone();
    for k in 0..n * n {
        d.a[k] += solution.density_beta.a[k];
        w.a[k] += solution.weighted_beta.a[k];
    }
    let egrid = periodic::grid(&p.cell, &atoms, spec.matrix_radial, problem.theta, problem.prune);
    let c = box_coulomb::BoxCoulomb::new(basis, p.cell, &atoms, &charges, egrid, box_coulomb::BoxSpec { poisson: spec, width: p.width, nuclear_width: p.nuclear_width, grid_below: p.grid_below });
    let mut g = c.one_electron_gradient(basis, &owner, &d, &w);
    let xc = periodic::xc_gradient(basis, &p.cell, &atoms, &owner, problem.radial, problem.theta, problem.prune, problem.functional, &solution.density_alpha, &solution.density_beta);
    let positions: Vec<[f64; 3]> = problem.nuclei.iter().map(|(_, x)| *x).collect();
    let nl = match problem.nonlocal {
        Some(spec) => box_vdw::BoxNonlocalGrid::new(basis, &p.cell, &atoms, &spec).gradient(basis, &p.cell, &positions, &owner, &spec, &d),
        None => vec![[0.0; 3]; atoms.len()],
    };
    for part in [c.gradient(basis, &d, &owner), xc, c.nuclear_repulsion_gradient(), nl] {
        for (a, b) in g.iter_mut().zip(&part) {
            for k in 0..3 {
                a[k] += b[k];
            }
        }
    }
    g
}

/// [`CoulombGradient::Differences`].
fn coulomb_differences(problem: &Problem, d: &Matrix, spec: poisson::PoissonSpec, step: f64) -> Vec<[f64; 3]> {
    let na = problem.nuclei.len();
    let owner: Vec<usize> = problem
        .basis
        .shells
        .iter()
        .map(|s| problem.nuclei.iter().position(|(_, p)| (0..3).all(|k| (p[k] - s.centre[k]).abs() < 1e-10)).expect("every shell sits on a nucleus"))
        .collect();
    let energy = |a: usize, e: usize, by: f64| {
        let mut p = problem.clone();
        p.nuclei[a].1[e] += by;
        for (sh, &o) in p.basis.shells.iter_mut().zip(&owner) {
            if o == a {
                sh.centre[e] += by;
            }
        }
        let (atoms, egrid) = coulomb_grids(&p, spec);
        poisson::GridCoulomb::new(&p.basis, &atoms, egrid, spec).build(&p.basis, d).1
    };
    (0..na).map(|a| {
        let mut g = [0.0; 3];
        for e in 0..3 {
            g[e] = (energy(a, e, step) - energy(a, e, -step)) / (2.0 * step);
        }
        g
    }).collect()
}

/// How far from orthonormal the basis the purification works in may be, and
/// how far from a projector what it finds there.
const ORTHONORMAL: f64 = 1e-6;

/// The inverse factor and `max |Z^T S Z - I|`. Each method's own residual is
/// not comparable with the other's (Newton-Schulz checks `Z Y` with `Y` near
/// `S^(1/2)`, which amplifies round-off once; `Z^T S Z` amplifies it twice, so
/// a nearly dependent basis shows a floor near `eps / mu`), so the gate is on
/// this one measure, at 1e-6: below it the purified density's electron count
/// and energy are unaffected at the solver's tolerance, which
/// `tests/linear.rs` and `examples/linear_compare.rs` check against the dense
/// solver.
///
/// Where redundant directions are left out, `Z^T S Z` is held to the projector
/// onto the rest instead of to the identity.
fn inverse_factor_checked(dense: &Matrix, s: &Sparse, settings: &Settings) -> (Orthonormal, purify::Iterated, f64) {
    let eye = Sparse::identity(&s.layout);
    let mut spaces = None;
    let (mut dropped, mut smallest) = (0, 0.0);
    let (z, it) = match settings.inverse {
        Inverse::NewtonSchulz => purify::inverse_sqrt_with(s, settings.product(), settings.max_steps),
        Inverse::Recursive => inverse::factor(s, settings.product(), settings.max_steps),
        Inverse::WithoutRedundant(least) => {
            let (z, kept, values) = without_redundant(dense, least);
            dropped = values.iter().filter(|v| **v < least).count();
            smallest = values.first().copied().unwrap_or(0.0);
            if std::env::var_os("PHYS_PROFILE").is_some() {
                let near = |lo: f64, hi: f64| values.iter().filter(|v| **v >= lo && **v < hi).count();
                eprintln!("  overlap: {dropped} of {} directions left out below {least:.0e}; eigenvalues {smallest:.2e} to {:.2e}, {} within a factor of 2 of the threshold", values.len(), values.last().copied().unwrap_or(0.0), near(0.5 * least, 2.0 * least));
            }
            let kept = Sparse::from_dense(&kept, &s.layout, 0.0);
            if dropped > 0 {
                let out = eye.combine(1.0, &kept, -1.0, 0.0);
                spaces = Some((kept, out));
            }
            (Sparse::from_dense(&z, &s.layout, 0.0), purify::Iterated { steps: 1, products: 0, residual: 0.0 })
        }
    };
    let zt = z.transpose();
    let target = spaces.as_ref().map_or(&eye, |(kept, _)| kept);
    let whitening = target.combine(1.0, &zt.mul(s, 0.0).mul(&z, 0.0), -1.0, 0.0).largest();
    assert!(whitening < ORTHONORMAL, "the overlap's inverse factor ({:?}) leaves Z^T S Z off the identity by {whitening:.1e}: the basis is too nearly dependent for this solver", settings.inverse);
    (Orthonormal { z, zt, spaces, dropped, smallest }, it, whitening)
}

/// `V v^(-1/2) V^T` and `V V^T` over the eigenvectors of `s` with eigenvalue at
/// least `least`, and all the eigenvalues, ascending.
fn without_redundant(s: &Matrix, least: f64) -> (Matrix, Matrix, Vec<f64>) {
    use super::linalg::{eigh, product_nt};
    let n = s.n;
    let (values, vectors) = eigh(s);
    let first = values.iter().take_while(|v| **v < least).count();
    let m = n - first;
    // The kept vectors as n rows of m, and scaled by v^(-1/4) so that the
    // product with its own transpose is symmetric to the bit.
    let mut v = vec![0.0; n * m];
    let mut w = vec![0.0; n * m];
    for i in 0..n {
        for k in 0..m {
            let x = vectors.a[i * n + first + k];
            v[i * m + k] = x;
            w[i * m + k] = x / values[first + k].sqrt().sqrt();
        }
    }
    let (mut z, mut kept) = (Matrix::zeros(n), Matrix::zeros(n));
    product_nt(&w, &w, n, n, m, &mut z.a);
    product_nt(&v, &v, n, n, m, &mut kept.a);
    (z, kept, values)
}

/// The grid Coulomb's settings in a checkpoint key, written as they were
/// before `density_cutoff` existed, so that saved checkpoints still match.
/// The solve's cutoff is keyed on its own, and only when it is not the
/// default.
struct PoissonKey(Option<poisson::PoissonSpec>);

impl std::fmt::Debug for PoissonKey {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.0 {
            None => write!(f, "None"),
            Some(s) => write!(f, "Some(PoissonSpec {{ radial: {:?}, theta: {:?}, lmax: {:?}, matrix_radial: {:?}, skip: {:?} }})", s.radial, s.theta, s.lmax, s.matrix_radial, s.skip),
        }
    }
}
