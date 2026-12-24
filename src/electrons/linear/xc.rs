//! The exchange-correlation build with its density and matrix sums screened,
//! the way `poisson`'s `PoissonSpec::skip` screens the grid Coulomb's
//! (owner's request of 2026-12-06).
//!
//! What it is for, measured first (`runs/e8f/hogg/xc-reach.md`): on the
//! engine's basis a grid point still sees 76% of all functions at 16 waters,
//! because most shells reach 20-40 bohr, so no screen makes this build local
//! there. Screening it is a constant factor, about 15% of the work at 1e-8 on
//! the reach alone, and more where the density matrix is small between distant
//! functions, which the density screen also uses. It does not change the
//! exponent; the basis does.
//!
//! With `skip` zero nothing is left out, and this is the build both solvers
//! use: `scf::exchange_correlation` calls it. It replaced the point-by-point
//! organisation now kept as `scf::exchange_correlation_reference`, to the last
//! bit (`tests/linear.rs`), because it was a third faster with nothing
//! screened: two waters 2.02 s against 3.24 s on four cores, 7.6 s against 10.0
//! s on one (`examples/xc_compare.rs`), while executing about 13% more
//! instructions under callgrind, so the gain is in how memory is used and its
//! cause was not pinned down (owner's decision of 2026-12-06 to adopt it).
//! With `skip` set, each batch of points screens its **density** sums: `G_i`
//! is the largest of `|phi_i|` and each component of `grad phi_i` over the
//! batch's points, and function `i` can add at most
//! `r_i = G_i sum_j (|Da_ij| + |Db_ij|) G_j` from each side of the double sum.
//! Leaving out a set whose `r_i` add to at most `skip / 2` moves each spin's
//! density by at most `skip` and each component of its gradient by at most
//! `2 skip`, at every point. The smallest are left out first.
//!
//! **The matrix sum is not screened, and must not be.** A first version also
//! left out of each batch's matrix every function whose contribution
//! Cauchy-Schwarz bounds below `skip`, which moves no element by more than
//! `skip` per batch, and passed every bound on water's converged density.
//! In the solve it diverged: one water at 1e-6 went from -76.29 to -22.59
//! hartree in one step and never came back, two waters likewise, while the
//! density screen alone converged normally. The basis is nearly dependent (the
//! overlap's smallest eigenvalue is 3.0e-9 on one water and 2.9e-9 on two), so
//! the purification works along combinations with coefficients near
//! `1 / sqrt(3e-9)`, and an error in matrix elements that no potential could
//! make is amplified by about `1 / 3e-9` there. A matrix that is the matrix of
//! some potential (here the potential of the screened density) cannot be: its
//! value on any normalised combination is bounded by the potential. The grid
//! Coulomb's `PoissonSpec::skip` screens its matrix the same way and its 1e-6
//! run on four waters settled in a different, lower state (`grid-coulomb.md`).
//!
//! The functional is not linear in the density, so the energy's error is not
//! bounded by the density's; it is measured (`tests/linear.rs`,
//! `runs/e8f/hogg`).

use super::super::basis::Basis;
use super::super::functional::{evaluate, Functional};
use super::super::linalg::{product_nt, product_nt_upper, transpose, DensityFactor, Matrix};
use super::super::values;
use super::super::scf::{parallel_interleaved, Batches};
use super::poisson::Work;

/// Below this total density a point is left out, as in the dense build.
const EMPTY: f64 = 1e-14;

/// One batch's basis values and gradients: `phi`, `gx`, `gy`, `gz`, each
/// `points x k`.
struct Values {
    phi: Vec<f64>,
    g: [Vec<f64>; 3],
}

fn batch_values(basis: &Basis, batches: &Batches, bi: usize, k: usize, grad: bool) -> Values {
    let pts = &batches.batches[bi].0;
    let b = pts.len();
    let (phi, mut g) = batches.by_point(basis, bi, grad);
    if !grad {
        g.iter_mut().for_each(|x| x.resize(b * k, 0.0));
    }
    Values { phi, g }
}

/// The functions a batch keeps in its density sums (see the module comment).
fn density_keep(v: &Values, np: usize, k: usize, funcs: &[usize], da: &Matrix, db: &Matrix, n: usize, grad: bool, skip: f64) -> Vec<usize> {
    let mut big = vec![0.0f64; k];
    for p in 0..np {
        for i in 0..k {
            let q = p * k + i;
            let mut m = v.phi[q].abs();
            if grad {
                m = m.max(v.g[0][q].abs()).max(v.g[1][q].abs()).max(v.g[2][q].abs());
            }
            big[i] = big[i].max(m);
        }
    }
    let mut r: Vec<(f64, usize)> = (0..k)
        .map(|i| {
            let row: f64 = (0..k).map(|j| (da.a[funcs[i] * n + funcs[j]].abs() + db.a[funcs[i] * n + funcs[j]].abs()) * big[j]).sum();
            (big[i] * row, i)
        })
        .collect();
    r.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut dropped = 0.0;
    let mut cut = 0;
    while cut < k && dropped + r[cut].0 <= 0.5 * skip {
        dropped += r[cut].0;
        cut += 1;
    }
    let mut keep: Vec<usize> = r[cut..].iter().map(|x| x.1).collect();
    keep.sort_unstable();
    keep
}

/// `x` restricted to the columns `keep` of its `k`, row by row.
fn columns(x: &[f64], rows: usize, k: usize, keep: &[usize]) -> Vec<f64> {
    let kk = keep.len();
    let mut out = vec![0.0; rows * kk];
    for p in 0..rows {
        for (c, &i) in keep.iter().enumerate() {
            out[p * kk + c] = x[p * k + i];
        }
    }
    out
}

/// Each spin's density and gradient at a batch's points, over the kept
/// functions: `(rho, [gx, gy, gz])` per spin per point.
#[allow(clippy::too_many_arguments)]
fn batch_density(v: &Values, np: usize, k: usize, funcs: &[usize], dms: [&Matrix; 2], spins: usize, n: usize, grad: bool, keep: &[usize], factors: [Option<&DensityFactor>; 2]) -> Vec<[(f64, [f64; 3]); 2]> {
    let kk = keep.len();
    let phi = columns(&v.phi, np, k, keep);
    let g: Vec<Vec<f64>> = if grad { (0..3).map(|d| columns(&v.g[d], np, k, keep)).collect() } else { Vec::new() };
    let mut out = vec![[(0.0, [0.0; 3]); 2]; np];
    for s in 0..spins {
        let x = match factors[s].filter(|f| f.fits(kk)) {
            Some(f) => {
                let kfuncs: Vec<usize> = keep.iter().map(|&ki| funcs[ki]).collect();
                let ls = f.rows(&kfuncs);
                f.x(&f.project(&phi, np, &ls), np, &ls)
            }
            None => {
                let mut sub = vec![0.0; kk * kk];
                for (i, &ki) in keep.iter().enumerate() {
                    for (j, &kj) in keep.iter().enumerate() {
                        sub[i * kk + j] = dms[s].a[funcs[ki] * n + funcs[kj]];
                    }
                }
                let mut x = vec![0.0; np * kk];
                product_nt(&phi, &sub, np, kk, kk, &mut x);
                x
            }
        };
        let dotk = |u: &[f64], w: &[f64]| u.iter().zip(w).map(|(a, b)| a * b).sum::<f64>();
        for p in 0..np {
            let r = p * kk..p * kk + kk;
            let rho = dotk(&phi[r.clone()], &x[r.clone()]);
            let mut gr = [0.0; 3];
            if grad {
                for d in 0..3 {
                    gr[d] = 2.0 * dotk(&g[d][r.clone()], &x[r.clone()]);
                }
            }
            out[p][s] = (rho, gr);
        }
    }
    out
}

/// `sum_p (phi_m A_n + A_m phi_n)` over the kept functions, `k' x k'`.
fn batch_matrix(phi: &[f64], a: &[f64], np: usize, k: usize, keep: &[usize]) -> Vec<f64> {
    let kk = keep.len();
    let phi = columns(phi, np, k, keep);
    let a = columns(a, np, k, keep);
    let mut phit = vec![0.0; kk * np];
    transpose(&phi, np, kk, &mut phit);
    let mut at = vec![0.0; kk * np];
    transpose(&a, np, kk, &mut at);
    let mut m = vec![0.0; kk * kk];
    product_nt(&phit, &at, kk, kk, np, &mut m);
    let mut out = vec![0.0; kk * kk];
    for i in 0..kk {
        for j in 0..kk {
            out[i * kk + j] = m[i * kk + j] + m[j * kk + i];
        }
    }
    out
}

/// One batch: its energy, the two spins' blocks over all its functions, and
/// how many functions the density sums kept of how many.
#[allow(clippy::too_many_arguments)]
#[allow(clippy::too_many_arguments)]
fn batch(basis: &Basis, batches: &Batches, bi: usize, f: Functional, da: &Matrix, db: &Matrix, same: bool, skip: f64, factors: [Option<&DensityFactor>; 2]) -> (f64, [Vec<f64>; 2], (usize, usize)) {
    let (pts, ws, funcs, _) = &batches.batches[bi];
    // The density matrix's own size: in a periodic box the values come from an
    // extended basis of images (`linear::periodic::BoxBasis`) whose functions
    // map back onto the cell's, so `basis.size` is larger than the matrices.
    let n = da.n;
    let k = funcs.len();
    let np = pts.len();
    let grad = f.needs_gradient();
    let spins = if same { 1 } else { 2 };
    let v = batch_values(basis, batches, bi, k, grad);
    let dkeep = if skip > 0.0 { density_keep(&v, np, k, funcs, da, db, n, grad, skip) } else { (0..k).collect() };
    let dens = batch_density(&v, np, k, funcs, [da, db], spins, n, grad, &dkeep, factors);
    let mut exc = 0.0;
    let mut resp = [vec![0.0; np * k], vec![0.0; np * k]];
    for p in 0..np {
        let (ra, ga) = dens[p][0];
        let (rb, gb) = if same { dens[p][0] } else { dens[p][1] };
        if ra + rb < EMPTY {
            continue;
        }
        let dot = |u: [f64; 3], w: [f64; 3]| u[0] * w[0] + u[1] * w[1] + u[2] * w[2];
        let (e, de) = evaluate(f, ra, rb, dot(ga, ga), dot(ga, gb), dot(gb, gb));
        let w = ws[p];
        exc += w * e;
        let wa = [2.0 * de[2] * ga[0] + de[3] * gb[0], 2.0 * de[2] * ga[1] + de[3] * gb[1], 2.0 * de[2] * ga[2] + de[3] * gb[2]];
        let wb = [2.0 * de[4] * gb[0] + de[3] * ga[0], 2.0 * de[4] * gb[1] + de[3] * ga[1], 2.0 * de[4] * gb[2] + de[3] * ga[2]];
        for (s, (vr, wv)) in [(de[0], wa), (de[1], wb)].iter().enumerate().take(spins) {
            for i in 0..k {
                let q = p * k + i;
                let mut a = 0.5 * vr * v.phi[q];
                if grad {
                    a += wv[0] * v.g[0][q] + wv[1] * v.g[1][q] + wv[2] * v.g[2][q];
                }
                resp[s][q] = w * a;
            }
        }
    }
    let all: Vec<usize> = (0..k).collect();
    let va = batch_matrix(&v.phi, &resp[0], np, k, &all);
    let vb = if same { va.clone() } else { batch_matrix(&v.phi, &resp[1], np, k, &all) };
    (exc, [va, vb], (k, dkeep.len()))
}

/// Exchange-correlation energy and the two spin potentials' matrices, with
/// each batch's density sums screened at `skip`, and the share of the density
/// work kept. `skip` zero leaves nothing out: it is `scf::exchange_correlation`.
///
/// Never through the density factor: this is the build the dense solver uses
/// (`scf::exchange_correlation`), and it stays its reference to the bit.
/// The linear solver calls [`exchange_correlation_factored`] with its own
/// `density_cutoff`.
pub fn exchange_correlation_screened(basis: &Basis, batches: &Batches, f: Functional, da: &Matrix, db: &Matrix, skip: f64) -> (f64, Matrix, Matrix, Work) {
    exchange_correlation_factored(basis, batches, f, da, db, skip, 0.0)
}

/// [`exchange_correlation_screened`] with the density sums computed through
/// each spin's factor (`linalg::DensityFactor`) at `cutoff`, wherever it is
/// thinner than half a batch's kept functions. Zero computes them from the
/// density matrices directly.
pub fn exchange_correlation_factored(basis: &Basis, batches: &Batches, f: Functional, da: &Matrix, db: &Matrix, skip: f64, cutoff: f64) -> (f64, Matrix, Matrix, Work) {
    // The density matrix's own size: in a periodic box the values come from an
    // extended basis of images (`linear::periodic::BoxBasis`) whose functions
    // map back onto the cell's, so `basis.size` is larger than the matrices.
    let n = da.n;
    let work = &batches.batches;
    let same = da.a == db.a;
    let fa = DensityFactor::of(da, cutoff);
    let fb = if same { None } else { DensityFactor::of(db, cutoff) };
    let factors = [fa.as_ref(), if same { fa.as_ref() } else { fb.as_ref() }];
    let run = |indices: &mut dyn Iterator<Item = usize>| {
        let mut va = Matrix::zeros(n);
        let mut vb = Matrix::zeros(n);
        let mut exc = 0.0;
        let mut dw = Work::default();
        for bi in indices {
            let funcs = &work[bi].2;
            if funcs.is_empty() {
                continue;
            }
            let (e, [a, b], (k, kd)) = batch(basis, batches, bi, f, da, db, same, skip, factors);
            exc += e;
            dw.full += (k * k) as f64;
            dw.kept += (kd * kd) as f64;
            for (i, &fi) in funcs.iter().enumerate() {
                for (j, &fj) in funcs.iter().enumerate() {
                    va.a[fi * n + fj] += a[i * k + j];
                    vb.a[fi * n + fj] += b[i * k + j];
                }
            }
        }
        (exc, va, vb, dw)
    };
    let parts = parallel_interleaved(work.len(), &run);
    let mut va = Matrix::zeros(n);
    let mut vb = Matrix::zeros(n);
    let mut exc = 0.0;
    let mut dw = Work::default();
    // Summed in a fixed order, so the result does not depend on scheduling.
    for (e, a, b, d) in parts {
        exc += e;
        dw.full += d.full;
        dw.kept += d.kept;
        for q in 0..n * n {
            va.a[q] += a.a[q];
            vb.a[q] += b.a[q];
        }
    }
    (exc, va, vb, dw)
}

/// How many parts a matrix summed over batches is made in. Fixed by the
/// matrix's size and not by the machine, so that the sum is the same whatever
/// the number of threads; many divisors, so that threads share them evenly;
/// fewer for a large matrix, each part being one.
fn parts(n: usize) -> usize {
    match n {
        0..2000 => 24,
        2000..3000 => 12,
        _ => 8,
    }
}

/// `M + M^T`, `M` the sum of `into(batch, M)` over `batches` batches, each
/// part's in order and then the parts', with whatever else a part gives.
pub(super) fn summed_over_batches<T: Send>(n: usize, batches: usize, into: &(dyn Fn(&mut dyn Iterator<Item = usize>, &mut Matrix) -> T + Sync)) -> (Matrix, Vec<T>) {
    let parts = parts(n).min(batches.max(1));
    let done = parallel_interleaved(parts, &|it: &mut dyn Iterator<Item = usize>| {
        it.map(|part| {
            let mut m = Matrix::zeros(n);
            let given = into(&mut (part..batches).step_by(parts), &mut m);
            (part, m, given)
        }).collect::<Vec<_>>()
    });
    let mut done: Vec<(usize, Matrix, T)> = done.into_iter().flatten().collect();
    done.sort_by_key(|x| x.0);
    let (made, given): (Vec<Matrix>, Vec<T>) = done.into_iter().map(|x| (x.1, x.2)).unzip();
    // Row by row, the parts added in order and the transpose with them.
    let rows = parallel_interleaved(n, &|it: &mut dyn Iterator<Item = usize>| {
        it.map(|i| {
            let mut row = vec![0.0; n];
            for m in &made {
                for (to, x) in row.iter_mut().zip(&m.a[i * n..(i + 1) * n]) {
                    *to += x;
                }
            }
            (i, row)
        }).collect::<Vec<_>>()
    });
    let mut out = Matrix::zeros(n);
    for (i, row) in rows.into_iter().flatten() {
        out.a[i * n..(i + 1) * n].copy_from_slice(&row);
    }
    for i in 0..n {
        for j in 0..=i {
            let v = out.a[i * n + j] + out.a[j * n + i];
            (out.a[i * n + j], out.a[j * n + i]) = (v, v);
        }
    }
    (out, given)
}

/// Adds a batch's block, `k` functions square, into the matrix: `funcs` in
/// their runs of consecutive ones, so that a run is added at once. With
/// `upper` only the block's upper triangle is taken, its diagonal halved: a
/// symmetric block for a sum that its transpose is added to.
pub(super) fn add_block(m: &mut Matrix, funcs: &[usize], block: &[f64], upper: bool) {
    let (n, k) = (m.n, funcs.len());
    let mut runs: Vec<(usize, usize)> = Vec::new();
    for i in 0..k {
        match runs.last_mut() {
            Some(r) if funcs[i] == funcs[i - 1] + 1 => r.1 = i + 1,
            _ => runs.push((i, i + 1)),
        }
    }
    for i in 0..k {
        let row = &block[i * k..(i + 1) * k];
        let to = &mut m.a[funcs[i] * n..(funcs[i] + 1) * n];
        let from = if upper {
            to[funcs[i]] += 0.5 * row[i];
            i + 1
        } else {
            0
        };
        for &(a, b) in &runs {
            let a = a.max(from);
            if a < b {
                for (t, x) in to[funcs[a]..funcs[a] + b - a].iter_mut().zip(&row[a..b]) {
                    *t += x;
                }
            }
        }
    }
}

/// What the functional and the densities have at the points of any batch.
struct Here<'a> {
    f: Functional,
    /// One density, or two where the spins differ, with their factors.
    d: Vec<&'a Matrix>,
    factors: Vec<Option<DensityFactor>>,
    also: Option<&'a [f64]>,
}

impl<'a> Here<'a> {
    fn new(f: Functional, da: &'a Matrix, db: &'a Matrix, cutoff: f64, also: Option<&'a [f64]>) -> Here<'a> {
        let d = if da.a == db.a { vec![da] } else { vec![da, db] };
        let factors = d.iter().map(|d| DensityFactor::of(d, cutoff)).collect();
        Here { f, d, factors, also }
    }

    /// The slopes of a spin's potential at a batch's points, weighted, and the
    /// batch's energy added to `exc`, from the functions' values and gradients
    /// by function; `turned` and `x` are working space of their size.
    #[allow(clippy::too_many_arguments)]
    fn of(&self, phi: &[f64], gr: &[Vec<f64>; 3], funcs: &[usize], np: usize, turned: &mut [f64], x: &mut [f64], ws: &[f64], indices: &[usize], spin: usize, exc: &mut f64) -> [Vec<f64>; 4] {
        let k = funcs.len();
        let n = self.d[0].n;
        transpose(phi, k, np, turned);
        // Each spin's density and gradient at the points.
        let dens: Vec<[Vec<f64>; 4]> = self.d.iter().zip(&self.factors).map(|(d, factor)| {
            if let Some(l) = factor.as_ref().filter(|l| l.fits(k)) {
                let ls = l.rows(funcs);
                product_nt(&ls, &l.project(turned, np, &ls), k, np, l.r, x);
            } else {
                let sub: Vec<f64> = funcs.iter().flat_map(|&i| funcs.iter().map(move |&j| d.a[i * n + j])).collect();
                product_nt(&sub, turned, k, np, k, x);
            }
            let against = |v: &[f64], twice: f64| {
                let mut sum = vec![0.0; np];
                for (v, x) in v.chunks_exact(np).zip(x.chunks_exact(np)) {
                    for ((s, v), x) in sum.iter_mut().zip(v).zip(x) {
                        *s += v * x;
                    }
                }
                sum.iter_mut().for_each(|s| *s *= twice);
                sum
            };
            let g = |e: usize| if self.f.needs_gradient() { against(&gr[e], 2.0) } else { vec![0.0; np] };
            [against(phi, 1.0), g(0), g(1), g(2)]
        }).collect();
        // This spin's slopes at each point, weighted: against the
        // density (half, the transpose adding the other) and against
        // its gradient.
        let mut slopes = [vec![0.0; np], vec![0.0; np], vec![0.0; np], vec![0.0; np]];
        for (p, &w) in ws.iter().enumerate() {
            if let Some(v) = self.also {
                slopes[0][p] = 0.5 * w * v[indices[p]];
            }
            let at = |s: usize| (dens[s][0][p], [dens[s][1][p], dens[s][2][p], dens[s][3][p]]);
            let ((ra, ga), (rb, gb)) = (at(0), at(self.d.len() - 1));
            if ra + rb < EMPTY {
                continue;
            }
            let dot = |u: [f64; 3], w: [f64; 3]| u[0] * w[0] + u[1] * w[1] + u[2] * w[2];
            let (e, de) = evaluate(self.f, ra, rb, dot(ga, ga), dot(ga, gb), dot(gb, gb));
            *exc += w * e;
            let (vr, own, mine, other) = if spin == 0 { (de[0], de[2], ga, gb) } else { (de[1], de[4], gb, ga) };
            slopes[0][p] += 0.5 * w * vr;
            for e in 0..3 {
                slopes[e + 1][p] = w * (2.0 * own * mine[e] + de[3] * other[e]);
            }
        }
        slopes
    }
}

/// The slopes of each spin's exchange-correlation potential at every point of
/// the grid (`follow::Slopes`), with `also` added, and the energy: the first half of
/// [`exchange_correlation_and`], whose second is [`matrix_of_slopes`].
pub fn slopes(basis: &Basis, batches: &Batches, points: usize, f: Functional, da: &Matrix, db: &Matrix, cutoff: f64, also: Option<&[f64]>) -> (f64, Vec<[Vec<f64>; 4]>) {
    let here = Here::new(f, da, db, cutoff, also);
    let spins = here.d.len();
    let done = parallel_interleaved(batches.batches.len(), &|it: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        let (mut phi, mut turned, mut x) = (Vec::new(), Vec::new(), Vec::new());
        let mut gr: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for bi in it {
            let (pts, ws, funcs, shells) = &batches.batches[bi];
            let (k, np) = (funcs.len(), pts.len());
            if k == 0 {
                continue;
            }
            for v in [&mut phi, &mut turned, &mut x].into_iter().chain(&mut gr) {
                v.resize(k * np, 0.0);
            }
            let [gx, gy, gz] = &mut gr;
            values::over_points(basis, shells, batches.folds.as_ref().map(|f| &f[bi][..]), pts, &mut phi, f.needs_gradient().then_some([gx, gy, gz]));
            let mut exc = [0.0; 2];
            let of: Vec<[Vec<f64>; 4]> = (0..spins).map(|spin| here.of(&phi, &gr, funcs, np, &mut turned, &mut x, ws, &batches.indices[bi], spin, &mut exc[spin])).collect();
            out.push((bi, exc[0], of));
        }
        out
    });
    let mut done: Vec<_> = done.into_iter().flatten().collect();
    done.sort_by_key(|x| x.0);
    let mut out = vec![[vec![0.0; points], vec![0.0; points], vec![0.0; points], vec![0.0; points]]; spins];
    let mut exc = 0.0;
    for (bi, e, of) in done {
        exc += e;
        for (out, of) in out.iter_mut().zip(&of) {
            for (out, of) in out.iter_mut().zip(of) {
                for (&i, x) in batches.indices[bi].iter().zip(of) {
                    out[i] = *x;
                }
            }
        }
    }
    (exc, out)
}

/// The matrix of a potential given by its slopes (`follow::Slopes`); without
/// `gradient`, of a local one, whose last three are not read.
pub fn matrix_of_slopes(basis: &Basis, batches: &Batches, slopes: &[Vec<f64>; 4], n: usize, gradient: bool) -> Matrix {
    summed_over_batches(n, batches.batches.len(), &|it, m| {
        let (mut phi, mut a, mut block) = (Vec::new(), Vec::new(), Vec::new());
        let mut gr: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for bi in it {
            let (pts, _, funcs, shells) = &batches.batches[bi];
            let (k, np) = (funcs.len(), pts.len());
            if k == 0 {
                continue;
            }
            for v in [&mut phi, &mut a].into_iter().chain(&mut gr) {
                v.resize(k * np, 0.0);
            }
            block.resize(k * k, 0.0);
            let [gx, gy, gz] = &mut gr;
            values::over_points(basis, shells, batches.folds.as_ref().map(|f| &f[bi][..]), pts, &mut phi, gradient.then_some([gx, gy, gz]));
            let s: [Vec<f64>; 4] = std::array::from_fn(|c| if c == 0 || gradient { batches.indices[bi].iter().map(|&i| slopes[c][i]).collect() } else { Vec::new() });
            weigh(&mut a, &phi, &gr, &s, np, gradient);
            if gradient {
                product_nt(&phi, &a, k, k, np, &mut block);
            } else {
                // Symmetric: half of it, twice.
                product_nt_upper(&phi, &a, k, np, &mut block);
                block.iter_mut().for_each(|x| *x *= 2.0);
            }
            add_block(m, funcs, &block, !gradient);
        }
    }).0
}

/// `a_i(p) = s_0(p) phi_i(p) + s(p) . grad phi_i(p)`, by function.
fn weigh(a: &mut [f64], phi: &[f64], gr: &[Vec<f64>; 3], s: &[Vec<f64>; 4], np: usize, gradient: bool) {
    for (i, a) in a.chunks_exact_mut(np).enumerate() {
        let row = i * np..(i + 1) * np;
        for ((a, v), s) in a.iter_mut().zip(&phi[row.clone()]).zip(&s[0]) {
            *a = v * s;
        }
        if gradient {
            for (g, s) in gr.iter().zip(&s[1..]) {
                for ((a, v), s) in a.iter_mut().zip(&g[row.clone()]).zip(s) {
                    *a += v * s;
                }
            }
        }
    }
}

/// Exchange-correlation energy and the two spin potentials' matrices, the
/// linear solver's way: the densities through their factors to `cutoff`
/// (`linalg::DensityFactor`, or the density matrix itself where a batch does not
/// gain), everything by function, and one product a batch. The numbers are
/// [`exchange_correlation_factored`]'s to rounding.
///
/// `also` is a local potential at the grid's points to be added to both spins'
/// matrices: another term on the same grid then costs no product of its own.
pub fn exchange_correlation_and(basis: &Basis, batches: &Batches, f: Functional, da: &Matrix, db: &Matrix, cutoff: f64, also: Option<&[f64]>) -> (f64, Matrix, Matrix) {
    let n = da.n;
    let grad = f.needs_gradient();
    let here = Here::new(f, da, db, cutoff, also);
    let same = here.d.len() == 1;
    // One spin's matrix at a time, both spins' densities each time where they
    // differ: the products are what costs.
    let of = |spin: usize| {
        let (v, e) = summed_over_batches(n, batches.batches.len(), &|it, m| {
            let mut exc = 0.0;
            let (mut phi, mut turned, mut x, mut a, mut block) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
            let mut gr: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            for bi in it {
                let (pts, ws, funcs, shells) = &batches.batches[bi];
                let (k, np) = (funcs.len(), pts.len());
                if k == 0 {
                    continue;
                }
                for v in [&mut phi, &mut turned, &mut x, &mut a].into_iter().chain(&mut gr) {
                    v.resize(k * np, 0.0);
                }
                block.resize(k * k, 0.0);
                let [gx, gy, gz] = &mut gr;
                values::over_points(basis, shells, batches.folds.as_ref().map(|f| &f[bi][..]), pts, &mut phi, grad.then_some([gx, gy, gz]));
                let slopes = here.of(&phi, &gr, funcs, np, &mut turned, &mut x, ws, &batches.indices[bi], spin, &mut exc);
                weigh(&mut a, &phi, &gr, &slopes, np, grad);
                product_nt(&phi, &a, k, k, np, &mut block);
                add_block(m, funcs, &block, false);
            }
            exc
        });
        (e.iter().sum::<f64>(), v)
    };
    let (exc, va) = of(0);
    let vb = if same { va.clone() } else { of(1).1 };
    (exc, va, vb)
}

/// Each spin's density and gradient at every point of the grid `batches` was
/// built from, screened at `skip` exactly as the build screens them:
/// `[(rho, grad rho); 2]` per point. For checking the density screen's bound.
pub fn density_screened(basis: &Basis, batches: &Batches, f: Functional, da: &Matrix, db: &Matrix, points: usize, skip: f64) -> Vec<[(f64, [f64; 3]); 2]> {
    // The density matrix's own size: in a periodic box the values come from an
    // extended basis of images (`linear::periodic::BoxBasis`) whose functions
    // map back onto the cell's, so `basis.size` is larger than the matrices.
    let n = da.n;
    let grad = f.needs_gradient();
    let mut out = vec![[(0.0, [0.0; 3]); 2]; points];
    for (bi, (pts, _, funcs, _)) in batches.batches.iter().enumerate() {
        let k = funcs.len();
        let np = pts.len();
        let v = batch_values(basis, batches, bi, k, grad);
        let keep = if skip > 0.0 { density_keep(&v, np, k, funcs, da, db, n, grad, skip) } else { (0..k).collect() };
        let dens = batch_density(&v, np, k, funcs, [da, db], 2, n, grad, &keep, [None, None]);
        for (p, d) in dens.into_iter().enumerate() {
            out[batches.indices[bi][p]] = d;
        }
    }
    out
}
