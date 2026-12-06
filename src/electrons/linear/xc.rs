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
//! With `skip` zero this is `scf::exchange_correlation` itself, called
//! unchanged, so the default arithmetic is the dense solver's to the last bit.
//! With `skip` set, each batch of points makes two cuts:
//!
//! - **The density.** `G_i` is the largest of `|phi_i|` and each component of
//!   `grad phi_i` over the batch's points, and function `i` can add at most
//!   `r_i = G_i sum_j (|Da_ij| + |Db_ij|) G_j` from each side of the double sum.
//!   Leaving out a set whose `r_i` add to at most `skip / 2` moves each spin's
//!   density by at most `skip` and each component of its gradient by at most
//!   `2 skip`, at every point. The smallest are left out first.
//! - **The matrix.** The batch adds `sum_p (phi_m A_n + A_m phi_n)` to element
//!   `(m, n)`, `A` the functional's weighted response. With `s_m` and `t_m` the
//!   norms over the batch's points of `phi_m` and of `A_m` (the larger over the
//!   two spins), Cauchy-Schwarz bounds that by `s_m t_n + t_m s_n`, so leaving
//!   out every `m` with `s_m T + t_m S < skip` (`S`, `T` the largest) moves no
//!   element by more than `skip` in this batch.
//!
//! The functional is not linear in the density, so the energy's error is not
//! bounded by these; it is measured (`tests/linear.rs`, `runs/e8f/hogg`).

use super::super::basis::Basis;
use super::super::functional::{evaluate, Functional};
use super::super::linalg::{product_nt, transpose, Matrix};
use super::super::scf::{exchange_correlation, parallel_interleaved, Batches};
use super::super::values::at_shells;
use super::poisson::Work;

/// Below this total density a point is left out, as in the dense build.
const EMPTY: f64 = 1e-14;

/// One batch's basis values and gradients: `phi`, `gx`, `gy`, `gz`, each
/// `points x k`.
struct Values {
    phi: Vec<f64>,
    g: [Vec<f64>; 3],
}

fn values(basis: &Basis, pts: &[[f64; 3]], k: usize, shells: &[usize], grad: bool) -> Values {
    let b = pts.len();
    let mut phi = vec![0.0; b * k];
    let mut g = [vec![0.0; b * k], vec![0.0; b * k], vec![0.0; b * k]];
    let mut g3 = vec![0.0; 3 * k];
    for (p, pt) in pts.iter().enumerate() {
        at_shells(basis, shells, *pt, &mut phi[p * k..p * k + k], if grad { Some(&mut g3) } else { None });
        if grad {
            for i in 0..k {
                for d in 0..3 {
                    g[d][p * k + i] = g3[3 * i + d];
                }
            }
        }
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

/// The functions a batch keeps in its matrix sum, from `phi` and the response
/// `a` of each spin, all `points x k` (see the module comment).
fn matrix_keep(phi: &[f64], a: &[&[f64]], np: usize, k: usize, skip: f64) -> Vec<usize> {
    let norm = |x: &[f64], i: usize| (0..np).map(|p| x[p * k + i] * x[p * k + i]).sum::<f64>().sqrt();
    let s: Vec<f64> = (0..k).map(|i| norm(phi, i)).collect();
    let t: Vec<f64> = (0..k).map(|i| a.iter().map(|x| norm(x, i)).fold(0.0, f64::max)).collect();
    let big_s = s.iter().cloned().fold(0.0, f64::max);
    let big_t = t.iter().cloned().fold(0.0, f64::max);
    (0..k).filter(|&i| s[i] * big_t + t[i] * big_s >= skip).collect()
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
fn batch_density(v: &Values, np: usize, k: usize, funcs: &[usize], dms: [&Matrix; 2], spins: usize, n: usize, grad: bool, keep: &[usize]) -> Vec<[(f64, [f64; 3]); 2]> {
    let kk = keep.len();
    let phi = columns(&v.phi, np, k, keep);
    let g: Vec<Vec<f64>> = if grad { (0..3).map(|d| columns(&v.g[d], np, k, keep)).collect() } else { Vec::new() };
    let mut out = vec![[(0.0, [0.0; 3]); 2]; np];
    for s in 0..spins {
        let mut sub = vec![0.0; kk * kk];
        for (i, &ki) in keep.iter().enumerate() {
            for (j, &kj) in keep.iter().enumerate() {
                sub[i * kk + j] = dms[s].a[funcs[ki] * n + funcs[kj]];
            }
        }
        let mut x = vec![0.0; np * kk];
        product_nt(&phi, &sub, np, kk, kk, &mut x);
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

/// One batch: its energy, the two spins' blocks over the matrix's kept
/// functions, those functions, and the work each sum kept.
fn batch(basis: &Basis, f: Functional, da: &Matrix, db: &Matrix, same: bool, pts: &[[f64; 3]], ws: &[f64], funcs: &[usize], shells: &[usize], skip: f64) -> (f64, [Vec<f64>; 2], Vec<usize>, (usize, usize, usize)) {
    let n = basis.size;
    let k = funcs.len();
    let np = pts.len();
    let grad = f.needs_gradient();
    let spins = if same { 1 } else { 2 };
    let v = values(basis, pts, k, shells, grad);
    let dkeep = density_keep(&v, np, k, funcs, da, db, n, grad, skip);
    let dens = batch_density(&v, np, k, funcs, [da, db], spins, n, grad, &dkeep);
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
    let responses: Vec<&[f64]> = resp.iter().take(spins).map(|x| x.as_slice()).collect();
    let mkeep = matrix_keep(&v.phi, &responses, np, k, skip);
    let va = batch_matrix(&v.phi, &resp[0], np, k, &mkeep);
    let vb = if same { va.clone() } else { batch_matrix(&v.phi, &resp[1], np, k, &mkeep) };
    let kept = (k, dkeep.len(), mkeep.len());
    let mfuncs = mkeep.iter().map(|&i| funcs[i]).collect();
    (exc, [va, vb], mfuncs, kept)
}

/// Exchange-correlation energy and the two spin potentials' matrices, with
/// each batch's density and matrix sums screened at `skip`, and the share of
/// the density and matrix work kept. `skip` zero is `scf::exchange_correlation`
/// unchanged.
pub fn exchange_correlation_screened(basis: &Basis, batches: &Batches, f: Functional, da: &Matrix, db: &Matrix, skip: f64) -> (f64, Matrix, Matrix, Work, Work) {
    if skip <= 0.0 {
        let (e, a, b) = exchange_correlation(basis, batches, f, da, db);
        let full = Work { full: 1.0, kept: 1.0 };
        return (e, a, b, full, full);
    }
    let n = basis.size;
    let work = &batches.batches;
    let same = da.a == db.a;
    let run = |indices: &mut dyn Iterator<Item = usize>| {
        let mut va = Matrix::zeros(n);
        let mut vb = Matrix::zeros(n);
        let mut exc = 0.0;
        let (mut dw, mut mw) = (Work::default(), Work::default());
        for bi in indices {
            let (pts, ws, funcs, shells) = &work[bi];
            if funcs.is_empty() {
                continue;
            }
            let (e, [a, b], mfuncs, (k, kd, km)) = batch(basis, f, da, db, same, pts, ws, funcs, shells, skip);
            exc += e;
            dw.full += (k * k) as f64;
            dw.kept += (kd * kd) as f64;
            mw.full += (k * k) as f64;
            mw.kept += (km * km) as f64;
            for (i, &fi) in mfuncs.iter().enumerate() {
                for (j, &fj) in mfuncs.iter().enumerate() {
                    va.a[fi * n + fj] += a[i * km + j];
                    vb.a[fi * n + fj] += b[i * km + j];
                }
            }
        }
        (exc, va, vb, dw, mw)
    };
    let parts = parallel_interleaved(work.len(), &run);
    let mut va = Matrix::zeros(n);
    let mut vb = Matrix::zeros(n);
    let mut exc = 0.0;
    let (mut dw, mut mw) = (Work::default(), Work::default());
    // Summed in a fixed order, so the result does not depend on scheduling.
    for (e, a, b, d, m) in parts {
        exc += e;
        dw.full += d.full;
        dw.kept += d.kept;
        mw.full += m.full;
        mw.kept += m.kept;
        for q in 0..n * n {
            va.a[q] += a.a[q];
            vb.a[q] += b.a[q];
        }
    }
    (exc, va, vb, dw, mw)
}

/// Each spin's density and gradient at every point of the grid `batches` was
/// built from, screened at `skip` exactly as the build screens them:
/// `[(rho, grad rho); 2]` per point. For checking the density screen's bound.
pub fn density_screened(basis: &Basis, batches: &Batches, f: Functional, da: &Matrix, db: &Matrix, points: usize, skip: f64) -> Vec<[(f64, [f64; 3]); 2]> {
    let n = basis.size;
    let grad = f.needs_gradient();
    let mut out = vec![[(0.0, [0.0; 3]); 2]; points];
    for (bi, (pts, _, funcs, shells)) in batches.batches.iter().enumerate() {
        let k = funcs.len();
        let np = pts.len();
        let v = values(basis, pts, k, shells, grad);
        let keep = if skip > 0.0 { density_keep(&v, np, k, funcs, da, db, n, grad, skip) } else { (0..k).collect() };
        let dens = batch_density(&v, np, k, funcs, [da, db], 2, n, grad, &keep);
        for (p, d) in dens.into_iter().enumerate() {
            out[batches.indices[bi][p]] = d;
        }
    }
    out
}

/// `sum_p (phi_m A_n + A_m phi_n)` for a given response `A_m(p) = c(p)
/// (phi_m(p) + e(p) . grad phi_m(p))`, `(c, e)` per point of the grid, with
/// each batch's functions screened at `skip` exactly as the build screens them.
/// For checking the matrix screen's bound.
pub fn matrix_screened(basis: &Basis, batches: &Batches, response: &[(f64, [f64; 3])], skip: f64) -> (Matrix, Work) {
    let n = basis.size;
    let mut out = Matrix::zeros(n);
    let mut work = Work::default();
    for (bi, (pts, _, funcs, shells)) in batches.batches.iter().enumerate() {
        let k = funcs.len();
        let np = pts.len();
        let v = values(basis, pts, k, shells, true);
        let mut a = vec![0.0; np * k];
        for p in 0..np {
            let (c, e) = response[batches.indices[bi][p]];
            for i in 0..k {
                let q = p * k + i;
                a[q] = c * (v.phi[q] + e[0] * v.g[0][q] + e[1] * v.g[1][q] + e[2] * v.g[2][q]);
            }
        }
        let keep = if skip > 0.0 { matrix_keep(&v.phi, &[&a], np, k, skip) } else { (0..k).collect() };
        let kk = keep.len();
        work.full += (k * k) as f64;
        work.kept += (kk * kk) as f64;
        let block = batch_matrix(&v.phi, &a, np, k, &keep);
        for (i, &ki) in keep.iter().enumerate() {
            for (j, &kj) in keep.iter().enumerate() {
                out.a[funcs[ki] * n + funcs[kj]] += block[i * kk + j];
            }
        }
    }
    (out, work)
}
