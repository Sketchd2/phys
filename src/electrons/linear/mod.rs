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
pub mod purify;
pub mod sparse;

use super::grid::molecular_pruned;
use super::integrals::one_electron;
use super::linalg::Matrix;
use super::scf::{exchange_correlation, Batches, Fitted, Problem, Repulsion, Solution, COMMUTATOR_CONVERGED};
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
    /// Steps allowed to each purification and to the inverse square root.
    pub max_steps: usize,
}

impl Default for Settings {
    fn default() -> Settings {
        Settings { filter: 1e-12, breakpoint: None, save_every: 300.0, max_steps: 200 }
    }
}

/// What the linear solve reports beyond a `Solution`.
#[derive(Debug, Clone)]
pub struct Report {
    /// Steps the overlap's inverse square root took, and its residual.
    pub inverse_sqrt: purify::Iterated,
    /// The last purification of each spin.
    pub purified: [purify::Iterated; 2],
    /// Fraction of blocks stored, for the inverse square root and the last
    /// alpha density.
    pub fill: (f64, f64),
    /// The iteration this run resumed from, if it resumed.
    pub resumed_from: Option<usize>,
}

enum Coulomb {
    Exact(Repulsion),
    Fitted(Fitted),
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
        }
    }
}

/// The density (and energy-weighted density) for `count` electrons of one
/// spin, from an atomic-basis Fock matrix: `P = Z X Z`, `X` the projector of
/// `Z F Z`, and `W = P F P`.
fn density_of(f: &Matrix, z: &Sparse, layout: &Layout, count: f64, s: &Settings) -> (Matrix, Matrix, purify::Iterated) {
    let fs = Sparse::from_dense(f, layout, s.filter);
    let fo = z.mul(&fs, s.filter).mul(z, s.filter);
    let (x, it) = purify::sp2(&fo, count, s.filter, s.max_steps);
    let p = z.mul(&x, s.filter).mul(z, s.filter);
    let w = p.mul(&fs, s.filter).mul(&p, s.filter);
    (p.to_dense(), w.to_dense(), it)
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
    let (s, t, v) = one_electron(basis, &problem.nuclei);
    let mut h = t.clone();
    for k in 0..n * n {
        h.a[k] += v.a[k];
    }
    let eri = match &problem.auxiliary {
        None => Coulomb::Exact(Repulsion::new(basis)),
        Some(aux) => Coulomb::Fitted(Fitted::new(basis, aux, &s)),
    };
    timing[0] = clock.elapsed().as_secs_f64();
    let clock = std::time::Instant::now();
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let grid = molecular_pruned(&atoms, problem.radial, problem.theta, problem.prune);
    let batches = Batches::new(basis, &grid);
    let nonlocal = problem.nonlocal.map(|spec| {
        let g = molecular_pruned(&atoms, spec.radial, spec.theta, false);
        let b = Batches::new(basis, &g);
        (spec, g, b)
    });
    timing[1] = clock.elapsed().as_secs_f64();
    let mut e_nn = 0.0;
    for (i, (zi, pi)) in problem.nuclei.iter().enumerate() {
        for (zj, pj) in problem.nuclei.iter().take(i) {
            let r = ((pi[0] - pj[0]).powi(2) + (pi[1] - pj[1]).powi(2) + (pi[2] - pj[2]).powi(2)).sqrt();
            e_nn += zi * zj / r;
        }
    }
    let clock = std::time::Instant::now();
    let ss = Sparse::from_dense(&s, &layout, settings.filter);
    let (z, inv) = inverse_sqrt_checked(&ss, settings);
    let key = checkpoint::key(problem, settings.filter);
    let saved = settings.breakpoint.as_deref().and_then(|p| checkpoint::load(p, &key));
    let resumed_from = saved.as_ref().map(|st| st.iterations);
    let (ga, wa0, pa0) = density_of(&h, &z, &layout, problem.alpha, settings);
    let (gb, wb0, pb0) = density_of(&h, &z, &layout, problem.beta, settings);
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
        let (exc, mut vxa, mut vxb) = exchange_correlation(basis, &batches, problem.functional, &da, &db);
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
            fds.combine(1.0, &sdf, -1.0, 0.0).to_dense().a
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
        let (pa, wa_new, ia) = density_of(&fa_x, &z, &layout, problem.alpha, settings);
        let (pb, wb_new, ib) = if problem.alpha == problem.beta && fa_x == fb_x { (pa.clone(), wa_new.clone(), ia) } else { density_of(&fb_x, &z, &layout, problem.beta, settings) };
        da = pa;
        db = pb;
        wa = wa_new;
        wb = wb_new;
        purified = [ia, ib];
        timing[4] += clock.elapsed().as_secs_f64();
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
        Coulomb::Exact(_) => Vec::new(),
    };
    let fill = (z.fill(), Sparse::from_dense(&da, &layout, settings.filter).fill());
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
        kept: n,
        smallest_overlap: 0.0,
        fitted,
    };
    (solution, Report { inverse_sqrt: inv, purified, fill, resumed_from })
}

fn inverse_sqrt_checked(s: &Sparse, settings: &Settings) -> (Sparse, purify::Iterated) {
    let (z, it) = purify::inverse_sqrt(s, settings.filter, settings.max_steps);
    assert!(it.residual < 1e-8, "the overlap's inverse square root did not converge in {} steps (residual {:.1e}): the basis is too nearly dependent for this solver", it.steps, it.residual);
    (z, it)
}
