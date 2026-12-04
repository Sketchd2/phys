//! The density matrix without an eigensolver.
//!
//! The existing solver (`scf::solve`) finds the electrons' orbitals by
//! diagonalising the Fock matrix, which costs the cube of the basis whatever
//! the matrix holds. The occupied orbitals are not needed for the energy or the
//! forces, only the projector onto them: the density matrix. For a system with
//! a gap that projector is a matrix function of the Fock matrix (a step at the
//! chemical potential) and can be reached by matrix products alone, which stay
//! sparse. Two such iterations:
//!
//! - `inverse_sqrt`: `S^(-1/2)` by the coupled Newton-Schulz iteration, so
//!   the Fock matrix can be put in an orthonormal basis without
//!   diagonalising the overlap.
//! - `sp2`: Niklasson's second-order spectral projection (2002). The Fock
//!   matrix's spectrum is mapped into [0, 1] with the occupied states near
//!   1; each step applies `x^2` or `2x - x^2`, whichever brings the trace
//!   closer to the electron count, which pushes every level to 0 or 1. It
//!   needs no chemical potential, one product a step, and about
//!   `2 log2(spread / gap)` steps.
//!
//! What this cannot do, said where it applies: occupy a degenerate shell
//! fractionally (the count must be an integer), or treat a system with no gap
//! (a metal), which would need a finite-temperature (Fermi operator) form.

use super::sparse::{Layout, Sparse};

/// How an iteration ended.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Iterated {
    pub steps: usize,
    /// The residual it stopped at: `||I - Z S Z||` largest element for the
    /// inverse square root, `|trace(X - X^2)|` for the projection.
    pub residual: f64,
}

/// `S^(-1/2)` for a symmetric positive-definite `S`, and how it converged.
///
/// Coupled Newton-Schulz: with `Y0 = S / c` and `Z0 = I`, `T = (3I - Z Y)/2`,
/// `Y <- Y T`, `Z <- T Z` sends `Y` to `(S/c)^(1/2)` and `Z` to
/// `(S/c)^(-1/2)`, provided every eigenvalue of `S/c` lies in (0, 1]; `c` is
/// Gershgorin's upper bound. A small eigenvalue `mu` grows about 2.25x a step
/// until near 1, then converges quadratically, so the step count goes as
/// `log(1/mu)`: a nearly dependent basis is slow here and, below about 1e-10,
/// numerically meaningless, which the dense solver avoids by dropping such
/// directions. The caller is told the residual.
pub fn inverse_sqrt(s: &Sparse, filter: f64, max_steps: usize) -> (Sparse, Iterated) {
    let layout = s.layout.clone();
    let (_, hi) = s.gershgorin();
    let c = hi.max(f64::MIN_POSITIVE);
    let mut y = s.scale(1.0 / c);
    let mut z = Sparse::identity(&layout);
    let eye = Sparse::identity(&layout);
    let mut residual = f64::INFINITY;
    let mut steps = 0;
    for k in 0..max_steps {
        steps = k + 1;
        let zy = z.mul(&y, filter);
        let r = eye.combine(1.0, &zy, -1.0, 0.0);
        residual = r.largest();
        if residual < 1e-13 {
            break;
        }
        let t = eye.combine(1.5, &zy, -0.5, filter);
        y = y.mul(&t, filter);
        z = t.mul(&z, filter);
    }
    (z.scale(1.0 / c.sqrt()), Iterated { steps, residual })
}

/// The projector onto the lowest `count` states of the symmetric `f` (in an
/// orthonormal basis), by SP2. `count` must be a whole number.
pub fn sp2(f: &Sparse, count: f64, filter: f64, max_steps: usize) -> (Sparse, Iterated) {
    let layout: &Layout = &f.layout;
    let n = layout.size() as f64;
    assert!((count - count.round()).abs() < 1e-9, "a purified density needs a whole number of electrons per spin, not {count}");
    assert!(count >= 0.0 && count <= n, "{count} electrons in {n} functions");
    if count == 0.0 {
        return (Sparse::zeros(layout), Iterated { steps: 0, residual: 0.0 });
    }
    if count == n {
        return (Sparse::identity(layout), Iterated { steps: 0, residual: 0.0 });
    }
    let (lo, hi) = f.gershgorin();
    let spread = (hi - lo).max(f64::MIN_POSITIVE);
    // X0 = (hi I - F) / (hi - lo): the lowest levels near 1, the highest near 0.
    let mut x = Sparse::scaled_identity(layout, hi / spread).combine(1.0, f, -1.0 / spread, filter);
    let mut errors: Vec<f64> = Vec::new();
    let mut steps = 0;
    for k in 0..max_steps {
        steps = k + 1;
        let x2 = x.mul(&x, filter);
        let (tx, tx2) = (x.trace(), x2.trace());
        let err = (tx - tx2).abs();
        errors.push(err);
        // Stop once the idempotency error has stopped falling: in exact
        // arithmetic it falls quadratically to zero, so a rise (or no fall)
        // after it is already small means the filter and round-off have
        // been reached (the criterion of Kruchinina, Rudberg and Rubensson,
        // 2016, in its simplest form).
        x = if (tx2 - count).abs() < ((2.0 * tx - tx2) - count).abs() { x2 } else { x.combine(2.0, &x2, -1.0, filter) };
        let m = errors.len();
        if err < 1e-14 * n || (m >= 3 && err < 1e-6 && errors[m - 1] >= errors[m - 3]) {
            break;
        }
    }
    let residual = (x.trace() - x.trace_of_product(&x)).abs();
    (x, Iterated { steps, residual })
}
