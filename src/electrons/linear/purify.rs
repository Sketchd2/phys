//! The density matrix without an eigensolver.
//!
//! The existing solver (`scf::solve`) finds the electrons' orbitals by
//! diagonalising the Fock matrix, which costs the cube of the basis whatever
//! the matrix holds. The occupied orbitals are not needed for the energy or the
//! forces, only the projector onto them: the density matrix. For a system with
//! a gap that projector is a matrix function of the Fock matrix (a step at the
//! chemical potential) and can be reached by matrix products alone, which stay
//! sparse.
//!
//! - `inverse_sqrt`: `S^(-1/2)` by the coupled Newton-Schulz iteration, so
//!   the Fock matrix can be put in an orthonormal basis without
//!   diagonalising the overlap. (`inverse::factor` is the alternative.)
//! - `sp2`: Niklasson's second-order spectral projection (2002): each step
//!   applies `x^2` or `2x - x^2`, whichever brings the trace closer to the
//!   electron count. One product a step.
//! - `trs4`: trace-resetting fourth-order purification (Niklasson, Tymczak
//!   and Challacombe, 2003): `x^2 (4x - 3x^2) + gamma x^2 (1 - x)^2`, with
//!   `gamma` chosen each step so the trace is the electron count. Two
//!   products a step (`X^2`, then `X^2` times a polynomial of degree two; the
//!   traces that choose `gamma` need no product), against SP2's one, for
//!   fourth-order rather than second-order convergence. An earlier version
//!   formed `X^3` and `X^4` too, three products a step, which made it look
//!   1.7x dearer than SP2 when it is not. Which costs fewer products in all
//!   is measured, not assumed (`tests/linear.rs`).
//!
//! What this cannot do, said where it applies: occupy a degenerate shell
//! fractionally (the count must be an integer), or treat a system with no gap
//! (a metal), which would need a finite-temperature (Fermi operator) form.

use super::super::linalg::{eigh, product_nt_shared, symmetric_square, Matrix};
use super::sparse::{Layout, Sparse};

/// How products are truncated.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Product {
    /// `Sparse::mul`: every term and result block at or below this is dropped.
    Filter(f64),
    /// `Sparse::mul_bounded`: the whole product within this, in Frobenius norm.
    Bound(f64),
}

impl Product {
    pub fn mul(&self, a: &Sparse, b: &Sparse) -> Sparse {
        match *self {
            Product::Filter(f) => a.mul(b, f),
            Product::Bound(t) => a.mul_bounded(b, t),
        }
    }
    /// The threshold sums and differences drop blocks at.
    pub fn filter(&self) -> f64 {
        match *self {
            Product::Filter(f) => f,
            Product::Bound(_) => 0.0,
        }
    }
}

/// Which purification.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Purifier {
    Sp2,
    Trs4,
}

/// How an iteration ended.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Iterated {
    pub steps: usize,
    /// Sparse products formed, the measure of cost that compares methods.
    pub products: usize,
    /// The residual it stopped at: the largest element of `I - Z^T S Z` for an
    /// inverse factor, `|trace(X - X^2)|` for a projection.
    pub residual: f64,
}

/// `S^(-1/2)` for a symmetric positive-definite `S`, and how it converged.
///
/// Coupled Newton-Schulz: with `Y0 = S / c` and `Z0 = I`, `T = (3I - Z Y)/2`,
/// `Y <- Y T`, `Z <- T Z` sends `Y` to `(S/c)^(1/2)` and `Z` to
/// `(S/c)^(-1/2)`, provided every eigenvalue of `S/c` lies in (0, 1]; `c` is
/// Gershgorin's upper bound. A small eigenvalue `mu` grows about 2.25x a step
/// until near 1, then converges quadratically, so the step count goes as
/// `log(1/mu)`. It stops when the residual stops falling, because a nearly
/// dependent basis has a residual floor set by round-off amplified by
/// `1/sqrt(mu)`.
pub fn inverse_sqrt(s: &Sparse, filter: f64, max_steps: usize) -> (Sparse, Iterated) {
    inverse_sqrt_with(s, Product::Filter(filter), max_steps)
}

pub fn inverse_sqrt_with(s: &Sparse, product: Product, max_steps: usize) -> (Sparse, Iterated) {
    let layout = s.layout.clone();
    let (_, hi) = s.gershgorin();
    let c = hi.max(f64::MIN_POSITIVE);
    let mut y = s.scale(1.0 / c);
    let mut z = Sparse::identity(&layout);
    let eye = Sparse::identity(&layout);
    let mut residuals: Vec<f64> = Vec::new();
    let mut steps = 0;
    let mut products = 0;
    for k in 0..max_steps {
        steps = k + 1;
        let zy = product.mul(&z, &y);
        products += 1;
        let r = eye.combine(1.0, &zy, -1.0, 0.0).largest();
        residuals.push(r);
        let m = residuals.len();
        if r < 1e-13 || (m >= 4 && r < 1e-8 && residuals[m - 1] >= residuals[m - 4]) {
            break;
        }
        let t = eye.combine(1.5, &zy, -0.5, product.filter());
        y = product.mul(&y, &t);
        z = product.mul(&t, &z);
        products += 2;
    }
    let residual = residuals.iter().cloned().fold(f64::INFINITY, f64::min);
    (z.scale(1.0 / c.sqrt()), Iterated { steps, products, residual })
}

fn checked_count(layout: &Layout, count: f64) -> Option<Sparse> {
    let n = layout.size() as f64;
    assert!((count - count.round()).abs() < 1e-9, "a purified density needs a whole number of electrons per spin, not {count}");
    assert!(count >= 0.0 && count <= n, "{count} electrons in {n} functions");
    if count == 0.0 {
        return Some(Sparse::zeros(layout));
    }
    if count == n {
        return Some(Sparse::identity(layout));
    }
    None
}

/// `X0 = (hi I - F) / (hi - lo)`: the spectrum in [0, 1], the lowest levels near 1.
fn start(f: &Sparse, filter: f64) -> Sparse {
    let (lo, hi) = f.gershgorin();
    let spread = (hi - lo).max(f64::MIN_POSITIVE);
    Sparse::scaled_identity(&f.layout, hi / spread).combine(1.0, f, -1.0 / spread, filter)
}

/// Stop once the idempotency error has stopped falling: in exact arithmetic it
/// falls to zero, so no fall after it is already small means the truncation and
/// round-off have been reached (the criterion of Kruchinina, Rudberg and
/// Rubensson, 2016, in its simplest form).
fn settled(errors: &[f64], n: f64) -> bool {
    let m = errors.len();
    errors[m - 1] < 1e-14 * n || (m >= 3 && errors[m - 1] < 1e-6 && errors[m - 1] >= errors[m - 3])
}

/// The projector onto the lowest `count` states of the symmetric `f` (in an
/// orthonormal basis), by SP2. `count` must be a whole number.
pub fn sp2(f: &Sparse, count: f64, filter: f64, max_steps: usize) -> (Sparse, Iterated) {
    sp2_with(f, count, Product::Filter(filter), max_steps)
}

/// [`sp2_with`] for a matrix with nothing to skip: the same recursion from the
/// same start on dense matrices, each step half a product, `x` being symmetric.
fn sp2_dense(mut x: Matrix, count: f64, max_steps: usize) -> (Matrix, Iterated) {
    let n = x.n;
    let mut x2 = Matrix::zeros(n);
    let trace = |m: &Matrix| (0..n).map(|i| m.a[i * n + i]).sum::<f64>();
    let mut errors: Vec<f64> = Vec::new();
    let mut steps = 0;
    for k in 0..max_steps {
        steps = k + 1;
        symmetric_square(&x.a, n, &mut x2.a);
        let (tx, tx2) = (trace(&x), trace(&x2));
        errors.push((tx - tx2).abs());
        if (tx2 - count).abs() < ((2.0 * tx - tx2) - count).abs() {
            std::mem::swap(&mut x, &mut x2);
        } else {
            for (x, y) in x.a.iter_mut().zip(&x2.a) {
                *x = 2.0 * *x - y;
            }
        }
        if settled(&errors, n as f64) {
            break;
        }
    }
    let residual = (trace(&x) - x.a.iter().map(|x| x * x).sum::<f64>()).abs();
    (x, Iterated { steps, products: steps, residual })
}

pub fn sp2_with(f: &Sparse, count: f64, product: Product, max_steps: usize) -> (Sparse, Iterated) {
    if let Some(x) = checked_count(&f.layout, count) {
        return (x, Iterated { steps: 0, products: 0, residual: 0.0 });
    }
    let n = f.layout.size() as f64;
    let mut x = start(f, product.filter());
    if x.is_full() {
        let (x, it) = sp2_dense(x.to_dense(), count, max_steps);
        return (Sparse::from_dense(&x, &f.layout, product.filter()), it);
    }
    let mut errors: Vec<f64> = Vec::new();
    let (mut steps, mut products) = (0, 0);
    for k in 0..max_steps {
        steps = k + 1;
        let x2 = product.mul(&x, &x);
        products += 1;
        let (tx, tx2) = (x.trace(), x2.trace());
        errors.push((tx - tx2).abs());
        x = if (tx2 - count).abs() < ((2.0 * tx - tx2) - count).abs() { x2 } else { x.combine(2.0, &x2, -1.0, product.filter()) };
        if settled(&errors, n) {
            break;
        }
    }
    let residual = (x.trace() - x.trace_of_product(&x)).abs();
    (x, Iterated { steps, products, residual })
}

/// The projector onto the lowest `count` states, by TRS4.
pub fn trs4(f: &Sparse, count: f64, product: Product, max_steps: usize) -> (Sparse, Iterated) {
    if let Some(x) = checked_count(&f.layout, count) {
        return (x, Iterated { steps: 0, products: 0, residual: 0.0 });
    }
    let n = f.layout.size() as f64;
    let filter = product.filter();
    let mut x = start(f, filter);
    let mut errors: Vec<f64> = Vec::new();
    let (mut steps, mut products) = (0, 0);
    for k in 0..max_steps {
        steps = k + 1;
        // One product, X^2. The traces of X^3 and X^4 that choose gamma come
        // from X and X^2 without forming either: trace(A B) is a sum over
        // matching blocks, about the cost of reading the two matrices once.
        let x2 = product.mul(&x, &x);
        products += 1;
        let (t1, t2) = (x.trace(), x2.trace());
        let (t3, t4) = (x2.trace_of_product(&x), x2.trace_of_product(&x2));
        errors.push((t1 - t2).abs());
        // F(X) = 4X^3 - 3X^4 and G(X) = X^2 - 2X^3 + X^4, so that
        // trace(F + gamma G) = count fixes gamma.
        let tf = 4.0 * t3 - 3.0 * t4;
        let tg = t2 - 2.0 * t3 + t4;
        let gamma = if tg.abs() > 0.0 { (count - tf) / tg } else { 0.0 };
        x = if !gamma.is_finite() || gamma > 6.0 {
            x.combine(2.0, &x2, -1.0, filter)
        } else if gamma < 0.0 {
            x2
        } else {
            // F + gamma G = X^2 [(4 - 2 gamma) X + (gamma - 3) X^2 + gamma I]:
            // the second and last product of the step.
            let m = x.combine(4.0 - 2.0 * gamma, &x2, gamma - 3.0, filter).combine(1.0, &Sparse::scaled_identity(&x.layout, gamma), 1.0, filter);
            products += 1;
            product.mul(&x2, &m)
        };
        if settled(&errors, n) {
            break;
        }
    }
    let residual = (x.trace() - x.trace_of_product(&x)).abs();
    (x, Iterated { steps, products, residual })
}

/// The projector from the lowest `count` eigenvectors themselves. Purification
/// is for a matrix with something to skip. Where nearly every block is there it
/// is some 75 products of the whole order, 58 s at 27 waters' 3,699 functions,
/// where the eigensolve is 21 and leaves nothing to converge.
fn by_eigenvectors(f: &Sparse, count: f64) -> (Sparse, Iterated) {
    let n = f.layout.size();
    let r = count.round() as usize;
    let (_, vectors) = eigh(&f.to_dense());
    let mut u = vec![0.0; n * r];
    for (to, from) in u.chunks_exact_mut(r).zip(vectors.a.chunks_exact(n)) {
        to.copy_from_slice(&from[..r]);
    }
    let mut x = Matrix::zeros(n);
    product_nt_shared(&u, &u, n, n, r, &mut x.a);
    (Sparse::from_dense(&x, &f.layout, 0.0), Iterated { steps: 1, products: 1, residual: 0.0 })
}

/// The projector by the chosen purifier.
pub fn project(f: &Sparse, count: f64, purifier: Purifier, product: Product, max_steps: usize) -> (Sparse, Iterated) {
    if checked_count(&f.layout, count).is_none() && f.is_full() {
        return by_eigenvectors(f, count);
    }
    match purifier {
        Purifier::Sp2 => sp2_with(f, count, product, max_steps),
        Purifier::Trs4 => trs4(f, count, product, max_steps),
    }
}
