//! An inverse factor of the overlap, `Z` with `Z^T S Z = I`, by recursive
//! inverse factorisation (Rubensson, Bock, Holmstrom and Niklasson, J. Chem.
//! Phys. 128, 104105, 2008), the alternative to Newton-Schulz's `S^(-1/2)`.
//!
//! The overlap's blocks are split in two, each half factorised by the same
//! recursion, and the two halves' factors put side by side as a starting guess
//! `Z0 = diag(Z_A, Z_B)`. That guess is already exact within each half, so
//! `delta = I - Z0^T S Z0` holds only the coupling between them, and iterative
//! refinement (Niklasson 2004),
//!
//! `Z <- Z (I + delta/2 + 3 delta^2 / 8)`,
//!
//! the first terms of `(I - delta)^(-1/2)`, removes it with error falling as the
//! cube of the last. The bottom of the recursion is one block, an atom's own
//! functions, factorised exactly by Cholesky: `S_b = L L^T`, `Z_b = L^-T`.
//!
//! Why it is the method the field moved to: every level's work is products of
//! sparse matrices, the halves at each level are independent (parallel across
//! machines with no communication until they are joined), and the refinement's
//! speed depends on how strongly the halves couple rather than on the smallest
//! eigenvalue of the whole overlap. The localised form (Rubensson, Artemov,
//! Kruchinina and Rudberg, IMA J. Numer. Anal. 2020) reorganises the same
//! refinement so only the coupling region is ever touched; this is the 2008
//! form, which gives the same factor.
//!
//! `Z` is not symmetric. A Fock matrix goes to the orthonormal basis as
//! `Z^T F Z` and a density comes back as `Z X Z^T`, which is what the solver
//! does for either factor.

use super::purify::{Iterated, Product};
use super::sparse::{Layout, Sparse};

/// The exact inverse factor of one dense symmetric positive-definite block of
/// side `n`, `L^-T`, row-major.
fn cholesky_inverse_factor(s: &[f64], n: usize) -> Vec<f64> {
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let d = s[j * n + j] - (0..j).map(|k| l[j * n + k] * l[j * n + k]).sum::<f64>();
        assert!(d > 0.0, "an atom's own overlap is not positive definite (pivot {d:e} at {j}): its basis is linearly dependent");
        let ljj = d.sqrt();
        l[j * n + j] = ljj;
        for i in j + 1..n {
            l[i * n + j] = (s[i * n + j] - (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum::<f64>()) / ljj;
        }
    }
    // L^-1 by forward substitution, column by column.
    let mut inv = vec![0.0; n * n];
    for c in 0..n {
        for i in c..n {
            let rhs = if i == c { 1.0 } else { 0.0 };
            let s: f64 = (c..i).map(|k| l[i * n + k] * inv[k * n + c]).sum();
            inv[i * n + c] = (rhs - s) / l[i * n + i];
        }
    }
    // Z = (L^-1)^T.
    let mut z = vec![0.0; n * n];
    super::super::linalg::transpose(&inv, n, n, &mut z);
    z
}

struct Count {
    products: usize,
    worst: f64,
}

fn factor_range(s: &Sparse, product: Product, max_steps: usize, count: &mut Count) -> Sparse {
    let nb = s.layout.blocks();
    if nb == 1 {
        let n = s.layout.size();
        let dense = s.to_dense();
        let z = cholesky_inverse_factor(&dense.a, n);
        return Sparse { layout: s.layout.clone(), rows: vec![vec![(0, z)]] };
    }
    let mid = nb / 2;
    let za = factor_range(&s.sub(0, mid), product, max_steps, count);
    let zb = factor_range(&s.sub(mid, nb), product, max_steps, count);
    let mut z = Sparse::diagonal_of(&za, &zb);
    let eye = Sparse::identity(&s.layout);
    let mut best = f64::INFINITY;
    let mut since = 0;
    for _ in 0..max_steps {
        let zt = z.transpose();
        let ztsz = product.mul(&product.mul(&zt, s), &z);
        count.products += 2;
        let delta = eye.combine(1.0, &ztsz, -1.0, product.filter());
        let r = delta.largest();
        if r < 1e-13 {
            best = best.min(r);
            break;
        }
        // Stop when the residual has not improved for three steps: the floor
        // that round-off amplified by a nearly dependent basis sets, which may
        // lie above any fixed tolerance (3.8e-8 on the engine's water basis).
        // Whether that floor is acceptable is the solver's gate, on Z^T S Z.
        if r < best {
            best = r;
            since = 0;
        } else {
            since += 1;
            if since >= 3 {
                break;
            }
        }
        let d2 = product.mul(&delta, &delta);
        let poly = eye.combine(1.0, &delta, 0.5, product.filter()).combine(1.0, &d2, 0.375, product.filter());
        z = product.mul(&z, &poly);
        count.products += 2;
    }
    count.worst = count.worst.max(best);
    z
}

/// `Z` with `Z^T S Z = I`, by recursive inverse factorisation over `s`'s blocks.
/// The residual reported is the worst any level of the recursion stopped at.
pub fn factor(s: &Sparse, product: Product, max_steps: usize) -> (Sparse, Iterated) {
    let mut count = Count { products: 0, worst: 0.0 };
    let z = factor_range(s, product, max_steps, &mut count);
    let layout: &Layout = &s.layout;
    let eye = Sparse::identity(layout);
    let check = eye.combine(1.0, &product.mul(&product.mul(&z.transpose(), s), &z), -1.0, 0.0).largest();
    let levels = (layout.blocks() as f64).log2().ceil() as usize;
    let _ = count.worst;
    (z, Iterated { steps: levels, products: count.products, residual: check })
}
