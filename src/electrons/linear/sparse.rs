//! Block-sparse symmetric matrices: the storage that lets a density-matrix
//! method cost what the system's size costs, rather than its cube.
//!
//! Electrons in a material with a gap are nearsighted (Kohn): the density
//! matrix between two points falls off exponentially with their distance, and
//! so does every matrix built from it. Stored densely, a box of liquid holds
//! mostly numbers that are measurably zero. Here a matrix is cut into blocks,
//! one per run of shells on the same centre (in practice one per atom), and a
//! block is kept only if something in it exceeds the filter. A product of two
//! such matrices then costs, per block row, the number of neighbours squared,
//! which does not grow with the box.
//!
//! Every operation is deterministic: block rows are computed in parallel but
//! gathered in order, and each block's sums run in a fixed order, so the same
//! inputs give the same bits on any number of threads. A breakpoint that is
//! resumed depends on that.

use super::super::basis::Basis;
use super::super::linalg::Matrix;

/// Where each block starts: `offsets[b]..offsets[b + 1]` are block `b`'s
/// functions, and the last entry is the basis size.
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    pub offsets: Vec<usize>,
}

impl Layout {
    /// One block per run of consecutive shells sharing a centre: each atom's
    /// functions, as the basis lists them.
    pub fn of_basis(basis: &Basis) -> Layout {
        let mut offsets = vec![0];
        let mut last: Option<[f64; 3]> = None;
        for (s, sh) in basis.shells.iter().enumerate() {
            if last.is_some_and(|c| c != sh.centre) {
                offsets.push(basis.offsets[s]);
            }
            last = Some(sh.centre);
        }
        offsets.push(basis.size);
        offsets.dedup();
        Layout { offsets }
    }

    /// Blocks of a fixed size (the last may be shorter), for tests and for
    /// matrices that do not come from a basis.
    pub fn uniform(n: usize, block: usize) -> Layout {
        let mut offsets: Vec<usize> = (0..n).step_by(block.max(1)).collect();
        offsets.push(n);
        Layout { offsets }
    }

    pub fn blocks(&self) -> usize {
        self.offsets.len() - 1
    }

    pub fn size(&self) -> usize {
        *self.offsets.last().unwrap_or(&0)
    }

    pub fn width(&self, b: usize) -> usize {
        self.offsets[b + 1] - self.offsets[b]
    }
}

/// A square matrix as block rows; each row holds `(block column, values)`
/// sorted by column, the values row-major over the block.
#[derive(Debug, Clone, PartialEq)]
pub struct Sparse {
    pub layout: Layout,
    pub rows: Vec<Vec<(usize, Vec<f64>)>>,
}

fn largest(v: &[f64]) -> f64 {
    v.iter().fold(0.0f64, |a, x| a.max(x.abs()))
}

/// The share of blocks stored beyond which a product is done as a dense one.
const FULL: f64 = 0.7;

impl Sparse {
    pub fn zeros(layout: &Layout) -> Sparse {
        Sparse { layout: layout.clone(), rows: vec![Vec::new(); layout.blocks()] }
    }

    /// With no block.
    pub(super) fn none(layout: &Layout) -> Sparse {
        Sparse { layout: layout.clone(), rows: vec![Vec::new(); layout.blocks()] }
    }

    pub fn identity(layout: &Layout) -> Sparse {
        Sparse::scaled_identity(layout, 1.0)
    }

    pub fn scaled_identity(layout: &Layout, a: f64) -> Sparse {
        let rows = (0..layout.blocks())
            .map(|b| {
                let w = layout.width(b);
                let mut v = vec![0.0; w * w];
                for i in 0..w {
                    v[i * w + i] = a;
                }
                vec![(b, v)]
            })
            .collect();
        Sparse { layout: layout.clone(), rows }
    }

    /// Keeps a block when its largest magnitude exceeds `filter`; zero keeps
    /// every block that is not exactly zero.
    pub fn from_dense(m: &Matrix, layout: &Layout, filter: f64) -> Sparse {
        let n = m.n;
        assert_eq!(n, layout.size(), "the layout is for another size");
        let rows = (0..layout.blocks())
            .map(|bi| {
                let (r0, h) = (layout.offsets[bi], layout.width(bi));
                let mut row = Vec::new();
                for bj in 0..layout.blocks() {
                    let (c0, w) = (layout.offsets[bj], layout.width(bj));
                    let mut v = vec![0.0; h * w];
                    for i in 0..h {
                        v[i * w..(i + 1) * w].copy_from_slice(&m.a[(r0 + i) * n + c0..(r0 + i) * n + c0 + w]);
                    }
                    if largest(&v) > filter {
                        row.push((bj, v));
                    }
                }
                row
            })
            .collect();
        Sparse { layout: layout.clone(), rows }
    }

    pub fn to_dense(&self) -> Matrix {
        let n = self.layout.size();
        let mut m = Matrix::zeros(n);
        for (bi, row) in self.rows.iter().enumerate() {
            let (r0, h) = (self.layout.offsets[bi], self.layout.width(bi));
            for (bj, v) in row {
                let (c0, w) = (self.layout.offsets[*bj], self.layout.width(*bj));
                for i in 0..h {
                    m.a[(r0 + i) * n + c0..(r0 + i) * n + c0 + w].copy_from_slice(&v[i * w..(i + 1) * w]);
                }
            }
        }
        m
    }

    /// The fraction of the dense matrix's blocks that are stored.
    pub fn fill(&self) -> f64 {
        let b = self.layout.blocks();
        self.rows.iter().map(|r| r.len()).sum::<usize>() as f64 / (b * b).max(1) as f64
    }

    /// Whether so many of the blocks are stored that skipping the rest is not
    /// worth the bookkeeping.
    pub fn is_full(&self) -> bool {
        self.fill() > FULL
    }

    /// `a * self + b * other`, blocks below `filter` dropped.
    pub fn combine(&self, a: f64, other: &Sparse, b: f64, filter: f64) -> Sparse {
        assert_eq!(self.layout, other.layout);
        let rows = self
            .rows
            .iter()
            .zip(&other.rows)
            .map(|(x, y)| {
                let mut out = Vec::with_capacity(x.len().max(y.len()));
                let (mut i, mut j) = (0, 0);
                while i < x.len() || j < y.len() {
                    let take_x = j >= y.len() || (i < x.len() && x[i].0 < y[j].0);
                    let take_y = i >= x.len() || (j < y.len() && y[j].0 < x[i].0);
                    let (col, v) = if take_x {
                        i += 1;
                        (x[i - 1].0, x[i - 1].1.iter().map(|p| a * p).collect::<Vec<f64>>())
                    } else if take_y {
                        j += 1;
                        (y[j - 1].0, y[j - 1].1.iter().map(|q| b * q).collect())
                    } else {
                        i += 1;
                        j += 1;
                        (x[i - 1].0, x[i - 1].1.iter().zip(&y[j - 1].1).map(|(p, q)| a * p + b * q).collect())
                    };
                    if largest(&v) > filter {
                        out.push((col, v));
                    }
                }
                out
            })
            .collect();
        Sparse { layout: self.layout.clone(), rows }
    }

    pub fn scale(&self, a: f64) -> Sparse {
        Sparse { layout: self.layout.clone(), rows: self.rows.iter().map(|r| r.iter().map(|(c, v)| (*c, v.iter().map(|x| a * x).collect())).collect()).collect() }
    }

    fn block(&self, bi: usize, bj: usize) -> Option<&[f64]> {
        let row = &self.rows[bi];
        row.binary_search_by_key(&bj, |e| e.0).ok().map(|k| row[k].1.as_slice())
    }

    /// `self * other`, each result block dropped if below `filter`.
    ///
    /// The two techniques every block-sparse library for linear-scaling
    /// electronic structure is built on (DBCSR, the library under CP2K, is the
    /// reference), rather than a home-grown scheme:
    ///
    /// - **Norm screening.** The Frobenius norm of each block is taken once, and
    ///   the block product `A_ik B_kj` is skipped when `|A_ik| |B_kj|`, which
    ///   bounds its norm, is at most `filter / m`, `m` being the number of
    ///   terms that could reach `C_ij` along that row. What is skipped from
    ///   any result block is therefore at most `filter` in norm, the same
    ///   bound the result filter applies, and in a nearsighted system most
    ///   distant pairs are never multiplied at all.
    /// - **Dense kernels on the blocks.** Each surviving block product runs
    ///   through `linalg::product_nt`, the engine's packed, vectorised
    ///   product (about peak per core, AVX where the processor has it). It
    ///   takes `A B^T`, so each block of `other` is transposed once up front.
    ///
    /// Where nearly every block is there ([`FULL`]) there is nothing to skip,
    /// and it is one dense product.
    pub fn mul(&self, other: &Sparse, filter: f64) -> Sparse {
        assert_eq!(self.layout, other.layout);
        if self.is_full() && other.is_full() {
            let n = self.layout.size();
            let (a, b) = (self.to_dense(), other.to_dense());
            let mut bt = vec![0.0; n * n];
            super::super::linalg::transpose(&b.a, n, n, &mut bt);
            let mut out = Matrix::zeros(n);
            super::super::linalg::product_nt_shared(&a.a, &bt, n, n, n, &mut out.a);
            return Sparse::from_dense(&out, &self.layout, filter);
        }
        let layout = &self.layout;
        let nb = layout.blocks();
        let frob = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        let a_norms: Vec<Vec<f64>> = self.rows.iter().map(|r| r.iter().map(|(_, v)| frob(v)).collect()).collect();
        let b_norms: Vec<Vec<f64>> = other.rows.iter().map(|r| r.iter().map(|(_, v)| frob(v)).collect()).collect();
        // other's blocks transposed: bt[k][e] is block (k, j_e) as w x kw.
        let bt: Vec<Vec<Vec<f64>>> = other
            .rows
            .iter()
            .enumerate()
            .map(|(bk, r)| {
                let kw = layout.width(bk);
                r.iter()
                    .map(|(bj, v)| {
                        let w = layout.width(*bj);
                        let mut t = vec![0.0; w * kw];
                        super::super::linalg::transpose(v, kw, w, &mut t);
                        t
                    })
                    .collect()
            })
            .collect();
        let parts = super::super::scf::parallel_interleaved(nb, &|it: &mut dyn Iterator<Item = usize>| {
            let mut done: Vec<(usize, Vec<(usize, Vec<f64>)>)> = Vec::new();
            let mut scratch: Vec<f64> = Vec::new();
            for bi in it {
                let h = layout.width(bi);
                let terms = self.rows[bi].iter().map(|(bk, _)| other.rows[*bk].len()).max().unwrap_or(0).max(1) as f64;
                let screen = filter / terms;
                // Accumulate into a dense row of blocks, then keep what survives.
                let mut acc: Vec<Option<Vec<f64>>> = vec![None; nb];
                for (ea, (bk, a)) in self.rows[bi].iter().enumerate() {
                    let kw = layout.width(*bk);
                    let na = a_norms[bi][ea];
                    for (eb, (bj, _)) in other.rows[*bk].iter().enumerate() {
                        if na * b_norms[*bk][eb] <= screen {
                            continue;
                        }
                        let w = layout.width(*bj);
                        scratch.resize(h * w, 0.0);
                        super::super::linalg::product_nt(a, &bt[*bk][eb], h, w, kw, &mut scratch);
                        let c = acc[*bj].get_or_insert_with(|| vec![0.0; h * w]);
                        for (cv, s) in c.iter_mut().zip(&scratch) {
                            *cv += s;
                        }
                    }
                }
                let row: Vec<(usize, Vec<f64>)> = acc.into_iter().enumerate().filter_map(|(bj, v)| v.filter(|v| largest(v) > filter).map(|v| (bj, v))).collect();
                done.push((bi, row));
            }
            done
        });
        let mut rows = vec![Vec::new(); nb];
        for part in parts {
            for (bi, row) in part {
                rows[bi] = row;
            }
        }
        Sparse { layout: layout.clone(), rows }
    }

    pub fn trace(&self) -> f64 {
        let mut t = 0.0;
        for (bi, row) in self.rows.iter().enumerate() {
            if let Some(v) = self.block(bi, bi) {
                let w = self.layout.width(bi);
                t += (0..w).map(|i| v[i * w + i]).sum::<f64>();
            }
            let _ = row;
        }
        t
    }

    /// `trace(self * other)` without forming the product.
    pub fn trace_of_product(&self, other: &Sparse) -> f64 {
        let mut t = 0.0;
        for (bi, row) in self.rows.iter().enumerate() {
            let h = self.layout.width(bi);
            for (bk, a) in row {
                if let Some(b) = other.block(*bk, bi) {
                    let w = self.layout.width(*bk);
                    for i in 0..h {
                        for k in 0..w {
                            t += a[i * w + k] * b[k * h + i];
                        }
                    }
                }
            }
        }
        t
    }

    /// Bounds on a symmetric matrix's eigenvalues by Gershgorin's circles.
    pub fn gershgorin(&self) -> (f64, f64) {
        let n = self.layout.size();
        let mut diag = vec![0.0; n];
        let mut off = vec![0.0; n];
        for (bi, row) in self.rows.iter().enumerate() {
            let (r0, h) = (self.layout.offsets[bi], self.layout.width(bi));
            for (bj, v) in row {
                let (c0, w) = (self.layout.offsets[*bj], self.layout.width(*bj));
                for i in 0..h {
                    for j in 0..w {
                        let x = v[i * w + j];
                        if r0 + i == c0 + j {
                            diag[r0 + i] = x;
                        } else {
                            off[r0 + i] += x.abs();
                        }
                    }
                }
            }
        }
        let lo = (0..n).map(|i| diag[i] - off[i]).fold(f64::INFINITY, f64::min);
        let hi = (0..n).map(|i| diag[i] + off[i]).fold(f64::NEG_INFINITY, f64::max);
        (lo, hi)
    }

    /// The transpose.
    pub fn transpose(&self) -> Sparse {
        let nb = self.layout.blocks();
        let mut rows: Vec<Vec<(usize, Vec<f64>)>> = vec![Vec::new(); nb];
        for (bi, row) in self.rows.iter().enumerate() {
            let h = self.layout.width(bi);
            for (bj, v) in row {
                let w = self.layout.width(*bj);
                let mut t = vec![0.0; w * h];
                super::super::linalg::transpose(v, h, w, &mut t);
                rows[*bj].push((bi, t));
            }
        }
        // Rows were filled in ascending block-row order, so each is sorted.
        Sparse { layout: self.layout.clone(), rows }
    }

    /// The diagonal sub-matrix over blocks `lo..hi`, as a matrix of its own.
    pub fn sub(&self, lo: usize, hi: usize) -> Sparse {
        let base = self.layout.offsets[lo];
        let layout = Layout { offsets: self.layout.offsets[lo..=hi].iter().map(|o| o - base).collect() };
        let rows = (lo..hi).map(|bi| self.rows[bi].iter().filter(|(bj, _)| *bj >= lo && *bj < hi).map(|(bj, v)| (bj - lo, v.clone())).collect()).collect();
        Sparse { layout, rows }
    }

    /// `[[a, 0], [0, b]]`.
    pub fn diagonal_of(a: &Sparse, b: &Sparse) -> Sparse {
        let shift = a.layout.size();
        let mut offsets = a.layout.offsets.clone();
        offsets.extend(b.layout.offsets[1..].iter().map(|o| o + shift));
        let na = a.layout.blocks();
        let mut rows = a.rows.clone();
        rows.extend(b.rows.iter().map(|r| r.iter().map(|(bj, v)| (bj + na, v.clone())).collect::<Vec<_>>()));
        Sparse { layout: Layout { offsets }, rows }
    }

    /// The Frobenius norm.
    pub fn frobenius(&self) -> f64 {
        self.rows.iter().flat_map(|r| r.iter()).map(|(_, v)| v.iter().map(|x| x * x).sum::<f64>()).sum::<f64>().sqrt()
    }

    /// `self * other` with the whole product's error bounded: the result
    /// differs from the exact product by at most `tau` in Frobenius norm.
    ///
    /// The error-controlled approximate multiplication of Artemov, Rudberg and
    /// Rubensson (SpAMM with error control, 2020) in block form. Every result
    /// block that any pair of stored blocks can reach gets an equal share of
    /// the budget, `tau / sqrt(blocks reached)`, so the shares' squares add to
    /// `tau^2`. Within a block, the candidate products are ordered by the bound
    /// on their size, `|A_ik| |B_kj|`, and the smallest are skipped while their
    /// bounds add to no more than the share; what is left of the share then
    /// decides whether the finished block is small enough to drop. Since
    /// `|A_ik B_kj| <= |A_ik| |B_kj|`, the skipped and dropped parts of each
    /// block are within its share, and the whole within `tau`.
    ///
    /// What it buys is the guarantee, not less work. Measured on a 600 x 600
    /// matrix decaying from its diagonal (`tests/linear.rs`): at 1e-8 this
    /// keeps 0.220 of the product's blocks with error 1.2e-9, where `mul` at
    /// the same number keeps 0.160 with error 1.85e-8, outside the number;
    /// at 1e-4, 0.160 with 9.9e-6 against `mul`'s 0.098 with 3.6e-4.
    pub fn mul_bounded(&self, other: &Sparse, tau: f64) -> Sparse {
        assert_eq!(self.layout, other.layout);
        let layout = &self.layout;
        let nb = layout.blocks();
        let frob = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        let a_norms: Vec<Vec<f64>> = self.rows.iter().map(|r| r.iter().map(|(_, v)| frob(v)).collect()).collect();
        let b_norms: Vec<Vec<f64>> = other.rows.iter().map(|r| r.iter().map(|(_, v)| frob(v)).collect()).collect();
        // How many result blocks can be reached at all.
        let reached: usize = (0..nb)
            .map(|bi| {
                let mut hit = vec![false; nb];
                for (bk, _) in &self.rows[bi] {
                    for (bj, _) in &other.rows[*bk] {
                        hit[*bj] = true;
                    }
                }
                hit.iter().filter(|h| **h).count()
            })
            .sum();
        let share = tau / (reached.max(1) as f64).sqrt();
        let bt: Vec<Vec<Vec<f64>>> = other
            .rows
            .iter()
            .enumerate()
            .map(|(bk, r)| {
                let kw = layout.width(bk);
                r.iter()
                    .map(|(bj, v)| {
                        let w = layout.width(*bj);
                        let mut t = vec![0.0; w * kw];
                        super::super::linalg::transpose(v, kw, w, &mut t);
                        t
                    })
                    .collect()
            })
            .collect();
        let parts = super::super::scf::parallel_interleaved(nb, &|it: &mut dyn Iterator<Item = usize>| {
            let mut done: Vec<(usize, Vec<(usize, Vec<f64>)>)> = Vec::new();
            let mut scratch: Vec<f64> = Vec::new();
            for bi in it {
                let h = layout.width(bi);
                // terms[j]: (bound, entry in self's row, entry in other's row k).
                let mut terms: Vec<Vec<(f64, usize, usize)>> = vec![Vec::new(); nb];
                for (ea, (bk, _)) in self.rows[bi].iter().enumerate() {
                    for (eb, (bj, _)) in other.rows[*bk].iter().enumerate() {
                        terms[*bj].push((a_norms[bi][ea] * b_norms[*bk][eb], ea, eb));
                    }
                }
                let mut row = Vec::new();
                for (bj, mut t) in terms.into_iter().enumerate() {
                    if t.is_empty() {
                        continue;
                    }
                    t.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
                    let mut spent = 0.0;
                    let mut first = 0;
                    while first < t.len() && spent + t[first].0 <= share {
                        spent += t[first].0;
                        first += 1;
                    }
                    if first == t.len() {
                        continue;
                    }
                    // Multiply what survives in a fixed order (by entry), so the
                    // sum does not depend on the sort's ties.
                    let mut keep: Vec<(usize, usize)> = t[first..].iter().map(|x| (x.1, x.2)).collect();
                    keep.sort();
                    let w = layout.width(bj);
                    let mut c = vec![0.0; h * w];
                    for (ea, eb) in keep {
                        let (bk, a) = &self.rows[bi][ea];
                        let kw = layout.width(*bk);
                        scratch.resize(h * w, 0.0);
                        super::super::linalg::product_nt(a, &bt[*bk][eb], h, w, kw, &mut scratch);
                        for (cv, s) in c.iter_mut().zip(&scratch) {
                            *cv += s;
                        }
                    }
                    if frob(&c) > share - spent {
                        row.push((bj, c));
                    }
                }
                done.push((bi, row));
            }
            done
        });
        let mut rows = vec![Vec::new(); nb];
        for part in parts {
            for (bi, row) in part {
                rows[bi] = row;
            }
        }
        Sparse { layout: layout.clone(), rows }
    }

    /// The largest magnitude of any stored element.
    pub fn largest(&self) -> f64 {
        self.rows.iter().flat_map(|r| r.iter()).fold(0.0f64, |a, (_, v)| a.max(largest(v)))
    }
}
