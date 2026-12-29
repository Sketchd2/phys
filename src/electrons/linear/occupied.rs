//! The occupied space followed from one step of a solve to the next.
//!
//! The density is the projector onto the lowest `r` levels of `F x = e S x`, and
//! `r` is small: 40 of 1,096 for eight waters, 135 of 3,699 for 27. Between two
//! steps of a solve the space they span turns by little. Finding it from
//! nothing, by the levels of the whole matrix or by purifying it, is some tens of
//! products of the whole order; correcting the last one is some tens of products
//! of the whole order *by r*, a thirtieth of that.
//!
//! **The correction.** With `C` the last step's orbitals, orthonormal in the
//! overlap and turned so that `C^T F C` is diagonal, the lowest space of the new
//! `F` is spanned by `C + X`, `X` orthogonal to `C`, where to first order
//!
//! `P^T (F - e_i S) P x_i = -(F - e_i S) c_i`,
//!
//! `P` keeping to what is orthogonal to `C`. What is left out is of the third
//! order in `X` (the Riccati equation's one other term is `X F_ov X`, and `F_ov` is
//! itself of the size of `X`), so an `X` of 1e-2 leaves 1e-6 and that leaves
//! nothing. Each is solved by conjugate gradients, all the orbitals side by side.
//!
//! **What makes the gradients converge** is the last *whole* solution of the
//! same solve, `T` with `T^T S T = 1` and `T^T F0 T` diagonal: in its levels the new
//! matrix is nearly diagonal still, and dividing by the differences of the levels
//! is nearly the answer. It is only a preconditioner. What is converged is the
//! equation above, in the overlap itself, so nothing of `F0`, nor of the overlap's
//! inverse factor and its 1e-7 of error, is in the answer.
//!
//! **What makes it safe.** An iteration that starts from the last step's space can
//! end at a space that is stationary and not the lowest, where two levels have
//! crossed. So each answer is proved: `F - mu S` with the occupied space lifted
//! out of the way is positive definite, `mu` just above the highest occupied
//! level, exactly when every other level lies above `mu`
//! (`linalg::positive_definite`, a sixth of one whole product). Where that fails, or the
//! gradients meet a direction that goes down, or they take longer than starting
//! again would, the whole matrix is diagonalised, and becomes the new `T`.
//!
//! Nothing here knows the substance. It needs a gap, and a matrix without one is
//! never certified: the levels of the whole matrix are then what is used, and
//! the lack is said ([`Found::gap`]).

use super::super::linalg::{eigh, positive_definite, product_nt_shared, symmetric_product, transpose, Matrix};
use super::sparse::Sparse;

/// The largest turn of the occupied space, in the reference's levels, that is
/// taken as none.
const TURNED: f64 = 1e-12;

/// A turn below this that no longer falls has met the matrices' rounding, which
/// a basis nearly dependent magnifies: 5e-13 with an overlap down to 1e-8.
const ROUNDED: f64 = 1e-9;

/// Levels nearer than this, hartree, are one level: which of them is occupied is
/// not the matrix's to say.
pub const NO_GAP: f64 = 1e-6;

/// What a whole solution costs, in products of the whole order (`n^3`
/// multiplications each): two to the orthonormal basis, one and a half back, and the
/// eigensolver's tridiagonal form, its vectors' and the rotations', which are
/// slower for their size.
const WHOLE: usize = 12;

/// The levels and orbitals of a whole matrix.
pub(super) struct Reference {
    pub(super) levels: Vec<f64>,
    /// `T`, a row for each function, and on its side, a row for each level.
    by_function: Vec<f64>,
    pub(super) by_level: Vec<f64>,
}

/// The lowest space of one matrix.
pub struct Found {
    /// The orbitals, orthonormal in the overlap, a row of `n` each.
    pub orbitals: Vec<f64>,
    /// Their levels, ascending.
    pub levels: Vec<f64>,
    /// Steps of conjugate gradients, four products of `n x n x r` each.
    pub steps: usize,
    /// Whole matrices diagonalised.
    pub whole: usize,
    /// The largest correction still to be made, in the reference's levels. Not a number
    /// where none was made and the whole matrix's levels are used as they are.
    pub left: f64,
    /// From the highest occupied level to the next, where the whole matrix was
    /// diagonalised; otherwise it is only known to be more than [`NO_GAP`].
    pub gap: Option<f64>,
}

/// The overlap's side of the problem, the same for every matrix of a solve.
#[derive(Clone, Copy)]
pub struct Metric<'a> {
    pub overlap: &'a Matrix,
    /// `Z` with `Z^T S Z` the identity, or, where directions are left out, the
    /// projector onto the rest.
    pub factor: &'a Sparse,
    /// The directions left out, orthonormal, a row of as many for each function.
    pub out: Option<&'a [f64]>,
}

impl Metric<'_> {
    fn dropped(&self) -> usize {
        self.out.map_or(0, |o| o.len() / self.overlap.n)
    }
}

/// The occupied space of each spin, and the last whole solution.
#[derive(Default)]
pub struct Following {
    reference: Option<Reference>,
    last: [Option<Vec<f64>>; 2],
}

/// `x m` for the rows `x`, `k` long, and `m^T`'s rows given: as rows again.
pub(super) fn applied(m: &[f64], rows: usize, k: usize, x: &[f64]) -> Vec<f64> {
    let r = x.len() / k;
    let mut on_side = vec![0.0; rows * r];
    product_nt_shared(m, x, rows, r, k, &mut on_side);
    let mut out = vec![0.0; rows * r];
    transpose(&on_side, rows, r, &mut out);
    out
}

/// `a b^T` for rows of `k`.
pub(super) fn between(a: &[f64], b: &[f64], k: usize) -> Vec<f64> {
    let (m, n) = (a.len() / k, b.len() / k);
    let mut out = vec![0.0; m * n];
    product_nt_shared(a, b, m, n, k, &mut out);
    out
}

/// The rows `x` combined: row `i` of the result is `sum_j by[i][j] x_j`.
pub(super) fn combined(by: &[f64], x: &[f64], n: usize) -> Vec<f64> {
    let r = x.len() / n;
    let mut on_side = vec![0.0; n * r];
    transpose(x, r, n, &mut on_side);
    between(by, &on_side, r)
}

pub(super) fn less(x: &mut [f64], y: &[f64]) {
    x.iter_mut().zip(y).for_each(|(x, y)| *x -= y);
}

fn along(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// `M^(-1/2)` for a small positive definite `M`; `None` if it is not one.
fn inverse_root(m: Vec<f64>, r: usize) -> Option<Vec<f64>> {
    let (values, vectors) = eigh(&Matrix { n: r, a: m });
    if !(values[0] > 0.0) {
        return None;
    }
    let scaled: Vec<f64> = vectors.a.chunks_exact(r).flat_map(|row| row.iter().zip(&values).map(|(x, v)| x / v.sqrt().sqrt())).collect();
    Some(between(&scaled, &scaled, r))
}

/// Orbitals with what `F` and `S` make of them.
struct Space {
    c: Vec<f64>,
    fc: Vec<f64>,
    sc: Vec<f64>,
    levels: Vec<f64>,
}

impl Space {
    /// The span of the rows `c`, orthonormal and with `F` diagonal in it.
    fn of(c: Vec<f64>, f: &Matrix, s: &Matrix) -> Option<Space> {
        let n = f.n;
        let r = c.len() / n;
        let sc = applied(&s.a, n, n, &c);
        let fc = applied(&f.a, n, n, &c);
        let by = inverse_root(between(&c, &sc, n), r)?;
        let in_it = {
            let e = between(&c, &fc, n);
            let e = between(&combined(&by, &e, r), &by, r);
            Matrix { n: r, a: (0..r * r).map(|k| 0.5 * (e[k] + e[(k % r) * r + k / r])).collect() }
        };
        let (levels, vectors) = eigh(&in_it);
        // Row i of the turn is eigenvector i, over what makes the rows orthonormal.
        let turn = combined(&vectors.transpose().a, &by, r);
        Some(Space { c: combined(&turn, &c, n), fc: combined(&turn, &fc, n), sc: combined(&turn, &sc, n), levels })
    }
}

impl Reference {
    pub(super) fn of(f: &Matrix, metric: &Metric) -> Reference {
        let n = f.n;
        let z = metric.factor.to_dense().a;
        let mut on_side = vec![0.0; n * n];
        transpose(&z, n, n, &mut on_side);
        // (F Z)^T = Z^T F, then Z^T F Z, which is symmetric.
        let mut half = vec![0.0; n * n];
        product_nt_shared(&on_side, &f.a, n, n, n, &mut half);
        let mut whole = Matrix::zeros(n);
        symmetric_product(&half, &on_side, n, n, &mut whole.a);
        let mut kept = n;
        if let Some(out) = metric.out {
            // What was left out has no level of its own (zero, among the occupied
            // ones for all this knows): put above every level there is it comes
            // last, and is left off.
            let top = (0..n).map(|i| whole.a[i * n..(i + 1) * n].iter().map(|x| x.abs()).sum::<f64>()).fold(0.0, f64::max);
            whole.a.iter_mut().zip(&between(out, out, metric.dropped())).for_each(|(x, o)| *x += 2.0 * top * o);
            kept = n - metric.dropped();
        }
        let (mut levels, vectors) = eigh(&whole);
        levels.truncate(kept);
        let mut lowest = vec![0.0; kept * n];
        for (i, row) in vectors.a.chunks_exact(n).enumerate() {
            for (k, x) in row[..kept].iter().enumerate() {
                lowest[k * n + i] = *x;
            }
        }
        let mut by_function = vec![0.0; n * kept];
        product_nt_shared(&z, &lowest, n, kept, n, &mut by_function);
        let mut by_level = vec![0.0; n * kept];
        transpose(&by_function, n, kept, &mut by_level);
        Reference { levels, by_function, by_level }
    }

    /// `-(T^T x_i) / (level - e_i)` for the rows `x`: what mixes into orbital `i`,
    /// a row of a number for each level.
    fn mixing(&self, x: &[f64], n: usize, of: &[f64]) -> Vec<f64> {
        let (m, r) = (self.levels.len(), of.len());
        let mut in_levels = applied(&self.by_level, m, n, x);
        // The reference's own occupied levels are not what the correction is made
        // of; where the space has turned they show a little of it.
        let next = self.levels.get(r).copied().unwrap_or(f64::INFINITY);
        let least = (next - self.levels[r - 1]).max(NO_GAP);
        for (row, e) in in_levels.chunks_exact_mut(m).zip(of) {
            for (x, level) in row.iter_mut().zip(&self.levels) {
                *x /= -(level.max(next) - e).max(least);
            }
        }
        in_levels
    }

    /// [`Reference::mixing`] back in the functions, and the largest number in each
    /// of those turns.
    fn turn(&self, x: &[f64], n: usize, of: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let m = self.levels.len();
        let in_levels = self.mixing(x, n, of);
        let largest = in_levels.chunks_exact(m).map(|row| row.iter().fold(0.0f64, |a, x| a.max(x.abs()))).collect();
        (applied(&self.by_function, n, m, &in_levels), largest)
    }
}

impl Found {
    /// The density of the orbitals, and the same with each at its level.
    pub fn densities(&self) -> (Matrix, Matrix) {
        let r = self.levels.len();
        let n = self.orbitals.len() / r;
        let mut on_side = vec![0.0; n * r];
        transpose(&self.orbitals, r, n, &mut on_side);
        let (mut d, mut w) = (Matrix::zeros(n), Matrix::zeros(n));
        symmetric_product(&on_side, &on_side, n, r, &mut d.a);
        let at_levels: Vec<f64> = on_side.chunks_exact(r).flat_map(|row| row.iter().zip(&self.levels).map(|(x, e)| e * x)).collect();
        symmetric_product(&at_levels, &on_side, n, r, &mut w.a);
        (d, w)
    }
}

impl Following {
    /// To first order what the change `x` of the matrix on each occupied orbital
    /// (`F' c_i`, rows of `n`) mixes into it, by the last whole solution's levels
    /// and in them, where the overlap is the identity. `None` before there is one.
    pub fn mixing(&self, x: &[f64], n: usize, of: &[f64]) -> Option<Vec<f64>> {
        self.reference.as_ref().map(|r| r.mixing(x, n, of))
    }

    /// Rows of [`Following::mixing`]'s levels as rows of functions.
    pub fn in_functions(&self, x: &[f64], n: usize) -> Option<Vec<f64>> {
        self.reference.as_ref().map(|r| applied(&r.by_function, n, r.levels.len(), x))
    }

    /// The `r` lowest orbitals of `f` for spin `spin`.
    ///
    /// Panics if there are no orbitals or no room for one above them, which the
    /// caller settles without a matrix.
    pub fn lowest(&mut self, f: &Matrix, metric: &Metric, r: usize, spin: usize) -> Found {
        let n = f.n;
        assert!(r > 0 && r + metric.dropped() < n, "{r} orbitals of {n} functions");
        let mut steps = 0;
        if let (Some(reference), Some(last)) = (&self.reference, self.last[spin].take()) {
            if last.len() == r * n {
                if let Some(found) = converged(f, metric, reference, last, &mut steps) {
                    self.last[spin] = Some(found.orbitals.clone());
                    return found;
                }
            }
        }
        let reference = Reference::of(f, metric);
        let gap = reference.levels[r] - reference.levels[r - 1];
        let start = reference.by_level[..r * n].to_vec();
        let mut found = converged(f, metric, &reference, start.clone(), &mut steps).unwrap_or_else(|| {
            // Nothing above a gap to correct against: the levels as they are.
            let space = Space::of(start, f, metric.overlap).expect("orbitals of a whole matrix are independent");
            Found { orbitals: space.c, levels: space.levels, steps, whole: 0, left: f64::NAN, gap: None }
        });
        if gap < NO_GAP {
            eprintln!("  no gap: the highest occupied level and the next are {gap:.1e} hartree apart, and which is occupied is arbitrary");
        }
        self.last[spin] = Some(found.orbitals.clone());
        self.reference = Some(reference);
        (found.whole, found.gap) = (1, Some(gap));
        found
    }
}

/// The lowest space of `f` from the orbitals `c`, or `None` where it is not
/// reached or not the lowest.
fn converged(f: &Matrix, metric: &Metric, reference: &Reference, c: Vec<f64>, steps: &mut usize) -> Option<Found> {
    let (n, s) = (f.n, metric.overlap);
    let r = c.len() / n;
    let most = (WHOLE * n).div_ceil(4 * r).max(4);
    let from = *steps;
    let mut space = Space::of(c, f, s)?;
    let mut before = f64::INFINITY;
    let left = loop {
        // F c - e S c, orthogonal to the space by its levels.
        let mut residual = space.fc.clone();
        for ((x, sc), e) in residual.chunks_exact_mut(n).zip(space.sc.chunks_exact(n)).zip(&space.levels) {
            x.iter_mut().zip(sc).for_each(|(x, s)| *x -= e * s);
        }
        let off_space = |x: &mut [f64], along: &[f64], less_of: &[f64]| less(x, &combined(&between(x, along, n), less_of, n));
        let (mut z, sizes) = reference.turn(&residual, n, &space.levels);
        let size = sizes.iter().fold(0.0f64, |a, x| a.max(*x));
        if size < TURNED || (size < ROUNDED && size > 0.5 * before) {
            break size;
        }
        // The next space leaves the cube of this turn, so this one is not worth
        // solving further than that; nor in the end further than is taken as none,
        // for below it there is rounding only, and steps along that go anywhere.
        let enough = (0.1 * size.powi(3)).max(TURNED);
        if !(size < before) {
            return None;
        }
        before = size;
        off_space(&mut z, &space.sc, &space.c);
        let mut p = z.clone();
        let mut x = vec![0.0; r * n];
        // Minus the residual along z, for z is already the way down.
        // Each orbital goes on until its own turn is made, or no longer falls. Past
        // that its slope and curve are both rounding's, and their ratio anything:
        // carried along until the last was done, one came back from 1e-12 to 1e-8.
        let mut going: Vec<Option<(f64, usize)>> = sizes.iter().map(|s| (*s >= enough).then_some((*s, 0))).collect();
        let mut slope: Vec<f64> = residual.chunks_exact(n).zip(z.chunks_exact(n)).map(|(a, b)| -along(a, b)).collect();
        while going.iter().any(|g| g.is_some()) {
            if *steps - from >= most {
                return None;
            }
            *steps += 1;
            let mut ap = applied(&f.a, n, n, &p);
            let sp = applied(&s.a, n, n, &p);
            for ((x, sp), e) in ap.chunks_exact_mut(n).zip(sp.chunks_exact(n)).zip(&space.levels) {
                x.iter_mut().zip(sp).for_each(|(x, s)| *x -= e * s);
            }
            off_space(&mut ap, &space.c, &space.sc);
            for i in 0..r {
                let row = i * n..(i + 1) * n;
                let Some((least, _)) = going[i] else { continue };
                let curve = along(&p[row.clone()], &ap[row.clone()]);
                if !(curve > 0.0) {
                    if least < ROUNDED {
                        // Nothing is left of the turn to find a curve of.
                        going[i] = None;
                        continue;
                    }
                    // Down from an occupied level: this is not the lowest space.
                    return None;
                }
                let by = slope[i] / curve;
                x[row.clone()].iter_mut().zip(&p[row.clone()]).for_each(|(x, p)| *x += by * p);
                residual[row.clone()].iter_mut().zip(&ap[row]).for_each(|(x, p)| *x += by * p);
            }
            let (next, sizes) = reference.turn(&residual, n, &space.levels);
            for (going, size) in going.iter_mut().zip(sizes) {
                *going = going.and_then(|(least, since)| {
                    // Above rounding it falls unevenly, and is let.
                    let since = if size < least { 0 } else { since + 1 };
                    let stuck = size < ROUNDED && since >= if size < 10.0 * TURNED { 1 } else { 2 };
                    (size >= enough && !stuck).then_some((least.min(size), since))
                });
            }
            z = next;
            off_space(&mut z, &space.sc, &space.c);
            for i in (0..r).filter(|&i| going[i].is_some()) {
                let row = i * n..(i + 1) * n;
                let now = -along(&residual[row.clone()], &z[row.clone()]);
                let by = now / slope[i];
                slope[i] = now;
                p[row.clone()].iter_mut().zip(&z[row]).for_each(|(p, z)| *p = z + by * *p);
            }
        }
        x.iter_mut().zip(&space.c).for_each(|(x, c)| *x += c);
        space = Space::of(x, f, s)?;
    };
    lowest(f, metric, &space).then(|| Found { orbitals: space.c, levels: space.levels, steps: *steps, whole: 0, left, gap: None })
}

/// Whether every level of `f` that is not in the space lies above it.
///
/// `F - mu S + lift (S C)(S C)^T`: by the levels, `e - mu` for those not in the
/// space and `e - mu + lift > 0` for those that are. Definite over all the functions
/// it is definite over what is kept of them, so what is added for the
/// directions left out can only refuse, not pass.
fn lowest(f: &Matrix, metric: &Metric, space: &Space) -> bool {
    let n = f.n;
    let (r, lowest) = (space.levels.len(), space.levels[0]);
    let mu = space.levels[r - 1] + NO_GAP;
    let lift = (2.0 * (mu - lowest)).max(1.0).sqrt();
    // Both as one product: the space's columns and those of what was left out.
    let k = r + metric.dropped();
    let top = (0..n).map(|i| f.a[i * n + i].abs()).fold(1.0, f64::max).sqrt();
    let mut lifted = vec![0.0; n * k];
    for (i, row) in lifted.chunks_exact_mut(k).enumerate() {
        for (x, sc) in row.iter_mut().zip(space.sc.chunks_exact(n)) {
            *x = lift * sc[i];
        }
        if let Some(out) = metric.out {
            row[r..].iter_mut().zip(&out[i * (k - r)..]).for_each(|(x, o)| *x = top * o);
        }
    }
    let mut a = vec![0.0; n * n];
    symmetric_product(&lifted, &lifted, n, k, &mut a);
    for (a, (f, s)) in a.iter_mut().zip(f.a.iter().zip(&metric.overlap.a)) {
        *a += f - mu * s;
    }
    positive_definite(&mut a, n)
}

#[cfg(test)]
mod tests {
    use super::super::super::linalg::{generalised, orthogonaliser};
    use super::super::sparse::Layout;
    use super::*;

    fn wave(i: usize, j: usize, by: f64) -> f64 {
        let (i, j) = (i.max(j) as f64, i.min(j) as f64);
        (i * 7.919 + j * 104.729 + by * (1.0 + i * j)).sin()
    }

    struct Made {
        s: Matrix,
        z: Sparse,
        out: Vec<f64>,
    }

    /// An overlap whose functions are not independent and, for `redundant` of them,
    /// all but made by the others.
    fn overlap(n: usize, redundant: usize) -> Made {
        let mut b: Vec<f64> = (0..n * n).map(|k| if k / n == k % n { 1.0 } else { 0.4 * wave(k / n, k % n, 0.0) / (n as f64).sqrt() }).collect();
        for i in 0..redundant {
            let (from, to) = b.split_at_mut((n - redundant) * n);
            to[i * n..(i + 1) * n].iter_mut().zip(&from[i * n..]).for_each(|(x, y)| *x = y + 1e-6 * *x);
        }
        let mut s = Matrix::zeros(n);
        symmetric_product(&b, &b, n, n, &mut s.a);
        let (values, vectors) = eigh(&s);
        assert!(values[redundant] > 1e-8 && (redundant == 0 || values[redundant - 1] < 1e-8));
        let v: Vec<f64> = vectors.a.chunks_exact(n).flat_map(|row| (redundant..n).map(|k| row[k] * values[k].powf(-0.25)).collect::<Vec<_>>()).collect();
        let z = Matrix { n, a: between(&v, &v, n - redundant) };
        Made { z: Sparse::from_dense(&z, &Layout::uniform(n, 9), 0.0), out: vectors.a.chunks_exact(n).flat_map(|row| &row[..redundant]).copied().collect(), s }
    }

    impl Made {
        fn metric(&self) -> Metric<'_> {
            Metric { overlap: &self.s, factor: &self.z, out: (!self.out.is_empty()).then_some(&self.out[..]) }
        }

        /// `S C e C^T S` over orbitals of these levels: the matrix that has them.
        fn with_levels(&self, levels: &[f64], by: f64) -> Matrix {
            let n = self.s.n;
            let turned = Matrix { n, a: (0..n * n).map(|k| wave(k / n, k % n, 0.0) + by * wave(k / n, k % n, 1.0)).collect() };
            let c = eigh(&turned).1.a;
            // Orthonormal in the overlap: Z times the kept part of a turn.
            let zc = between(&self.z.to_dense().a, &Matrix { n, a: c }.transpose().a, n);
            let szc = between(&self.s.a, &Matrix { n, a: zc }.transpose().a, n);
            let at: Vec<f64> = szc.chunks_exact(n).flat_map(|row| row.iter().zip(levels).map(|(x, e)| x * e)).collect();
            let mut f = Matrix::zeros(n);
            symmetric_product(&at, &szc, n, n, &mut f.a);
            f
        }
    }

    fn density(f: &Matrix, s: &Matrix, r: usize) -> (Matrix, f64) {
        let (x, m) = orthogonaliser(s, 1e-8);
        let (levels, c) = generalised(f, &x, m);
        let l: Vec<f64> = c.chunks_exact(m).flat_map(|row| &row[..r]).copied().collect();
        (Matrix { n: f.n, a: between(&l, &l, r) }, levels[..r].iter().sum())
    }

    fn far(a: &Matrix, b: &Matrix) -> f64 {
        a.a.iter().zip(&b.a).fold(0.0, |m, (x, y)| m.max((x - y).abs()))
    }

    /// Followed over matrices that turn, and then over one in which a level from
    /// above has gone below the occupied ones: the space followed is then
    /// stationary still, and wrong. (Without the proof, or with it always saying
    /// yes, the last two fail by a whole orbital.)
    #[test]
    fn the_occupied_space_is_followed_and_is_always_the_lowest() {
        for redundant in [0, 3] {
            let (n, r) = (90, 4);
            let made = overlap(n, redundant);
            let mut following = Following::default();
            let mut levels: Vec<f64> = (0..n).map(|i| if i < r { -2.0 + 0.3 * i as f64 } else { 0.2 + 0.05 * (i - r) as f64 }).collect();
            let mut whole = 0;
            for (step, by) in [0.0, 1e-3, 2e-3, 2.1e-3].into_iter().enumerate() {
                let f = made.with_levels(&levels, by);
                let found = following.lowest(&f, &made.metric(), r, 0);
                let (d, _) = found.densities();
                let (want, sum) = density(&f, &made.s, r);
                println!("  {redundant} left out, step {step}: {} steps, whole {}, left {:.1e}, off {:.1e}, levels {:.1e}", found.steps, found.whole, found.left, far(&d, &want), found.levels.iter().sum::<f64>() - sum);
                assert!(far(&d, &want) < 1e-8, "step {step}: {:.1e}", far(&d, &want));
                assert!(step == 0 || redundant > 0 || found.whole == 0, "step {step} was not followed");
                whole += found.whole;
            }
            assert!(whole < 4, "nothing was followed");
            for (down, by) in [(-3.0, 2.1e-3), (-1.5, 2.2e-3)] {
                levels[n - 1] = down;
                let f = made.with_levels(&levels, by);
                let found = following.lowest(&f, &made.metric(), r, 0);
                let (want, sum) = density(&f, &made.s, r);
                assert!((found.levels.iter().sum::<f64>() - sum).abs() < 1e-9, "a level that came down to {down} was missed: {:?}", found.levels);
                assert!(far(&found.densities().0, &want) < 1e-7);
            }
        }
    }

    /// Two levels alike, one of them occupied: the levels are right, the density is
    /// that many electrons', and that there is no gap is said.
    #[test]
    fn a_matrix_without_a_gap_is_said_to_have_none() {
        let (n, r) = (60, 5);
        let made = overlap(n, 0);
        let mut levels: Vec<f64> = (0..n).map(|i| -1.0 + 0.1 * i as f64).collect();
        levels[r] = levels[r - 1];
        let mut following = Following::default();
        for by in [0.0, 1e-4] {
            let f = made.with_levels(&levels, by);
            let found = following.lowest(&f, &made.metric(), r, 0);
            assert!(found.gap.is_some_and(|g| g < NO_GAP), "gap {:?}", found.gap);
            assert!((found.levels.iter().sum::<f64>() - levels[..r].iter().sum::<f64>()).abs() < 1e-10);
            assert!((found.densities().0.dot(&made.s) - r as f64).abs() < 1e-10);
        }
    }
}
