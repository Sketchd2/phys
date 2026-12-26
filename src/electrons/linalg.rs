//! Dense symmetric linear algebra, without dependencies.
//!
//! The core crate has none and builds for wasm32, so the eigensolver an
//! electronic-structure calculation needs is written here: Householder
//! reduction to tridiagonal form followed by the implicit QL algorithm — the
//! EISPACK routines `tred2` and `tql2`, in the form JAMA made familiar. It is
//! `O(n^3)` and stable, which is all a self-consistent field asks of it.

/// A square matrix, row-major.
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix {
    pub n: usize,
    pub a: Vec<f64>,
}

impl Matrix {
    pub fn zeros(n: usize) -> Matrix {
        Matrix { n, a: vec![0.0; n * n] }
    }

    pub fn identity(n: usize) -> Matrix {
        let mut m = Matrix::zeros(n);
        for i in 0..n {
            m.a[i * n + i] = 1.0;
        }
        m
    }

    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.a[i * self.n + j]
    }

    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        self.a[i * self.n + j] = v;
    }

    #[inline]
    pub fn add(&mut self, i: usize, j: usize, v: f64) {
        self.a[i * self.n + j] += v;
    }

    pub fn transpose(&self) -> Matrix {
        let n = self.n;
        let mut t = Matrix::zeros(n);
        for i in 0..n {
            for j in 0..n {
                t.a[j * n + i] = self.a[i * n + j];
            }
        }
        t
    }

    /// `self * other`.
    pub fn mul(&self, other: &Matrix) -> Matrix {
        let n = self.n;
        let mut c = Matrix::zeros(n);
        for i in 0..n {
            for k in 0..n {
                let aik = self.a[i * n + k];
                if aik == 0.0 {
                    continue;
                }
                let row = &other.a[k * n..k * n + n];
                let out = &mut c.a[i * n..i * n + n];
                for j in 0..n {
                    out[j] += aik * row[j];
                }
            }
        }
        c
    }

    /// `trace(self * other)`, without forming the product.
    pub fn dot(&self, other: &Matrix) -> f64 {
        // trace(A B) = sum_ij A_ij B_ji
        let n = self.n;
        let mut s = 0.0;
        for i in 0..n {
            for j in 0..n {
                s += self.a[i * n + j] * other.a[j * n + i];
            }
        }
        s
    }

    /// Largest absolute difference from the transpose.
    pub fn asymmetry(&self) -> f64 {
        let n = self.n;
        let mut worst: f64 = 0.0;
        for i in 0..n {
            for j in 0..i {
                worst = worst.max((self.a[i * n + j] - self.a[j * n + i]).abs());
            }
        }
        worst
    }
}

/// Eigenvalues ascending, and eigenvectors as the *columns* of the returned
/// matrix, of a symmetric matrix.
///
/// Householder reduction to a tridiagonal matrix and implicit QL on that. The
/// working matrix is held on its side, row `j` being column `j` of what the
/// textbook writes, so that every inner loop runs along memory; the work on
/// separate rows is shared among threads; and the QL sweeps' rotations are saved
/// up and applied to a strip of the vectors at a time, small enough for the
/// cache. Written as the textbook has it, down the columns, one thread took
/// nine minutes at 3,699 functions. Sums that threads share are cut the same way
/// on every machine, so the result does not depend on how many there are.
pub fn eigh(m: &Matrix) -> (Vec<f64>, Matrix) {
    let n = m.n;
    if n == 0 {
        return (Vec::new(), Matrix::zeros(0));
    }
    if n >= SHARED_ORDER {
        return super::eigen::eigh(m);
    }
    let mut t = m.transpose().a;
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n];
    tridiagonal(&mut t, &mut d, &mut e);
    in_order(t, d, e)
}

/// The levels of the tridiagonal matrix `d` with `e` between them, and its vectors
/// as columns.
pub(super) fn small_tridiagonal(d: &[f64], e: &[f64]) -> (Vec<f64>, Matrix) {
    let mut before = vec![0.0; d.len()];
    before[1..].copy_from_slice(e);
    in_order(Matrix::identity(d.len()).a, d.to_vec(), before)
}

/// The levels of the tridiagonal `d`, `e` ascending, and the vectors in `t`'s rows,
/// turned with them, as columns.
fn in_order(mut t: Vec<f64>, mut d: Vec<f64>, mut e: Vec<f64>) -> (Vec<f64>, Matrix) {
    let n = d.len();
    implicit_ql(&mut t, &mut d, &mut e);
    // Sort ascending, carrying the vectors.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| d[a].total_cmp(&d[b]));
    let values: Vec<f64> = order.iter().map(|&k| d[k]).collect();
    let mut vectors = Matrix::zeros(n);
    const SIDE: usize = 16;
    for from in (0..n).step_by(SIDE) {
        for row in 0..n {
            for col in from..(from + SIDE).min(n) {
                vectors.a[row * n + col] = t[order[col] * n + row];
            }
        }
    }
    (values, vectors)
}

/// The eigensolver's inner loops, compiled for the processor's vectors where it
/// has them. Multiply and add are separate, so the bits do not depend on it.
macro_rules! along {
    ($(#[$doc:meta])* $name:ident, $wide:ident, $body:ident, ($($arg:ident: $t:ty),*) $(-> $r:ty)?, $code:block) => {
        #[inline(always)]
        fn $body($($arg: $t),*) $(-> $r)? $code

        #[cfg(target_arch = "x86_64")]
        #[target_feature(enable = "avx2")]
        unsafe fn $wide($($arg: $t),*) $(-> $r)? {
            $body($($arg),*)
        }

        $(#[$doc])*
        pub(super) fn $name($($arg: $t),*) $(-> $r)? {
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") {
                // SAFETY: the processor has the feature the function is compiled for.
                return unsafe { $wide($($arg),*) };
            }
            $body($($arg),*)
        }
    };
}

along!(
    /// `sum_k a_k b_k`, in eight sums side by side.
    dot, dot_wide, dot_body, (a: &[f64], b: &[f64]) -> f64, {
        let mut sums = [0.0; 8];
        let (ca, cb) = (a.chunks_exact(8), b.chunks_exact(8));
        let rest: f64 = ca.remainder().iter().zip(cb.remainder()).map(|(x, y)| x * y).sum();
        for (a, b) in ca.zip(cb) {
            for l in 0..8 {
                sums[l] += a[l] * b[l];
            }
        }
        rest + ((sums[0] + sums[4]) + (sums[1] + sums[5])) + ((sums[2] + sums[6]) + (sums[3] + sums[7]))
    }
);

along!(
    /// `y_k += a x_k + b z_k`.
    add_two, add_two_wide, add_two_body, (y: &mut [f64], a: f64, x: &[f64], b: f64, z: &[f64]), {
        for ((y, x), z) in y.iter_mut().zip(x).zip(z) {
            *y += a * x + b * z;
        }
    }
);

along!(
    /// `y_k += a x_k`.
    add_one, add_one_wide, add_one_body, (y: &mut [f64], a: f64, x: &[f64]), {
        for (y, x) in y.iter_mut().zip(x) {
            *y += a * x;
        }
    }
);

along!(
    /// `y_k += a x_k`, and `sum_k x_k z_k`: one reading of a row for both.
    add_and_dot, add_and_dot_wide, add_and_dot_body, (y: &mut [f64], a: f64, x: &[f64], z: &[f64]) -> f64, {
        let mut sums = [0.0; 8];
        let (mut cy, cx, cz) = (y.chunks_exact_mut(8), x.chunks_exact(8), z.chunks_exact(8));
        let mut rest = 0.0;
        for ((y, x), z) in cy.by_ref().zip(cx.clone()).zip(cz.clone()) {
            for l in 0..8 {
                sums[l] += x[l] * z[l];
                y[l] += a * x[l];
            }
        }
        for ((y, x), z) in cy.into_remainder().iter_mut().zip(cx.remainder()).zip(cz.remainder()) {
            rest += x * z;
            *y += a * x;
        }
        rest + ((sums[0] + sums[4]) + (sums[1] + sums[5])) + ((sums[2] + sums[6]) + (sums[3] + sums[7]))
    }
);

along!(
    /// The rotations `(i, c, s)` in turn, each of rows `i` and `i + 1` of a strip
    /// `width` wide.
    rotate, rotate_wide, rotate_body, (strip: &mut [f64], width: usize, rotations: &[(usize, f64, f64)]), {
        for &(i, c, s) in rotations {
            let (low, high) = strip[i * width..(i + 2) * width].split_at_mut(width);
            for (x, y) in low.iter_mut().zip(high) {
                let h = *y;
                *y = s * *x + c * h;
                *x = c * *x - s * h;
            }
        }
    }
);

/// Below this order a step is one thread's.
const SHARED_ORDER: usize = 256;

/// The rows `0..i` of a triangle whose row `j` has `i - j` numbers, cut into
/// pieces of equal area; as many whatever the machine.
fn triangle_pieces(i: usize) -> Vec<std::ops::Range<usize>> {
    let pieces = if i < SHARED_ORDER { 1 } else { 12 };
    let edge = |p: usize| if p == pieces { i } else { (i as f64 * (1.0 - (1.0 - p as f64 / pieces as f64).sqrt())) as usize };
    (0..pieces).map(|p| edge(p)..edge(p + 1)).collect()
}

/// `with(row index, row)` for the first `rows` rows of `t`, `n` wide, shared
/// among threads where there is enough of them.
fn for_rows(t: &mut [f64], n: usize, pieces: &[std::ops::Range<usize>], with: &(dyn Fn(usize, &mut [f64]) + Sync)) {
    #[cfg(not(target_arch = "wasm32"))]
    if pieces.len() > 1 {
        let workers = workers();
        // Each piece's rows, taken in turn by the threads.
        let mut shares: Vec<Vec<(usize, &mut [f64])>> = (0..workers).map(|_| Vec::new()).collect();
        let mut rest = t;
        for (p, range) in pieces.iter().enumerate() {
            let (mine, others) = rest.split_at_mut(range.len() * n);
            rest = others;
            shares[p % workers].push((range.start, mine));
        }
        std::thread::scope(|scope| {
            for share in shares {
                scope.spawn(move || {
                    for (first, rows) in share {
                        for (j, row) in rows.chunks_exact_mut(n).enumerate() {
                            with(first + j, row);
                        }
                    }
                });
            }
        });
        return;
    }
    let rows: usize = pieces.iter().map(|p| p.len()).sum();
    for (j, row) in t[..rows * n].chunks_exact_mut(n).enumerate() {
        with(j, row);
    }
}

/// The symmetric matrix `t` (its lower triangle, on its side) to tridiagonal
/// form, `d` and `e`, leaving in `t` the transformation that does it.
fn tridiagonal(t: &mut [f64], d: &mut [f64], e: &mut [f64]) {
    let n = d.len();
    for j in 0..n {
        d[j] = t[j * n + n - 1];
    }
    for i in (1..n).rev() {
        let mut h = 0.0;
        let scale: f64 = d[..i].iter().map(|x| x.abs()).sum();
        if scale == 0.0 {
            e[i] = d[i - 1];
            for j in 0..i {
                d[j] = t[j * n + i - 1];
                t[j * n + i] = 0.0;
                t[i * n + j] = 0.0;
            }
        } else {
            for x in d[..i].iter_mut() {
                *x /= scale;
                h += *x * *x;
            }
            let f = d[i - 1];
            let g = if f > 0.0 { -h.sqrt() } else { h.sqrt() };
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            t[i * n..i * n + i].copy_from_slice(&d[..i]);
            // e = A d, from the lower triangle: each row gives its own sum and
            // adds into the others', in each piece's own copy.
            let pieces = triangle_pieces(i);
            let (matrix, v) = (&*t, &d[..i]);
            let parts = super::scf::parallel_interleaved(pieces.len(), &|it: &mut dyn Iterator<Item = usize>| {
                it.map(|p| {
                    let mut own = vec![0.0; i];
                    for j in pieces[p].clone() {
                        let row = &matrix[j * n + j + 1..j * n + i];
                        own[j] += matrix[j * n + j] * v[j] + dot(row, &v[j + 1..]);
                        add_one(&mut own[j + 1..], v[j], row);
                    }
                    (p, own)
                }).collect::<Vec<_>>()
            });
            let mut parts: Vec<(usize, Vec<f64>)> = parts.into_iter().flatten().collect();
            parts.sort_by_key(|p| p.0);
            e[..i].fill(0.0);
            for (_, own) in &parts {
                add_one(&mut e[..i], 1.0, own);
            }
            let mut f = 0.0;
            for j in 0..i {
                e[j] /= h;
                f += e[j] * d[j];
            }
            let hh = f / (h + h);
            for j in 0..i {
                e[j] -= hh * d[j];
            }
            let (u, w) = (&d[..i], &e[..i]);
            for_rows(t, n, &pieces, &|j, row| add_two(&mut row[j..i], -u[j], &w[j..], -w[j], &u[j..]));
            for j in 0..i {
                d[j] = t[j * n + i - 1];
                t[j * n + i] = 0.0;
            }
        }
        d[i] = h;
    }
    for i in 0..n - 1 {
        t[i * n + n - 1] = t[i * n + i];
        t[i * n + i] = 1.0;
        let h = d[i + 1];
        if h != 0.0 {
            let (before, after) = t.split_at_mut((i + 1) * n);
            let u = &mut after[..=i];
            for (d, u) in d.iter_mut().zip(&*u) {
                *d = u / h;
            }
            let (u, d) = (&*u, &d[..=i]);
            let pieces: Vec<_> = if i < SHARED_ORDER { vec![0..i + 1] } else { (0..12).map(|p| p * (i + 1) / 12..(p + 1) * (i + 1) / 12).collect() };
            for_rows(before, n, &pieces, &|_, row| {
                let row = &mut row[..=i];
                let g = dot(u, row);
                add_one(row, -g, d);
            });
        }
        t[(i + 1) * n..=(i + 1) * n + i].fill(0.0);
    }
    for j in 0..n {
        d[j] = t[j * n + n - 1];
        t[j * n + n - 1] = 0.0;
    }
    t[n * n - 1] = 1.0;
    e[0] = 0.0;
}

/// Implicit QL on the tridiagonal `d`, `e`: the eigenvalues into `d`, and the
/// rows of `t` turned with them.
fn implicit_ql(t: &mut [f64], d: &mut [f64], e: &mut [f64]) {
    let n = d.len();
    e.copy_within(1.., 0);
    e[n - 1] = 0.0;
    let mut f = 0.0;
    let mut tst1: f64 = 0.0;
    let eps = f64::EPSILON;
    // The values do not need the vectors, so their rotations wait until there
    // are enough to be worth a pass.
    let enough = 48 * n;
    let mut waiting: Vec<(usize, f64, f64)> = Vec::with_capacity(enough + n);
    for l in 0..n {
        tst1 = tst1.max(d[l].abs() + e[l].abs());
        let mut m = l;
        while m < n && e[m].abs() > eps * tst1 {
            m += 1;
        }
        if m > l {
            loop {
                let mut g = d[l];
                let mut p = (d[l + 1] - g) / (2.0 * e[l]);
                let mut r = p.hypot(1.0);
                if p < 0.0 {
                    r = -r;
                }
                d[l] = e[l] / (p + r);
                d[l + 1] = e[l] * (p + r);
                let dl1 = d[l + 1];
                let mut h = g - d[l];
                for x in d[l + 2..].iter_mut() {
                    *x -= h;
                }
                f += h;
                p = d[m];
                let (mut c, mut c2, mut c3) = (1.0, 1.0, 1.0);
                let el1 = e[l + 1];
                let (mut s, mut s2) = (0.0, 0.0);
                for i in (l..m).rev() {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * e[i];
                    h = c * p;
                    r = p.hypot(e[i]);
                    e[i + 1] = s * r;
                    s = e[i] / r;
                    c = p / r;
                    p = c * d[i] - s * g;
                    d[i + 1] = h + s * (c * g + s * d[i]);
                    waiting.push((i, c, s));
                }
                if waiting.len() >= enough {
                    turn(t, n, &waiting);
                    waiting.clear();
                }
                p = -s * s2 * c3 * el1 * e[l] / dl1;
                e[l] = s * p;
                d[l] = c * p;
                if e[l].abs() <= eps * tst1 {
                    break;
                }
            }
        }
        d[l] += f;
        e[l] = 0.0;
    }
    turn(t, n, &waiting);
}

/// The rotations of rows of `t`, `n` square, a strip of its columns at a time.
fn turn(t: &mut [f64], n: usize, rotations: &[(usize, f64, f64)]) {
    if rotations.is_empty() {
        return;
    }
    const STRIP: usize = 32;
    let strips = n.div_ceil(STRIP);
    let columns = |k: usize| k * STRIP..((k + 1) * STRIP).min(n);
    let whole = &*t;
    let done = super::scf::parallel_interleaved(if n < SHARED_ORDER { 1 } else { strips }, &|it: &mut dyn Iterator<Item = usize>| {
        it.flat_map(|k| if n < SHARED_ORDER { 0..strips } else { k..k + 1 }).map(|k| {
            let at = columns(k);
            let width = at.len();
            let mut strip = vec![0.0; n * width];
            for (to, row) in strip.chunks_exact_mut(width).zip(whole.chunks_exact(n)) {
                to.copy_from_slice(&row[at.clone()]);
            }
            rotate(&mut strip, width, rotations);
            (k, strip)
        }).collect::<Vec<_>>()
    });
    for (k, strip) in done.into_iter().flatten() {
        let at = columns(k);
        for (row, from) in t.chunks_exact_mut(n).zip(strip.chunks_exact(at.len())) {
            row[at.clone()].copy_from_slice(from);
        }
    }
}

/// A transformation `X` with `X^T S X = 1`, from the overlap `S` of a basis
/// that may be nearly linearly dependent.
///
/// Canonical orthogonalisation: eigenvectors of `S` scaled by `s^-1/2`, with
/// those whose eigenvalue is below `threshold` *dropped* rather than inverted.
/// An even-tempered basis grown towards completeness becomes nearly dependent
/// by construction, and inverting a 1e-10 eigenvalue amplifies round-off by
/// 1e5. Returns `X` as `n` rows by `m` columns (row-major), and `m`.
pub fn orthogonaliser(s: &Matrix, threshold: f64) -> (Vec<f64>, usize) {
    let n = s.n;
    let (vals, vecs) = eigh(s);
    let keep: Vec<usize> = (0..n).filter(|&k| vals[k] > threshold).collect();
    let m = keep.len();
    let mut x = vec![0.0; n * m];
    for (col, &k) in keep.iter().enumerate() {
        let f = 1.0 / vals[k].sqrt();
        for row in 0..n {
            x[row * m + col] = vecs.get(row, k) * f;
        }
    }
    (x, m)
}

/// `X^T A X` for `X` of `n` rows by `m` columns.
pub fn congruence(x: &[f64], m: usize, a: &Matrix) -> Matrix {
    let n = a.n;
    // T = A X  (n x m)
    let mut t = vec![0.0; n * m];
    for i in 0..n {
        for k in 0..n {
            let aik = a.a[i * n + k];
            if aik == 0.0 {
                continue;
            }
            for j in 0..m {
                t[i * m + j] += aik * x[k * m + j];
            }
        }
    }
    let mut out = Matrix::zeros(m);
    for i in 0..m {
        for k in 0..n {
            let xki = x[k * m + i];
            if xki == 0.0 {
                continue;
            }
            for j in 0..m {
                out.a[i * m + j] += xki * t[k * m + j];
            }
        }
    }
    out
}

/// Solve `F C = S C e` for symmetric `F` and positive-definite `S`, given the
/// orthogonaliser of `S`: eigenvalues ascending and coefficients as the columns
/// of an `n x m` row-major array.
pub fn generalised(f: &Matrix, x: &[f64], m: usize) -> (Vec<f64>, Vec<f64>) {
    let n = f.n;
    let fp = congruence(x, m, f);
    let (e, cp) = eigh(&fp);
    let mut c = vec![0.0; n * m];
    for i in 0..n {
        for k in 0..m {
            let xik = x[i * m + k];
            if xik == 0.0 {
                continue;
            }
            for j in 0..m {
                c[i * m + j] += xik * cp.get(k, j);
            }
        }
    }
    (e, c)
}

/// `out[i][j] = sum_p a[i][p] b[j][p]`: `a` is `m x kd` and `b` is `n x kd`,
/// both rows contiguous, `out` is `m x n` and is overwritten.
///
/// Every dense product in a grid integral takes this shape once its operands
/// are laid out by function, and it is a third or more of a solve. `b` is
/// packed a tile's columns at a time so that they load together, and the
/// result is built in tiles large enough that no sum waits for its last
/// addition: 6 by 8 where the processor has four-wide vectors, 8 by 16 where
/// it has eight-wide ones, chosen at run time.
///
/// Each element is summed over `p` in order with a *fused* multiply-add, whose
/// result is exactly specified, so it is the same to the last bit whatever the
/// tile or the processor, and equal to the plain loop with `f64::mul_add`. (It
/// was a separate multiply and add, with the same guarantee at half the
/// processor's speed.) A processor with no such instruction computes the same
/// numbers by the library, slowly.
pub fn product_nt(a: &[f64], b: &[f64], m: usize, n: usize, kd: usize, out: &mut [f64]) {
    assert!(a.len() >= m * kd && b.len() >= n * kd && out.len() >= m * n);
    product::<false>(a, b, n, kd, std::slice::from_ref(&(0..m)), out, Into { stride: n, onto: false });
}

/// [`product_nt`] for a square result of which only the upper triangle
/// (`j >= i`) is wanted, as when the result is known to be symmetric: those
/// entries are the same to the bit as [`product_nt`] gives, and tiles wholly
/// below the diagonal are not computed, which is nearly half the work. Entries
/// below the diagonal are left as they were or written, unspecified.
pub fn product_nt_upper(a: &[f64], b: &[f64], n: usize, kd: usize, out: &mut [f64]) {
    assert!(a.len() >= n * kd && b.len() >= n * kd && out.len() >= n * n);
    product::<true>(a, b, n, kd, std::slice::from_ref(&(0..n)), out, Into { stride: n, onto: false });
}

/// The second factor of [`product_nt`] laid out once for many products with it,
/// each of a few rows: threads that share it do not each fill the memory's
/// bandwidth making their own.
pub struct Laid {
    n: usize,
    kd: usize,
    by: Tiles,
}

/// By the width of the processor's tiles.
enum Tiles {
    #[cfg(target_arch = "x86_64")]
    Sixteen(Vec<[f64; 16]>),
    #[cfg(target_arch = "x86_64")]
    Eight(Vec<[f64; 8]>),
    Four(Vec<[f64; 4]>),
}

impl Laid {
    /// `b`'s `n` rows of `kd`.
    pub fn of(b: &[f64], n: usize, kd: usize) -> Laid {
        assert!(b.len() >= n * kd && kd > 0);
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx512f") {
                return Laid { n, kd, by: Tiles::Sixteen(laid_out(b, n, kd)) };
            }
            if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
                return Laid { n, kd, by: Tiles::Eight(laid_out(b, n, kd)) };
            }
        }
        Laid { n, kd, by: Tiles::Four(laid_out(b, n, kd)) }
    }

    /// `a b^T` for the `m` rows of `a`, from `b`'s row `left` or a few before it on:
    /// which, is returned, and `out` holds `m` rows of the rest. The numbers are
    /// [`product_nt`]'s to the bit.
    pub fn times(&self, a: &[f64], m: usize, left: usize, out: &mut Vec<f64>) -> usize {
        assert!(a.len() >= m * self.kd && left < self.n && m > 0);
        let rows = 0..m;
        let whole = std::slice::from_ref(&rows);
        let width = match &self.by {
            #[cfg(target_arch = "x86_64")]
            Tiles::Sixteen(_) => 16,
            #[cfg(target_arch = "x86_64")]
            Tiles::Eight(_) => 8,
            Tiles::Four(_) => 4,
        };
        let from = left - left % width;
        let n = self.n - from;
        out.resize(m * n, 0.0);
        match &self.by {
            // SAFETY: laid out so only where the tile's features were found.
            #[cfg(target_arch = "x86_64")]
            Tiles::Sixteen(b) => tiles_of::<false, 8, 16>(a, b, n, self.kd, whole, out, Into { stride: n, onto: false }, &|a, b, s| unsafe { tile_avx512(a, b, s) }),
            // SAFETY: as above.
            #[cfg(target_arch = "x86_64")]
            Tiles::Eight(b) => tiles_of::<false, 6, 8>(a, b, n, self.kd, whole, out, Into { stride: n, onto: false }, &|a, b, s| unsafe { tile_avx2(a, b, s) }),
            Tiles::Four(b) => tiles_of::<false, 4, 4>(a, b, n, self.kd, whole, out, Into { stride: n, onto: false }, &tile),
        }
        from
    }
}

/// The rows `rows` of `a b^T` (all of them, or a share), on as many threads as
/// there are pieces of `rows`.
#[allow(clippy::too_many_arguments)]
fn product<const UPPER: bool>(a: &[f64], b: &[f64], n: usize, kd: usize, pieces: &[std::ops::Range<usize>], out: &mut [f64], to: Into) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx512f") {
            // SAFETY: the tile's feature has just been found.
            tiles::<UPPER, 8, 16>(a, b, n, kd, pieces, out, to, &|a, b, s| unsafe { tile_avx512(a, b, s) });
            return;
        }
        if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
            // SAFETY: the tile's features have just been found.
            tiles::<UPPER, 6, 8>(a, b, n, kd, pieces, out, to, &|a, b, s| unsafe { tile_avx2(a, b, s) });
            return;
        }
    }
    tiles::<UPPER, 4, 4>(a, b, n, kd, pieces, out, to, &tile);
}

/// [`product_nt`]'s tiles, each made by `tile(rows of a, packed columns of b, the
/// sums so far)`. The last tiles are filled up: rows with a repeat of the last
/// one, columns with zeros.
///
/// `b` is packed once, for every thread. The sums are taken [`DEEP`] terms at a
/// time so that a tile's columns of `b` stay in the nearest cache, and all of
/// a band of rows' terms before the next band's, so that the band of the result
/// stays in the next: taken instead for the whole result at each depth, a large
/// product was mostly spent carrying the result to memory and back.
#[allow(clippy::too_many_arguments)]
fn tiles<const UPPER: bool, const R: usize, const C: usize>(a: &[f64], b: &[f64], n: usize, kd: usize, pieces: &[std::ops::Range<usize>], out: &mut [f64], to: Into, tile: &(dyn Fn([&[f64]; R], &[[f64; C]], [[f64; C]; R]) -> [[f64; C]; R] + Sync)) {
    if pieces.last().map_or(0, |p| p.end) > 0 && n > 0 {
        tiles_of::<UPPER, R, C>(a, &laid_out(b, n, kd), n, kd, pieces, out, to, tile);
    }
}

/// `b`'s `n` rows of `kd` as the tiles read them.
fn laid_out<const C: usize>(b: &[f64], n: usize, kd: usize) -> Vec<[f64; C]> {
    // b's rows C at a time, interleaved, a depth after another:
    // panel[from blocks + jb deep + p][c] = b[C jb + c][from + p].
    let blocks = n.div_ceil(C);
    let mut panel = vec![[0.0; C]; blocks * kd];
    for from in (0..kd).step_by(DEEP) {
        let deep = DEEP.min(kd - from);
        for (j, row) in b.chunks_exact(kd).take(n).enumerate() {
            let (jb, c) = (j / C, j % C);
            let at = from * blocks + jb * deep;
            for (to, y) in panel[at..at + deep].iter_mut().zip(&row[from..from + deep]) {
                to[c] = *y;
            }
        }
    }
    panel
}

/// Where a product's result goes.
#[derive(Clone, Copy)]
struct Into {
    /// From the start of one row to the start of the next.
    stride: usize,
    /// Added to what is there, instead of written over it.
    onto: bool,
}

/// [`tiles`] from what [`laid_out`] made, or from its columns after the first few
/// blocks of `C`, `n` of them.
#[allow(clippy::too_many_arguments)]
fn tiles_of<const UPPER: bool, const R: usize, const C: usize>(a: &[f64], panel: &[[f64; C]], n: usize, kd: usize, pieces: &[std::ops::Range<usize>], out: &mut [f64], to: Into, tile: &(dyn Fn([&[f64]; R], &[[f64; C]], [[f64; C]; R]) -> [[f64; C]; R] + Sync)) {
    let m = pieces.last().map_or(0, |p| p.end);
    let Into { stride, onto } = to;
    if kd == 0 {
        if !onto {
            out[..m * n].fill(0.0);
        }
        return;
    }
    let blocks = panel.len() / kd;
    let skipped = blocks - n.div_ceil(C);
    let work = move |rows: std::ops::Range<usize>, out: &mut [f64]| {
        for band in rows.clone().step_by(BAND * R) {
            let end = (band + BAND * R).min(rows.end);
            for from in (0..kd).step_by(DEEP) {
                let deep = DEEP.min(kd - from);
                let section = &panel[from * blocks + skipped * deep..(from + deep) * blocks];
                // A few columns against all the band's rows, and then the next few:
                // both stay in the core's own cache while they are used.
                for (some, columns_here) in section.chunks(deep * (WIDE / C)).enumerate() {
                for i in (band..end).step_by(R) {
                    let of: [&[f64]; R] = std::array::from_fn(|r| {
                        let i = (i + r).min(end - 1);
                        &a[i * kd + from..i * kd + from + deep]
                    });
                    let high = R.min(end - i);
                    for (jb, columns) in columns_here.chunks_exact(deep).enumerate() {
                        let jb = some * (WIDE / C) + jb;
                        // A tile wholly below the diagonal: its last column is
                        // left of its first row.
                        if UPPER && C * jb + C - 1 < i {
                            continue;
                        }
                        let j = C * jb;
                        let wide = C.min(n - j);
                        let place = |r: usize| (i - rows.start + r) * stride + j..(i - rows.start + r) * stride + j + wide;
                        let mut s = [[0.0; C]; R];
                        if from > 0 || onto {
                            for (r, s) in s.iter_mut().enumerate().take(high) {
                                s[..wide].copy_from_slice(&out[place(r)]);
                            }
                        }
                        for (r, row) in tile(of, columns, s).iter().enumerate().take(high) {
                            out[place(r)].copy_from_slice(&row[..wide]);
                        }
                    }
                }
                }
            }
        }
    };
    #[cfg(not(target_arch = "wasm32"))]
    if pieces.len() > 1 {
        std::thread::scope(|scope| {
            let mut rest = &mut out[..(m - 1) * stride + n];
            for piece in pieces {
                // The last row of all ends with its last number, not its stride.
                let (mine, others) = rest.split_at_mut((piece.len() * stride).min(rest.len()));
                rest = others;
                let (work, piece) = (&work, piece.clone());
                scope.spawn(move || work(piece, mine));
            }
        });
        return;
    }
    work(0..m, out);
}

/// How many terms of [`product_nt`]'s sums are taken at a time. Each sum goes on
/// from where it was, so its terms are still added in order.
const DEEP: usize = 192;

/// How many columns are taken at a time, and how many tiles' rows
/// ([`product`]'s band): with [`DEEP`] terms of each, 100 and 150 KB. All 3,200
/// columns of 27 waters at once were 5 MB fetched again for every six rows, and the
/// product ran at the memory's speed.
const WIDE: usize = 64;
const BAND: usize = 12;

/// The rows below which a share `t` of `of` of the work lies: of a whole
/// product, or of its upper triangle.
fn shares(rows: usize, of: usize, upper: bool) -> Vec<std::ops::Range<usize>> {
    let edge = |t: usize| {
        let x = t as f64 / of as f64;
        if t == of { rows } else { ((rows as f64 * if upper { 1.0 - (1.0 - x).sqrt() } else { x }) as usize).next_multiple_of(48).min(rows) }
    };
    (0..of).map(|t| edge(t)..edge(t + 1)).collect()
}

thread_local! {
    static ALONE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// How many threads a piece of work may be shared among: the machine's, or one
/// inside [`alone`].
pub fn workers() -> usize {
    if ALONE.get() {
        return 1;
    }
    #[cfg(not(target_arch = "wasm32"))]
    return std::thread::available_parallelism().map(|w| w.get()).unwrap_or(1);
    #[cfg(target_arch = "wasm32")]
    1
}

/// `work` on this thread and no other, whatever in it would have been shared.
///
/// Many small pieces of work are each too small to share: eight lone waters'
/// fields one after another, each by every thread, start threads some two hundred
/// times for a few milliseconds' work each. Shared out whole they start them once.
pub fn alone<T>(work: impl FnOnce() -> T) -> T {
    struct Was(bool);
    impl Drop for Was {
        fn drop(&mut self) {
            ALONE.set(self.0);
        }
    }
    let _was = Was(ALONE.replace(true));
    work()
}

fn threads(work: usize) -> usize {
    #[cfg(not(target_arch = "wasm32"))]
    if work >= 1_000_000 {
        return workers();
    }
    let _ = work;
    1
}

/// [`product_nt`] with the rows of the result shared among threads: the same
/// bits, each element being one thread's.
pub fn product_nt_shared(a: &[f64], b: &[f64], m: usize, n: usize, kd: usize, out: &mut [f64]) {
    assert!(a.len() >= m * kd && b.len() >= n * kd && out.len() >= m * n);
    product::<false>(a, b, n, kd, &shares(m, threads(m * n * kd), false), out, Into { stride: n, onto: false });
}

/// `x x` for a symmetric `x`, `n` square, into `out`: the upper triangle, its
/// rows shared among threads by area, and its mirror.
pub fn symmetric_square(x: &[f64], n: usize, out: &mut [f64]) {
    assert!(x.len() >= n * n && out.len() >= n * n);
    symmetric_product(x, x, n, n, out);
}

/// `a b^T`, `n` rows of `kd` each, where that is known to be symmetric: the
/// upper triangle, its rows shared among threads by area, and its mirror.
pub fn symmetric_product(a: &[f64], b: &[f64], n: usize, kd: usize, out: &mut [f64]) {
    assert!(a.len() >= n * kd && b.len() >= n * kd && out.len() >= n * n);
    product::<true>(a, b, n, kd, &shares(n, threads(n * n * kd), true), out, Into { stride: n, onto: false });
    // A block at a time, so that the reads down the columns stay in the cache.
    const SIDE: usize = 32;
    for i in (0..n).step_by(SIDE) {
        for j in (0..=i).step_by(SIDE) {
            for a in i..(i + SIDE).min(n) {
                for b in j..(j + SIDE).min(a) {
                    out[a * n + b] = out[b * n + a];
                }
            }
        }
    }
}

/// `out -= a b^T`, `out` with `stride` from row to row; `a` is left negated.
pub(super) fn subtract_product(a: &mut [f64], b: &[f64], m: usize, n: usize, kd: usize, out: &mut [f64], stride: usize) {
    assert!(a.len() >= m * kd && b.len() >= n * kd && out.len() >= (m - 1) * stride + n);
    a.iter_mut().for_each(|x| *x = -*x);
    product::<false>(a, b, n, kd, &shares(m, threads(m * n * kd), false), out, Into { stride, onto: true });
}

/// [`subtract_product`] of a symmetric product from a symmetric matrix, of
/// which the upper triangle is kept.
pub(super) fn subtract_symmetric(a: &mut [f64], b: &[f64], n: usize, kd: usize, out: &mut [f64], stride: usize) {
    assert!(a.len() >= n * kd && b.len() >= n * kd && out.len() >= (n - 1) * stride + n);
    a.iter_mut().for_each(|x| *x = -*x);
    product::<true>(a, b, n, kd, &shares(n, threads(n * n * kd), true), out, Into { stride, onto: true });
}

/// Whether the symmetric `a`, `n` square, is positive definite; only its upper
/// triangle is read, and what is left in it is of no use.
///
/// A Cholesky factorisation, `a = U^T U`, which exists exactly where it is. By
/// blocks: a block row is finished and taken off everything below it in one
/// product, so that nearly all the work is [`product_nt`]'s kind, a sixth of one
/// whole product. By Sylvester's law the answer for `F - mu S` says whether any
/// level of `F` lies below `mu`, without finding one.
pub fn positive_definite(a: &mut [f64], n: usize) -> bool {
    const SIDE: usize = 96;
    assert!(a.len() >= n * n);
    for from in (0..n).step_by(SIDE) {
        let side = SIDE.min(n - from);
        let end = from + side;
        // The block on the diagonal: U, and its inverse's transpose, row by row.
        let mut u = vec![0.0; side * side];
        for i in 0..side {
            u[i * side + i..(i + 1) * side].copy_from_slice(&a[(from + i) * n + from + i..(from + i) * n + end]);
        }
        for i in 0..side {
            let (done, row) = u.split_at_mut(i * side);
            let row = &mut row[..side];
            for above in done.chunks_exact(side) {
                add_one(&mut row[i..], -above[i], &above[i..]);
            }
            // Not `<=`: a NaN is not positive.
            if !(row[i] > 0.0) {
                return false;
            }
            let by = 1.0 / row[i].sqrt();
            row[i..].iter_mut().for_each(|x| *x *= by);
        }
        let rest = n - end;
        if rest == 0 {
            break;
        }
        // Row i of U^-T: (e_i - sum_k<i U_ki row k) / U_ii.
        let mut inverse = vec![0.0; side * side];
        for i in 0..side {
            let (done, row) = inverse.split_at_mut(i * side);
            let row = &mut row[..side];
            row[i] = 1.0;
            for (k, above) in done.chunks_exact(side).enumerate() {
                add_one(&mut row[..=k], -u[k * side + i], &above[..=k]);
            }
            row[..=i].iter_mut().for_each(|x| *x /= u[i * side + i]);
        }
        // The rest of the block row, on its side: W = A^T U^-1, and W W^T off
        // what is below.
        let mut right = vec![0.0; rest * side];
        for i in 0..side {
            for (to, x) in right.iter_mut().skip(i).step_by(side).zip(&a[(from + i) * n + end..(from + i + 1) * n]) {
                *to = *x;
            }
        }
        let mut w = vec![0.0; rest * side];
        product_nt_shared(&right, &inverse, rest, side, side, &mut w);
        right.copy_from_slice(&w);
        subtract_symmetric(&mut right, &w, rest, side, &mut a[end * n + end..], n);
    }
    true
}

/// A tile by the plain loop, its sums going on from `s`.
fn tile<const R: usize, const C: usize>(a: [&[f64]; R], b: &[[f64; C]], mut s: [[f64; C]; R]) -> [[f64; C]; R] {
    for (p, y) in b.iter().enumerate() {
        for (s, a) in s.iter_mut().zip(&a) {
            for (s, y) in s.iter_mut().zip(y) {
                *s = a[p].mul_add(*y, *s);
            }
        }
    }
    s
}

/// [`tile`] six rows by eight columns: twelve sums of four side by side.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn tile_avx2(a: [&[f64]; 6], b: &[[f64; 8]], from: [[f64; 8]; 6]) -> [[f64; 8]; 6] {
    use std::arch::x86_64::*;
    // SAFETY: eight numbers a row.
    let mut s = from.map(|f| unsafe { [_mm256_loadu_pd(f.as_ptr()), _mm256_loadu_pd(f.as_ptr().add(4))] });
    assert!(a.iter().all(|a| a.len() >= b.len()));
    for (p, y) in b.iter().enumerate() {
        // SAFETY: `y` is eight numbers, and every row reaches `p`.
        unsafe {
            let (y0, y1) = (_mm256_loadu_pd(y.as_ptr()), _mm256_loadu_pd(y.as_ptr().add(4)));
            for r in 0..6 {
                let x = _mm256_broadcast_sd(a[r].get_unchecked(p));
                s[r][0] = _mm256_fmadd_pd(x, y0, s[r][0]);
                s[r][1] = _mm256_fmadd_pd(x, y1, s[r][1]);
            }
        }
    }
    let mut out = [[0.0; 8]; 6];
    for (out, s) in out.iter_mut().zip(&s) {
        // SAFETY: eight numbers.
        unsafe {
            _mm256_storeu_pd(out.as_mut_ptr(), s[0]);
            _mm256_storeu_pd(out.as_mut_ptr().add(4), s[1]);
        }
    }
    out
}

/// [`tile`] eight rows by sixteen columns: sixteen sums of eight side by side.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn tile_avx512(a: [&[f64]; 8], b: &[[f64; 16]], from: [[f64; 16]; 8]) -> [[f64; 16]; 8] {
    use std::arch::x86_64::*;
    // SAFETY: sixteen numbers a row.
    let mut s = from.map(|f| unsafe { [_mm512_loadu_pd(f.as_ptr()), _mm512_loadu_pd(f.as_ptr().add(8))] });
    assert!(a.iter().all(|a| a.len() >= b.len()));
    for (p, y) in b.iter().enumerate() {
        // SAFETY: `y` is sixteen numbers, and every row reaches `p`.
        unsafe {
            let (y0, y1) = (_mm512_loadu_pd(y.as_ptr()), _mm512_loadu_pd(y.as_ptr().add(8)));
            for r in 0..8 {
                let x = _mm512_set1_pd(*a[r].get_unchecked(p));
                s[r][0] = _mm512_fmadd_pd(x, y0, s[r][0]);
                s[r][1] = _mm512_fmadd_pd(x, y1, s[r][1]);
            }
        }
    }
    let mut out = [[0.0; 16]; 8];
    for (out, s) in out.iter_mut().zip(&s) {
        // SAFETY: sixteen numbers.
        unsafe {
            _mm512_storeu_pd(out.as_mut_ptr(), s[0]);
            _mm512_storeu_pd(out.as_mut_ptr().add(8), s[1]);
        }
    }
    out
}

/// `m x n` row-major into `n x m` row-major, eight by eight: a column at a time
/// writes a cache line for every number, and those of a batch's functions at its 128
/// points, 1 kB apart, fall on the same few places in the cache.
pub fn transpose(a: &[f64], m: usize, n: usize, out: &mut [f64]) {
    const SIDE: usize = 8;
    let (a, out) = (&a[..m * n], &mut out[..m * n]);
    for i0 in (0..m).step_by(SIDE) {
        for j0 in (0..n).step_by(SIDE) {
            if i0 + SIDE <= m && j0 + SIDE <= n {
                let rows: [&[f64; SIDE]; SIDE] = std::array::from_fn(|i| a[(i0 + i) * n + j0..][..SIDE].try_into().expect("eight"));
                for j in 0..SIDE {
                    let to: &mut [f64; SIDE] = (&mut out[(j0 + j) * m + i0..][..SIDE]).try_into().expect("eight");
                    for i in 0..SIDE {
                        to[i] = rows[i][j];
                    }
                }
            } else {
                for i in i0..(i0 + SIDE).min(m) {
                    for j in j0..(j0 + SIDE).min(n) {
                        out[j * m + i] = a[i * n + j];
                    }
                }
            }
        }
    }
}

/// A step of a pivoted Cholesky runs on one thread unless it has at least this
/// much work in it (rows left times columns so far): starting the threads for
/// a step costs about 0.7 ms, and a step smaller than this is done sooner on
/// one. Measured threading every step against none, on near-full-rank metrics:
/// 256 rows 0.175 s against 0.003, 2048 rows 1.53 against 1.37, 4096 rows 4.9
/// against 10.9 — the early steps of any factorisation are small, and the late
/// steps of a large one are not.
#[cfg_attr(target_arch = "wasm32", allow(dead_code))]
const PARALLEL_CHOLESKY_WORK: usize = 2_000_000;

/// Pivoted Cholesky of a symmetric positive semi-definite matrix: at each step
/// the row with the largest remaining diagonal is taken, and the factorisation
/// stops when that falls to `cutoff` times the largest diagonal there was.
///
/// Returns the rows taken, in the order taken, and the factor `L` over them
/// (`k x k`, row-major, lower triangular in that order), with
/// `v[kept][kept] = L L^T`. The rows not taken are the ones the others already
/// represent to within the cutoff — the near-dependent directions of a dense
/// set — so the factorisation selects a well-conditioned subset rather than
/// inverting through the dependence.
pub fn pivoted_cholesky(v: &Matrix, cutoff: f64) -> (Vec<usize>, Vec<f64>) {
    let n = v.n;
    let mut d: Vec<f64> = (0..n).map(|i| v.a[i * n + i]).collect();
    let top = d.iter().cloned().fold(0.0f64, f64::max);
    let mut taken = vec![false; n];
    let mut kept = Vec::new();
    // Columns of the factor over every row, row-major by row: l[i][k].
    let mut l: Vec<Vec<f64>> = vec![Vec::new(); n];
    while kept.len() < n {
        let (mut p, mut best) = (usize::MAX, -1.0);
        for i in 0..n {
            if !taken[i] && d[i] > best {
                best = d[i];
                p = i;
            }
        }
        if best <= cutoff * top {
            break;
        }
        let lkk = best.sqrt();
        taken[p] = true;
        let k = kept.len();
        kept.push(p);
        let lp = l[p].clone();
        // Each row's update reads only its own row, the pivot's and the
        // metric, so a large step's rows are split across threads; every
        // element is the same expression either way, so the factor is
        // bit-identical. Serial, a 5566-function metric (water's grown basis
        // at round 9) took 28 s of a 305 s solve.
        let update = |base: usize, rows: &mut [Vec<f64>], diag: &mut [f64]| {
            for (o, (li, di)) in rows.iter_mut().zip(diag.iter_mut()).enumerate() {
                let i = base + o;
                if taken[i] && i != p {
                    continue;
                }
                let x = if i == p {
                    lkk
                } else {
                    let s: f64 = li.iter().zip(&lp).map(|(a, b)| a * b).sum();
                    (v.a[i * n + p] - s) / lkk
                };
                li.push(x);
                if i != p {
                    *di -= x * x;
                }
            }
        };
        #[cfg(not(target_arch = "wasm32"))]
        let workers = if (n - k) * k >= PARALLEL_CHOLESKY_WORK { workers() } else { 1 };
        #[cfg(target_arch = "wasm32")]
        let workers = 1;
        if workers <= 1 {
            update(0, &mut l, &mut d);
        } else {
            #[cfg(not(target_arch = "wasm32"))]
            {
                let chunk = n.div_ceil(workers);
                let update = &update;
                std::thread::scope(|scope| {
                    for (c, (rows, diag)) in l.chunks_mut(chunk).zip(d.chunks_mut(chunk)).enumerate() {
                        scope.spawn(move || update(c * chunk, rows, diag));
                    }
                });
            }
        }
        debug_assert_eq!(l[p].len(), k + 1);
    }
    let k = kept.len();
    let mut factor = vec![0.0; k * k];
    for (r, &i) in kept.iter().enumerate() {
        factor[r * k..r * k + l[i].len().min(k)].copy_from_slice(&l[i][..l[i].len().min(k)]);
    }
    (kept, factor)
}

/// Solve `L L^T x = b` for a `k x k` lower-triangular `L`, row-major.
pub fn cholesky_solve(l: &[f64], k: usize, b: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; k];
    for i in 0..k {
        let s: f64 = (0..i).map(|j| l[i * k + j] * y[j]).sum();
        y[i] = (b[i] - s) / l[i * k + i];
    }
    let mut x = vec![0.0; k];
    for i in (0..k).rev() {
        let s: f64 = (i + 1..k).map(|j| l[j * k + i] * x[j]).sum();
        x[i] = (y[i] - s) / l[i * k + i];
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What is not to be shared is not, on that thread only and until it is done.
    #[test]
    fn work_done_alone_is_one_threads() {
        let of_all = workers();
        let inside = alone(|| (workers(), threads(usize::MAX), alone(workers), workers(), std::thread::spawn(workers).join().expect("counted")));
        assert_eq!(inside, (1, 1, 1, 1, of_all));
        assert_eq!(workers(), of_all);
        assert!(std::panic::catch_unwind(|| alone(|| panic!("inside"))).is_err() && workers() == of_all);
    }

    /// The factor reproduces an exactly low-rank positive semidefinite matrix
    /// to its cutoff's guarantee, with the rank it has, and stands aside for
    /// a cutoff of zero and for a matrix that is not low rank.
    #[test]
    fn a_transpose_is_one_whatever_its_shape() {
        for (m, n) in [(1, 1), (8, 8), (7, 19), (16, 9), (40, 128), (3, 0)] {
            let a: Vec<f64> = (0..m * n).map(|k| k as f64).collect();
            let mut t = vec![-1.0; m * n];
            transpose(&a, m, n, &mut t);
            assert!((0..m * n).all(|k| t[k % n * m + k / n] == a[k]), "{m} by {n}");
        }
    }

    #[test]
    fn the_density_factor_reproduces_a_low_rank_matrix() {
        let mut seed = 21u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let (n, r) = (120, 9);
        let c: Vec<f64> = (0..n * r).map(|_| next()).collect();
        let mut d = Matrix::zeros(n);
        product_nt(&c, &c, n, n, r, &mut d.a);
        let f = DensityFactor::of(&d, 1e-10).expect("low rank");
        assert_eq!(f.r, r);
        let all: Vec<usize> = (0..n).collect();
        let l = f.rows(&all);
        let mut ll = vec![0.0; n * n];
        product_nt(&l, &l, n, n, r, &mut ll);
        let top = (0..n).map(|i| d.a[i * n + i]).fold(0.0f64, f64::max);
        let worst = d.a.iter().zip(&ll).map(|(a, b)| (a - b).abs()).fold(0.0f64, f64::max);
        println!("rank {}, worst {worst:.2e} of a largest diagonal {top:.2e}", f.r);
        assert!(worst <= 1e-12 * top, "worst {worst:.2e}");
        assert!(DensityFactor::of(&d, 0.0).is_none());
        let full = Matrix::identity(n);
        assert!(DensityFactor::of(&full, 1e-10).is_none(), "a full-rank matrix is not factored");
        // Low rank with indefinite noise, as purification in a nearly
        // dependent basis leaves it: the factor cannot keep its promise and
        // must say so.
        let mut noisy = d.clone();
        for i in 0..n {
            for j in 0..=i {
                let e = 1e-7 * next();
                noisy.a[i * n + j] += e;
                noisy.a[j * n + i] += if i == j { 0.0 } else { e };
            }
        }
        assert!(DensityFactor::of(&noisy, 1e-10).is_none(), "a noisy matrix is not factored");
        assert!(DensityFactor::of(&noisy, 1e-6).is_some(), "noise within the cutoff is");
    }

    /// A projector's factor at its own rank gives the projector back.
    #[test]
    fn a_projectors_factor_gives_the_projector_back() {
        let mut seed = 5u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let (n, r) = (60, 7);
        // Orthonormal columns by Gram-Schmidt, twice for rounding.
        let mut q: Vec<Vec<f64>> = Vec::new();
        for _ in 0..r {
            let mut v: Vec<f64> = (0..n).map(|_| next()).collect();
            for _ in 0..2 {
                for w in &q {
                    let d: f64 = v.iter().zip(w).map(|(a, b)| a * b).sum();
                    v.iter_mut().zip(w).for_each(|(a, b)| *a -= d * b);
                }
                let m = v.iter().map(|a| a * a).sum::<f64>().sqrt();
                v.iter_mut().for_each(|a| *a /= m);
            }
            q.push(v);
        }
        // The projector as purification leaves it: rounding-level noise.
        let mut x = Matrix::zeros(n);
        for i in 0..n {
            for j in 0..=i {
                let v = q.iter().map(|c| c[i] * c[j]).sum::<f64>() + 1e-13 * next();
                x.a[i * n + j] = v;
                x.a[j * n + i] = v;
            }
        }
        let u = pivoted_factor(&x, r).expect("a projector");
        let mut back = vec![0.0; n * n];
        product_nt(&u, &u, n, n, r, &mut back);
        let worst = x.a.iter().zip(&back).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        assert!(worst < 1e-11, "worst {worst:.2e}");
        assert!(pivoted_factor(&x, 0).is_none());
        // Rank one short leaves a whole state out, and the residue says so.
        let u = pivoted_factor(&x, r - 1).expect("a smaller rank");
        product_nt(&u, &u, n, n, r - 1, &mut back);
        let worst = x.a.iter().zip(&back).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        assert!(worst > 1e-3, "worst {worst:.2e}");
    }

    /// The eigenvalues and vectors are the matrix's: `A V = V E`, `V` orthonormal,
    /// the values ascending; on both sides of the order where threads share the
    /// work, with repeated eigenvalues and with zeros.
    #[test]
    fn the_eigenvectors_are_the_matrixs() {
        for n in [1usize, 2, 3, 17, 100, 300, 421] {
            let mut a = Matrix::zeros(n);
            for i in 0..n {
                for j in 0..=i {
                    let x = if i == j { (i % 7) as f64 } else if (i + j) % 11 == 0 { 0.0 } else { ((i * 31 + j * 17) as f64).sin() / (1 + i - j) as f64 };
                    a.set(i, j, x);
                    a.set(j, i, x);
                }
            }
            let (values, v) = eigh(&a);
            assert!(values.windows(2).all(|w| w[0] <= w[1]));
            let vt = v.transpose();
            let (mut worst, mut off) = (0.0f64, 0.0f64);
            for k in 0..n {
                let x = &vt.a[k * n..(k + 1) * n];
                for i in 0..n {
                    let ax: f64 = a.a[i * n..(i + 1) * n].iter().zip(x).map(|(a, x)| a * x).sum();
                    worst = worst.max((ax - values[k] * x[i]).abs());
                }
                for l in 0..=k {
                    let d: f64 = vt.a[l * n..(l + 1) * n].iter().zip(x).map(|(a, x)| a * x).sum();
                    off = off.max((d - if k == l { 1.0 } else { 0.0 }).abs());
                }
            }
            println!("  {n}: residual {worst:.1e}, off orthonormal {off:.1e}");
            assert!(worst < 1e-13 * (n as f64).max(10.0) && off < 1e-14 * (n as f64).max(10.0));
        }
    }

    /// The square of a symmetric matrix is the full product, mirrored.
    /// What a product by itself gives: a matrix is positive definite up to its lowest
    /// eigenvalue and not beyond, at orders either side of a block and of the
    /// threads' share; and with nothing below, nothing above the diagonal is read.
    #[test]
    fn a_matrix_is_positive_definite_down_to_its_lowest_level() {
        for n in [1usize, 7, 95, 96, 97, 200, 389] {
            let mut m = Matrix::zeros(n);
            for i in 0..n {
                for j in 0..=i {
                    let x = ((i * 7919 + j * 104_729) as f64 * 0.37).sin();
                    m.a[i * n + j] = x;
                    m.a[j * n + i] = x;
                }
            }
            let least = eigh(&m).0[0];
            for (off, is) in [(1e-9, true), (1.0, true), (-1e-9, false), (-1.0, false)] {
                let mut a = m.a.clone();
                for i in 0..n {
                    a[i * n + i] += off - least;
                    a[i * n..i * n + i].fill(f64::NAN);
                }
                assert_eq!(positive_definite(&mut a, n), is, "{n}: {off:e} from its lowest eigenvalue");
            }
        }
    }

    #[test]
    fn a_symmetric_square_is_the_product() {
        for n in [1, 23, 130, 301] {
            let x: Vec<f64> = (0..n * n).map(|k| (((k / n).min(k % n) * 7 + (k / n).max(k % n) * 3) as f64).sin()).collect();
            let (mut full, mut half) = (vec![0.0; n * n], vec![0.0; n * n]);
            product_nt(&x, &x, n, n, n, &mut full);
            symmetric_square(&x, n, &mut half);
            for i in 0..n {
                for j in 0..n {
                    assert_eq!(half[i * n + j].to_bits(), full[i.min(j) * n + i.max(j)].to_bits(), "{n} at {i},{j}");
                }
            }
        }
    }

    /// Every tile gives the plain loop's bits, whatever the shape: the ones
    /// this processor would choose and the ones it would not.
    #[test]
    fn every_tile_gives_the_same_bits() {
        let mut seed = 5u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        for (m, n, kd) in [(1, 1, 1), (6, 8, 5), (7, 9, 33), (8, 16, 128), (13, 31, 7), (25, 40, 64), (11, 21, 401), (130, 90, 120), (3, 17, 0)] {
            let a: Vec<f64> = (0..m * kd).map(|_| next()).collect();
            let b: Vec<f64> = (0..n * kd).map(|_| next()).collect();
            let plain: Vec<u64> = (0..m * n).map(|k| (0..kd).fold(0.0f64, |s, p| a[(k / n) * kd + p].mul_add(b[(k % n) * kd + p], s)).to_bits()).collect();
            let of = |f: &dyn Fn(&mut [f64])| {
                let mut out = vec![1.0; m * n];
                f(&mut out);
                out.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
            };
            assert_eq!(of(&|out| product_nt(&a, &b, m, n, kd, out)), plain);
            assert_eq!(of(&|out| product_nt_shared(&a, &b, m, n, kd, out)), plain);
            for left in (0..n).step_by(5).filter(|_| kd > 0) {
                let mut some = Vec::new();
                let from = Laid::of(&b, n, kd).times(&a, m, left, &mut some);
                assert!(from <= left && left < from + 16 && some.len() == m * (n - from));
                assert!((0..m).all(|i| (from..n).all(|j| some[i * (n - from) + j - from].to_bits() == plain[i * n + j])), "{m} {n} {kd} from {left}");
            }
            assert_eq!(of(&|out| tiles::<false, 4, 4>(&a, &b, n, kd, &[0..m], out, Into { stride: n, onto: false }, &tile)), plain);
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
                // SAFETY: the features have just been found.
                assert_eq!(of(&|out| tiles::<false, 6, 8>(&a, &b, n, kd, &[0..m], out, Into { stride: n, onto: false }, &|a, b, s| unsafe { tile_avx2(a, b, s) })), plain);
            }
        }
    }

    /// The upper triangle is what the full product gives, to the bit, for
    /// sizes on and off the four-by-four tiling.
    #[test]
    fn the_upper_product_is_the_full_products_upper_triangle() {
        let mut seed = 11u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        for n in [1, 2, 3, 4, 5, 7, 8, 9, 13, 16, 37] {
            for kd in [1, 3, 8, 21] {
                let a: Vec<f64> = (0..n * kd).map(|_| next()).collect();
                let b: Vec<f64> = (0..n * kd).map(|_| next()).collect();
                let mut full = vec![0.0; n * n];
                let mut upper = vec![0.0; n * n];
                product_nt(&a, &b, n, n, kd, &mut full);
                product_nt_upper(&a, &b, n, kd, &mut upper);
                for i in 0..n {
                    for j in i..n {
                        assert_eq!(full[i * n + j].to_bits(), upper[i * n + j].to_bits(), "n {n} kd {kd} at {i},{j}");
                    }
                }
            }
        }
    }
}

/// The density matrix's default factor cutoff (`DensityFactor::of`): every
/// element of `D` reproduced to within this times `D`'s largest diagonal.
///
/// **The factor is used only where that is verified.** The promise holds for
/// a positive semidefinite `D`. A purified `D` is that only up to its
/// purification noise, and the noise depends on how nearly dependent the
/// basis is. Measured (runs/e8f/perf/options/, 2026-12-21):
/// - **A well-conditioned basis.** One water, 33 functions, in a 9 bohr box:
///   the noise reached 5.5e-13 of the largest eigenvalue, 13 orders below the
///   occupied space. Every cutoff from 1e-12 to 1e-6 moved the energy by
///   4e-13 Ha.
/// - **The engine's own basis for water.** 214 functions, overlap's smallest
///   eigenvalue 3e-9: the noise reached 5e-8 of the largest eigenvalue, in
///   both signs (most negative -1.5e-6), and the factor's true error was up
///   to 5e-5 whatever the cutoff. Used regardless, the linear solve at 1e-10
///   did not converge in 60 steps.
///
/// The overlap's smallest eigenvalue does not tell these apart: the 8-water
/// basis cut at 0.05 has 3.8e-9 and passes the linear solver's own
/// conditioning gate. So, by the owner's decision of 2026-12-21 that the
/// factor runs for well-conditioned bases, "well-conditioned" is measured on
/// the density itself. `of` computes `max |D - L L^T|` and stands aside
/// unless it is within the promise. 1e-10 clears the clean basis's noise by
/// about 180x.
pub const DENSITY_CUTOFF: f64 = 1e-10;

/// `U`, `n` rows of `rank`, with `U U^T ~ X` for a projector `X` of that rank:
/// pivoted Cholesky stopped at exactly `rank` columns. `None` when a pivot
/// runs out first or `rank` is zero.
pub fn pivoted_factor(x: &Matrix, rank: usize) -> Option<Vec<f64>> {
    let n = x.n;
    if rank == 0 || rank > n {
        return None;
    }
    let mut diag: Vec<f64> = (0..n).map(|i| x.a[i * n + i]).collect();
    let mut u = vec![0.0; n * rank];
    let mut taken = vec![false; n];
    for e in 0..rank {
        let p = (0..n).filter(|&i| !taken[i]).max_by(|&i, &j| diag[i].total_cmp(&diag[j]))?;
        if !(diag[p] > 0.0) {
            return None;
        }
        taken[p] = true;
        let root = diag[p].sqrt();
        let up: Vec<f64> = u[p * rank..p * rank + e].to_vec();
        for i in 0..n {
            if taken[i] && i != p {
                continue;
            }
            let s: f64 = u[i * rank..i * rank + e].iter().zip(&up).map(|(a, b)| a * b).sum();
            let v = if i == p { root } else { (x.a[i * n + p] - s) / root };
            u[i * rank + e] = v;
            diag[i] -= v * v;
        }
    }
    Some(u)
}

/// A density matrix as a thin factor, `D ~ L L^T`, so that a grid batch's
/// `x = phi D` (np x k by k x k) becomes `(phi L_sub) L_sub^T`, two products
/// of inner size `r` instead of one of inner size `k`.
///
/// An SCF density is the projector onto the occupied orbitals, whose rank is
/// the occupied count: 40 for 8 waters against about 1031 functions in each
/// of the box's batches. The density on the grid was the largest single cost
/// of the box's Coulomb build, the forces and the exchange-correlation
/// (38%, 20% and 52%, perf, 8 waters at cut 0.1). Factored, measured
/// alternately on 8 waters:
/// - build 1.33x;
/// - the forces' grid electrostatics 1.45x;
/// - exchange-correlation 1.45x.
///
/// **The factor is a pivoted Cholesky** over every row: each column comes
/// from the largest remaining diagonal, and the factorisation stops when that
/// falls to `cutoff` times the largest diagonal. For a positive semidefinite
/// matrix the remainder `R` then has `|R_ij| <= sqrt(R_ii R_jj) <= cutoff
/// max_i D_ii`, which is the guarantee. A purified `D` is semidefinite only up
/// to its purification noise, and where that noise is large the guarantee
/// fails: in a nearly dependent basis the true remainder was 5e-5 whatever
/// the cutoff. So `of` measures the remainder and returns `None` unless it
/// is within the cutoff (see `DENSITY_CUTOFF`).
///
/// **A full eigensolve gives the same accuracy but does not scale.** The
/// engine's `eigh` then took 5.5 s at 1096 functions, 86 s at 2192 and 18 min at
/// 4384, for matrices of this shape. Cholesky took 0.004 s, 0.028 s and 0.16
/// s, and 1.5 s at 8768 (64 waters).
///
/// A density that is not low rank, such as a hand-built guess, gains nothing
/// from a factor. So the factorisation gives up at a quarter of `n` columns
/// (`of` returns `None`), and a batch uses the factor only when it is thinner
/// than half the batch's functions (`fits`). Everything else takes the full
/// product, exactly as before.
pub struct DensityFactor {
    pub r: usize,
    /// `L` as `n` rows of `r`.
    l: Vec<f64>,
}

impl DensityFactor {
    /// The factor of `d` to `cutoff`, or `None` when `cutoff` is zero or the
    /// rank reaches a quarter of `n`.
    pub fn of(d: &Matrix, cutoff: f64) -> Option<DensityFactor> {
        let n = d.n;
        if cutoff <= 0.0 || n == 0 {
            return None;
        }
        let mut diag: Vec<f64> = (0..n).map(|i| d.a[i * n + i]).collect();
        let top = diag.iter().cloned().fold(0.0f64, f64::max);
        if top <= 0.0 {
            return None;
        }
        let limit = n / 4;
        let mut cols: Vec<Vec<f64>> = Vec::new();
        let mut taken = vec![false; n];
        loop {
            let (mut p, mut best) = (usize::MAX, f64::NEG_INFINITY);
            for i in 0..n {
                if !taken[i] && diag[i] > best {
                    best = diag[i];
                    p = i;
                }
            }
            if p == usize::MAX || best <= cutoff * top {
                break;
            }
            if cols.len() >= limit {
                return None;
            }
            taken[p] = true;
            let lpp = best.sqrt();
            let mut col = vec![0.0; n];
            for i in 0..n {
                if taken[i] && i != p {
                    continue;
                }
                let s: f64 = cols.iter().map(|c| c[i] * c[p]).sum();
                col[i] = if i == p { lpp } else { (d.a[i * n + p] - s) / lpp };
            }
            for i in 0..n {
                if !taken[i] {
                    diag[i] -= col[i] * col[i];
                }
            }
            cols.push(col);
        }
        let r = cols.len();
        let mut l = vec![0.0; n * r];
        for (e, c) in cols.iter().enumerate() {
            for i in 0..n {
                l[i * r + e] = c[i];
            }
        }
        // The guarantee holds only for a semidefinite D, so it is checked,
        // not assumed: the factor is used only where it reproduces every
        // element to within the cutoff.
        let rem = Self::remainder(d, &l, r);
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("  density factor: rank {r} of {n}, remainder {:.1e} of the largest diagonal, {}", rem / top, if rem > cutoff * top { "rejected" } else { "used" });
        }
        if rem > cutoff * top {
            return None;
        }
        Some(DensityFactor { r, l })
    }

    /// `max |D - L L^T|`, a band of rows at a time (no `n x n` product is held),
    /// the bands split across threads.
    fn remainder(d: &Matrix, l: &[f64], r: usize) -> f64 {
        const ROWS: usize = 48;
        let n = d.n;
        if r == 0 {
            return d.a.iter().fold(0.0, |m, x| m.max(x.abs()));
        }
        let job = |it: &mut dyn Iterator<Item = usize>| {
            let mut worst = 0.0f64;
            let mut band = vec![0.0; ROWS * n];
            for b in it {
                let (from, to) = (b * ROWS, ((b + 1) * ROWS).min(n));
                let wide = n - from;
                product_nt(&l[from * r..to * r], &l[from * r..], to - from, wide, r, &mut band);
                for i in from..to {
                    let row = &band[(i - from) * wide..(i - from + 1) * wide];
                    for j in i..n {
                        let v = row[j - from];
                        worst = worst.max((d.a[i * n + j] - v).abs()).max((d.a[j * n + i] - v).abs());
                    }
                }
            }
            worst
        };
        let bands = n.div_ceil(ROWS);
        if threads(n * n * r) > 1 {
            // Taken in turn, since a band's work falls as it goes down.
            return super::scf::parallel_interleaved(bands, &job).into_iter().fold(0.0, f64::max);
        }
        job(&mut (0..bands))
    }

    /// Whether a batch of `k` functions gains from the factor.
    pub fn fits(&self, k: usize) -> bool {
        2 * self.r < k
    }

    /// `L` over the batch's functions, as `k` rows of `r`.
    pub fn rows(&self, funcs: &[usize]) -> Vec<f64> {
        let r = self.r;
        let mut out = vec![0.0; funcs.len() * r];
        for (i, &f) in funcs.iter().enumerate() {
            out[i * r..(i + 1) * r].copy_from_slice(&self.l[f * r..(f + 1) * r]);
        }
        out
    }

    /// `A = phi L_sub`, `np x r`, given `L_sub` from `rows` (`k x r`).
    pub fn project(&self, phi: &[f64], np: usize, lsub: &[f64]) -> Vec<f64> {
        let r = self.r;
        let k = lsub.len() / r.max(1);
        // product_nt wants its right operand as r rows of k.
        let mut lt = vec![0.0; r * k];
        transpose(lsub, k, r, &mut lt);
        let mut a = vec![0.0; np * r];
        product_nt(phi, &lt, np, r, k, &mut a);
        a
    }

    /// `rho_p = sum_e A_pe^2`.
    pub fn rho(&self, a: &[f64], np: usize) -> Vec<f64> {
        let r = self.r;
        (0..np).map(|p| a[p * r..(p + 1) * r].iter().map(|x| x * x).sum()).collect()
    }

    /// `x = A L_sub^T`, `np x k`.
    pub fn x(&self, a: &[f64], np: usize, lsub: &[f64]) -> Vec<f64> {
        let r = self.r;
        let k = lsub.len() / r.max(1);
        let mut out = vec![0.0; np * k];
        product_nt(a, lsub, np, k, r, &mut out);
        out
    }
}
