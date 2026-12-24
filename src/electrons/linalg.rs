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
pub fn eigh(m: &Matrix) -> (Vec<f64>, Matrix) {
    let n = m.n;
    if n == 0 {
        return (Vec::new(), Matrix::zeros(0));
    }
    // V holds the matrix and becomes the eigenvectors; d and e the diagonal
    // and off-diagonal of the tridiagonal form.
    let mut v: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| m.get(i, j)).collect()).collect();
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n];
    tred2(&mut v, &mut d, &mut e);
    tql2(&mut v, &mut d, &mut e);
    // Sort ascending, carrying the vectors.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| d[a].total_cmp(&d[b]));
    let values: Vec<f64> = order.iter().map(|&k| d[k]).collect();
    let mut vectors = Matrix::zeros(n);
    for (col, &k) in order.iter().enumerate() {
        for row in 0..n {
            vectors.set(row, col, v[row][k]);
        }
    }
    (values, vectors)
}

fn tred2(v: &mut [Vec<f64>], d: &mut [f64], e: &mut [f64]) {
    let n = d.len();
    for j in 0..n {
        d[j] = v[n - 1][j];
    }
    for i in (1..n).rev() {
        let mut scale = 0.0;
        let mut h = 0.0;
        for k in 0..i {
            scale += d[k].abs();
        }
        if scale == 0.0 {
            e[i] = d[i - 1];
            for j in 0..i {
                d[j] = v[i - 1][j];
                v[i][j] = 0.0;
                v[j][i] = 0.0;
            }
        } else {
            for k in 0..i {
                d[k] /= scale;
                h += d[k] * d[k];
            }
            let mut f = d[i - 1];
            let mut g = h.sqrt();
            if f > 0.0 {
                g = -g;
            }
            e[i] = scale * g;
            h -= f * g;
            d[i - 1] = f - g;
            for j in 0..i {
                e[j] = 0.0;
            }
            for j in 0..i {
                f = d[j];
                v[j][i] = f;
                g = e[j] + v[j][j] * f;
                for k in (j + 1)..i {
                    g += v[k][j] * d[k];
                    e[k] += v[k][j] * f;
                }
                e[j] = g;
            }
            f = 0.0;
            for j in 0..i {
                e[j] /= h;
                f += e[j] * d[j];
            }
            let hh = f / (h + h);
            for j in 0..i {
                e[j] -= hh * d[j];
            }
            for j in 0..i {
                f = d[j];
                g = e[j];
                for k in j..i {
                    v[k][j] -= f * e[k] + g * d[k];
                }
                d[j] = v[i - 1][j];
                v[i][j] = 0.0;
            }
        }
        d[i] = h;
    }
    for i in 0..n - 1 {
        v[n - 1][i] = v[i][i];
        v[i][i] = 1.0;
        let h = d[i + 1];
        if h != 0.0 {
            for k in 0..=i {
                d[k] = v[k][i + 1] / h;
            }
            for j in 0..=i {
                let mut g = 0.0;
                for k in 0..=i {
                    g += v[k][i + 1] * v[k][j];
                }
                for k in 0..=i {
                    v[k][j] -= g * d[k];
                }
            }
        }
        for k in 0..=i {
            v[k][i + 1] = 0.0;
        }
    }
    for j in 0..n {
        d[j] = v[n - 1][j];
        v[n - 1][j] = 0.0;
    }
    v[n - 1][n - 1] = 1.0;
    e[0] = 0.0;
}

fn tql2(v: &mut [Vec<f64>], d: &mut [f64], e: &mut [f64]) {
    let n = d.len();
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;
    let mut f = 0.0;
    let mut tst1: f64 = 0.0;
    let eps = f64::EPSILON;
    for l in 0..n {
        tst1 = tst1.max(d[l].abs() + e[l].abs());
        let mut m = l;
        while m < n {
            if e[m].abs() <= eps * tst1 {
                break;
            }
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
                for i in (l + 2)..n {
                    d[i] -= h;
                }
                f += h;
                p = d[m];
                let mut c = 1.0;
                let mut c2 = c;
                let mut c3 = c;
                let el1 = e[l + 1];
                let mut s = 0.0;
                let mut s2 = 0.0;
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
                    for k in 0..n {
                        h = v[k][i + 1];
                        v[k][i + 1] = s * v[k][i] + c * h;
                        v[k][i] = c * v[k][i] - s * h;
                    }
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
    product::<false>(a, b, m, n, kd, 0, out);
}

/// [`product_nt`] for a square result of which only the upper triangle
/// (`j >= i`) is wanted, as when the result is known to be symmetric: those
/// entries are the same to the bit as [`product_nt`] gives, and tiles wholly
/// below the diagonal are not computed, which is nearly half the work. Entries
/// below the diagonal are left as they were or written, unspecified.
pub fn product_nt_upper(a: &[f64], b: &[f64], n: usize, kd: usize, out: &mut [f64]) {
    assert!(a.len() >= n * kd && b.len() >= n * kd && out.len() >= n * n);
    product::<true>(a, b, n, n, kd, 0, out);
}

/// `first`: which row of the whole result `a`'s first is, for `UPPER`.
fn product<const UPPER: bool>(a: &[f64], b: &[f64], m: usize, n: usize, kd: usize, first: usize, out: &mut [f64]) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx512f") {
            // SAFETY: the tile's feature has just been found.
            tiles::<UPPER, 8, 16>(a, b, m, n, kd, first, out, &|a, b, s| unsafe { tile_avx512(a, b, s) });
            return;
        }
        if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
            // SAFETY: the tile's features have just been found.
            tiles::<UPPER, 6, 8>(a, b, m, n, kd, first, out, &|a, b, s| unsafe { tile_avx2(a, b, s) });
            return;
        }
    }
    tiles::<UPPER, 4, 4>(a, b, m, n, kd, first, out, &tile);
}

/// [`product_nt`]'s tiles, each made by `tile(rows of a, packed columns of b)`.
/// The last tiles are filled up: rows with a repeat of the last one, columns
/// with zeros.
#[allow(clippy::too_many_arguments)]
fn tiles<const UPPER: bool, const R: usize, const C: usize>(a: &[f64], b: &[f64], m: usize, n: usize, kd: usize, first: usize, out: &mut [f64], tile: &dyn Fn([&[f64]; R], &[[f64; C]], [[f64; C]; R]) -> [[f64; C]; R]) {
    if m == 0 || n == 0 {
        return;
    }
    if kd == 0 {
        out[..m * n].fill(0.0);
        return;
    }
    let blocks = n.div_ceil(C);
    let mut panel = vec![[0.0; C]; blocks * kd.min(DEEP)];
    for from in (0..kd).step_by(DEEP) {
        let deep = DEEP.min(kd - from);
        // b's rows C at a time, interleaved: panel[jb deep + p][c] = b[C jb + c][from + p].
        if n % C != 0 {
            panel[(blocks - 1) * deep..blocks * deep].fill([0.0; C]);
        }
        for (j, row) in b.chunks_exact(kd).take(n).enumerate() {
            let (jb, c) = (j / C, j % C);
            for (to, y) in panel[jb * deep..(jb + 1) * deep].iter_mut().zip(&row[from..from + deep]) {
                to[c] = *y;
            }
        }
        for i in (0..m).step_by(R) {
            let rows: [&[f64]; R] = std::array::from_fn(|r| {
                let i = (i + r).min(m - 1);
                &a[i * kd + from..i * kd + from + deep]
            });
            for (jb, columns) in panel[..blocks * deep].chunks_exact(deep).enumerate() {
                // A tile wholly below the diagonal: its last column is left of
                // its first row.
                if UPPER && C * jb + C - 1 < first + i {
                    continue;
                }
                let j = C * jb;
                let wide = C.min(n - j);
                let so_far = |r: usize| (i + r) * n + j..(i + r) * n + j + wide;
                let mut s = [[0.0; C]; R];
                if from > 0 {
                    for (r, s) in s.iter_mut().enumerate().take(m - i) {
                        s[..wide].copy_from_slice(&out[so_far(r)]);
                    }
                }
                for (r, row) in tile(rows, columns, s).iter().enumerate().take(m - i) {
                    out[so_far(r)].copy_from_slice(&row[..wide]);
                }
            }
        }
    }
}

/// How many terms of [`product_nt`]'s sums are taken at a time, so that a tile's
/// columns of `b` stay in the nearest cache. Each sum goes on from where it was,
/// so its terms are still added in order.
const DEEP: usize = 192;

/// [`product_nt`] with the rows of the result shared among threads: the same
/// bits, each element being one thread's.
pub fn product_nt_shared(a: &[f64], b: &[f64], m: usize, n: usize, kd: usize, out: &mut [f64]) {
    #[cfg(not(target_arch = "wasm32"))]
    {
        let workers = std::thread::available_parallelism().map(|w| w.get()).unwrap_or(1);
        if workers > 1 && m * n * kd >= 1_000_000 {
            // Whole tiles of the tallest kind to a thread.
            let rows = m.div_ceil(workers).next_multiple_of(24);
            std::thread::scope(|scope| {
                for (t, chunk) in out[..m * n].chunks_mut(rows * n).enumerate() {
                    let mr = chunk.len() / n;
                    let a = &a[t * rows * kd..(t * rows + mr) * kd];
                    scope.spawn(move || product_nt(a, b, mr, n, kd, chunk));
                }
            });
            return;
        }
    }
    product_nt(a, b, m, n, kd, out);
}

/// `x x` for a symmetric `x`, `n` square, into `out`: the upper triangle, its
/// rows shared among threads by area, and its mirror.
pub fn symmetric_square(x: &[f64], n: usize, out: &mut [f64]) {
    assert!(x.len() >= n * n && out.len() >= n * n);
    #[cfg(not(target_arch = "wasm32"))]
    let workers = if n >= 128 { std::thread::available_parallelism().map(|w| w.get()).unwrap_or(1) } else { 1 };
    #[cfg(target_arch = "wasm32")]
    let workers = 1;
    // The rows above which a share `t / workers` of the triangle lies.
    let edge = |t: usize| if t == workers { n } else { ((n as f64 * (1.0 - (1.0 - t as f64 / workers as f64).sqrt())) as usize).next_multiple_of(24).min(n) };
    #[cfg(not(target_arch = "wasm32"))]
    std::thread::scope(|scope| {
        let mut rest = &mut out[..n * n];
        for t in 0..workers {
            let (from, to) = (edge(t), edge(t + 1));
            let (mine, others) = rest.split_at_mut((to - from) * n);
            rest = others;
            let mut work = move || product::<true>(&x[from * n..to * n], x, to - from, n, n, from, mine);
            if t + 1 == workers { work() } else { scope.spawn(work); }
        }
    });
    #[cfg(target_arch = "wasm32")]
    {
        let _ = edge;
        product::<true>(x, x, n, n, n, 0, out);
    }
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

/// `m x n` row-major into `n x m` row-major.
pub fn transpose(a: &[f64], m: usize, n: usize, out: &mut [f64]) {
    for i in 0..m {
        for j in 0..n {
            out[j * m + i] = a[i * n + j];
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
        let workers = if (n - k) * k >= PARALLEL_CHOLESKY_WORK { std::thread::available_parallelism().map(|w| w.get()).unwrap_or(1) } else { 1 };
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

    /// The factor reproduces an exactly low-rank positive semidefinite matrix
    /// to its cutoff's guarantee, with the rank it has, and stands aside for
    /// a cutoff of zero and for a matrix that is not low rank.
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

    /// The square of a symmetric matrix is the full product, mirrored.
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
            assert_eq!(of(&|out| tiles::<false, 4, 4>(&a, &b, m, n, kd, 0, out, &tile)), plain);
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
                // SAFETY: the features have just been found.
                assert_eq!(of(&|out| tiles::<false, 6, 8>(&a, &b, m, n, kd, 0, out, &|a, b, s| unsafe { tile_avx2(a, b, s) })), plain);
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
/// engine's `eigh` took 5.5 s at 1096 functions, 86 s at 2192 and 18 min at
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

    /// `max |D - L L^T|`, row by row (no `n x n` product is held), the rows
    /// split across threads.
    fn remainder(d: &Matrix, l: &[f64], r: usize) -> f64 {
        let n = d.n;
        let rows = |range: std::ops::Range<usize>| {
            let mut worst = 0.0f64;
            for i in range {
                let li = &l[i * r..(i + 1) * r];
                for j in i..n {
                    let lj = &l[j * r..(j + 1) * r];
                    let v: f64 = li.iter().zip(lj).map(|(a, b)| a * b).sum();
                    worst = worst.max((d.a[i * n + j] - v).abs()).max((d.a[j * n + i] - v).abs());
                }
            }
            worst
        };
        #[cfg(not(target_arch = "wasm32"))]
        {
            let workers = if n * n * r >= 50_000_000 { std::thread::available_parallelism().map(|w| w.get()).unwrap_or(1) } else { 1 };
            if workers > 1 {
                // Interleaved rows, since row i's work falls as i rises.
                return std::thread::scope(|scope| {
                    let parts: Vec<_> = (0..workers)
                        .map(|w| {
                            scope.spawn(move || {
                                let mut worst = 0.0f64;
                                let mut i = w;
                                while i < n {
                                    worst = worst.max(rows(i..i + 1));
                                    i += workers;
                                }
                                worst
                            })
                        })
                        .collect();
                    parts.into_iter().map(|h| h.join().expect("a remainder worker")).fold(0.0, f64::max)
                });
            }
        }
        rows(0..n)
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
