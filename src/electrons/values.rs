//! Basis functions evaluated at points, with their gradients — what a grid
//! integral and a gradient-corrected functional need.

use super::basis::{component_scale, components, Basis};
use super::exponential::exp_neg;

/// A primitive whose `a r^2` exceeds this is left out where it is evaluated:
/// `exp(-60)` is 9e-27, below round-off on any function value even with the
/// largest normalisation a primitive carries. Near a heavy nucleus every
/// primitive counts; a bohr away, the tight ones that make up a core
/// function's cusp are zero, and evaluating their exponentials was most of
/// what building the basis values cost.
const NEGLIGIBLE_EXPONENT: f64 = 60.0;

/// A shell's Cartesian components and their normalisation factors, built once
/// per angular momentum for the life of the process. Evaluating basis values
/// is done at every grid point for every shell in every iteration, and
/// building these as fresh vectors there was 35 million allocations per
/// self-consistent solve of water.
fn table(l: usize) -> (&'static [[usize; 3]], &'static [f64]) {
    use std::sync::OnceLock;
    static TABLES: OnceLock<Vec<(Vec<[usize; 3]>, Vec<f64>)>> = OnceLock::new();
    let t = TABLES.get_or_init(|| {
        (0..=MAX_TABLED_L).map(|l| {
            let c = components(l);
            let s = c.iter().map(|x| component_scale(l, *x)).collect();
            (c, s)
        }).collect()
    });
    let (c, s) = &t[l];
    (c, s)
}

/// `d[e]^n` for `n = 0 ..= l` along each axis, once per shell. Each power is
/// the product `powi` forms (the lower powers of two in `n`, then the
/// highest), so the same bits without the call, which was 2-3% of the box's
/// Coulomb build and exchange-correlation (`__powidf2`, measured).
#[inline(always)]
fn powers(d: [f64; 3], l: usize) -> [[f64; MAX_TABLED_L + 1]; 3] {
    let mut out = [[1.0; MAX_TABLED_L + 1]; 3];
    for e in 0..3 {
        for n in 1..=l {
            let high = 1 << n.ilog2();
            out[e][n] = if n == 1 {
                d[e]
            } else if n == high {
                out[e][n / 2] * out[e][n / 2]
            } else {
                out[e][n - high] * out[e][high]
            };
        }
    }
    out
}

/// Highest angular momentum tabled: past what any element's derived basis or
/// auxiliary set reaches (g, l = 4, for the auxiliary set of an f basis).
const MAX_TABLED_L: usize = 12;

/// The plain form of [`over_points`], one point and one library `exp` at a
/// time: what the tests hold it to.
///
/// Values of the listed shells' functions at `p`, packed in list order into
/// `out` (and `grad`, three per function) — what a screened batch needs,
/// without evaluating shells that are zero there.
pub fn at_shells(basis: &Basis, shells: &[usize], p: [f64; 3], out: &mut [f64], mut grad: Option<&mut [f64]>) {
    let mut o = 0;
    for &is in shells {
        let sh = &basis.shells[is];
        let d = [p[0] - sh.centre[0], p[1] - sh.centre[1], p[2] - sh.centre[2]];
        let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        let (mut rad, mut drad) = (0.0, 0.0);
        for (a, c) in sh.exponents.iter().zip(&sh.coefficients) {
            if a * r2 > NEGLIGIBLE_EXPONENT {
                continue;
            }
            let e = c * (-a * r2).exp();
            rad += e;
            drad -= 2.0 * a * e;
        }
        let (comps, scales) = table(sh.l);
        let pows = powers(d, sh.l);
        for (c, &scale) in comps.iter().zip(scales) {
            let (px, py, pz) = (pows[0][c[0]], pows[1][c[1]], pows[2][c[2]]);
            let ang = px * py * pz;
            out[o] = scale * ang * rad;
            if let Some(g) = grad.as_deref_mut() {
                let dp = |e: usize, n: usize| if n == 0 { 0.0 } else { n as f64 * pows[e][n - 1] };
                g[3 * o] = scale * (dp(0, c[0]) * py * pz * rad + ang * drad * d[0]);
                g[3 * o + 1] = scale * (px * dp(1, c[1]) * pz * rad + ang * drad * d[1]);
                g[3 * o + 2] = scale * (px * py * dp(2, c[2]) * rad + ang * drad * d[2]);
            }
            o += 1;
        }
    }
}

/// Values of every basis function at `p`, into `out[0..basis.size]`, and the
/// gradient into `grad` (`3 * basis.size`, `[x0, y0, z0, x1, ...]`) if given.
pub fn at(basis: &Basis, p: [f64; 3], out: &mut [f64], mut grad: Option<&mut [f64]>) {
    for (is, sh) in basis.shells.iter().enumerate() {
        let d = [p[0] - sh.centre[0], p[1] - sh.centre[1], p[2] - sh.centre[2]];
        let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        // radial part and its derivative factor: sum c exp(-a r2), sum -2 a c exp(-a r2)
        let (mut rad, mut drad) = (0.0, 0.0);
        for (a, c) in sh.exponents.iter().zip(&sh.coefficients) {
            let e = c * (-a * r2).exp();
            rad += e;
            drad -= 2.0 * a * e;
        }
        let off = basis.offsets[is];
        let (comps, scales) = table(sh.l);
        let pows = powers(d, sh.l);
        for (k, (c, &scale)) in comps.iter().zip(scales).enumerate() {
            let (px, py, pz) = (pows[0][c[0]], pows[1][c[1]], pows[2][c[2]]);
            let ang = px * py * pz;
            out[off + k] = scale * ang * rad;
            if let Some(g) = grad.as_deref_mut() {
                let dp = |e: usize, n: usize| if n == 0 { 0.0 } else { n as f64 * pows[e][n - 1] };
                let gx = dp(0, c[0]) * py * pz * rad + ang * drad * d[0];
                let gy = px * dp(1, c[1]) * pz * rad + ang * drad * d[1];
                let gz = px * py * dp(2, c[2]) * rad + ang * drad * d[2];
                g[3 * (off + k)] = scale * gx;
                g[3 * (off + k) + 1] = scale * gy;
                g[3 * (off + k) + 2] = scale * gz;
            }
        }
    }
}

/// Values, gradients and second derivatives of the listed shells' functions at
/// `p`, packed in list order: `hess` holds six per function
/// (`xx, yy, zz, xy, xz, yz`). What a gradient-corrected functional's force
/// needs, since its potential already involves first derivatives.
pub fn at_shells_hessian(basis: &Basis, shells: &[usize], p: [f64; 3], val: &mut [f64], grad: &mut [f64], hess: &mut [f64]) {
    let mut o = 0;
    for &is in shells {
        let sh = &basis.shells[is];
        let d = [p[0] - sh.centre[0], p[1] - sh.centre[1], p[2] - sh.centre[2]];
        let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        let (comps, scales) = table(sh.l);
        for (c, &scale) in comps.iter().zip(scales) {
            let (mut v, mut g, mut h) = (0.0, [0.0; 3], [0.0; 6]);
            for (a, coef) in sh.exponents.iter().zip(&sh.coefficients) {
                if a * r2 > NEGLIGIBLE_EXPONENT {
                    continue;
                }
                let e = coef * (-a * r2).exp();
                // Per axis: f, f', f'' of x^n exp(-a x^2) without the common factor.
                let axis = |x: f64, n: usize| {
                    let pw = |k: i32| if k < 0 { 0.0 } else { x.powi(k) };
                    let n_ = n as i32;
                    let f0 = pw(n_);
                    let f1 = n as f64 * pw(n_ - 1) - 2.0 * a * pw(n_ + 1);
                    let f2 = (n * n.saturating_sub(1)) as f64 * pw(n_ - 2) - 2.0 * a * (2 * n + 1) as f64 * pw(n_) + 4.0 * a * a * pw(n_ + 2);
                    (f0, f1, f2)
                };
                let (x0, x1, x2) = axis(d[0], c[0]);
                let (y0, y1, y2) = axis(d[1], c[1]);
                let (z0, z1, z2) = axis(d[2], c[2]);
                v += e * x0 * y0 * z0;
                g[0] += e * x1 * y0 * z0;
                g[1] += e * x0 * y1 * z0;
                g[2] += e * x0 * y0 * z1;
                h[0] += e * x2 * y0 * z0;
                h[1] += e * x0 * y2 * z0;
                h[2] += e * x0 * y0 * z2;
                h[3] += e * x1 * y1 * z0;
                h[4] += e * x1 * y0 * z1;
                h[5] += e * x0 * y1 * z1;
            }
            val[o] = scale * v;
            for k in 0..3 {
                grad[3 * o + k] = scale * g[k];
            }
            for k in 0..6 {
                hess[6 * o + k] = scale * h[k];
            }
            o += 1;
        }
    }
}

/// Values of the listed shells' functions at every one of `pts`, by function:
/// `phi[f * np + p]`, and each axis's derivative likewise in `grad`.
///
/// Shell `i`'s first component goes in function `slots[i]`, added to what other
/// shells put there (a periodic box's images fold into the cell functions they
/// stand for); without `slots`, in list order.
///
/// **One shell over all the points, not one point over all the shells.** In a
/// box a point sees thousands of image shells (2,300 for 8 waters at basis cut
/// 0.1), and fetching each shell's few numbers from memory again for every
/// point cost as much as the arithmetic on them. This way they are fetched once
/// a batch, a primitive past the last point it reaches is dropped once a batch,
/// and the arithmetic, exponentials included (`exponential::exp_neg`), runs
/// along the points, which is what the processor's vectors want. Taking a run
/// of shells' exponentials together at one point, tried first, was 5-12%
/// slower than `at_shells`: two thirds of them are negligible, and the memory
/// traffic was unchanged.
pub fn over_points(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], phi: &mut [f64], grad: Option<[&mut [f64]; 3]>) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            // Safety: the processor has just been found to support AVX2.
            return unsafe { over_points_avx2(basis, shells, slots, pts, phi, grad) };
        }
    }
    over_points_body(basis, shells, slots, pts, phi, grad);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn over_points_avx2(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], phi: &mut [f64], grad: Option<[&mut [f64]; 3]>) {
    over_points_body(basis, shells, slots, pts, phi, grad);
}

/// Points taken together: a batch's most (`scf::Batches::MAX_POINTS`).
const RUN: usize = 128;

#[inline(always)]
fn over_points_body(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], phi: &mut [f64], mut grad: Option<[&mut [f64]; 3]>) {
    const ZERO: [f64; RUN] = [0.0; RUN];
    let np = pts.len();
    phi.fill(0.0);
    if let Some(g) = &mut grad {
        g.iter_mut().for_each(|x| x.fill(0.0));
    }
    // d[e]^n over the run: pows[n][e].
    let mut pows = [[[1.0f64; RUN]; 3]; MAX_TABLED_L + 1];
    let (mut rad, mut drad, mut r2) = (ZERO, ZERO, ZERO);
    let mut xyz = [ZERO; 3];
    for (c, run) in pts.chunks(RUN).enumerate() {
        let (at, m) = (c * RUN, run.len());
        for (p, q) in run.iter().enumerate() {
            for e in 0..3 {
                xyz[e][p] = q[e];
            }
        }
        let mut next = 0;
        for (i, &is) in shells.iter().enumerate() {
            let sh = &basis.shells[is];
            for e in 0..3 {
                for (d, x) in pows[1][e][..m].iter_mut().zip(&xyz[e][..m]) {
                    *d = x - sh.centre[e];
                }
            }
            let [dx, dy, dz] = &pows[1];
            for p in 0..m {
                r2[p] = dx[p] * dx[p] + dy[p] * dy[p] + dz[p] * dz[p];
            }
            let nearest = r2[..m].iter().fold(f64::INFINITY, |a, b| a.min(*b));
            rad[..m].fill(0.0);
            drad[..m].fill(0.0);
            for (a, c) in sh.exponents.iter().zip(&sh.coefficients) {
                if a * nearest > NEGLIGIBLE_EXPONENT {
                    continue;
                }
                for ((r, dr), r2) in rad[..m].iter_mut().zip(&mut drad[..m]).zip(&r2[..m]) {
                    let x = a * r2;
                    // Both computed, then one chosen: no branch.
                    let g = exp_neg(x.min(NEGLIGIBLE_EXPONENT));
                    let e = c * if x > NEGLIGIBLE_EXPONENT { 0.0 } else { g };
                    *r += e;
                    *dr -= 2.0 * a * e;
                }
            }
            for n in 2..=sh.l {
                let high = 1 << n.ilog2();
                let (below, rest) = pows.split_at_mut(n);
                let (u, v) = if n == high { (n / 2, n / 2) } else { (n - high, high) };
                for e in 0..3 {
                    for ((o, a), b) in rest[0][e][..m].iter_mut().zip(&below[u][e][..m]).zip(&below[v][e][..m]) {
                        *o = a * b;
                    }
                }
            }
            let (comps, scales) = table(sh.l);
            let slot = slots.map_or(next, |s| s[i] as usize);
            next += comps.len();
            for (k, (c, &scale)) in comps.iter().zip(scales).enumerate() {
                let o = (slot + k) * np + at..(slot + k) * np + at + m;
                let (px, py, pz) = (&pows[c[0]][0][..m], &pows[c[1]][1][..m], &pows[c[2]][2][..m]);
                let (rad, drad) = (&rad[..m], &drad[..m]);
                let out = &mut phi[o.clone()];
                for p in 0..m {
                    out[p] += scale * (px[p] * py[p] * pz[p]) * rad[p];
                }
                if let Some([gx, gy, gz]) = &mut grad {
                    let (gx, gy, gz) = (&mut gx[o.clone()], &mut gy[o.clone()], &mut gz[o]);
                    // n x^(n - 1), and nothing for n = 0.
                    let lower = |e: usize| if c[e] == 0 { (0.0, &ZERO[..m]) } else { (c[e] as f64, &pows[c[e] - 1][e][..m]) };
                    let ((nx, lx), (ny, ly), (nz, lz)) = (lower(0), lower(1), lower(2));
                    let [dx, dy, dz] = &pows[1];
                    let (dx, dy, dz) = (&dx[..m], &dy[..m], &dz[..m]);
                    for p in 0..m {
                        let ang = px[p] * py[p] * pz[p];
                        gx[p] += scale * (nx * lx[p] * py[p] * pz[p] * rad[p] + ang * drad[p] * dx[p]);
                        gy[p] += scale * (px[p] * (ny * ly[p]) * pz[p] * rad[p] + ang * drad[p] * dy[p]);
                        gz[p] += scale * (px[p] * py[p] * (nz * lz[p]) * rad[p] + ang * drad[p] * dz[p]);
                    }
                }
            }
        }
    }
}

/// What second derivatives a gradient-corrected functional's force needs, and
/// no more: for every function `f` and axis `k`, `sum_p x_f(p) d_k (w . grad
/// f)(p)`, with a vector `w` at each point and a number `x` for each function
/// and point (by function, `x[f * np + p]`). Added to `sums[f][k]`, and point by
/// point, over the functions, to `at[k][p]`. The six second derivatives of
/// [`at_shells_hessian`] are contracted as they are made, along the points as
/// in [`over_points`], and never stored.
#[allow(clippy::too_many_arguments)]
pub fn second_over_points(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], w: [&[f64]; 3], x: &[f64], sums: &mut [[f64; 3]], at: [&mut [f64]; 3]) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            // Safety: the processor has just been found to support AVX2.
            return unsafe { second_over_points_avx2(basis, shells, slots, pts, w, x, sums, at) };
        }
    }
    second_over_points_body(basis, shells, slots, pts, w, x, sums, at);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn second_over_points_avx2(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], w: [&[f64]; 3], x: &[f64], sums: &mut [[f64; 3]], at: [&mut [f64]; 3]) {
    second_over_points_body(basis, shells, slots, pts, w, x, sums, at);
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn second_over_points_body(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], w: [&[f64]; 3], x: &[f64], sums: &mut [[f64; 3]], mut at: [&mut [f64]; 3]) {
    const ZERO: [f64; RUN] = [0.0; RUN];
    let np = pts.len();
    let mut pows = [[[1.0f64; RUN]; 3]; MAX_TABLED_L + 1];
    let (mut r0, mut r1, mut r2) = (ZERO, ZERO, ZERO);
    let (mut d2, mut wd) = (ZERO, ZERO);
    let mut out = [ZERO; 3];
    for (c, run) in pts.chunks(RUN).enumerate() {
        let (start, m) = (c * RUN, run.len());
        let w = w.map(|v| &v[start..start + m]);
        let mut next = 0;
        for (i, &is) in shells.iter().enumerate() {
            let sh = &basis.shells[is];
            for e in 0..3 {
                for (d, q) in pows[1][e][..m].iter_mut().zip(run) {
                    *d = q[e] - sh.centre[e];
                }
            }
            let slot = slots.map_or(next, |s| s[i] as usize);
            let (comps, scales) = table(sh.l);
            next += comps.len();
            {
                let [dx, dy, dz] = &pows[1];
                for p in 0..m {
                    d2[p] = dx[p] * dx[p] + dy[p] * dy[p] + dz[p] * dz[p];
                    wd[p] = w[0][p] * dx[p] + w[1][p] * dy[p] + w[2][p] * dz[p];
                }
            }
            let nearest = d2[..m].iter().fold(f64::INFINITY, |a, b| a.min(*b));
            // The radial part and its two slopes over r: `R`, `R'/r`, `(R'/r)'/r`.
            r0[..m].fill(0.0);
            r1[..m].fill(0.0);
            r2[..m].fill(0.0);
            let mut any = false;
            for (a, c) in sh.exponents.iter().zip(&sh.coefficients) {
                if a * nearest > NEGLIGIBLE_EXPONENT {
                    continue;
                }
                any = true;
                let two = -2.0 * a;
                for p in 0..m {
                    let t = a * d2[p];
                    let g = exp_neg(t.min(NEGLIGIBLE_EXPONENT));
                    let e = c * if t > NEGLIGIBLE_EXPONENT { 0.0 } else { g };
                    r0[p] += e;
                    r1[p] += two * e;
                    r2[p] += two * two * e;
                }
            }
            if !any {
                continue;
            }
            for n in 2..=sh.l {
                let (below, rest) = pows.split_at_mut(n);
                for e in 0..3 {
                    for ((o, a), b) in rest[0][e][..m].iter_mut().zip(&below[n - 1][e][..m]).zip(&below[1][e][..m]) {
                        *o = a * b;
                    }
                }
            }
            let (r0, r1, r2, wd) = (&r0[..m], &r1[..m], &r2[..m], &wd[..m]);
            for (k, (c, &scale)) in comps.iter().zip(scales).enumerate() {
                let f = slot + k;
                let xs = &x[f * np + start..f * np + start + m];
                let [dx, dy, dz] = &pows[1];
                let (dx, dy, dz) = (&dx[..m], &dy[..m], &dz[..m]);
                let [ox, oy, oz] = &mut out;
                let (ox, oy, oz) = (&mut ox[..m], &mut oy[..m], &mut oz[..m]);
                if sh.l == 0 {
                    for p in 0..m {
                        let s = scale * xs[p];
                        let along = r2[p] * wd[p];
                        ox[p] = s * (along * dx[p] + r1[p] * w[0][p]);
                        oy[p] = s * (along * dy[p] + r1[p] * w[1][p]);
                        oz[p] = s * (along * dz[p] + r1[p] * w[2][p]);
                    }
                } else {
                    // d^n, n d^(n-1) and n (n-1) d^(n-2) along each axis.
                    let first = |e: usize| if c[e] == 0 { (0.0, &ZERO[..m]) } else { (c[e] as f64, &pows[c[e] - 1][e][..m]) };
                    let second = |e: usize| if c[e] < 2 { (0.0, &ZERO[..m]) } else { ((c[e] * (c[e] - 1)) as f64, &pows[c[e] - 2][e][..m]) };
                    let (px, py, pz) = (&pows[c[0]][0][..m], &pows[c[1]][1][..m], &pows[c[2]][2][..m]);
                    let ((n1, l1), (n2, l2), (n3, l3)) = (first(0), first(1), first(2));
                    let ((m1, s1), (m2, s2), (m3, s3)) = (second(0), second(1), second(2));
                    for p in 0..m {
                        let (x0, y0, z0) = (px[p], py[p], pz[p]);
                        let (x1, y1, z1) = (n1 * l1[p], n2 * l2[p], n3 * l3[p]);
                        let (x2, y2, z2) = (m1 * s1[p], m2 * s2[p], m3 * s3[p]);
                        let (wx, wy, wz) = (w[0][p], w[1][p], w[2][p]);
                        let a = x0 * y0 * z0;
                        let (ax, ay, az) = (x1 * y0 * z0, x0 * y1 * z0, x0 * y0 * z1);
                        let (xy, xz, yz) = (x1 * y1 * z0, x1 * y0 * z1, x0 * y1 * z1);
                        let wa = wx * ax + wy * ay + wz * az;
                        // The factor of d_k, and of the angular part's slope.
                        let radial = wa * r1[p] + a * r2[p] * wd[p];
                        let turning = r1[p] * wd[p];
                        let s = scale * xs[p];
                        ox[p] = s * ((wx * x2 * y0 * z0 + wy * xy + wz * xz) * r0[p] + radial * dx[p] + ax * turning + a * r1[p] * wx);
                        oy[p] = s * ((wx * xy + wy * x0 * y2 * z0 + wz * yz) * r0[p] + radial * dy[p] + ay * turning + a * r1[p] * wy);
                        oz[p] = s * ((wx * xz + wy * yz + wz * x0 * y0 * z2) * r0[p] + radial * dz[p] + az * turning + a * r1[p] * wz);
                    }
                }
                for e in 0..3 {
                    let o = &out[e][..m];
                    // Four sums side by side, so that they can be one vector.
                    let mut four = [0.0; 4];
                    let mut parts = o.chunks_exact(4);
                    for q in &mut parts {
                        for l in 0..4 {
                            four[l] += q[l];
                        }
                    }
                    sums[f][e] += four.iter().sum::<f64>() + parts.remainder().iter().sum::<f64>();
                }
                for (to, o) in at.iter_mut().zip(&out) {
                    for (t, v) in to[start..start + m].iter_mut().zip(&o[..m]) {
                        *t += v;
                    }
                }
            }
        }
    }
}

/// [`over_points`] laid out by point: `phi[p * k + f]` for `k` functions, and
/// the three derivatives likewise (empty unless `grad`).
pub fn by_point(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, k: usize, pts: &[[f64; 3]], grad: bool) -> (Vec<f64>, [Vec<f64>; 3]) {
    let np = pts.len();
    let mut f = vec![0.0; np * k];
    let mut g = if grad { [vec![0.0; np * k], vec![0.0; np * k], vec![0.0; np * k]] } else { Default::default() };
    let [gx, gy, gz] = &mut g;
    over_points(basis, shells, slots, pts, &mut f, if grad { Some([gx, gy, gz]) } else { None });
    let turned = |a: &[f64]| {
        let mut out = vec![0.0; a.len()];
        super::linalg::transpose(a, k, np, &mut out);
        out
    };
    (turned(&f), g.map(|a| if grad { turned(&a) } else { a }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::electrons::basis::Shell;

    /// `powers` gives `powi`'s bits.
    #[test]
    fn the_powers_are_powis() {
        for d in [[0.3, -1.7, 2.9], [1e-3, 11.3, -0.77]] {
            let p = powers(d, MAX_TABLED_L);
            for e in 0..3 {
                for n in 0..=MAX_TABLED_L {
                    assert_eq!(p[e][n].to_bits(), d[e].powi(n as i32).to_bits(), "{} to the {n}", d[e]);
                }
            }
        }
    }

    /// Shells taken over all the points give what each point gives on its own,
    /// values and derivatives, to round-off: contracted shells and single ones
    /// up to l = 5, tight primitives out to where they are left out, more
    /// points than one run holds. Folded, the shells sharing a slot add up.
    /// And both compilations agree to the bit.
    #[test]
    fn a_shell_over_the_points_is_each_point_on_its_own() {
        let mut sh = Vec::new();
        for a in 0..6 {
            let c = [1.8 * a as f64, 0.4 * (a % 3) as f64, -0.7 * (a % 4) as f64];
            sh.push(Shell { centre: c, l: 0, exponents: (0..9).map(|k| 0.1 * 4f64.powi(k)).collect(), coefficients: (0..9).map(|k| 1.0 - 0.17 * k as f64).collect() });
            for l in 0..6 {
                sh.push(Shell::primitive(c, l, 0.06 * 7f64.powi(l as i32 % 4)));
            }
        }
        let b = Basis::new(sh);
        let shells: Vec<usize> = (0..b.shells.len()).collect();
        let pts: Vec<[f64; 3]> = (0..300).map(|i| i as f64 / 299.0).map(|t| [11.0 * t - 0.5, 1.3 * (7.0 * t).sin(), 1.9 * (5.0 * t).cos()]).collect();
        let (n, np) = (b.size, pts.len());
        // Half the atoms are the other half's images.
        let half = b.offsets[b.shells.len() / 2];
        let slots: Vec<u32> = b.offsets[..b.shells.len()].iter().map(|o| (o % half) as u32).collect();
        for (k, slots) in [(n, None), (half, Some(&slots[..]))] {
            let (phi, g) = by_point(&b, &shells, slots, k, &pts, true);
            assert_eq!(by_point(&b, &shells, slots, k, &pts, false).0, phi);
            let (mut worst, mut largest) = (0.0f64, 0.0f64);
            for (p, pt) in pts.iter().enumerate() {
                let (mut v, mut h) = (vec![0.0; n], vec![0.0; 3 * n]);
                at_shells(&b, &shells, *pt, &mut v, Some(&mut h));
                for f in 0..k {
                    let sum = |a: &dyn Fn(usize) -> f64| (f..n).step_by(k).map(a).sum::<f64>();
                    let pairs = [(phi[p * k + f], sum(&|i| v[i])), (g[0][p * k + f], sum(&|i| h[3 * i])), (g[1][p * k + f], sum(&|i| h[3 * i + 1])), (g[2][p * k + f], sum(&|i| h[3 * i + 2]))];
                    for (x, y) in pairs {
                        worst = worst.max((x - y).abs() / y.abs().max(1.0));
                        largest = largest.max(y.abs());
                    }
                }
            }
            println!("{k} functions: worst {worst:.2e}, largest value {largest:.1e}");
            assert!(worst < 3e-15, "{worst:.2e}");
            let mut a = [vec![0.0; n * np], vec![0.0; n * np], vec![0.0; n * np], vec![0.0; n * np]];
            let mut c = a.clone();
            for (s, plain) in [(&mut a, true), (&mut c, false)] {
                let [f, x, y, z] = s;
                let r = Some([&mut x[..k * np], &mut y[..k * np], &mut z[..k * np]]);
                if plain { over_points_body(&b, &shells, slots, &pts, &mut f[..k * np], r) } else { over_points(&b, &shells, slots, &pts, &mut f[..k * np], r) }
            }
            assert!(a.iter().flatten().zip(c.iter().flatten()).all(|(x, y)| x.to_bits() == y.to_bits()), "the vector build differs");
        }
    }

    /// The second derivatives contracted as they are made
    /// (`second_over_points`) are `at_shells_hessian`'s contracted after: each
    /// function's sum over the points and each point's over the functions,
    /// shells up to l = 4, images folded, more points than one run holds. And
    /// both compilations agree to the bit.
    #[test]
    fn contracted_second_derivatives_are_the_tables() {
        let mut sh = Vec::new();
        for a in 0..4 {
            let c = [1.8 * a as f64, 0.4 * (a % 3) as f64, -0.7 * (a % 2) as f64];
            sh.push(Shell { centre: c, l: 0, exponents: (0..7).map(|k| 0.1 * 4f64.powi(k)).collect(), coefficients: (0..7).map(|k| 1.0 - 0.17 * k as f64).collect() });
            for l in 0..5 {
                sh.push(Shell::primitive(c, l, 0.06 * 5f64.powi(l as i32 % 3)));
            }
        }
        let b = Basis::new(sh);
        let shells: Vec<usize> = (0..b.shells.len()).collect();
        let pts: Vec<[f64; 3]> = (0..200).map(|i| i as f64 / 199.0).map(|t| [7.0 * t - 0.5, 1.3 * (7.0 * t).sin(), 1.9 * (5.0 * t).cos()]).collect();
        let (n, np) = (b.size, pts.len());
        let half = n / 2;
        let slots: Vec<u32> = b.offsets[..b.shells.len()].iter().map(|o| (o % half) as u32).collect();
        let w: [Vec<f64>; 3] = std::array::from_fn(|e| (0..np).map(|p| ((p * (e + 3)) as f64).sin()).collect());
        let x: Vec<f64> = (0..half * np).map(|i| (i as f64 * 0.37).cos()).collect();
        let run = |plain: bool| {
            let mut sums = vec![[0.0; 3]; half];
            let mut at = [vec![0.0; np], vec![0.0; np], vec![0.0; np]];
            let [ax, ay, az] = &mut at;
            let (w, to) = ([&w[0][..], &w[1][..], &w[2][..]], [&mut ax[..], &mut ay[..], &mut az[..]]);
            if plain { second_over_points_body(&b, &shells, Some(&slots), &pts, w, &x, &mut sums, to) } else { second_over_points(&b, &shells, Some(&slots), &pts, w, &x, &mut sums, to) }
            (sums, at)
        };
        let (sums, at) = run(false);
        assert_eq!((sums.clone(), at.clone()), run(true));
        let mut want = vec![[0.0; 3]; half];
        let (mut worst, mut largest) = (0.0f64, 0.0f64);
        for (p, pt) in pts.iter().enumerate() {
            let (mut v, mut g, mut h) = (vec![0.0; n], vec![0.0; 3 * n], vec![0.0; 6 * n]);
            at_shells_hessian(&b, &shells, *pt, &mut v, &mut g, &mut h);
            let mut point = [0.0; 3];
            for f in 0..n {
                let h = &h[6 * f..6 * f + 6];
                let rows = [[h[0], h[3], h[4]], [h[3], h[1], h[5]], [h[4], h[5], h[2]]];
                for k in 0..3 {
                    let t = x[(f % half) * np + p] * (0..3).map(|e| w[e][p] * rows[k][e]).sum::<f64>();
                    want[f % half][k] += t;
                    point[k] += t;
                }
            }
            for k in 0..3 {
                worst = worst.max((point[k] - at[k][p]).abs());
                largest = largest.max(point[k].abs());
            }
        }
        for (a, b) in sums.iter().flatten().zip(want.iter().flatten()) {
            worst = worst.max((a - b).abs());
            largest = largest.max(b.abs());
        }
        println!("  worst {worst:.1e} of {largest:.1e}");
        assert!(worst < 1e-12 * largest, "{worst:.1e} of {largest:.1e}");
    }
}
