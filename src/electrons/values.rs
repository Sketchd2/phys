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

/// The basis functions moving with their centres, as a gradient-corrected
/// functional's force needs it: `sum_f z_f(p) d_k f(p) + x_f(p) d_k (w . grad f)(p)` for
/// each axis `k`, with a vector `w` at each point and two numbers `x` and `z` for each
/// function and point (by function, `x[f * np + p]`). Added point by point, over the
/// functions, to `at[k][p]`; and over the points, for all the functions of one centre
/// together, to `sums[f][k]` of the first of them. No second derivative is stored.
///
/// **By centre and not by shell**, which is what a force asks for: the shells of
/// one centre with the same angular part are added up first, each by its `x`, `z` and
/// radial part, and differentiated once. Of a water's sixteen shells on its oxygen that
/// leaves four, and of its 57 exponentials the 39 that are different. A centre's shells
/// follow one another in a basis and in its images; where they did not, the numbers
/// would be the same and only the gain lost.
///
/// Sums are fused multiply-adds, exactly specified, so every machine has the same bits
/// (`linalg::product_nt`).
#[allow(clippy::too_many_arguments)]
pub fn moving_over_points(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], w: [&[f64]; 3], x: &[f64], z: &[f64], sums: &mut [[f64; 3]], at: [&mut [f64]; 3]) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
            // Safety: the processor has just been found to support both.
            return unsafe { moving_over_points_avx2(basis, shells, slots, pts, w, x, z, sums, at) };
        }
    }
    moving_over_points_body(basis, shells, slots, pts, w, x, z, sums, at);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn moving_over_points_avx2(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], w: [&[f64]; 3], x: &[f64], z: &[f64], sums: &mut [[f64; 3]], at: [&mut [f64]; 3]) {
    moving_over_points_body(basis, shells, slots, pts, w, x, z, sums, at);
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn moving_over_points_body(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], w: [&[f64]; 3], x: &[f64], z: &[f64], sums: &mut [[f64; 3]], mut at: [&mut [f64]; 3]) {
    const ZERO: [f64; RUN] = [0.0; RUN];
    let np = pts.len();
    // Each shell's first function, and the shells in their runs of one centre.
    let mut next = 0;
    let first: Vec<usize> = shells.iter().enumerate().map(|(i, &is)| {
        next += table(basis.shells[is].l).0.len();
        slots.map_or(next - table(basis.shells[is].l).0.len(), |s| s[i] as usize)
    }).collect();
    let runs: Vec<std::ops::Range<usize>> = {
        let mut from = 0;
        shells.chunk_by(|&a, &b| basis.shells[a].centre == basis.shells[b].centre).map(|c| {
            from += c.len();
            from - c.len()..from
        }).collect()
    };
    let mut pows = [[[1.0f64; RUN]; 3]; MAX_TABLED_L + 1];
    let (mut d2, mut wd) = (ZERO, ZERO);
    let mut out = [ZERO; 3];
    // The centre's exponentials that are not nothing here, each exponent once.
    let mut exponents: Vec<f64> = Vec::new();
    let mut exponentials: Vec<[f64; RUN]> = Vec::new();
    // A shell's radial part and its two slopes over r: `R`, `R'/r`, `(R'/r)'/r`.
    let mut radial = [ZERO; 3];
    // For each component of one angular momentum, summed over the centre's shells:
    // `x` against the three, `z` against the first two.
    let mut summed: Vec<[[f64; RUN]; 5]> = Vec::new();
    for (c, some) in pts.chunks(RUN).enumerate() {
        let (start, m) = (c * RUN, some.len());
        let w = w.map(|v| &v[start..start + m]);
        for run in &runs {
            let centre = basis.shells[shells[run.start]].centre;
            for e in 0..3 {
                for (d, q) in pows[1][e][..m].iter_mut().zip(some) {
                    *d = q[e] - centre[e];
                }
            }
            {
                let [dx, dy, dz] = &pows[1];
                for p in 0..m {
                    d2[p] = dx[p] * dx[p] + dy[p] * dy[p] + dz[p] * dz[p];
                    wd[p] = w[0][p] * dx[p] + w[1][p] * dy[p] + w[2][p] * dz[p];
                }
            }
            let nearest = d2[..m].iter().fold(f64::INFINITY, |a, b| a.min(*b));
            exponents.clear();
            let mut highest = 0;
            for &is in &shells[run.clone()] {
                let sh = &basis.shells[is];
                highest = highest.max(sh.l);
                for &a in &sh.exponents {
                    if a * nearest <= NEGLIGIBLE_EXPONENT && !exponents.contains(&a) {
                        exponents.push(a);
                    }
                }
            }
            if exponents.is_empty() {
                continue;
            }
            if exponentials.len() < exponents.len() {
                exponentials.resize(exponents.len(), ZERO);
            }
            for (a, to) in exponents.iter().zip(&mut exponentials) {
                for (to, d2) in to[..m].iter_mut().zip(&d2[..m]) {
                    let t = a * d2;
                    let g = exp_neg(t.min(NEGLIGIBLE_EXPONENT));
                    *to = if t > NEGLIGIBLE_EXPONENT { 0.0 } else { g };
                }
            }
            for n in 2..=highest {
                let (below, rest) = pows.split_at_mut(n);
                for e in 0..3 {
                    for ((o, a), b) in rest[0][e][..m].iter_mut().zip(&below[n - 1][e][..m]).zip(&below[1][e][..m]) {
                        *o = a * b;
                    }
                }
            }
            out.iter_mut().for_each(|o| o[..m].fill(0.0));
            for l in 0..=highest {
                let (comps, scales) = table(l);
                summed.resize(summed.len().max(comps.len()), [ZERO; 5]);
                let mut any = false;
                for i in run.clone() {
                    let sh = &basis.shells[shells[i]];
                    if sh.l != l {
                        continue;
                    }
                    let mut here = false;
                    for (a, c) in sh.exponents.iter().zip(&sh.coefficients) {
                        let Some(k) = exponents.iter().position(|e| e == a) else { continue };
                        if !here {
                            radial.iter_mut().for_each(|r| r[..m].fill(0.0));
                        }
                        here = true;
                        let (c1, c2) = (-2.0 * a * c, 4.0 * a * a * c);
                        let [r0, r1, r2] = &mut radial;
                        let (r0, r1, r2, e) = (&mut r0[..m], &mut r1[..m], &mut r2[..m], &exponentials[k][..m]);
                        for p in 0..m {
                            r0[p] = e[p].mul_add(*c, r0[p]);
                            r1[p] = e[p].mul_add(c1, r1[p]);
                            r2[p] = e[p].mul_add(c2, r2[p]);
                        }
                    }
                    if !here {
                        continue;
                    }
                    if !any {
                        summed[..comps.len()].iter_mut().flatten().for_each(|s| s[..m].fill(0.0));
                    }
                    any = true;
                    let (r0, r1, r2) = (&radial[0][..m], &radial[1][..m], &radial[2][..m]);
                    for (k, s) in summed[..comps.len()].iter_mut().enumerate() {
                        let f = first[i] + k;
                        let (xs, zs) = (&x[f * np + start..f * np + start + m], &z[f * np + start..f * np + start + m]);
                        let [x0, x1, x2, z0, z1] = s;
                        let (x0, x1, x2, z0, z1) = (&mut x0[..m], &mut x1[..m], &mut x2[..m], &mut z0[..m], &mut z1[..m]);
                        for p in 0..m {
                            x0[p] = xs[p].mul_add(r0[p], x0[p]);
                            x1[p] = xs[p].mul_add(r1[p], x1[p]);
                            x2[p] = xs[p].mul_add(r2[p], x2[p]);
                            z0[p] = zs[p].mul_add(r0[p], z0[p]);
                            z1[p] = zs[p].mul_add(r1[p], z1[p]);
                        }
                    }
                }
                if !any {
                    continue;
                }
                let [dx, dy, dz] = &pows[1];
                let (dx, dy, dz, wd) = (&dx[..m], &dy[..m], &dz[..m], &wd[..m]);
                let [ox, oy, oz] = &mut out;
                let (ox, oy, oz) = (&mut ox[..m], &mut oy[..m], &mut oz[..m]);
                for ((s, c), &scale) in summed.iter().zip(comps).zip(scales) {
                    let [x0, x1, x2, z0, z1] = s;
                    let (s0, s1, s2, t0, t1) = (&x0[..m], &x1[..m], &x2[..m], &z0[..m], &z1[..m]);
                    if l == 0 {
                        for p in 0..m {
                            // The factor of d_k: s has only its radial part.
                            let along = scale * (s2[p] * wd[p] + t1[p]);
                            let straight = scale * s1[p];
                            ox[p] += along * dx[p] + straight * w[0][p];
                            oy[p] += along * dy[p] + straight * w[1][p];
                            oz[p] += along * dz[p] + straight * w[2][p];
                        }
                        continue;
                    }
                    // d^n, n d^(n-1) and n (n-1) d^(n-2) along each axis.
                    let lower = |e: usize| if c[e] == 0 { (0.0, &ZERO[..m]) } else { (c[e] as f64, &pows[c[e] - 1][e][..m]) };
                    let lowest = |e: usize| if c[e] < 2 { (0.0, &ZERO[..m]) } else { ((c[e] * (c[e] - 1)) as f64, &pows[c[e] - 2][e][..m]) };
                    let (px, py, pz) = (&pows[c[0]][0][..m], &pows[c[1]][1][..m], &pows[c[2]][2][..m]);
                    let ((n1, l1), (n2, l2), (n3, l3)) = (lower(0), lower(1), lower(2));
                    let ((m1, b1), (m2, b2), (m3, b3)) = (lowest(0), lowest(1), lowest(2));
                    for p in 0..m {
                        let (x0, y0, z0) = (px[p], py[p], pz[p]);
                        let (x1, y1, z1) = (n1 * l1[p], n2 * l2[p], n3 * l3[p]);
                        let (x2, y2, z2) = (m1 * b1[p], m2 * b2[p], m3 * b3[p]);
                        let (wx, wy, wz) = (w[0][p], w[1][p], w[2][p]);
                        let a = x0 * y0 * z0;
                        let (ax, ay, az) = (x1 * y0 * z0, x0 * y1 * z0, x0 * y0 * z1);
                        let (xy, xz, yz) = (x1 * y1 * z0, x1 * y0 * z1, x0 * y1 * z1);
                        let wa = wx * ax + wy * ay + wz * az;
                        // The factors of d_k, of the angular part's slope and of w_k.
                        let along = scale * (wa * s1[p] + a * (s2[p] * wd[p] + t1[p]));
                        let turning = scale * (s1[p] * wd[p] + t0[p]);
                        let straight = scale * a * s1[p];
                        let bent = scale * s0[p];
                        ox[p] += (wx * x2 * y0 * z0 + wy * xy + wz * xz) * bent + along * dx[p] + ax * turning + straight * wx;
                        oy[p] += (wx * xy + wy * x0 * y2 * z0 + wz * yz) * bent + along * dy[p] + ay * turning + straight * wy;
                        oz[p] += (wx * xz + wy * yz + wz * x0 * y0 * z2) * bent + along * dz[p] + az * turning + straight * wz;
                    }
                }
            }
            for ((sum, to), o) in sums[first[run.start]].iter_mut().zip(at.iter_mut()).zip(&out) {
                // Four sums side by side, so that they can be one vector.
                let mut four = [0.0; 4];
                let mut parts = o[..m].chunks_exact(4);
                for q in &mut parts {
                    for l in 0..4 {
                        four[l] += q[l];
                    }
                }
                *sum += four.iter().sum::<f64>() + parts.remainder().iter().sum::<f64>();
                for (t, v) in to[start..start + m].iter_mut().zip(&o[..m]) {
                    *t += v;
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

    /// The derivatives summed centre by centre as they are made
    /// (`moving_over_points`) are `at_shells_hessian`'s summed after: each
    /// centre's sum over the points and each point's over the functions,
    /// shells up to l = 4 that share exponents and do not, images folded, more
    /// points than one run holds. And both compilations agree to the bit.
    #[test]
    fn functions_moving_with_their_centres_are_the_tables() {
        let mut sh = Vec::new();
        for a in 0..4 {
            let c = [1.8 * a as f64, 0.4 * (a % 3) as f64, -0.7 * (a % 2) as f64];
            sh.push(Shell { centre: c, l: 0, exponents: (0..7).map(|k| 0.1 * 4f64.powi(k)).collect(), coefficients: (0..7).map(|k| 1.0 - 0.17 * k as f64).collect() });
            for l in 0..5 {
                sh.push(Shell::primitive(c, l, 0.06 * 5f64.powi(l as i32 % 3)));
                sh.push(Shell::primitive(c, l, 0.1 * 4f64.powi(l as i32 % 2)));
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
        let z: Vec<f64> = (0..half * np).map(|i| 1.5 * (i as f64 * 0.23).sin()).collect();
        let run = |plain: bool| {
            let mut sums = vec![[0.0; 3]; half];
            let mut at = [vec![0.0; np], vec![0.0; np], vec![0.0; np]];
            let [ax, ay, az] = &mut at;
            let (w, to) = ([&w[0][..], &w[1][..], &w[2][..]], [&mut ax[..], &mut ay[..], &mut az[..]]);
            if plain { moving_over_points_body(&b, &shells, Some(&slots), &pts, w, &x, &z, &mut sums, to) } else { moving_over_points(&b, &shells, Some(&slots), &pts, w, &x, &z, &mut sums, to) }
            (sums, at)
        };
        let (sums, at) = run(false);
        assert_eq!((sums.clone(), at.clone()), run(true));
        // Every function's sum goes to its centre's first.
        let head: Vec<usize> = (0..half).map(|f| {
            let of = |f: usize| b.shells[(0..b.shells.len()).rev().find(|&s| b.offsets[s] <= f).expect("a shell")].centre;
            (0..=f).find(|&g| of(g) == of(f)).expect("itself")
        }).collect();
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
                    let t = x[(f % half) * np + p] * (0..3).map(|e| w[e][p] * rows[k][e]).sum::<f64>() + z[(f % half) * np + p] * g[3 * f + k];
                    want[head[f % half]][k] += t;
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
