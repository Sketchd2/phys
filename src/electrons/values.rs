//! Basis functions evaluated at points, with their gradients — what a grid
//! integral and a gradient-corrected functional need.

use super::basis::{component_scale, components, Basis, Shell};
use super::exponential::exp_neg_fused;

/// A primitive whose `a r^2` exceeds this is left out where it is evaluated.
/// What that takes from an integral is the norm of the part left out, over the
/// function's own, which is the same for every exponent: at most 4.5e-14 for a
/// function and 3.7e-13 for its slope, both at l = 5 and less below it
/// (`what_is_left_out_of_a_function_is_nothing`). The value at a point is no
/// measure of it: a tight primitive of high l can lose 2.5e-11 there, over a
/// volume the tighter the smaller. It was 60, a fifth more exponentials. Near a
/// heavy nucleus every primitive counts; a bohr away, the tight ones that make
/// up a core function's cusp are zero, and evaluating their exponentials was
/// most of what building the basis values cost.
const NEGLIGIBLE_EXPONENT: f64 = 40.0;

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
/// and the arithmetic, exponentials included (`exponential::exp_neg_fused`), runs
/// along the points, which is what the processor's vectors want. Taking a run
/// of shells' exponentials together at one point, tried first, was 5-12%
/// slower than `at_shells`: two thirds of them are negligible, and the memory
/// traffic was unchanged.
///
/// What the shells of one centre have in common is made once for them
/// ([`Centre`]), and multiply and add are fused: the same bits on every
/// machine, a fused operation being exactly specified, but slow where the
/// processor has none.
pub fn over_points(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], phi: &mut [f64], grad: Option<[&mut [f64]; 3]>) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
            // Safety: the processor has just been found to support both features.
            return unsafe { over_points_avx2(basis, shells, slots, pts, phi, grad) };
        }
    }
    over_points_body(basis, shells, slots, pts, phi, grad);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn over_points_avx2(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], phi: &mut [f64], grad: Option<[&mut [f64]; 3]>) {
    over_points_body(basis, shells, slots, pts, phi, grad);
}

/// Points taken together: a batch's most (`scf::Batches::MAX_POINTS`).
const RUN: usize = 128;

/// What the shells on one centre share over a run of points, made once for all
/// of them: the exponentials, by exponent, and each angular momentum's
/// components, by `l`.
///
/// An atom's basis repeats itself: a water's oxygen has sixteen shells on seven
/// or eight exponents that reach a bond away (its own orbitals, contracted over
/// one set for each `l`, and the freed primitives of the same set), so shell by
/// shell most exponentials were taken twice or three times over, and `x^n` and
/// the products of them once for every shell.
struct Centre {
    /// The run's points from the centre, to each power: `pows[n][e]`.
    pows: [[[f64; RUN]; 3]; MAX_TABLED_L + 1],
    powered: usize,
    r2: [f64; RUN],
    nearest: f64,
    exponents: Vec<f64>,
    exponentials: Vec<[f64; RUN]>,
    /// Where each `l`'s components begin in `angular`; `usize::MAX` for one not
    /// asked for yet.
    begins: [usize; MAX_TABLED_L + 1],
    angular: Vec<Angular>,
    used: usize,
}

/// One component `s x^i y^j z^k` over a run, `s` its scale: itself, its three
/// slopes, and itself times each of `x`, `y`, `z` (which the radial part's slope
/// multiplies).
#[derive(Clone, Copy)]
struct Angular {
    value: [f64; RUN],
    slope: [[f64; RUN]; 3],
    along: [[f64; RUN]; 3],
}

impl Centre {
    fn new() -> Centre {
        Centre { pows: [[[1.0; RUN]; 3]; MAX_TABLED_L + 1], powered: 1, r2: [0.0; RUN], nearest: 0.0, exponents: Vec::new(), exponentials: Vec::new(), begins: [usize::MAX; MAX_TABLED_L + 1], angular: Vec::new(), used: 0 }
    }

    /// Moves to the centre `c`, seen from the points `xyz[e][..m]`.
    #[inline(always)]
    fn at(&mut self, c: [f64; 3], xyz: &[[f64; RUN]; 3], m: usize) {
        for e in 0..3 {
            for (d, x) in self.pows[1][e][..m].iter_mut().zip(&xyz[e][..m]) {
                *d = x - c[e];
            }
        }
        let [dx, dy, dz] = &self.pows[1];
        for p in 0..m {
            self.r2[p] = dx[p] * dx[p] + dy[p] * dy[p] + dz[p] * dz[p];
        }
        self.nearest = self.r2[..m].iter().fold(f64::INFINITY, |a, b| a.min(*b));
        self.powered = 1;
        self.exponents.clear();
        self.begins = [usize::MAX; MAX_TABLED_L + 1];
        self.used = 0;
    }

    /// `sh`'s radial part and that part's slope over `r`; whether it has any
    /// here at all.
    #[inline(always)]
    fn radial(&mut self, sh: &Shell, m: usize, rad: &mut [f64; RUN], drad: &mut [f64; RUN]) -> bool {
        let mut any = false;
        for (a, c) in sh.exponents.iter().zip(&sh.coefficients) {
            if a * self.nearest > NEGLIGIBLE_EXPONENT {
                continue;
            }
            let mut k = 0;
            while k < self.exponents.len() && self.exponents[k] != *a {
                k += 1;
            }
            // Written out here and not in a closure, which would be compiled
            // for any processor and not for this one's vectors.
            if k == self.exponents.len() {
                self.exponents.push(*a);
                if self.exponentials.len() == k {
                    self.exponentials.push([0.0; RUN]);
                }
                for (g, r2) in self.exponentials[k][..m].iter_mut().zip(&self.r2[..m]) {
                    let x = a * r2;
                    // Both computed, then one chosen: no branch.
                    let e = exp_neg_fused(x.min(NEGLIGIBLE_EXPONENT));
                    *g = if x > NEGLIGIBLE_EXPONENT { 0.0 } else { e };
                }
            }
            if !any {
                rad[..m].fill(0.0);
                drad[..m].fill(0.0);
                any = true;
            }
            let two = 2.0 * a;
            for ((r, dr), g) in rad[..m].iter_mut().zip(&mut drad[..m]).zip(&self.exponentials[k][..m]) {
                let e = c * g;
                *r += e;
                *dr -= two * e;
            }
        }
        any
    }

    /// Where the components of `l` are to begin among this centre's, and the
    /// powers they need.
    #[inline(always)]
    fn places(&mut self, l: usize, m: usize) -> usize {
        if self.begins[l] != usize::MAX {
            return self.begins[l];
        }
        for n in self.powered + 1..=l {
            let high = 1 << n.ilog2();
            let (below, rest) = self.pows.split_at_mut(n);
            let (u, v) = if n == high { (n / 2, n / 2) } else { (n - high, high) };
            for e in 0..3 {
                for ((o, a), b) in rest[0][e][..m].iter_mut().zip(&below[u][e][..m]).zip(&below[v][e][..m]) {
                    *o = a * b;
                }
            }
        }
        self.powered = self.powered.max(l);
        self.begins[l] = self.used;
        self.used += (l + 1) * (l + 2) / 2;
        self.begins[l]
    }

    /// Where the components of `l` begin in `angular`, made if they are not.
    #[inline(always)]
    fn components(&mut self, l: usize, m: usize, grad: bool) -> usize {
        const ZERO: [f64; RUN] = [0.0; RUN];
        if self.begins[l] != usize::MAX {
            return self.begins[l];
        }
        let begin = self.places(l, m);
        let (comps, scales) = table(l);
        if self.angular.len() < self.used {
            self.angular.resize(self.used, Angular { value: ZERO, slope: [ZERO; 3], along: [ZERO; 3] });
        }
        for ((c, &scale), to) in comps.iter().zip(scales).zip(&mut self.angular[begin..]) {
            let pows = &self.pows;
            let (px, py, pz) = (&pows[c[0]][0][..m], &pows[c[1]][1][..m], &pows[c[2]][2][..m]);
            let value = &mut to.value[..m];
            for p in 0..m {
                value[p] = scale * (px[p] * py[p] * pz[p]);
            }
            if grad {
                // n x^(n - 1), and nothing for n = 0.
                let lower = |e: usize| if c[e] == 0 { (0.0, &ZERO[..m]) } else { (scale * c[e] as f64, &pows[c[e] - 1][e][..m]) };
                let ((nx, lx), (ny, ly), (nz, lz)) = (lower(0), lower(1), lower(2));
                let [sx, sy, sz] = &mut to.slope;
                let (sx, sy, sz) = (&mut sx[..m], &mut sy[..m], &mut sz[..m]);
                for p in 0..m {
                    sx[p] = nx * lx[p] * py[p] * pz[p];
                    sy[p] = px[p] * (ny * ly[p]) * pz[p];
                    sz[p] = px[p] * py[p] * (nz * lz[p]);
                }
                for e in 0..3 {
                    for ((o, v), d) in to.along[e][..m].iter_mut().zip(&to.value[..m]).zip(&pows[1][e][..m]) {
                        *o = v * d;
                    }
                }
            }
        }
        begin
    }
}

/// `xyz[e][p]` of a run of points.
#[inline(always)]
fn by_axis(run: &[[f64; 3]], xyz: &mut [[f64; RUN]; 3]) {
    for (p, q) in run.iter().enumerate() {
        for e in 0..3 {
            xyz[e][p] = q[e];
        }
    }
}

#[inline(always)]
fn over_points_body(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], phi: &mut [f64], mut grad: Option<[&mut [f64]; 3]>) {
    let np = pts.len();
    phi.fill(0.0);
    if let Some(g) = &mut grad {
        g.iter_mut().for_each(|x| x.fill(0.0));
    }
    let (mut rad, mut drad) = ([0.0; RUN], [0.0; RUN]);
    let mut xyz = [[0.0; RUN]; 3];
    let mut centre = Centre::new();
    for (c, run) in pts.chunks(RUN).enumerate() {
        let (at, m) = (c * RUN, run.len());
        by_axis(run, &mut xyz);
        let mut next = 0;
        // Shells on one centre follow one another.
        let mut here = None;
        for (i, &is) in shells.iter().enumerate() {
            let sh = &basis.shells[is];
            let slot = slots.map_or(next, |s| s[i] as usize);
            next += sh.size();
            if here != Some(sh.centre) {
                centre.at(sh.centre, &xyz, m);
                here = Some(sh.centre);
            }
            if !centre.radial(sh, m, &mut rad, &mut drad) {
                continue;
            }
            let begin = centre.components(sh.l, m, grad.is_some());
            let (rad, drad) = (&rad[..m], &drad[..m]);
            for (k, a) in centre.angular[begin..begin + sh.size()].iter().enumerate() {
                let o = (slot + k) * np + at..(slot + k) * np + at + m;
                for ((o, v), r) in phi[o.clone()].iter_mut().zip(&a.value[..m]).zip(rad) {
                    *o = v.mul_add(*r, *o);
                }
                if let Some(g) = &mut grad {
                    for ((g, slope), along) in g.iter_mut().zip(&a.slope).zip(&a.along) {
                        let (g, slope, along) = (&mut g[o.clone()], &slope[..m], &along[..m]);
                        for p in 0..m {
                            g[p] = slope[p].mul_add(rad[p], along[p].mul_add(drad[p], g[p]));
                        }
                    }
                }
            }
        }
    }
}

/// The functions' gradients against a number `x` for each function and point (by
/// function, `x[f * np + p]`), contracted as they are made and never stored:
/// `sum_f x_f(p) d_k phi_f(p)`, added point by point to `at[k][p]`, and each
/// centre's part of it summed over the points and handed to `moved`, with the
/// place in `shells` of the centre's first shell. An image's part goes with its
/// own centre, whatever cell function it folds into.
///
/// Shells of one `l` on one centre differ only in their radial parts, so `x`
/// is taken into those first, and each component's slope is met once a centre
/// rather than once a shell, and a thousand functions' gradients at each point are
/// not written down to be read once (eight waters:
/// `runs/e8f/hogg/children/grid-shares.md`).
#[allow(clippy::too_many_arguments)]
pub fn slopes_against(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], x: &[f64], moved: &mut dyn FnMut(usize, [f64; 3]), at: [&mut [f64]; 3]) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
            // Safety: the processor has just been found to support both features.
            return unsafe { slopes_against_avx2(basis, shells, slots, pts, x, moved, at) };
        }
    }
    slopes_against_body(basis, shells, slots, pts, x, moved, at);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn slopes_against_avx2(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], x: &[f64], moved: &mut dyn FnMut(usize, [f64; 3]), at: [&mut [f64]; 3]) {
    slopes_against_body(basis, shells, slots, pts, x, moved, at);
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn slopes_against_body(basis: &Basis, shells: &[usize], slots: Option<&[u32]>, pts: &[[f64; 3]], x: &[f64], moved: &mut dyn FnMut(usize, [f64; 3]), mut at: [&mut [f64]; 3]) {
    let np = pts.len();
    let (mut rad, mut drad) = ([0.0; RUN], [0.0; RUN]);
    let mut xyz = [[0.0; RUN]; 3];
    let mut centre = Centre::new();
    // Beside each component of `centre.angular`: `x` against its shells' radial
    // parts, and against those parts' slopes.
    let mut taken: Vec<[[f64; RUN]; 2]> = Vec::new();
    for (c, run) in pts.chunks(RUN).enumerate() {
        let (start, m) = (c * RUN, run.len());
        by_axis(run, &mut xyz);
        let mut next = 0;
        let mut i = 0;
        while i < shells.len() {
            let (first, here) = (i, basis.shells[shells[i]].centre);
            centre.at(here, &xyz, m);
            while i < shells.len() && basis.shells[shells[i]].centre == here {
                let sh = &basis.shells[shells[i]];
                let slot = slots.map_or(next, |s| s[i] as usize);
                next += sh.size();
                i += 1;
                if !centre.radial(sh, m, &mut rad, &mut drad) {
                    continue;
                }
                let had = centre.used;
                let begin = centre.places(sh.l, m);
                if taken.len() < centre.used {
                    taken.resize(centre.used, [[0.0; RUN]; 2]);
                }
                taken[had..centre.used].iter_mut().flatten().for_each(|t| t[..m].fill(0.0));
                let (rad, drad) = (&rad[..m], &drad[..m]);
                for (k, [a, b]) in taken[begin..begin + sh.size()].iter_mut().enumerate() {
                    let xs = &x[(slot + k) * np + start..(slot + k) * np + start + m];
                    let (a, b) = (&mut a[..m], &mut b[..m]);
                    for p in 0..m {
                        a[p] = xs[p].mul_add(rad[p], a[p]);
                        b[p] = xs[p].mul_add(drad[p], b[p]);
                    }
                }
            }
            if centre.used == 0 {
                continue;
            }
            // With `A` and `B` those two, `sum_c A_c grad(c) + d sum_c B_c c` over
            // the components `c = s x^i y^j z^k`: the slopes are made where they
            // are used, from powers that stay in the cache, which twenty
            // components' worth of them written down would not.
            const ZERO: [f64; RUN] = [0.0; RUN];
            let mut out = [[0.0; RUN]; 3];
            let mut along = [0.0; RUN];
            let pows = &centre.pows;
            for l in 0..=MAX_TABLED_L {
                let begin = centre.begins[l];
                if begin == usize::MAX {
                    continue;
                }
                let (comps, scales) = table(l);
                for ((c, &scale), [a, b]) in comps.iter().zip(scales).zip(&taken[begin..]) {
                    let (a, b, along) = (&a[..m], &b[..m], &mut along[..m]);
                    let [ox, oy, oz] = &mut out;
                    let (ox, oy, oz) = (&mut ox[..m], &mut oy[..m], &mut oz[..m]);
                    let (px, py, pz) = (&pows[c[0]][0][..m], &pows[c[1]][1][..m], &pows[c[2]][2][..m]);
                    if l == 0 {
                        for p in 0..m {
                            along[p] += scale * b[p];
                        }
                        continue;
                    }
                    // n x^(n - 1), and nothing for n = 0.
                    let (nx, lx) = if c[0] == 0 { (0.0, &ZERO[..m]) } else { (c[0] as f64, &pows[c[0] - 1][0][..m]) };
                    let (ny, ly) = if c[1] == 0 { (0.0, &ZERO[..m]) } else { (c[1] as f64, &pows[c[1] - 1][1][..m]) };
                    let (nz, lz) = if c[2] == 0 { (0.0, &ZERO[..m]) } else { (c[2] as f64, &pows[c[2] - 1][2][..m]) };
                    for p in 0..m {
                        let a = scale * a[p];
                        let (yz, ax) = (py[p] * pz[p], a * px[p]);
                        along[p] = (scale * b[p] * px[p]).mul_add(yz, along[p]);
                        ox[p] = (a * nx * lx[p]).mul_add(yz, ox[p]);
                        oy[p] = (ax * ny * ly[p]).mul_add(pz[p], oy[p]);
                        oz[p] = (ax * py[p] * nz).mul_add(lz[p], oz[p]);
                    }
                }
            }
            for (o, d) in out.iter_mut().zip(&centre.pows[1]) {
                for ((o, d), along) in o[..m].iter_mut().zip(&d[..m]).zip(&along[..m]) {
                    *o += d * along;
                }
            }
            moved(first, std::array::from_fn(|e| {
                // Four sums side by side, so that they can be one vector.
                let mut four = [0.0; 4];
                let mut parts = out[e][..m].chunks_exact(4);
                for q in &mut parts {
                    for l in 0..4 {
                        four[l] += q[l];
                    }
                }
                four.iter().sum::<f64>() + parts.remainder().iter().sum::<f64>()
            }));
            for (to, o) in at.iter_mut().zip(&out) {
                for (t, v) in to[start..start + m].iter_mut().zip(&o[..m]) {
                    *t += v;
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
                    let g = exp_neg_fused(t.min(NEGLIGIBLE_EXPONENT));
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

    /// What leaving a primitive out (`NEGLIGIBLE_EXPONENT`) takes from a function
    /// and from its slope, against the closed form: the norm of what is left out
    /// over the norm of the whole, which is what an integral can lose, for
    /// primitives of every width a basis has. The other tests here compare the
    /// code with itself, and pass with the limit at 20.
    #[test]
    fn what_is_left_out_of_a_function_is_nothing() {
        let (mut out, mut kept) = ([0.0f64; 2], [0.0f64; 2]);
        for l in 0..6 {
            for k in 0..24 {
                let a = 0.05 * 2f64.powi(k);
                let b = Basis::new(vec![Shell::primitive([0.0; 3], l, a)]);
                let c = b.shells[0].coefficients[0];
                // Evenly spaced from the centre, to `a r^2 = 70`.
                let pts: Vec<[f64; 3]> = (0..512).map(|i| [(i as f64 + 0.5) / 512.0 * (70.0 / a).sqrt(), 0.0, 0.0]).collect();
                let (phi, g) = by_point(&b, &[0], None, b.size, &pts, true);
                // Squares over the volume: left out, rounded, and the whole.
                let mut sums = [[0.0f64; 3]; 2];
                for (i, p) in pts.iter().enumerate() {
                    let (x, e) = (p[0], c * (-a * p[0] * p[0]).exp());
                    // The first component is `x^l`, whose scale is one.
                    let up = x.powi(l as i32);
                    let down = if l == 0 { 0.0 } else { l as f64 * x.powi(l as i32 - 1) };
                    let pairs = [(phi[i * b.size], up * e), (g[0][i * b.size], (down - 2.0 * a * x * up) * e)];
                    for (s, (got, exact)) in sums.iter_mut().zip(pairs) {
                        s[(got != 0.0) as usize] += (x * (got - exact)).powi(2);
                        s[2] += (x * exact).powi(2);
                    }
                }
                for q in 0..2 {
                    out[q] = out[q].max((sums[q][0] / sums[q][2]).sqrt());
                    kept[q] = kept[q].max((sums[q][1] / sums[q][2]).sqrt());
                }
            }
        }
        println!("  left out {:.1e} of a function, {:.1e} of its slope; rounding {:.1e}, {:.1e}", out[0], out[1], kept[0], kept[1]);
        assert!(out[0] > 0.0 && out[0] < 1e-13 && out[1] < 1e-12, "{out:?}");
        assert!(kept[0] < 1e-15 && kept[1] < 1e-15, "{kept:?}");
    }

    /// The gradients against a number for each function and point
    /// (`slopes_against`) are `over_points`' gradients contracted after: each
    /// centre's sum, over its shells and every point, and each point's over the
    /// functions, with images folded in.
    #[test]
    fn slopes_contracted_as_they_are_made_are_the_same() {
        let mut seed = 23u64;
        let mut r = move || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as f64 / (1u64 << 31) as f64
        };
        let mut shells = Vec::new();
        for _ in 0..7 {
            let c = [4.0 * r(), 4.0 * r(), 4.0 * r()];
            for l in [0, 0, 1, 2, 0, 3, 1] {
                // Two sets of exponents, some shared, one too tight to be seen.
                let set = [0.3, 0.9, 4.0, 5e4];
                let from = (3.0 * r()) as usize;
                shells.push(Shell::contracted(c, l, set[from..].to_vec(), (from..4).map(|_| 0.2 + r()).collect()));
            }
        }
        let count = shells.len();
        let b = Basis::new(shells);
        let list: Vec<usize> = (0..count).filter(|i| i % 5 != 3).collect();
        let pts: Vec<[f64; 3]> = (0..RUN + 13).map(|_| [4.0 * r(), 4.0 * r(), 4.0 * r()]).collect();
        let np = pts.len();
        // Every shell over the same few functions, so that they overlap.
        let folded: Vec<u32> = list.iter().map(|i| (i % 3) as u32).collect();
        for slots in [None, Some(&folded[..])] {
            let k = if slots.is_some() { 12 } else { list.iter().map(|i| b.shells[*i].size()).sum() };
            let x: Vec<f64> = (0..k * np).map(|_| r() - 0.5).collect();
            let run = |plain: bool| {
                let mut sums = vec![[0.0; 3]; count];
                let mut at = [vec![0.0; np], vec![0.0; np], vec![0.0; np]];
                let [ax, ay, az] = &mut at;
                let to = [&mut ax[..], &mut ay[..], &mut az[..]];
                let mut moved = |i: usize, v: [f64; 3]| (0..3).for_each(|e| sums[list[i] / 7][e] += v[e]);
                if plain { slopes_against_body(&b, &list, slots, &pts, &x, &mut moved, to) } else { slopes_against(&b, &list, slots, &pts, &x, &mut moved, to) }
                (sums, at)
            };
            let (sums, at) = run(false);
            assert_eq!((sums.clone(), at.clone()), run(true));
            let mut want = vec![[0.0; 3]; count];
            let mut points = [vec![0.0; np], vec![0.0; np], vec![0.0; np]];
            let mut next = 0;
            for (i, is) in list.iter().enumerate() {
                let size = b.shells[*is].size();
                let slot = slots.map_or(next, |s| s[i] as usize);
                next += size;
                for (p, pt) in pts.iter().enumerate() {
                    let (mut v, mut g) = (vec![0.0; size], vec![0.0; 3 * size]);
                    at_shells(&b, &[*is], *pt, &mut v, Some(&mut g));
                    for f in 0..size {
                        for e in 0..3 {
                            let t = x[(slot + f) * np + p] * g[3 * f + e];
                            want[is / 7][e] += t;
                            points[e][p] += t;
                        }
                    }
                }
            }
            let largest = want.iter().flatten().fold(0.0f64, |a, b| a.max(b.abs()));
            let worst = sums.iter().flatten().zip(want.iter().flatten()).chain(at.iter().flatten().zip(points.iter().flatten())).fold(0.0f64, |w, (a, b)| w.max((a - b).abs()));
            println!("  worst {worst:.1e} of {largest:.1e}");
            assert!(largest > 1.0 && worst < 1e-12 * largest, "{worst:.1e} of {largest:.1e}");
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
