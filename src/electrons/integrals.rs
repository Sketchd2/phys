//! Integrals over Gaussian shells: McMurchie and Davidson.
//!
//! The product of two Gaussians is a Gaussian about a point between them, and
//! McMurchie-Davidson expands that product in *Hermite* Gaussians, whose
//! derivatives are easy. Overlap and kinetic energy are then products of
//! one-dimensional factors; anything Coulombic — attraction to a nucleus, the
//! repulsion of two electron distributions — is a sum of Hermite Coulomb
//! integrals `R_tuv`, built by recursion from the Boys function.
//!
//! Nothing here is specific to any element or angular momentum: the same code
//! handles an `s` shell on hydrogen and a `g` shell on uranium.

use super::basis::{components, component_scale, Basis, Shell};
use super::boys::{boys_lanes, boys_tabulated, LANES};
use super::linalg::Matrix;

/// Hermite expansion coefficients in one dimension:
/// `x_A^i x_B^j exp(..) = sum_t E[i][j][t] Lambda_t`.
///
/// Stored flat as `[(i * (jmax+1) + j) * (imax+jmax+1) + t]`.
struct Hermite {
    jmax: usize,
    tmax: usize,
    e: Vec<f64>,
}

impl Hermite {
    fn new(imax: usize, jmax: usize, a: f64, b: f64, ab: f64) -> Hermite {
        let p = a + b;
        let mu = a * b / p;
        let tmax = imax + jmax;
        let w = tmax + 1;
        let mut e = vec![0.0; (imax + 1) * (jmax + 1) * w];
        let idx = |i: usize, j: usize, t: usize| (i * (jmax + 1) + j) * w + t;
        // x_PA and x_PB, with P the product centre and ab = A - B.
        let xpa = -b / p * ab;
        let xpb = a / p * ab;
        let half = 0.5 / p;
        e[idx(0, 0, 0)] = (-mu * ab * ab).exp();
        for i in 0..=imax {
            for j in 0..=jmax {
                if i == 0 && j == 0 {
                    continue;
                }
                for t in 0..=(i + j) {
                    let v = if i > 0 {
                        let (ii, jj) = (i - 1, j);
                        let low = if t > 0 { e[idx(ii, jj, t - 1)] } else { 0.0 };
                        let mid = if t <= ii + jj { e[idx(ii, jj, t)] } else { 0.0 };
                        let high = if t + 1 <= ii + jj { e[idx(ii, jj, t + 1)] } else { 0.0 };
                        half * low + xpa * mid + (t + 1) as f64 * high
                    } else {
                        let (ii, jj) = (i, j - 1);
                        let low = if t > 0 { e[idx(ii, jj, t - 1)] } else { 0.0 };
                        let mid = if t <= ii + jj { e[idx(ii, jj, t)] } else { 0.0 };
                        let high = if t + 1 <= ii + jj { e[idx(ii, jj, t + 1)] } else { 0.0 };
                        half * low + xpb * mid + (t + 1) as f64 * high
                    };
                    e[idx(i, j, t)] = v;
                }
            }
        }
        Hermite { jmax, tmax, e }
    }

    #[inline]
    fn get(&self, i: usize, j: usize, t: usize) -> f64 {
        if t > i + j {
            return 0.0;
        }
        self.e[(i * (self.jmax + 1) + j) * (self.tmax + 1) + t]
    }
}

/// Hermite Coulomb integrals `R^0_tuv(p, PC)` for `t + u + v <= lmax`, flat as
/// `[(t * (lmax+1) + u) * (lmax+1) + v]`.
pub(crate) fn hermite_coulomb(lmax: usize, p: f64, pc: [f64; 3]) -> Vec<f64> {
    let mut scratch = Vec::new();
    let mut out = Vec::new();
    hermite_coulomb_into(lmax, p, pc, &mut scratch, &mut out);
    out
}

/// As [`hermite_coulomb`], into `out`, with `scratch` reused between calls:
/// this runs once per primitive quartet, and allocating two vectors each time
/// was a measurable part of building the integrals.
///
/// The recursion takes level `n` from level `n + 1` alone, so only two levels
/// are kept, `(lmax+1)^3` each, rather than all `lmax + 1` of them, and level 0
/// is written straight into `out`. Each entry is the same expression of the
/// same operands as when every level was kept, so the result is the same to
/// the bit; what changed is that a call no longer zeroes `(lmax+1)^4` entries
/// to use about a twenty-fourth of them, which at `lmax = 6` was 2401 against
/// 84 per level.
pub(crate) fn hermite_coulomb_into(lmax: usize, p: f64, pc: [f64; 3], scratch: &mut Vec<f64>, out: &mut Vec<f64>) {
    let mut seed = [0.0f64; 32];
    hermite_seeds(lmax, p, pc, &mut seed);
    hermite_from_seeds(lmax, pc, &seed, scratch, out);
}

/// `R^0_tuv(p, PC) - f R^0_tuv(ps, PC)`, the attraction to a point less the
/// attraction to a Gaussian about it, from one recursion rather than two.
/// The recursion is linear in its seeds `(-2p)^n F_n(p PC^2)` and its other
/// operands are `PC` alone, so it is run once on the seeds' difference:
/// the same quantity as two tables subtracted, to rounding, at half the
/// cost. The difference is taken at the seeds, before the recursion can
/// amplify each table's rounding, so it is no less accurate than
/// subtracting the tables (checked in `tests` below).
pub(crate) fn hermite_coulomb_screened_into(lmax: usize, p: f64, ps: f64, f: f64, pc: [f64; 3], scratch: &mut Vec<f64>, out: &mut Vec<f64>) {
    let (mut full, mut long) = ([0.0f64; 32], [0.0f64; 32]);
    hermite_seeds(lmax, p, pc, &mut full);
    hermite_seeds(lmax, ps, pc, &mut long);
    for n in 0..=lmax {
        full[n] -= f * long[n];
    }
    hermite_from_seeds(lmax, pc, &full, scratch, out);
}

/// A number for each of the charges taken together.
type Lane = [f64; LANES];

/// The charges in reach of a primitive pair, [`LANES`] at a time.
struct Charges {
    /// Which charge each lane holds, how many hold one, its charge (zero in a
    /// lane left over) and the product's centre from it.
    which: [usize; LANES],
    n: usize,
    z: Lane,
    pc: [Lane; 3],
}

impl Charges {
    fn none() -> Charges {
        Charges { which: [0; LANES], n: 0, z: [0.0; LANES], pc: [[0.0; LANES]; 3] }
    }

    /// Calls `with` on the charges of `nuclei` within `limit` of `centre`, a
    /// block at a time, in order.
    fn within(nuclei: &[(f64, [f64; 3])], centre: [f64; 3], limit: f64, mut with: impl FnMut(&Charges)) {
        let mut b = Charges::none();
        for (k, (z, c)) in nuclei.iter().enumerate() {
            let pc = [centre[0] - c[0], centre[1] - c[1], centre[2] - c[2]];
            if pc[0] * pc[0] + pc[1] * pc[1] + pc[2] * pc[2] > limit * limit {
                continue;
            }
            b.which[b.n] = k;
            b.z[b.n] = *z;
            for e in 0..3 {
                b.pc[e][b.n] = pc[e];
            }
            b.n += 1;
            if b.n == LANES {
                with(&b);
                b = Charges::none();
            }
        }
        if b.n > 0 {
            with(&b);
        }
    }
}

/// [`hermite_coulomb_screened_into`] for a block of charges, along the
/// processor's vectors: `out[((t (lmax+1) + u) (lmax+1) + v)][q]`.
fn hermite_screened_lanes(lmax: usize, p: f64, ps: f64, f: f64, b: &Charges, scratch: &mut Vec<Lane>, out: &mut Vec<Lane>) {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: the processor has the feature the function is compiled for.
        unsafe { hermite_screened_avx2(lmax, p, ps, f, b, scratch, out) };
        return;
    }
    hermite_screened_body(lmax, p, ps, f, b, scratch, out);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn hermite_screened_avx2(lmax: usize, p: f64, ps: f64, f: f64, b: &Charges, scratch: &mut Vec<Lane>, out: &mut Vec<Lane>) {
    hermite_screened_body(lmax, p, ps, f, b, scratch, out);
}

#[inline(always)]
fn hermite_screened_body(lmax: usize, p: f64, ps: f64, f: f64, b: &Charges, scratch: &mut Vec<Lane>, out: &mut Vec<Lane>) {
    let zero = [0.0; LANES];
    let (mut full, mut long) = ([zero; 32], [zero; 32]);
    let [x, y, z] = &b.pc;
    let (mut t, mut ts) = (zero, zero);
    for q in 0..LANES {
        let r2 = x[q] * x[q] + y[q] * y[q] + z[q] * z[q];
        (t[q], ts[q]) = (p * r2, ps * r2);
    }
    boys_lanes(lmax, &t, &mut full);
    boys_lanes(lmax, &ts, &mut long);
    // The two tables' seeds, differenced before the recursion.
    let (mut a, mut c) = (1.0, f);
    for (full, long) in full[..=lmax].iter_mut().zip(&long) {
        for q in 0..LANES {
            full[q] = a * full[q] - c * long[q];
        }
        a *= -2.0 * p;
        c *= -2.0 * ps;
    }
    let n1 = lmax + 1;
    let at = |t: usize, u: usize, v: usize| (t * n1 + u) * n1 + v;
    let layer = n1 * n1 * n1;
    scratch.resize(scratch.len().max(2 * layer), zero);
    out.clear();
    out.resize(layer, zero);
    if lmax == 0 {
        out[0] = full[0];
        return;
    }
    // `r = lower * below2 + w * below1` along the lanes.
    #[inline(always)]
    fn step(r: &mut Lane, lower: f64, below2: &Lane, w: &Lane, below1: &Lane) {
        for q in 0..LANES {
            r[q] = lower * below2[q] + w[q] * below1[q];
        }
    }
    let (mut prev, mut cur) = scratch.split_at_mut(layer);
    prev[0] = full[lmax];
    for n in (0..lmax).rev() {
        let top = lmax - n;
        let r: &mut [Lane] = if n == 0 { &mut out[..] } else { &mut cur[..] };
        let pv: &[Lane] = prev;
        r[0] = full[n];
        for t in 1..=top {
            for u in 0..=(top - t) {
                for v in 0..=(top - t - u) {
                    let below2 = if t > 1 { &pv[at(t - 2, u, v)] } else { &zero };
                    step(&mut r[at(t, u, v)], (t - 1) as f64, below2, x, &pv[at(t - 1, u, v)]);
                }
            }
        }
        for u in 1..=top {
            for v in 0..=(top - u) {
                let below2 = if u > 1 { &pv[at(0, u - 2, v)] } else { &zero };
                step(&mut r[at(0, u, v)], (u - 1) as f64, below2, y, &pv[at(0, u - 1, v)]);
            }
        }
        for v in 1..=top {
            let below2 = if v > 1 { &pv[at(0, 0, v - 2)] } else { &zero };
            step(&mut r[at(0, 0, v)], (v - 1) as f64, below2, z, &pv[at(0, 0, v - 1)]);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
}

/// What of a nucleus's attraction or pull is left out for its distance, hartree
/// (a bohr) a unit charge ([`one_electron_pair_gradient`],
/// [`nuclear_screened_block`]): a box of eight waters has some
/// half a million primitive pairs, so all of it together is far below 1e-10.
pub(crate) const PULL_TAIL: f64 = 1e-17;

/// From a block's table: each entry's sum over the charges, added to `sum`, and
/// for each charge the three contractions `sum_i x_i table[at_i[k]]` of
/// `up = (x, at)`.
fn contract_lanes(table: &[Lane], z: &Lane, up: &[(f64, [usize; 3])], sum: &mut [f64]) -> [Lane; 3] {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: the processor has the feature the function is compiled for.
        return unsafe { contract_avx2(table, z, up, sum) };
    }
    contract_body(table, z, up, sum)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn contract_avx2(table: &[Lane], z: &Lane, up: &[(f64, [usize; 3])], sum: &mut [f64]) -> [Lane; 3] {
    contract_body(table, z, up, sum)
}

#[inline(always)]
fn contract_body(table: &[Lane], z: &Lane, up: &[(f64, [usize; 3])], sum: &mut [f64]) -> [Lane; 3] {
    for (s, x) in sum.iter_mut().zip(table) {
        let mut half = [0.0; LANES / 2];
        for q in 0..LANES / 2 {
            half[q] = x[q] * z[q] + x[q + LANES / 2] * z[q + LANES / 2];
        }
        *s += (half[0] + half[1]) + (half[2] + half[3]);
    }
    let mut own = [[0.0; LANES]; 3];
    for (dh, up) in up {
        for (own, i) in own.iter_mut().zip(up) {
            let x = &table[*i];
            for q in 0..LANES {
                own[q] += dh * x[q];
            }
        }
    }
    own
}

/// `(-2p)^n F_n(p PC^2)` for `n = 0 ..= lmax`: the `(0, 0, 0)` entry of each
/// level of the Hermite recursion.
fn hermite_seeds(lmax: usize, p: f64, pc: [f64; 3], seed: &mut [f64; 32]) {
    let n1 = lmax + 1;
    let r2 = pc[0] * pc[0] + pc[1] * pc[1] + pc[2] * pc[2];
    let mut f = [0.0f64; 32];
    boys_tabulated(lmax, p * r2, &mut f[..n1]);
    let mut m2p = 1.0;
    for n in 0..=lmax {
        seed[n] = m2p * f[n];
        m2p *= -2.0 * p;
    }
}

/// The Hermite recursion down from its seeds to level 0, into `out`.
pub(crate) fn hermite_from_seeds(lmax: usize, pc: [f64; 3], seed: &[f64; 32], scratch: &mut Vec<f64>, out: &mut Vec<f64>) {
    let n1 = lmax + 1;
    let at = |t: usize, u: usize, v: usize| (t * n1 + u) * n1 + v;
    let layer = n1 * n1 * n1;
    if scratch.len() < 2 * layer {
        scratch.resize(2 * layer, 0.0);
    }
    out.clear();
    out.resize(layer, 0.0);
    if lmax == 0 {
        out[0] = seed[0];
        return;
    }
    let (mut prev, mut cur) = scratch.split_at_mut(layer);
    prev[0] = seed[lmax];
    for n in (0..lmax).rev() {
        let top = lmax - n;
        let r: &mut [f64] = if n == 0 { &mut out[..] } else { &mut cur[..] };
        r[0] = seed[n];
        // Which index the recursion steps down depends only on (t, u, v):
        // t when t > 0, else u when u > 0, else v. Taken as three loop nests
        // rather than a three-way branch per entry, the innermost loop over v
        // reads contiguous runs and has no branch, and every entry is the
        // same expression of the same operands as before (`0.0 + x` kept
        // where the lower term is absent), so the same bits.
        let pv: &[f64] = prev;
        for t in 1..=top {
            let tf = (t - 1) as f64;
            for u in 0..=(top - t) {
                let vmax = top - t - u;
                let (dst, p1) = (at(t, u, 0), at(t - 1, u, 0));
                if t > 1 {
                    let p2 = at(t - 2, u, 0);
                    for v in 0..=vmax {
                        r[dst + v] = tf * pv[p2 + v] + pc[0] * pv[p1 + v];
                    }
                } else {
                    for v in 0..=vmax {
                        r[dst + v] = 0.0 + pc[0] * pv[p1 + v];
                    }
                }
            }
        }
        for u in 1..=top {
            let uf = (u - 1) as f64;
            let vmax = top - u;
            let (dst, p1) = (at(0, u, 0), at(0, u - 1, 0));
            if u > 1 {
                let p2 = at(0, u - 2, 0);
                for v in 0..=vmax {
                    r[dst + v] = uf * pv[p2 + v] + pc[1] * pv[p1 + v];
                }
            } else {
                for v in 0..=vmax {
                    r[dst + v] = 0.0 + pc[1] * pv[p1 + v];
                }
            }
        }
        for v in 1..=top {
            let a = if v > 1 { (v - 1) as f64 * pv[at(0, 0, v - 2)] } else { 0.0 };
            r[at(0, 0, v)] = a + pc[2] * pv[at(0, 0, v - 1)];
        }
        std::mem::swap(&mut prev, &mut cur);
    }
}

/// A primitive pair: the Hermite tables and the product's exponent and centre.
pub(crate) struct Pair {
    p: f64,
    /// The first shell's exponent, which a derivative with respect to its
    /// centre needs.
    alpha: f64,
    /// The second shell's exponent, which the kinetic integral needs.
    beta: f64,
    centre: [f64; 3],
    coef: f64,
    hx: Hermite,
    hy: Hermite,
    hz: Hermite,
}

pub(crate) fn pairs(a: &Shell, b: &Shell, extra_j: usize) -> Vec<Pair> {
    pairs_ext(a, b, 0, extra_j)
}

/// Primitive pairs with Hermite tables reaching `extra_i` above the first
/// shell's angular momentum and `extra_j` above the second's.
pub(crate) fn pairs_ext(a: &Shell, b: &Shell, extra_i: usize, extra_j: usize) -> Vec<Pair> {
    let ab = [a.centre[0] - b.centre[0], a.centre[1] - b.centre[1], a.centre[2] - b.centre[2]];
    let mut out = Vec::with_capacity(a.exponents.len() * b.exponents.len());
    for (ea, ca) in a.exponents.iter().zip(&a.coefficients) {
        for (eb, cb) in b.exponents.iter().zip(&b.coefficients) {
            let p = ea + eb;
            let centre = [
                (ea * a.centre[0] + eb * b.centre[0]) / p,
                (ea * a.centre[1] + eb * b.centre[1]) / p,
                (ea * a.centre[2] + eb * b.centre[2]) / p,
            ];
            out.push(Pair {
                p,
                alpha: *ea,
                beta: *eb,
                centre,
                coef: ca * cb,
                hx: Hermite::new(a.l + extra_i, b.l + extra_j, *ea, *eb, ab[0]),
                hy: Hermite::new(a.l + extra_i, b.l + extra_j, *ea, *eb, ab[1]),
                hz: Hermite::new(a.l + extra_i, b.l + extra_j, *ea, *eb, ab[2]),
            });
        }
    }
    out
}

/// One shell pair's overlap and kinetic blocks, `[S, T]` per component pair
/// (row-major, `a`'s components by `b`'s): the arithmetic of
/// [`one_electron_where`] for those two, term for term and in the same order,
/// with `b` placed somewhere else (a periodic image). The box's are made by
/// `linear::primitives`; this is what that is checked against.
#[cfg(test)]
pub(crate) fn overlap_kinetic_block(a: &Shell, b: &Shell) -> Vec<[f64; 2]> {
    let pi = std::f64::consts::PI;
    let ca = components(a.l);
    let cb = components(b.l);
    let prs = pairs(a, b, 2);
    let mut block = vec![[0.0; 2]; ca.len() * cb.len()];
    for (ka, ka3) in ca.iter().enumerate() {
        for (kb, kb3) in cb.iter().enumerate() {
            let scale = component_scale(a.l, *ka3) * component_scale(b.l, *kb3);
            let (mut ss, mut tt) = (0.0, 0.0);
            for pr in prs.iter() {
                let (i, j, k) = (ka3[0], ka3[1], ka3[2]);
                let (l, m, nn) = (kb3[0], kb3[1], kb3[2]);
                let ex = |d: &Hermite, i: usize, j: usize| d.get(i, j, 0);
                let sx = ex(&pr.hx, i, l);
                let sy = ex(&pr.hy, j, m);
                let sz = ex(&pr.hz, k, nn);
                let norm = (pi / pr.p).powf(1.5);
                ss += pr.coef * sx * sy * sz * norm;
                let kin = |h: &Hermite, i: usize, l: usize, beta: f64| {
                    let mut r = beta * (2 * l + 1) as f64 * h.get(i, l, 0) - 2.0 * beta * beta * h.get(i, l + 2, 0);
                    if l >= 2 {
                        r -= 0.5 * (l * (l - 1)) as f64 * h.get(i, l - 2, 0);
                    }
                    r
                };
                let beta = pr.beta;
                let tx = kin(&pr.hx, i, l, beta);
                let ty = kin(&pr.hy, j, m, beta);
                let tz = kin(&pr.hz, k, nn, beta);
                tt += pr.coef * (tx * sy * sz + sx * ty * sz + sx * sy * tz) * norm;
            }
            block[ka * cb.len() + kb] = [ss * scale, tt * scale];
        }
    }
    block
}

/// How far from a primitive pair's product a charge's screened potential
/// still counts, for a table of order `n`; never beyond `reach + 6 /
/// sqrt(p)`, the sum of the two reaches, which is what this replaced.
///
/// The screened attraction of a product of exponent `p` decays as
/// `erfc(sqrt(ps) R)` with `1/ps = 1/omega^2 + 1/p`: the charge's Gaussian and
/// the product's add in quadrature, as convolved Gaussians do, not end to
/// end. Each order of the table brings at most `ps R / sqrt(p)` relative to
/// the product's own extent, so the reach is where `exp(-x) (x ps / p)^(n/2)`,
/// `x = ps R^2`, falls to `exp(-36)`, the tolerance the pair screens use. For
/// a diffuse pair (`p = 0.2`, the box's `omega = 0.47`) that is 19 bohr
/// against 26, some two fifths of the charges.
pub(crate) fn screened_reach(p: f64, omega: f64, n: usize, reach: f64) -> f64 {
    screened_reach_to(p, omega, n, reach, 36.0)
}

/// [`screened_reach`] to where the attraction has fallen by `exp(-tail)`.
pub(crate) fn screened_reach_to(p: f64, omega: f64, n: usize, reach: f64, tail: f64) -> f64 {
    let sum = reach + (36.0 / p).sqrt();
    if !reach.is_finite() {
        return sum;
    }
    let w2 = omega * omega;
    let ps = p * w2 / (p + w2);
    // x = tail + (n/2) ln(x ps/p), by fixed point from above.
    let mut x: f64 = tail + 4.0 * n as f64;
    for _ in 0..20 {
        x = tail + 0.5 * n as f64 * (x * ps / p).ln().max(0.0);
    }
    (x / ps).sqrt().min(sum)
}

/// One shell pair's attraction to point charges screened at range `1/omega`:
/// `<a| -sum_C Z_C erfc(omega |r - C|) / |r - C| |b>`, row-major, `a`'s
/// components by `b`'s (`nuclei` as `(Z, C)`). The point charge's potential
/// less that of a Gaussian charge of exponent `omega^2`, which is the short
/// half of the box's nuclear attraction (`linear::box_coulomb`): it vanishes
/// a few `1/omega` from each nucleus, so a sum over images is finite.
///
/// The erf half is the full integral with the product's exponent `p` replaced
/// by `p' = p omega^2 / (p + omega^2)` in the Hermite Coulomb table and an
/// overall factor `sqrt(omega^2 / (p + omega^2))`: writing `erf(w r)/r` as
/// `2/sqrt(pi) int_0^w exp(-t^2 r^2) dt` and substituting
/// `u^2 = t^2 / (p + t^2)` turns it into the Boys function's integral cut at
/// `u = w / sqrt(p + w^2)`. The rest is [`one_electron_where`]'s arithmetic.
///
/// A charge whose screened potential cannot reach a primitive pair's product
/// is skipped for that pair: beyond `reach` of the charge the screened
/// potential is negligible, and beyond `sqrt(36 / p)` of its centre the
/// product is (`exp(-36)`), so a charge further than their sum from the
/// product's centre is left out. `f64::INFINITY` keeps every charge.
///
/// A primitive pair whose exponents are both below `skip_below` is left out
/// (the box's hybrid puts those on the grid); 0 keeps every pair.
pub(crate) fn nuclear_screened_block(a: &Shell, b: &Shell, nuclei: &[(f64, [f64; 3])], omega: f64, reach: f64, skip_below: f64) -> Vec<f64> {
    let pi = std::f64::consts::PI;
    let ca = components(a.l);
    let cb = components(b.l);
    let prs = pairs(a, b, 0);
    let lsum = a.l + b.l;
    let w = lsum + 1;
    let w2 = omega * omega;
    // Per primitive pair, the charge-weighted sum over the charges in its reach
    // of the full table less the erf table, `sum_C Z_C (R(p) - f R(ps))`, or
    // nothing when none is in reach. The Hermite coefficients do not depend
    // on the charge, so the sum over charges goes inside the component loop's
    // `(t, u, v)` sum rather than outside it: in a box a primitive pair has
    // tens to hundreds of nucleus images in reach, and contracting the
    // coefficients against each one's table separately, for every component
    // pair, was most of the box's nuclear stage (measured on eight uncut
    // waters, 85% of its samples against 5% in the tables). Eight waters at
    // cut 0.1: 303 s -> 147 s, the largest element moved 1.5e-12 against
    // elements up to 57. The same terms are summed in a different order, so
    // the block agrees with the old one to rounding, not to the bit.
    let (mut scratch, mut full) = (Vec::new(), Vec::new());
    let rs: Vec<Option<Vec<f64>>> = prs
        .iter()
        .map(|pr| {
            let ps = pr.p * w2 / (pr.p + w2);
            let f = (w2 / (pr.p + w2)).sqrt();
            // How much of a unit charge's attraction the pair can carry, its
            // Hermite coefficients against the table's own size; the charges
            // are taken out to where what is left of it is [`PULL_TAIL`].
            let limit = if reach.is_finite() {
                let most = |h: &Hermite| (0..=h.tmax).map(|t| h.e.iter().skip(t).step_by(h.tmax + 1).fold(0.0f64, |m, x| m.max(x.abs())) * pr.p.powf(0.5 * t as f64)).sum::<f64>();
                let carried = 2.0 * pi / pr.p * pr.coef.abs() * most(&pr.hx) * most(&pr.hy) * most(&pr.hz);
                let tail = (carried / PULL_TAIL).ln().min(36.0);
                if tail <= 0.0 {
                    return None;
                }
                screened_reach_to(pr.p, omega, lsum, reach, tail)
            } else {
                screened_reach(pr.p, omega, lsum, reach)
            };
            // A primitive pair whose own overlap is below exp(-36) has no
            // product to attract (with a finite reach only, so the cluster's
            // check keeps every term).
            let ab2 = (a.centre[0] - b.centre[0]).powi(2) + (a.centre[1] - b.centre[1]).powi(2) + (a.centre[2] - b.centre[2]).powi(2);
            let empty = (reach.is_finite() && pr.alpha * pr.beta / pr.p * ab2 > 36.0) || (pr.alpha < skip_below && pr.beta < skip_below);
            if empty {
                return None;
            }
            let mut acc: Option<Vec<f64>> = None;
            Charges::within(nuclei, pr.centre, limit, |b| {
                hermite_screened_lanes(lsum, pr.p, ps, f, b, &mut scratch, &mut full);
                let sum = acc.get_or_insert_with(|| vec![0.0; full.len()]);
                contract_lanes(&full, &b.z, &[], sum);
            });
            acc
        })
        .collect();
    let mut block = vec![0.0; ca.len() * cb.len()];
    for (ka, ka3) in ca.iter().enumerate() {
        for (kb, kb3) in cb.iter().enumerate() {
            let scale = component_scale(a.l, *ka3) * component_scale(b.l, *kb3);
            let mut vv = 0.0;
            for (pi_, pr) in prs.iter().enumerate() {
                let (i, j, k) = (ka3[0], ka3[1], ka3[2]);
                let (l, m, nn) = (kb3[0], kb3[1], kb3[2]);
                if let Some(r) = &rs[pi_] {
                    let mut sum = 0.0;
                    for tt_ in 0..=(i + l) {
                        let etx = pr.hx.get(i, l, tt_);
                        if etx == 0.0 {
                            continue;
                        }
                        for u in 0..=(j + m) {
                            let ety = pr.hy.get(j, m, u);
                            if ety == 0.0 {
                                continue;
                            }
                            for vv_ in 0..=(k + nn) {
                                sum += etx * ety * pr.hz.get(k, nn, vv_) * r[(tt_ * w + u) * w + vv_];
                            }
                        }
                    }
                    vv -= 2.0 * pi / pr.p * sum * pr.coef;
                }
            }
            block[ka * cb.len() + kb] = vv * scale;
        }
    }
    block
}

/// Overlap, kinetic and nuclear-attraction matrices. `nuclei` are
/// `(charge, position)` in atomic units.
pub fn one_electron(basis: &Basis, nuclei: &[(f64, [f64; 3])]) -> (Matrix, Matrix, Matrix) {
    one_electron_where(basis, nuclei, &|_, _| true)
}

/// As [`one_electron`], for only the shell pairs `(a, b)`, `b <= a`, that
/// `keep` accepts; the rest of each matrix is left zero. A basis grown for a
/// molecule estimates each candidate against the current functions and itself
/// and never against another candidate, and the blocks between candidates
/// were most of the work.
///
/// Shell pairs are spread across threads, and the nuclear attraction's Hermite
/// Coulomb table is built once per primitive pair and nucleus rather than once
/// per component pair as well: it does not depend on the components, and for
/// a d against an f it was being built sixty times over. Each element is the
/// same sum in the same order as before, so the matrices are bit-identical.
pub fn one_electron_where(basis: &Basis, nuclei: &[(f64, [f64; 3])], keep: &(dyn Fn(usize, usize) -> bool + Sync)) -> (Matrix, Matrix, Matrix) {
    let n = basis.size;
    let pi = std::f64::consts::PI;
    let shell_pairs: Vec<(usize, usize)> = (0..basis.shells.len()).flat_map(|a| (0..=a).map(move |b| (a, b))).filter(|&(a, b)| keep(a, b)).collect();
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut out: Vec<(usize, usize, Vec<[f64; 3]>)> = Vec::new();
        for (ia, ib) in idx.map(|i| shell_pairs[i]) {
            let (a, b) = (&basis.shells[ia], &basis.shells[ib]);
            let ca = components(a.l);
            let cb = components(b.l);
            let prs = pairs(a, b, 2);
            let lsum = a.l + b.l;
            let w = lsum + 1;
            // Per primitive pair, per nucleus: the Hermite Coulomb table.
            let rs: Vec<Vec<Vec<f64>>> = prs.iter().map(|pr| {
                nuclei.iter().map(|(_, c)| {
                    let pc = [pr.centre[0] - c[0], pr.centre[1] - c[1], pr.centre[2] - c[2]];
                    hermite_coulomb(lsum, pr.p, pc)
                }).collect()
            }).collect();
            let mut block = vec![[0.0; 3]; ca.len() * cb.len()];
            for (ka, ka3) in ca.iter().enumerate() {
                for (kb, kb3) in cb.iter().enumerate() {
                    let scale = component_scale(a.l, *ka3) * component_scale(b.l, *kb3);
                    let (mut ss, mut tt, mut vv) = (0.0, 0.0, 0.0);
                    for (pi_, pr) in prs.iter().enumerate() {
                        let (i, j, k) = (ka3[0], ka3[1], ka3[2]);
                        let (l, m, nn) = (kb3[0], kb3[1], kb3[2]);
                        let ex = |d: &Hermite, i: usize, j: usize| d.get(i, j, 0);
                        let sx = ex(&pr.hx, i, l);
                        let sy = ex(&pr.hy, j, m);
                        let sz = ex(&pr.hz, k, nn);
                        let norm = (pi / pr.p).powf(1.5);
                        ss += pr.coef * sx * sy * sz * norm;
                        // Kinetic, one dimension at a time:
                        // T_d = b(2l+1) S(i,l) - 2b^2 S(i,l+2) - l(l-1)/2 S(i,l-2).
                        let kin = |h: &Hermite, i: usize, l: usize, beta: f64| {
                            let mut r = beta * (2 * l + 1) as f64 * h.get(i, l, 0) - 2.0 * beta * beta * h.get(i, l + 2, 0);
                            if l >= 2 {
                                r -= 0.5 * (l * (l - 1)) as f64 * h.get(i, l - 2, 0);
                            }
                            r
                        };
                        let beta = pr.beta;
                        let tx = kin(&pr.hx, i, l, beta);
                        let ty = kin(&pr.hy, j, m, beta);
                        let tz = kin(&pr.hz, k, nn, beta);
                        tt += pr.coef * (tx * sy * sz + sx * ty * sz + sx * sy * tz) * norm;
                        // Nuclear attraction.
                        for (ci, (zc, _)) in nuclei.iter().enumerate() {
                            let r = &rs[pi_][ci];
                            let mut sum = 0.0;
                            for tt_ in 0..=(i + l) {
                                let etx = pr.hx.get(i, l, tt_);
                                if etx == 0.0 {
                                    continue;
                                }
                                for u in 0..=(j + m) {
                                    let ety = pr.hy.get(j, m, u);
                                    if ety == 0.0 {
                                        continue;
                                    }
                                    for vv_ in 0..=(k + nn) {
                                        sum += etx * ety * pr.hz.get(k, nn, vv_) * r[(tt_ * w + u) * w + vv_];
                                    }
                                }
                            }
                            vv -= zc * 2.0 * pi / pr.p * sum * pr.coef;
                        }
                    }
                    block[ka * cb.len() + kb] = [ss * scale, tt * scale, vv * scale];
                }
            }
            out.push((ia, ib, block));
        }
        out
    };
    let mut s = Matrix::zeros(n);
    let mut t = Matrix::zeros(n);
    let mut v = Matrix::zeros(n);
    for part in super::scf::parallel_interleaved(shell_pairs.len(), &job) {
        for (ia, ib, block) in part {
            let nb = basis.shells[ib].size();
            for ka in 0..basis.shells[ia].size() {
                for kb in 0..nb {
                    let (row, col) = (basis.offsets[ia] + ka, basis.offsets[ib] + kb);
                    let [x, y, z] = block[ka * nb + kb];
                    for (m_, val) in [(&mut s, x), (&mut t, y), (&mut v, z)] {
                        m_.set(row, col, val);
                        m_.set(col, row, val);
                    }
                }
            }
        }
    }
    (s, t, v)
}

/// The dipole matrices about `origin`: `<a| (x - C_x) |b>`, then y, then z, over
/// the basis. With overlap, kinetic and nuclear attraction these are the one-
/// electron integrals of a uniform electric field, which is what lets the
/// engine ask a molecule how it answers one (its polarisability, by finite
/// field). In McMurchie-Davidson form the one-dimensional moment is
/// `(E_1 + (P - C) E_0) sqrt(pi / p)`: the product's Hermite expansion has
/// its first term at the product's centre `P` and its second integrates to one.
pub fn dipole(basis: &Basis, origin: [f64; 3]) -> [Matrix; 3] {
    let n = basis.size;
    let pi = std::f64::consts::PI;
    let mut out = [Matrix::zeros(n), Matrix::zeros(n), Matrix::zeros(n)];
    for ia in 0..basis.shells.len() {
        for ib in 0..=ia {
            let (a, b) = (&basis.shells[ia], &basis.shells[ib]);
            let (ca, cb) = (components(a.l), components(b.l));
            let prs = pairs(a, b, 0);
            for (ka, ka3) in ca.iter().enumerate() {
                for (kb, kb3) in cb.iter().enumerate() {
                    let scale = component_scale(a.l, *ka3) * component_scale(b.l, *kb3);
                    let mut m = [0.0f64; 3];
                    for pr in &prs {
                        let (i, j, k) = (ka3[0], ka3[1], ka3[2]);
                        let (l, mm, nn) = (kb3[0], kb3[1], kb3[2]);
                        let s0 = [pr.hx.get(i, l, 0), pr.hy.get(j, mm, 0), pr.hz.get(k, nn, 0)];
                        let s1 = [pr.hx.get(i, l, 1), pr.hy.get(j, mm, 1), pr.hz.get(k, nn, 1)];
                        let norm = (pi / pr.p).powf(1.5);
                        for d in 0..3 {
                            let moment = s1[d] + (pr.centre[d] - origin[d]) * s0[d];
                            let others: f64 = (0..3).filter(|&e| e != d).map(|e| s0[e]).product();
                            m[d] += pr.coef * moment * others * norm;
                        }
                    }
                    let (row, col) = (basis.offsets[ia] + ka, basis.offsets[ib] + kb);
                    for d in 0..3 {
                        out[d].set(row, col, m[d] * scale);
                        out[d].set(col, row, m[d] * scale);
                    }
                }
            }
        }
    }
    out
}

/// The electron-repulsion block `(ab|cd)` for four shells, in chemists'
/// notation, flat over `[ka][kb][kc][kd]` components.
pub fn eri_block(a: &Shell, b: &Shell, c: &Shell, d: &Shell) -> Vec<f64> {
    eri_from_pairs(&pairs(a, b, 0), &pairs(c, d, 0), [a.l, b.l, c.l, d.l])
}

/// As [`eri_block`], from primitive pairs already built — so that one bra pair
/// against many kets builds its Hermite tables once, not once per ket.
pub(crate) fn eri_from_pairs(bra: &[Pair], ket: &[Pair], ls: [usize; 4]) -> Vec<f64> {
    let pi = std::f64::consts::PI;
    let (ca, cb, cc, cd) = (components(ls[0]), components(ls[1]), components(ls[2]), components(ls[3]));
    let ltot = ls[0] + ls[1] + ls[2] + ls[3];
    let w = ltot + 1;
    let mut out = vec![0.0; ca.len() * cb.len() * cc.len() * cd.len()];
    let mut scratch = Vec::new();
    let mut r = Vec::new();
    for p in bra {
        for q in ket {
            let alpha = p.p * q.p / (p.p + q.p);
            let pq = [p.centre[0] - q.centre[0], p.centre[1] - q.centre[1], p.centre[2] - q.centre[2]];
            hermite_coulomb_into(ltot, alpha, pq, &mut scratch, &mut r);
            let pre = 2.0 * pi.powf(2.5) / (p.p * q.p * (p.p + q.p).sqrt()) * p.coef * q.coef;
            let mut o = 0;
            for x in &ca {
                for y in &cb {
                    for z in &cc {
                        for wv in &cd {
                            let mut sum = 0.0;
                            for t in 0..=(x[0] + y[0]) {
                                let e1 = p.hx.get(x[0], y[0], t);
                                if e1 == 0.0 {
                                    continue;
                                }
                                for u in 0..=(x[1] + y[1]) {
                                    let e2 = e1 * p.hy.get(x[1], y[1], u);
                                    if e2 == 0.0 {
                                        continue;
                                    }
                                    for v in 0..=(x[2] + y[2]) {
                                        let e3 = e2 * p.hz.get(x[2], y[2], v);
                                        if e3 == 0.0 {
                                            continue;
                                        }
                                        for tau in 0..=(z[0] + wv[0]) {
                                            let f1 = q.hx.get(z[0], wv[0], tau);
                                            if f1 == 0.0 {
                                                continue;
                                            }
                                            for nu in 0..=(z[1] + wv[1]) {
                                                let f2 = f1 * q.hy.get(z[1], wv[1], nu);
                                                if f2 == 0.0 {
                                                    continue;
                                                }
                                                for phi in 0..=(z[2] + wv[2]) {
                                                    let f3 = f2 * q.hz.get(z[2], wv[2], phi);
                                                    if f3 == 0.0 {
                                                        continue;
                                                    }
                                                    let sign = if (tau + nu + phi) % 2 == 0 { 1.0 } else { -1.0 };
                                                    sum += e3 * sign * f3 * r[((t + tau) * w + (u + nu)) * w + (v + phi)];
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                            out[o] += pre * sum;
                            o += 1;
                        }
                    }
                }
            }
        }
    }
    let mut o = 0;
    for x in &ca {
        for y in &cb {
            for z in &cc {
                for wv in &cd {
                    out[o] *= component_scale(ls[0], *x) * component_scale(ls[1], *y) * component_scale(ls[2], *z) * component_scale(ls[3], *wv);
                    o += 1;
                }
            }
        }
    }
    out
}


/// The Hermite sum of one electron-repulsion integral over *unnormalised*
/// Cartesian components `x y | z w`, for one primitive quartet, given the
/// Hermite Coulomb table `r` of width `w`.
#[allow(clippy::too_many_arguments)]
#[inline]
fn eri_raw(p: &Pair, q: &Pair, x: [usize; 3], y: [usize; 3], z: [usize; 3], wv: [usize; 3], r: &[f64], w: usize) -> f64 {
    let mut sum = 0.0;
    for t in 0..=(x[0] + y[0]) {
        let e1 = p.hx.get(x[0], y[0], t);
        if e1 == 0.0 {
            continue;
        }
        for u in 0..=(x[1] + y[1]) {
            let e2 = e1 * p.hy.get(x[1], y[1], u);
            if e2 == 0.0 {
                continue;
            }
            for v in 0..=(x[2] + y[2]) {
                let e3 = e2 * p.hz.get(x[2], y[2], v);
                if e3 == 0.0 {
                    continue;
                }
                for tau in 0..=(z[0] + wv[0]) {
                    let f1 = q.hx.get(z[0], wv[0], tau);
                    if f1 == 0.0 {
                        continue;
                    }
                    for nu in 0..=(z[1] + wv[1]) {
                        let f2 = f1 * q.hy.get(z[1], wv[1], nu);
                        if f2 == 0.0 {
                            continue;
                        }
                        for phi in 0..=(z[2] + wv[2]) {
                            let f3 = f2 * q.hz.get(z[2], wv[2], phi);
                            if f3 == 0.0 {
                                continue;
                            }
                            let sign = if (tau + nu + phi) % 2 == 0 { 1.0 } else { -1.0 };
                            sum += e3 * sign * f3 * r[((t + tau) * w + (u + nu)) * w + (v + phi)];
                        }
                    }
                }
            }
        }
    }
    sum
}

/// `d/dA (ab|cd)` along x, y and z, `A` the centre of `a`: three blocks laid
/// out as [`eri_block`]'s.
///
/// Moving a Gaussian's centre is shifting its power:
/// `d/dA_x [x^i exp(-a x^2)] = 2a x^(i+1) exp(..) - i x^(i-1) exp(..)`
/// (with `x` measured from `A`), so the derivative is two integrals one
/// angular momentum either side, with the same normalisation as the original.
pub fn eri_derivative(a: &Shell, b: &Shell, c: &Shell, d: &Shell) -> [Vec<f64>; 3] {
    let pi = std::f64::consts::PI;
    let (ca, cb, cc, cd) = (components(a.l), components(b.l), components(c.l), components(d.l));
    let bra = pairs_ext(a, b, 1, 0);
    let ket = pairs(c, d, 0);
    let ltot = a.l + 1 + b.l + c.l + d.l;
    let w = ltot + 1;
    let size = ca.len() * cb.len() * cc.len() * cd.len();
    let mut out = [vec![0.0; size], vec![0.0; size], vec![0.0; size]];
    let mut scratch = Vec::new();
    let mut r = Vec::new();
    for p in &bra {
        for q in &ket {
            let alpha = p.p * q.p / (p.p + q.p);
            let pq = [p.centre[0] - q.centre[0], p.centre[1] - q.centre[1], p.centre[2] - q.centre[2]];
            hermite_coulomb_into(ltot, alpha, pq, &mut scratch, &mut r);
            let pre = 2.0 * pi.powf(2.5) / (p.p * q.p * (p.p + q.p).sqrt()) * p.coef * q.coef;
            let mut o = 0;
            for x in &ca {
                for y in &cb {
                    for z in &cc {
                        for wv in &cd {
                            for dir in 0..3 {
                                let mut up = *x;
                                up[dir] += 1;
                                let mut val = 2.0 * p.alpha * eri_raw(p, q, up, *y, *z, *wv, &r, w);
                                if x[dir] > 0 {
                                    let mut down = *x;
                                    down[dir] -= 1;
                                    val -= x[dir] as f64 * eri_raw(p, q, down, *y, *z, *wv, &r, w);
                                }
                                out[dir][o] += pre * val;
                            }
                            o += 1;
                        }
                    }
                }
            }
        }
    }
    let mut o = 0;
    for x in &ca {
        for y in &cb {
            for z in &cc {
                for wv in &cd {
                    let sc = component_scale(a.l, *x) * component_scale(b.l, *y) * component_scale(c.l, *z) * component_scale(d.l, *wv);
                    for dir in 0..3 {
                        out[dir][o] *= sc;
                    }
                    o += 1;
                }
            }
        }
    }
    out
}

/// Hermite potential of one auxiliary component at every bra Hermite index:
/// `g[t,u,v] = sum_(tau nu phi) (-1)^(tau+nu+phi) f_(tau nu phi) R_(t+tau, u+nu, v+phi)`
/// for `t + u + v <= lab`, laid out `(t * (lab+1) + u) * (lab+1) + v`. `f` is
/// the component's own Hermite expansion, `z` its powers, and `scale` is
/// folded in as a weight so that several components can be summed into one.
#[inline]
fn add_hermite_potential(q: &Pair, z: [usize; 3], scale: f64, r: &[f64], w: usize, lab: usize, g: &mut [f64]) {
    let h = lab + 1;
    for tau in 0..=z[0] {
        let f1 = q.hx.get(z[0], 0, tau);
        if f1 == 0.0 {
            continue;
        }
        for nu in 0..=z[1] {
            let f2 = f1 * q.hy.get(z[1], 0, nu);
            if f2 == 0.0 {
                continue;
            }
            for phi in 0..=z[2] {
                let f3 = f2 * q.hz.get(z[2], 0, phi);
                if f3 == 0.0 {
                    continue;
                }
                let sign = if (tau + nu + phi) % 2 == 0 { scale } else { -scale };
                let c = sign * f3;
                for t in 0..=lab {
                    for u in 0..=(lab - t) {
                        let row = ((t + tau) * w + (u + nu)) * w + phi;
                        let base = (t * h + u) * h;
                        for v in 0..=(lab - t - u) {
                            g[base + v] += c * r[row + v];
                        }
                    }
                }
            }
        }
    }
}

/// `sum_tuv E^x_t E^y_u E^z_v g[t,u,v]` for bra powers `x` on the first
/// centre and `y` on the second: the bra's half of a Hermite contraction.
#[inline]
fn bra_contract(p: &Pair, x: [usize; 3], y: [usize; 3], g: &[f64], lab: usize) -> f64 {
    let h = lab + 1;
    let mut sum = 0.0;
    for t in 0..=(x[0] + y[0]) {
        let e1 = p.hx.get(x[0], y[0], t);
        if e1 == 0.0 {
            continue;
        }
        for u in 0..=(x[1] + y[1]) {
            let e2 = e1 * p.hy.get(x[1], y[1], u);
            if e2 == 0.0 {
                continue;
            }
            let base = (t * h + u) * h;
            let mut s3 = 0.0;
            for v in 0..=(x[2] + y[2]) {
                s3 += p.hz.get(x[2], y[2], v) * g[base + v];
            }
            sum += e2 * s3;
        }
    }
    sum
}

/// Three-centre integrals `(ab|P)` of a bra pair against an auxiliary shell
/// (paired with the unit function), laid out as [`eri_block`]'s
/// `[ka][kb][kp]` — the same numbers as `eri_from_pairs` with
/// `ls = [la, lb, lp, 0]`.
///
/// Organised so the auxiliary side is summed once per primitive quartet: each
/// auxiliary component becomes a Hermite *potential* over the bra's Hermite
/// indices, which every bra component then reads. Done the other way round —
/// the full six-deep sum per pair of components — the same work was repeated
/// for every bra component, and was most of the time it took to set up a
/// fitted Coulomb matrix and nearly all of its gradient.
pub(crate) fn eri_three(bra: &[Pair], ket: &[Pair], la: usize, lb: usize, lp: usize) -> Vec<f64> {
    let mut scratch = ThreeScratch::new();
    let mut out = Vec::new();
    eri_three_into(bra, ket, la, lb, lp, &mut scratch, &mut out);
    out
}

/// Working space for [`eri_three_into`], kept by one thread across calls.
///
/// Every call used to allocate seven small vectors, and a solve makes around
/// ten million calls. Spread across threads that is slower than one thread on
/// Windows, where the threads queue on the allocator: measured, an
/// allocation-heavy job ran 0.5x on twelve threads against 10.0x for the same
/// job's arithmetic, and the three-centre integrals of water's round-9 basis
/// ran on about 1.4 cores.
pub(crate) struct ThreeScratch {
    scratch: Vec<f64>,
    r: Vec<f64>,
    g: Vec<f64>,
    /// `components(l)` for every `l` up to the highest asked for so far.
    comps: Vec<Vec<[usize; 3]>>,
    /// Per-component scale factors, auxiliary and bra.
    ps: Vec<f64>,
    ab: Vec<f64>,
}

impl ThreeScratch {
    pub(crate) fn new() -> ThreeScratch {
        ThreeScratch { scratch: Vec::new(), r: Vec::new(), g: Vec::new(), comps: Vec::new(), ps: Vec::new(), ab: Vec::new() }
    }

    fn reach(&mut self, l: usize) {
        while self.comps.len() <= l {
            let next = self.comps.len();
            self.comps.push(components(next));
        }
    }
}

/// [`eri_three`] into `out`, using `s` for its working space. The same sums in
/// the same order, so the values are bit-identical.
pub(crate) fn eri_three_into(bra: &[Pair], ket: &[Pair], la: usize, lb: usize, lp: usize, s: &mut ThreeScratch, out: &mut Vec<f64>) {
    let pi = std::f64::consts::PI;
    s.reach(la.max(lb).max(lp));
    let ThreeScratch { scratch, r, g, comps, .. } = s;
    let (ca, cb, cp) = (&comps[la], &comps[lb], &comps[lp]);
    let lab = la + lb;
    let ltot = lab + lp;
    let w = ltot + 1;
    let h = lab + 1;
    let (na, nb, np) = (ca.len(), cb.len(), cp.len());
    out.clear();
    out.resize(na * nb * np, 0.0);
    g.clear();
    g.resize(h * h * h, 0.0);
    for p in bra {
        for q in ket {
            let alpha = p.p * q.p / (p.p + q.p);
            let pq = [p.centre[0] - q.centre[0], p.centre[1] - q.centre[1], p.centre[2] - q.centre[2]];
            hermite_coulomb_into(ltot, alpha, pq, scratch, r);
            let pre = 2.0 * pi.powf(2.5) / (p.p * q.p * (p.p + q.p).sqrt()) * p.coef * q.coef;
            for (kk, z) in cp.iter().enumerate() {
                g.iter_mut().for_each(|x| *x = 0.0);
                add_hermite_potential(q, *z, 1.0, r, w, lab, g);
                for (ia, x) in ca.iter().enumerate() {
                    for (ib, y) in cb.iter().enumerate() {
                        out[(ia * nb + ib) * np + kk] += pre * bra_contract(p, *x, *y, g, lab);
                    }
                }
            }
        }
    }
    for (ia, x) in ca.iter().enumerate() {
        for (ib, y) in cb.iter().enumerate() {
            for (kk, z) in cp.iter().enumerate() {
                out[(ia * nb + ib) * np + kk] *= component_scale(la, *x) * component_scale(lb, *y) * component_scale(lp, *z);
            }
        }
    }
}

/// The derivatives, with respect to the two bra centres, of
/// `sum_(mu nu k) D_(mu nu) c_k (mu nu|k)` for one bra shell pair and one
/// auxiliary shell: `d` is the density over the pair's components
/// (`[ka][kb]`) and `c` the fitted coefficients over the auxiliary shell's.
///
/// `bra` must be built with Hermite tables one higher on both centres
/// (`pairs_ext(a, b, 1, 1)`). The fitted coefficients are summed into one
/// Hermite potential before anything touches the bra, so the auxiliary side
/// costs one pass per primitive quartet whatever its angular momentum.
pub(crate) fn eri_three_gradient(bra: &[Pair], ket: &[Pair], la: usize, lb: usize, lp: usize, d: &[f64], c: &[f64]) -> ([f64; 3], [f64; 3]) {
    eri_three_gradient_with(bra, ket, la, lb, lp, d, c, &mut ThreeScratch::new())
}

/// [`eri_three_gradient`] using `s` for its working space (see
/// [`ThreeScratch`]). The same sums in the same order.
#[allow(clippy::too_many_arguments)]
pub(crate) fn eri_three_gradient_with(bra: &[Pair], ket: &[Pair], la: usize, lb: usize, lp: usize, d: &[f64], c: &[f64], s: &mut ThreeScratch) -> ([f64; 3], [f64; 3]) {
    let pi = std::f64::consts::PI;
    s.reach(la.max(lb).max(lp));
    let ThreeScratch { scratch, r, g, comps, ps: pscale, ab: abscale } = s;
    let (ca, cb, cp) = (&comps[la], &comps[lb], &comps[lp]);
    let lab = la + lb + 1;
    let ltot = lab + lp;
    let w = ltot + 1;
    let h = lab + 1;
    let nb = cb.len();
    let mut ga = [0.0; 3];
    let mut gb = [0.0; 3];
    g.clear();
    g.resize(h * h * h, 0.0);
    pscale.clear();
    pscale.extend(cp.iter().map(|z| component_scale(lp, *z)));
    abscale.clear();
    abscale.extend(ca.iter().flat_map(|x| cb.iter().map(move |y| component_scale(la, *x) * component_scale(lb, *y))));
    for p in bra {
        for q in ket {
            let alpha = p.p * q.p / (p.p + q.p);
            let pq = [p.centre[0] - q.centre[0], p.centre[1] - q.centre[1], p.centre[2] - q.centre[2]];
            hermite_coulomb_into(ltot, alpha, pq, scratch, r);
            let pre = 2.0 * pi.powf(2.5) / (p.p * q.p * (p.p + q.p).sqrt()) * p.coef * q.coef;
            g.iter_mut().for_each(|x| *x = 0.0);
            for (kk, z) in cp.iter().enumerate() {
                if c[kk] != 0.0 {
                    add_hermite_potential(q, *z, c[kk] * pscale[kk], r, w, lab, g);
                }
            }
            for (ia, x) in ca.iter().enumerate() {
                for (ib, y) in cb.iter().enumerate() {
                    let dm = d[ia * nb + ib];
                    if dm == 0.0 {
                        continue;
                    }
                    let wt = pre * dm * abscale[ia * nb + ib];
                    for dir in 0..3 {
                        let mut up = *x;
                        up[dir] += 1;
                        let mut va = 2.0 * p.alpha * bra_contract(p, up, *y, g, lab);
                        if x[dir] > 0 {
                            let mut down = *x;
                            down[dir] -= 1;
                            va -= x[dir] as f64 * bra_contract(p, down, *y, g, lab);
                        }
                        let mut up = *y;
                        up[dir] += 1;
                        let mut vb = 2.0 * p.beta * bra_contract(p, *x, up, g, lab);
                        if y[dir] > 0 {
                            let mut down = *y;
                            down[dir] -= 1;
                            vb -= y[dir] as f64 * bra_contract(p, *x, down, g, lab);
                        }
                        ga[dir] += wt * va;
                        gb[dir] += wt * vb;
                    }
                }
            }
        }
    }
    (ga, gb)
}

/// `sum_k c_k (ab|k)` over one auxiliary shell's components: the potential of
/// a fitted density between two functions, laid out `[ka][kb]`. The fitted
/// coefficients are summed into one Hermite potential first, as in
/// [`eri_three_gradient`], so the auxiliary side costs one pass per primitive
/// quartet.
pub(crate) fn eri_three_contracted(bra: &[Pair], ket: &[Pair], la: usize, lb: usize, lp: usize, c: &[f64]) -> Vec<f64> {
    let mut scratch = ThreeScratch::new();
    let mut out = Vec::new();
    eri_three_contracted_into(bra, ket, la, lb, lp, c, &mut scratch, &mut out);
    out
}

/// [`eri_three_contracted`] into `out`, using `s` for its working space (see
/// [`ThreeScratch`]). The same sums in the same order.
#[allow(clippy::too_many_arguments)]
pub(crate) fn eri_three_contracted_into(bra: &[Pair], ket: &[Pair], la: usize, lb: usize, lp: usize, c: &[f64], s: &mut ThreeScratch, out: &mut Vec<f64>) {
    let pi = std::f64::consts::PI;
    s.reach(la.max(lb).max(lp));
    let ThreeScratch { scratch, r, g, comps, ps: pscale, .. } = s;
    let (ca, cb, cp) = (&comps[la], &comps[lb], &comps[lp]);
    let lab = la + lb;
    let ltot = lab + lp;
    let w = ltot + 1;
    let h = lab + 1;
    let nb = cb.len();
    out.clear();
    out.resize(ca.len() * nb, 0.0);
    g.clear();
    g.resize(h * h * h, 0.0);
    pscale.clear();
    pscale.extend(cp.iter().map(|z| component_scale(lp, *z)));
    for p in bra {
        for q in ket {
            let alpha = p.p * q.p / (p.p + q.p);
            let pq = [p.centre[0] - q.centre[0], p.centre[1] - q.centre[1], p.centre[2] - q.centre[2]];
            hermite_coulomb_into(ltot, alpha, pq, scratch, r);
            let pre = 2.0 * pi.powf(2.5) / (p.p * q.p * (p.p + q.p).sqrt()) * p.coef * q.coef;
            g.iter_mut().for_each(|x| *x = 0.0);
            for (kk, z) in cp.iter().enumerate() {
                if c[kk] != 0.0 {
                    add_hermite_potential(q, *z, c[kk] * pscale[kk], r, w, lab, g);
                }
            }
            for (ia, x) in ca.iter().enumerate() {
                for (ib, y) in cb.iter().enumerate() {
                    out[ia * nb + ib] += pre * bra_contract(p, *x, *y, g, lab);
                }
            }
        }
    }
    for (ia, x) in ca.iter().enumerate() {
        for (ib, y) in cb.iter().enumerate() {
            out[ia * nb + ib] *= component_scale(la, *x) * component_scale(lb, *y);
        }
    }
}

/// [`eri_three_contracted`] for three shells.
pub fn eri_three_contracted_block(a: &Shell, b: &Shell, aux: &Shell, c: &[f64]) -> Vec<f64> {
    eri_three_contracted(&pairs(a, b, 0), &pairs(aux, &Shell::unit(), 0), a.l, b.l, aux.l, c)
}

/// [`eri_three`] for three shells: `(ab|P)`.
pub fn eri_three_block(a: &Shell, b: &Shell, aux: &Shell) -> Vec<f64> {
    eri_three(&pairs(a, b, 0), &pairs(aux, &Shell::unit(), 0), a.l, b.l, aux.l)
}

/// [`eri_three_gradient`] for three shells.
pub fn eri_three_gradient_block(a: &Shell, b: &Shell, aux: &Shell, d: &[f64], c: &[f64]) -> ([f64; 3], [f64; 3]) {
    eri_three_gradient(&pairs_ext(a, b, 1, 1), &pairs(aux, &Shell::unit(), 0), a.l, b.l, aux.l, d, c)
}

/// One ordered shell pair's share of the one-electron gradient, for callers
/// that place `b` and the charges themselves (a periodic image,
/// `linear::box_coulomb`): the derivative with respect to `a`'s centre of
/// `2 sum (D (T + V) - W S)` over the pair's components, and each charge's own
/// pull (Hellmann-Feynman), added to `pull`, `d` and `w` being the pair's blocks (`a`'s
/// components by `b`'s). The attraction is screened at `omega`
/// (`erfc(omega r) / r`, as [`nuclear_screened_block`]) when it is `Some`,
/// and the overlap and kinetic terms are left out when `with_overlap_kinetic`
/// is false. [`one_electron_gradient`]'s arithmetic, pair by pair.
/// With `omega`, a charge out of a primitive pair's reach is skipped for it
/// as [`nuclear_screened_block`] skips it (`reach`, `f64::INFINITY` for none).
#[allow(clippy::too_many_arguments)]
/// Primitive pairs with both exponents below `skip_below` are left out of the
/// attraction, as [`nuclear_screened_block`] leaves them out.
pub(crate) fn one_electron_pair_gradient(a: &Shell, b: &Shell, nuclei: &[(f64, [f64; 3])], omega: Option<f64>, reach: f64, skip_below: f64, d: &[f64], w: &[f64], with_overlap_kinetic: bool, pull: &mut [[f64; 3]]) -> [f64; 3] {
    let pi = std::f64::consts::PI;
    let ca = components(a.l);
    let cb = components(b.l);
    let prs = pairs_ext(a, b, 1, 2);
    let lsum = a.l + 1 + b.l;
    let mut bra = [0.0; 3];
    let (mut scratch, mut full): (Vec<Lane>, Vec<Lane>) = (Vec::new(), Vec::new());
    let (mut one_scratch, mut one, mut dherm) = (Vec::new(), Vec::new(), Vec::new());
    let ab2 = (a.centre[0] - b.centre[0]).powi(2) + (a.centre[1] - b.centre[1]).powi(2) + (a.centre[2] - b.centre[2]).powi(2);
    for pr in &prs {
        // A primitive pair whose own overlap is below exp(-36) contributes
        // nothing to the overlap, the kinetic energy or the attraction, as in
        // `nuclear_screened_block` (with a finite reach only, so the cluster's
        // gradient keeps every term).
        if omega.is_some() && reach.is_finite() && pr.alpha * pr.beta / pr.p * ab2 > 36.0 {
            continue;
        }
        let norm = (pi / pr.p).powf(1.5);
        let wd = lsum + 2;
        // The density-weighted Hermite coefficients, sum over components of
        // D_mn c sc E^x_t E^y_u E^z_v: all that a nucleus's own pull needs of
        // the functions.
        let left_out = omega.is_some() && pr.alpha < skip_below && pr.beta < skip_below;
        dherm.clear();
        dherm.resize(wd * wd * wd, 0.0);
        for (ka, x) in ca.iter().enumerate() {
            for (kb, y) in cb.iter().enumerate() {
                let dmn = d[ka * cb.len() + kb];
                if dmn == 0.0 || left_out {
                    continue;
                }
                let f = dmn * pr.coef * component_scale(a.l, *x) * component_scale(b.l, *y);
                for t in 0..=(x[0] + y[0]) {
                    let ex = pr.hx.get(x[0], y[0], t);
                    if ex == 0.0 {
                        continue;
                    }
                    for u in 0..=(x[1] + y[1]) {
                        let ey = pr.hy.get(x[1], y[1], u);
                        if ey == 0.0 {
                            continue;
                        }
                        for v in 0..=(x[2] + y[2]) {
                            dherm[(t * wd + u) * wd + v] += f * ex * ey * pr.hz.get(x[2], y[2], v);
                        }
                    }
                }
            }
        }
        // Its entries that are not zero, each with where its three neighbours
        // up are in a nucleus's table.
        let up: Vec<(f64, [usize; 3])> = dherm.iter().enumerate().filter(|(_, x)| **x != 0.0).map(|(i, x)| (*x, [i + wd * wd, i + wd, i + 1])).collect();
        // The nuclei in this primitive pair's reach only, a block at a time.
        // Each table gives its nuclei's own pulls at once and is then added,
        // by charge, to the sum that is all the basis functions' pull needs
        // (as in `nuclear_screened_block`), so the component loop below runs
        // once per primitive pair and not once per nucleus in reach (hundreds
        // of images in a box).
        let scale = 2.0 * pi / pr.p;
        // How much of a unit charge's pull the pair can carry: its Hermite
        // coefficients against the table's own size, `sqrt(p)` an order. The
        // charges are taken out to where what is left of it is [`PULL_TAIL`],
        // so a pair the density hardly holds meets few or none.
        let carried: f64 = scale * dherm.iter().enumerate().filter(|(_, x)| **x != 0.0).map(|(i, x)| x.abs() * pr.p.powf(0.5 * (i / (wd * wd) + i / wd % wd + i % wd + 1) as f64)).sum::<f64>();
        let limit = match omega {
            Some(om) if reach.is_finite() => {
                let tail = (carried / PULL_TAIL).ln().min(36.0);
                if tail > 0.0 { screened_reach_to(pr.p, om, lsum + 1, reach, tail) } else { -1.0 }
            }
            Some(om) => screened_reach(pr.p, om, lsum + 1, reach),
            None => f64::INFINITY,
        };
        let mut tsum: Option<Vec<f64>> = None;
        if !left_out && limit > 0.0 {
            Charges::within(nuclei, pr.centre, limit, |b| {
                match omega {
                    None => {
                        full.clear();
                        full.resize(wd * wd * wd, [0.0; LANES]);
                        for q in 0..b.n {
                            hermite_coulomb_into(lsum + 1, pr.p, [b.pc[0][q], b.pc[1][q], b.pc[2][q]], &mut one_scratch, &mut one);
                            for (to, x) in full.iter_mut().zip(&one) {
                                to[q] = *x;
                            }
                        }
                    }
                    Some(om) => {
                        let w2 = om * om;
                        hermite_screened_lanes(lsum + 1, pr.p, pr.p * w2 / (pr.p + w2), (w2 / (pr.p + w2)).sqrt(), b, &mut scratch, &mut full);
                    }
                }
                let sum = tsum.get_or_insert_with(|| vec![0.0; full.len()]);
                let own = contract_lanes(&full, &b.z, &up, sum);
                for q in 0..b.n {
                    for dir in 0..3 {
                        pull[b.which[q]][dir] += b.z[q] * scale * own[dir][q];
                    }
                }
            });
        }
        for (ka, x) in ca.iter().enumerate() {
            for (kb, y) in cb.iter().enumerate() {
                let (dmn, wmn) = (d[ka * cb.len() + kb], w[ka * cb.len() + kb]);
                if dmn == 0.0 && wmn == 0.0 {
                    continue;
                }
                let sc = component_scale(a.l, *x) * component_scale(b.l, *y);
                let s1 = |h: &Hermite, i: usize, j: usize| h.get(i, j, 0);
                let kin = |h: &Hermite, i: usize, l: usize| {
                    let beta = pr.beta;
                    let mut r = beta * (2 * l + 1) as f64 * h.get(i, l, 0) - 2.0 * beta * beta * h.get(i, l + 2, 0);
                    if l >= 2 {
                        r -= 0.5 * (l * (l - 1)) as f64 * h.get(i, l - 2, 0);
                    }
                    r
                };
                let st = |c: [usize; 3]| {
                    let (sx, sy, sz) = (s1(&pr.hx, c[0], y[0]), s1(&pr.hy, c[1], y[1]), s1(&pr.hz, c[2], y[2]));
                    let (tx, ty, tz) = (kin(&pr.hx, c[0], y[0]), kin(&pr.hy, c[1], y[1]), kin(&pr.hz, c[2], y[2]));
                    (sx * sy * sz * norm, (tx * sy * sz + sx * ty * sz + sx * sy * tz) * norm)
                };
                let vn = |c: [usize; 3], r: &[f64]| {
                    let mut sum = 0.0;
                    for t in 0..=(c[0] + y[0]) {
                        let ex = pr.hx.get(c[0], y[0], t);
                        if ex == 0.0 {
                            continue;
                        }
                        for u in 0..=(c[1] + y[1]) {
                            let ey = pr.hy.get(c[1], y[1], u);
                            if ey == 0.0 {
                                continue;
                            }
                            for v in 0..=(c[2] + y[2]) {
                                sum += ex * ey * pr.hz.get(c[2], y[2], v) * r[(t * wd + u) * wd + v];
                            }
                        }
                    }
                    sum
                };
                for dir in 0..3 {
                    let mut up = *x;
                    up[dir] += 1;
                    let (mut ds, mut dt) = if with_overlap_kinetic { st(up) } else { (0.0, 0.0) };
                    ds *= 2.0 * pr.alpha;
                    dt *= 2.0 * pr.alpha;
                    let mut dv = 0.0;
                    if let Some(t) = &tsum {
                        dv -= 2.0 * pi / pr.p * 2.0 * pr.alpha * vn(up, t);
                    }
                    if x[dir] > 0 {
                        let mut down = *x;
                        down[dir] -= 1;
                        if with_overlap_kinetic {
                            let (s0, t0) = st(down);
                            ds -= x[dir] as f64 * s0;
                            dt -= x[dir] as f64 * t0;
                        }
                        if let Some(t) = &tsum {
                            dv += 2.0 * pi / pr.p * x[dir] as f64 * vn(down, t);
                        }
                    }
                    bra[dir] += 2.0 * pr.coef * sc * (dmn * (dt + dv) - wmn * ds);
                }
            }
        }
    }
    bra
}

/// Gradient contributions of the one-electron energy, given the total density
/// `d` and energy-weighted density `w`: for each nucleus,
/// `sum D dH/dR - sum W dS/dR`, where `H` is kinetic plus nuclear attraction
/// and the derivative includes both the moving basis functions and the
/// nucleus's own pull (Hellmann-Feynman). `owner[s]` is the nucleus shell `s`
/// sits on.
pub fn one_electron_gradient(basis: &Basis, nuclei: &[(f64, [f64; 3])], owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
    let pi = std::f64::consts::PI;
    let n = basis.size;
    let mut g = vec![[0.0; 3]; nuclei.len()];
    for (ia, a) in basis.shells.iter().enumerate() {
        for (ib, b) in basis.shells.iter().enumerate() {
            let ca = components(a.l);
            let cb = components(b.l);
            let prs = pairs_ext(a, b, 1, 2);
            let lsum = a.l + 1 + b.l;
            for (ka, x) in ca.iter().enumerate() {
                for (kb, y) in cb.iter().enumerate() {
                    let (mu, nu) = (basis.offsets[ia] + ka, basis.offsets[ib] + kb);
                    let (dmn, wmn) = (d.a[mu * n + nu], w.a[mu * n + nu]);
                    let sc = component_scale(a.l, *x) * component_scale(b.l, *y);
                    for pr in &prs {
                        let norm = (pi / pr.p).powf(1.5);
                        let s1 = |h: &Hermite, i: usize, j: usize| h.get(i, j, 0);
                        let kin = |h: &Hermite, i: usize, l: usize| {
                            let beta = pr.beta;
                            let mut r = beta * (2 * l + 1) as f64 * h.get(i, l, 0) - 2.0 * beta * beta * h.get(i, l + 2, 0);
                            if l >= 2 {
                                r -= 0.5 * (l * (l - 1)) as f64 * h.get(i, l - 2, 0);
                            }
                            r
                        };
                        // Raw overlap and kinetic for a bra of powers `c`.
                        let st = |c: [usize; 3]| {
                            let (sx, sy, sz) = (s1(&pr.hx, c[0], y[0]), s1(&pr.hy, c[1], y[1]), s1(&pr.hz, c[2], y[2]));
                            let (tx, ty, tz) = (kin(&pr.hx, c[0], y[0]), kin(&pr.hy, c[1], y[1]), kin(&pr.hz, c[2], y[2]));
                            (sx * sy * sz * norm, (tx * sy * sz + sx * ty * sz + sx * sy * tz) * norm)
                        };
                        // Raw nuclear attraction to every nucleus.
                        let vn = |c: [usize; 3], r: &[f64], wd: usize| {
                            let mut sum = 0.0;
                            for t in 0..=(c[0] + y[0]) {
                                let ex = pr.hx.get(c[0], y[0], t);
                                if ex == 0.0 {
                                    continue;
                                }
                                for u in 0..=(c[1] + y[1]) {
                                    let ey = pr.hy.get(c[1], y[1], u);
                                    if ey == 0.0 {
                                        continue;
                                    }
                                    for v in 0..=(c[2] + y[2]) {
                                        sum += ex * ey * pr.hz.get(c[2], y[2], v) * r[(t * wd + u) * wd + v];
                                    }
                                }
                            }
                            sum
                        };
                        let tables: Vec<Vec<f64>> = nuclei.iter().map(|(_, cpos)| {
                            hermite_coulomb(lsum + 1, pr.p, [pr.centre[0] - cpos[0], pr.centre[1] - cpos[1], pr.centre[2] - cpos[2]])
                        }).collect();
                        let wd = lsum + 2;
                        for dir in 0..3 {
                            // Basis-function derivative on the bra (a's nucleus).
                            let mut up = *x;
                            up[dir] += 1;
                            let (mut ds, mut dt) = st(up);
                            ds *= 2.0 * pr.alpha;
                            dt *= 2.0 * pr.alpha;
                            let mut dv = 0.0;
                            for (k, (z, _)) in nuclei.iter().enumerate() {
                                dv -= z * 2.0 * pi / pr.p * 2.0 * pr.alpha * vn(up, &tables[k], wd);
                            }
                            if x[dir] > 0 {
                                let mut down = *x;
                                down[dir] -= 1;
                                let (s0, t0) = st(down);
                                ds -= x[dir] as f64 * s0;
                                dt -= x[dir] as f64 * t0;
                                for (k, (z, _)) in nuclei.iter().enumerate() {
                                    dv += z * 2.0 * pi / pr.p * x[dir] as f64 * vn(down, &tables[k], wd);
                                }
                            }
                            // Both the bra and the ket move with their atoms; the
                            // full double loop over shells counts each once as the
                            // bra, so the factor is 2 for a symmetric density.
                            g[owner[ia]][dir] += 2.0 * pr.coef * sc * (dmn * (dt + dv) - wmn * ds);
                        }
                        // Hellmann-Feynman: the nucleus's own pull on the pair,
                        // dV/dC = +Z (2 pi / p) sum E E E R_(t+1).
                        for (k, (z, _)) in nuclei.iter().enumerate() {
                            for dir in 0..3 {
                                let mut sum = 0.0;
                                for t in 0..=(x[0] + y[0]) {
                                    let ex = pr.hx.get(x[0], y[0], t);
                                    if ex == 0.0 {
                                        continue;
                                    }
                                    for u in 0..=(x[1] + y[1]) {
                                        let ey = pr.hy.get(x[1], y[1], u);
                                        if ey == 0.0 {
                                            continue;
                                        }
                                        for v in 0..=(x[2] + y[2]) {
                                            let ez = pr.hz.get(x[2], y[2], v);
                                            let (tt, uu, vv) = match dir {
                                                0 => (t + 1, u, v),
                                                1 => (t, u + 1, v),
                                                _ => (t, u, v + 1),
                                            };
                                            sum += ex * ey * ez * tables[k][(tt * wd + uu) * wd + vv];
                                        }
                                    }
                                }
                                g[k][dir] += dmn * pr.coef * sc * z * 2.0 * pi / pr.p * sum;
                            }
                        }
                    }
                }
            }
        }
    }
    g
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Leaving out the charges beyond [`screened_reach`] changes nothing: a
    /// shell pair's screened attraction to charges spread out to 45 bohr is
    /// the same with the reach as with every charge kept, for diffuse and
    /// tight pairs and up to f with f, and so are the gradient's pulls. The
    /// reach is also well inside the sum of the two reaches it replaced for a
    /// diffuse pair, which is what it is for.
    #[test]
    fn the_charges_beyond_the_screened_reach_do_not_count() {
        let omega = 1.0 / (2.0f64.sqrt() * 1.5);
        let reach = 5.9 / omega;
        let mut nuclei = Vec::new();
        for k in 0..900 {
            let (u, v) = (k as f64 * 0.618_033_988_75, k as f64 * 0.754_877_666);
            let (z, phi) = (1.0 - 2.0 * u.fract(), 2.0 * std::f64::consts::PI * v.fract());
            let (r, s) = (0.05 * k as f64, (1.0 - z * z).sqrt());
            nuclei.push((8.0, [r * s * phi.cos(), r * s * phi.sin(), r * z]));
        }
        let mut worst = 0.0f64;
        for (ea, eb) in [(0.1, 0.1), (0.1, 2.0), (1.0, 1.0), (30.0, 40.0)] {
            for (la, lb) in [(0, 0), (1, 1), (2, 2), (3, 3), (0, 3)] {
                let a = Shell::primitive([0.0, 0.0, 0.0], la, ea);
                let b = Shell::primitive([0.3, -0.2, 0.4], lb, eb);
                let all = nuclear_screened_block(&a, &b, &nuclei, omega, f64::INFINITY, 0.0);
                let near = nuclear_screened_block(&a, &b, &nuclei, omega, reach, 0.0);
                let big = all.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                worst = worst.max(all.iter().zip(&near).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) / big);
                let (d, w) = (vec![1.0; all.len()], vec![0.0; all.len()]);
                let mut pa = vec![[0.0; 3]; nuclei.len()];
                let ga = one_electron_pair_gradient(&a, &b, &nuclei, Some(omega), f64::INFINITY, 0.0, &d, &w, false, &mut pa);
                let mut pn = vec![[0.0; 3]; nuclei.len()];
                let gn = one_electron_pair_gradient(&a, &b, &nuclei, Some(omega), reach, 0.0, &d, &w, false, &mut pn);
                let flat = |g: &[f64; 3], p: &[[f64; 3]]| g.iter().chain(p.iter().flatten()).cloned().collect::<Vec<f64>>();
                let (x, y) = (flat(&ga, &pa), flat(&gn, &pn));
                let big = x.iter().fold(0.0f64, |m, v| m.max(v.abs()));
                worst = worst.max(x.iter().zip(&y).map(|(u, v)| (u - v).abs()).fold(0.0, f64::max) / big);
            }
        }
        let (now, before) = (screened_reach(0.2, omega, 2, reach), reach + (36.0f64 / 0.2).sqrt());
        println!("worst {worst:.2e}; a diffuse pair's reach {now:.2} bohr against {before:.2}");
        assert!(worst < 2e-14, "worst {worst:.2e}");
        assert!(now < 0.8 * before);
    }

    /// One recursion on the seeds' difference against two tables
    /// subtracted, over the exponents and distances the box's screened
    /// attraction meets (a nuclear width of 0.75 to 1.5 bohr, products of
    /// exponents 0.1 to 1e4, nuclei from on top to 25 bohr away), every
    /// order to 8. Measured against the tables' largest entry: 3.9e-14 at
    /// worst. Neither way is the exact answer; against 60-digit arithmetic
    /// over 60 such cases the two tables subtracted were out by 8.5e-15 of
    /// that scale at worst (2.7e-16 mean) and the one recursion by 3.0e-15
    /// (2.4e-16), so this bounds the disagreement between two equally good
    /// answers. Adding the seeds instead of subtracting fails it.
    #[test]
    fn the_screened_table_is_the_two_tables_subtracted() {
        let mut seed = 7u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut scratch, mut full, mut long, mut both) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut worst: f64 = 0.0;
        for _ in 0..2000 {
            let lmax = (next() * 9.0) as usize;
            let p = 10f64.powf(-1.0 + 5.0 * next());
            let sigma = 0.75 + 0.75 * next();
            let w2 = 1.0 / (2.0 * sigma * sigma);
            let (ps, f) = (p * w2 / (p + w2), (w2 / (p + w2)).sqrt());
            let r = 25.0 * next() * next();
            let d = [next() - 0.5, next() - 0.5, next() - 0.5];
            let dn = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let pc = [r * d[0] / dn, r * d[1] / dn, r * d[2] / dn];
            hermite_coulomb_into(lmax, p, pc, &mut scratch, &mut full);
            hermite_coulomb_into(lmax, ps, pc, &mut scratch, &mut long);
            hermite_coulomb_screened_into(lmax, p, ps, f, pc, &mut scratch, &mut both);
            // The scale the recursion rounds on: the tables' largest entry.
            // Element by element the answer can be a deep cancellation (the
            // attraction to a point less a Gaussian, far from both), where
            // both ways of computing it are wrong in every digit and equally
            // so: checked against 60-digit arithmetic, 2.6e-22 and 2.0e-22 on
            // an entry whose exact value is 2.2e-25 and whose table reaches
            // 2.1e-10.
            let scale = full.iter().chain(&long).fold(0.0f64, |m, x| m.max(x.abs()));
            for k in 0..full.len() {
                worst = worst.max((both[k] - (full[k] - f * long[k])).abs() / scale);
            }
        }
        println!("worst {worst:.2e}");
        assert!(worst < 1e-13, "worst {worst:.2e}");
    }
}
