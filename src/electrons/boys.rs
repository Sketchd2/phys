//! The Boys function, `F_n(T) = integral_0^1 t^(2n) exp(-T t^2) dt`.
//!
//! Every Coulomb integral over Gaussians reduces to it, so [`boys`] evaluates
//! it to round-off rather than to a tolerance. The highest order is computed
//! directly — by its convergent series for moderate `T`, by the asymptotic form
//! where that is exact to double precision — and the lower orders come from the
//! downward recursion `F_(n-1) = (2T F_n + exp(-T)) / (2n - 1)`, which is stable
//! in that direction.
//!
//! [`boys_tabulated`] is the same function with the highest order taken from a
//! table instead of the series, between `T = 0` and [`TABLE_END`]: a Taylor
//! expansion about the nearest point, using `dF_n / dT = -F_(n+1)` exactly, so
//! the expansion needs only higher orders of the same function. The table is
//! built once, on first use, by [`boys`] itself, so every number in it is
//! derived from the definition and nothing is fitted. It is what the
//! integrals use (`integrals::hermite_coulomb_into`), by the owner's decision
//! of 2026-12-19, after measurement showed the series was a third of a
//! periodic box's nuclear stage. Measured against [`boys`] over orders 0-31
//! (`tests/boys.rs`): 3.8e-15 relative at worst, 3.8x faster per call.
//! [`boys`] stays as the reference the table is built from and checked
//! against.

use super::exponential::exp_neg;
use std::sync::OnceLock;

/// Where the table ends and the asymptotic form takes over, in [`boys`] as
/// well as in [`boys_tabulated`]. The form drops the fraction
/// `Q(n + 1/2, T)` of `F_n`, the regularised upper incomplete gamma function,
/// and that is below double precision (2^-53) only from T = 34.4 for `F_0`,
/// 66.4 for `F_12`, 101.7 for `F_31` and 113.4 for `F_38`, the highest the
/// table holds (measured with mpmath). This was 50 until 2026-12-20, on the
/// reasoning that the neglected term is of order `exp(-T)`; that holds for
/// `F_0` only, and the form was 6.3e-11 out at order 12 and 2.1e-3 at 31
/// just above 50.
pub const TABLE_END: f64 = 120.0;
/// The table's spacing in `T`. An expansion about the nearest point reaches at
/// most half of it.
pub const TABLE_STEP: f64 = 0.05;
/// Terms beyond the first in each Taylor expansion. The first neglected term
/// is `F_(n+K+1) (STEP/2)^(K+1) / (K+1)!`, which is 1.2e-15 of `F_n` here.
pub const TAYLOR_TERMS: usize = 6;
/// The highest order the table serves; `hermite_coulomb_into` asks for at
/// most 31. Above this, [`boys_tabulated`] falls back to [`boys`].
pub const TABLE_ORDERS: usize = 32;

const COLUMNS: usize = TABLE_ORDERS + TAYLOR_TERMS + 1;

fn table() -> &'static [f64] {
    static TABLE: OnceLock<Vec<f64>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let points = (TABLE_END / TABLE_STEP).round() as usize + 1;
        let mut t = vec![0.0; points * COLUMNS];
        let mut row = vec![0.0; COLUMNS];
        for i in 0..points {
            boys(COLUMNS - 1, i as f64 * TABLE_STEP, &mut row);
            t[i * COLUMNS..(i + 1) * COLUMNS].copy_from_slice(&row);
        }
        t
    })
}

/// As [`boys`], with the highest order from the table: `F_0(T) ... F_nmax(T)`
/// into `out[0..=nmax]`.
pub fn boys_tabulated(nmax: usize, t: f64, out: &mut [f64]) {
    debug_assert!(out.len() > nmax);
    if t > TABLE_END {
        // The asymptotic form [`boys`] uses, F_n ~ (2n-1)!! / 2^(n+1)
        // sqrt(pi / T^(2n+1)), climbed to from F_0 = sqrt(pi / T) / 2 by
        // F_(n+1) = (2n + 1) F_n / (2T), which is exact for that form (the
        // dropped part is below double precision beyond [`TABLE_END`]). One
        // square root and n multiplications, where the power, the loop, the
        // exponential and the downward recursion cost several times that,
        // and distant nuclei make large T common in a box.
        let mut f = 0.5 * (std::f64::consts::PI / t).sqrt();
        let half = 0.5 / t;
        for (n, o) in out.iter_mut().enumerate().take(nmax + 1) {
            *o = f;
            f *= (2 * n + 1) as f64 * half;
        }
        return;
    }
    if nmax >= TABLE_ORDERS || t < 1e-14 {
        return boys(nmax, t, out);
    }
    let table = table();
    let i = (t / TABLE_STEP).round() as usize;
    let row = &table[i * COLUMNS..(i + 1) * COLUMNS];
    // F_n(T0 + d) = sum_k F_(n+k)(T0) (-d)^k / k!, summed from the smallest
    // term up.
    let d = -(t - i as f64 * TABLE_STEP);
    let mut coef = [1.0; TAYLOR_TERMS + 1];
    for k in 1..=TAYLOR_TERMS {
        coef[k] = coef[k - 1] * d / k as f64;
    }
    let mut top = 0.0;
    for k in (0..=TAYLOR_TERMS).rev() {
        top += row[nmax + k] * coef[k];
    }
    out[nmax] = top;
    let et = (-t).exp();
    for n in (1..=nmax).rev() {
        out[n - 1] = (2.0 * t * out[n] + et) / (2 * n - 1) as f64;
    }
}

/// [`boys_tabulated`] at [`LANES`] arguments at once: `F_n(t[q])` into
/// `out[n][q]`. The highest order is each lane's own look-up; the exponentials
/// and the recursion down run along the lanes. Beyond the table the recursion
/// is given no exponential, which is what the asymptotic form satisfies.
#[inline(always)]
pub(crate) fn boys_lanes(nmax: usize, t: &[f64; LANES], out: &mut [[f64; LANES]]) {
    assert!(nmax < TABLE_ORDERS && out.len() > nmax);
    let table = table();
    let mut et = [0.0; LANES];
    for q in 0..LANES {
        let e = exp_neg(t[q].min(TABLE_END));
        et[q] = if t[q] > TABLE_END { 0.0 } else { e };
    }
    for q in 0..LANES {
        let t = t[q];
        if t > TABLE_END {
            let mut f = 0.5 * (std::f64::consts::PI / t).sqrt();
            let half = 0.5 / t;
            for n in 0..nmax {
                f *= (2 * n + 1) as f64 * half;
            }
            out[nmax][q] = f;
            continue;
        }
        let i = (t / TABLE_STEP).round() as usize;
        let row = &table[i * COLUMNS + nmax..i * COLUMNS + nmax + TAYLOR_TERMS + 1];
        let d = -(t - i as f64 * TABLE_STEP);
        // The Taylor series by Horner's rule, smallest term first.
        let mut top = row[TAYLOR_TERMS];
        for k in (0..TAYLOR_TERMS).rev() {
            top = row[k] + top * d * INVERSE[k + 1];
        }
        out[nmax][q] = top;
    }
    for n in (1..=nmax).rev() {
        let over = 1.0 / (2 * n - 1) as f64;
        let above = out[n];
        let to = &mut out[n - 1];
        for q in 0..LANES {
            to[q] = (2.0 * t[q] * above[q] + et[q]) * over;
        }
    }
}

/// How many arguments [`boys_lanes`] takes together.
pub(crate) const LANES: usize = 8;

const INVERSE: [f64; TAYLOR_TERMS + 1] = [0.0, 1.0, 1.0 / 2.0, 1.0 / 3.0, 1.0 / 4.0, 1.0 / 5.0, 1.0 / 6.0];

/// `F_0(T) ... F_nmax(T)` into `out[0..=nmax]`, to round-off.
pub fn boys(nmax: usize, t: f64, out: &mut [f64]) {
    debug_assert!(out.len() > nmax);
    let et = (-t).exp();
    let top = if t < 1e-14 {
        1.0 / (2 * nmax + 1) as f64
    } else if t > TABLE_END {
        // F_n(T) ~ (2n-1)!! / 2^(n+1) * sqrt(pi / T^(2n+1)), with the fraction
        // Q(n + 1/2, T) it drops below double precision here ([`TABLE_END`]).
        // sqrt(pi / T^(2n+1)) is taken as sqrt(pi / T) / T^n: T^(2n+1) itself
        // overflows, at order 26 from T = 6.6e5, and the form then gave zero
        // for every order; T^n stays below 1e186 for every order and T here.
        let mut df = 1.0; // (2n-1)!!
        for k in 1..=nmax {
            df *= (2 * k - 1) as f64;
        }
        df / 2f64.powi(nmax as i32 + 1) * (std::f64::consts::PI / t).sqrt() / t.powi(nmax as i32)
    } else {
        // exp(-T) * sum_k (2T)^k / ((2n+1)(2n+3)...(2n+2k+1)); every term is
        // positive, so the sum is stopped when one no longer changes it.
        let mut term = 1.0 / (2 * nmax + 1) as f64;
        let mut sum = term;
        let mut k = 1;
        loop {
            term *= 2.0 * t / (2 * nmax + 2 * k + 1) as f64;
            let next = sum + term;
            if next == sum {
                break;
            }
            sum = next;
            k += 1;
            if k > 2000 {
                break;
            }
        }
        et * sum
    };
    out[nmax] = top;
    for n in (1..=nmax).rev() {
        out[n - 1] = (2.0 * t * out[n] + et) / (2 * n - 1) as f64;
    }
}
