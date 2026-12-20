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

use std::sync::OnceLock;

/// Where the table ends and the asymptotic form takes over. The form's
/// neglected term is of order `exp(-T)`, below 2e-22 here.
pub const TABLE_END: f64 = 50.0;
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
    if nmax >= TABLE_ORDERS || !(1e-14..=TABLE_END).contains(&t) {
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

/// `F_0(T) ... F_nmax(T)` into `out[0..=nmax]`, to round-off.
pub fn boys(nmax: usize, t: f64, out: &mut [f64]) {
    debug_assert!(out.len() > nmax);
    let et = (-t).exp();
    let top = if t < 1e-14 {
        1.0 / (2 * nmax + 1) as f64
    } else if t > TABLE_END {
        // F_n(T) ~ (2n-1)!! / 2^(n+1) * sqrt(pi / T^(2n+1)); the neglected
        // term is of order exp(-T), below 2e-22 here.
        let mut df = 1.0; // (2n-1)!!
        for k in 1..=nmax {
            df *= (2 * k - 1) as f64;
        }
        df / 2f64.powi(nmax as i32 + 1) * (std::f64::consts::PI / t.powi(2 * nmax as i32 + 1)).sqrt()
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
