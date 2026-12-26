//! `exp(-x)` for many `x` at once.
//!
//! A basis function at a grid point is a sum of Gaussians, and the library's
//! `exp` takes them one at a time (7.5 ns each). Written as plain arithmetic
//! with no branch and no table, the same function compiles to the processor's
//! four-wide vectors.
//!
//! `-x = k ln 2 + r` with `|r| <= ln 2 / 2`; `exp(r)` is its Taylor series,
//! whose coefficients are `1/n!`; and `2^k` is written straight into a
//! number's exponent bits. Thirteen terms: the first left out is
//! `(ln 2 / 2)^14 / 14! = 4e-18`, below round-off.
//!
//! In [`exp_neg`] multiply and add are separate, so every machine gives the
//! same bits without needing the fused instruction. [`exp_neg_fused`] fuses
//! them, a quarter of the whole cost of a basis function less; a fused
//! operation's result is exactly specified, so that too is the same bits
//! everywhere, by the library and slowly where the processor has none
//! (`linalg::product_nt` makes the same bargain).

/// `ln 2` in two parts: the first with its low bits zero, so that `k` times it
/// is exact for every `k` that arises, and the remainder.
const LN2_HI: f64 = 6.931_471_803_691_238e-1;
const LN2_LO: f64 = 1.908_214_929_270_587_7e-10;
/// `1.5 * 2^52`: a number added to it is rounded to a whole number, which its
/// low bits then hold.
const ROUND: f64 = 6_755_399_441_055_744.0;

/// `1/n!`.
const SERIES: [f64; 14] = {
    let mut c = [1.0; 14];
    let mut n = 1;
    while n < 14 {
        c[n] = c[n - 1] / n as f64;
        n += 1;
    }
    c
};

/// `exp(-x)`, for `0 <= x <= 700` (where the result is a normal number).
#[inline(always)]
pub fn exp_neg(x: f64) -> f64 {
    exp_neg_by::<false>(x)
}

/// [`exp_neg`] with fused multiply-adds, for a caller compiled with them.
#[inline(always)]
pub fn exp_neg_fused(x: f64) -> f64 {
    exp_neg_by::<true>(x)
}

#[inline(always)]
fn exp_neg_by<const FUSED: bool>(x: f64) -> f64 {
    let v = -x;
    let held = v * std::f64::consts::LOG2_E + ROUND;
    let k = held - ROUND;
    let r = (v - k * LN2_HI) - k * LN2_LO;
    let mut p = SERIES[13];
    let mut n = 13;
    while n > 0 {
        n -= 1;
        p = if FUSED { p.mul_add(r, SERIES[n]) } else { p * r + SERIES[n] };
    }
    // held's low bits are k, and an exponent field holds k + 1023.
    p * f64::from_bits(held.to_bits().wrapping_add(1023) << 52)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Within two units in the last place of the library's `exp` over the
    /// whole range, ends included.
    #[test]
    fn many_exponentials_are_the_librarys() {
        let mut worst = 0.0f64;
        for i in 0..=2_000_000 {
            let x = 700.0 * (i as f64 / 2_000_000.0).powi(3);
            let e = (-x).exp();
            worst = worst.max(((exp_neg(x) - e) / e).abs()).max(((exp_neg_fused(x) - e) / e).abs());
        }
        println!("worst relative difference {worst:.2e}");
        assert_eq!(exp_neg(0.0), 1.0);
        assert!(worst < 4.5e-16, "{worst:.2e}");
    }
}
