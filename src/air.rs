//! What the air makes of a star's light on its way to the ground.
//!
//! *The owner, 2026-12-31:* light "should be based on the star and the distance, plus atmospheric scattering".
//!
//! **Rayleigh's law, with nothing fitted.** A molecule is far smaller than light is long, so all of it is shaken as one and sends light out again
//! every way: `sigma = (8 pi / 3) k^4 (a^2 + 2 g^2 / 9)`, with `k` the light's wave number, `a` how far the molecule's electrons give in
//! a field on the average over the ways it can lie and `g` how much further one way than another. Both are its electrons' to say
//! and are derived once for each gas and stored (`runs/substances/gases.txt`, made by `examples/gas_polar.rs`). A gas that is not
//! there scatters nothing and is counted by [`Column::unknown`], so that it can be told.
//!
//! **What is scattered is not lost.** It goes on as light from the whole sky or goes back out, and how much of each is Eddington's
//! answer for a layer that takes nothing up: [`through`]. The star's light is taken colour by colour as its surface's heat
//! sends it ([`Column::daylight`]), since blue is scattered sixteen times what red of twice its length is.
//!
//! Not here, and the optics law's to bring: what a gas takes up, clouds and dust, and what the ground sends back up.

use crate::units::{BOHR, C, H_PLANCK, K_B};
use std::f64::consts::PI;

/// A gas's `a` and `g`, bohr cubed, by its formula in Hill's order. Two substances of one formula are taken for one here.
fn stored(formula: &str) -> Option<(f64, f64)> {
    static GASES: std::sync::OnceLock<Vec<(String, f64, f64)>> = std::sync::OnceLock::new();
    let gases = GASES.get_or_init(|| {
        include_str!("../runs/substances/gases.txt").lines().filter(|l| !l.starts_with('#')).filter_map(|l| {
            let mut w = l.split_whitespace();
            Some((w.next()?.to_string(), w.next()?.parse().ok()?, w.next()?.parse().ok()?))
        }).collect()
    });
    gases.iter().find(|g| g.0 == formula).map(|g| (g.1, g.2))
}

/// The air over a place, as far as light is concerned.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Column {
    /// How deep it is to light of wave number one, straight up, 1/m^4: of light of wave number `k` it is `k^4` times that.
    pub depth: f64,
    /// How many times its own scale height the way to the planet's middle is, for how long the way through it is when the star is low.
    pub flat: f64,
    /// Molecules over a square metre that nothing is stored for.
    pub unknown: f64,
}

/// What reaches a square metre of level ground, of what would without air.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Daylight {
    /// Straight from the star.
    pub direct: f64,
    /// From the rest of the sky.
    pub sky: f64,
}

/// What a layer that scatters and takes nothing up lets through to a dark ground, of light that comes in at `high` (the sine of how
/// high it stands) through a depth of `deep` straight up: Eddington's, for scattering as much forwards as back.
pub fn through(high: f64, deep: f64) -> f64 {
    ((2.0 / 3.0 + high) + (2.0 / 3.0 - high) * (-deep / high).exp()) / (4.0 / 3.0 + deep)
}

impl Column {
    /// With `molecules` more of a gas over each square metre.
    pub fn with(mut self, formula: &str, molecules: f64) -> Column {
        match stored(formula) {
            Some((a, g)) => self.depth += molecules * 8.0 * PI / 3.0 * (a * a + 2.0 * g * g / 9.0) * BOHR.powi(6),
            None => self.unknown += molecules,
        }
        self
    }

    /// How deep it is straight up to light of this length, m.
    pub fn deep(&self, length: f64) -> f64 {
        self.depth * (2.0 * PI / length).powi(4)
    }

    /// The sine of the height at which a flat layer would be as long a way through as this round one is for a star that stands at `high`.
    fn slant(&self, high: f64) -> f64 {
        if !(self.flat > 0.0) || !self.flat.is_finite() {
            return high.max(1e-6);
        }
        let up = self.flat * high.max(0.0);
        1.0 / ((up * up + 2.0 * self.flat + 1.0).sqrt() - up)
    }

    /// The light of a star whose surface is at `kelvin` and that stands at `high`, colour by colour and added up.
    pub fn daylight(&self, high: f64, kelvin: f64) -> Daylight {
        if !(self.depth > 0.0) || !(kelvin > 0.0) {
            return Daylight { direct: 1.0, sky: 0.0 };
        }
        // By x = h c / (length k T), in which every star's light is the one curve and the depth goes as x^4.
        let q = self.depth * (2.0 * PI * K_B * kelvin / (H_PLANCK * C)).powi(4);
        let slant = self.slant(high);
        const CUTS: usize = 80;
        const LAST: f64 = 24.0;
        let (mut all, mut direct, mut down) = (0.0, 0.0, 0.0);
        for i in 1..=CUTS {
            let x = LAST * i as f64 / CUTS as f64;
            let w = x.powi(3) / x.exp_m1() * if i % 2 == 1 { 4.0 } else if i == CUTS { 1.0 } else { 2.0 };
            let deep = q * x.powi(4);
            all += w;
            direct += w * (-deep / slant).exp();
            down += w * through(slant, deep);
        }
        Daylight { direct: direct / all, sky: ((down - direct) / all).max(0.0) }
    }

    /// The part of a star's light that the whole lit side of a planet under this air keeps, a dark one: the rest goes back out.
    pub fn kept(&self, kelvin: f64) -> f64 {
        // By how high the star stands over each ring of the lit side, a ring's share of the disc being 2 h dh.
        const RINGS: usize = 8;
        (0..RINGS).map(|i| (i as f64 + 0.5) / RINGS as f64).map(|share| {
            let d = self.daylight(share.sqrt(), kelvin);
            (d.direct + d.sky) / RINGS as f64
        }).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A layer that takes nothing up lets all through when there is none of it, and half or less through when there is a great deal; and it never
    /// makes light.
    #[test]
    fn a_layer_makes_no_light_and_takes_none_up() {
        for high in [0.05, 0.3, 0.7, 1.0] {
            assert!((through(high, 1e-9) - 1.0).abs() < 1e-7);
            let mut before = 1.0;
            for deep in [0.01, 0.1, 0.5, 2.0, 10.0, 100.0] {
                let t = through(high, deep);
                assert!(t < before && t > 0.0 && t >= (-deep / high).exp(), "{high} {deep} {t}");
                before = t;
            }
        }
    }

    /// The Earth's air were it all nitrogen, against what is known of the real one (its nitrogen and oxygen together: 0.098 deep at 550 nm).
    #[test]
    fn the_sky_is_bright_and_its_light_is_blue() {
        // 1.0133e5 Pa over 9.81 m/s^2, of molecules of 28.
        let over = 1.0133e5 / 9.81 / (28.0134 * 1.66053907e-27);
        let air = Column { flat: 6.371e6 / 8430.0, ..Column::default() }.with("N2", over);
        let (green, blue, red) = (air.deep(550e-9), air.deep(450e-9), air.deep(650e-9));
        let noon = air.daylight(1.0, 5772.0);
        let low = air.daylight(0.05, 5772.0);
        let set = air.daylight(0.0, 5772.0);
        println!("deep: {green:.4} at 550 nm, {blue:.4} at 450, {red:.4} at 650; noon {noon:?}; low {low:?}; on the horizon {set:?}; the Earth keeps {:.4}", air.kept(5772.0));
        assert!((green / 0.098 - 1.0).abs() < 0.12 && (blue / red / (650.0f64 / 450.0).powi(4) - 1.0).abs() < 1e-12);
        assert!(noon.direct > low.direct && low.direct > set.direct && noon.direct + noon.sky < 1.0 && noon.sky > 0.03 && set.direct > 0.0);
        // A hotter star's light is bluer and more of it is turned.
        assert!(air.daylight(1.0, 9000.0).direct < noon.direct && noon.direct < air.daylight(1.0, 3000.0).direct);
        assert_eq!(Column::default().with("Xx9", 3.0), Column { unknown: 3.0, ..Column::default() });
    }
}
