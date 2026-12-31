//! What matter looks like. **Approximate, and the only place in the program that
//! is.**
//!
//! The axiom is that nothing is told what it is, and the owner's intent is that
//! colours are derived from it like everything else: what light a substance
//! takes is where its electrons can go, which the engine works out and does not
//! yet offer. Until then this file guesses, behind a trait, from what the engine
//! *does* say — formula, ionicity, polarity, density, temperature, phase. A law
//! replaces [`Approximate`] and touches nothing else; none of it is in the core
//! crate, and no result of it is ever sent back to a world.
//!
//! Two things here are not guesses. The light a hot body gives off is Planck's
//! law at the temperature the engine gives; and what a star of a known
//! luminosity and size is at its surface is Stefan and Boltzmann's.

use phys::chem::Phase;
use phys::units::{CoarseElement, COARSE_ELEMENTS};
use phys::view::SubstanceView;

/// Red, green and blue, linear.
pub type Rgb = [f64; 3];

/// The wavelengths the three stand for, m.
pub const BANDS: Rgb = [610e-9, 550e-9, 465e-9];

/// The Sun's surface, K, which is what is called white here.
const WHITE: f64 = 5772.0;
/// How many times brighter the Sun's surface is than a white wall in its light
/// at the Earth: the square of its distance over its radius.
const SUN_OVER_WALL: f64 = 46_200.0;

/// Some matter, as far as looking at it goes.
#[derive(Debug, Clone, Default)]
pub struct Stuff<'a> {
    /// Mass fractions by element, for matter nobody has speciated.
    pub elements: [f32; COARSE_ELEMENTS],
    /// Substances, their phases and their shares.
    pub pools: Vec<(&'a SubstanceView, Phase, f64)>,
    /// Bulk density, kg/m^3.
    pub density: f64,
    pub temperature: f64,
}

/// A surface light comes back off.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Surface {
    pub albedo: Rgb,
    /// 0 a mirror, 1 chalk.
    pub rough: f64,
    /// 0 to 1: how much of what it reflects is its own colour, as a metal's is.
    pub metal: f64,
}

/// Something light goes through.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Medium {
    /// Taken out of a ray, per metre.
    pub absorbs: Rgb,
    /// Sent another way, per metre.
    pub scatters: Rgb,
    pub index: f64,
}

/// What an optics law has to answer.
pub trait Optics: Send + Sync {
    /// What to say on the screen about how these colours were come by.
    fn says(&self) -> &'static str;
    /// A solid, or a liquid no light gets through.
    fn surface(&self, m: &Stuff) -> Surface;
    /// A liquid or a gas.
    fn medium(&self, m: &Stuff) -> Medium;
    /// Loose grains of this radius, m, with nothing between: what a kilogram of them
    /// takes and sends on, square metres. The axiom's answer comes with the optics
    /// law; until then **a stand-in**: a grain stops what falls on it, and the less
    /// of it the more the light's wave is longer than the way round the grain; and of
    /// that it sends on what its surface would.
    fn grains(&self, m: &Stuff, size: f64) -> Medium {
        let s = self.surface(m);
        let solid: f64 = m.pools.iter().map(|(v, _, w)| w / v.density.max(1.0)).sum::<f64>();
        // Of what nobody has said: as dense as stone.
        let density = if solid > 0.0 { m.pools.iter().map(|p| p.2).sum::<f64>() / solid } else { 3000.0 };
        let stops = BANDS.map(|l| 3.0 / (4.0 * density * size.max(1e-12)) * (std::f64::consts::TAU * size / l).min(1.0));
        Medium { absorbs: std::array::from_fn(|k| stops[k] * (1.0 - s.albedo[k])), scatters: std::array::from_fn(|k| stops[k] * s.albedo[k]), index: 1.0 }
    }
    /// The least optical depth a gas is drawn with. A true law's is none: this
    /// is for seeing where something is that nobody could see.
    fn least_haze(&self) -> f64 {
        0.0
    }
    /// Whether light goes through a piece this many metres across.
    fn is_clear(&self, m: &Stuff, across: f64) -> bool {
        let a = self.medium(m);
        (0..3).map(|k| (a.absorbs[k] + a.scatters[k]) * across).fold(f64::INFINITY, f64::min) < 3.0
    }
}

/// How bright a black body is in each band, against a white wall in sunlight.
/// Planck's law.
pub fn glow(temperature: f64) -> Rgb {
    if !(temperature > 300.0) {
        return [0.0; 3];
    }
    // h c / k
    const C2: f64 = 1.438_776_9e-2;
    BANDS.map(|l| {
        let (hot, white) = ((C2 / (l * temperature)).min(700.0), C2 / (l * WHITE));
        SUN_OVER_WALL * (white.exp() - 1.0) / (hot.exp() - 1.0)
    })
}

/// The temperature of the surface that gives off `luminosity` watts from a ball
/// of this radius. Stefan and Boltzmann.
pub fn surface_temperature(luminosity: f64, radius: f64) -> f64 {
    if !(luminosity > 0.0 && radius > 0.0) {
        return 0.0;
    }
    (luminosity / (4.0 * std::f64::consts::PI * radius * radius * phys::units::SIGMA_SB)).powf(0.25)
}

/// Guesses, from what the engine says of a substance.
///
/// Each is a rule on properties and none is a name: water is clear and a little
/// blue here because it is a liquid with that much hydrogen bonded in it, and
/// the same rule answers for ammonia.
pub struct Approximate;

impl Approximate {
    fn of_substance(s: &SubstanceView) -> Surface {
        let atoms: f64 = s.formula.iter().map(|&(_, n)| n as f64).sum::<f64>().max(1.0);
        let share = |z: &[u8]| s.formula.iter().filter(|(e, _)| z.contains(e)).map(|&(_, n)| n as f64).sum::<f64>() / atoms;
        let metals = s.formula.iter().filter(|(z, _)| is_metal(*z)).map(|&(_, n)| n as f64).sum::<f64>() / atoms;
        let (hydrogen, carbon) = (share(&[1]), share(&[6]));
        // Metals with d electrons to move are what colours most minerals.
        let coloured = s.formula.iter().filter(|(z, _)| (22..=29).contains(z)).map(|&(_, n)| n as f64).sum::<f64>() / atoms;
        if metals > 0.9 {
            return Surface { albedo: [0.62, 0.60, 0.57], rough: 0.35, metal: 1.0 };
        }
        if carbon > 0.9 {
            return Surface { albedo: [0.06, 0.06, 0.06], rough: 0.7, metal: 0.0 };
        }
        if carbon > 0.2 && hydrogen > 0.2 {
            // Something grown. Wood, more or less.
            return Surface { albedo: [0.46, 0.33, 0.20], rough: 0.85, metal: 0.0 };
        }
        // An insulator: nothing in it takes visible light, so a pile of its
        // grains sends all of it back but what its impurities keep.
        let c = (coloured * 3.0).min(1.0);
        let pale: Rgb = if hydrogen > 0.3 { [0.80, 0.86, 0.92] } else { [0.56, 0.47, 0.35] };
        let rust: Rgb = [0.45, 0.20, 0.10];
        Surface { albedo: std::array::from_fn(|k| pale[k] + (rust[k] - pale[k]) * c), rough: 0.9, metal: 0.0 }
    }

    fn of_elements(e: &[f32; COARSE_ELEMENTS]) -> Surface {
        let of = |c: CoarseElement| e[c as usize] as f64;
        let light = of(CoarseElement::Hydrogen) + of(CoarseElement::Helium);
        let carbon = of(CoarseElement::Carbon);
        let iron = of(CoarseElement::Iron);
        let mix = [
            (light, [0.80, 0.80, 0.82]),
            (carbon, [0.22, 0.17, 0.12]),
            (iron, [0.36, 0.27, 0.21]),
            (of(CoarseElement::Silicon) + of(CoarseElement::Other), [0.52, 0.47, 0.41]),
            (of(CoarseElement::Oxygen) + of(CoarseElement::Nitrogen), [0.60, 0.58, 0.55]),
        ];
        let all: f64 = mix.iter().map(|(w, _)| w).sum::<f64>().max(1e-9);
        let albedo = std::array::from_fn(|k| mix.iter().map(|(w, c): &(f64, Rgb)| w * c[k]).sum::<f64>() / all);
        Surface { albedo, rough: 0.9, metal: if iron > 0.8 { 1.0 } else { 0.0 } }
    }
}

fn is_metal(z: u8) -> bool {
    // Left of the line from boron to polonium, hydrogen excepted.
    !matches!(z, 0..=2 | 5..=10 | 14..=18 | 32..=36 | 51..=54 | 84..=86)
}

impl Optics for Approximate {
    fn says(&self) -> &'static str {
        "colours approximate, thin gas shown as haze"
    }

    fn least_haze(&self) -> f64 {
        0.12
    }

    fn surface(&self, m: &Stuff) -> Surface {
        let mut out = Surface { albedo: [0.0; 3], rough: 0.0, metal: 0.0 };
        let mut all = 0.0;
        // What is standing in it, before what is in its pores.
        for solid in [true, false] {
            for (s, p, w) in &m.pools {
                if (*p == Phase::Solid) == solid && *p != Phase::Gas {
                    let x = Approximate::of_substance(s);
                    for k in 0..3 {
                        out.albedo[k] += w * x.albedo[k];
                    }
                    out.rough += w * x.rough;
                    out.metal += w * x.metal;
                    all += w;
                }
            }
            if all > 0.0 {
                break;
            }
        }
        if !(all > 0.0) {
            return Approximate::of_elements(&m.elements);
        }
        Surface { albedo: out.albedo.map(|a| a / all), rough: out.rough / all, metal: out.metal / all }
    }

    fn medium(&self, m: &Stuff) -> Medium {
        let gas = m.pools.is_empty() && m.density < 50.0 || m.pools.iter().filter(|p| p.1 == Phase::Gas).map(|p| p.2).sum::<f64>() > 0.5;
        let hydrogen: f64 = if m.pools.is_empty() {
            m.elements[CoarseElement::Hydrogen as usize] as f64
        } else {
            m.pools
                .iter()
                .map(|(s, _, w)| w * s.formula.iter().filter(|f| f.0 == 1).map(|f| f.1 as f64).sum::<f64>() * 1.008e-3 / s.molar_mass.max(1e-6))
                .sum()
        };
        if m.temperature > 8000.0 {
            // Ionised: every electron scatters, all colours alike.
            let k = 0.034 * m.density;
            return Medium { absorbs: [0.0; 3], scatters: [k; 3], index: 1.0 };
        }
        if gas {
            // Rayleigh's law, set by what a kilogram of air does; and where it is
            // cold and holds anything that can freeze, dust.
            let blue = |l: f64| 1.13e-5 * (550e-9 / l).powi(4) * m.density;
            let refractory: f64 = if m.pools.is_empty() && m.temperature < 1500.0 {
                [CoarseElement::Carbon, CoarseElement::Silicon, CoarseElement::Iron, CoarseElement::Other].iter().map(|c| m.elements[*c as usize] as f64).sum()
            } else {
                0.0
            };
            let dust = |l: f64| 2.0e3 * refractory * m.density * (550e-9 / l);
            return Medium { absorbs: BANDS.map(|l| 0.4 * dust(l)), scatters: BANDS.map(|l| blue(l) + 0.6 * dust(l)), index: 1.0 + 2.3e-4 * m.density };
        }
        // A liquid of metal, or one hot enough to have been rock, is a surface.
        let opaque = m.temperature > 900.0 || m.pools.iter().any(|(s, ..)| s.formula.iter().all(|f| is_metal(f.0)));
        if opaque {
            return Medium { absorbs: [1e5; 3], scatters: [0.0; 3], index: 1.5 };
        }
        // What little red a liquid takes goes into the ringing of the hydrogen
        // bonded in it: per kilogram of hydrogen in a cubic metre.
        let h = hydrogen * m.density / 111.9;
        Medium { absorbs: [0.30 * h + 0.005, 0.060 * h + 0.005, 0.018 * h + 0.005], scatters: [0.002, 0.003, 0.004], index: 1.0 + 3.34e-4 * m.density }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_body_glows_red_before_it_glows_white() {
        assert_eq!(glow(290.0), [0.0; 3]);
        let dull = glow(1000.0);
        assert!(dull[0] > 3.0 * dull[1] && dull[1] > 3.0 * dull[2], "{dull:?}");
        assert!(dull[0] < 0.01, "and nothing beside sunlight: {dull:?}");
        let sun = glow(WHITE);
        for c in sun {
            assert!((c / SUN_OVER_WALL - 1.0).abs() < 1e-9);
        }
        let blue = glow(20_000.0);
        assert!(blue[2] > blue[0]);
    }

    #[test]
    fn the_suns_surface_is_its_light_over_its_area() {
        let t = surface_temperature(3.828e26, 6.957e8);
        assert!((t - 5772.0).abs() < 5.0, "{t}");
    }
}
