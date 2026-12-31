//! Atoms in no molecule, run at a temperature on a taught law: a metal's crystal or liquid as it would be met, from which the next cells for the
//! electrons are drawn.
//!
//! The nuclei are classical and the box keeps its size. Each is pushed by the law and, as by a bath, slowed and
//! knocked about by the amounts that hold a temperature (Langevin's), in the order that puts the places right to the
//! second power of the step and, where the pull is that of springs, exactly (Leimkuhler and Matthews' BAOAB). (`ring` and `run` have
//! quantum nuclei and boxes that breathe, for molecules. Cells to be taught from need neither; a free energy will need the first, or a correction for it.)

use super::{Answer, Arrangement};
use crate::rng::Stream;

/// How atoms are run. Everything in atomic units but the temperature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bath {
    pub kelvin: f64,
    /// One step's time.
    pub step: f64,
    /// The share of its motion an atom loses to the bath in a unit of time.
    pub drag: f64,
}

/// Run for `steps`, telling `tell` of every step's arrangement and what the law said of it. What comes back is the last, and the speeds.
pub fn run(of: &dyn Fn(&Arrangement) -> Answer, from: &Arrangement, masses: &[f64], bath: Bath, steps: usize, stream: &mut Stream, tell: &mut dyn FnMut(usize, &Arrangement, &Answer)) -> (Arrangement, Vec<[f64; 3]>) {
    let mass = |a: &Arrangement, i: usize| masses[a.kinds[i]];
    let warm = bath.kelvin * crate::liquid::K_B;
    let mut a = from.clone();
    let mut v: Vec<[f64; 3]> = (0..a.at.len()).map(|i| { let s = (warm / mass(&a, i)).sqrt(); std::array::from_fn(|_| s * stream.normal()) }).collect();
    let mut said = of(&a);
    let (keep, half) = ((-bath.drag * bath.step).exp(), 0.5 * bath.step);
    let knock = (1.0 - keep * keep).sqrt();
    for step in 1..=steps {
        for i in 0..v.len() {
            let m = mass(&a, i);
            for k in 0..3 {
                v[i][k] += half * said.forces[i][k] / m;
                a.at[i][k] += half * v[i][k];
                v[i][k] = keep * v[i][k] + knock * (warm / m).sqrt() * stream.normal();
                a.at[i][k] += half * v[i][k];
            }
        }
        said = of(&a);
        for i in 0..v.len() {
            let m = mass(&a, i);
            (0..3).for_each(|k| v[i][k] += half * said.forces[i][k] / m);
        }
        tell(step, &a, &said);
    }
    (a, v)
}

#[cfg(test)]
mod tests {
    use super::super::CUBE;
    use super::*;
    use crate::rng::Purpose;

    /// Two kinds of atom on springs: each holds half kT a direction in its spring, whatever its mass, with a step a third of the quicker's swing; and with no
    /// bath the energy stays what it was.
    #[test]
    fn a_temperature_is_held_and_without_a_bath_the_energy() {
        let stiff = [0.05, 0.2];
        let masses = [1e4, 4e4];
        let rest = Arrangement { edge: 50.0, sides: CUBE, lean: super::super::SQUARE, kinds: vec![0, 1, 0, 1].into(), at: vec![[5.0; 3], [15.0; 3], [25.0; 3], [35.0; 3]] };
        let at = rest.at.clone();
        let of = |a: &Arrangement| {
            let mut out = Answer { forces: vec![[0.0; 3]; 4], ..Answer::default() };
            for i in 0..4 {
                for k in 0..3 {
                    let d = a.at[i][k] - at[i][k];
                    out.energy += 0.5 * stiff[a.kinds[i]] * d * d;
                    out.forces[i][k] = -stiff[a.kinds[i]] * d;
                }
            }
            out
        };
        let mut s = Stream::at(3, 0, 0, Purpose::ThermalNoise);
        let bath = Bath { kelvin: 1000.0, step: 300.0, drag: 1e-3 };
        let mut held = [0.0; 2];
        let steps = 200_000;
        run(&of, &rest, &masses, bath, steps, &mut s, &mut |_, a, _| for i in 0..4 { held[a.kinds[i]] += (0..3).map(|k| 0.5 * stiff[a.kinds[i]] * (a.at[i][k] - at[i][k]).powi(2)).sum::<f64>() / (6 * steps) as f64 });
        for h in held {
            assert!((h / (0.5 * 1000.0 * crate::liquid::K_B) - 1.0).abs() < 0.03, "{held:?}");
        }
        let mut all: Vec<f64> = Vec::new();
        let free = Bath { drag: 0.0, step: 20.0, ..bath };
        let mut before = rest.clone();
        run(&of, &rest, &masses, free, 4000, &mut s, &mut |_, a, e| {
            // The speed midway, by how far it went: good to the step's square.
            let moving: f64 = (0..4).map(|i| 0.5 * masses[a.kinds[i]] * (0..3).map(|k| ((a.at[i][k] - before.at[i][k]) / 20.0).powi(2)).sum::<f64>()).sum();
            all.push(moving + 0.5 * (e.energy + of(&before).energy));
            before = a.clone();
        });
        let (low, high) = all.iter().fold((f64::INFINITY, 0.0), |(l, h), x| (f64::min(l, *x), f64::max(h, *x)));
        assert!(high / low - 1.0 < 2e-3, "{low} to {high}");
    }
}
