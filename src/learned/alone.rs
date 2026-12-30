//! A molecule by itself with its nuclei whole: what its free energy is beyond waves that swing by themselves and
//! turning that is stiff and slow ([`Waves::free`]).
//!
//! A crystal is heard beyond its waves ([`super::crystal::beyond`]), and what it melts or boils into has to be heard as
//! well or the two are not weighed by one measure. For three atoms the levels can be counted; this is for any number.
//!
//! **The way** is the crystal's, with one thing more. A molecule turns, and a field of waves about one rest does not turn
//! with it. So springs are put on every atom to its place at rest, by its mass: under them every wave's square grows by one
//! number, the molecule's moving and turning are six more waves (five on a line), and its free energy on that field is
//! known to the last digit. From there it is carried to its own energy, the springs staying. Then the springs are taken away: what
//! they cost is the mean, over a molecule that is free, of `exp(-springs/T)`, and that over every place and every turn is
//! worked out whole for each ring that is met ([`turned`]), so only its shape is left to chance.
//!
//! Every ring has the runs' own beads, and what so few leave out of a wave is put back by what is known of a wave, as in a crystal.
//!
//! What comes of it is not to depend on how stiff the springs are, which is what the tests ask.

use super::boiling::Waves;
use super::crystal::{swinging_by, Way};
use super::free::{KCAL, R};
use super::ring::{beads, Boxes, Pace, Tie, Vessel};
use super::{Answer, Arrangement, Between, Surface};
use crate::electrons::grid::gauss_legendre;
use crate::electrons::linalg::{eigh, Matrix};
use crate::liquid::K_B;
use crate::rng::{Purpose, Stream};
use std::f64::consts::PI;
use std::sync::Arc;

struct Nothing;

impl Between for Nothing {
    fn answers(&self, a: &[Arrangement]) -> Vec<Answer> {
        assert!(a.is_empty(), "nothing is between a molecule and nothing");
        Vec::new()
    }
}

/// `e^-x I0(x)`: the mean of `exp(x (cos a - 1))` over a turn, by even steps, which for a thing that repeats is as good as whole.
fn round(x: f64) -> f64 {
    let n = 12 + (6.0 * x.sqrt()) as usize;
    // Half a turn is the other half again.
    let part = |i: usize| (x * ((PI * i as f64 / n as f64).cos() - 1.0)).exp();
    (0.5 * (part(0) + part(n)) + (1..n).map(part).sum::<f64>()) / n as f64
}

/// The logarithm of the mean of `exp(sum_ij by[i][j] R[i][j])` over every turn `R`.
///
/// As a quaternion's square the sum is one of a symmetric matrix of four, and on its own axes the four fall into two pairs,
/// each a circle: one number is left to go over.
fn turned(g: [[f64; 3]; 3]) -> f64 {
    let (w, x, y, z) = (0, 1, 2, 3);
    let mut k = Matrix::zeros(4);
    let mut put = |i: usize, j: usize, v: f64| (k.a[4 * i + j], k.a[4 * j + i]) = (v, v);
    put(w, w, g[0][0] + g[1][1] + g[2][2]);
    put(x, x, g[0][0] - g[1][1] - g[2][2]);
    put(y, y, g[1][1] - g[0][0] - g[2][2]);
    put(z, z, g[2][2] - g[0][0] - g[1][1]);
    put(w, x, g[2][1] - g[1][2]);
    put(w, y, g[0][2] - g[2][0]);
    put(w, z, g[1][0] - g[0][1]);
    put(x, y, g[0][1] + g[1][0]);
    put(x, z, g[0][2] + g[2][0]);
    put(y, z, g[1][2] + g[2][1]);
    let mut l = eigh(&k).0;
    l.sort_by(|a, b| b.total_cmp(a));
    thread_local!(static STOPS: (Vec<f64>, Vec<f64>) = gauss_legendre(48));
    // The far pair's share is s^2, and hardly any of it is had where the near one is much the better.
    let most = (40.0 / (l[0] - l[2]).max(40.0)).sqrt();
    let sum: f64 = STOPS.with(|(at, by)| at.iter().zip(by).map(|(p, h)| {
        let s = 0.5 * most * (p + 1.0);
        let far = s * s;
        h * most * s * (-far * (l[0] - l[2])).exp() * round(0.5 * (1.0 - far) * (l[0] - l[1])) * round(0.5 * far * (l[2] - l[3]))
    }).sum());
    l[0] + sum.ln()
}

/// Springs that let a molecule turn from its rest by a fifth of a radian about its lightest axis and no more, as how fast they
/// alone would swing it, kelvin.
///
/// Turned further, its waves' field takes the turn for a stretch of its bonds and three stops do not follow the way; held
/// much tighter, a free one's rings hardly ever lie as a held one's do. A water at 280 K comes out the same from 600 K to 1600.
pub fn springs(surface: &Surface, kelvin: f64) -> f64 {
    const FAR: f64 = 0.04;
    let light = Waves::of(surface).heavy(surface).into_iter().filter(|i| *i > 1.0).fold(f64::INFINITY, f64::min);
    // A swing's <x^2> falls as its springs are stiffer.
    let far = |w: f64| 0.5 / (w * K_B * light) / (0.5 * w / kelvin).tanh();
    let (mut soft, mut hard) = (1e-3, 1e6);
    for _ in 0..60 {
        let w = (soft * hard as f64).sqrt();
        *(if far(w) > FAR { &mut soft } else { &mut hard }) = w;
    }
    hard
}

/// What a molecule's free energy is beyond [`Waves::free`], kcal/mol, and its error, by way of `springs` ([`springs`]).
pub fn beyond(surface: &Surface, kelvin: f64, springs: f64, way: Way) -> Result<(f64, f64), String> {
    let atoms = surface.own.atoms;
    if atoms == 1 {
        return Ok((0.0, 0.0));
    }
    let masses = &surface.masses;
    let whole: f64 = masses.iter().sum();
    let hot = K_B * kelvin;
    let shape = &surface.own.shape;
    let middle: [f64; 3] = std::array::from_fn(|k| shape.iter().zip(masses).map(|(x, m)| m * x[k]).sum::<f64>() / whole);
    let rest: Vec<[f64; 3]> = shape.iter().map(|x| std::array::from_fn(|k| x[k] - middle[k])).collect();
    let (waves, pull) = (Waves::of(surface), super::boiling::field(surface));
    let hold = (springs * K_B).powi(2);
    let spread = |blocks: &[f64]| {
        let n = blocks.len() as f64;
        let m = blocks.iter().sum::<f64>() / n;
        (m, (blocks.iter().map(|b| (b - m).powi(2)).sum::<f64>() / (n * (n - 1.0))).sqrt())
    };
    let run = |vessels: Vec<Vessel>, of: &(dyn Fn(&Vessel) -> f64 + Sync)| -> Result<Vec<Vec<f64>>, String> {
        let mut all = Boxes { surface, engine: &Nothing, boxes: vessels, pace: Pace::default(), spent: [0.0; 3], still: false };
        all.begin(f64::INFINITY, 1);
        let steps = |ps: f64| (1000.0 * ps / all.covers()).round() as usize;
        let (settle, keep) = (steps(way.settle), steps(way.keep));
        // Neighbouring steps are the same thing twice: every tenth is heard.
        const EVERY: usize = 10;
        let mut heard = vec![Vec::with_capacity(keep / EVERY); all.boxes.len()];
        for i in 0..settle + keep {
            all.step();
            if i % EVERY == 0 {
                if all.boxes.iter().any(|b| !b.holds(surface)) {
                    return Err("the molecule came apart".into());
                }
                if i >= settle {
                    super::shared(&all.boxes, of).into_iter().zip(&mut heard).for_each(|(x, h)| h.push(x));
                }
            }
        }
        Ok(heard)
    };
    let fifths = |h: &Vec<f64>| h.chunks_exact((h.len() / 5).max(1)).map(|c| c.iter().sum::<f64>() / c.len() as f64).collect::<Vec<f64>>();

    // From the waves to the molecule, the springs on all the way: Gauss's three stops.
    let off = 0.5 * 0.6f64.sqrt();
    let stops = [(0.5 - off, 5.0 / 18.0), (0.5, 8.0 / 18.0), (0.5 + off, 5.0 / 18.0)];
    let held = (0..3 * way.boxes).map(|i| {
        let mut v = Vessel::placed(surface, rest.clone(), f64::INFINITY, kelvin, Stream::at(way.seed, i as u128, 2, Purpose::Velocities));
        v.tie = Some(Arc::new(Tie { share: stops[i % 3].0, rest: rest.clone(), pull: pull.clone(), hold }));
        v
    }).collect();
    let heard = run(held, &|v| v.over_tie())?;
    let (mut way_there, mut error) = (0.0, 0.0);
    for (k, (_, by)) in stops.iter().enumerate() {
        let (m, e) = spread(&heard.iter().skip(k).step_by(3).flat_map(fifths).collect::<Vec<_>>());
        way_there += by * m * KCAL;
        error += (by * e * KCAL).powi(2);
    }

    // The springs off: a free molecule's rings, each over every place and turn.
    let free = (0..way.boxes).map(|i| Vessel::new(surface, 1, f64::INFINITY, kelvin, way.seed + 1, i as u64)).collect();
    let still: f64 = rest.iter().zip(masses).map(|(x, m)| m * x.iter().map(|x| x * x).sum::<f64>()).sum();
    let heard = run(free, &|v| {
        let ring = v.whole();
        let mean: Vec<[f64; 3]> = (0..atoms).map(|a| std::array::from_fn(|k| ring.iter().map(|x| x[a][k]).sum::<f64>() / ring.len() as f64)).collect();
        let c: [f64; 3] = std::array::from_fn(|k| mean.iter().zip(masses).map(|(x, m)| m * x[k]).sum::<f64>() / whole);
        let size: f64 = ring.iter().map(|x| x.iter().zip(masses).map(|(x, m)| m * (0..3).map(|k| (x[k] - c[k]).powi(2)).sum::<f64>()).sum::<f64>()).sum::<f64>() / ring.len() as f64;
        let mut g = [[0.0; 3]; 3];
        for ((x, r), m) in mean.iter().zip(&rest).zip(masses) {
            (0..3).for_each(|i| (0..3).for_each(|j| g[i][j] += hold / hot * m * r[i] * (x[j] - c[j])));
        }
        (turned(g) - 0.5 * hold / hot * (size + still)).exp()
    })?;
    let (m, e) = spread(&heard.iter().flat_map(fifths).collect::<Vec<_>>());
    // Every place, for a molecule to a cubic bohr: the density leaves what `Waves::free` says as it leaves this.
    let place = 1.5 * (2.0 * PI * hot / (hold * whole)).ln();
    let off = R * kelvin * (m.ln() + place);
    error += (R * kelvin * e / m).powi(2);

    let p = beads(kelvin).0;
    let stiff: Vec<f64> = waves.kelvins.iter().map(|w| w.hypot(springs)).chain((waves.kelvins.len()..3 * atoms).map(|_| springs)).collect();
    let own = |w: &[f64]| [&[0.0; 3], w].concat();
    let few = super::crystal::swinging(&own(&waves.kelvins), kelvin) - swinging_by(&own(&waves.kelvins), kelvin, p);
    let is = swinging_by(&own(&stiff), kelvin, p) + few + way_there + off;
    Ok((is - waves.free(surface, kelvin, 1.0, 1.0), error.sqrt()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> Surface {
        Surface::read(include_str!("../../runs/e8f/hogg/simulation/trial/pc-water/small-0.surface")).expect("a surface")
    }

    /// The mean over every turn, by turns drawn at random; and by hand where only one axis pulls.
    #[test]
    fn every_turn_is_gone_over() {
        let mut stream = Stream::at(1, 2, 3, Purpose::Teaching);
        for size in [0.3, 1.5] {
            let g: [[f64; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| size * stream.normal()));
            let many = 400_000;
            let mean = (0..many).map(|_| {
                let q: [f64; 4] = std::array::from_fn(|_| stream.normal());
                let l = q.iter().map(|x| x * x).sum::<f64>().sqrt();
                let q = crate::math::Quat { w: q[0] / l, v: crate::math::Vec3 { x: q[1] / l, y: q[2] / l, z: q[3] / l } };
                let axis = |j: usize| {
                    let e = |k: usize| if k == j { 1.0 } else { 0.0 };
                    let v = q.rotate(crate::math::Vec3 { x: e(0), y: e(1), z: e(2) });
                    [v.x, v.y, v.z]
                };
                let r: [[f64; 3]; 3] = std::array::from_fn(axis);
                (0..3).map(|i| (0..3).map(|j| g[i][j] * r[j][i]).sum::<f64>()).sum::<f64>().exp()
            }).sum::<f64>() / many as f64;
            println!("{size}: {:.4} for {:.4}", turned(g), mean.ln());
            assert!((turned(g) - mean.ln()).abs() < 0.02);
        }
        for x in [0.01f64, 2.0, 30.0, 500.0] {
            let want = x + ((1.0 - (-2.0 * x).exp()) / (2.0 * x)).ln();
            assert!((turned([[0.0, x, 0.0], [0.0; 3], [0.0; 3]]) - want).abs() < 1e-7, "{x}");
        }
    }

    /// What a water is beyond its waves has nothing to do with the springs that held it on the way, and is what its
    /// levels say, counted on a grid of its two bonds and its angle (`runs/substances/water/crystals/lone-levels.py`,
    /// 30 by 30 by 20 points): 12.6778 kcal/mol where its waves have 12.9005, not turning.
    #[test]
    fn a_waters_levels_and_any_springs() {
        let s = water();
        let t = 280.0;
        let usual = springs(&s, t);
        let said: Vec<(f64, f64)> = [0.8, 1.4].iter().map(|by| {
            let clock = std::time::Instant::now();
            let got = beyond(&s, t, by * usual, Way { boxes: 8, settle: 0.5, keep: 15.0, seed: 5 }).expect("a water that holds");
            println!("springs of {:.0} K: {:.4} +- {:.4} kcal/mol; {:.0} s", by * usual, got.0, got.1, clock.elapsed().as_secs_f64());
            got
        }).collect();
        assert!(usual > 500.0 && usual < 1500.0, "{usual}");
        for (is, error) in said {
            // A hundredth for its turning, which the count leaves out.
            assert!(error < 0.02 && (is + 0.2227).abs() < 0.01 + 3.0 * error, "{is} {error}");
        }
    }

    /// Held by its springs and half by its waves' field, with no bath at all, a ring keeps what it has, and in steps half as long
    /// four times as well: the springs' pull is the slope of their energy. (What comes of the whole way hardly minds if it
    /// is not: a tenth off the pull and not off the energy passes the other tests.)
    #[test]
    fn a_held_one_keeps_what_it_has() {
        let s = water();
        let t = 280.0;
        let kept = [1.0, 0.5].map(|by| {
            let mut v = Vessel::placed(&s, s.own.shape.clone(), f64::INFINITY, t, Stream::at(4, 4, 2, Purpose::Velocities));
            v.tie = Some(Arc::new(Tie { share: 0.5, rest: s.own.shape.clone(), pull: super::super::boiling::field(&s), hold: (4000.0 * K_B).powi(2) }));
            let mut all = Boxes { surface: &s, engine: &Nothing, boxes: vec![v], pace: Pace::default(), spent: [0.0; 3], still: false };
            all.begin(f64::INFINITY, 1);
            (0..300).for_each(|_| all.step());
            all.still = true;
            all.pace.step *= by;
            let begun = all.boxes[0].kept();
            (0..(300.0 / by) as usize).map(|_| { all.step(); (all.boxes[0].kept() - begun).abs() }).fold(0.0f64, f64::max) / all.boxes[0].beads as f64 * KCAL
        });
        println!("kept to {kept:.4?} kcal/mol");
        assert!(kept[0] < 1.0 && kept[1] < 0.35 * kept[0], "{kept:?}");
    }

    /// Two atoms, on a line as two always are, with their turning: the levels of every turn, counted on a grid.
    #[test]
    fn two_atoms_as_their_levels() {
        let mut s = water();
        // A bond as deep and as wide as a hydroxyl's.
        let (deep, wide, at) = (0.17, 1.2, 1.83);
        let solves: Vec<super::super::own::Lone> = (0..60).map(|i| {
            let r = 1.25 + 0.032 * i as f64;
            let e = (-wide * (r - at) as f64).exp();
            let f = -2.0 * deep * wide * (1.0 - e) * e;
            super::super::own::Lone { at: vec![[0.0; 3], [r, 0.0, 0.0]], energy: deep * (1.0 - e).powi(2), forces: vec![[-f, 0.0, 0.0], [f, 0.0, 0.0]] }
        }).collect();
        s.own = super::super::own::Own::fit_any(&[0, 1], &[(0, 1)], &solves).expect("a fit").0;
        s.molecule = vec![0, 1];
        s.masses.truncate(2);
        let t = 280.0;
        let waves = Waves::of(&s);
        assert!(waves.line && waves.kelvins.len() == 1);

        let heavy = s.masses[0] * s.masses[1] / (s.masses[0] + s.masses[1]);
        let (n, from, step) = (150, 1.2, 0.013);
        let own: Vec<f64> = (0..n).map(|i| s.own.answer(&[[0.0; 3], [from + step * i as f64, 0.0, 0.0]], &mut [[0.0; 3]; 2])).collect();
        let kt = K_B * t;
        let mut sum = 0.0;
        for j in 0..30 {
            let mut h = Matrix::zeros(n);
            for a in 0..n {
                for b in 0..n {
                    let d = a as f64 - b as f64;
                    let moves = if a == b { PI * PI / 3.0 } else { 2.0 * if (a + b) % 2 == 0 { 1.0 } else { -1.0 } / (d * d) };
                    h.a[a * n + b] = moves / (2.0 * heavy * step * step);
                }
                h.a[a * n + a] += own[a] + (j * (j + 1)) as f64 / (2.0 * heavy * (from + step * a as f64).powi(2));
            }
            sum += (2 * j + 1) as f64 * eigh(&h).0.iter().map(|e| (-e / kt).exp()).sum::<f64>();
        }
        let whole: f64 = s.masses.iter().sum();
        let want = -R * t * (sum.ln() + 1.5 * (whole * kt / (2.0 * PI)).ln()) - waves.free(&s, t, 1.0, 1.0);
        let clock = std::time::Instant::now();
        let (is, error) = beyond(&s, t, springs(&s, t), Way { boxes: 8, settle: 0.5, keep: 15.0, seed: 6 }).expect("two atoms that hold");
        println!("{:.0} K, springs {:.0}: {is:.4} +- {error:.4} for {want:.4} kcal/mol; {:.0} s", waves.kelvins[0], springs(&s, t), clock.elapsed().as_secs_f64());
        assert!(error < 0.012 && (is - want).abs() < 0.003 + 3.0 * error);
    }
}
