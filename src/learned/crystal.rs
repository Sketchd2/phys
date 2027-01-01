//! A crystal on the stored surface: given an arrangement near enough, where its atoms and its box's three
//! sides come to rest, what holds it together there, and whether it holds at all (its waves).
//!
//! What a crystal's free energy is made of is here: its still energy, its waves, which are the whole of the rest
//! where the swings are small, and what it is beyond them ([`beyond`]). Which crystal is not found: it is given (`runs/substances/water/crystals`).

use super::free::{KCAL, R};
use super::ring::{Boxes, Pace, Tie, Vessel};
use super::{shared, Answer, Arrangement, Between, Surface};
use crate::electrons::linalg::{eigh, Matrix};
use crate::rng::{Purpose, Stream};

/// Everything a surface says of an arrangement, the molecules' own energies in it, with what is
/// between them but for charges and walls said by `net`.
pub fn whole(surface: &Surface, net: &(dyn Fn(&Arrangement) -> Answer + Sync), a: &Arrangement) -> Answer {
    let mut out = net(a);
    out.add(&surface.charges.answer(a));
    out.add(&surface.walls.answer(a, surface.own.atoms));
    let atoms = surface.own.atoms;
    for (x, f) in a.at.chunks_exact(atoms).zip(out.forces.chunks_exact_mut(atoms)) {
        let mut own = vec![[0.0; 3]; atoms];
        out.energy += surface.own.answer(x, &mut own);
        f.iter_mut().zip(&own).for_each(|(f, o)| (0..3).for_each(|k| f[k] += o[k]));
    }
    out
}

/// An arrangement with its box's sides grown by `by` (logarithms), every atom's place with them.
fn grown(a: &Arrangement, by: [f64; 3]) -> Arrangement {
    if !a.square() {
        return slid(a, by, [0.0; 3]);
    }
    let of: [f64; 3] = std::array::from_fn(|k| a.box_of()[k] * by[k].exp());
    let (edge, sides) = super::sides(of);
    Arrangement { edge, sides, lean: a.lean, kinds: a.kinds.clone(), at: a.at.iter().map(|x| std::array::from_fn(|k| x[k] * by[k].exp())).collect() }
}

/// The same with the planes slid over each other too: `over` is how far x goes for each step along y, and x and y for each along z.
/// Six ways are all there are, for the other three only turn the whole; and sliding changes no room. The box is not brought to its
/// standard form, so that a small step is a small change.
fn slid(a: &Arrangement, by: [f64; 3], over: [f64; 3]) -> Arrangement {
    let g = by.map(f64::exp);
    let go = |x: [f64; 3]| [x[0] * g[0] + over[0] * x[1] + over[1] * x[2], x[1] * g[1] + over[2] * x[2], x[2] * g[2]];
    let [_, b, c] = a.rows().map(go);
    let (edge, sides) = super::sides(std::array::from_fn(|k| a.box_of()[k] * g[k]));
    Arrangement { edge, sides, lean: [b[0], c[0], c[1]].map(|x| x / edge), kinds: a.kinds.clone(), at: a.at.iter().map(|x| go(*x)).collect() }
}

/// Where the atoms and the three sides come to rest under no pressure, or, `held`, the atoms and the sides' shares of a box that keeps its room, the energy there (hartree, above molecules at rest
/// by themselves), and the hardest push left, hartree/bohr. By the last steps' curvature (L-BFGS). A square box stays square, for its corners
/// are held; [`still_leaning`] lets them give.
pub fn still(of: &(dyn Fn(&Arrangement) -> Answer + Sync), from: &Arrangement, held: bool, gentle: f64) -> (Arrangement, f64, f64) {
    rest(of, from, held, !from.square(), gentle)
}

/// The same with the box's corners free as well. What comes back is in its standard form ([`Arrangement::standard`]). A push that a crystal's own
/// likeness makes nothing is not found: from exactly square corners, of a crystal that is even about them, they stay so.
pub fn still_leaning(of: &(dyn Fn(&Arrangement) -> Answer + Sync), from: &Arrangement, held: bool, gentle: f64) -> (Arrangement, f64, f64) {
    rest(of, from, held, true, gentle)
}

fn rest(of: &(dyn Fn(&Arrangement) -> Answer + Sync), from: &Arrangement, held: bool, corners: bool, gentle: f64) -> (Arrangement, f64, f64) {
    const REMEMBERED: usize = 20;
    const MOST: usize = 2000;
    let n = from.at.len();
    // The sides count as places of about the crystal's own size.
    let size = from.edge;
    let slopes = |a: &Arrangement| -> (f64, Vec<f64>) {
        const H: f64 = 1e-4;
        let mut asked = vec![a.clone()];
        (0..3).for_each(|k| [H, -H].iter().for_each(|h| asked.push(grown(a, std::array::from_fn(|j| if j == k { *h } else { 0.0 })))));
        if corners {
            (0..3).for_each(|k| [H, -H].iter().for_each(|h| asked.push(slid(a, [0.0; 3], std::array::from_fn(|j| if j == k { *h } else { 0.0 })))));
        }
        let said = shared(&asked, |a| of(a));
        let mut g: Vec<f64> = said[0].forces.iter().flatten().map(|f| -f).collect();
        (0..3).for_each(|k| g.push((said[1 + 2 * k].energy - said[2 + 2 * k].energy) / (2.0 * H) / size));
        if held {
            let mean = g[3 * n..].iter().sum::<f64>() / 3.0;
            g[3 * n..].iter_mut().for_each(|g| *g -= mean);
        }
        if corners {
            (3..6).for_each(|k| g.push((said[1 + 2 * k].energy - said[2 + 2 * k].energy) / (2.0 * H) / size));
        }
        (said[0].energy, g)
    };
    let moved = |a: &Arrangement, step: &[f64]| -> Arrangement {
        let mut b = a.clone();
        b.at.iter_mut().zip(step.chunks_exact(3)).for_each(|(x, s)| (0..3).for_each(|k| x[k] += s[k]));
        let by = std::array::from_fn(|k| step[3 * n + k] / size);
        if corners { slid(&b, by, std::array::from_fn(|k| step[3 * n + 3 + k] / size)) } else { grown(&b, by) }
    };
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut a = from.clone();
    let (mut e, mut g) = slopes(&a);
    let mut past: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    let hardest = |g: &[f64]| g.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    for _ in 0..MOST {
        if hardest(&g) < gentle {
            break;
        }
        let mut d = g.clone();
        let mut shares = Vec::new();
        for (s, y) in past.iter().rev() {
            let c = dot(s, &d) / dot(s, y);
            d.iter_mut().zip(y).for_each(|(d, y)| *d -= c * y);
            shares.push(c);
        }
        let scale = past.last().map_or(1.0, |(s, y)| dot(s, y) / dot(y, y));
        d.iter_mut().for_each(|d| *d *= scale);
        for ((s, y), c) in past.iter().zip(shares.iter().rev()) {
            let b = dot(y, &d) / dot(s, y);
            d.iter_mut().zip(s).for_each(|(d, s)| *d += (c - b) * s);
        }
        // No atom further than a tenth of a bohr at once, and downhill.
        let far = hardest(&d);
        let mut by = -(0.1 / far).min(1.0);
        if dot(&d, &g) <= 0.0 {
            past.clear();
            d = g.clone();
            by = -(0.1 / hardest(&g)).min(1.0);
        }
        let mut done = false;
        for _ in 0..12 {
            let step: Vec<f64> = d.iter().map(|d| by * d).collect();
            let b = moved(&a, &step);
            let (e2, g2) = slopes(&b);
            if e2 <= e + 1e-4 * dot(&step, &g) + 1e-13 * e.abs() {
                let y: Vec<f64> = g2.iter().zip(&g).map(|(a, b)| a - b).collect();
                if dot(&step, &y) > 1e-14 {
                    past.push((step, y));
                    if past.len() > REMEMBERED {
                        past.remove(0);
                    }
                }
                (a, e, g, done) = (b, e2, g2, true);
                break;
            }
            by *= 0.4;
        }
        if !done {
            if past.is_empty() {
                break;
            }
            past.clear();
        }
    }
    (if corners { a.standard() } else { a }, e, hardest(&g))
}

/// The crystal's waves where the box repeats them, kelvin, lowest first; one that grows and does not swing is below
/// nothing; and how each atom moves in it, a column a wave, by the root of its mass. The three lowest in size are the whole's moving.
pub fn waves(of: &(dyn Fn(&Arrangement) -> Answer + Sync), a: &Arrangement, masses: &[f64]) -> (Vec<f64>, Matrix) {
    const H: f64 = 5e-3;
    let n = 3 * a.at.len();
    let mass = |i: usize| masses[i / 3 % masses.len()];
    let rows = shared(&(0..n).collect::<Vec<_>>(), |&i| {
        let pull = |h: f64| {
            let mut b = a.clone();
            b.at[i / 3][i % 3] += h;
            of(&b).forces
        };
        let (up, down) = (pull(H), pull(-H));
        (0..n).map(|j| (down[j / 3][j % 3] - up[j / 3][j % 3]) / (2.0 * H) / (mass(i) * mass(j)).sqrt()).collect::<Vec<f64>>()
    });
    let mut m = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            m.a[i * n + j] = 0.5 * (rows[i][j] + rows[j][i]);
        }
    }
    let (w, by) = eigh(&m);
    (w.into_iter().map(|w| w.signum() * w.abs().sqrt() / crate::liquid::K_B).collect(), by)
}

/// The crystal as it may be met at a temperature: every wave swung as far as chance has it, its rest included.
pub fn swung(a: &Arrangement, waves: &(Vec<f64>, Matrix), masses: &[f64], kelvin: f64, stream: &mut Stream) -> Arrangement {
    let n = waves.0.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|a, b| waves.0[*a].abs().total_cmp(&waves.0[*b].abs()));
    let mut out = a.clone();
    for &k in &order[3..] {
        let w = waves.0[k];
        assert!(w > 0.0, "a crystal that does not hold is not met");
        // <x^2> = 1 / (2 m w tanh(w / 2T)), w an energy.
        let far = (0.5 / (w * crate::liquid::K_B) / (0.5 * w / kelvin).tanh()).sqrt() * stream.normal();
        for i in 0..n {
            out.at[i / 3][i % 3] += far * waves.1.a[i * n + k] / masses[i / 3 % masses.len()].sqrt();
        }
    }
    out
}

/// The free energy of waves that swing by themselves, kcal/mol: `sum (w/2 + T ln(1 - e^(-w/T)))`, the whole's three left out.
pub fn swinging(kelvins: &[f64], t: f64) -> f64 {
    let mut w: Vec<f64> = kelvins.to_vec();
    w.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
    w[3..].iter().map(|w| 0.5 * w + t * (1.0 - (-w / t).exp()).ln()).sum::<f64>() * R
}

/// The same of rings of `beads` places for each nucleus instead of true quantum ones, which is what the runs have.
pub fn swinging_by(kelvins: &[f64], t: f64, beads: usize) -> f64 {
    let mut w: Vec<f64> = kelvins.to_vec();
    w.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
    let stiff = beads as f64 * t;
    let ring: Vec<f64> = (0..beads).map(|k| 2.0 * stiff * (std::f64::consts::PI * k as f64 / beads as f64).sin()).collect();
    w[3..].iter().map(|w| ring.iter().map(|r| 0.5 * t * ((r * r + w * w) / (stiff * stiff)).ln()).sum::<f64>()).sum::<f64>() * R
}

/// The field of a crystal's waves about its rest, hartree/bohr^2: what [`waves`] was found from, less the whole's moving.
pub fn field(waves: &(Vec<f64>, Matrix), masses: &[f64]) -> Matrix {
    let n = waves.0.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|a, b| waves.0[*a].abs().total_cmp(&waves.0[*b].abs()));
    let mut still = vec![false; n];
    order[..3].iter().for_each(|k| still[*k] = true);
    let root = |i: usize| masses[i / 3 % masses.len()].sqrt();
    let rows = shared(&(0..n).collect::<Vec<_>>(), |&i| {
        let mut row = vec![0.0; n];
        for k in (0..n).filter(|k| !still[*k]) {
            let w = waves.0[k] * crate::liquid::K_B;
            let of = w * w.abs() * waves.1.a[i * n + k] * root(i);
            row.iter_mut().enumerate().for_each(|(j, r)| *r += of * waves.1.a[j * n + k]);
        }
        row.iter_mut().enumerate().for_each(|(j, r)| *r *= root(j));
        row
    });
    let mut out = Matrix::zeros(n);
    rows.iter().enumerate().for_each(|(i, r)| out.a[i * n..][..n].copy_from_slice(r));
    out
}

/// How a crystal is carried from its waves to itself.
#[derive(Debug, Clone, Copy)]
pub struct Way {
    /// Boxes at each stop, and the picoseconds each settles and is then heard for.
    pub boxes: usize,
    pub settle: f64,
    pub keep: f64,
    pub seed: u64,
}

/// What a crystal's free energy is beyond its still energy and its waves', kcal/mol of the whole box, and its error; and
/// how it lies at each stop by the way, which only ever falls. `rest` is at rest and `waves` its own; `kelvin` its temperature.
///
/// The nuclei are held by the waves' field, by degrees given up for the surface, and what the two differ by is
/// heard at Gauss's three stops. The rings are the runs' own, as many beads and as few of them asked about between molecules: what they
/// leave out is left out of the liquid too.
pub fn beyond(surface: &Surface, engine: &dyn Between, rest: &Arrangement, still: f64, waves: &(Vec<f64>, Matrix), kelvin: f64, way: Way) -> Result<(f64, f64, [(f64, f64); 3]), String> {
    let off = 0.5 * 0.6f64.sqrt();
    let stops = [(0.5 - off, 5.0 / 18.0), (0.5, 8.0 / 18.0), (0.5 + off, 5.0 / 18.0)];
    let pull = field(waves, &surface.masses);
    let vessels = (0..3 * way.boxes).map(|i| {
        let stream = Stream::at(way.seed, i as u128, 1, Purpose::Velocities);
        let mut v = Vessel::placed(surface, rest.at.clone(), rest.edge, kelvin, stream);
        (v.sides, v.lean) = (rest.sides, rest.lean);
        v.tie = Some(std::sync::Arc::new(Tie { share: stops[i % 3].0, rest: rest.at.clone(), pull: pull.clone(), hold: 0.0 }));
        v
    }).collect();
    let mut all = Boxes { surface, engine, boxes: vessels, pace: Pace::default(), spent: [0.0; 3], still: false };
    // They are at rest already: only the forces are taken in.
    all.begin(f64::INFINITY, 1);
    let steps = |ps: f64| (1000.0 * ps / all.covers()).round() as usize;
    let (settle, keep) = (steps(way.settle), steps(way.keep));
    let mut heard = vec![Vec::with_capacity(keep); all.boxes.len()];
    for i in 0..settle + keep {
        all.step();
        if i % 50 == 0 && all.boxes.iter().any(|b| !b.holds(surface)) {
            return Err("a molecule of the crystal came apart".into());
        }
        if i >= settle {
            all.boxes.iter().zip(&mut heard).for_each(|(b, h)| h.push(b.over_tie() - still));
        }
    }
    // A stop's error by blocks of a fifth of a box's time, over all its boxes.
    let at: [(f64, f64); 3] = std::array::from_fn(|k| {
        let blocks: Vec<f64> = heard.iter().skip(k).step_by(3).flat_map(|h| h.chunks_exact((h.len() / 5).max(1)).map(|c| c.iter().sum::<f64>() / c.len() as f64 * KCAL)).collect();
        let n = blocks.len() as f64;
        let m = blocks.iter().sum::<f64>() / n;
        (m, (blocks.iter().map(|b| (b - m).powi(2)).sum::<f64>() / (n * (n - 1.0))).sqrt())
    });
    let sum = |of: fn(&(f64, f64)) -> f64, by: f64| at.iter().zip(&stops).map(|(a, s)| (s.1 * of(a)).powf(by)).sum::<f64>();
    Ok((sum(|a| a.0, 1.0), sum(|a| a.1, 2.0).sqrt(), at))
}

/// The program: `SURFACE CRYSTAL.txt OUT.txt [A.large]` brings each arrangement of a file to rest and says what it is there; `hear ..` is [`super::freezing::hear`].
pub fn run(args: Vec<String>) {
    if args.first().is_some_and(|a| a == "hear") {
        return super::freezing::hear(&args[1..]);
    }
    let [surface, given, out, large @ ..] = &args[..] else { panic!("phys-crystal SURFACE CRYSTAL.txt OUT.txt [A.large]") };
    let read = |f: &str| std::fs::read_to_string(f).unwrap_or_else(|e| panic!("{f}: {e}"));
    let surface = Surface::read(&read(surface)).expect("a surface");
    let large = large.first().map(|f| super::large::Large::read(&read(f)).expect("a large network"));
    let net = |a: &Arrangement| match &large {
        Some(l) => l.answer(a),
        None => surface.network.answer(a),
    };
    let of = |a: &Arrangement| whole(&surface, &net, a);
    let grams = surface.masses.iter().sum::<f64>() / super::run::GRAM;
    let mut text = String::new();
    for (name, a) in super::teach::arrangements(&surface, &read(given)).expect("arrangements") {
        let clock = std::time::Instant::now();
        let (b, e, left) = still(&of, &a, false, 2e-5);
        let molecules = (b.at.len() / surface.own.atoms) as f64;
        println!(
            "{name}: {:.3} kcal/mol a molecule below molecules at rest apart; {:.4} g/cm3, sides {:.4} {:.4} {:.4} A; hardest push left {left:.1e}; {:.0} s",
            -e * KCAL / molecules,
            molecules * grams / (b.edge * super::run::CM).powi(3),
            b.box_of()[0] * 0.529177210903,
            b.box_of()[1] * 0.529177210903,
            b.box_of()[2] * 0.529177210903,
            clock.elapsed().as_secs_f64()
        );
        let (w, by) = waves(&of, &b, &surface.masses);
        let real = {
            let mut w = w.clone();
            w.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
            w.split_off(3)
        };
        let least = real.iter().copied().fold(f64::INFINITY, f64::min);
        println!("  its waves: lowest {least:.0} K, highest {:.0}; {}", w[w.len() - 1], if least > 0.0 { format!("at rest they hold {:.3} kcal/mol a molecule", swinging(&w, 1e-3) / molecules) } else { "it does not hold: that one grows".into() });
        let mut put = |name: &str, b: &Arrangement| {
            text += &format!("box {name} {} {}\n", b.box_said(), b.at.len());
            b.at.iter().zip(b.kinds.iter()).for_each(|(x, k)| text += &format!("{} {:.8} {:.8} {:.8}\n", surface.elements[*k], x[0], x[1], x[2]));
        };
        put(&name, &b);
        // SWUNG=100,200 for the same met at those temperatures; GROWN=0.97,1.03 for each at boxes so many times as wide.
        let list = |v: &str| std::env::var(v).ok().map(|v| v.split(',').map(|x| x.parse::<f64>().expect("a number")).collect::<Vec<f64>>());
        if least > 0.0 {
            let held = (w, by);
            for (i, t) in list("SWUNG").unwrap_or_default().into_iter().enumerate() {
                for (j, g) in list("GROWN").unwrap_or(vec![1.0]).into_iter().enumerate() {
                    let mut stream = Stream::at(1, i as u128, j as u32, Purpose::Teaching);
                    let met = swung(&b, &held, &surface.masses, t, &mut stream);
                    // Molecules are carried whole.
                    let atoms = surface.own.atoms;
                    let at = met.at.chunks_exact(atoms).flat_map(|m| m.iter().map(|x| std::array::from_fn(|k| x[k] + (g - 1.0) * m[0][k])).collect::<Vec<[f64; 3]>>()).collect();
                    put(&format!("{name}t{t:.0}g{j}"), &Arrangement { edge: met.edge * g, at, ..met.clone() });
                }
            }
        }
        std::fs::write(out, &text).expect("the crystals at rest");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> Surface {
        Surface::read(include_str!("../../runs/e8f/hogg/simulation/trial/pc-water/small-0.surface")).expect("a surface")
    }

    /// Eight waters of ice come to rest where nothing pushes, the box's sides among it, with every wave
    /// swinging; and met at a temperature they hold about half its waves' energy over that.
    #[test]
    fn ice_comes_to_rest_and_holds() {
        let s = water();
        let of = |a: &Arrangement| whole(&s, &|a| s.network.answer(a), a);
        let ice = super::super::teach::arrangements(&s, include_str!("../../runs/substances/water/crystals/ice-8.txt")).expect("ice").remove(0).1;
        let (rest, e, left) = still(&of, &ice, false, 1e-5);
        assert!(left < 1e-5 && e < of(&ice).energy, "{left}");
        // The slope by each side, by itself.
        for k in 0..3 {
            let by = |h: f64| of(&grown(&rest, std::array::from_fn(|j| if j == k { h } else { 0.0 }))).energy;
            let push = (by(1e-3) - by(-1e-3)) / 2e-3;
            assert!(push.abs() < 3e-4, "side {k}: {push}");
        }
        // In a box that keeps its room the sides still find theirs: each is pushed as hard as the others.
        let wide = grown(&rest, [0.03, 0.02, 0.01]);
        let (kept, _, _) = still(&of, &wide, true, 1e-5);
        let push: Vec<f64> = (0..3).map(|k| {
            let by = |h: f64| of(&grown(&kept, std::array::from_fn(|j| if j == k { h } else { 0.0 }))).energy;
            (by(1e-3) - by(-1e-3)) / 2e-3
        }).collect();
        println!("kept at its room: pushes {push:?}");
        assert!((kept.edge / wide.edge - 1.0).abs() < 1e-6 && push[0] > 3e-3 && (push[1] - push[0]).abs() < 3e-4 && (push[2] - push[0]).abs() < 3e-4);
        let held = waves(&of, &rest, &s.masses);
        let mut w = held.0.clone();
        w.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
        println!("{:?} .. {:.0}; still {:.3} kcal/mol", &w[..5], w[71], e * KCAL / 8.0);
        assert!(w[2].abs() < 15.0 && w[3] > 40.0 && w[71] > 4000.0 && w[71] < 6000.0);
        // At a low temperature the swings are small enough for the waves to be all of it.
        let t = 20.0;
        let mut stream = Stream::at(3, 3, 3, Purpose::Teaching);
        let mean = (0..60).map(|_| of(&swung(&rest, &held, &s.masses, t, &mut stream)).energy - e).sum::<f64>() / 60.0;
        let want = w[3..].iter().map(|w| 0.25 * w * crate::liquid::K_B / (0.5 * w / t).tanh()).sum::<f64>();
        println!("met at {t} K: {:.3} over rest for {:.3} kcal/mol", mean * KCAL / 8.0, want * KCAL / 8.0);
        assert!((mean / want - 1.0).abs() < 0.12);
        // Waves by themselves: hot, each is T ln(w/T).
        let one = [0.0, 0.0, 0.0, 10.0];
        assert!((swinging(&one, 1e4) / (R * 1e4 * (10.0f64 / 1e4).ln()) - 1.0).abs() < 1e-3);
    }

    /// Two atoms' pull by how far apart they are, and nothing past `REACH`: enough to hold a crystal together.
    fn sticky(a: &Arrangement) -> Answer {
        const REACH: f64 = 14.0;
        let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; a.at.len()], stretch: 0.0 };
        for p in super::super::network::pairs(a, REACH) {
            let r = p.d.iter().map(|x| x * x).sum::<f64>().sqrt();
            // 6-12 about 5 bohr, brought to nothing with its slope at the reach.
            let (s, t) = ((5.0 / r).powi(6), 1.0 - (r / REACH).powi(2));
            let e = 0.01 * (s * s - 2.0 * s);
            let slope = 0.12 * (s - s * s) / r * t * t - e * 4.0 * t * r / (REACH * REACH);
            out.energy += e * t * t;
            out.stretch += slope * r;
            for x in 0..3 {
                out.forces[p.i][x] += slope * p.d[x] / r;
                out.forces[p.j][x] -= slope * p.d[x] / r;
            }
        }
        out
    }

    /// Close-packed layers, stacked by threes and by twos, in the square boxes of four atoms that show them and in the
    /// leaning ones of one atom and of two that are all they need: each comes to rest at the same energy and room an atom, from a
    /// start knocked askew, with its corners free. A square box asked with its corners held is where it always was.
    #[test]
    fn a_leaning_cell_rests_where_its_square_one_does() {
        let of = |a: &Arrangement| sticky(a);
        let (a, r3) = (4.95, 3f64.sqrt());
        let c = a * (8.0f64 / 3.0).sqrt();
        let e = a * 2f64.sqrt();
        let kinds = |n: usize| -> std::sync::Arc<[usize]> { vec![0; n].into() };
        let threes = [
            Arrangement::laid([[e, 0.0, 0.0], [0.0, e, 0.0], [0.0, 0.0, e]], kinds(4), &[[0.0; 3], [0.0, e / 2.0, e / 2.0], [e / 2.0, 0.0, e / 2.0], [e / 2.0, e / 2.0, 0.0]]),
            Arrangement::laid([[0.0, e / 2.0, e / 2.0], [e / 2.0, 0.0, e / 2.0], [e / 2.0, e / 2.0, 0.0]], kinds(1), &[[0.0; 3]]),
        ];
        let twos = [
            Arrangement::laid([[a, 0.0, 0.0], [0.0, a * r3, 0.0], [0.0, 0.0, c]], kinds(4), &[[0.0; 3], [a / 2.0, a * r3 / 2.0, 0.0], [0.0, a / r3, c / 2.0], [a / 2.0, a * r3 * 5.0 / 6.0, c / 2.0]]),
            Arrangement::laid([[a, 0.0, 0.0], [-a / 2.0, a * r3 / 2.0, 0.0], [0.0, 0.0, c]], kinds(2), &[[0.0; 3], [0.0, a / r3, c / 2.0]]),
        ];
        for (name, [square, slant]) in [("threes", threes), ("twos", twos)] {
            let each = |a: &Arrangement, e: f64| (e / a.at.len() as f64, a.edge.powi(3) / a.at.len() as f64);
            let (b, eb, left) = still(&of, &square, false, 1e-8);
            assert!(square.square() && b.square() && left < 1e-8);
            let want = each(&b, eb);
            let mut askew = slid(&slant, [0.03, -0.02, 0.04], [0.1, -0.07, 0.05]);
            askew.at.iter_mut().enumerate().for_each(|(i, x)| x[i % 3] += 0.1 * i as f64);
            let start = each(&askew, of(&askew).energy);
            let (c, ec, left) = still_leaning(&of, &askew, false, 1e-8);
            let got = each(&c, ec);
            println!("{name}: {want:.9?} square; {got:.9?} leaning, from {start:.5?}; {:.5?}, push {left:.1e}", c.rows());
            assert!(left < 1e-8 && !c.square());
            assert!((got.0 - want.0).abs() < 1e-9 && (got.1 - want.1).abs() < 1e-3 && start.0 - got.0 > 1e-4);
            // Held to its room the corners still find their way.
            let (d, ed, _) = still_leaning(&of, &askew, true, 1e-8);
            assert!((d.edge / askew.edge - 1.0).abs() < 1e-7 && ed >= ec && ed < of(&askew).energy);
        }
    }

    /// Rings of few places are the true ones' as there are more of them, and one place is a thing without quanta.
    #[test]
    fn rings_swing_as_waves_do() {
        let (w, t) = ([0.0, 0.0, 0.0, 300.0, 4900.0], 280.0);
        let true_one = swinging(&w, t);
        assert!((swinging_by(&w, t, 4000) - true_one).abs() < 1e-3);
        assert!((swinging_by(&w, t, 1) - R * t * ((300.0f64 / t).ln() + (4900.0f64 / t).ln())).abs() < 1e-9);
        assert!(swinging_by(&w, t, 34) < true_one && swinging_by(&w, t, 34) > true_one - 0.3);
    }

    /// Tied to the waves alone, rings of ice hold the energy that is known of them; and tied in part, with no bath at
    /// all, they keep what they have, so the forces are the slope of the energy that is heard.
    #[test]
    fn a_tied_crystal_is_what_it_is_tied_to() {
        let s = water();
        let of = |a: &Arrangement| whole(&s, &|a| s.network.answer(a), a);
        let ice = super::super::teach::arrangements(&s, include_str!("../../runs/substances/water/crystals/ice-8.txt")).expect("ice").remove(0).1;
        let (rest, _, _) = still(&of, &ice, false, 1e-5);
        let held = waves(&of, &rest, &s.masses);
        let pull = field(&held, &s.masses);
        let t = 280.0;
        let boxes = |share: f64, many: usize, bathed: bool| {
            let boxes = (0..many).map(|i| {
                let mut v = Vessel::placed(&s, rest.at.clone(), rest.edge, t, Stream::at(4, i as u128, 1, Purpose::Velocities));
                v.sides = rest.sides;
                v.tie = Some(std::sync::Arc::new(Tie { share, rest: rest.at.clone(), pull: pull.clone(), hold: 0.0 }));
                v
            }).collect();
            let mut all = Boxes { surface: &s, engine: &s.network, boxes, pace: Pace::default(), spent: [0.0; 3], still: !bathed };
            all.begin(f64::INFINITY, 1);
            all
        };
        let mut all = boxes(0.0, 8, true);
        (0..150).for_each(|_| all.step());
        let mut mean = 0.0;
        for _ in 0..350 {
            all.step();
            mean += all.boxes.iter().map(|b| b.tied()).sum::<f64>() / 8.0 / 350.0;
        }
        let beads = all.boxes[0].beads;
        let stiff = beads as f64 * t;
        let mut w = held.0.clone();
        w.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
        let want: f64 = w[3..].iter().map(|w| (0..beads).map(|k| 0.5 * w * w * t / ((2.0 * stiff * (std::f64::consts::PI * k as f64 / beads as f64).sin()).powi(2) + w * w)).sum::<f64>()).sum::<f64>() * R;
        println!("tied to the waves: {:.4} for {:.4} kcal/mol a molecule", mean * KCAL / 8.0, want / 8.0);
        assert!((mean * KCAL / want - 1.0).abs() < 0.008);

        // Warmed first, so that it has something to keep; and in steps half as long it keeps it four times as well.
        let kept = [1.0, 0.5].map(|by| {
            let mut all = boxes(0.5, 1, true);
            (0..150).for_each(|_| all.step());
            all.still = true;
            all.pace.step *= by;
            let begun = all.boxes[0].kept();
            (0..(150.0 / by) as usize).map(|_| { all.step(); (all.boxes[0].kept() - begun).abs() }).fold(0.0f64, f64::max) / beads as f64 * KCAL / 8.0
        });
        println!("kept to {kept:.4?} kcal/mol a molecule");
        assert!(kept[0] < 0.15 && kept[1] < 0.35 * kept[0], "{kept:?}");
    }

    /// What ice is has nothing to do with the field it is carried from: from its own waves, and from waves a
    /// tenth faster, the free energy is one; and what it is over the field falls all the way.
    #[test]
    fn the_way_from_the_waves_does_not_matter() {
        let s = water();
        let of = |a: &Arrangement| whole(&s, &|a| s.network.answer(a), a);
        let ice = super::super::teach::arrangements(&s, include_str!("../../runs/substances/water/crystals/ice-8.txt")).expect("ice").remove(0).1;
        let (rest, e, _) = still(&of, &ice, false, 1e-5);
        let own = waves(&of, &rest, &s.masses);
        let t = 280.0;
        let beads = super::super::ring::beads(t).0;
        let way = Way { boxes: 3, settle: 0.4, keep: 1.6, seed: 9 };
        let all: Vec<(f64, f64)> = [1.0, 1.1].iter().map(|by| {
            let w = (own.0.iter().map(|w| w * by).collect::<Vec<f64>>(), own.1.clone());
            let clock = std::time::Instant::now();
            let (over, error, at) = beyond(&s, &s.network, &rest, e, &w, t, way).expect("ice that holds");
            println!("waves {by} of its own: {:.4} by them and {:.4} +- {:.4} beyond, kcal/mol a molecule; at the stops {:?}; {:.0} s", swinging_by(&w.0, t, beads) / 8.0, over / 8.0, error / 8.0, at.map(|a| (a.0 / 8.0, a.1 / 8.0)), clock.elapsed().as_secs_f64());
            assert!(at[0].0 > at[1].0 - 2.0 * at[1].1 && at[1].0 > at[2].0 - 2.0 * at[2].1);
            ((swinging_by(&w.0, t, beads) + over) / 8.0, error / 8.0)
        }).collect();
        let error = all[0].1.hypot(all[1].1);
        println!("{:.4} for {:.4}, +- {error:.4}", all[1].0, all[0].0);
        assert!(error < 0.05 && (all[1].0 - all[0].0).abs() < 3.0 * error.max(0.01), "{all:?}");
    }
}
