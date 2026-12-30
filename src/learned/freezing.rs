//! Where a crystal and its liquid are in balance, and what melting takes.
//!
//! ```sh
//! cargo run --release --bin phys-crystal -- hear SURFACE CRYSTAL.txt HEARD.txt WAYS KELVIN,KELVIN,KELVIN [BOXES PS]
//! CRYSTAL=HEARD.txt cargo run --release --bin phys-properties -- SURFACE BARS RUNS...
//! ```
//!
//! **The crystal's side** is its still energy, its waves, and what it is beyond them ([`super::crystal::beyond`]), at three
//! sizes of its box; under a pressure it takes the size at which that and the pressure's work are least. **The liquid's**
//! is the gas's of the same molecules, their hold on each other (`Free::potential`), and what a molecule by itself is
//! beyond its waves ([`super::alone`]). Both are heard with rings of as many beads and counted from molecules at rest apart, so
//! what they differ by is what matters and what neither has is in neither.
//!
//! Where molecules can lie in more ways than one at the same places, all of them as good, the crystal has those ways to
//! itself: `WAYS`, a molecule, besides those that only change like atoms about. It is given with the crystal: one for
//! a crystal that is the same all through.

use super::free::{KCAL, R};
use super::{alone, crystal, Arrangement, Surface};
use crate::liquid::BAR_PER_HARTREE_PER_BOHR3;

/// A free energy that was heard, a molecule: kelvin, cubic bohrs, kcal/mol above one at rest by itself, and its error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Heard {
    pub kelvin: f64,
    pub room: f64,
    pub free: f64,
    pub error: f64,
}

/// A crystal's free energy at three temperatures or more, each at three sizes or more, and a lone molecule's beyond its waves at the same.
#[derive(Debug, Clone, Default)]
pub struct Solid {
    pub heard: Vec<Heard>,
    /// Kelvin, kcal/mol, its error.
    pub alone: Vec<[f64; 3]>,
    pub ways: f64,
    /// What else moves the crystal, kcal/mol a molecule, and its error: the electrons less the network.
    pub moved: [f64; 2],
}

/// A crystal and its liquid in balance: kelvin, what melting takes, kcal/mol, and the crystal's room, cubic bohrs a molecule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Melting {
    pub kelvin: f64,
    pub takes: f64,
    pub room: f64,
}

/// The parabola of least squares through points: `[c0, c1, c2]` about `x0`.
fn parabola(at: &[(f64, f64)], x0: f64, size: f64) -> [f64; 3] {
    let mut m = [[0.0; 4]; 3];
    for (x, y) in at {
        let z = (x - x0) / size;
        let p = [1.0, z, z * z];
        for i in 0..3 {
            (0..3).for_each(|j| m[i][j] += p[i] * p[j]);
            m[i][3] += p[i] * y;
        }
    }
    for i in 0..3 {
        let top = (i..3).max_by(|a, b| m[*a][i].abs().total_cmp(&m[*b][i].abs())).expect("a row");
        m.swap(i, top);
        for k in (0..3).filter(|k| *k != i) {
            let by = m[k][i] / m[i][i];
            (0..4).for_each(|j| m[k][j] -= by * m[i][j]);
        }
    }
    [m[0][3] / m[0][0], m[1][3] / m[1][1] / size, m[2][3] / m[2][2] / size / size]
}

impl Solid {
    pub fn read(text: &str) -> Result<Solid, String> {
        let mut out = Solid { ways: 1.0, ..Solid::default() };
        for line in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
            let mut words = line.split_whitespace();
            let what = words.next().expect("a word");
            let n: Vec<f64> = words.map(|w| w.parse().map_err(|e| format!("{line}: {e}"))).collect::<Result<_, _>>()?;
            match (what, &n[..]) {
                ("crystal", &[kelvin, room, free, error]) => out.heard.push(Heard { kelvin, room, free, error }),
                ("alone", &[t, value, error]) => out.alone.push([t, value, error]),
                ("ways", &[ways]) => out.ways = ways,
                ("moved", &[value, error]) => out.moved = [value, error],
                _ => return Err(format!("{line}: not a crystal's line")),
            }
        }
        if out.kelvins().len() < 3 {
            return Err("a crystal heard at fewer than three temperatures".into());
        }
        if let Some(t) = out.kelvins().iter().find(|t| out.heard.iter().filter(|h| h.kelvin == **t).count() < 3 || !out.alone.iter().any(|a| a[0] == **t)) {
            return Err(format!("{t} K: three sizes of the crystal and a molecule by itself are wanted"));
        }
        Ok(out)
    }

    pub fn kelvins(&self) -> Vec<f64> {
        let mut t: Vec<f64> = self.heard.iter().map(|h| h.kelvin).collect();
        t.sort_by(f64::total_cmp);
        t.dedup();
        t
    }

    /// The crystal's chemical potential at a temperature it was heard at, kcal/mol, less what a molecule by itself is beyond
    /// its waves, and its room.
    fn heard_at(&self, t: f64, bar: f64) -> Option<(f64, f64)> {
        let push = bar / BAR_PER_HARTREE_PER_BOHR3 * KCAL;
        let at: Vec<(f64, f64)> = self.heard.iter().filter(|h| h.kelvin == t).map(|h| (h.room, h.free + push * h.room)).collect();
        let (low, high) = at.iter().fold((f64::INFINITY, 0.0f64), |(a, b), x| (a.min(x.0), b.max(x.0)));
        let (middle, size) = (0.5 * (low + high), 0.5 * (high - low));
        let [a, b, c] = parabola(&at, middle, size);
        let off = -0.5 * b / c;
        // Outside of what was heard by more than half of that again is a guess and no answer.
        if c <= 0.0 || off.abs() > 2.0 * size {
            return None;
        }
        let alone = self.alone.iter().find(|a| a[0] == t)?;
        Some((a + 0.5 * b * off - R * t * self.ways.ln() + self.moved[0] - alone[1], middle + off))
    }

    /// The same at any temperature near those: over T it is all but a parabola in T.
    pub fn potential(&self, t: f64, bar: f64) -> Option<(f64, f64)> {
        let all = self.kelvins();
        let heard: Vec<(f64, f64)> = all.iter().map(|k| self.heard_at(*k, bar)).collect::<Option<_>>()?;
        let (x0, size) = (0.5 * (all[0] + all[all.len() - 1]), 0.5 * (all[all.len() - 1] - all[0]));
        let of = |which: &dyn Fn(&(f64, f64)) -> f64| {
            let [a, b, c] = parabola(&all.iter().copied().zip(heard.iter().map(which)).collect::<Vec<_>>(), x0, size);
            a + (b + c * (t - x0)) * (t - x0)
        };
        Some((of(&|x| x.0), of(&|x| x.1)))
    }

    /// Where it is in balance with a liquid whose chemical potential is given, between the coldest it was heard at less a tenth and the hottest and a tenth.
    pub fn melts(&self, bar: f64, liquid: &dyn Fn(f64) -> Option<f64>) -> Option<Melting> {
        let all = self.kelvins();
        let over = |t: f64| Some(liquid(t)? - self.potential(t, bar)?.0);
        const PLACES: usize = 40;
        let place = |i: usize| all[0] * 0.9 + (all[all.len() - 1] * 1.1 - all[0] * 0.9) * i as f64 / PLACES as f64;
        // The crystal is the better one below, the liquid above.
        let i = (0..PLACES).find(|i| matches!((over(place(*i)), over(place(i + 1))), (Some(a), Some(b)) if a >= 0.0 && b < 0.0))?;
        let (mut cold, mut hot) = (place(i), place(i + 1));
        while hot - cold > 1e-4 {
            let t = 0.5 * (cold + hot);
            if over(t)? >= 0.0 { cold = t } else { hot = t }
        }
        let t = 0.5 * (cold + hot);
        // H = -T^2 d(mu/T)/dT.
        const H: f64 = 2.0;
        let takes = -t * t * (over(t + H)? / (t + H) - over(t - H)? / (t - H)) / (2.0 * H);
        Some(Melting { kelvin: t, takes, room: self.potential(t, bar)?.1 })
    }

    /// The same heard again, as far off as its errors have it.
    pub fn again(&self, stream: &mut crate::rng::Stream) -> Solid {
        let mut out = self.clone();
        out.heard.iter_mut().for_each(|h| h.free += h.error * stream.normal());
        out.alone.iter_mut().for_each(|a| a[1] += a[2] * stream.normal());
        out.moved[0] += out.moved[1] * stream.normal();
        out
    }
}

/// How many turns of a molecule at rest put like atoms where like atoms were: one for a molecule that is its own only as it is.
pub fn alike(surface: &Surface) -> usize {
    let x = &surface.own.shape;
    let n = x.len();
    let off = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] { std::array::from_fn(|k| a[k] - b[k]) };
    let far = |i: usize, j: usize| off(x[i], x[j]).iter().map(|v| v * v).sum::<f64>().sqrt();
    let bonds = match &surface.own.any {
        Some(a) => a.bonds(),
        None => vec![(0, 1), (0, 2)],
    };
    // Six times the room of the corner that four atoms make, and on which hand.
    let hand = |i: usize, j: usize, k: usize, l: usize| {
        let (a, b, c) = (off(x[j], x[i]), off(x[k], x[i]), off(x[l], x[i]));
        a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0])
    };
    let corner = super::any::pairs(n).into_iter().flat_map(|(i, j)| (j + 1..n).flat_map(move |k| (k + 1..n).map(move |l| [i, j, k, l]))).max_by(|a, b| hand(a[0], a[1], a[2], a[3]).abs().total_cmp(&hand(b[0], b[1], b[2], b[3]).abs()));
    super::any::exchanges(&surface.molecule, &bonds).iter().filter(|to| {
        // It keeps every length, and is a turn and no mirror unless the molecule is flat, when a turn does the same.
        super::any::pairs(n).iter().all(|(i, j)| (far(*i, *j) - far(to[*i], to[*j])).abs() < 0.02)
            && corner.is_none_or(|c| {
                let (is, was) = (hand(to[c[0]], to[c[1]], to[c[2]], to[c[3]]), hand(c[0], c[1], c[2], c[3]));
                was.abs() < 0.05 || is * was > 0.0
            })
    }).count()
}

/// `hear SURFACE CRYSTAL.txt HEARD.txt WAYS KELVINS [BOXES PS]`: brings the crystal to rest and hears it at three sizes, and a
/// molecule by itself, at each temperature. What is in `HEARD.txt` already is not heard again.
pub fn hear(args: &[String]) {
    let usage = "phys-crystal hear SURFACE CRYSTAL.txt HEARD.txt WAYS KELVIN,KELVIN,KELVIN [BOXES PS]";
    let [surface, given, out, ways, kelvins, more @ ..] = args else { panic!("{usage}") };
    let read = |f: &str| std::fs::read_to_string(f).unwrap_or_else(|e| panic!("{f}: {e}"));
    let number = |w: &str| w.parse::<f64>().unwrap_or_else(|e| panic!("{w}: {e}"));
    let way = crystal::Way { boxes: more.first().map_or(2, |b| number(b) as usize), settle: 0.6, keep: more.get(1).map_or(3.0, |k| number(k)), seed: 1 };
    let s = Surface::read(&read(surface)).expect("a surface");
    let net = |a: &Arrangement| s.network.answer(a);
    let of = |a: &Arrangement| crystal::whole(&s, &net, a);
    let given = super::teach::arrangements(&s, &read(given)).expect("a crystal").remove(0).1;
    let (rest, _, left) = crystal::still(&of, &given, false, 2e-5);
    assert!(left < 1e-4, "the crystal does not come to rest: pushed by {left:.1e}");
    let atoms = s.own.atoms;
    let molecules = (rest.at.len() / atoms) as f64;
    let mut text = std::fs::read_to_string(out).unwrap_or_else(|_| format!("# kelvin, cubic bohrs a molecule, kcal/mol a molecule, its error; a molecule alone beyond its waves\nways {}\n", number(ways)));
    let has = |text: &str, line: &str| text.lines().any(|l| l.starts_with(line));
    let say = |text: &mut String, line: String| {
        println!("{line}");
        *text += &format!("{line}\n");
        std::fs::write(out, &*text).expect("what was heard");
    };
    let kelvins: Vec<f64> = kelvins.split(',').map(number).collect();
    for (i, t) in kelvins.iter().enumerate() {
        if !has(&text, &format!("alone {t:.1} ")) {
            let long = crystal::Way { boxes: 12, settle: 0.5, keep: 40.0, seed: 100 + i as u64 };
            let (value, error) = alone::beyond(&s, *t, alone::springs(&s, *t), long).expect("a molecule that holds");
            say(&mut text, format!("alone {t:.1} {value:.5} {error:.5}"));
        }
    }
    // Warmed, a crystal is wider than at rest and hardly ever narrower.
    for (j, by) in [1.0, 1.01, 1.02].iter().enumerate() {
        let mut b = rest.clone();
        b.edge *= by;
        b.at = rest.at.chunks_exact(atoms).flat_map(|m| m.iter().map(|x| std::array::from_fn(|k| x[k] + (by - 1.0) * m[0][k])).collect::<Vec<[f64; 3]>>()).collect();
        let (b, e, _) = crystal::still(&of, &b, true, 2e-5);
        let room = b.edge.powi(3) / molecules;
        let left: Vec<(usize, f64)> = kelvins.iter().copied().enumerate().filter(|(_, t)| !has(&text, &format!("crystal {t:.1} {room:.4} "))).collect();
        if left.is_empty() {
            continue;
        }
        let waves = crystal::waves(&of, &b, &s.masses);
        for (i, t) in left {
            let seed = 1 + (10 * i + j) as u64;
            let (over, error, _) = crystal::beyond(&s, &s.network, &b, e, &waves, t, crystal::Way { seed, ..way }).expect("a crystal that holds");
            let free = (e * KCAL + crystal::swinging(&waves.0, t) + over) / molecules;
            say(&mut text, format!("crystal {t:.1} {room:.4} {free:.5} {:.5}", error / molecules));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A crystal and a liquid whose free energies are written down melt where the two are one, take the heat their slopes say,
    /// and a pressure moves that as Clapeyron has it.
    #[test]
    fn a_known_crystal_melts_where_it_should() {
        // f = h - T s - c T ln(T/250), stiff about a room that widens with warmth.
        let (rooms, stiff) = ([200.0, 208.0, 216.0], 4e-4);
        let crystal = |t: f64, v: f64| -3.0 - 0.004 * t - 0.009 * t * (t / 250.0f64).ln() + stiff * (v - 205.0 - 0.01 * (t - 250.0)).powi(2);
        let mut s = Solid { ways: 1.5, alone: vec![], heard: vec![], moved: [0.05, 0.0] };
        for t in [220.0, 250.0, 280.0] {
            s.alone.push([t, -0.2, 0.0]);
            rooms.iter().for_each(|v| s.heard.push(Heard { kelvin: t, room: *v, free: crystal(t, *v), error: 0.0 }));
        }
        let of = |t: f64, bar: f64| crystal(t, 205.0 + 0.01 * (t - 250.0)) - R * t * 1.5f64.ln() + 0.05 + 0.2 + bar / BAR_PER_HARTREE_PER_BOHR3 * KCAL * 205.0;
        // The liquid takes 1.5 kcal/mol more and is even with it at 262 K; it has 190 cubic bohrs.
        let liquid = |bar: f64| move |t: f64| Some(of(t, 0.0) + 1.5 * (1.0 - t / 262.0) + bar / BAR_PER_HARTREE_PER_BOHR3 * KCAL * 190.0);
        let m = s.melts(0.0, &liquid(0.0)).expect("it melts");
        println!("{m:?}");
        assert!((m.kelvin - 262.0).abs() < 0.05 && (m.takes - 1.5).abs() < 0.01 && (m.room - 205.12).abs() < 0.01);
        let pressed = s.melts(500.0, &liquid(500.0)).expect("it melts").kelvin;
        // It gives under the pressure, by its stiffness, and half of that is met on the way.
        let push = 500.0 / BAR_PER_HARTREE_PER_BOHR3 * KCAL;
        let want = 262.0 * (190.0 - (205.12 - 0.5 * push / (2.0 * stiff))) * push / 1.5;
        println!("by 500 bar {:.3} K, by Clapeyron {want:.3}", pressed - m.kelvin);
        assert!(want < -2.0 && ((pressed - m.kelvin) / want - 1.0).abs() < 0.02);
        // A file of it is the same.
        let text = s.heard.iter().map(|h| format!("crystal {} {} {} {}\n", h.kelvin, h.room, h.free, h.error)).collect::<String>() + &s.alone.iter().map(|a| format!("alone {} {} {}\n", a[0], a[1], a[2])).collect::<String>() + "ways 1.5\nmoved 0.05 0\n";
        assert_eq!(Solid::read(&text).expect("a crystal").melts(0.0, &liquid(0.0)), Some(m));
        assert!(Solid::read("ways 1.5\n").is_err());
    }

    /// Water has two turns that change like atoms about and ammonia three, its mirrors not among them.
    #[test]
    fn turns_that_change_nothing_are_counted() {
        let of = |t: &str| alike(&Surface::read(t).expect("a surface"));
        assert_eq!(of(include_str!("../../runs/substances/water/start.surface")), 2);
        assert_eq!(of(include_str!("../../runs/substances/ammonia/start.surface")), 3);
    }
}
