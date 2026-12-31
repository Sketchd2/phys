//! Which crystals a substance takes, found and not given: many arrangements begun at random, each let come to rest on a
//! law, and like ones counted as one.
//!
//! **Nothing is said of any crystal.** A start is so many atoms in a box, its room, its sides, its corners and the atoms' places
//! drawn. Half the starts carry a turning or mirroring drawn at random, by which each atom has a like one: real crystals have
//! such, and a start that has one keeps it on the way down. Those are drawn with square corners, which the turnings are of; the rest lean,
//! for a box with square corners seldom finds out by itself that it should.
//!
//! **When to stop is counted.** If one in so many starts ended in a crystal that no other start came to, about that share of
//! further starts would find one never seen (Good and Turing's estimate). It speaks only for starts drawn in the same way, so it is
//! kept apart for each number of atoms, with symmetry and without ([`Found::unseen`]).
//!
//! **How many atoms** is not said either: one more at a time, until two sizes running find nothing lower ([`grow`]).
//!
//! **What cannot be found** is what does not fit: more atoms than were tried. And what is lowest
//! is lowest *by the law asked*: whether the electrons say so is asked of them after, of the lowest and of the least like what was taught.

use super::crystal::{still_leaning, waves};
use super::network::pairs;
use super::{leaning, shared, Answer, Arrangement};
use crate::rng::{Purpose, Stream};

/// How starts are drawn and what counts as one crystal. Every length in bohr, every energy in hartree.
#[derive(Debug, Clone, PartialEq)]
pub struct Way {
    pub seed: u64,
    /// The room an atom has at the start, from and to, bohr^3.
    pub room: [f64; 2],
    /// No two atoms begin nearer than this.
    pub least: f64,
    /// Hartree a cubic bohr.
    pub pressure: f64,
    /// The hardest push left on what has come to rest, hartree a bohr.
    pub gentle: f64,
    /// Two are one crystal if their energies an atom are no further apart than this,
    pub energy: f64,
    /// and their rooms and distances by no more than this share.
    pub share: f64,
}

/// A crystal that starts came to.
#[derive(Debug, Clone)]
pub struct Crystal {
    /// The first arrangement that came to it with the fewest atoms.
    pub at: Arrangement,
    /// Energy with the pressure's work, an atom.
    pub energy: f64,
    pub room: f64,
    /// The starts that came to it: how many atoms, whether with symmetry, and which start it was.
    pub met: Vec<(usize, bool, usize)>,
    near: Vec<f64>,
}

#[derive(Debug, Clone, Default)]
pub struct Found {
    /// Lowest first.
    pub crystals: Vec<Crystal>,
    /// Starts that did not come to rest, flew apart or fell in: as `met`.
    pub lost: Vec<(usize, bool, usize)>,
}

impl Found {
    /// Of starts with so many atoms, with symmetry or without: how many came to rest, and the share of them that met a crystal no
    /// other of them met, which is about the chance that one more would find a new one.
    pub fn unseen(&self, atoms: usize, alike: bool) -> (usize, f64) {
        let of = |c: &Crystal| c.met.iter().filter(|m| (m.0, m.1) == (atoms, alike)).count();
        let all: usize = self.crystals.iter().map(of).sum();
        let once = self.crystals.iter().filter(|c| of(c) == 1).count();
        (all, if all == 0 { 1.0 } else { once as f64 / all as f64 })
    }
}

/// The start of a number: `kinds` in a box, or nothing if they could not be put in it in a thousand tries.
pub fn start(way: &Way, kinds: &[usize], alike: bool, number: usize) -> Option<Arrangement> {
    let n = kinds.len();
    let mut s = Stream::at(way.seed, ((n as u128) << 64) | number as u128, alike as u32, Purpose::Structure);
    for _ in 0..1000 {
        let room = s.range(way.room[0], way.room[1]) * n as f64;
        // Sides up to three times one another, all shapes between alike.
        let long: [f64; 3] = std::array::from_fn(|_| s.range(0.0, 3f64.ln()));
        let mut long = long.map(f64::exp);
        let turn = alike.then(|| Turn::drawn(&mut s));
        if let Some(t) = &turn {
            // Sides that the turning puts in each other's place are one length.
            for k in 0..3 {
                long[t.from[k]] = long[k];
            }
        }
        let by = (room / (long[0] * long[1] * long[2])).cbrt();
        let of = long.map(|x| x * by);
        // Half a side either way is every way a box can lean: further is the same box again.
        let lean = if alike { [0.0; 3] } else { [of[0], of[0], of[1]].map(|x| x * s.range(-0.5, 0.5)) };
        let mut at: Vec<[f64; 3]> = Vec::new();
        while at.len() < n {
            let x: [f64; 3] = std::array::from_fn(|_| s.uniform());
            let mut orbit = vec![x];
            if let Some(t) = &turn {
                loop {
                    let y = t.of(orbit[orbit.len() - 1]);
                    if (0..3).all(|k| ((y[k] - x[k]) - (y[k] - x[k]).round()).abs() < 1e-9) {
                        break;
                    }
                    orbit.push(y);
                }
            }
            // Like atoms are of one kind, and there is room for them all.
            let k = at.len();
            if k + orbit.len() > n || kinds[k..k + orbit.len()].iter().any(|z| *z != kinds[k]) {
                // One where the turning leaves it, at its middle: left without one. A start that this spoils is only less symmetrical.
                orbit.truncate(1);
            }
            for x in orbit {
                let x = x.map(|x| x.rem_euclid(1.0));
                at.push([x[0] * of[0] + x[1] * lean[0] + x[2] * lean[1], x[1] * of[1] + x[2] * lean[2], x[2] * of[2]]);
            }
        }
        let (edge, sides, lean) = leaning(of, lean);
        let a = Arrangement { edge, sides, lean, kinds: kinds.into(), at };
        if !within(&a, way.least) {
            return Some(a);
        }
    }
    None
}

/// Axes put in each other's place, turned about, and moved by quarters of the box.
struct Turn {
    from: [usize; 3],
    sign: [f64; 3],
    by: [f64; 3],
}

impl Turn {
    fn drawn(s: &mut Stream) -> Turn {
        const PLACES: [[usize; 3]; 6] = [[0, 1, 2], [0, 2, 1], [2, 1, 0], [1, 0, 2], [1, 2, 0], [2, 0, 1]];
        let mut upto = |n: usize| ((s.uniform() * n as f64) as usize).min(n - 1);
        // Half keep the axes where they are; the box then needs no two sides alike.
        let from = if upto(2) == 0 { PLACES[0] } else { PLACES[1 + upto(5)] };
        Turn { from, sign: std::array::from_fn(|_| [1.0, -1.0][upto(2)]), by: std::array::from_fn(|_| upto(4) as f64 / 4.0) }
    }

    fn of(&self, x: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|k| self.sign[k] * x[self.from[k]] + self.by[k])
    }
}

/// How many neighbours are looked at to tell crystals apart. Close-packed layers laid two ways are alike to the eighteenth.
const LOOKED: usize = 32;

/// Whether any two atoms, or an atom and its own image, are nearer than `r`.
pub fn within(a: &Arrangement, r: f64) -> bool {
    !pairs(a, r).is_empty()
}

/// How far to look for so many where each atom has `room`.
fn reach(room: f64) -> f64 {
    1.6 * (LOOKED as f64 * room * 3.0 / (4.0 * std::f64::consts::PI)).cbrt()
}

/// The distances to each atom's neighbours, nearest first; where there are not so many within `reach`, that.
fn about(a: &Arrangement, reach: f64) -> Vec<Vec<f64>> {
    let mut about: Vec<Vec<f64>> = vec![Vec::new(); a.at.len()];
    for p in pairs(a, reach) {
        let r = p.d.iter().map(|x| x * x).sum::<f64>().sqrt();
        about[p.i].push(r);
        about[p.j].push(r);
    }
    about.iter_mut().for_each(|x| { x.sort_by(f64::total_cmp); x.resize(LOOKED, reach) });
    about
}

/// The same, each the mean over all atoms: whatever the number of the crystal's repeats in the box.
fn near(a: &Arrangement, room: f64) -> Vec<f64> {
    let about = about(a, reach(room));
    (0..LOOKED).map(|i| about.iter().map(|x| x[i]).sum::<f64>() / a.at.len() as f64).collect()
}

/// `starts` starts with `kinds` in a box, with symmetry and as many without, each brought to rest on `of`, joined to what was `found` before.
/// The same whatever number of processors does it, if `of` is.
pub fn search(of: &(dyn Fn(&Arrangement) -> Answer + Sync), way: &Way, kinds: &[usize], starts: usize, found: &mut Found) {
    let pressed = |a: &Arrangement| -> Answer {
        let mut e = of(a);
        let work = way.pressure * a.edge.powi(3);
        e.energy += work;
        e.stretch += 3.0 * work;
        e
    };
    let n = kinds.len();
    let all: Vec<(usize, bool, usize)> = [false, true].into_iter().flat_map(|alike| (0..starts).map(move |i| (n, alike, i))).collect();
    let rested = shared(&all, |&(_, alike, i)| {
        let begun = start(way, kinds, alike, i)?;
        let (a, energy, push) = still_leaning(&pressed, &begun, false, way.gentle);
        let room = a.edge.powi(3) / n as f64;
        // Come to rest, and neither flown apart nor fallen into one another.
        let whole = push < way.gentle && energy.is_finite() && room < 4.0 * way.room[1] && room > 0.25 * way.room[0];
        whole.then(|| (near(&a, room), a, energy / n as f64, room))
    });
    for (who, got) in all.into_iter().zip(rested) {
        let Some((near, at, energy, room)) = got else {
            found.lost.push(who);
            continue;
        };
        let same = |x: &Crystal| {
            (x.energy - energy).abs() < way.energy && (x.room / room - 1.0).abs() < 3.0 * way.share && share(&x.at) == share(&at)
                && x.near.iter().zip(&near).all(|(p, q)| (p / q - 1.0).abs() < way.share)
        };
        match found.crystals.iter_mut().find(|x| same(x)) {
            Some(x) => {
                x.met.push(who);
                if at.at.len() < x.at.at.len() {
                    x.at = at;
                }
            }
            None => found.crystals.push(Crystal { at, energy, room, met: vec![who], near }),
        }
    }
    found.crystals.sort_by(|a, b| a.energy.total_cmp(&b.energy));
}

/// The atoms a search looks at in one box at least, before it may stop. Chosen by hand, the one number here that is.
const LEAST_LOOKED: usize = 4;

/// [`search`] with one `unit` of atoms in a box, then two, and on until two sizes running have found nothing lower or `most` are in it. It does not end before
/// [`LEAST_LOOKED`] atoms, nor before twice as many as the lowest crystal so far repeats by: one that needs more atoms may hide behind one that needs few. Beside what was found, how
/// many units were looked at last and whether it ended by itself.
pub fn grow(of: &(dyn Fn(&Arrangement) -> Answer + Sync), way: &Way, unit: &[usize], starts: usize, most: usize) -> (Found, usize, bool) {
    let mut found = Found::default();
    let mut idle = 0;
    for many in 1..=most {
        let before = found.crystals.first().map_or(f64::INFINITY, |c| c.energy);
        search(of, way, &unit.repeat(many), starts, &mut found);
        let now = found.crystals.first().map_or(f64::INFINITY, |c| c.energy);
        idle = if now < before - way.energy { 0 } else { idle + 1 };
        let enough = found.crystals.first().map_or(usize::MAX, |c| LEAST_LOOKED.max(2 * c.at.at.len()));
        if idle >= 2 && many * unit.len() >= enough {
            return (found, many, true);
        }
    }
    (found, most, false)
}

/// The same crystal with so many of its repeats in a box that no image of an atom is nearer than `across`, plane to plane.
pub fn widened(a: &Arrangement, across: f64) -> Arrangement {
    let rows = a.rows();
    let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let many: [usize; 3] = std::array::from_fn(|k| {
        let flat = cross(rows[(k + 1) % 3], rows[(k + 2) % 3]);
        let apart = a.edge.powi(3) / flat.iter().map(|x| x * x).sum::<f64>().sqrt();
        ((across / apart - 1e-9).ceil() as usize).max(1)
    });
    let (mut at, mut kinds) = (Vec::new(), Vec::new());
    for i in 0..many[0] {
        for j in 0..many[1] {
            for l in 0..many[2] {
                for (x, z) in a.at.iter().zip(a.kinds.iter()) {
                    at.push(std::array::from_fn(|k| x[k] + i as f64 * rows[0][k] + j as f64 * rows[1][k] + l as f64 * rows[2][k]));
                    kinds.push(*z);
                }
            }
        }
    }
    Arrangement::laid(std::array::from_fn(|k| rows[k].map(|x| x * many[k] as f64)), kinds.into(), &at)
}

/// What a crystal's waves say of it.
#[derive(Debug, Clone)]
pub struct Waves {
    /// Kelvin, lowest first, the whole's three moves left out. One below nothing grows: at rest the crystal does not hold, though heat may hold it up.
    pub kelvins: Vec<f64>,
    pub atoms: usize,
}

impl Waves {
    /// Of a crystal in a box at least `across` wide, by the mass of each kind (electrons').
    pub fn of(of: &(dyn Fn(&Arrangement) -> Answer + Sync), a: &Arrangement, masses: &[f64], across: f64) -> Waves {
        let wide = widened(a, across);
        let each: Vec<f64> = wide.kinds.iter().map(|k| masses[*k]).collect();
        let mut kelvins = waves(of, &wide, &each).0;
        kelvins.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
        kelvins.drain(..3);
        kelvins.sort_by(f64::total_cmp);
        Waves { kelvins, atoms: wide.at.len() }
    }

    pub fn hold(&self) -> bool {
        self.kelvins[0] > 0.0
    }

    /// Their free energy an atom, hartree, the rest's motion included; none if one of them grows.
    pub fn free(&self, t: f64) -> Option<f64> {
        self.hold().then(|| self.kelvins.iter().map(|w| 0.5 * w + if t > 0.0 { t * (-(-w / t).exp()).ln_1p() } else { 0.0 }).sum::<f64>() * crate::liquid::K_B / self.atoms as f64)
    }
}

/// How unlike anything `taught` a crystal is: how far an atom's distances to its neighbours are from those of the taught atom most like it, bohr (rms), the mean
/// over its atoms. What a law says of the least like is worth the least, wherever it ranks them. The atoms' kinds are not looked at.
pub fn unlike(a: &Arrangement, taught: &[Arrangement]) -> f64 {
    let room = |a: &Arrangement| a.edge.powi(3) / a.at.len() as f64;
    let reach = reach(room(a));
    let known: Vec<Vec<f64>> = taught.iter().flat_map(|t| about(t, reach)).collect();
    let its = about(a, reach);
    its.iter().map(|x| {
        known.iter().map(|y| x.iter().zip(y).map(|(p, q)| (p - q).powi(2)).sum::<f64>() / LOOKED as f64).fold(f64::INFINITY, f64::min).sqrt()
    }).sum::<f64>() / its.len() as f64
}

/// How much of each kind, as whole numbers with nothing common to them.
fn share(a: &Arrangement) -> Vec<usize> {
    let most = a.kinds.iter().max().map_or(0, |k| k + 1);
    let count: Vec<usize> = (0..most).map(|k| a.kinds.iter().filter(|x| **x == k).count()).collect();
    let common = count.iter().fold(0, |a, b| { let (mut a, mut b) = (a, *b); while b > 0 { (a, b) = (b, a % b); } a }).max(1);
    count.into_iter().map(|c| c / common).collect()
}

#[cfg(test)]
mod tests {
    use super::super::crystal::still;
    use super::super::{sides, SQUARE};
    use super::*;

    const REACH: f64 = 9.0;

    /// Atoms that hold each other two by two, by a law whose rest is 5 bohr apart, gone smoothly by `REACH`.
    fn pulled(a: &Arrangement) -> Answer {
        pulled_within(a, REACH)
    }

    fn pulled_within(a: &Arrangement, reach: f64) -> Answer {
        let one = |r: f64| {
            let (x, t) = ((-1.2 * (r - 5.0)).exp(), 1.0 - (r / reach).powi(2));
            let (e, de) = (0.02 * (x * x - 2.0 * x), 0.02 * -2.4 * (x * x - x));
            (e * t * t, de * t * t - e * 4.0 * t * r / (reach * reach))
        };
        let mut out = Answer { forces: vec![[0.0; 3]; a.at.len()], ..Answer::default() };
        for p in pairs(a, reach) {
            let r = p.d.iter().map(|x| x * x).sum::<f64>().sqrt();
            let (e, de) = one(r);
            out.energy += e;
            out.stretch += de * r;
            for k in 0..3 {
                out.forces[p.i][k] += de * p.d[k] / r;
                out.forces[p.j][k] -= de * p.d[k] / r;
            }
        }
        out
    }

    fn way() -> Way {
        Way { seed: 1, room: [70.0, 160.0], least: 3.5, pressure: 0.0, gentle: 1e-6, energy: 1e-6, share: 2e-3 }
    }

    fn laid(kind: &str, d: f64) -> Arrangement {
        let (of, at): ([f64; 3], Vec<[f64; 3]>) = match kind {
            "cubic" => ([2f64.sqrt(); 3], vec![[0.0; 3], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]]),
            "cubic, two" => ([1.0, 1.0, 2f64.sqrt()], vec![[0.0; 3], [0.5; 3]]),
            _ => ([1.0, 3f64.sqrt(), (8.0f64 / 3.0).sqrt()], vec![[0.0; 3], [0.5, 0.5, 0.0], [0.0, 1.0 / 3.0, 0.5], [0.5, 5.0 / 6.0, 0.5]]),
        };
        let of = of.map(|x| x * d);
        let (edge, sides) = sides(of);
        Arrangement { edge, sides, lean: SQUARE, kinds: vec![0; at.len()].into(), at: at.iter().map(|x| std::array::from_fn(|k| x[k] * of[k])).collect() }
    }

    #[test]
    fn one_crystal_in_two_boxes_is_one_and_two_packings_are_two() {
        let seen = |k: &str| { let a = laid(k, 5.0); near(&a, a.edge.powi(3) / a.at.len() as f64) };
        let off = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x / y - 1.0).abs()).fold(0.0, f64::max);
        assert!(off(&seen("cubic"), &seen("cubic, two")) < 1e-9);
        assert!(off(&seen("cubic"), &seen("hexagonal")) > 0.02);
    }

    /// Of atoms that only want to be near one another the closest packings are lowest, and are found, both of them, from starts that say nothing of
    /// them, more than once each; what is lowest is where the same law puts them when they are laid by hand.
    #[test]
    fn the_closest_packings_are_found() {
        let a = laid("cubic", 5.0);
        let h = 1e-4;
        let grown = |by: f64| { let mut b = a.clone(); b.edge *= 1.0 + by; b.at.iter_mut().flatten().for_each(|x| *x *= 1.0 + by); pulled(&b).energy };
        assert!(((grown(h) - grown(-h)) / (2.0 * h) - pulled(&a).stretch).abs() < 1e-6);
        let (found, size, ended) = grow(&pulled, &way(), &[0], 24, 6);
        // The lowest takes two atoms, so three and four are looked at, find nothing lower and end it.
        assert_eq!((size, ended), (4, true));
        for c in found.crystals.iter().take(6) {
            println!("{:.7} room {:.2} met {} with {} atoms", c.energy, c.room, c.met.len(), c.at.at.len());
        }
        println!("lost {}; unseen {:?}", found.lost.len(), [1, 2, 4].map(|n| (found.unseen(n, false), found.unseen(n, true))));
        assert_eq!(found.crystals.iter().map(|c| c.at.at.len()).take(2).sum::<usize>(), 3);
        for kind in ["cubic", "hexagonal"] {
            let (b, e, _) = still(&pulled, &laid(kind, 5.0), false, 1e-6);
            let n = b.at.len() as f64;
            let its = near(&b, b.edge.powi(3) / n);
            let i = found.crystals.iter().position(|c| c.near.iter().zip(&its).all(|(p, q)| (p / q - 1.0).abs() < 2e-3)).unwrap_or_else(|| panic!("{kind} not found"));
            assert!(i < 2, "{kind} is number {i}");
            assert!((found.crystals[i].energy - e / n).abs() < 1e-7 && found.crystals[i].met.len() > 1);
        }
        // The same again from the same seed, and other starts from another.
        let some = |atoms: usize| { let mut f = Found::default(); search(&pulled, &way(), &vec![0; atoms], 6, &mut f); f };
        let (again, once) = (some(2), some(2));
        assert_eq!(again.crystals.iter().map(|c| (c.energy.to_bits(), c.met.clone())).collect::<Vec<_>>(), once.crystals.iter().map(|c| (c.energy.to_bits(), c.met.clone())).collect::<Vec<_>>());
        assert_ne!(start(&way(), &[0, 0], false, 3), start(&Way { seed: 2, ..way() }, &[0, 0], false, 3));
    }

    /// Where one atom makes the lowest it is still not done at three; and where the lowest takes four, not before eight.
    #[test]
    fn it_does_not_stop_too_soon() {
        // Felt no further than the nearest, both packings are one energy, and the one of one atom is found first and stays the lowest.
        let near = |a: &Arrangement| pulled_within(a, 6.5);
        let (found, size, ended) = grow(&near, &way(), &[0], 6, 5);
        assert_eq!((found.crystals[0].at.at.len(), size, ended), (1, 4, true));
        let (_, size, ended) = grow(&|a: &Arrangement| { let mut e = pulled(a); if a.at.len() >= 4 { e.energy -= 0.01 * a.at.len() as f64 } e }, &way(), &[0], 2, 7);
        assert_eq!((size, ended), (7, false));
    }

    /// Under a pressure a crystal comes to rest where its own push outwards is that pressure, and its energy holds the pressure's work.
    #[test]
    fn a_pressure_is_met() {
        let p = 1e-4;
        let some = |pressure: f64| { let mut f = Found::default(); search(&pulled, &Way { pressure, ..way() }, &[0; 2], 6, &mut f); f };
        let found = some(p);
        let c = &found.crystals[0];
        let (n, all) = (c.at.at.len() as f64, c.at.edge.powi(3));
        let bare = pulled(&c.at);
        assert!((-bare.stretch / (3.0 * all) / p - 1.0).abs() < 1e-3, "pushes {:.3e}", -bare.stretch / (3.0 * all));
        assert!((c.energy - (bare.energy + p * all) / n).abs() < 1e-12);
        // It gives by the pressure over its stiffness, had from the law about its rest: its energy for a room a little less and a little more.
        let free = &some(0.0).crystals[0];
        let h = 1e-3;
        let at = |by: f64| { let mut b = free.at.clone(); b.edge *= 1.0 + by; b.at.iter_mut().flatten().for_each(|x| *x *= 1.0 + by); pulled(&b).energy };
        let stiff = (at(h) + at(-h) - 2.0 * at(0.0)) / (h * h) / (9.0 * free.at.edge.powi(3));
        let gives = 1.0 - c.room / free.room;
        assert!((gives / (p / stiff) - 1.0).abs() < 0.05, "gives {gives:.5}, by its stiffness {:.5}", p / stiff);
    }

    /// Of the same atoms the closest packing holds and the simple cube, whose neighbours can slide past each other, does not; a wider box is the same crystal; and
    /// the waves' free energy at rest is half of each.
    #[test]
    fn what_holds_and_what_does_not() {
        let cube = |n: usize| { let (edge, sides) = sides([5.0; 3]); widened(&Arrangement { edge, sides, lean: SQUARE, kinds: vec![0].into(), at: vec![[0.0; 3]] }, 5.0 * n as f64) };
        assert_eq!((cube(1).at.len(), cube(2).at.len()), (1, 8));
        let e = |a: &Arrangement| pulled(a).energy / a.at.len() as f64;
        assert!((e(&cube(1)) - e(&cube(2))).abs() < 1e-12);
        let one = Arrangement::laid([[0.0, 3.5, 3.5], [3.5, 0.0, 3.5], [3.5, 3.5, 0.0]], vec![0].into(), &[[0.0; 3]]);
        let (packed, _, _) = still_leaning(&pulled, &one, false, 1e-8);
        assert!((e(&packed) - e(&widened(&packed, 12.0))).abs() < 1e-12);
        let masses = [1e5];
        let holds = Waves::of(&pulled, &packed, &masses, 12.0);
        assert!(holds.hold() && holds.atoms >= 8, "{:?}", &holds.kelvins[..4]);
        assert_eq!(holds.kelvins.len(), 3 * holds.atoms - 3);
        let half = holds.kelvins.iter().sum::<f64>() * 0.5 * crate::liquid::K_B / holds.atoms as f64;
        assert!((holds.free(0.0).unwrap() / half - 1.0).abs() < 1e-12 && holds.free(300.0).unwrap() < half);
        let falls = Waves::of(&pulled, &still(&pulled, &cube(1), false, 1e-8).0, &masses, 10.0);
        assert!(!falls.hold() && falls.free(300.0).is_none(), "{:?}", &falls.kelvins[..4]);
    }

    /// A crystal that was taught is like what was taught, in whatever box; one that was not is less like it the more it differs.
    #[test]
    fn the_least_like_is_told() {
        let taught = [laid("cubic", 5.0)];
        let (edge, sides) = sides([5.0; 3]);
        let cube = Arrangement { edge, sides, lean: SQUARE, kinds: vec![0].into(), at: vec![[0.0; 3]] };
        let off = |a: &Arrangement| unlike(a, &taught);
        assert!(off(&laid("cubic, two", 5.0)) < 1e-9);
        assert!(off(&laid("hexagonal", 5.0)) > 0.05 && off(&cube) > 2.0 * off(&laid("hexagonal", 5.0)));
        assert!(unlike(&cube, &[taught[0].clone(), cube.clone()]) < 1e-9);
    }

    /// What one more start would find: of five that came to rest two met something alone, and the others' counts are not mixed in.
    #[test]
    fn the_unseen_are_counted_by_how_a_start_was_drawn() {
        let one = |met: Vec<(usize, bool, usize)>| Crystal { at: laid("cubic", 5.0), energy: 0.0, room: 1.0, met, near: Vec::new() };
        let f = Found { crystals: vec![one(vec![(4, false, 0), (4, false, 1), (4, false, 2), (4, true, 0)]), one(vec![(4, false, 3)]), one(vec![(4, false, 4), (2, false, 0)])], lost: vec![] };
        assert_eq!((f.unseen(4, false), f.unseen(4, true), f.unseen(8, true)), ((5, 0.4), (1, 1.0), (0, 1.0)));
    }
}
