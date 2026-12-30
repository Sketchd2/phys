//! Which crystals a substance takes, found and not given: many arrangements begun at random, each let come to rest on a
//! law, and like ones counted as one.
//!
//! **Nothing is said of any crystal.** A start is so many atoms in a box of three square corners, its room, its sides and the atoms' places
//! drawn. A share of the starts carry a turning or mirroring drawn at random, by which each atom has a like one: real crystals have
//! such, and a start that has one keeps it on the way down.
//!
//! **When to stop is counted.** If one in so many starts ended in a crystal that no other start came to, about that share of
//! further starts would find one never seen (Good and Turing's estimate). It speaks only for starts drawn in the same way, so it is
//! kept apart for each number of atoms, with symmetry and without ([`Found::unseen`]).
//!
//! **What cannot be found** is what does not fit: more atoms than were tried, or corners that are not square. And what is lowest
//! is lowest *by the law asked*: whether the electrons say so is asked of them after, of the lowest and of the least like what was taught.

use super::crystal::still;
use super::{shared, sides, Answer, Arrangement};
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
    'again: for _ in 0..1000 {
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
                at.push(std::array::from_fn(|k| x[k].rem_euclid(1.0) * of[k]));
            }
        }
        for i in 0..n {
            for j in 0..=i {
                if nearest(&at[i], &at[j], &of, i == j) < way.least {
                    continue 'again;
                }
            }
        }
        let (edge, sides) = sides(of);
        return Some(Arrangement { edge, sides, kinds: kinds.into(), at });
    }
    None
}

/// The nearest that two atoms, or an atom and its own images, come.
fn nearest(a: &[f64; 3], b: &[f64; 3], of: &[f64; 3], same: bool) -> f64 {
    if same {
        return of.iter().fold(f64::INFINITY, |m, x| m.min(*x));
    }
    (0..3).map(|k| { let d = a[k] - b[k]; (d - of[k] * (d / of[k]).round()).powi(2) }).sum::<f64>().sqrt()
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

/// The distances to an atom's neighbours, nearest first, each the mean over all atoms: the same however many of the
/// crystal's repeats the box holds. Nothing if so many are not within `reach`.
fn near(a: &Arrangement, room: f64) -> Vec<f64> {
    let reach = 1.6 * (LOOKED as f64 * room * 3.0 / (4.0 * std::f64::consts::PI)).cbrt();
    let mut about: Vec<Vec<f64>> = vec![Vec::new(); a.at.len()];
    for p in super::network::pairs(a, reach) {
        let r = p.d.iter().map(|x| x * x).sum::<f64>().sqrt();
        about[p.i].push(r);
        about[p.j].push(r);
    }
    about.iter_mut().for_each(|x| x.sort_by(f64::total_cmp));
    (0..LOOKED).map(|i| about.iter().map(|x| x.get(i).copied().unwrap_or(reach)).sum::<f64>() / a.at.len() as f64).collect()
}

/// `starts` starts for each of `cells` (the kinds of a box's atoms), with symmetry and as many without, each brought to rest on `of`.
/// The same whatever number of processors does it, if `of` is.
pub fn search(of: &(dyn Fn(&Arrangement) -> Answer + Sync), way: &Way, cells: &[Vec<usize>], starts: usize) -> Found {
    let pressed = |a: &Arrangement| -> Answer {
        let mut e = of(a);
        let work = way.pressure * a.edge.powi(3);
        e.energy += work;
        e.stretch += 3.0 * work;
        e
    };
    let all: Vec<(usize, bool, usize)> = (0..cells.len()).flat_map(|c| [false, true].into_iter().flat_map(move |alike| (0..starts).map(move |i| (c, alike, i)))).collect();
    let rested = shared(&all, |&(c, alike, i)| {
        let begun = start(way, &cells[c], alike, i)?;
        let n = begun.at.len() as f64;
        let (a, energy, push) = still(&pressed, &begun, false, way.gentle);
        let room = a.edge.powi(3) / n;
        // Come to rest, and neither flown apart nor fallen into one another.
        let whole = push < way.gentle && energy.is_finite() && room < 4.0 * way.room[1] && room > 0.25 * way.room[0];
        whole.then(|| (near(&a, room), a, energy / n, room))
    });
    let mut out = Found::default();
    for (&(c, alike, i), got) in all.iter().zip(rested) {
        let who = (cells[c].len(), alike, i);
        let Some((near, at, energy, room)) = got else {
            out.lost.push(who);
            continue;
        };
        let same = |x: &Crystal| {
            (x.energy - energy).abs() < way.energy && (x.room / room - 1.0).abs() < 3.0 * way.share && share(&x.at) == share(&at)
                && x.near.iter().zip(&near).all(|(p, q)| (p / q - 1.0).abs() < way.share)
        };
        match out.crystals.iter_mut().find(|x| same(x)) {
            Some(x) => {
                x.met.push(who);
                if at.at.len() < x.at.at.len() {
                    x.at = at;
                }
            }
            None => out.crystals.push(Crystal { at, energy, room, met: vec![who], near }),
        }
    }
    out.crystals.sort_by(|a, b| a.energy.total_cmp(&b.energy));
    out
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
    use super::super::network::pairs;
    use super::*;

    const REACH: f64 = 9.0;

    /// Atoms that hold each other two by two, by a law whose rest is 5 bohr apart, gone smoothly by `REACH`.
    fn pulled(a: &Arrangement) -> Answer {
        let one = |r: f64| {
            let (x, t) = ((-1.2 * (r - 5.0)).exp(), 1.0 - (r / REACH).powi(2));
            let (e, de) = (0.02 * (x * x - 2.0 * x), 0.02 * -2.4 * (x * x - x));
            (e * t * t, de * t * t - e * 4.0 * t * r / (REACH * REACH))
        };
        let mut out = Answer { forces: vec![[0.0; 3]; a.at.len()], ..Answer::default() };
        for p in pairs(a, REACH) {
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
        Arrangement { edge, sides, kinds: vec![0; at.len()].into(), at: at.iter().map(|x| std::array::from_fn(|k| x[k] * of[k])).collect() }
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
        let cells: Vec<Vec<usize>> = [1, 2, 4].map(|n| vec![0; n]).to_vec();
        let found = search(&pulled, &way(), &cells, 24);
        for c in found.crystals.iter().take(6) {
            println!("{:.7} room {:.2} met {} with {} atoms", c.energy, c.room, c.met.len(), c.at.at.len());
        }
        println!("lost {}; unseen {:?}", found.lost.len(), [1, 2, 4].map(|n| (found.unseen(n, false), found.unseen(n, true))));
        for kind in ["cubic", "hexagonal"] {
            let (b, e, _) = still(&pulled, &laid(kind, 5.0), false, 1e-6);
            let n = b.at.len() as f64;
            let its = near(&b, b.edge.powi(3) / n);
            let i = found.crystals.iter().position(|c| c.near.iter().zip(&its).all(|(p, q)| (p / q - 1.0).abs() < 2e-3)).unwrap_or_else(|| panic!("{kind} not found"));
            assert!(i < 2, "{kind} is number {i}");
            assert!((found.crystals[i].energy - e / n).abs() < 1e-7 && found.crystals[i].met.len() > 1);
        }
        // The same again from the same seed, and other starts from another.
        let again = search(&pulled, &way(), &cells[1..2], 6);
        let once = search(&pulled, &way(), &cells[1..2], 6);
        assert_eq!(again.crystals.iter().map(|c| (c.energy.to_bits(), c.met.clone())).collect::<Vec<_>>(), once.crystals.iter().map(|c| (c.energy.to_bits(), c.met.clone())).collect::<Vec<_>>());
        assert_ne!(start(&way(), &[0, 0], false, 3), start(&Way { seed: 2, ..way() }, &[0, 0], false, 3));
    }

    /// Under a pressure a crystal comes to rest where its own push outwards is that pressure, and its energy holds the pressure's work.
    #[test]
    fn a_pressure_is_met() {
        let p = 1e-4;
        let found = search(&pulled, &Way { pressure: p, ..way() }, &[vec![0; 2]], 6);
        let c = &found.crystals[0];
        let (n, all) = (c.at.at.len() as f64, c.at.edge.powi(3));
        let bare = pulled(&c.at);
        assert!((-bare.stretch / (3.0 * all) / p - 1.0).abs() < 1e-3, "pushes {:.3e}", -bare.stretch / (3.0 * all));
        assert!((c.energy - (bare.energy + p * all) / n).abs() < 1e-12);
        // It gives by the pressure over its stiffness, had from the law about its rest: its energy for a room a little less and a little more.
        let free = &search(&pulled, &way(), &[vec![0; 2]], 6).crystals[0];
        let h = 1e-3;
        let at = |by: f64| { let mut b = free.at.clone(); b.edge *= 1.0 + by; b.at.iter_mut().flatten().for_each(|x| *x *= 1.0 + by); pulled(&b).energy };
        let stiff = (at(h) + at(-h) - 2.0 * at(0.0)) / (h * h) / (9.0 * free.at.edge.powi(3));
        let gives = 1.0 - c.room / free.room;
        assert!((gives / (p / stiff) - 1.0).abs() < 0.05, "gives {gives:.5}, by its stiffness {:.5}", p / stiff);
    }

    /// What one more start would find: of five that came to rest two met something alone, and the others' counts are not mixed in.
    #[test]
    fn the_unseen_are_counted_by_how_a_start_was_drawn() {
        let one = |met: Vec<(usize, bool, usize)>| Crystal { at: laid("cubic", 5.0), energy: 0.0, room: 1.0, met, near: Vec::new() };
        let f = Found { crystals: vec![one(vec![(4, false, 0), (4, false, 1), (4, false, 2), (4, true, 0)]), one(vec![(4, false, 3)]), one(vec![(4, false, 4), (2, false, 0)])], lost: vec![] };
        assert_eq!((f.unseen(4, false), f.unseen(4, true), f.unseen(8, true)), ((5, 0.4), (1, 1.0), (0, 1.0)));
    }
}
