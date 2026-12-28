//! A crowd: the bodies in a node, by where they are.
//!
//! An octree over what a node was said to hold, made once when it is said and
//! asked as often as there are pictures. It knows nothing of what the bodies are
//! or how they look, only where they are, how they move and how big they are; what
//! a group of them looks like from somewhere is `picture`'s.
//!
//! The scale tree is the world's own (`docs/VIEWING.md`, "How much is drawn") and
//! this is not a second one: it is inside one node, where the world has twenty
//! thousand bodies side by side and nothing between them and the whole.

use std::cell::RefCell;
use std::sync::Arc;

use phys::math::{v3, Vec3};
use phys::view::Speck;

use crate::picture::Looks;

/// Some bodies near one another. Lengths are in units of the node's radius.
#[derive(Debug, Clone)]
pub struct Cell {
    /// The middle of their mass, and how fast it goes.
    pub at: Vec3,
    pub vel: Vec3,
    /// How far all of every one of them is from there at most, and how much
    /// further that may be a second later or before.
    pub reach: f64,
    pub stray: f64,
    /// How spread their middles are about it: the root of the mean square, by
    /// mass, in all three directions together.
    pub spread: f64,
    /// How far the middle of the furthest is from it.
    pub furthest: f64,
    /// The least and the most of their radii, and the mean square, by mass.
    pub least: f64,
    pub most: f64,
    pub square: f64,
    /// Which they are, in the crowd's order.
    pub first: usize,
    pub last: usize,
    /// The next cell that is not in this one.
    next: usize,
    leaf: bool,
}

/// What is met on a walk.
pub enum Met<'a> {
    /// A group; whether to go into it.
    Group(&'a Cell),
    /// One body: its place in the crowd's order. The answer is not looked at.
    One(usize),
}

#[derive(Debug, Clone, Default)]
pub struct Crowd {
    /// The bodies in order, by their places in the list they came in.
    pub order: Vec<u32>,
    /// Where in the order each is; `u32::MAX` for one that is not in it.
    places: Vec<u32>,
    cells: Vec<Cell>,
    /// What `picture` last made of how they look, in this order: kept here so that
    /// it goes when they do.
    pub looks: RefCell<Option<Arc<Looks>>>,
}

/// As few as are not worth dividing.
const FEW: usize = 2;
const LEVELS: u32 = 21;

impl Crowd {
    /// Of all the bodies from the `from`th on.
    pub fn of(specks: &[Speck], from: usize) -> Crowd {
        let place = |s: &Speck| v3(s.pos[0] as f64, s.pos[1] as f64, s.pos[2] as f64);
        let from = from.min(specks.len());
        let (mut low, mut high) = (v3(f64::INFINITY, f64::INFINITY, f64::INFINITY), v3(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY));
        for s in &specks[from..] {
            let p = place(s);
            low = v3(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z));
            high = v3(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z));
        }
        let side = (high.x - low.x).max(high.y - low.y).max(high.z - low.z).max(1e-300);
        // Which eighth of which eighth, coarsest first: near in the order is near.
        let code = |s: &Speck| {
            let p = place(s) - low;
            let grid = |x: f64| ((x / side * (1u64 << LEVELS) as f64) as u64).min((1 << LEVELS) - 1);
            apart(grid(p.x)) << 2 | apart(grid(p.y)) << 1 | apart(grid(p.z))
        };
        let mut all: Vec<(u64, u32)> = specks[from..].iter().enumerate().map(|(k, s)| (code(s), (from + k) as u32)).collect();
        all.sort_unstable();
        let mut out = Crowd { order: all.iter().map(|a| a.1).collect(), places: vec![u32::MAX; specks.len()], cells: Vec::with_capacity(all.len()), ..Default::default() };
        for (k, &i) in out.order.iter().enumerate() {
            out.places[i as usize] = k as u32;
        }
        if !all.is_empty() {
            out.divide(specks, &all, 0, all.len(), 3 * (LEVELS as i32 - 1));
        }
        out
    }

    fn divide(&mut self, specks: &[Speck], all: &[(u64, u32)], first: usize, last: usize, mut shift: i32) {
        let me = self.cells.len();
        self.cells.push(sum(specks, &self.order[first..last], first));
        if last - first > FEW {
            // Past the levels at which they are all in one eighth.
            let apart = all[first].0 ^ all[last - 1].0;
            while shift >= 0 && apart >> shift == 0 {
                shift -= 3;
            }
            if shift >= 0 {
                self.cells[me].leaf = false;
                let mut from = first;
                while from < last {
                    let digit = all[from].0 >> shift;
                    let to = from + all[from..last].partition_point(|a| a.0 >> shift == digit);
                    self.divide(specks, all, from, to, shift - 3);
                    from = to;
                }
            }
        }
        self.cells[me].next = self.cells.len();
    }

    /// Go through it, into the groups that are said to be worth it.
    pub fn walk(&self, mut into: impl FnMut(Met) -> bool) {
        let mut k = 0;
        while let Some(c) = self.cells.get(k) {
            // One alone is asked after once.
            if c.last - c.first > 1 && !into(Met::Group(c)) {
                k = c.next;
                continue;
            }
            if c.leaf {
                (c.first..c.last).for_each(|i| {
                    into(Met::One(i));
                });
            }
            k += 1;
        }
    }

    /// Where in the order the `k`th of the list is.
    pub fn place(&self, k: usize) -> Option<usize> {
        self.places.get(k).filter(|p| **p != u32::MAX).map(|p| *p as usize)
    }
}

/// The bits of a number, three apart.
fn apart(x: u64) -> u64 {
    let mut x = x & 0x1f_ffff;
    x = (x | x << 32) & 0x1f00000000ffff;
    x = (x | x << 16) & 0x1f0000ff0000ff;
    x = (x | x << 8) & 0x100f00f00f00f00f;
    x = (x | x << 4) & 0x10c30c30c30c30c3;
    (x | x << 2) & 0x1249249249249249
}

fn sum(specks: &[Speck], who: &[u32], first: usize) -> Cell {
    let v = |a: [f32; 3]| v3(a[0] as f64, a[1] as f64, a[2] as f64);
    let each = || who.iter().map(|&i| &specks[i as usize]);
    let mass: f64 = each().map(|s| s.mass as f64).sum();
    let weigh = |s: &Speck| if mass > 0.0 { s.mass as f64 / mass } else { 1.0 / who.len() as f64 };
    let (mut at, mut vel, mut square) = (Vec3::ZERO, Vec3::ZERO, 0.0);
    for s in each() {
        let w = weigh(s);
        at += v(s.pos).scale(w);
        vel += v(s.vel).scale(w);
        square += w * (s.radius as f64).powi(2);
    }
    let mut c = Cell { at, vel, reach: 0.0, stray: 0.0, spread: 0.0, furthest: 0.0, least: f64::INFINITY, most: 0.0, square, first, last: first + who.len(), next: 0, leaf: true };
    for s in each() {
        let off = (v(s.pos) - at).norm();
        let size = s.radius as f64;
        c.reach = c.reach.max(off + size.max(s.half.iter().map(|x| *x as f64).sum()));
        c.stray = c.stray.max((v(s.vel) - vel).norm());
        c.spread += weigh(s) * off * off;
        c.furthest = c.furthest.max(off);
        c.least = c.least.min(size);
        c.most = c.most.max(size);
    }
    c.spread = c.spread.sqrt();
    c
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two clusters, a far straggler, and some that are in one place.
    fn some() -> Vec<Speck> {
        let mut x = 7u64;
        let mut draw = || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 40) as f32 / (1u64 << 24) as f32 - 0.5
        };
        (0..3000)
            .map(|k| {
                let middle = [[-0.6f32, 0.0, 0.1], [0.5, 0.3, -0.2], [40.0, 0.0, 0.0]][if k == 77 { 2 } else { k % 2 }];
                let wide = if k % 100 == 3 { 0.0 } else { 0.4 };
                Speck {
                    pos: middle.map(|m| m + wide * draw()),
                    vel: [draw(), draw(), 3.0 + draw()],
                    radius: 0.01 + 0.01 * draw(),
                    mass: 2.0 + draw(),
                    ..Default::default()
                }
            })
            .collect()
    }

    #[test]
    fn everybody_is_met_once_and_is_where_its_groups_say() {
        let specks = some();
        let c = Crowd::of(&specks, 10);
        let mut met = vec![0; specks.len()];
        let mut within: Vec<Cell> = Vec::new();
        let mut groups = 0;
        c.walk(|m| {
            match m {
                Met::Group(g) => {
                    groups += 1;
                    within.retain(|w| w.last > g.first);
                    assert!(within.iter().all(|w| w.first <= g.first && g.last <= w.last), "a group is in what it was met in");
                    within.push(g.clone());
                }
                Met::One(i) => {
                    let k = c.order[i] as usize;
                    assert_eq!(c.place(k), Some(i));
                    met[k] += 1;
                    let s = &specks[k];
                    for dt in [0.0f32, 0.7, -2.0] {
                        let p = s.at(dt);
                        let p = v3(p[0] as f64, p[1] as f64, p[2] as f64);
                        for g in within.iter().filter(|g| g.first <= i && i < g.last) {
                            let off = (p - g.at - g.vel.scale(dt as f64)).norm() + s.radius as f64;
                            let reach = g.reach + g.stray * dt.abs() as f64;
                            assert!(off <= reach * (1.0 + 1e-5) + 1e-5, "{off} from the middle of a group that reaches {reach}");
                        }
                    }
                }
            }
            true
        });
        assert!(met[..10].iter().all(|n| *n == 0) && met[10..].iter().all(|n| *n == 1), "each once, and none before the tenth");
        assert_eq!(c.place(3), None);
        assert!(groups > 500 && groups < 6000, "{groups} groups");
    }

    /// Gone into only where it matters, few are asked after: what it is for.
    #[test]
    fn a_far_corner_is_found_without_going_through_them_all() {
        let specks = some();
        let c = Crowd::of(&specks, 0);
        let (mut asked, mut found) = (0, 0);
        let there = v3(-0.7, 0.05, 0.05);
        c.walk(|m| {
            asked += 1;
            match m {
                Met::Group(g) => (g.at - there).norm() - g.reach < 0.08,
                Met::One(i) => {
                    let p = specks[c.order[i] as usize].pos;
                    found += ((v3(p[0] as f64, p[1] as f64, p[2] as f64) - there).norm() < 0.08) as usize;
                    false
                }
            }
        });
        let truth = specks.iter().filter(|s| (v3(s.pos[0] as f64, s.pos[1] as f64, s.pos[2] as f64) - there).norm() < 0.08).count();
        assert!(truth > 0 && found == truth, "{found} of {truth}");
        assert!(asked < 400, "{asked} asked after to find {truth} of 3000");
    }

    #[test]
    fn nobody_is_a_crowd_of_none() {
        Crowd::of(&[], 0).walk(|_| panic!("nobody is there"));
        Crowd::of(&some(), 5000).walk(|_| panic!("nobody is there"));
    }
}
