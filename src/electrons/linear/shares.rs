//! Stratmann's shares of space in the box, and their gradients, for many points
//! at once: [`super::periodic::share`] and [`super::periodic::share_gradient`]
//! with the search for the atoms round a point made beforehand.
//!
//! Those two answer for one point from nothing. They ask every atom for the
//! images near the point, twice, and hand back lists; over a grid of a million
//! points that was a fifth of a box's forces and most of what laying the grids
//! down cost. The atoms are the same for every point of a grid, so the cell is
//! cut into cubes here and each cube told, once, which images are nearest its
//! middle, in order: those within any distance of a point in it are then the
//! first so many of its list. The partition is the same one, by the same
//! screens, and the two functions above are what the tests hold it to and what a
//! point falls back on whose neighbours reach past its cube's list.

use super::super::gradient::{Moved, SharesMoving};
use super::super::grid::{STRATMANN_A, STRATMANN_RATIO};
use super::super::scf::parallel_in_turn;
use std::sync::{Arc, Mutex};
use super::periodic::{self, atoms_near, Cell};

/// Images in a cube's list. Those that compete for a point between two waters
/// are some fifty; a point with more is far from every atom and goes the long
/// way round.
const LISTED: f64 = 600.0;

/// Images in an atom's list. Few enter an atom's cell function at any one
/// point, but they can be five times its distance away.
const ROUND: f64 = 8000.0;

/// A cell function this much of the nearest atom's is taken as nothing: some ten
/// compete at a point, so what is left out of a share is below its own rounding.
/// Its slope falls as the three quarters power near a cell's edge, so what is
/// left out of a gradient is below 1e-11 of a bohr's inverse.
/// (`periodic::LOST` is 1e-20, for shares to the bit.)
const LOST: f64 = 1e-15;

/// How many atoms are taken together.
const RUN: usize = 8;

/// How many images are asked at a time whether they enter a product.
const ASKED: usize = 16;

/// Cubes along the distance from one atom to the next.
const CUBES: f64 = 3.0;

/// The images round one cube, nearest its middle first.
struct Nearby {
    middle: [f64; 3],
    atom: Vec<u32>,
    x: [Vec<f64>; 3],
    /// Distance from the middle, ascending.
    from: Vec<f64>,
}

/// The images round one atom, nearest first, itself left out: from it to each,
/// and how far that is.
struct Round {
    atom: Vec<u32>,
    /// To it, and `1 / (a R)`: side by side, since what is read of the list is
    /// one image in ten, and apart they were four waits for memory each.
    to: Vec<[f64; 4]>,
    apart: Vec<f64>,
    /// `to` and `a R` again, for asking which enter.
    asked: [Vec<f32>; 3],
    within: Vec<f32>,
}

/// The factors of one atom's cell function that are not one: the first `n` of
/// each of these, which only ever grow.
#[derive(Default)]
struct Factors {
    n: usize,
    /// Its place in the atom's list, and `1 / (a R)` for that image.
    which: Vec<u32>,
    over: Vec<f64>,
    /// The image's distance from the point.
    r: Vec<f64>,
    /// `mu / a` and the factor.
    u: Vec<f64>,
    s: Vec<f64>,
}

/// An atom whose cell function is not zero at the point.
#[derive(Clone, Copy)]
struct Competitor {
    x: [f64; 3],
    r: f64,
    atom: usize,
    own: bool,
}

/// Room for one point's working, kept from one point to the next.
#[derive(Default)]
pub struct Working {
    r: Vec<f64>,
    near_x: [Vec<f64>; 3],
    near_r: Vec<f64>,
    near_atom: Vec<u32>,
    left: Vec<Competitor>,
    values: Vec<f64>,
    factors: Vec<Factors>,
}

/// A cell's atoms and the images round them, for an engine: every list nearest first.
pub struct Lists {
    pub lengths: [f64; 3],
    pub cubes: [usize; 3],
    /// Cubes, `at[0] cubes[1] cubes[2] + at[1] cubes[2] + at[2]`: where each one's list
    /// begins and how long it is. Then the same for each atom.
    pub ranges: Vec<[u32; 2]>,
    /// An image's place and its distance from the cube's middle; and which atom's it is.
    pub near: Vec<[f64; 4]>,
    pub near_atom: Vec<u32>,
    /// From an atom to an image, and `1 / (a R)`; and which atom's it is. A list ends in
    /// images infinitely far away.
    pub round: Vec<[f64; 4]>,
    pub round_atom: Vec<u32>,
    pub atoms: Vec<[f64; 3]>,
    /// A cube's list is complete to here, and an atom's to there.
    pub reach: f64,
    pub wide: f64,
    /// A cell function this much of the nearest atom's is nothing.
    pub lost: f64,
}

/// Adds up the partition's gradient over many points. The core crate carries no GPU code;
/// `phys-gpu` implements this and a program that wants it installs it.
pub trait ShareEngine: Send + Sync {
    /// `sum_p w_p d share(owner_p, p) / dR` for each atom, a point moving with its owner,
    /// and which of the points it left out (more neighbours than it has room for): the
    /// processor's. `None` if it cannot do any.
    fn moved(&self, lists: &Lists, of: &[Moved]) -> Option<(Vec<[f64; 3]>, Vec<u32>)>;
    fn name(&self) -> &str;
}

static ENGINE: Mutex<Option<Arc<dyn ShareEngine>>> = Mutex::new(None);

/// Install an engine for this process (`None` removes it).
pub fn set_share_engine(engine: Option<Arc<dyn ShareEngine>>) {
    *ENGINE.lock().expect("the share engine") = engine;
}

/// The atoms of a cell, ready to be asked whose a point is.
pub struct Partition {
    cell: Cell,
    atoms: Vec<[f64; 3]>,
    cubes: [usize; 3],
    nearby: Vec<Nearby>,
    /// Every cube's list is complete to here.
    reach: f64,
    round: Vec<Round>,
    /// And every atom's to here.
    wide: f64,
}

/// `|x_i - c|` for each of the places from `r.len()` on, up to `to`.
#[inline(always)]
fn distances(x: &[Vec<f64>; 3], c: [f64; 3], to: usize, r: &mut Vec<f64>) {
    let from = r.len();
    if to <= from {
        return;
    }
    r.resize(to, 0.0);
    let (x, y, z) = (&x[0][from..to], &x[1][from..to], &x[2][from..to]);
    for ((r, (x, y)), z) in r[from..].iter_mut().zip(x.iter().zip(y)).zip(z) {
        let d = [x - c[0], y - c[1], z - c[2]];
        *r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    }
}

/// Whether any `mu = (rk - r) / |x - xk|` over a list is above `-a` (`ONE`: a
/// factor that is not exactly one) or at least `a` (a factor of exactly zero).
/// The atom against itself is `0 / 0`, which is neither.
///
/// Here and below, what runs in vectors is written out in plain loops: a
/// closure is compiled for any processor, not for the one asked about.
#[inline(always)]
fn any<const ONE: bool>(x: [&[f64]; 3], r: &[f64], xk: [f64; 3], rk: f64) -> bool {
    let (mut x, mut y, mut z, mut r) = (x[0].chunks_exact(RUN), x[1].chunks_exact(RUN), x[2].chunks_exact(RUN), r.chunks_exact(RUN));
    for (((x, y), z), r) in (&mut x).zip(&mut y).zip(&mut z).zip(&mut r) {
        let mut found = [false; RUN];
        for l in 0..RUN {
            let d = [x[l] - xk[0], y[l] - xk[1], z[l] - xk[2]];
            let mu = (rk - r[l]) / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            found[l] = if ONE { mu > -STRATMANN_A } else { mu >= STRATMANN_A };
        }
        if found.contains(&true) {
            return true;
        }
    }
    let (x, y, z, r) = (x.remainder(), y.remainder(), z.remainder(), r.remainder());
    for l in 0..r.len() {
        let d = [x[l] - xk[0], y[l] - xk[1], z[l] - xk[2]];
        let mu = (rk - r[l]) / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if if ONE { mu > -STRATMANN_A } else { mu >= STRATMANN_A } {
            return true;
        }
    }
    false
}

/// The cell function of an atom `rk` from the point, `v` from it to the point,
/// over the first `n` of its list, the factors that are not one left in `f`;
/// zero as soon as it is below `least`.
#[inline(always)]
fn product(list: &Round, n: usize, v: [f64; 3], rk: f64, least: f64, f: &mut Factors) -> f64 {
    if f.r.len() < n + ASKED {
        f.which.resize(n + ASKED, 0);
        for v in [&mut f.over, &mut f.r, &mut f.u, &mut f.s] {
            v.resize(n + ASKED, 0.0);
        }
    }
    f.n = 0;
    let near = v.map(|x| x as f32);
    let mut count = 0;
    let mut out = 1.0;
    // Those that make a cell function nothing are mostly near it: a few, then
    // more.
    let (mut from, mut step, mut done) = (0, 4 * ASKED, 0);
    while from < n {
        let to = (from + step).min(n.next_multiple_of(ASKED));
        step *= 4;
        while from < to {
            let at = from..from + ASKED;
            let run = |v: &'_ [f32]| -> [f32; ASKED] { v[at.clone()].try_into().expect("lists end on a whole run") };
            let (x, y, z, most) = (run(&list.asked[0]), run(&list.asked[1]), run(&list.asked[2]), run(&list.within));
            // Which may be anything but one: `mu > -a`, that is `r < rk + a R`,
            // asked of the squares, without a root or a division. One in ten is,
            // so it is asked in single precision, a good deal wider than that
            // can be wrong; one let in for nothing is a factor of exactly one.
            let mut within = [0u32; ASKED];
            for l in 0..ASKED {
                let d = [near[0] - x[l], near[1] - y[l], near[2] - z[l]];
                let most = rk as f32 + most[l];
                within[l] = if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] <= most * most * 1.0001 + 1e-3 { 1 << l } else { 0 };
            }
            let mut left = 0;
            for w in &within {
                left |= w;
            }
            while left != 0 {
                f.which[count] = from as u32 + left.trailing_zeros();
                left &= left - 1;
                count += 1;
            }
            from += ASKED;
        }
        let (had, m) = (done, count);
        done = m;
        for i in had..m {
            let j = f.which[i] as usize;
            let [x, y, z, over] = list.to[j];
            let d = [v[0] - x, v[1] - y, v[2] - z];
            f.r[i] = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            f.over[i] = over;
        }
        let (over, r, u, s) = (&f.over[had..m], &mut f.r[had..m], &mut f.u[had..m], &mut f.s[had..m]);
        for i in 0..m - had {
            r[i] = r[i].sqrt();
            u[i] = (rk - r[i]) * over[i];
            // `stratmann_s`.
            let (u, u2) = (u[i], u[i] * u[i]);
            let g = u * (35.0 + u2 * (-35.0 + u2 * (21.0 - 5.0 * u2))) * (1.0 / 16.0);
            let between = 0.5 * (1.0 - g);
            let one = if u <= -1.0 { 1.0 } else { between };
            s[i] = if u >= 1.0 { 0.0 } else { one };
        }
        let mut four = [1.0; 4];
        let mut parts = s.chunks_exact(4);
        for q in &mut parts {
            for l in 0..4 {
                four[l] *= q[l];
            }
        }
        out *= four.iter().product::<f64>() * parts.remainder().iter().product::<f64>();
        if out < least {
            return 0.0;
        }
    }
    f.n = done;
    out
}

/// What a point's share is, as [`Partition::weigh`] finds it.
enum Found {
    None,
    Whole,
    /// Shared among the first so many of `Working::left`, whose cell functions
    /// (`values`, their sum here) and factors are in `Working`; the point where
    /// the lists have it.
    Between(f64, [f64; 3]),
    /// Its neighbours reach past the lists.
    Far,
}

impl Partition {
    /// `atoms` are positions in the cell.
    pub fn new(cell: &Cell, atoms: &[[f64; 3]]) -> Partition {
        let volume = cell.volume();
        let apart = (volume / atoms.len().max(1) as f64).cbrt();
        let cubes: [usize; 3] = cell.sides().map(|l| ((CUBES * l / apart).ceil() as usize).max(1));
        let reach = apart * (LISTED * 3.0 / (4.0 * std::f64::consts::PI)).cbrt();
        let count = cubes.iter().product();
        let made = super::super::scf::parallel_interleaved(count, &|it: &mut dyn Iterator<Item = usize>| {
            it.map(|c| {
                let at = [c / (cubes[1] * cubes[2]), c / cubes[2] % cubes[1], c % cubes[2]];
                let mut middle: [f64; 3] = std::array::from_fn(|e| (at[e] as f64 + 0.5) * cell.lengths[e] / cubes[e] as f64);
                if !cell.is_square() {
                    let [_, y, z]: [f64; 3] = std::array::from_fn(|e| middle[e] / cell.lengths[e]);
                    middle = [middle[0] + y * cell.lean[0] + z * cell.lean[1], middle[1] + z * cell.lean[2], middle[2]];
                }
                let mut found = atoms_near(cell, atoms, middle, reach);
                found.sort_by(|a, b| a.2.total_cmp(&b.2));
                (c, Nearby { middle, atom: found.iter().map(|x| x.0 as u32).collect(), x: std::array::from_fn(|e| found.iter().map(|x| x.1[e]).collect()), from: found.iter().map(|x| x.2).collect() })
            }).collect::<Vec<_>>()
        });
        let mut nearby: Vec<_> = made.into_iter().flatten().collect();
        nearby.sort_by_key(|x| x.0);
        let wide = apart * (ROUND * 3.0 / (4.0 * std::f64::consts::PI)).cbrt();
        let round = atoms.iter().map(|x| {
            let mut found = atoms_near(cell, atoms, *x, wide);
            found.retain(|y| y.2 > 0.0);
            found.sort_by(|a, b| a.2.total_cmp(&b.2));
            // To a whole run, with images nothing is as near as.
            let nowhere = (0, [f64::INFINITY; 3], f64::MAX);
            found.resize(found.len().next_multiple_of(ASKED), nowhere);
            Round { atom: found.iter().map(|y| y.0 as u32).collect(), to: found.iter().map(|y| [y.1[0] - x[0], y.1[1] - x[1], y.1[2] - x[2], 1.0 / (STRATMANN_A * y.2)]).collect(), asked: std::array::from_fn(|e| found.iter().map(|y| (y.1[e] - x[e]) as f32).collect()), apart: found.iter().map(|y| y.2).collect(), within: found.iter().map(|y| if y.2 == f64::MAX { 0.0 } else { (STRATMANN_A * y.2) as f32 }).collect() }
        }).collect();
        Partition { cell: *cell, atoms: atoms.to_vec(), cubes, nearby: nearby.into_iter().map(|x| x.1).collect(), reach, round, wide }
    }

    /// The share of `p` that atom `owner` takes: [`periodic::share`]'s, to
    /// rounding (the factors are multiplied in another order).
    pub fn share(&self, owner: usize, p: [f64; 3], w: &mut Working) -> f64 {
        match self.weigh(owner, p, w) {
            Found::None => 0.0,
            Found::Whole => 1.0,
            Found::Between(total, _) => w.left.iter().zip(&w.values).filter(|(c, _)| c.own).map(|(_, v)| v / total).sum(),
            Found::Far => periodic::share(&self.cell, &self.atoms, self.atoms[owner], p),
        }
    }

    /// `weight` times the gradient of that share, the point moving with its
    /// owner, added to each atom's place in `g`: [`periodic::share_gradient`]'s,
    /// to rounding.
    ///
    /// With `P_k` the competitors' cell functions, `T` their sum and `s` the
    /// owner's share, `ds = s (d ln P_own - sum_k (P_k / T) d ln P_k)`: once the
    /// functions are known each competitor's factors are met with one number, and
    /// go straight to the atoms they concern.
    pub fn add_gradient(&self, owner: usize, p: [f64; 3], weight: f64, w: &mut Working, g: &mut [[f64; 3]]) {
        match self.weigh(owner, p, w) {
            Found::None | Found::Whole => {}
            Found::Far => {
                for (c, d) in periodic::share_gradient(&self.cell, &self.atoms, owner, p) {
                    for e in 0..3 {
                        g[c][e] += weight * d[e];
                    }
                }
            }
            Found::Between(total, p) => self.contract(owner, p, weight, total, w, g),
        }
    }

    /// [`periodic::share_gradient`], as it gives it: a list of the atoms with a
    /// part in it.
    pub fn gradient(&self, owner: usize, p: [f64; 3]) -> Vec<(usize, [f64; 3])> {
        thread_local! {
            static ROOM: std::cell::RefCell<(Working, Vec<[f64; 3]>)> = std::cell::RefCell::default();
        }
        ROOM.with(|room| {
            let (w, g) = &mut *room.borrow_mut();
            g.clear();
            g.resize(self.atoms.len(), [0.0; 3]);
            self.add_gradient(owner, p, 1.0, w, g);
            g.iter().enumerate().filter(|(_, x)| **x != [0.0; 3]).map(|(c, x)| (c, *x)).collect()
        })
    }

    fn lists(&self) -> Lists {
        let (mut ranges, mut near, mut near_atom, mut round, mut round_atom) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for c in &self.nearby {
            ranges.push([near.len() as u32, c.from.len() as u32]);
            near.extend((0..c.from.len()).map(|i| [c.x[0][i], c.x[1][i], c.x[2][i], c.from[i]]));
            near_atom.extend_from_slice(&c.atom);
        }
        for a in &self.round {
            ranges.push([round.len() as u32, a.to.len() as u32]);
            round.extend_from_slice(&a.to);
            round_atom.extend_from_slice(&a.atom);
        }
        Lists { lengths: self.cell.lengths, cubes: self.cubes, ranges, near, near_atom, round, round_atom, atoms: self.atoms.clone(), reach: self.reach, wide: self.wide, lost: LOST }
    }

    /// Many points' gradients against their weights, added for each atom: by the engine
    /// installed, if it can, and the processor.
    pub fn moved(&self, of: &[Moved]) -> Vec<[f64; 3]> {
        // What an engine is given is a cell with square corners.
        let engine = ENGINE.lock().expect("the share engine").clone().filter(|_| self.cell.is_square());
        if let Some((mut g, left)) = engine.and_then(|e| e.moved(&self.lists(), of)) {
            let left: Vec<Moved> = left.iter().map(|&i| of[i as usize]).collect();
            for (a, b) in g.iter_mut().zip(self.moved_here(&left)) {
                (0..3).for_each(|e| a[e] += b[e]);
            }
            return g;
        }
        self.moved_here(of)
    }

    fn moved_here(&self, of: &[Moved]) -> Vec<[f64; 3]> {
        // Neighbours cost alike.
        const SOME: usize = 256;
        let mut parts: Vec<(usize, Vec<[f64; 3]>)> = parallel_in_turn(of.len().div_ceil(SOME), &|it: &mut dyn Iterator<Item = usize>| {
            let mut w = Working::default();
            it.map(|part| {
                let mut g = vec![[0.0; 3]; self.atoms.len()];
                for m in &of[part * SOME..((part + 1) * SOME).min(of.len())] {
                    self.add_gradient(m.owner, m.at, m.weight, &mut w, &mut g);
                }
                (part, g)
            }).collect::<Vec<_>>()
        }).into_iter().flatten().collect();
        // In their order, so that the sum is the same whatever the threads.
        parts.sort_by_key(|x| x.0);
        let mut g = vec![[0.0; 3]; self.atoms.len()];
        for (_, part) in parts {
            g.iter_mut().zip(&part).for_each(|(a, b)| (0..3).for_each(|e| a[e] += b[e]));
        }
        g
    }

    fn weigh(&self, owner: usize, p: [f64; 3], w: &mut Working) -> Found {
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") {
            // SAFETY: the processor has the feature the function is compiled for.
            return unsafe { self.weigh_avx2(owner, p, w) };
        }
        self.weigh_body(owner, p, w)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn weigh_avx2(&self, owner: usize, p: [f64; 3], w: &mut Working) -> Found {
        self.weigh_body(owner, p, w)
    }

    /// The screens are `periodic`'s (`contest`, `own_cell_is_whole`,
    /// `cell_is_zero`), in the same order, and argued there.
    #[inline(always)]
    fn weigh_body(&self, owner: usize, p: [f64; 3], w: &mut Working) -> Found {
        const A: f64 = STRATMANN_A;
        let q = STRATMANN_RATIO;
        // Into the cell, the owner's image going with the point.
        let (p, by) = self.cell.brought_in(p);
        let o = self.atoms[owner];
        let o: [f64; 3] = std::array::from_fn(|e| o[e] - by[e]);
        let up = self.cell.upright(p);
        let at: [usize; 3] = std::array::from_fn(|e| ((up[e] / self.cell.lengths[e] * self.cubes[e] as f64).max(0.0) as usize).min(self.cubes[e] - 1));
        let l = &self.nearby[(at[0] * self.cubes[1] + at[1]) * self.cubes[2] + at[2]];
        let off = ((p[0] - l.middle[0]).powi(2) + (p[1] - l.middle[1]).powi(2) + (p[2] - l.middle[2]).powi(2)).sqrt();
        let r_own = ((p[0] - o[0]).powi(2) + (p[1] - o[1]).powi(2) + (p[2] - o[2]).powi(2)).sqrt();
        // Everybody within `reach` of the point is among the first so many of the
        // list; rounding is given a billionth.
        let within = |reach: f64| {
            let to = (reach + off) * (1.0 + 1e-9);
            (to <= self.reach).then(|| l.from.partition_point(|d| *d <= to))
        };
        w.r.clear();
        let Some(n) = l.from.first().and_then(|first| within(first + off)) else { return Found::Far };
        distances(&l.x, p, n, &mut w.r);
        let r_min = w.r.iter().copied().fold(r_own, f64::min);
        if r_own >= q * r_min {
            return Found::None;
        }
        let Some(n) = within(q * r_min) else { return Found::Far };
        distances(&l.x, p, n, &mut w.r);
        // The near ones by themselves, the owner's image found among them.
        w.near_r.clear();
        w.near_atom.clear();
        w.near_x.iter_mut().for_each(|x| x.clear());
        let (mut own, mut nearest) = (usize::MAX, 0);
        for i in 0..n.min(w.r.len()) {
            if w.r[i] < q * r_min {
                let k = w.near_r.len();
                if l.atom[i] as usize == owner && (0..3).all(|e| (l.x[e][i] - o[e]).abs() < 1e-3) {
                    own = k;
                }
                w.near_r.push(w.r[i]);
                w.near_atom.push(l.atom[i]);
                for e in 0..3 {
                    w.near_x[e].push(l.x[e][i]);
                }
                if w.near_r[k] < w.near_r[nearest] {
                    nearest = k;
                }
            }
        }
        if own == usize::MAX {
            return Found::Far;
        }
        let (x, r) = ([&w.near_x[0][..], &w.near_x[1][..], &w.near_x[2][..]], &w.near_r[..]);
        let place = |k: usize| [x[0][k], x[1][k], x[2][k]];
        if own == nearest && !any::<true>(x, r, place(own), r[own]) {
            return Found::Whole;
        }
        // Zero for a factor of zero, `mu >= a`.
        let zero = |k: usize| {
            let (a, b) = (place(k), place(nearest));
            let d = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
            (r[k] - r[nearest]) / d >= A || any::<false>(x, r, a, r[k])
        };
        if zero(own) {
            return Found::None;
        }
        // The cell functions, each over everybody who can enter it: `mu > -a`
        // needs `r < rk + a R`, and `r` is at least `R - rk`, so `R` is below
        // `2 rk / (1 - a)`. A competitor that is nothing beside the nearest is
        // left out. A third to a half of them are, most of them early.
        w.left.clear();
        w.values.clear();
        w.factors.resize_with(w.factors.len().max(r.len()), Factors::default);
        let mut total = 0.0;
        let mut least = 0.0;
        // The nearest first, then the owner: both decide what the rest cost.
        for i in 0..r.len() + 2 {
            let k = match i { 0 => nearest, 1 => own, i => i - 2 };
            if i == 1 && own == nearest || i > 1 && (k == nearest || k == own || zero(k)) {
                continue;
            }
            let atom = w.near_atom[k] as usize;
            let list = &self.round[atom];
            let to = 2.0 * r[k] / (1.0 - A) * (1.0 + 1e-9);
            if to > self.wide {
                return Found::Far;
            }
            let x = place(k);
            let v = product(list, list.apart.partition_point(|d| *d <= to), [p[0] - x[0], p[1] - x[1], p[2] - x[2]], r[k], least, &mut w.factors[w.left.len()]);
            if i == 0 {
                least = LOST * v;
            }
            if v == 0.0 {
                if k == own {
                    return Found::None;
                }
                continue;
            }
            total += v;
            w.values.push(v);
            w.left.push(Competitor { x, r: r[k], atom, own: k == own });
        }
        if total > 0.0 { Found::Between(total, p) } else { Found::None }
    }

    fn contract(&self, owner: usize, p: [f64; 3], weight: f64, total: f64, w: &mut Working, g: &mut [[f64; 3]]) {
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") {
            // SAFETY: the processor has the feature the function is compiled for.
            return unsafe { self.contract_avx2(owner, p, weight, total, w, g) };
        }
        self.contract_body(owner, p, weight, total, w, g)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn contract_avx2(&self, owner: usize, p: [f64; 3], weight: f64, total: f64, w: &mut Working, g: &mut [[f64; 3]]) {
        self.contract_body(owner, p, weight, total, w, g)
    }

    #[inline(always)]
    fn contract_body(&self, owner: usize, p: [f64; 3], weight: f64, total: f64, w: &mut Working, g: &mut [[f64; 3]]) {
        const A: f64 = STRATMANN_A;
        let (mut mine, mut others) = (0.0, 0.0);
        for (c, v) in w.left.iter().zip(&w.values) {
            *(if c.own { &mut mine } else { &mut others }) += v / total;
        }
        for ((c, v), f) in w.left.iter().zip(&w.values).zip(&w.factors) {
            // What `d ln P_k` is met with. The owner's `1 - s` is the others'
            // shares added, which does not lose them where `s` is nearly one.
            let by = weight * mine * if c.own { others } else { -v / total };
            if by == 0.0 || *v == 0.0 {
                continue;
            }
            // d mu = (d r_k - d r_j - mu d R) / R, term by term over who moves.
            let (mut sum, mut points, mut turns) = (0.0, [0.0; 3], [0.0; 3]);
            let (m, list) = (f.n, &self.round[c.atom]);
            for from in (0..m).step_by(RUN) {
                let len = RUN.min(m - from);
                let at = from..from + len;
                let (mut along, mut point, mut turn) = ([0.0; RUN], [[0.0; RUN]; 3], [[0.0; RUN]; 3]);
                let (u, s, over, r) = (&f.u[at.clone()], &f.s[at.clone()], &f.over[at.clone()], &f.r[at.clone()]);
                for i in 0..len {
                    // `stratmann_slope`, over the factor and the distance.
                    let t = 1.0 - u[i] * u[i];
                    let slope = if u[i] <= -1.0 { 0.0 } else { -35.0 / 32.0 * t * t * t };
                    along[i] = by * slope / s[i] * over[i];
                }
                // Over the distance from the point, and `mu` over that between.
                let (mut to_point, mut to_atom) = ([0.0; RUN], [0.0; RUN]);
                for i in 0..len {
                    to_point[i] = along[i] / r[i];
                    to_atom[i] = along[i] * u[i] * over[i] * (A * A);
                }
                for e in 0..3 {
                    let (v, point, turn) = (p[e] - c.x[e], &mut point[e], &mut turn[e]);
                    let mut to = [0.0; RUN];
                    for (to, j) in to.iter_mut().zip(&f.which[at.clone()]) {
                        *to = list.to[*j as usize][e];
                    }
                    for i in 0..len {
                        point[i] = to_point[i] * (v - to[i]);
                        turn[i] = -to_atom[i] * to[i];
                    }
                }
                sum += along.iter().sum::<f64>();
                for e in 0..3 {
                    points[e] += point[e].iter().sum::<f64>();
                    turns[e] += turn[e].iter().sum::<f64>();
                }
                for (i, j) in f.which[at].iter().enumerate() {
                    let to = &mut g[list.atom[*j as usize] as usize];
                    for e in 0..3 {
                        to[e] += point[e][i] + turn[e][i];
                    }
                }
            }
            for e in 0..3 {
                let k = sum * (p[e] - c.x[e]) / c.r;
                g[owner][e] += k - points[e];
                g[c.atom][e] -= k + turns[e];
            }
        }
    }
}

impl SharesMoving for Partition {
    fn gradient(&self, owner: usize, p: [f64; 3]) -> Vec<(usize, [f64; 3])> {
        Partition::gradient(self, owner, p)
    }

    fn moved(&self, of: &[Moved]) -> Option<Vec<[f64; 3]>> {
        Some(Partition::moved(self, of))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The partition asked through its lists is the partition asked from
    /// nothing: every share and every gradient, at points near atoms, between
    /// them, far out in other cells, in a crowded cell and in one so empty that
    /// the lists do not reach.
    #[test]
    fn the_lists_give_the_same_shares_and_gradients() {
        let mut seed = 77u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for (lengths, na) in [([9.0, 11.0, 10.0], 18), ([17.0, 14.0, 21.0], 3), ([8.0, 8.0, 8.0], 1)] {
            let cell = Cell::of(lengths);
            let mut atoms: Vec<[f64; 3]> = Vec::new();
            while atoms.len() < na {
                let x: [f64; 3] = std::array::from_fn(|e| next() * lengths[e]);
                if atoms.iter().all(|y| cell.images_within(std::array::from_fn(|e| y[e] - x[e]), 1.7).is_empty()) {
                    atoms.push(x);
                }
            }
            let shares = Partition::new(&cell, &atoms);
            let mut w = Working::default();
            let (mut worst, mut slope, mut largest) = (0.0f64, 0.0f64, 0.0f64);
            let mut seen = [0; 4];
            for _ in 0..3000 {
                let owner = ((next() * na as f64) as usize).min(na - 1);
                let r = 0.1 + 30.0 * next().powi(4);
                let d: [f64; 3] = std::array::from_fn(|_| next() - 0.5);
                let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                let p: [f64; 3] = std::array::from_fn(|e| atoms[owner][e] + r * d[e] / n);
                let (a, b) = (shares.share(owner, p, &mut w), periodic::share(&cell, &atoms, atoms[owner], p));
                worst = worst.max((a - b).abs());
                // `1 - g` near a cell's edge carries `g`'s rounding whole.
                assert!((a - b).abs() < 2e-14, "{p:?} of {owner}: {a} against {b}");
                seen[if matches!(shares.weigh(owner, p, &mut w), Found::Far) { 3 } else if a == 0.0 { 0 } else if a == 1.0 { 1 } else { 2 }] += 1;
                let mut g = vec![[0.0; 3]; na];
                shares.add_gradient(owner, p, 2.0, &mut w, &mut g);
                for (c, x) in periodic::share_gradient(&cell, &atoms, owner, p) {
                    for e in 0..3 {
                        largest = largest.max(x[e].abs());
                        g[c][e] -= 2.0 * x[e];
                    }
                }
                slope = g.iter().flatten().fold(slope, |a, b| a.max(b.abs()));
            }
            println!("  {na} atoms: shares within {worst:.1e}, gradients within {slope:.1e} of {largest:.1e}; {seen:?} none, whole, between, far");
            assert!(largest > 0.1 || na == 1);
            assert!(slope < 1e-11, "{slope:.1e}");
            assert!(seen[0] > 20 && seen[1] > 20 && seen[2] > 20, "{seen:?}");
        }
    }
}
