//! Stratmann's share of a point ([`super::periodic::share`]) for a grid's worth of
//! points: the same function, with what every point asks of the same atoms
//! made once.
//!
//! `share` finds, for each point, every atom and image within `q` times the
//! distance of its furthest competitor, thousands of them, lists them and
//! then asks each competitor which of them its product meets. That was all
//! of a grid's making. But whom an atom's cell function can meet does not
//! depend on the point beyond a radius: a factor `s(mu_kj)` is not one only if
//! `r_j - r_k < a R_kj`, and `r_j >= R_kj - r_k` always, so only if `R_kj < 2 r_k /
//! (1 - a)`. So each atom's neighbours are laid down once, nearest first, and a
//! product walks its own atom's list to there. Nearest first is also where
//! the small factors are, so a product that comes to nothing says so early.
//! Nothing is allocated for a point: that is what the same code cost most on
//! Windows.
//!
//! The factors are the same and their order is not, so a share differs from
//! `share`'s by rounding (tested).
use super::super::grid::{STRATMANN_A, STRATMANN_RATIO};
use super::super::scf::parallel_interleaved;
use super::periodic::{share, Cell, LOST};

/// How many neighbours are looked at together, in single precision, and how many
/// factors are made together.
const LOOKED: usize = 16;
const LANES: usize = 4;

/// The most neighbours an atom is given, some 50 bytes each. A point that would
/// need more (a wide box's furthest) is left to [`share`].
const MOST: usize = 32768;

/// One atom's images and other atoms round it, nearest first.
struct Neighbours {
    /// From the atom to each, and `1 / (a R)`.
    at: Vec<[f64; 4]>,
    /// How far each is.
    r: Vec<f64>,
    /// The same in single precision for [`met`]: from the atom to each, and `a R`.
    look: [Vec<f32>; 4],
    /// Which atom each is, and how many cells over from this one's.
    who: Vec<(u32, [i32; 3])>,
    /// Everybody nearer than this is here.
    reach: f64,
}

/// The atoms of a cell, to take shares among.
pub(super) struct Shares<'a> {
    cell: &'a Cell,
    atoms: &'a [[f64; 3]],
    neighbours: Vec<Neighbours>,
}

/// A competitor: which atom and cell, from it to the point, how far.
#[derive(Clone, Copy)]
struct Near {
    who: (u32, [i32; 3]),
    to: [f64; 3],
    r: f64,
}

/// A thread's working space.
#[derive(Default)]
pub(super) struct Scratch {
    near: Vec<Near>,
    list: Vec<u32>,
}

impl<'a> Shares<'a> {
    /// For `atoms` in the cell.
    pub(super) fn new(cell: &'a Cell, atoms: &'a [[f64; 3]]) -> Shares<'a> {
        let l = cell.lengths;
        let density = atoms.len() as f64 / l.iter().product::<f64>();
        // The sphere that holds MOST at the box's own density, a little less for
        // where it is denser.
        let reach = (0.9 * MOST as f64 / density * 3.0 / 4.0 / std::f64::consts::PI).cbrt();
        let one = |x: &[f64; 3]| {
            let mut all: Vec<(f64, [f64; 3], (u32, [i32; 3]))> = Vec::new();
            for (j, y) in atoms.iter().enumerate() {
                let d: [f64; 3] = std::array::from_fn(|e| y[e] - x[e]);
                for t in cell.images_within(d, reach) {
                    let n = std::array::from_fn(|e| (t[e] / l[e]).round() as i32);
                    if n == [0; 3] && std::ptr::eq(x, y) {
                        continue;
                    }
                    let d: [f64; 3] = std::array::from_fn(|e| d[e] + t[e]);
                    all.push(((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt(), d, (j as u32, n)));
                }
            }
            all.sort_by(|a, b| a.0.total_cmp(&b.0));
            let whole = all.len().next_multiple_of(LOOKED);
            Neighbours {
                at: all.iter().map(|a| [a.1[0], a.1[1], a.1[2], 1.0 / (STRATMANN_A * a.0)]).collect(),
                r: all.iter().map(|a| a.0).collect(),
                look: std::array::from_fn(|e| {
                    let mut v: Vec<f32> = all.iter().map(|a| if e < 3 { a.1[e] } else { STRATMANN_A * a.0 } as f32).collect();
                    v.resize(whole, 0.0);
                    v
                }),
                who: all.iter().map(|a| a.2).collect(),
                reach,
            }
        };
        let mut made: Vec<(usize, Neighbours)> = parallel_interleaved(atoms.len(), &|it: &mut dyn Iterator<Item = usize>| it.map(|k| (k, one(&atoms[k]))).collect::<Vec<_>>()).into_iter().flatten().collect();
        made.sort_by_key(|x| x.0);
        let neighbours = made.into_iter().map(|x| x.1).collect();
        Shares { cell, atoms, neighbours }
    }

    /// [`share`] of the atom `owner`, itself and not an image, at `p`.
    pub(super) fn of(&self, owner: usize, p: [f64; 3], s: &mut Scratch) -> f64 {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the processor has the feature the function is compiled for.
            return unsafe { self.of_avx2(owner, p, s) };
        }
        self.of_body(owner, p, s)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn of_avx2(&self, owner: usize, p: [f64; 3], s: &mut Scratch) -> f64 {
        self.of_body(owner, p, s)
    }

    #[inline(always)]
    fn of_body(&self, owner: usize, p: [f64; 3], s: &mut Scratch) -> f64 {
        const Q: f64 = STRATMANN_RATIO;
        const A: f64 = STRATMANN_A;
        let l = self.cell.lengths;
        let from = |x: &[f64; 3]| -> [f64; 3] { std::array::from_fn(|e| p[e] - x[e]) };
        let length = |d: [f64; 3]| (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let own = Near { who: (owner as u32, [0; 3]), to: from(&self.atoms[owner]), r: length(from(&self.atoms[owner])) };
        // Whoever is nearest: each atom's nearest image. The owner itself unless
        // somebody is nearer by more than rounding.
        let mut first = own;
        for (k, x) in self.atoms.iter().enumerate() {
            let d = from(x);
            let n: [f64; 3] = std::array::from_fn(|e| (d[e] / l[e]).round_ties_even());
            let to: [f64; 3] = std::array::from_fn(|e| d[e] - n[e] * l[e]);
            let r = length(to);
            if r < first.r * (1.0 - 1e-14) {
                first = Near { who: (k as u32, n.map(|n| n as i32)), to, r };
            }
        }
        if own.r >= Q * first.r {
            return 0.0;
        }
        // Everybody within q times that competes: they are within q + 1 times it
        // of the nearest itself.
        let round = &self.neighbours[first.who.0 as usize];
        let limit = Q * first.r;
        if (limit + first.r) * (1.0 + 1e-9) > round.reach {
            return share(self.cell, self.atoms, self.atoms[owner], p);
        }
        let near = &mut s.near;
        near.clear();
        near.push(first);
        let end = round.r.partition_point(|r| *r <= (limit + first.r) * (1.0 + 1e-9));
        for j in 0..end {
            let to: [f64; 3] = std::array::from_fn(|e| first.to[e] - round.at[j][e]);
            let r2 = to[0] * to[0] + to[1] * to[1] + to[2] * to[2];
            if r2 < limit * limit {
                let (k, n) = round.who[j];
                near.push(Near { who: (k, std::array::from_fn(|e| first.who.1[e] + n[e])), to, r: r2.sqrt() });
            }
        }
        let apart = |a: &Near, b: &Near| length(std::array::from_fn(|e| a.to[e] - b.to[e]));
        if first.who == own.who && near[1..].iter().all(|j| (own.r - j.r) / apart(&own, j) <= -A) {
            return 1.0;
        }
        near[1..].sort_unstable_by(|a, b| a.r.total_cmp(&b.r));
        // A cell function is zero if anybody nearer the point gives it a factor of
        // zero, and whoever does is most often the nearest.
        let zero = |k: &Near| near.iter().take_while(|j| j.r < k.r).any(|j| j.who != k.who && (k.r - j.r) / apart(k, j) >= A);
        if zero(&own) {
            return 0.0;
        }
        let Some(nearest) = self.product(&first, 0.0, &mut s.list) else {
            return share(self.cell, self.atoms, self.atoms[owner], p);
        };
        let mine = if first.who == own.who { Some(nearest) } else { self.product(&own, LOST * nearest, &mut s.list) };
        let Some(mine) = mine else {
            return share(self.cell, self.atoms, self.atoms[owner], p);
        };
        if mine == 0.0 {
            return 0.0;
        }
        let mut total = if first.who == own.who { mine } else { nearest + mine };
        for k in near[1..].iter().filter(|k| k.who != own.who) {
            if zero(k) {
                continue;
            }
            match self.product(k, LOST * nearest, &mut s.list) {
                Some(x) => total += x,
                None => return share(self.cell, self.atoms, self.atoms[owner], p),
            }
        }
        mine / total
    }

    /// The cell function of `k`: the product of its factors, or zero once it
    /// is below `least`. `None` if its neighbours were not laid down as far as
    /// it needs them.
    #[inline(always)]
    fn product(&self, k: &Near, least: f64, list: &mut Vec<u32>) -> Option<f64> {
        const A: f64 = STRATMANN_A;
        let round = &self.neighbours[k.who.0 as usize];
        let limit = 2.0 * k.r / (1.0 - A) * (1.0 + 1e-9);
        if limit > round.reach {
            return None;
        }
        let end = round.r.partition_point(|r| *r <= limit);
        let mut out = 1.0;
        // The nearest first, and then as many again: a product that comes to
        // nothing mostly does among the first.
        let mut start = 0;
        while start < end {
            let stop = (2 * start).max(4 * LOOKED).min(end);
            met(round, k, start..stop, list);
            for some in list.chunks(LANES) {
                // A lane left over is given a factor of one.
                let mut at = [[k.to[0], k.to[1], k.to[2], 0.0]; LANES];
                let mut u0 = [-1.0; LANES];
                for ((at, u0), &j) in at.iter_mut().zip(&mut u0).zip(some) {
                    (*at, *u0) = (round.at[j as usize], 0.0);
                }
                let mut s = [0.0; LANES];
                for q in 0..LANES {
                    let (x, y, z) = (k.to[0] - at[q][0], k.to[1] - at[q][1], k.to[2] - at[q][2]);
                    // `grid::stratmann_s`, at u = mu / a.
                    let u = (k.r - (x * x + y * y + z * z).sqrt()) * at[q][3] + u0[q];
                    let u2 = u * u;
                    let g = u * (35.0 + u2 * (-35.0 + u2 * (21.0 - 5.0 * u2))) * 0.0625;
                    let between = 0.5 * (1.0 - g);
                    let one = if u <= -1.0 { 1.0 } else { between };
                    s[q] = if u >= 1.0 { 0.0 } else { one };
                }
                out *= (s[0] * s[1]) * (s[2] * s[3]);
            }
            if out <= least {
                return Some(if least == 0.0 { out } else { 0.0 });
            }
            start = stop;
        }
        Some(out)
    }
}

/// Which of `of` may have a factor that is not one in `k`'s cell function: `r_j <
/// r_k + a R_kj`, asked of the squares, so without a root or a division, in single
/// precision and a hair generously.
#[inline(always)]
fn met(round: &Neighbours, k: &Near, of: std::ops::Range<usize>, list: &mut Vec<u32>) {
    list.clear();
    let (x0, y0, z0, r0) = (k.to[0] as f32, k.to[1] as f32, k.to[2] as f32, k.r as f32);
    let [x, y, z, r] = &round.look;
    let first = of.start / LOOKED * LOOKED;
    for at in (first..of.end).step_by(LOOKED) {
        let (x, y, z, r): (&[f32; LOOKED], &[f32; LOOKED], &[f32; LOOKED], &[f32; LOOKED]) = (x[at..at + LOOKED].try_into().expect("whole"), y[at..at + LOOKED].try_into().expect("whole"), z[at..at + LOOKED].try_into().expect("whole"), r[at..at + LOOKED].try_into().expect("whole"));
        let mut over = [0i32; LOOKED];
        for q in 0..LOOKED {
            let (x, y, z, edge) = (x0 - x[q], y0 - y[q], z0 - z[q], r0 + r[q]);
            over[q] = -i32::from(x * x + y * y + z * z <= edge * edge * (1.0 + 1e-5));
        }
        let mut which = mask(&over);
        while which != 0 {
            let j = at + which.trailing_zeros() as usize;
            which &= which - 1;
            if of.contains(&j) {
                list.push(j as u32);
            }
        }
    }
}

/// A bit for each that is not zero (each is 0 or -1).
#[inline(always)]
fn mask(of: &[i32; LOOKED]) -> u32 {
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::*;
        // SAFETY: SSE is part of x86-64, and four fours are as long as `of`.
        unsafe {
            (0..4).map(|i| (_mm_movemask_ps(_mm_loadu_ps(of.as_ptr().add(4 * i).cast())) as u32) << (4 * i)).fold(0, |a, b| a | b)
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    of.iter().enumerate().fold(0, |m, (q, x)| m | ((*x & 1) as u32) << q)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The shares are `share`'s to rounding, at points near atoms, between them
    /// and beyond them, in a tight box, a wide one and one with an edge unlike
    /// the others.
    #[test]
    fn many_shares_are_each_share() {
        let mut seed = 0x9E37_79B9u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for lengths in [[9.0; 3], [24.0; 3], [8.0, 11.0, 15.0]] {
            let cell = Cell { lengths };
            let mut atoms: Vec<[f64; 3]> = Vec::new();
            for _ in 0..4 {
                let o: [f64; 3] = lengths.map(|l| l * next());
                atoms.extend([o, [o[0] + 1.8, o[1], o[2]], [o[0] - 0.5, o[1] + 1.7, o[2]]].map(|x| cell.wrap(x)));
            }
            let shares = Shares::new(&cell, &atoms);
            let mut s = Scratch::default();
            let (mut worst, mut kinds) = (0.0f64, [0; 3]);
            for i in 0..6000 {
                let owner = i % atoms.len();
                let r = 12.0 * next().powi(3) + 1e-3;
                let d = [next() - 0.5, next() - 0.5, next() - 0.5];
                let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                let p = std::array::from_fn(|e| atoms[owner][e] + r * d[e] / n);
                let (a, b) = (shares.of(owner, p, &mut s), share(&cell, &atoms, atoms[owner], p));
                worst = worst.max((a - b).abs());
                kinds[if b == 0.0 { 0 } else if b == 1.0 { 1 } else { 2 }] += 1;
            }
            println!("  {lengths:?}: {kinds:?} of none, all and some; worst {worst:.1e}");
            assert!(kinds.iter().all(|k| *k > 100), "{kinds:?}");
            assert!(worst < 1e-14, "{worst:.1e}");
        }
    }
}
