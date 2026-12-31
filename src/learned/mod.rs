//! A liquid moved on a stored energy surface: what `docs/PLAY.md` E8 needs its
//! electrons for, asked of them once and kept (`runs/e8f/hogg/cheaper.md`).
//!
//! The energy of an arrangement of molecules is three things added up:
//!
//! - each molecule's own ([`own`]), as if it were alone: a function fitted to solves of
//!   the lone molecule;
//! - its charges' pull on all the others ([`charges`]), worked out whole, for it is
//!   the only thing that reaches past a network's sight;
//! - everything else between molecules, by a small network ([`network`]).
//!
//! All three come out of one file, [`Surface::read`], and nothing in it says what the
//! substance is beyond which element each atom is. The nuclei are quantum: a ring of
//! beads for each ([`ring`]).
//!
//! The network is most of the work, and it is asked about many boxes at once, so it is
//! behind a seam ([`Between`]) that the graphics card's crate can take over.
//!
//! Atomic units throughout: bohr, hartree, electron masses.

pub mod alone;
pub mod any;
pub mod atoms;
pub mod boiling;
pub mod charges;
pub mod crystal;
pub mod free;
pub mod freezing;
pub mod large;
pub mod loose;
pub mod network;
pub mod other;
pub mod own;
pub mod ring;
pub mod run;
pub mod search;
pub mod teach;
pub mod whole;

use charges::Charges;
use network::Network;
use own::Own;
use std::collections::HashMap;
use std::sync::Arc;

/// Atoms in a box that repeats, or in a box so wide that it does not.
#[derive(Debug, Clone, PartialEq)]
pub struct Arrangement {
    /// The box's edge, or that of the cube that holds as much.
    pub edge: f64,
    /// Each side over that: a crystal's box is seldom a cube.
    pub sides: [f64; 3],
    /// How far the second side leans along x, and the third along x and y, over that: nothing where the corners
    /// are square. The first side lies along x and the second in the plane of x and y, as any box can be turned
    /// to, so what the box holds is the product of its `sides` however it leans.
    pub lean: [f64; 3],
    /// Each atom's kind, as the surface's file numbers them.
    pub kinds: Arc<[usize]>,
    pub at: Vec<[f64; 3]>,
}

/// The sides of a cube.
pub const CUBE: [f64; 3] = [1.0; 3];

/// The lean of a box whose corners are square.
pub const SQUARE: [f64; 3] = [0.0; 3];

/// The edge of the cube that holds as much as a box, and its sides over that.
pub fn sides(of: [f64; 3]) -> (f64, [f64; 3]) {
    if of[0] == of[1] && of[1] == of[2] {
        return (of[0], CUBE);
    }
    let edge = (of[0] * of[1] * of[2]).cbrt();
    (edge, of.map(|x| x / edge))
}

/// The same of a box that leans, `by` in bohr as [`Arrangement::lean`] has it. One box of atoms repeats the same with its
/// third side a second side further along, so each lean is brought to at most half the side it lies along. No atom moves.
pub fn leaning(of: [f64; 3], by: [f64; 3]) -> (f64, [f64; 3], [f64; 3]) {
    let (edge, sides) = sides(of);
    let [mut xy, mut xz, mut yz] = by;
    let k = (yz / of[1]).round();
    (xz, yz) = (xz - k * xy, yz - k * of[1]);
    xz -= (xz / of[0]).round() * of[0];
    xy -= (xy / of[0]).round() * of[0];
    (edge, sides, [xy, xz, yz].map(|x| x / edge))
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The shortest three steps that make the same lattice as `rows`, the shortest first: the first at a slant of no more
/// than a half to the others, and the signs those that slant the last two its own way.
fn shortest(mut rows: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let less = |a: [f64; 3], b: [f64; 3], k: f64| -> [f64; 3] { std::array::from_fn(|x| a[x] - k * b[x]) };
    // Each time round the last is shorter by a part in 10^12 or it is done.
    loop {
        rows.sort_by(|a, b| dot(*a, *a).total_cmp(&dot(*b, *b)));
        let [a, b, c] = rows;
        let b2 = less(b, a, (dot(a, b) / dot(a, a)).round());
        if dot(b2, b2) < dot(b, b) * (1.0 - 1e-12) {
            rows[1] = b2;
            continue;
        }
        // The point of the plane's lattice nearest under c is a corner of the cell that c is over.
        let (aa, ab, bb, ac, bc) = (dot(a, a), dot(a, b), dot(b, b), dot(a, c), dot(b, c));
        let wide = aa * bb - ab * ab;
        let (i, j) = (((ac * bb - bc * ab) / wide).floor(), ((bc * aa - ac * ab) / wide).floor());
        let c2 = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)].map(|(p, q)| less(less(c, a, i + p), b, j + q)).into_iter().min_by(|x, y| dot(*x, *x).total_cmp(&dot(*y, *y))).expect("four");
        if dot(c2, c2) < dot(c, c) * (1.0 - 1e-12) {
            rows[2] = c2;
            continue;
        }
        for k in 1..3 {
            if dot(rows[0], rows[k]) < 0.0 {
                rows[k] = rows[k].map(|x| -x);
            }
        }
        return rows;
    }
}

impl Arrangement {
    /// Atoms in a box of any three sides, turned as one so that the first lies along x and the second in the plane of x and y.
    pub fn laid(rows: [[f64; 3]; 3], kinds: Arc<[usize]>, at: &[[f64; 3]]) -> Arrangement {
        let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        let unit = |a: [f64; 3]| { let l = dot(a, a).sqrt(); a.map(|x| x / l) };
        // Three the other way round are a box's own three pointed backwards.
        let [a, b, c] = if dot(cross(rows[0], rows[1]), rows[2]) < 0.0 { rows.map(|r| r.map(|x| -x)) } else { rows };
        let x = unit(a);
        let z = unit(cross(a, b));
        let y = cross(z, x);
        let (edge, sides, lean) = leaning([dot(a, x), dot(b, y), dot(c, z)], [dot(b, x), dot(c, x), dot(c, y)]);
        Arrangement { edge, sides, lean, kinds, at: at.iter().map(|r| [dot(*r, x), dot(*r, y), dot(*r, z)]).collect() }
    }

    /// The same crystal in the box of its shortest sides, the shortest first: one box, however it was come by, but for ties. A square
    /// box is left as it is.
    pub fn standard(&self) -> Arrangement {
        if self.square() { self.clone() } else { Arrangement::laid(shortest(self.rows()), self.kinds.clone(), &self.at) }
    }

    /// Whether the box's corners are square.
    pub fn square(&self) -> bool {
        self.lean == SQUARE
    }

    /// The box's lean, bohr: of the second side along x, of the third along x and along y.
    pub fn lean_of(&self) -> [f64; 3] {
        self.lean.map(|s| s * self.edge)
    }

    /// The box's three sides, each a step from an atom to one of its images.
    pub fn rows(&self) -> [[f64; 3]; 3] {
        let ([a, b, c], [xy, xz, yz]) = (self.box_of(), self.lean_of());
        [[a, 0.0, 0.0], [xy, b, 0.0], [xz, yz, c]]
    }

    /// How many boxes along each side a step `d` between an atom's images is.
    fn steps(&self, d: [f64; 3]) -> [i32; 3] {
        if self.edge.is_infinite() {
            return [0; 3];
        }
        let rows = self.rows();
        let c = (d[2] / rows[2][2]).round();
        let b = ((d[1] - c * rows[2][1]) / rows[1][1]).round();
        [((d[0] - b * rows[1][0] - c * rows[2][0]) / rows[0][0]).round() as i32, b as i32, c as i32]
    }

    /// Where what is at `x` is again so many boxes along each side.
    fn image(&self, x: [f64; 3], by: [i32; 3]) -> [f64; 3] {
        if by == [0; 3] {
            return x;
        }
        let rows = self.rows();
        std::array::from_fn(|k| x[k] + (rows[k][k] * by[k] as f64 + (k + 1..3).map(|r| rows[r][k] * by[r] as f64).sum::<f64>()))
    }

    /// How long the box is along each axis.
    pub fn box_of(&self) -> [f64; 3] {
        self.sides.map(|s| s * self.edge)
    }

    /// The box as a file of arrangements says it: one edge, or `a,b,c`, or `a,b,c,xy,xz,yz` of one that leans.
    pub fn box_said(&self) -> String {
        if !self.square() {
            return [self.box_of(), self.lean_of()].concat().iter().map(|x| format!("{x:.10}")).collect::<Vec<_>>().join(",");
        }
        if self.sides == CUBE { format!("{:.10}", self.edge) } else { self.box_of().map(|x| format!("{x:.10}")).join(",") }
    }
}

/// What a part of the surface says of an arrangement.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Answer {
    pub energy: f64,
    pub forces: Vec<[f64; 3]>,
    /// The energy's slope against the logarithm of the box's edge, every atom's place
    /// growing with it.
    pub stretch: f64,
}

impl Answer {
    fn add(&mut self, other: &Answer) {
        self.energy += other.energy;
        self.stretch += other.stretch;
        self.forces.iter_mut().zip(&other.forces).for_each(|(a, b)| (0..3).for_each(|x| a[x] += b[x]));
    }
}

/// Whatever can say the network's part for many arrangements at once.
pub trait Between: Send + Sync {
    fn answers(&self, a: &[Arrangement]) -> Vec<Answer>;
}

/// The network on the processor, the arrangements shared among its threads.
impl Between for Network {
    fn answers(&self, a: &[Arrangement]) -> Vec<Answer> {
        shared(a, |a| self.answer(a))
    }
}

thread_local! {
    /// Whether this thread is one of [`shared`]'s, whose work is not to be shared again.
    static SHARED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// `work` on each of `a`, by as many threads as there are, in order.
pub(crate) fn shared<A: Sync, T: Send>(a: &[A], work: impl Fn(&A) -> T + Sync) -> Vec<T> {
    let threads = if SHARED.get() { 1 } else { crate::electrons::linalg::workers().min(a.len()) };
    if threads <= 1 {
        return a.iter().map(work).collect();
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut out: Vec<(usize, T)> = std::thread::scope(|s| {
        let hands: Vec<_> = (0..threads)
            .map(|_| {
                s.spawn(|| {
                    SHARED.set(true);
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= a.len() {
                            return mine;
                        }
                        mine.push((i, work(&a[i])));
                    }
                })
            })
            .collect();
        hands.into_iter().flat_map(|h| h.join().expect("a thread of the surface's")).collect()
    });
    out.sort_by_key(|x| x.0);
    out.into_iter().map(|x| x.1).collect()
}

/// Springs that keep atoms of different molecules from coming nearer than any
/// arrangement the network was taught: nearer than that its answer means nothing.
/// A run that leans on one says so by its energy, for they are no part of the substance.
#[derive(Debug, Clone, PartialEq)]
pub struct Walls {
    /// `[kind][kind]`, bohr.
    pub nearest: Vec<f64>,
    /// Hartree a square bohr.
    pub spring: f64,
}

impl Walls {
    fn answer(&self, a: &Arrangement, atoms: usize) -> Answer {
        let kinds = self.nearest.len().isqrt();
        let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; a.at.len()], stretch: 0.0 };
        for p in network::pairs(a, self.nearest.iter().fold(0.0, |a, x| x.max(a))) {
            let r = p.d.iter().map(|x| x * x).sum::<f64>().sqrt();
            let past = self.nearest[a.kinds[p.i] * kinds + a.kinds[p.j]] - r;
            if past <= 0.0 || p.i / atoms == p.j / atoms {
                continue;
            }
            out.energy += self.spring * past * past;
            out.stretch -= 2.0 * self.spring * past * r;
            for x in 0..3 {
                let f = 2.0 * self.spring * past * p.d[x] / r;
                out.forces[p.i][x] -= f;
                out.forces[p.j][x] += f;
            }
        }
        out
    }
}

/// The whole surface of one substance.
#[derive(Debug, Clone, PartialEq)]
pub struct Surface {
    /// The kinds' atomic numbers.
    pub elements: Vec<u32>,
    /// The kinds of one molecule's atoms, in order, and their masses in electrons'.
    pub molecule: Vec<usize>,
    pub masses: Vec<f64>,
    pub own: Own,
    pub charges: Charges,
    pub walls: Walls,
    pub network: Network,
}

impl Surface {
    /// The kinds of `n` molecules' atoms.
    pub fn kinds(&self, n: usize) -> Arc<[usize]> {
        self.molecule.iter().copied().cycle().take(n * self.molecule.len()).collect()
    }

    /// Everything between molecules: the network's part, by `between`, the charges and the walls.
    /// The seconds the network took are added to `network`.
    pub fn between(&self, between: &dyn Between, a: &[Arrangement], network: &mut f64) -> Vec<Answer> {
        let clock = std::time::Instant::now();
        let mut out = between.answers(a);
        *network += clock.elapsed().as_secs_f64();
        for (o, (f, w)) in out.iter_mut().zip(shared(a, |a| (self.charges.answer(a), self.walls.answer(a, self.own.atoms)))) {
            o.add(&f);
            o.add(&w);
        }
        out
    }

    /// The surface as [`Surface::read`] reads it.
    pub fn written(&self) -> String {
        use std::fmt::Write;
        let (n, o, c, w) = (&self.network, &self.own, &self.charges, &self.walls);
        let whole = |v: &[usize]| v.iter().map(|x| *x as f64).collect::<Vec<f64>>();
        let mut out = String::from("surface 1\n");
        let mut put = |name: &str, v: &[f64]| {
            writeln!(out, "{name} {}", v.len()).expect("text");
            v.iter().for_each(|x| write!(out, "{x} ").expect("text"));
            out.push('\n');
        };
        put("elements", &self.elements.iter().map(|x| *x as f64).collect::<Vec<f64>>());
        put("molecule", &whole(&self.molecule));
        put("masses", &self.masses);
        put("sizes", &whole(&[n.radials, n.mixes, n.hidden]));
        put("reach", &[n.reach]);
        for (name, v) in [("mix", &n.mix), ("mean", &n.mean), ("spread", &n.spread), ("first", &n.first), ("first-shift", &n.first_shift), ("second", &n.second), ("second-shift", &n.second_shift), ("last", &n.last), ("rest", &n.rest)] {
            put(name, v);
        }
        put("shape", &o.shape.concat());
        match &o.any {
            // The words are made again from the bonds, which are the pairs that have a longest.
            Some(a) => {
                put("any-top", &[a.words.top as f64]);
                put("any-class", &whole(&a.class));
                put("any-rest", &a.rest);
                put("any-width", &a.width);
                put("any-short", &a.short);
                put("any-long", &a.long.iter().map(|x| if x.is_finite() { *x } else { 0.0 }).collect::<Vec<f64>>());
                put("any-spring", &[a.spring]);
                put("any-numbers", &a.numbers);
            }
            None => {
                put("own-morse", &o.morse);
                put("own-words", &whole(&o.words.concat()));
                put("own-numbers", &o.numbers);
            }
        }
        if let Some(rest) = o.rest {
            put("own-rest", &[rest]);
        }
        if o.any.is_none() {
            put("own-edges", &o.edges);
        }
        put("charges", &c.each);
        put("width", &[c.width]);
        put("smear", &[c.smear]);
        put("walls", &w.nearest);
        put("wall-spring", &[w.spring]);
        out
    }

    /// The file [`Surface::written`] makes: names, each with how many
    /// numbers follow and then the numbers.
    pub fn read(text: &str) -> Result<Surface, String> {
        let mut words = text.split_whitespace();
        let mut held: HashMap<&str, Vec<f64>> = HashMap::new();
        if (words.next(), words.next()) != (Some("surface"), Some("1")) {
            return Err("not a surface's file".into());
        }
        while let Some(name) = words.next() {
            let n: usize = words.next().and_then(|w| w.parse().ok()).ok_or(format!("{name}: no count"))?;
            let v: Vec<f64> = words.by_ref().take(n).map(|w| w.parse()).collect::<Result<_, _>>().map_err(|e| format!("{name}: {e}"))?;
            if v.len() != n {
                return Err(format!("{name}: {} numbers of {n}", v.len()));
            }
            held.insert(name, v);
        }
        let mut take = |name: &str, n: Option<usize>| -> Result<Vec<f64>, String> {
            let v = held.remove(name).ok_or(format!("no {name}"))?;
            match n {
                Some(n) if n != v.len() => Err(format!("{name}: {} numbers, not {n}", v.len())),
                _ => Ok(v),
            }
        };
        let elements: Vec<u32> = take("elements", None)?.iter().map(|&x| x as u32).collect();
        let molecule: Vec<usize> = take("molecule", None)?.iter().map(|&x| x as usize).collect();
        let (kinds, atoms) = (elements.len(), molecule.len());
        if molecule.iter().any(|&k| k >= kinds) {
            return Err("a molecule's atom of no kind".into());
        }
        let size = take("sizes", Some(3))?;
        let (radials, mixes, hidden) = (size[0] as usize, size[1] as usize, size[2] as usize);
        let f = 4 * mixes * (mixes + 1) / 2;
        let network = Network {
            reach: take("reach", Some(1))?[0],
            kinds,
            radials,
            mixes,
            hidden,
            mix: take("mix", Some(kinds * 4 * kinds * radials * mixes))?,
            mean: take("mean", Some(kinds * f))?,
            spread: take("spread", Some(kinds * f))?,
            first: take("first", Some(kinds * f * hidden))?,
            first_shift: take("first-shift", Some(kinds * hidden))?,
            second: take("second", Some(kinds * hidden * hidden))?,
            second_shift: take("second-shift", Some(kinds * hidden))?,
            last: take("last", Some(kinds * hidden))?,
            rest: take("rest", Some(kinds))?,
        };
        let shape = take("shape", Some(3 * atoms))?;
        let own = match take("any-top", Some(1)) {
            Ok(top) => {
                let class: Vec<usize> = take("any-class", Some(atoms * (atoms - 1) / 2))?.iter().map(|&x| x as usize).collect();
                let of = class.iter().max().ok_or("an atom by itself")? + 1;
                let long: Vec<f64> = take("any-long", Some(of))?.into_iter().map(|x| if x > 0.0 { x } else { f64::INFINITY }).collect();
                let bonds: Vec<(usize, usize)> = any::pairs(atoms).into_iter().zip(&class).filter(|(_, c)| long[**c].is_finite()).map(|x| x.0).collect();
                let words = any::Words::new(atoms, &any::exchanges(&molecule, &bonds), top[0] as usize);
                let numbers = take("any-numbers", Some(words.numbers))?;
                let any = any::Any { atoms, class, rest: take("any-rest", Some(of))?, width: take("any-width", Some(of))?, short: take("any-short", Some(of))?, long, spring: take("any-spring", Some(1))?[0], words, numbers };
                Own { atoms, shape: shape.chunks(3).map(|c| [c[0], c[1], c[2]]).collect(), morse: [0.0; 3], words: Vec::new(), numbers: Vec::new(), rest: take("own-rest", Some(1)).ok().map(|x| x[0]), edges: [0.0; 3], any: Some(any) }
            }
            Err(_) => Own {
                atoms,
                shape: shape.chunks(3).map(|c| [c[0], c[1], c[2]]).collect(),
                morse: take("own-morse", Some(3))?.try_into().expect("three"),
                words: take("own-words", None)?.chunks(3).map(|c| [c[0] as usize, c[1] as usize, c[2] as usize]).collect(),
                numbers: take("own-numbers", None)?,
                rest: take("own-rest", Some(1)).ok().map(|x| x[0]),
                edges: take("own-edges", Some(3))?.try_into().expect("three"),
                any: None,
            },
        };
        if own.any.is_none() && (atoms != 3 || own.words.len() != own.numbers.len()) {
            return Err("a molecule's own energy in this form is for two like atoms on a third".into());
        }
        let charges = Charges { each: take("charges", Some(atoms))?, width: take("width", Some(1))?[0], smear: take("smear", Some(1))?[0] };
        let walls = Walls { nearest: take("walls", Some(kinds * kinds))?, spring: take("wall-spring", Some(1))?[0] };
        Ok(Surface { elements, masses: take("masses", Some(atoms))?, molecule, own, charges, walls, network })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> Surface {
        Surface::read(include_str!("../../runs/e8f/hogg/simulation/trial/pc-water/small-0.surface")).expect("a surface")
    }

    fn ice(s: &Surface) -> Arrangement {
        teach::arrangements(s, include_str!("../../runs/substances/water/crystals/ice-8.txt")).expect("ice").remove(0).1
    }

    /// Rows and atoms put through a turn or a stretch, `by[x][y]` how much of x each y gives.
    fn through(by: [[f64; 3]; 3], x: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|k| dot(by[k], x))
    }

    /// Four atoms, one crystal nowhere even, in a box with no square corner.
    fn crooked() -> Arrangement {
        let (edge, sides, lean) = leaning([7.1, 6.3, 8.2], [2.0, -3.1, 1.7]);
        Arrangement { edge, sides, lean, kinds: [0, 1, 1, 0].into(), at: vec![[0.1, 0.4, 0.2], [2.9, 1.0, 3.1], [1.0, 4.4, 5.6], [5.0, 2.2, 6.9]] }
    }

    /// The pairs of a square box are the ones the other way of finding them has, and those of a leaning one are the
    /// ones that counting far too many boxes each way finds.
    #[test]
    fn pairs_are_found_however_the_box_leans() {
        let near = |p: &[network::Pair]| -> Vec<(usize, usize, i64, i64)> {
            // Of an atom's own images either half will do, so what is told apart is how far and how aslant.
            let mut out: Vec<_> = p.iter().map(|p| {
                let along = p.d[0] + 0.7 * p.d[1] + 0.3 * p.d[2];
                (p.i, p.j, (dot(p.d, p.d) * 1e7).round() as i64, ((if p.i == p.j { along.abs() } else { along }) * 1e7).round() as i64)
            }).collect();
            out.sort();
            out
        };
        let every = |a: &Arrangement, reach: f64| -> Vec<network::Pair> {
            let mut out = Vec::new();
            let b = a.rows();
            for i in 0..a.at.len() {
                for j in i..a.at.len() {
                    for n in (0..29i32.pow(3)).map(|n| [n % 29 - 14, n / 29 % 29 - 14, n / 841 - 14]) {
                        let d: [f64; 3] = std::array::from_fn(|x| a.at[j][x] - a.at[i][x] + (0..3).map(|r| b[r][x] * n[r] as f64).sum::<f64>());
                        if dot(d, d) < reach * reach && (i != j || n > [0; 3]) {
                            out.push(network::Pair { i, j, d });
                        }
                    }
                }
            }
            out
        };
        let mut square = crooked();
        square.lean = SQUARE;
        for reach in [3.0, 7.0, 15.0] {
            let (a, b) = (near(&network::pairs(&square, reach)), near(&network::pairs_leaning(&square, reach)));
            assert_eq!(a, b);
            // As far as a box that was read leans, and further, as one on its way to rest may.
            for lean in [crooked().lean, [0.9, -1.4, 1.2]] {
                let a = Arrangement { lean, ..square.clone() };
                let (found, all) = (near(&network::pairs(&a, reach)), near(&every(&a, reach)));
                assert!(found.len() > if reach > 10.0 { 200 } else { 0 } && found == all, "{} of {}", found.len(), all.len());
            }
        }
    }

    /// One ice in its own square box, and in another that leans and is turned: the network, the charges and the walls each say
    /// the same energy and stretch, and the same forces turned with it; and its standard box is the square one again.
    #[test]
    fn a_leaning_box_of_a_crystal_is_the_square_one() {
        let mut s = water();
        let a = ice(&s);
        let [x, y, z] = a.rows();
        let add = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] { std::array::from_fn(|k| a[k] + b[k]) };
        let rows = [add(x, y), y, add(z, x)];
        let b = Arrangement::laid(rows, a.kinds.clone(), &a.at);
        assert!(!b.square() && (b.edge / a.edge - 1.0).abs() < 1e-12, "{b:?}");
        // How it was turned, from three of the atoms' own places.
        let turn: [[f64; 3]; 3] = {
            let x = Arrangement::laid(rows, a.kinds.clone(), &[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]).at;
            std::array::from_fn(|k| std::array::from_fn(|j| x[j][k]))
        };
        s.walls.nearest = vec![7.0, 5.0, 5.0, 6.0];
        let ways: [(&str, &dyn Fn(&Arrangement) -> Answer); 3] = [("network", &|a| s.network.answer(a)), ("charges", &|a| s.charges.answer(a)), ("walls", &|a| s.walls.answer(a, 3))];
        for (name, of) in ways {
            let (p, q) = (of(&a), of(&b));
            let off = p.forces.iter().zip(&q.forces).flat_map(|(f, g)| { let f = through(turn, *f); (0..3).map(move |k| (f[k] - g[k]).abs()) }).fold(0.0, f64::max);
            println!("{name}: energy {:.9} off {:.1e}, stretch {:.6} off {:.1e}, forces off {off:.1e}", p.energy, q.energy - p.energy, p.stretch, q.stretch - p.stretch);
            assert!(p.energy.abs() > 1e-6 && (q.energy - p.energy).abs() < 1e-9 && (q.stretch - p.stretch).abs() < 1e-8 && off < 1e-9, "{name}");
        }
        let back = b.standard();
        let mut want = a.box_of();
        want.sort_by(f64::total_cmp);
        assert!((0..3).all(|k| (back.box_of()[k] - want[k]).abs() < 1e-9 && back.lean[k].abs() < 1e-9), "{:?} {:?}", back.rows(), a.rows());
        assert_eq!(a.standard(), a);
    }

    /// What a leaning box is pushed with, all nine ways it can be stretched or slid, by the energy's own slopes: the three that
    /// only turn it push with nothing, the three along the axes add to the stretch, and the forces are slopes too.
    #[test]
    fn every_push_on_a_leaning_box_is_its_energys_slope() {
        let mut s = water();
        s.walls.nearest = vec![7.0, 5.0, 5.0, 6.0];
        // Whole molecules, in a box of three that leans.
        let whole = ice(&s);
        let (edge, sides, lean) = leaning([9.0, 9.5, 11.0], [3.0, -2.0, 4.0]);
        let a = Arrangement { edge, sides, lean, kinds: s.kinds(3), at: whole.at[..9].to_vec() };
        let h = 1e-4;
        let ways: [(&str, &dyn Fn(&Arrangement) -> Answer); 3] = [("network", &|a| s.network.answer(a)), ("charges", &|a| s.charges.answer(a)), ("walls", &|a| s.walls.answer(a, 3))];
        for (name, of) in ways {
            let said = of(&a);
            let push: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| {
                let by = |h: f64| {
                    let mut f = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                    f[i][j] += h;
                    of(&Arrangement::laid(a.rows().map(|r| through(f, r)), a.kinds.clone(), &a.at.iter().map(|x| through(f, *x)).collect::<Vec<_>>())).energy
                };
                (by(h) - by(-h)) / (2.0 * h)
            }));
            println!("{name}: {push:.5?}, stretch {:.5}", said.stretch);
            assert!((push[0][0] + push[1][1] + push[2][2] - said.stretch).abs() < 1e-6 * (1.0 + said.stretch.abs()), "{name}");
            for (i, j) in [(0, 1), (0, 2), (1, 2)] {
                assert!((push[i][j] - push[j][i]).abs() < 1e-6 && push[i][j].abs() > 1e-5, "{name} {i}{j}");
            }
            for i in 0..9 {
                for x in 0..3 {
                    let moved = |h: f64| { let mut b = a.clone(); b.at[i][x] += h; of(&b).energy };
                    assert!(((moved(h) - moved(-h)) / (2.0 * h) + said.forces[i][x]).abs() < 1e-6, "{name} atom {i} axis {x}");
                }
            }
        }
    }

    /// However a crystal's box is come by its standard one is the same, and no side of that leans by more than its lattice must.
    #[test]
    fn one_crystal_has_one_standard_box() {
        let a = crooked();
        let want = a.standard();
        let b = a.rows();
        let mut stream = crate::rng::Stream::at(7, 0, 0, crate::rng::Purpose::Teaching);
        for _ in 0..200 {
            // Whole steps of one side along another, over and over: another box of the same lattice.
            let mut rows = b;
            for _ in 0..6 {
                let (i, j) = ((stream.uniform() * 3.0) as usize % 3, (stream.uniform() * 2.0) as usize % 2);
                let by = if stream.uniform() < 0.5 { 1.0 } else { -1.0 };
                let from = rows[(i + 1 + j) % 3];
                (0..3).for_each(|k| rows[i][k] += by * from[k]);
            }
            let got = Arrangement::laid(rows, a.kinds.clone(), &a.at).standard();
            assert!((0..3).all(|k| (got.box_of()[k] - want.box_of()[k]).abs() < 1e-9 && (got.lean_of()[k] - want.lean_of()[k]).abs() < 1e-9), "{:?} for {:?}", got.rows(), want.rows());
            let [[ax, ..], [xy, by, _], [xz, yz, _]] = got.rows();
            assert!(2.0 * xy.abs() <= ax + 1e-9 && 2.0 * xz.abs() <= ax + 1e-9 && 2.0 * yz.abs() <= by + 1e-9);
        }
    }

    /// A box that leans is read as it was written, and one said to lean a whole side is the square one.
    #[test]
    fn a_leaning_box_is_written_and_read() {
        let s = water();
        let (edge, sides, lean) = leaning([9.0, 9.5, 11.0], [3.0, -2.0, 4.0]);
        let a = Arrangement { edge, sides, lean, ..ice(&s) };
        let text = |a: &Arrangement| format!("box x {} {}\n{}", a.box_said(), a.at.len(), a.at.iter().zip(a.kinds.iter()).map(|(x, k)| format!("{} {:.10} {:.10} {:.10}\n", s.elements[*k], x[0], x[1], x[2])).collect::<String>());
        let b = teach::arrangements(&s, &text(&a)).expect("a box").remove(0).1;
        assert!((0..3).all(|k| (a.box_of()[k] - b.box_of()[k]).abs() < 1e-8 && (a.lean_of()[k] - b.lean_of()[k]).abs() < 1e-8));
        let c = atoms::cells("cell a 5 6 7 5 0 0\n29 0 0 0\ncell b 5 6 7 1 2 3\n29 0 0 0\n", &[29]).expect("cells");
        assert!(c[0].1.square() && !c[1].1.square());
        assert!(atoms::cells("cell a 5 6 7 5 0\n", &[29]).is_err());
    }
}
