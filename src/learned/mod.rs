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
    /// Each atom's kind, as the surface's file numbers them.
    pub kinds: Arc<[usize]>,
    pub at: Vec<[f64; 3]>,
}

/// The sides of a cube.
pub const CUBE: [f64; 3] = [1.0; 3];

/// The edge of the cube that holds as much as a box, and its sides over that.
pub fn sides(of: [f64; 3]) -> (f64, [f64; 3]) {
    if of[0] == of[1] && of[1] == of[2] {
        return (of[0], CUBE);
    }
    let edge = (of[0] * of[1] * of[2]).cbrt();
    (edge, of.map(|x| x / edge))
}

impl Arrangement {
    /// How long the box is along each axis.
    pub fn box_of(&self) -> [f64; 3] {
        self.sides.map(|s| s * self.edge)
    }

    /// The box as a file of arrangements says it: one edge, or `a,b,c`.
    pub fn box_said(&self) -> String {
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
