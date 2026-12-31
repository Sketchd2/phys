//! Quantum nuclei on the stored surface, many boxes at once.
//!
//! Each nucleus is a ring of `beads` places tied to the next by springs
//! (`9600 K / T` of them: `runs/e8f/hogg/beads.md`), and the average over the ring
//! is the quantum one. What differs between beads is almost all the molecule's own
//! stretching, which is cheap; so every bead feels its molecule's own energy every
//! half femtosecond, and what is between molecules is asked for a ring drawn with
//! `seen` beads only, every two.
//!
//! The places are kept as the ring's own waves, in which the springs are solved
//! exactly and each wave has a bath of its own strength (PILE-L). The steps are BAOAB's.
//!
//! **Pressure** is taken by moving molecules apart whole: the slope of the energy
//! between them against the box's edge as every molecule's own middle moves with it and
//! nothing inside a molecule does. The springs and the molecules' own energies then have no part in it.

use super::{shared, Arrangement, Between, Surface};
use crate::electrons::linalg::Matrix;
use crate::liquid::K_B;
use crate::rng::{Purpose, Stream};
use std::sync::Arc;

/// A femtosecond in atomic units.
pub const FS: f64 = 41.341373335;

/// How the nuclei are stepped.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pace {
    /// The molecules' own step, fs, and how many of them to one of everything between.
    pub step: f64,
    pub inner: usize,
    /// How fast the ring's middle forgets, 1/fs.
    pub bath: f64,
}

impl Default for Pace {
    fn default() -> Pace {
        Pace { step: 0.5, inner: 4, bath: 0.01 }
    }
}

/// Beads a temperature needs, and how many of them what is between molecules is asked for.
pub fn beads(kelvin: f64) -> (usize, usize) {
    ((9600.0 / kelvin).ceil().max(1.0) as usize, if kelvin < 450.0 { 3 } else { 1 })
}

/// Part of what holds a crystal's nuclei given over to the field of its own waves about where it rests: `share` of the
/// surface and the rest of that field, on every bead. From none to all of the surface, what the two differ by, summed
/// up by the way, is the free energy one is over the other (`super::crystal::beyond`).
#[derive(Debug, Clone)]
pub struct Tie {
    pub share: f64,
    pub rest: Vec<[f64; 3]>,
    /// Hartree/bohr^2, every way of every atom by every other.
    pub pull: Matrix,
    /// A spring on every atom to its rest besides, by its mass, hartree/bohr^2 an electron's, whatever the share: what
    /// keeps a molecule by itself from turning (`super::alone`). A crystal has none.
    pub hold: f64,
}

/// One box: its state, its temperature, and its ring.
pub struct Vessel {
    pub kelvin: f64,
    pub edge: f64,
    /// The box's sides over that ([`Arrangement::sides`]): a cube's until they are set.
    pub sides: [f64; 3],
    /// And its lean ([`Arrangement::lean`]): square until it is set.
    pub lean: [f64; 3],
    pub molecules: usize,
    pub beads: usize,
    pub seen: usize,
    kinds: Arc<[usize]>,
    masses: Vec<f64>,
    /// `[wave][atom]`.
    place: Vec<Vec<[f64; 3]>>,
    speed: Vec<Vec<[f64; 3]>>,
    /// The forces as waves: of the molecules' own energies, and between them.
    inside: Vec<Vec<[f64; 3]>>,
    outside: Vec<Vec<[f64; 3]>>,
    /// `[wave][bead]` of the whole ring; and of the drawn one with the waves it keeps.
    waves: Vec<Vec<f64>>,
    drawn: Vec<(usize, Vec<f64>)>,
    stream: Stream,
    /// A box whose molecules came apart is left as it is.
    pub stopped: bool,
    /// What the last evaluation gave, a mean over the ring.
    own: f64,
    own_pull: f64,
    between: f64,
    molecular_stretch: f64,
    /// What else holds it, if anything, and that field's energy, a mean over the ring.
    pub tie: Option<Arc<Tie>>,
    tied: f64,
    held: f64,
}

/// What a box says of itself at one instant.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Reading {
    /// Energy between molecules, hartree.
    pub between: f64,
    /// Everything: kinetic (by the ring's own forces about its middle), own and between.
    pub energy: f64,
    /// Hartree per cubic bohr.
    pub pressure: f64,
    /// The bath's own check: twice the ring's kinetic energy over what it should be.
    pub warmth: f64,
}

/// The waves of a ring of `n`: the middle, then cosines and sines in pairs.
fn waves(n: usize) -> Vec<Vec<f64>> {
    let nf = n as f64;
    let turn = |k: usize, j: usize| 2.0 * std::f64::consts::PI * (j * k % n) as f64 / nf;
    (0..n)
        .map(|k| {
            (0..n)
                .map(|j| match k {
                    0 => 1.0 / nf.sqrt(),
                    k if 2 * k == n => (if j % 2 == 0 { 1.0 } else { -1.0 }) / nf.sqrt(),
                    k if 2 * k < n => (2.0 / nf).sqrt() * turn(k, j).cos(),
                    k => (2.0 / nf).sqrt() * turn(n - k, j).sin(),
                })
                .collect()
        })
        .collect()
}

/// `sum_a table[a] * from[a]` into `out`.
fn mixed<'a>(parts: impl Iterator<Item = (f64, &'a Vec<[f64; 3]>)>, out: &mut [[f64; 3]]) {
    out.iter_mut().for_each(|o| *o = [0.0; 3]);
    for (w, from) in parts {
        for (o, f) in out.iter_mut().zip(from) {
            (0..3).for_each(|x| o[x] += w * f[x]);
        }
    }
}

impl Vessel {
    /// `molecules` of them in a box of `edge`, on a grid and turned
    /// at random, at rest in shape and moving as the temperature has them. An edge without
    /// end is for molecules alone: nothing between them is asked about.
    pub fn new(s: &Surface, molecules: usize, edge: f64, kelvin: f64, seed: u64, index: u64) -> Vessel {
        let mut stream = Stream::at(seed, index as u128, 0, Purpose::Velocities);
        let side = (1..).find(|n| n * n * n >= molecules).expect("a side");
        let mut at = Vec::new();
        for m in 0..molecules {
            let cell = [m / (side * side), m / side % side, m % side];
            // A turn drawn evenly over all of them.
            let q: [f64; 4] = std::array::from_fn(|_| stream.normal());
            let l = q.iter().map(|x| x * x).sum::<f64>().sqrt();
            let q = crate::math::Quat { w: q[0] / l, v: crate::math::Vec3 { x: q[1] / l, y: q[2] / l, z: q[3] / l } };
            for a in &s.own.shape {
                let v = q.rotate(crate::math::Vec3 { x: a[0], y: a[1], z: a[2] });
                let c = |i: usize| if edge.is_finite() { (cell[i] as f64 + 0.5) * edge / side as f64 } else { 0.0 };
                at.push([c(0) + v.x, c(1) + v.y, c(2) + v.z]);
            }
        }
        Vessel::placed(s, at, edge, kelvin, stream)
    }

    /// Nuclei at given places, every bead of a ring together.
    pub fn placed(s: &Surface, at: Vec<[f64; 3]>, edge: f64, kelvin: f64, mut stream: Stream) -> Vessel {
        let molecules = at.len() / s.molecule.len();
        let (p, q) = beads(kelvin);
        let masses: Vec<f64> = s.masses.iter().copied().cycle().take(at.len()).collect();
        let all = waves(p);
        let few = waves(q);
        // The drawn ring keeps the slowest waves of the whole one: k and its partner.
        let drawn = (0..q).map(|k| (if 2 * k <= q { k } else { p - (q - k) }, few[k].clone())).collect();
        let hot = K_B * kelvin * p as f64;
        let none = vec![vec![[0.0; 3]; at.len()]; p];
        let mut place = none.clone();
        place[0] = at.iter().map(|x| x.map(|x| x * (p as f64).sqrt())).collect();
        let speed = (0..p).map(|_| masses.iter().map(|m| std::array::from_fn(|_| stream.normal() * (hot / m).sqrt())).collect()).collect();
        Vessel {
            kelvin,
            edge,
            sides: super::CUBE,
            lean: super::SQUARE,
            molecules,
            beads: p,
            seen: q,
            kinds: s.kinds(molecules),
            masses,
            place,
            speed,
            inside: none.clone(),
            outside: none,
            waves: all,
            drawn,
            stream,
            stopped: false,
            own: 0.0,
            own_pull: 0.0,
            between: 0.0,
            molecular_stretch: 0.0,
            tie: None,
            tied: 0.0,
            held: 0.0,
        }
    }

    /// The ring's middles.
    pub fn middles(&self) -> Vec<[f64; 3]> {
        self.place[0].iter().map(|x| x.map(|x| x / (self.beads as f64).sqrt())).collect()
    }

    /// Whether every molecule is still one, by the middles of its rings.
    pub fn holds(&self, s: &Surface) -> bool {
self.middles().chunks_exact(s.own.atoms).all(|x| s.own.whole(x))
    }

    /// The beads the surface between molecules is asked for; none of a molecule alone.
    pub fn drawn(&self) -> Vec<Arrangement> {
        if self.edge.is_infinite() || self.stopped {
            return Vec::new();
        }
        self.few().into_iter().map(|at| Arrangement { lean: self.lean, sides: self.sides, edge: self.edge, kinds: self.kinds.clone(), at }).collect()
    }

    /// The drawn beads' places, of a molecule alone too.
    pub fn few(&self) -> Vec<Vec<[f64; 3]>> {
        let scale = (self.seen as f64 / self.beads as f64).sqrt();
        (0..self.seen)
            .map(|j| {
                let mut at = vec![[0.0; 3]; self.masses.len()];
                mixed(self.drawn.iter().map(|(k, row)| (scale * row[j], &self.place[*k])), &mut at);
                at
            })
            .collect()
    }

    /// Lets the box grow, or shrink, by a little of what it is pushed out, or in, for each step: every molecule
    /// carried whole. It finds the density at which it pushes with nothing, roughly and quickly; its
    /// swings about that are not the liquid's own.
    pub fn yielding(&mut self, atoms: usize) {
        // Ten thousand bar is about what a liquid gives a twentieth of its room to, whichever it is.
        const HARD: f64 = 1e4 / crate::liquid::BAR_PER_HARTREE_PER_BOHR3;
        let by = 1.0 + (self.reading().pressure / HARD * 0.007).clamp(-0.004, 0.004);
        self.edge *= by;
        let root = (self.beads as f64).sqrt();
        for m in self.place[0].chunks_exact_mut(atoms) {
            let middle: [f64; 3] = std::array::from_fn(|k| m.iter().map(|x| x[k]).sum::<f64>() / atoms as f64 / root);
            m.iter_mut().for_each(|x| (0..3).for_each(|k| x[k] += (by - 1.0) * middle[k] * root));
        }
    }

    /// Every bead as an arrangement; none of a molecule alone.
    pub fn ring(&self) -> Vec<Arrangement> {
        if self.edge.is_infinite() || self.stopped {
            return Vec::new();
        }
        self.whole().into_iter().map(|at| Arrangement { lean: self.lean, sides: self.sides, edge: self.edge, kinds: self.kinds.clone(), at }).collect()
    }

    /// Every bead's place.
    pub fn whole(&self) -> Vec<Vec<[f64; 3]>> {
        (0..self.beads)
            .map(|j| {
                let mut at = vec![[0.0; 3]; self.masses.len()];
                mixed(self.waves.iter().zip(&self.place).map(|(row, x)| (row[j], x)), &mut at);
                at
            })
            .collect()
    }

    fn feel_inside(&mut self, s: &Surface) {
        let atoms = s.own.atoms;
        let at = self.whole();
        let middles = self.middles();
        let mut forces = vec![vec![[0.0; 3]; self.masses.len()]; self.beads];
        let (mut own, mut pull) = (0.0, 0.0);
        for (x, f) in at.iter().zip(&mut forces) {
            for (x, f) in x.chunks_exact(atoms).zip(f.chunks_exact_mut(atoms)) {
                own += s.own.answer(x, f);
            }
            for ((x, f), c) in x.iter().zip(f.iter()).zip(&middles) {
                pull -= (0..3).map(|i| f[i] * (x[i] - c[i])).sum::<f64>();
            }
        }
        self.own = own / self.beads as f64;
        self.own_pull = pull / self.beads as f64;
        for (row, out) in self.waves.iter().zip(&mut self.inside) {
            mixed(row.iter().copied().zip(&forces), out);
        }
        // The field is the same linear one for every bead, and so for every wave of the ring.
        let Some(tie) = self.tie.clone() else { return };
        (self.tied, self.held) = (0.0, 0.0);
        let root = (self.beads as f64).sqrt();
        let n = 3 * tie.rest.len();
        for (k, (x, f)) in self.place.iter().zip(&mut self.inside).enumerate() {
            let off: Vec<f64> = x.iter().zip(&tie.rest).flat_map(|(x, r)| (0..3).map(move |i| x[i] - if k == 0 { r[i] * root } else { 0.0 })).collect();
            for (i, f) in f.iter_mut().flatten().enumerate() {
                let pull: f64 = tie.pull.a[i * n..][..n].iter().zip(&off).map(|(h, x)| h * x).sum();
                self.tied += 0.5 * pull * off[i] / self.beads as f64;
                *f = tie.share * *f - (1.0 - tie.share) * pull - tie.hold * self.masses[i / 3] * off[i];
                self.held += 0.5 * tie.hold * self.masses[i / 3] * off[i] * off[i] / self.beads as f64;
            }
        }
    }

    /// The energy of the field it is tied to, a mean over the ring.
    pub fn tied(&self) -> f64 {
        self.tied
    }

    /// The surface's energy, own and between, less that of the field it is tied to, a mean over the ring.
    pub fn over_tie(&self) -> f64 {
        self.own + self.between - self.tied
    }

    /// Takes in what the surface between molecules said of the drawn beads.
    fn feel_outside(&mut self, asked: &[Arrangement], said: &[super::Answer], atoms: usize) {
        let q = self.seen as f64;
        let middles = self.middles();
        // Each molecule's middle: of its whole ring, by mass.
        let centre: Vec<[f64; 3]> = middles
            .chunks_exact(atoms)
            .zip(self.masses.chunks_exact(atoms))
            .map(|(x, m)| {
                let all: f64 = m.iter().sum();
                std::array::from_fn(|i| x.iter().zip(m).map(|(x, m)| x[i] * m).sum::<f64>() / all)
            })
            .collect();
        (self.between, self.molecular_stretch) = (0.0, 0.0);
        for (a, s) in asked.iter().zip(said) {
            self.between += s.energy / q;
            let inside: f64 = a.at.iter().zip(&s.forces).enumerate().map(|(i, (x, f))| (0..3).map(|k| f[k] * (x[k] - centre[i / atoms][k])).sum::<f64>()).sum();
            self.molecular_stretch += (s.stretch + inside) / q;
        }
        let forces: Vec<&Vec<[f64; 3]>> = said.iter().map(|s| &s.forces).collect();
        let scale = (self.beads as f64 / q).sqrt();
        if asked.is_empty() {
            return;
        }
        let scale = scale * self.tie.as_ref().map_or(1.0, |t| t.share);
        for (k, row) in &self.drawn {
            mixed(row.iter().map(|w| w * scale).zip(forces.iter().copied()), &mut self.outside[*k]);
        }
    }

    /// Half a push by the forces between molecules.
    fn push(&mut self, outside: bool, dt: f64) {
        let f = if outside { &self.outside } else { &self.inside };
        for (v, f) in self.speed.iter_mut().zip(f) {
            for ((v, f), m) in v.iter_mut().zip(f).zip(&self.masses) {
                (0..3).for_each(|x| v[x] += dt * f[x] / m);
            }
        }
    }

    /// Half a step of the free ring, the bath's whole step, and the other half.
    fn swing(&mut self, dt: f64, bath: Option<f64>) {
        let hot = K_B * self.kelvin * self.beads as f64;
        for k in 0..self.beads {
            let w = 2.0 * hot * (std::f64::consts::PI * k as f64 / self.beads as f64).sin();
            let keep = bath.map_or(1.0, |bath| (-dt * if k == 0 { bath } else { 2.0 * w }).exp());
            let kick = (1.0 - keep * keep).sqrt();
            let (s, c) = (0.5 * w * dt).sin_cos();
            let slide = if k == 0 { 0.5 * dt } else { s / w };
            for ((x, v), m) in self.place[k].iter_mut().zip(&mut self.speed[k]).zip(&self.masses) {
                let warm = (hot / m).sqrt();
                for i in 0..3 {
                    let (a, b) = (c * x[i] + slide * v[i], c * v[i] - w * s * x[i]);
                    let b = keep * b + kick * warm * self.stream.normal();
                    (x[i], v[i]) = (c * a + slide * b, c * b - w * s * a);
                }
            }
        }
    }

    /// What the ring's own motion keeps when no bath touches it: its speeds' and springs'
    /// energy, every bead's own, and what is between molecules at the drawn beads for all of them.
    pub fn kept(&self) -> f64 {
        let hot = K_B * self.kelvin * self.beads as f64;
        let share = self.tie.as_ref().map_or(1.0, |t| t.share);
        let mut out = self.beads as f64 * (share * (self.own + self.between) + (1.0 - share) * self.tied + self.held);
        for k in 0..self.beads {
            let w = 2.0 * hot * (std::f64::consts::PI * k as f64 / self.beads as f64).sin();
            for ((x, v), m) in self.place[k].iter().zip(&self.speed[k]).zip(&self.masses) {
                out += (0..3).map(|i| 0.5 * m * (v[i] * v[i] + w * w * x[i] * x[i])).sum::<f64>();
            }
        }
        out
    }

    pub fn reading(&self) -> Reading {
        let n = self.masses.len() as f64;
        let kt = K_B * self.kelvin;
        let volume = self.edge.powi(3);
        let twice: f64 = self.speed.iter().map(|v| v.iter().zip(&self.masses).map(|(v, m)| m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2])).sum::<f64>()).sum();
        // The forces between molecules on the drawn beads, about the middle: small, and in the drawn waves.
        let outer: f64 = self.drawn.iter().filter(|(k, _)| *k != 0).map(|(k, _)| self.place[*k].iter().zip(&self.outside[*k]).map(|(x, f)| (0..3).map(|i| x[i] * f[i]).sum::<f64>()).sum::<f64>()).sum::<f64>()
            / self.beads as f64;
        Reading {
            between: self.between,
            energy: 1.5 * n * kt + 0.5 * (self.own_pull - outer) + self.own + self.between,
            pressure: (self.molecules as f64 * kt - self.molecular_stretch / 3.0) / volume,
            warmth: twice / (3.0 * n * self.beads as f64 * kt * self.beads as f64),
        }
    }
}

/// Many boxes on one surface, stepped together so that they are asked about together.
pub struct Boxes<'a> {
    pub surface: &'a Surface,
    pub engine: &'a dyn Between,
    pub boxes: Vec<Vessel>,
    pub pace: Pace,
    /// Seconds spent moving rings and asking about their own molecules, on what is between
    /// molecules, and of that on the network.
    pub spent: [f64; 3],
    /// No bath at all, not even the ring's own waves': what is moved then keeps its energy.
    pub still: bool,
}

impl<'a> Boxes<'a> {
    /// Eases the boxes until the hardest push on any atom is under `gentle` (hartree a
    /// bohr), or `most` times, and takes in the forces.
    pub fn begin(&mut self, gentle: f64, most: usize) {
        for _ in 0..most {
            self.outside();
            let s = self.surface;
            let mut worst: f64 = 0.0;
            for b in &mut self.boxes {
                b.feel_inside(s);
                let push: Vec<[f64; 3]> = b.inside[0].iter().zip(&b.outside[0]).map(|(a, c)| std::array::from_fn(|i| (a[i] + c[i]) / (b.beads as f64).sqrt())).collect();
                let hard = push.iter().flatten().fold(0.0f64, |a, x| a.max(x.abs()));
                worst = worst.max(hard);
                // No atom goes further than 0.05 bohr at once.
                let far = 1.0f64.min(0.05 / hard) * (b.beads as f64).sqrt();
                b.place[0].iter_mut().zip(&push).for_each(|(x, f)| (0..3).for_each(|i| x[i] += far * f[i]));
            }
            if worst < gentle {
                break;
            }
        }
        self.outside();
        let s = self.surface;
        self.boxes.iter_mut().for_each(|b| b.feel_inside(s));
    }

    fn outside(&mut self) {
        let asked: Vec<Vec<Arrangement>> = self.boxes.iter().map(|b| b.drawn()).collect();
        let flat: Vec<Arrangement> = asked.iter().flatten().cloned().collect();
        let clock = std::time::Instant::now();
        let said = self.surface.between(self.engine, &flat, &mut self.spent[2]);
        let mut from = 0;
        for (b, a) in self.boxes.iter_mut().zip(&asked) {
            b.feel_outside(a, &said[from..][..a.len()], self.surface.own.atoms);
            from += a.len();
        }
        self.spent[1] += clock.elapsed().as_secs_f64();
    }

    /// One step of everything between molecules, and the smaller ones inside it.
    pub fn step(&mut self) {
        let (dt, inner, bath) = (self.pace.step * FS, self.pace.inner, (!self.still).then_some(self.pace.bath / FS));
        let s = self.surface;
        let whole = dt * inner as f64;
        let clock = std::time::Instant::now();
        let cells: Vec<std::sync::Mutex<&mut Vessel>> = self.boxes.iter_mut().map(std::sync::Mutex::new).collect();
        shared(&cells, |b| {
            let mut b = b.lock().expect("a box");
            if b.stopped {
                return;
            }
            b.push(true, 0.5 * whole);
            for _ in 0..inner {
                b.push(false, 0.5 * dt);
                b.swing(dt, bath);
                b.feel_inside(s);
                b.push(false, 0.5 * dt);
            }
        });
        drop(cells);
        self.spent[0] += clock.elapsed().as_secs_f64();
        self.outside();
        self.boxes.iter_mut().filter(|b| !b.stopped).for_each(|b| b.push(true, 0.5 * whole));
    }

    /// Fs a whole step covers.
    pub fn covers(&self) -> f64 {
        self.pace.step * self.pace.inner as f64
    }
}
