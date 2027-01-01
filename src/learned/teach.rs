//! Teaching the networks: the large one ([`super::large`]) what the electrons said of some
//! boxes, and the small one ([`super::network`]), which the runs are made on, what the large
//! ones say of as many arrangements as are wanted.
//!
//! ```sh
//! cargo run --release --bin phys-teach -- lone START.surface water.surface SOLVED=MOLECULES.txt
//! cargo run --release --bin phys-teach -- large water.surface OUT.large SOLVED=BOXES.txt... [KEPT.txt]
//! cargo run --release --bin phys-teach -- small water.surface OUT.surface A.large,B.large ARRANGEMENTS.txt...
//! ```
//!
//! # A molecule by itself
//!
//! `lone` finds a molecule's own energy ([`super::own`]) from solves of it alone and puts it in
//! place of `START`'s; everything else of `START` is kept.
//!
//! # The large one
//!
//! `BOXES.txt` holds arrangements and `SOLVED/ID.txt` what `examples/surface_box.rs` made of
//! each. What is known without the network is taken off first: every molecule's own energy
//! and its charges' pull on the others, out of the surface's file. `KEPT.txt` names the
//! boxes, one a line, that nothing is taught on; the network is scored on those.
//!
//! **A lesson** is one box, its forces' miss and its energy's; the order is drawn anew every
//! time round. The step is Adam's, falling to nothing along a cosine, and what is kept is a
//! running mean of the numbers. For the first part the energy hardly counts beside the
//! forces and for the rest it does ([`Course`]): from the start it kept the forces from
//! being learned.
//!
//! **A molecule by itself is a lesson too**, and costs no solve: nothing is between it and
//! anything, so the network's part is no energy and no force, whatever its shape. The shapes
//! are the molecules of the boxes. It is added to a box's lesson and not a step of its own,
//! for it is hardly ever missed, and a step whose slope is nothing spoils Adam's account.
//!
//! **Two sizes of one arrangement are a third lesson**: the same molecules turned the same
//! way in boxes of two edges. A box that repeats grows without any atom's moving against
//! another in it, so its forces do not say how hard it pushes, and the energies, counted a
//! box at a time, say it too faintly: every network left to them pushed back too little in a
//! dense liquid, by some 400 bar.
//!
//! # The small one
//!
//! It is asked for the large ones' mean, energy and forces, and for how the energy answers
//! the edge, which is the pressure. Arrangements where the large ones know nothing (a
//! molecule that is not whole, or two nearer than the surface's walls) are left out. One in
//! ten is kept back and scored by how dense it is.

use super::large::{Large, Shape, Solved};
use super::network::{pairs, Network};
use super::{shared, Answer, Arrangement, Surface, CUBE, SQUARE};
use crate::rng::{Purpose, Stream};
use std::fmt::Write;

/// Bohr in angstrom, for what is printed and nothing else.
const ANGSTROM: f64 = 0.529177210903;
const MEV: f64 = 27211.386;

/// How a network is taught. The numbers were found on water
/// (`runs/e8f/hogg/cheaper.md`, 28 December) and none is a property of it.
#[derive(Debug, Clone, Copy)]
pub struct Course {
    pub shape: Shape,
    /// Bohr.
    pub reach: f64,
    pub steps: usize,
    /// The first step's size.
    pub pace: f64,
    /// The length by which an energy's miss an atom is counted beside a force's, bohr: first
    /// and last, and when the one gives way to the other.
    pub lengths: [f64; 2],
    pub turn: f64,
    /// With one lesson in so many goes a molecule by itself, and, once the energy counts, two
    /// sizes of a box.
    pub alone: usize,
    pub sizes: usize,
    /// The length by which a miss of the energy's answer to the edge, an atom, is counted
    /// beside a force's, bohr.
    pub push: f64,
    /// How many neighbours an atom is taken to have, which what it sees is counted by: the
    /// boxes' own, if nothing is said. Two molecules by themselves have few, and a network
    /// scaled for those is thrown far by a liquid's, and by their own coming and going.
    pub crowd: Option<f64>,
    pub seed: u64,
    /// Whether a box's misses are counted by the size of its own forces ([`evened`]). Atoms pushed together have forces ten times a liquid's, and
    /// counted as they are they are all that is learned: copper's 28 cells went from 2 to 29 meV an atom off when 7 such were taught beside them.
    pub even: bool,
    /// What an atom has before anything is seen of its neighbours, where the lessons begin: the boxes' mean, if nothing is said. The lessons hardly move it,
    /// so a law that is to know what an atom by itself has must begin there: tin's, begun at the mean, had a lone atom 0.4 eV above the crystal for 3.3.
    pub rest: Option<f64>,
}

impl Course {
    /// Seven thousand lessons at a reach of 6.5 A.
    pub fn usual(kinds: usize) -> Course {
        Course {
            shape: Shape { kinds, channels: 32, radials: 8, hidden: 32, last: 16 },
            reach: 6.5 / ANGSTROM,
            steps: 6800,
            pace: 5e-3,
            lengths: [1.0 / ANGSTROM, 0.18 / ANGSTROM],
            turn: 0.7,
            alone: 1,
            sizes: 1,
            push: 0.71 / ANGSTROM,
            crowd: None,
            seed: 1,
            even: false,
            rest: None,
        }
    }
}

/// What each box counts: `t^2 / (t^2 + f^2)`, `f` its forces' root mean square and `t` the middle one of those that have any. So one without forces counts whole, the
/// middle one half, and one with forces far greater by what share of them is missed.
pub(super) fn evened(boxes: &[Box]) -> Vec<f64> {
    let size: Vec<f64> = boxes.iter().map(|b| b.solved.forces.iter().flatten().map(|f| f * f).sum::<f64>() / (3 * b.solved.forces.len()) as f64).collect();
    let mut some: Vec<f64> = size.iter().copied().filter(|f| *f > 0.0).collect();
    some.sort_by(f64::total_cmp);
    if some.is_empty() { vec![1.0; boxes.len()] } else { size.iter().map(|f| some[some.len() / 2] / (some[some.len() / 2] + f)).collect() }
}

/// A solved box with a name, less what is known without the network.
#[derive(Debug, Clone)]
pub struct Box {
    pub name: String,
    pub solved: Solved,
}

/// The arrangements of a file of `box NAME EDGE ATOMS` and lines `Z x y z`, bohr.
pub fn arrangements(surface: &Surface, text: &str) -> Result<Vec<(String, Arrangement)>, String> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let mut out = Vec::new();
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split_whitespace().collect();
        let ["box", name, edge, atoms] = h[..] else { return Err(format!("not a box: {head}")) };
        let along: Vec<f64> = edge.split(',').map(|x| x.parse::<f64>().map_err(|e| format!("{name}: {e}"))).collect::<Result<_, _>>()?;
        let (edge, sides, lean) = match along[..] {
            [a] => (a, CUBE, SQUARE),
            [a, b, c] => super::leaning([a, b, c], SQUARE),
            [a, b, c, xy, xz, yz] => super::leaning([a, b, c], [xy, xz, yz]),
            _ => return Err(format!("{name}: a box has one edge or three, and three leans or none")),
        };
        let atoms = atoms.parse::<usize>().map_err(|e| format!("{name}: {e}"))?;
        let (mut kinds, mut at) = (Vec::new(), Vec::new());
        for l in lines.by_ref().take(atoms) {
            let v: Vec<f64> = l.split_whitespace().map(|x| x.parse()).collect::<Result<_, _>>().map_err(|e| format!("{name}: {e}"))?;
            let [z, x, y, w] = v[..] else { return Err(format!("{name}: not an atom: {l}")) };
            kinds.push(surface.elements.iter().position(|e| *e as f64 == z).ok_or(format!("{name}: an element the surface has not: {z}"))?);
            at.push([x, y, w]);
        }
        if at.len() != atoms || kinds.iter().zip(surface.molecule.iter().cycle()).any(|(a, b)| a != b) {
            return Err(format!("{name}: not whole molecules in the surface's order"));
        }
        out.push((name.to_string(), Arrangement { lean, sides, edge: if edge > 0.0 { edge } else { f64::INFINITY }, kinds: kinds.into(), at }));
    }
    Ok(out)
}

/// The energy and the forces a solve wrote, or that it did not converge.
fn answer(text: &str) -> Result<(f64, Vec<[f64; 3]>), String> {
    if !text.contains("converged true") {
        return Err("not converged".into());
    }
    let mut energy = None;
    let mut forces = Vec::new();
    for l in text.lines() {
        let mut w = l.split_whitespace();
        let first = w.next();
        let mut number = || w.next().and_then(|x| x.parse::<f64>().ok()).ok_or(format!("not a number: {l}"));
        match first {
            Some("energy") => energy = Some(number()?),
            Some("gradient") => forces.push([-number()?, -number()?, -number()?]),
            _ => {}
        }
    }
    Ok((energy.ok_or("no energy")?, forces))
}

/// What a solve found less every molecule's own energy and the charges'.
fn less_known(surface: &Surface, a: &Arrangement, energy: f64, forces: &[[f64; 3]]) -> Solved {
    let atoms = surface.own.atoms;
    let mut known = surface.charges.answer(a);
    for (m, x) in a.at.chunks_exact(atoms).enumerate() {
        let mut f = vec![[0.0; 3]; atoms];
        known.energy += surface.own.answer(x, &mut f) + surface.own.rest.expect("a surface to be taught from says what a molecule at rest holds");
        f.iter().enumerate().for_each(|(i, f)| (0..3).for_each(|k| known.forces[m * atoms + i][k] += f[k]));
    }
    Solved {
        a: a.clone(),
        energy: energy - known.energy,
        forces: forces.iter().zip(&known.forces).map(|(f, k)| std::array::from_fn(|x| f[x] - k[x])).collect(),
    }
}

/// The boxes of `list` that `solved` has converged results of. Says which have not.
pub fn boxes(surface: &Surface, list: &std::path::Path, solved: &std::path::Path) -> Result<Vec<Box>, String> {
    let text = std::fs::read_to_string(list).map_err(|e| format!("{}: {e}", list.display()))?;
    let mut out = Vec::new();
    for (name, a) in arrangements(surface, &text)? {
        let Ok(text) = std::fs::read_to_string(solved.join(format!("{name}.txt"))) else { continue };
        match answer(&text) {
            Ok((e, f)) if f.len() == a.at.len() => out.push(Box { name, solved: less_known(surface, &a, e, &f) }),
            Ok(_) => println!("{name} was solved without its forces: left out"),
            Err(why) => println!("{name}: {why}: left out"),
        }
    }
    Ok(out)
}

/// A network taught on `boxes`, by `course`; `tell` is called now and then with the step and
/// the numbers kept so far. Of `beside`, small and cheap (two molecules in the open), one goes with every box.
pub fn teach(surface: &Surface, boxes: &[Box], beside: &[Box], course: &Course, tell: &mut dyn FnMut(usize, &Large)) -> Large {
    let atoms = surface.own.atoms;
    let alone: Vec<Solved> = boxes.iter().flat_map(|b| b.solved.a.at.chunks_exact(atoms)).map(|x| Solved {
        a: Arrangement { lean: SQUARE, sides: CUBE, edge: f64::INFINITY, kinds: surface.kinds(1), at: x.to_vec() },
        energy: 0.0,
        forces: vec![[0.0; 3]; atoms],
    }).collect();
    let two = sizes(boxes, atoms);
    lessons(boxes, beside, &alone, &two, course, tell)
}

/// [`teach`] whatever the atoms belong to: `alone` are arrangements whose answer is known without a solve, and `two`
/// says which boxes are one arrangement at two sizes.
pub(super) fn lessons(boxes: &[Box], beside: &[Box], alone: &[Solved], two: &[(usize, usize)], course: &Course, tell: &mut dyn FnMut(usize, &Large)) -> Large {
    assert!(!boxes.is_empty(), "nothing to teach from");
    // The unit is what the forces come to over a twentieth of the reach, so that what is
    // learned is of the size of one.
    let all = || boxes.iter().flat_map(|b| b.solved.forces.iter().flatten());
    let counts = course.even.then(|| evened(boxes));
    let force = match &counts {
        None => (all().map(|f| f * f).sum::<f64>() / all().count() as f64).sqrt(),
        Some(c) => (boxes.iter().zip(c).map(|(b, c)| c * b.solved.forces.iter().flatten().map(|f| f * f).sum::<f64>()).sum::<f64>() / boxes.iter().zip(c).map(|(b, c)| c * 3.0 * b.solved.forces.len() as f64).sum::<f64>()).sqrt(),
    };
    let unit = force * course.reach / 20.0;
    let count = boxes.iter().map(|b| b.solved.a.at.len()).sum::<usize>() as f64;
    let rest = boxes.iter().map(|b| b.solved.energy).sum::<f64>() / count;
    let near = boxes.iter().map(|b| 2 * pairs(&b.solved.a, course.reach).len()).sum::<usize>() as f64 / count;
    let mut net = Large::new(course.shape, course.reach, unit, course.crowd.unwrap_or(near), course.rest.unwrap_or(rest), course.seed);
    let mut stream = Stream::at(course.seed, 1, 0, Purpose::Teaching);
    let mut kept = net.clone();
    let mut way = Descent::new(&net.numbers, course.steps, course.pace);
    let mut order: Vec<usize> = Vec::new();
    for step in 1..=course.steps {
        if order.is_empty() {
            order = shuffled(boxes.len(), &mut stream);
        }
        let which = order.pop().expect("a box");
        let solved = &boxes[which].solved;
        let along = step as f64 / course.steps as f64;
        let length = course.lengths[(along >= course.turn) as usize];
        let weight = |length: f64| (course.reach / length).powi(2);
        let (_, mut slope) = net.lesson::<f32>(solved, weight(length));
        if let Some(c) = &counts {
            slope.iter_mut().for_each(|x| *x *= c[which]);
        }
        let mut more = |by: Vec<f64>| slope.iter_mut().zip(by).for_each(|(a, b)| *a += b);
        if course.alone > 0 && !alone.is_empty() && step % course.alone == 0 {
            more(net.lesson::<f32>(&alone[(stream.uniform() * alone.len() as f64) as usize % alone.len()], weight(length)).1);
        }
        if !beside.is_empty() {
            more(net.lesson::<f32>(&beside[(stream.uniform() * beside.len() as f64) as usize % beside.len()].solved, weight(length)).1);
        }
        if along >= course.turn && course.sizes > 0 && step % course.sizes == 0 && !two.is_empty() {
            let (a, b) = two[(stream.uniform() * two.len() as f64) as usize % two.len()];
            more(net.sizes::<f32>(&boxes[a].solved, &boxes[b].solved, weight(course.push)).1);
        }
        way.step(&mut net.numbers, &slope);
        kept.numbers.copy_from_slice(&way.kept);
        tell(step, &kept);
    }
    kept
}

/// Which boxes are one arrangement at two sizes, the smaller first: the same molecules turned
/// the same way.
fn sizes(boxes: &[Box], atoms: usize) -> Vec<(usize, usize)> {
    let turned = |b: &Box| -> Vec<f64> { b.solved.a.at.chunks_exact(atoms).flat_map(|m| m[1..].iter().flat_map(|x| (0..3).map(|k| x[k] - m[0][k]))).collect() };
    let all: Vec<Vec<f64>> = boxes.iter().map(turned).collect();
    let edge = |i: usize| boxes[i].solved.a.edge;
    let mut out = Vec::new();
    for i in 0..boxes.len() {
        for j in 0..boxes.len() {
            if edge(j).is_finite() && (0..3).all(|k| (boxes[i].solved.a.sides[k] - boxes[j].solved.a.sides[k]).abs() < 1e-6 && (boxes[i].solved.a.lean[k] - boxes[j].solved.a.lean[k]).abs() < 1e-6) && edge(j) > 1.005 * edge(i) && all[i].len() == all[j].len() && all[i].iter().zip(&all[j]).all(|(a, b)| (a - b).abs() < 1e-5) {
                out.push((i, j));
            }
        }
    }
    out
}

/// How far a network's push is off the electrons', between the two sizes of each pair: the
/// mean and the root mean square, bar.
pub fn push(net: &Large, boxes: &[Box], atoms: usize) -> Option<(usize, [f64; 2])> {
    let off: Vec<f64> = sizes(boxes, atoms).into_iter().map(|(i, j)| {
        let (a, b) = (&boxes[i].solved, &boxes[j].solved);
        let grows = |e: f64, f: f64| (f - e) / (b.a.edge.powi(3) - a.a.edge.powi(3)) * crate::liquid::BAR_PER_HARTREE_PER_BOHR3;
        grows(a.energy, b.energy) - grows(net.answer(&a.a).energy, net.answer(&b.a).energy)
    }).collect();
    let n = off.len() as f64;
    (!off.is_empty()).then(|| (off.len(), [off.iter().sum::<f64>() / n, (off.iter().map(|x| x * x).sum::<f64>() / n).sqrt()]))
}

/// Adam's steps, falling to nothing along a cosine, and a running mean of where they went.
struct Descent {
    m: Vec<f64>,
    v: Vec<f64>,
    kept: Vec<f64>,
    done: usize,
    of: usize,
    pace: f64,
}

impl Descent {
    fn new(numbers: &[f64], steps: usize, pace: f64) -> Descent {
        Descent { m: vec![0.0; numbers.len()], v: vec![0.0; numbers.len()], kept: numbers.to_vec(), done: 0, of: steps, pace }
    }

    fn step(&mut self, numbers: &mut [f64], slope: &[f64]) {
        const MEANS: [f64; 3] = [0.9, 0.99, 0.998];
        self.done += 1;
        let pace = self.pace * 0.5 * (1.0 + (std::f64::consts::PI * self.done as f64 / self.of as f64).cos()) + 1e-6;
        let (first, second) = (1.0 - MEANS[0].powi(self.done as i32), 1.0 - MEANS[1].powi(self.done as i32));
        for ((x, g), ((m, v), kept)) in numbers.iter_mut().zip(slope).zip(self.m.iter_mut().zip(&mut self.v).zip(&mut self.kept)) {
            *m = MEANS[0] * *m + (1.0 - MEANS[0]) * g;
            *v = MEANS[1] * *v + (1.0 - MEANS[1]) * g * g;
            *x -= pace * (*m / first) / ((*v / second).sqrt() + 1e-6);
            *kept = MEANS[2] * *kept + (1.0 - MEANS[2]) * *x;
        }
    }
}

/// Everything under `n` once, in an order of its own.
fn shuffled(n: usize, stream: &mut Stream) -> Vec<usize> {
    let mut order: Vec<usize> = (0..n).collect();
    (1..n).rev().for_each(|i| order.swap(i, (stream.uniform() * (i + 1) as f64) as usize % (i + 1)));
    order
}

/// How the small network is taught.
#[derive(Debug, Clone, Copy)]
pub struct Small {
    pub radials: usize,
    pub mixes: usize,
    pub hidden: usize,
    /// How often each arrangement is gone over, and how many are taken to a step.
    pub passes: usize,
    pub together: usize,
    pub pace: f64,
    /// The lengths by which the misses of the energy and of its answer to the edge, an atom,
    /// are counted beside a force's, bohr.
    pub lengths: [f64; 2],
    /// Whether it goes on from the surface's own network.
    pub on: bool,
    pub seed: u64,
}

impl Small {
    pub fn usual() -> Small {
        Small { radials: 8, mixes: 12, hidden: 64, passes: 30, together: 8, pace: 3e-3, lengths: [0.058 / ANGSTROM, 0.71 / ANGSTROM], on: false, seed: 1 }
    }
}

/// The large networks' mean answer.
fn asked(nets: &[Large], a: &Arrangement) -> Answer {
    let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; a.at.len()], stretch: 0.0 };
    nets.iter().for_each(|n| out.add(&n.answer(a)));
    let over = 1.0 / nets.len() as f64;
    out.energy *= over;
    out.stretch *= over;
    out.forces.iter_mut().flatten().for_each(|f| *f *= over);
    out
}

/// Whether every molecule is whole and none nearer another than the walls allow, by a
/// little: past that the large networks have been told nothing.
pub fn sound(surface: &Surface, a: &Arrangement) -> bool {
    const LITTLE: f64 = 0.15 / ANGSTROM;
    let (atoms, kinds) = (surface.own.atoms, surface.elements.len());
    a.at.chunks_exact(atoms).all(|m| surface.own.whole(m))
        && pairs(a, surface.walls.nearest.iter().fold(0.0, |m, x| x.max(m))).iter().all(|p| p.i / atoms == p.j / atoms || p.d.iter().map(|x| x * x).sum::<f64>().sqrt() > surface.walls.nearest[a.kinds[p.i] * kinds + a.kinds[p.j]] - LITTLE)
}

/// What a lesson teaches the small network: as [`Large::lesson`], with the answer to the
/// edge too. All of the slope but the energy's own part is how `dE/dn` changes as the atoms
/// move along the forces' misses and everything grows by that answer's.
fn small_lesson(net: &Network, a: &Arrangement, want: &Answer, unit: f64, by: [f64; 2]) -> Vec<f64> {
    let n = a.at.len() as f64;
    let flat = |mut s: Network| s.numbers().into_iter().flat_map(|v| std::mem::take(v)).collect::<Vec<f64>>();
    let (now, slope) = net.slopes(a);
    let mut slope = flat(slope);
    let off = 2.0 * by[0] * (now.energy - want.energy) / (n * n);
    slope.iter_mut().for_each(|x| *x *= off);
    let v: Vec<[f64; 3]> = now.forces.iter().zip(&want.forces).map(|(f, g)| std::array::from_fn(|x| -2.0 * (f[x] - g[x]) / (3.0 * n))).collect();
    // Growing by `g` takes an atom `g x` and the edge `g L`.
    let grow = 2.0 * by[1] * (now.stretch - want.stretch) / (n * n);
    let most = v.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs())).max(grow.abs() * net.reach);
    if most > 0.0 {
        let step = 1e-3 / most;
        let moved = |t: f64| {
            let g = 1.0 + t * grow;
            Arrangement { lean: a.lean, sides: a.sides, edge: a.edge * g, kinds: a.kinds.clone(), at: a.at.iter().zip(&v).map(|(r, v)| std::array::from_fn(|x| (r[x] + t * v[x]) * g)).collect() }
        };
        let (there, back) = (flat(net.slopes(&moved(step)).1), flat(net.slopes(&moved(-step)).1));
        slope.iter_mut().zip(there.iter().zip(&back)).for_each(|(s, (a, b))| *s += (a - b) / (2.0 * step));
    }
    let over = 1.0 / (unit * unit);
    slope.iter_mut().for_each(|x| *x *= over);
    slope
}

/// The surface with a small network taught what `nets` say of `arrangements`.
pub fn teach_small(surface: &Surface, nets: &[Large], arrangements: Vec<Arrangement>, course: &Small) -> Surface {
    let clock = std::time::Instant::now();
    let all = arrangements.len();
    let mut given: Vec<Arrangement> = shared(&arrangements, |a| sound(surface, a)).into_iter().zip(arrangements).filter(|x| x.0).map(|x| x.1).collect();
    // Two molecules apart are two molecules apart: a molecule by itself is no energy.
    let atoms = surface.own.atoms;
    let lone: Vec<Arrangement> = given.iter().step_by(20).map(|a| Arrangement { lean: SQUARE, sides: CUBE, edge: f64::INFINITY, kinds: surface.kinds(1), at: a.at[..atoms].to_vec() }).collect();
    let mut want: Vec<Answer> = given.iter().map(|a| asked(nets, a)).collect();
    println!("{} arrangements of {all} asked of {} networks, {} molecules by themselves; {:.0} s", given.len(), nets.len(), lone.len(), clock.elapsed().as_secs_f64());
    want.extend(lone.iter().map(|_| Answer { energy: 0.0, forces: vec![[0.0; 3]; atoms], stretch: 0.0 }));
    given.extend(lone);
    let mut stream = Stream::at(course.seed, 2, 0, Purpose::Teaching);
    let order = shuffled(given.len(), &mut stream);
    let (held, taught) = order.split_at(order.len() / 10);
    // The unit is what the forces come to.
    let unit = (taught.iter().flat_map(|&i| want[i].forces.iter().flatten()).map(|f| f * f).sum::<f64>() / taught.iter().map(|&i| 3 * want[i].forces.len()).sum::<usize>() as f64).sqrt();
    let mut out = surface.clone();
    let kinds = surface.elements.len();
    if !course.on {
        let (c, m, h) = (kinds * course.radials, course.mixes, course.hidden);
        let f = 4 * m * (m + 1) / 2;
        let mut draw = |many: usize, size: f64| (0..many).map(|_| size * stream.normal()).collect::<Vec<f64>>();
        let over = |n: usize| 1.0 / (n as f64).sqrt();
        out.network = Network {
            reach: nets[0].reach,
            kinds,
            radials: course.radials,
            mixes: m,
            hidden: h,
            mix: draw(kinds * 4 * c * m, over(course.radials)),
            mean: vec![0.0; kinds * f],
            spread: vec![1.0; kinds * f],
            first: draw(kinds * f * h, over(f)),
            first_shift: vec![0.0; kinds * h],
            second: draw(kinds * h * h, over(h)),
            second_shift: vec![0.0; kinds * h],
            last: vec![0.0; kinds * h],
            rest: vec![0.0; kinds],
        };
        // What the layers are given is brought to the size of one, over some of what is taught.
        let some: Vec<Arrangement> = taught.iter().step_by((taught.len() / 200).max(1)).map(|&i| given[i].clone()).collect();
        let (mut sum, mut squares, mut many) = (vec![0.0; kinds * f], vec![0.0; kinds * f], vec![0.0; kinds]);
        for (a, seen) in some.iter().zip(shared(&some, |a| out.network.seen(a))) {
            for (k, v) in a.kinds.iter().zip(&seen) {
                many[*k] += 1.0;
                for (x, (s, q)) in v.iter().zip(sum[k * f..].iter_mut().zip(&mut squares[k * f..])) {
                    *s += x;
                    *q += x * x;
                }
            }
        }
        for i in 0..kinds * f {
            let (m, n) = (sum[i] / many[i / f], many[i / f]);
            out.network.mean[i] = m;
            out.network.spread[i] = (squares[i] / n - m * m).max(0.0).sqrt() + 1e-3;
        }
    }
    // What is learned is kept near the size of one: the last layer and each kind's own number
    // are in shares of the energy those forces do over an angstrom.
    let energy = unit / ANGSTROM;
    let scale = |k: usize| match k {
        5 => 1.5 * energy,
        6 => 0.15 * energy,
        _ => 1.0,
    };
    let take = |n: &mut Network| -> Vec<f64> { n.numbers().into_iter().enumerate().flat_map(|(k, v)| v.iter().map(move |x| x / scale(k)).collect::<Vec<_>>()).collect() };
    let put = |n: &mut Network, from: &[f64]| {
        let mut at = 0;
        for (k, v) in n.numbers().into_iter().enumerate() {
            v.iter_mut().zip(&from[at..]).for_each(|(x, y)| *x = y * scale(k));
            at += v.len();
        }
    };
    let sizes: Vec<f64> = out.network.numbers().into_iter().enumerate().flat_map(|(k, v)| std::iter::repeat_n(scale(k), v.len())).collect();
    let mut numbers = take(&mut out.network);
    let steps = course.passes * (taught.len() / course.together);
    let mut way = Descent::new(&numbers, steps, course.pace);
    let by = course.lengths.map(|l| 1.0 / (l * l));
    let score = |net: &Network, from: f64, to: f64| -> Option<[f64; 4]> {
        let grams = |a: &Arrangement| a.at.len() as f64 / atoms as f64 / a.edge.powi(3) * surface.masses.iter().sum::<f64>() / super::run::GRAM / super::run::CM.powi(3);
        let of: Vec<usize> = held.iter().copied().filter(|&i| (from..to).contains(&grams(&given[i]))).collect();
        if of.len() < 2 {
            return None;
        }
        let got = shared(&of, |&i| net.answer(&given[i]));
        let e: Vec<f64> = of.iter().zip(&got).map(|(&i, g)| (g.energy - want[i].energy) / given[i].at.len() as f64).collect();
        let mean = e.iter().sum::<f64>() / e.len() as f64;
        let f = of.iter().zip(&got).flat_map(|(&i, g)| g.forces.iter().flatten().zip(want[i].forces.iter().flatten())).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / of.iter().map(|&i| 3 * given[i].at.len()).sum::<usize>() as f64;
        Some([of.len() as f64, mean, (e.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (e.len() - 1) as f64).sqrt(), f.sqrt()])
    };
    let said = |s: [f64; 4]| format!("{} kept back, energy off {:+.2} scattered {:.2} meV an atom, forces {:.0} meV/A", s[0], s[1] * MEV, s[2] * MEV, s[3] * MEV / ANGSTROM);
    for pass in 1..=course.passes {
        let mut order = shuffled(taught.len(), &mut stream);
        order.truncate(taught.len() / course.together * course.together);
        for some in order.chunks_exact(course.together) {
            let net = &out.network;
            let slope = shared(some, |&i| small_lesson(net, &given[taught[i]], &want[taught[i]], unit, by)).into_iter().reduce(|mut a, b| {
                a.iter_mut().zip(&b).for_each(|(x, y)| *x += y);
                a
            }).expect("a lesson");
            let slope: Vec<f64> = slope.iter().zip(&sizes).map(|(g, s)| g * s / course.together as f64).collect();
            way.step(&mut numbers, &slope);
            put(&mut out.network, &numbers);
        }
        if pass % (course.passes / 6).max(1) == 0 || pass == course.passes {
            let mut net = out.network.clone();
            put(&mut net, &way.kept);
            println!("pass {pass}, {:.0} s: {}", clock.elapsed().as_secs_f64(), score(&net, 0.0, f64::INFINITY).map_or(String::new(), said));
        }
    }
    put(&mut out.network, &way.kept);
    for w in [1e-9, 0.3, 0.7, 0.95, 9.0].windows(2) {
        if let Some(s) = score(&out.network, w[0], w[1]) {
            println!("  {:.1} to {:.2} g/cm3: {}", w[0], w[1], said(s));
        }
    }
    out
}

/// How far a network is off some boxes: the mean and the scatter of the energy, hartree an
/// atom, and the forces' root mean square.
pub fn miss(net: &Large, boxes: &[&Box]) -> [f64; 3] {
    let mut e = Vec::new();
    let (mut f, mut many) = (0.0, 0);
    for b in boxes {
        let got = net.answer(&b.solved.a);
        e.push((got.energy - b.solved.energy) / b.solved.a.at.len() as f64);
        f += got.forces.iter().flatten().zip(b.solved.forces.iter().flatten()).map(|(x, y)| (x - y).powi(2)).sum::<f64>();
        many += 3 * got.forces.len();
    }
    let mean = e.iter().sum::<f64>() / e.len() as f64;
    let scatter = (e.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (e.len().max(2) - 1) as f64).sqrt();
    [mean, scatter, (f / many as f64).sqrt()]
}

/// A surface to begin with: a grown molecule's elements, masses and shape at rest (`phys-grow`'s `.state` and
/// `.atoms`), and nothing learned.
pub fn begun(state: &str, atoms: &str) -> Result<Surface, String> {
    let z: Vec<u32> = atoms.split_whitespace().map(|w| w.parse().map_err(|e| format!("{w}: {e}"))).collect::<Result<_, _>>()?;
    let shape = crate::electrons::grow::Resume::from_text(state).ok_or("not a grown state")?.positions;
    if z.len() != shape.len() || z.len() < 2 {
        return Err(format!("{} atoms and {} places", z.len(), shape.len()));
    }
    let mut elements: Vec<u32> = Vec::new();
    z.iter().for_each(|z| if !elements.contains(z) { elements.push(*z) });
    let molecule: Vec<usize> = z.iter().map(|z| elements.iter().position(|e| e == z).expect("listed")).collect();
    let masses = z.iter().map(|&z| crate::chem::elements::Element(z as u8).mass_kg().map(|m| m / 9.1093837139e-31).ok_or(format!("no mass for {z}"))).collect::<Result<Vec<f64>, _>>()?;
    let bonds = super::own::bonds(&z, &shape);
    let k = elements.len();
    Ok(Surface {
        own: super::own::Own::begun(&molecule, &bonds, &shape),
        charges: super::charges::Charges { each: vec![0.0; z.len()], width: 1.2 / ANGSTROM, smear: 1.1 * ANGSTROM },
        walls: super::Walls { nearest: vec![2.0; k * k], spring: 0.0446 },
        // No learned number, of the smallest size there is.
        network: Network { reach: 6.5 / ANGSTROM, kinds: k, radials: 1, mixes: 1, hidden: 1, mix: vec![0.0; 4 * k * k], mean: vec![0.0; 4 * k], spread: vec![1.0; 4 * k], first: vec![0.0; 4 * k], first_shift: vec![0.0; k], second: vec![0.0; k], second_shift: vec![0.0; k], last: vec![0.0; k], rest: vec![0.0; k] },
        elements,
        molecule,
        masses,
    })
}

/// The program: see the module.
pub fn run(args: Vec<String>) {
    let usage = "phys-teach start GROWN.state GROWN.atoms OUT.surface | lone START OUT.surface SOLVED=MOLECULES.txt.. | large SURFACE OUT.large SOLVED=BOXES.txt... [KEPT.txt] | small SURFACE OUT.surface A.large,B.large ARRANGEMENTS.txt...";
    let [what, surface, out, rest @ ..] = &args[..] else { panic!("{usage}") };
    if what == "start" {
        let read = |f: &str| std::fs::read_to_string(f).unwrap_or_else(|e| panic!("{f}: {e}"));
        let begun = begun(&read(surface), &read(out)).expect("a grown molecule");
        std::fs::write(rest.first().expect("OUT.surface"), begun.written()).expect("the surface's file");
        return;
    }
    let surface = Surface::read(&std::fs::read_to_string(surface).expect("the surface's file")).expect("a surface");
    let set = |name: &str, or: f64| std::env::var(name).map_or(or, |v| v.parse().expect("a number"));
    if what == "lone" {
        let mut solves = Vec::new();
        for (solved, list) in rest.iter().map(|r| r.split_once('=').expect("SOLVED=MOLECULES.txt")) {
            for (name, a) in arrangements(&surface, &std::fs::read_to_string(list).expect("the molecules")).expect("molecules") {
                match std::fs::read_to_string(format!("{solved}/{name}.txt")).map_err(|e| e.to_string()).and_then(|t| answer(&t)) {
                    Ok((energy, forces)) => solves.push(super::own::Lone { at: a.at, energy, forces }),
                    Err(why) => println!("{name}: {why}: left out"),
                }
            }
        }
        let clock = std::time::Instant::now();
        let kcal = MEV / 43.364115;
        let (own, (e, f, n)) = match &surface.own.any {
            Some(a) => super::own::Own::fit_any(&surface.molecule, &a.bonds(), &solves),
            None => super::own::Own::fit(&solves),
        }.expect("a fit");
        let how = match &own.any {
            Some(a) => format!("{} numbers to the power {}, width {:.2} by the lengths at rest; pairs believed over {:.2?} A and bonds under {:.2?}", a.numbers.len(), a.words.top, a.width[0] * a.rest[0], a.short.iter().map(|x| x * ANGSTROM).collect::<Vec<_>>(), a.long.iter().filter(|x| x.is_finite()).map(|x| x * ANGSTROM).collect::<Vec<_>>()),
            None => format!("{} numbers, wells of width {:.3} about {:.4} bohr; believed from {:.3} to {:.3} A", own.numbers.len(), own.morse[0], own.morse[1], own.edges[0] * ANGSTROM, own.edges[1] * ANGSTROM),
        };
        println!("{} solves, {:.0} s: {how}; {n} held out: {:.4} kcal/mol, {:.3} kcal/mol/A; at rest {:.9}", solves.len(), clock.elapsed().as_secs_f64(), e * kcal, f * kcal / ANGSTROM, own.rest.expect("counted"));
        std::fs::write(out, Surface { own, ..surface }.written()).expect("the surface's file");
        return;
    }
    if what == "small" {
        let nets: Vec<Large> = rest[0].split(',').map(|f| Large::read(&std::fs::read_to_string(f).expect("a large network's file")).expect("a large network")).collect();
        let given = rest[1..].iter().flat_map(|f| arrangements(&surface, &std::fs::read_to_string(f).expect("arrangements")).expect("arrangements")).map(|x| x.1).collect();
        let usual = Small::usual();
        let course = Small { passes: set("PASSES", usual.passes as f64) as usize, on: set("ON", 0.0) != 0.0, seed: set("SEED", 1.0) as u64, pace: set("PACE", usual.pace), ..usual };
        std::fs::write(out, teach_small(&surface, &nets, given, &course).written()).expect("the surface's file");
        return;
    }
    assert_eq!(what, "large", "{usage}");
    let (mut all, mut kept) = (Vec::new(), Vec::new());
    for a in rest {
        match a.split_once('=') {
            Some((solved, list)) => all.extend(boxes(&surface, list.as_ref(), solved.as_ref()).expect("the solved boxes")),
            None => kept.extend(std::fs::read_to_string(a).expect("the names kept back").split_whitespace().map(String::from)),
        }
    }
    let (kept, taught): (Vec<Box>, Vec<Box>) = all.into_iter().partition(|b| kept.contains(&b.name));
    let mut course = Course::usual(surface.elements.len());
    course.steps = set("STEPS", course.steps as f64) as usize;
    course.seed = set("SEED", 1.0) as u64;
    course.alone = set("ALONE", course.alone as f64) as usize;
    course.pace = set("PACE", course.pace);
    course.sizes = set("SIZES", course.sizes as f64) as usize;
    course.push = set("PUSH", course.push * ANGSTROM) / ANGSTROM;
    let taught: Vec<Box> = taught.into_iter().take(set("MOST", f64::INFINITY).min(1e9) as usize).collect();
    println!("{} boxes taught, {} of them at two sizes, {} kept back; {} numbers", taught.len(), sizes(&taught, surface.own.atoms).len(), kept.len(), Large::size(course.shape));
    let clock = std::time::Instant::now();
    // The boxes kept back by the first letter of their names, as they were drawn.
    let mut sorts: Vec<char> = kept.iter().filter_map(|b| b.name.chars().next()).collect();
    sorts.sort();
    sorts.dedup();
    let score = |net: &Large| {
        let mut line = String::new();
        for s in &sorts {
            let of: Vec<&Box> = kept.iter().filter(|b| b.name.starts_with(*s)).collect();
            let [mean, scatter, force] = miss(net, &of);
            write!(line, "  {s} {:+.2} {:.2} {:.0}", mean * MEV, scatter * MEV, force * MEV / ANGSTROM).expect("text");
        }
        if let Some((n, [mean, rms])) = push(net, &kept, surface.own.atoms) {
            write!(line, "; {n} at two sizes push off {mean:+.0}, {rms:.0} bar").expect("text");
        }
        line
    };
    let net = teach(&surface, &taught, &[], &course, &mut |step, net| {
        if step % (course.steps / 8).max(1) == 0 {
            println!("{step} lessons, {:.0} s; kept back, energy off and scattered meV an atom, forces meV/A:{}", clock.elapsed().as_secs_f64(), score(net));
        }
    });
    std::fs::write(out, net.written()).expect("the network's file");
}

#[cfg(test)]
mod tests {
    use super::*;

    fn surface() -> Surface {
        Surface::read(include_str!("../../tests/data/small.surface")).expect("a surface")
    }

    /// Two waters near each other in a box too small for the reach.
    fn two(surface: &Surface) -> Arrangement {
        Arrangement { lean: SQUARE, sides: CUBE, edge: 9.0, kinds: surface.kinds(2), at: vec![[0.3, 0.1, 0.2], [2.1, 0.3, 0.0], [-0.2, 1.9, 0.4], [4.9, 4.2, 3.1], [5.2, 6.0, 3.3], [6.4, 3.7, 3.9]] }
    }

    /// A box without forces counts whole, the middle one half, and one of a hundred times the middle's no more than its own share of misses; and the numbers taught
    /// beside such a one are of the others' size.
    #[test]
    fn a_box_counts_by_its_own_forces() {
        let of = |f: f64| Box { name: String::new(), solved: Solved { a: Arrangement { edge: 9.0, lean: SQUARE, sides: CUBE, kinds: vec![0, 0].into(), at: vec![[0.0; 3], [4.0; 3]] }, energy: 0.0, forces: vec![[f, 0.0, 0.0], [-f, 0.0, 0.0]] } };
        let c = evened(&[of(0.0), of(0.01), of(0.02), of(0.02), of(2.0)]);
        assert_eq!((c[0], c[2]), (1.0, 0.5));
        assert!((c[1] - 0.8).abs() < 1e-12 && (c[4] * 1e4 - 1.0).abs() < 1e-3, "{c:?}");
        let course = |even| Course { steps: 1, even, alone: 0, sizes: 0, ..Course::usual(1) };
        let unit = |even, boxes: &[Box]| lessons(boxes, &[], &[], &[], &course(even), &mut |_, _| {}).unit;
        let (few, with) = ([of(0.02), of(0.02), of(0.02)], [of(0.02), of(0.02), of(0.02), of(2.0)]);
        assert!(unit(true, &with) / unit(true, &few) < 1.5 && unit(false, &with) / unit(false, &few) > 40.0);
    }

    #[test]
    fn a_surface_is_read_as_it_was_written() {
        let mut s = surface();
        assert_eq!(Surface::read(&s.written()).expect("a surface"), s);
        s.own.rest = Some(-76.4);
        assert_eq!(Surface::read(&s.written()).expect("a surface"), s);
    }

    /// A small lesson's slope is the slope of the miss it teaches by, for each part of it.
    #[test]
    fn a_small_lesson_is_the_slope_of_the_miss() {
        let s = surface();
        let a = two(&s);
        let n = a.at.len() as f64;
        let mut want = s.network.answer(&a);
        want.energy += 0.01;
        want.stretch -= 0.05;
        want.forces.iter_mut().flatten().enumerate().for_each(|(i, f)| *f += 0.003 * (i as f64).sin());
        for by in [[0.0, 0.0], [20.0, 0.0], [0.0, 5.0]] {
            let miss = |net: &Network| {
                let g = net.answer(&a);
                g.forces.iter().flatten().zip(want.forces.iter().flatten()).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / (3.0 * n) + by[0] * ((g.energy - want.energy) / n).powi(2) + by[1] * ((g.stretch - want.stretch) / n).powi(2)
            };
            let slope = small_lesson(&s.network, &a, &want, 1.0, by);
            let sizes: Vec<usize> = s.network.clone().numbers().iter().map(|v| v.len()).collect();
            let (mut from, mut worst, mut largest) = (0, 0.0f64, 0.0f64);
            for (k, many) in sizes.iter().enumerate() {
                for i in (0..*many).step_by((many / 6).max(1)) {
                    let at = |by: f64| {
                        let mut net = s.network.clone();
                        net.numbers()[k][i] += by;
                        miss(&net)
                    };
                    let true_ = (at(1e-5) - at(-1e-5)) / 2e-5;
                    worst = worst.max((slope[from + i] - true_).abs());
                    largest = largest.max(true_.abs());
                }
                from += many;
            }
            println!("weights {by:?}: off by {worst:.1e} of {largest:.1e}");
            assert!(largest > 1e-6 && worst < 1e-4 * largest, "{worst:.1e} of {largest:.1e}");
        }
    }

    /// Adam's steps come to the bottom of a valley longer one way than the other, and what
    /// is kept with them.
    #[test]
    fn the_descent_comes_to_the_bottom() {
        let mut x = vec![3.0, -2.0];
        let mut way = Descent::new(&x, 3000, 0.02);
        for _ in 0..3000 {
            let slope = [2.0 * (x[0] - 1.0), 200.0 * (x[1] + 0.5)];
            way.step(&mut x, &slope);
        }
        assert!((way.kept[0] - 1.0).abs() < 1e-2 && (way.kept[1] + 0.5).abs() < 1e-2, "{:?}", way.kept);
    }

    /// A box's solve less what is known of it, and what is refused: a solve that did not
    /// converge, and an arrangement that is not whole molecules.
    #[test]
    fn a_solve_is_counted_from_what_is_known() {
        let mut s = surface();
        s.own.rest = Some(-76.0);
        let a = two(&s);
        let got = less_known(&s, &a, 0.0, &[[0.0; 3]; 6]);
        // The surface's own answer less its network's is what is known.
        let mut f = [[0.0; 3]; 3];
        let own: f64 = a.at.chunks_exact(3).map(|m| s.own.answer(m, &mut f)).sum();
        assert!((got.energy + own + s.charges.answer(&a).energy - 152.0).abs() < 1e-12);
        assert!(answer("box a edge 9 atoms 1\nenergy -1\nconverged false\n").is_err());
        assert_eq!(answer("energy -1.5\nconverged true steps 2\ngradient 1 2 -3\n"), Ok((-1.5, vec![[-1.0, -2.0, 3.0]])));
        assert!(arrangements(&s, "box a 9 3\n8 0 0 0\n8 1 0 0\n1 0 1 0\n").is_err());
    }

    /// In the open is in a box wide enough, for the network's part and the charges'.
    #[test]
    fn nothing_repeats_in_the_open() {
        let s = surface();
        let open = Arrangement { edge: f64::INFINITY, ..two(&s) };
        let wide = Arrangement { edge: 160.0, ..open.clone() };
        assert!(!pairs(&open, 9.0).is_empty() && pairs(&open, 9.0).len() == pairs(&wide, 9.0).len());
        let near = |a: &Answer, b: &Answer, by: f64, what: &str| {
            assert!(a.energy.abs() > 1e-6 && (a.energy - b.energy).abs() < by && (a.stretch - b.stretch).abs() < by, "{what}: {} {}, {} {}", a.energy, b.energy, a.stretch, b.stretch);
            a.forces.iter().flatten().zip(b.forces.iter().flatten()).for_each(|(x, y)| assert!((x - y).abs() < by, "{what}: {x} {y}"));
        };
        near(&s.network.answer(&open), &s.network.answer(&wide), 1e-12, "network");
        near(&s.charges.answer(&open), &s.charges.answer(&wide), 2e-6, "charges");
    }

    #[test]
    fn two_sizes_of_a_box_are_found() {
        let s = surface();
        let a = two(&s);
        // Its molecules carried apart whole, as the boxes at a second size were made.
        let apart = |by: f64| Arrangement { edge: a.edge * by, at: a.at.chunks_exact(3).flat_map(|m| m.iter().map(|x| std::array::from_fn(|k| x[k] + (by - 1.0) * m[0][k])).collect::<Vec<[f64; 3]>>()).collect(), ..a.clone() };
        let boxed = |a: Arrangement| Box { name: String::new(), solved: Solved { energy: 0.0, forces: vec![[0.0; 3]; 6], a } };
        let other = Arrangement { at: a.at.iter().map(|x| [x[1], x[0], x[2]]).collect(), ..apart(1.1) };
        assert_eq!(sizes(&[boxed(apart(1.04)), boxed(a.clone()), boxed(other), boxed(a.clone())], 3), [(1, 0), (3, 0)]);
    }
}
