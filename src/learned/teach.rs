//! Teaching the large network ([`super::large`]) what the electrons said of some boxes.
//!
//! ```sh
//! cargo run --release --bin phys-teach -- water.surface OUT.large SOLVED=BOXES.txt... [KEPT.txt]
//! ```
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
//! are the molecules of the boxes.

use super::large::{Large, Shape, Solved};
use super::{Arrangement, Surface};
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
    /// One lesson in so many is a molecule by itself.
    pub alone: usize,
    pub seed: u64,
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
            alone: 8,
            seed: 1,
        }
    }
}

/// A solved box with a name, less what is known without the network.
#[derive(Debug, Clone)]
pub struct Box {
    pub name: String,
    pub solved: Solved,
}

/// The arrangements of a file of `box NAME EDGE ATOMS` and lines `Z x y z`, bohr.
fn arrangements(surface: &Surface, text: &str) -> Result<Vec<(String, Arrangement)>, String> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let mut out = Vec::new();
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split_whitespace().collect();
        let ["box", name, edge, atoms] = h[..] else { return Err(format!("not a box: {head}")) };
        let (edge, atoms) = (edge.parse::<f64>().map_err(|e| format!("{name}: {e}"))?, atoms.parse::<usize>().map_err(|e| format!("{name}: {e}"))?);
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
        out.push((name.to_string(), Arrangement { edge: if edge > 0.0 { edge } else { f64::INFINITY }, kinds: kinds.into(), at }));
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
/// the numbers kept so far.
pub fn teach(surface: &Surface, boxes: &[Box], course: &Course, tell: &mut dyn FnMut(usize, &Large)) -> Large {
    assert!(!boxes.is_empty(), "nothing to teach from");
    let atoms = surface.own.atoms;
    // The unit is what the forces come to over a twentieth of the reach, so that what is
    // learned is of the size of one.
    let all = || boxes.iter().flat_map(|b| b.solved.forces.iter().flatten());
    let force = (all().map(|f| f * f).sum::<f64>() / all().count() as f64).sqrt();
    let unit = force * course.reach / 20.0;
    let count = boxes.iter().map(|b| b.solved.a.at.len()).sum::<usize>() as f64;
    let rest = boxes.iter().map(|b| b.solved.energy).sum::<f64>() / count;
    let near = boxes.iter().map(|b| 2 * super::network::pairs(&b.solved.a, course.reach).len()).sum::<usize>() as f64 / count;
    let mut net = Large::new(course.shape, course.reach, unit, near, rest, course.seed);
    let alone: Vec<Solved> = boxes.iter().flat_map(|b| b.solved.a.at.chunks_exact(atoms)).map(|x| Solved {
        a: Arrangement { edge: f64::INFINITY, kinds: surface.kinds(1), at: x.to_vec() },
        energy: 0.0,
        forces: vec![[0.0; 3]; atoms],
    }).collect();
    let mut stream = Stream::at(course.seed, 1, 0, Purpose::Teaching);
    let n = net.numbers.len();
    // Adam's two running means, and the numbers' own.
    let (mut m, mut v, mut kept) = (vec![0.0; n], vec![0.0; n], net.clone());
    const MEANS: [f64; 3] = [0.9, 0.99, 0.998];
    let mut order: Vec<usize> = Vec::new();
    for step in 1..=course.steps {
        let lone = course.alone > 0 && step % course.alone == 0;
        let solved = if lone {
            &alone[(stream.uniform() * alone.len() as f64) as usize % alone.len()]
        } else {
            if order.is_empty() {
                order = (0..boxes.len()).collect();
                (1..order.len()).rev().for_each(|i| order.swap(i, (stream.uniform() * (i + 1) as f64) as usize % (i + 1)));
            }
            &boxes[order.pop().expect("a box")].solved
        };
        let along = step as f64 / course.steps as f64;
        let length = course.lengths[(along >= course.turn) as usize];
        let (_, slope) = net.lesson::<f32>(solved, (course.reach / length).powi(2));
        let pace = course.pace * 0.5 * (1.0 + (std::f64::consts::PI * along).cos()) + 1e-6;
        let (first, second) = (1.0 - MEANS[0].powi(step as i32), 1.0 - MEANS[1].powi(step as i32));
        for k in 0..n {
            m[k] = MEANS[0] * m[k] + (1.0 - MEANS[0]) * slope[k];
            v[k] = MEANS[1] * v[k] + (1.0 - MEANS[1]) * slope[k] * slope[k];
            net.numbers[k] -= pace * (m[k] / first) / ((v[k] / second).sqrt() + 1e-6);
            kept.numbers[k] = MEANS[2] * kept.numbers[k] + (1.0 - MEANS[2]) * net.numbers[k];
        }
        tell(step, &kept);
    }
    kept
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

/// The program: see the module.
pub fn run(args: Vec<String>) {
    let [surface, out, rest @ ..] = &args[..] else { panic!("phys-teach SURFACE OUT SOLVED=BOXES.txt... [KEPT.txt]") };
    let surface = Surface::read(&std::fs::read_to_string(surface).expect("the surface's file")).expect("a surface");
    let (mut all, mut kept) = (Vec::new(), Vec::new());
    for a in rest {
        match a.split_once('=') {
            Some((solved, list)) => all.extend(boxes(&surface, list.as_ref(), solved.as_ref()).expect("the solved boxes")),
            None => kept.extend(std::fs::read_to_string(a).expect("the names kept back").split_whitespace().map(String::from)),
        }
    }
    let (kept, taught): (Vec<Box>, Vec<Box>) = all.into_iter().partition(|b| kept.contains(&b.name));
    let set = |name: &str, or: f64| std::env::var(name).map_or(or, |v| v.parse().expect("a number"));
    let mut course = Course::usual(surface.elements.len());
    course.steps = set("STEPS", course.steps as f64) as usize;
    course.seed = set("SEED", 1.0) as u64;
    course.alone = set("ALONE", course.alone as f64) as usize;
    course.pace = set("PACE", course.pace);
    let taught: Vec<Box> = taught.into_iter().take(set("MOST", f64::INFINITY).min(1e9) as usize).collect();
    println!("{} boxes taught, {} kept back; {} numbers", taught.len(), kept.len(), Large::size(course.shape));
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
        line
    };
    let net = teach(&surface, &taught, &course, &mut |step, net| {
        if step % (course.steps / 8).max(1) == 0 {
            println!("{step} lessons, {:.0} s; kept back, energy off and scattered meV an atom, forces meV/A:{}", clock.elapsed().as_secs_f64(), score(net));
        }
    });
    std::fs::write(out, net.written()).expect("the network's file");
}
