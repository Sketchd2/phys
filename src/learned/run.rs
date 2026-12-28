//! A stored surface's liquid and gas at chosen states: its energy and its pressure.
//!
//! ```sh
//! cargo run --release --bin phys-learned -- water.surface OUT 373:0.92:27:4:20 1000:0.2:27:2:20
//! ```
//!
//! `phys-gpu`'s example `learned` is the same with the network on the card.
//!
//! A state is kelvin, g/cm3, molecules a box, boxes, and picoseconds each box runs after
//! it has settled for a fifth as long (`SETTLE` ps instead, if set; `SEED` for other draws, `LONE` for how many lone molecules). Everything runs at once, a step
//! of every box together, so that a graphics card is asked once a step.
//!
//! `OUT/states.txt` has a line a state: the energy a molecule holds above separate
//! molecules at the same temperature (kcal/mol), and the pressure (bar), each with the
//! standard error of the boxes' own block means. The two are the slopes of the free
//! energy over the ideal gas's, which is what the stored properties are read from
//! (`runs/e8f/hogg/children/simulation.md`, 2). A state where a molecule came apart says
//! so and gives no numbers. `OUT/T-RHO.txt` has arrangements every
//! 100 fs, one drawn bead of each box (all of them with `BEADS=1`, for a correction is a mean over
//! the ring), in the form `examples/surface_box.rs` solves; and
//! `OUT/holes.txt` the last ten glances, 10 fs apart, of each box before it was lost.

use super::ring::{Boxes, Pace, Reading, Vessel};
use super::{Between, Surface};
use crate::liquid::{AMU, BAR_PER_HARTREE_PER_BOHR3};
use std::fmt::Write;
use std::time::Instant;

const KCAL: f64 = 627.509474;
/// Bohr in centimetres, grams in an electron's mass's worth of atomic units.
pub(super) const CM: f64 = 5.29177210903e-9;
pub(super) const GRAM: f64 = 6.02214076e23 * AMU;

struct State {
    kelvin: f64,
    density: f64,
    molecules: usize,
    ps: f64,
    boxes: std::ops::Range<usize>,
    /// Where the lone molecules at this temperature are.
    alone: std::ops::Range<usize>,
}

/// Mean and standard error of what several runs each say many times, from means over
/// blocks long enough that each run has five.
fn said(runs: &[Vec<f64>]) -> (f64, f64) {
    let blocks: Vec<f64> = runs.iter().flat_map(|r| r.chunks_exact((r.len() / 5).max(1)).map(|c| c.iter().sum::<f64>() / c.len() as f64)).collect();
    let n = blocks.len() as f64;
    let mean = blocks.iter().sum::<f64>() / n;
    let spread = blocks.iter().map(|b| (b - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
    (mean, (spread / n).sqrt())
}

/// The program. `card`, given the surface, makes what answers in the processor's place.
pub fn run(args: Vec<String>, card: Option<&dyn Fn(&Surface) -> std::boxed::Box<dyn Between>>) {
    if args.len() < 3 {
        eprintln!("phys-learned SURFACE OUT KELVIN:DENSITY:MOLECULES:BOXES:PS ...");
        std::process::exit(2);
    }
    let surface = Surface::read(&std::fs::read_to_string(&args[0]).expect("the surface's file")).expect("a surface");
    std::fs::create_dir_all(&args[1]).expect("a directory for the results");
    let set = |name: &str, or: f64| std::env::var(name).map_or(or, |v| v.parse().expect("a number"));
    let seed = set("SEED", 1.0) as u64;
    let grams = surface.masses.iter().sum::<f64>() / GRAM;
    let mut states: Vec<State> = Vec::new();
    let mut boxes = Vec::new();
    for a in &args[2..] {
        let v: Vec<f64> = a.split([':', '/']).map(|x| x.parse().expect("a state's numbers")).collect();
        let [kelvin, density, molecules, copies, ps] = v[..] else { panic!("a state is five numbers: {a}") };
        let edge = (molecules * grams / density).cbrt() / CM;
        let mut put = |n: usize, edge: f64, copies: usize| {
            let from = boxes.len();
            (0..copies).for_each(|_| boxes.push(Vessel::new(&surface, n, edge, kelvin, seed, boxes.len() as u64)));
            from..boxes.len()
        };
        let alone = match states.iter().find(|s| s.kelvin == kelvin) {
            Some(s) => s.alone.clone(),
            None => put(1, f64::INFINITY, set("LONE", 2.0 * molecules) as usize),
        };
        let boxes = put(molecules as usize, edge, copies as usize);
        states.push(State { kelvin, density, molecules: molecules as usize, ps, boxes, alone });
    }
    let made = card.map(|c| c(&surface));
    let engine: &dyn Between = made.as_deref().unwrap_or(&surface.network);
    let mut all = Boxes { surface: &surface, engine, boxes, pace: Pace::default(), spent: [0.0; 3], still: false };
    let clock = Instant::now();
    // Until no push is over some 60 kcal/mol/A.
    all.begin(0.05, 2000);
    println!("{} boxes, {} of them lone molecules; eased in {:.0} s", all.boxes.len(), all.boxes.iter().filter(|b| b.edge.is_infinite()).count(), clock.elapsed().as_secs_f64());
    let longest = states.iter().map(|s| s.ps).fold(0.0, f64::max);
    let settle = set("SETTLE", longest / 5.0);
    let whole = set("BEADS", 0.0) != 0.0;
    let put = |out: &mut String, name: &str, a: &super::Arrangement| {
        writeln!(out, "box {name} {:.10} {}", a.edge, a.at.len()).expect("text");
        a.at.iter().zip(a.kinds.iter()).for_each(|(x, k)| writeln!(out, "{} {:.8} {:.8} {:.8}", surface.elements[*k], x[0], x[1], x[2]).expect("text"));
    };
    let covers = all.covers();
    let steps = |ps: f64| (ps * 1000.0 / covers).round() as usize;
    let (settling, total) = (steps(settle), steps(settle + longest));
    let every = steps(0.02).max(1);
    let keep = steps(0.1).max(1);
    let mut readings: Vec<Vec<Reading>> = vec![Vec::new(); all.boxes.len()];
    let mut kept: Vec<String> = vec![String::new(); states.len()];
    all.spent = [0.0; 3];
    let begun = Instant::now();
    // What each box looked like over the last tenth of a picosecond, to teach from if it is lost.
    let (glance, glances) = (steps(0.01).max(1), 10);
    let mut before: Vec<std::collections::VecDeque<super::Arrangement>> = vec![Default::default(); all.boxes.len()];
    let mut holes = String::new();
    let mut lost: Vec<Option<usize>> = vec![None; all.boxes.len()];
    for i in 1..=total {
        all.step();
        for (b, lost) in all.boxes.iter_mut().zip(&mut lost) {
            if lost.is_none() && !b.holds(&surface) {
                *lost = Some(i);
                b.stopped = true;
            }
        }
        for (n, (b, seen)) in all.boxes.iter().zip(&mut before).enumerate() {
            if lost[n] == Some(i) {
                seen.drain(..).enumerate().for_each(|(k, a)| put(&mut holes, &format!("h{:.0}n{n}s{i}g{k}", b.kelvin), &a));
            } else if !b.stopped && i % glance == 0 {
                seen.truncate(glances - 1);
                b.drawn().into_iter().next().into_iter().for_each(|a| seen.push_front(a));
            }
        }
        if i > settling && i % every == 0 {
            readings.iter_mut().zip(&all.boxes).zip(&lost).filter(|(_, l)| l.is_none()).for_each(|((r, b), _)| r.push(b.reading()));
        }
        if i > settling && i % keep == 0 {
            for (s, out) in states.iter().zip(&mut kept) {
                for b in s.boxes.clone().filter(|b| lost[*b].is_none()) {
                    let beads = all.boxes[b].drawn();
                    let one = i / keep % beads.len();
                    for (j, a) in beads.iter().enumerate().filter(|(j, _)| whole || *j == one) {
                        let bead = if whole { format!("q{j}") } else { String::new() };
                        put(out, &format!("t{:.0}d{:.3}b{}s{}{bead}", s.kelvin, s.density, b - s.boxes.start, i / keep), a);
                    }
                }
            }
        }
        if i % (total / 20).max(1) == 0 {
            let (done, left) = (begun.elapsed().as_secs_f64(), (total - i) as f64 / i as f64);
            println!("{:.1} ps of {:.1}, {:.0} s, {:.0} to go; {:.1} ms a step of {} fs", i as f64 * covers / 1000.0, settle + longest, done, done * left, 1000.0 * done / i as f64, covers);
        }
    }
    let ms = all.spent.map(|s| 1000.0 * s / total as f64);
    println!("a step: rings and their own molecules {:.2} ms, between molecules {:.2}, of it the network {:.2}", ms[0], ms[1], ms[2]);
    let mut table = String::from("# kelvin, g/cm3, molecules, ps in all | energy above separate molecules, kcal/mol a molecule, and its error | pressure, bar, and its error | warmth\n");
    for (s, kept) in states.iter().zip(&kept) {
        let of = |r: std::ops::Range<usize>, f: &dyn Fn(&Reading) -> f64| -> (f64, f64) { said(&readings[r].iter().map(|b| b.iter().map(f).collect()).collect::<Vec<_>>()) };
        std::fs::write(format!("{}/{:.0}-{:.3}.txt", args[1], s.kelvin, s.density), kept).expect("the arrangements");
        if let Some(i) = s.boxes.clone().chain(s.alone.clone()).filter_map(|b| lost[b]).min() {
            let line = format!("{:.1} {:.4} {} lost: after {:.2} ps a molecule came apart, where the surface was never taught", s.kelvin, s.density, s.molecules, i as f64 * covers / 1000.0);
            println!("{line}");
            writeln!(table, "{line}").expect("text");
            continue;
        }
        let n = s.molecules as f64;
        let (e, de) = of(s.boxes.clone(), &|r| r.energy * KCAL / n);
        let (e0, de0) = of(s.alone.clone(), &|r| r.energy * KCAL);
        let (p, dp) = of(s.boxes.clone(), &|r| r.pressure * BAR_PER_HARTREE_PER_BOHR3);
        let (w, _) = of(s.boxes.clone(), &|r| r.warmth);
        let line = format!("{:.1} {:.4} {} {:.1} | {:.4} {:.4} | {:.1} {:.1} | {:.4}", s.kelvin, s.density, s.molecules, s.ps * s.boxes.len() as f64, e - e0, de.hypot(de0), p, dp, w);
        println!("{line}");
        writeln!(table, "{line}").expect("text");
    }
    std::fs::write(format!("{}/holes.txt", args[1]), holes).expect("the holes");
    std::fs::write(format!("{}/states.txt", args[1]), table).expect("the states");
}
