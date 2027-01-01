//! Finds a solid's crystals from its electrons and nothing else, round after round, by itself.
//!
//! ```sh
//! UNITS="12,8;14,8,8;12,12,14,8,8,8,8" ROOM=45,140 LEAST=2.8 cargo run --profile fast --example crystal_rounds -- OUT
//! ```
//! Each cell is solved by this program begun again for it alone, so that one that breaks (memory run out, or a fault, which ends a whole
//! program built for release) is passed over and the rest goes on.
//!
//! `UNITS` are the formulas, each the element of every atom in it (MgO, SiO2, Mg2SiO4 above), taught to one law. Each round:
//! 1. **the electrons** solve every cell asked for so far that has no answer (PBE, relativity on, energy and forces);
//! 2. **a law** is taught them, `NETS=5` networks, each element's atom by itself counted as nothing (`learned::atoms`);
//! 3. **the crystals** it says come from random starts, for every formula (`learned::search`); one whose atoms come nearer than 0.8 of the nearest such two solved is lost;
//! 4. **what is asked next:** for every formula the lowest `LOW=3`, the `ODD=2` least like anything solved, the lowest with its atoms moved at random, and the
//!    lowest with two atoms pushed together, which no start comes to and every law must know to be a wall.
//!
//! The first round has no law, and asks `FIRST=8` random starts of every formula, half with symmetry, in boxes of one formula or as many as `MOST` atoms hold.
//! A later round whose law gives fewer than `LOW` crystals of a formula asks as many starts again.
//! It ends when a round's electrons put no new crystal lowest for any formula, two rounds running, or after `ROUNDS=20`. Nothing measured goes in: `ROOM` (bohr^3 an atom, from and to) and `LEAST` (bohr) say only where starts
//! are drawn, and the electrons' own small solves say those.
//!
//! **Both spins alike,** as the solver has them: iron comes out as iron that is no magnet.
//!
//! All is in `OUT`: `cells.txt` (each with where it came from), `solved.txt` (`metal_cell`'s lines), `law-ROUND-SEED.large`, `round-ROUND.txt` (what was found and how far the law was out on cells it had
//! not seen). Stopped at any moment, it goes on from there: each is written whole when it is done. A cell that will not settle is said so in `solved.txt` and passed over.
//! `APART=0.45` radians a bohr between the electrons' waves, `DENSER=` a finer grid for the energy alone (`metal_cell`), `WIDTH=0.01`, `STARTS=12`.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::sampled::smeared::{standing, waves};
use phys::electrons::linear::{solve_with_gradient, Inverse, Periodic, Settings};
use phys::electrons::molecule::{use_basis, Molecule};
use phys::learned::{atoms, large::Large, search::{grow, start, unlike, Way}, teach::{Box as Solution, Course}, Answer, Arrangement};
use phys::rng::{Purpose, Stream};
use std::io::Write;

const EV: f64 = 27211.386;
const TOLERANCE: f64 = 1e-4;

fn set(name: &str, or: f64) -> f64 {
    std::env::var(name).map_or(or, |x| x.parse().unwrap_or_else(|e| panic!("{name}: {e}")))
}

/// Written beside and put in place, so that a power cut leaves the old one or the new one.
fn put(path: &str, text: &str) {
    std::fs::write(format!("{path}.new"), text).expect("written");
    std::fs::rename(format!("{path}.new"), path).expect("put in place");
}

/// Its sides, or its sides and how it leans.
fn box_of(x: &Arrangement) -> String {
    if x.square() { x.box_of().map(|l| format!("{l:.10}")).join(" ") } else { x.box_said().replace(',', " ") }
}

fn said(name: &str, x: &Arrangement, elements: &[u32]) -> String {
    let mut out = format!("cell {name} {}\n", box_of(x));
    for (r, k) in x.at.iter().zip(x.kinds.iter()) {
        out += &format!("{} {:.10} {:.10} {:.10}\n", elements[*k], r[0], r[1], r[2]);
    }
    out
}

/// One cell by its electrons, as `metal_cell` says it.
fn electrons(name: &str, x: &Arrangement, elements: &[u32], lone: bool) -> String {
    let (width, apart, clock) = (set("WIDTH", 0.01), set("APART", 0.45), std::time::Instant::now());
    let b: Vec<f64> = box_of(x).split_whitespace().map(|v| v.parse().expect("a number")).collect();
    let cell = if b.len() > 3 { Cell::leaning([b[0], b[1], b[2]], [b[3], b[4], b[5]]) } else { Cell::of([b[0], b[1], b[2]]) };
    let n = x.at.len();
    let mut p = Molecule { z: x.kinds.iter().map(|k| elements[*k]).collect(), positions: x.at.clone(), charge: 0, unpaired: 0 }.problem_of(Functional::Pbe, None, None, true);
    p.without_primitives_below(0.1);
    (p.radial, p.theta, p.sizes) = (200, 24, vec![2.0; n]);
    let many = |d: f64| cell.apart().map(|a| (2.0 * std::f64::consts::PI / (a * d) - 1e-9).ceil().max(1.0) as usize);
    let mut times = if lone { [1; 3] } else { many(apart) };
    // With an odd number along every side one wave is its own opposite, which counts half: one side is given one more.
    if !lone && times.iter().all(|n| n % 2 == 1) {
        let far = cell.apart();
        times[(0..3).min_by(|&i, &j| far[i].total_cmp(&far[j])).expect("three")] += 1;
    }
    let all = waves(times, 0.5);
    let place = |q: [f64; 3]| (0..3).fold(0, |s, k| s * times[k] + (q[k] * times[k] as f64 - 0.5).round() as usize);
    let ways: Vec<[f64; 3]> = if times == [1; 3] { all } else { all.into_iter().filter(|q| place(*q) <= place(q.map(|v| 1.0 - v))).collect() };
    let finer = std::env::var("DENSER").ok().filter(|_| !lone).map(|d| {
        let of: Vec<(f64, [f64; 3])> = x.at.iter().zip(x.kinds.iter()).map(|(r, k)| (elements[*k] as f64, *r)).collect();
        standing(many(d.parse().expect("DENSER: radians a bohr")), 0.5, &cell, &of)
    }).unwrap_or_default();
    let settings = Settings {
        inverse: Inverse::WithoutRedundant(1e-8),
        grid_coulomb: Some(PoissonSpec { radial: 200, theta: 24, lmax: 16, matrix_radial: 200, ..PoissonSpec::default() }),
        periodic: Some(Periodic::new(cell, 1.5)),
        waves: ways.clone(),
        smearing: width,
        together: true,
        denser: finer.clone(),
        ..Settings::default()
    };
    let (s, r, g) = solve_with_gradient(&p, 25, 1e-7, &settings);
    let m = r.smeared.as_ref().expect("smeared");
    let mut out = format!("cell {name} | {TOLERANCE:e} 0.1 {width} 200,24,16 {},{},{}@half relativistic | atoms {n} ways {} free {:.8} cold {:.8} heat {:.6} fermi {:.5} settled {} full {} coarse {} left {:.1e} functions {} {:.0} s forces{}\n",
        times[0], times[1], times[2], ways.len(), s.energy, m.cold, m.heat, m.fermi, s.converged, s.iterations, r.coarse_steps, m.left, s.density_alpha.n, clock.elapsed().as_secs_f64(),
        m.denser.as_ref().map_or(String::new(), |d| format!(" | denser waves {} free {:.8} cold {:.8} heat {:.6} fermi {:.5}", finer.len(), d.free, d.cold, d.heat, d.fermi)));
    g.iter().for_each(|g| out += &format!("  {:.8} {:.8} {:.8}\n", -g[0], -g[1], -g[2]));
    out
}

/// Atoms moved at random by about so much a side; `push` pushes the nearest two to that distance instead.
fn moved(x: &Arrangement, by: f64, push: Option<f64>, s: &mut Stream) -> Arrangement {
    let mut x = x.clone();
    let Some(to) = push else {
        x.at.iter_mut().flatten().for_each(|r| *r += by * (2.0 * s.uniform() - 1.0) * 3f64.sqrt());
        return x;
    };
    let rows = x.rows();
    let mut best = (f64::INFINITY, 0, 0, [0.0; 3]);
    for i in 0..x.at.len() {
        for j in 0..i {
            for m in 0..27 {
                let t = [m % 3, m / 3 % 3, m / 9].map(|v| v as f64 - 1.0);
                let d: [f64; 3] = std::array::from_fn(|k| x.at[j][k] - x.at[i][k] + (0..3).map(|r| t[r] * rows[r][k]).sum::<f64>());
                let long = d.iter().map(|q| q * q).sum::<f64>().sqrt();
                if long < best.0 { best = (long, i, j, d); }
            }
        }
    }
    let (long, i, j, d) = best;
    for k in 0..3 {
        x.at[i][k] += 0.5 * d[k] * (1.0 - to / long);
        x.at[j][k] -= 0.5 * d[k] * (1.0 - to / long);
    }
    x
}

/// The nearest two atoms of each pair of kinds are, over some cells, bohr, kind by kind; and whether `x` has any nearer than `share` of that.
fn walls(seen: &[Arrangement], kinds: usize) -> Vec<f64> {
    let mut out = vec![f64::INFINITY; kinds * kinds];
    for x in seen {
        each_pair(x, |i, j, d| out[x.kinds[i] * kinds + x.kinds[j]] = out[x.kinds[i] * kinds + x.kinds[j]].min(d));
    }
    out
}

/// Every pair's distances to an atom's images next door, both ways round. Farther images are never an atom's nearest in a box so nearly square as these.
fn each_pair(x: &Arrangement, mut with: impl FnMut(usize, usize, f64)) {
    let rows = x.rows();
    for m in 0..125 {
        let t = [m % 5, m / 5 % 5, m / 25].map(|v| v as f64 - 2.0);
        let by: [f64; 3] = std::array::from_fn(|k| (0..3).map(|r| t[r] * rows[r][k]).sum());
        for (i, a) in x.at.iter().enumerate() {
            for (j, b) in x.at.iter().enumerate() {
                let d = (0..3).map(|k| (b[k] - a[k] + by[k]).powi(2)).sum::<f64>().sqrt();
                if d > 1e-9 { with(i, j, d) }
            }
        }
    }
}

fn mean(nets: &[Large], x: &Arrangement) -> Answer {
    let share = 1.0 / nets.len() as f64;
    let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; x.at.len()], stretch: 0.0 };
    for s in nets.iter().map(|n| n.answer(x)) {
        out.energy += share * s.energy;
        out.stretch += share * s.stretch;
        out.forces.iter_mut().zip(&s.forces).for_each(|(o, f)| (0..3).for_each(|k| o[k] += share * f[k]));
    }
    out
}

fn main() {
    let asked_for: Vec<String> = std::env::args().skip(1).collect();
    let out = asked_for.first().cloned().or_else(|| std::env::var("OUT").ok()).expect("OUT, the directory");
    std::fs::create_dir_all(&out).expect("the directory");
    std::env::set_var("RELATIVISTIC", "1");
    let units: Vec<Vec<u32>> = std::env::var("UNITS").expect("UNITS").split([' ', ';']).filter(|u| !u.is_empty()).map(|u| u.split(',').map(|z| z.parse().expect("an element's number")).collect()).collect();
    let mut elements: Vec<u32> = units.iter().flatten().copied().collect();
    elements.sort_unstable();
    elements.dedup();
    let kinds: Vec<Vec<usize>> = units.iter().map(|u| u.iter().map(|z| elements.iter().position(|e| e == z).expect("named")).collect()).collect();
    let room: Vec<f64> = std::env::var("ROOM").expect("ROOM=from,to bohr^3 an atom").split(',').map(|x| x.parse().expect("ROOM")).collect();
    let least = set("LEAST", f64::NAN);
    assert!(least > 0.0, "LEAST, bohr");
    let (most, starts, first) = (set("MOST", 10.0) as usize, set("STARTS", 12.0) as usize, set("FIRST", 8.0) as usize);
    let (low, odd, nets, steps) = (set("LOW", 3.0) as usize, set("ODD", 2.0) as usize, set("NETS", 5.0) as u64, set("STEPS", 6800.0) as usize);
    let (cells_in, solved_in) = (format!("{out}/cells.txt"), format!("{out}/solved.txt"));
    // Begun again for one cell: its answer, into a file.
    if let [_, name, into] = asked_for.as_slice() {
        let cells = atoms::cells(&std::fs::read_to_string(&cells_in).expect("cells"), &elements).expect("cells");
        let (_, x) = cells.iter().find(|c| c.0 == *name).expect("a cell that was asked");
        elements.iter().for_each(|z| use_basis(common::basis_of(*z, TOLERANCE), Functional::Pbe));
        return put(into, &electrons(name, x, &elements, name.starts_with('a')));
    }
    let way = |seed: u64| Way { seed, room: [room[0], room[1]], least, pressure: 0.0, gentle: 1e-5, energy: 2e-6, share: 3e-3 };
    let largest = |u: &[usize]| (most / u.len()).max(1);

    if !std::path::Path::new(&cells_in).exists() {
        let mut text = format!("# crystal_rounds UNITS=\"{}\" ROOM={},{} LEAST={least} MOST={most}; bohr. a: an atom by itself; x: asked in a round\n", std::env::var("UNITS").expect("said"), room[0], room[1]);
        // Each element by itself, the next of its likeness 18 bohr off the same way on every side.
        for (k, _) in elements.iter().enumerate() {
            text += &format!("# round 0 alone\ncell a{k:03} 18 15.5884572681199 14.6969384566991 9 9 5.1961524227066\n{} 0 0 0\n", elements[k]);
        }
        let mut number = 0;
        for i in 0..first {
            for (u, unit) in kinds.iter().enumerate() {
                let many = 1 + i / 2 % largest(unit);
                let Some(x) = start(&way(1000 + u as u64), &unit.repeat(many), i % 2 == 0, i) else { continue };
                text += &format!("# round 0 formula {u} a start\n{}", said(&format!("x{number:03}"), &x, &elements));
                number += 1;
            }
        }
        put(&cells_in, &text);
    }
    let mut idle = 0;
    for round in 0.. {
        let text = std::fs::read_to_string(&cells_in).expect("cells");
        let cells = atoms::cells(&text, &elements).expect("cells");
        // What each was asked as: the remark before it.
        let asked: Vec<(usize, Option<usize>)> = text.lines().filter_map(|l| l.strip_prefix("# round ")).map(|l| {
            let w: Vec<&str> = l.split_whitespace().collect();
            (w[0].parse().expect("a round"), (w[1] == "formula").then(|| w[2].parse().expect("a formula")))
        }).collect();
        assert_eq!(asked.len(), cells.len(), "a remark for every cell");
        for ((name, _), (of, _)) in cells.iter().zip(&asked) {
            let have = std::fs::read_to_string(&solved_in).unwrap_or_default();
            if *of > round || have.lines().any(|l| l.starts_with(&format!("cell {name} |"))) { continue; }
            let answer = format!("{out}/answer.txt");
            std::fs::remove_file(&answer).ok();
            let ended = std::process::Command::new(std::env::current_exe().expect("this program")).args([&out, name, &answer]).status().expect("begun again");
            let line = std::fs::read_to_string(&answer).ok().filter(|_| ended.success()).unwrap_or_else(|| format!("cell {name} | gave nothing\n"));
            print!("{}", line.lines().next().unwrap_or(""));
            println!();
            // Whole or not at all: a cut in the middle of a line would be read as an answer.
            put(&solved_in, &(have + &line));
        }
        let have = std::fs::read_to_string(&solved_in).expect("solved");
        let (raw, _) = atoms::solved(&cells, &have, &vec![0.0; elements.len()]).expect("answers");
        let alone: Vec<f64> = (0..elements.len()).map(|k| raw.iter().find(|b| b.name == format!("a{k:03}")).expect("an atom by itself did not settle").solved.energy).collect();
        let (boxes, without) = atoms::solved(&cells, &have, &alone).expect("answers");
        let index = |name: &str| cells.iter().position(|c| c.0 == name).expect("asked");
        let boxes: Vec<(usize, Option<usize>, Solution)> = boxes.into_iter().filter(|b| b.name.starts_with('x')).map(|b| (asked[index(&b.name)].0, asked[index(&b.name)].1, b)).collect();
        let mut tell = format!("round {round}: {} cells solved, without an answer: {}\n", boxes.len(), without.join(" "));

        // The electrons' lowest of each formula, this round and before it.
        let each = |b: &Solution| b.solved.energy / b.solved.a.at.len() as f64;
        let mut new = false;
        for u in 0..units.len() {
            let of = |f: &dyn Fn(usize) -> bool| boxes.iter().filter(|b| b.1 == Some(u) && f(b.0)).min_by(|a, b| each(&a.2).total_cmp(&each(&b.2)));
            let (now, before) = (of(&|_| true), of(&|r| r < round));
            if let Some(now) = now {
                let was = before.map_or(f64::INFINITY, |b| each(&b.2));
                new |= each(&now.2) < was - 1.0 / EV;
                tell += &format!("  {:?}: the electrons' lowest is {}, {:.1} meV an atom on its atoms by themselves, {:.2} A^3 an atom; {:.1} lower than before this round\n", units[u], now.2.name, each(&now.2) * EV, now.2.solved.a.edge.powi(3) * 0.1481847 / now.2.solved.a.at.len() as f64, (was - each(&now.2)) * EV);
            }
        }
        // A round that had no crystal of the law's to ask of, for some formula, says nothing of whether there is a lower one.
        let looked = (0..units.len()).all(|u| text.contains(&format!("# round {round} formula {u} number 0 ")));
        idle = if new || !looked { 0 } else { idle + 1 };
        let law_of = |r: usize, s: u64| format!("{out}/law-{r:02}-{s}.large");
        let read = |r: usize| -> Option<Vec<Large>> { (1..=nets).map(|s| std::fs::read_to_string(law_of(r, s)).ok().and_then(|t| Large::read(&t).ok())).collect() };
        if let Some(old) = round.checked_sub(1).and_then(read) {
            for (_, u, b) in boxes.iter().filter(|b| b.0 == round) {
                tell += &format!("    {} {:?}: the law before had it {:+.1} meV an atom off\n", b.name, units[u.expect("a formula")], (mean(&old, &b.solved.a).energy - b.solved.energy) / b.solved.a.at.len() as f64 * EV);
            }
        }
        if idle >= 2 || round as f64 >= set("ROUNDS", 20.0) {
            tell += if idle >= 2 { "ended: two rounds running put nothing new lowest\n" } else { "NOT ENDED: as many rounds as were allowed\n" };
            put(&format!("{out}/round-{round:02}.txt"), &tell);
            println!("{tell}");
            return;
        }
        // Done before this was last stopped.
        if asked.iter().any(|a| a.0 == round + 1) { continue; }

        let taught: Vec<Solution> = boxes.iter().map(|b| b.2.clone()).collect();
        std::thread::scope(|s| {
            let waiting: Vec<u64> = (1..=nets).filter(|n| std::fs::read_to_string(law_of(round, *n)).ok().and_then(|t| Large::read(&t).ok()).is_none()).collect();
            for seed in waiting {
                let (taught, law_of) = (&taught, &law_of);
                let course = Course { steps, seed, alone: 1, rest: Some(0.0), sizes: 0, even: true, ..Course::usual(elements.len()) };
                s.spawn(move || put(&law_of(round, seed), &atoms::teach(taught, true, &course, &mut |_, _| {}).written()));
            }
        });
        let law = read(round).expect("taught");
        let (sum, count) = boxes.iter().fold((0.0, 0), |(s, n), b| (s + ((mean(&law, &b.2.solved.a).energy - b.2.solved.energy) / b.2.solved.a.at.len() as f64 * EV).powi(2), n + 1));
        tell += &format!("  the law taught these is {:.1} meV an atom off them\n", (sum / count as f64).sqrt());
        let seen: Vec<Arrangement> = taught.iter().map(|b| b.solved.a.clone()).collect();
        let walls = walls(&seen, elements.len());
        let mut number = cells.iter().filter(|c| c.0.starts_with('x')).count();
        let mut next = String::new();
        for (u, unit) in kinds.iter().enumerate() {
            let began = std::time::Instant::now();
            // Atoms far nearer than any the electrons were asked of: the law knows nothing there, and a start that falls in is lost and not followed.
            let of = |x: &Arrangement| {
                let mut fallen = false;
                each_pair(x, |i, j, d| fallen |= d < 0.8 * walls[x.kinds[i] * elements.len() + x.kinds[j]]);
                if fallen { Answer { energy: f64::NAN, forces: vec![[0.0; 3]; x.at.len()], stretch: 0.0 } } else { mean(&law, x) }
            };
            let (found, _, _) = grow(&of, &way(round as u64 + 1), unit, starts, largest(unit));
            tell += &format!("  {:?}: {} crystals, {} starts lost, {:.0} s; meV an atom on its atoms by themselves, A^3 an atom, atoms, met:", units[u], found.crystals.len(), found.lost.len(), began.elapsed().as_secs_f64());
            found.crystals.iter().take(8).for_each(|c| tell += &format!(" ({:.1} {:.2} {} {})", c.energy * EV, c.room * 0.1481847, c.at.at.len(), c.met.len()));
            tell += "\n";
            // A law that does not hold together enough to be asked is given more of what the first round was.
            if found.crystals.len() < low {
                for i in 0..first {
                    let Some(x) = start(&way(2000 + 100 * round as u64 + u as u64), &unit.repeat(1 + i / 2 % largest(unit)), i % 2 == 0, i) else { continue };
                    next += &format!("# round {} formula {u} a start\n{}", round + 1, said(&format!("x{number:03}"), &x, &elements));
                    number += 1;
                }
            }
            if found.crystals.is_empty() { continue; }
            let apart: Vec<f64> = found.crystals.iter().map(|c| unlike(&c.at, &seen)).collect();
            let mut far: Vec<usize> = (0..apart.len()).collect();
            far.sort_by(|i, j| apart[*j].total_cmp(&apart[*i]));
            let mut ask: Vec<(Arrangement, String)> = (0..low.min(apart.len())).map(|i| (found.crystals[i].at.clone(), format!("number {i} of the law's"))).collect();
            ask.extend(far.into_iter().filter(|i| *i >= low).take(odd).map(|i| (found.crystals[i].at.clone(), format!("number {i} of the law's, unlike the solved by {:.2} bohr", apart[i]))));
            let mut s = Stream::at(round as u64, u as u128, 0, Purpose::ThermalNoise);
            ask.push((moved(&found.crystals[0].at, 0.15, None, &mut s), "the law's lowest, moved about".into()));
            if unit.len() > 1 || found.crystals[0].at.at.len() > 1 {
                let to = least * (0.6 + 0.3 * s.uniform());
                ask.push((moved(&found.crystals[0].at, 0.0, Some(to), &mut s), format!("the law's lowest, two pushed to {to:.2} bohr")));
            }
            for (x, why) in ask {
                next += &format!("# round {} formula {u} {why}\n{}", round + 1, said(&format!("x{number:03}"), &x, &elements));
                number += 1;
            }
        }
        put(&format!("{out}/round-{round:02}.txt"), &tell);
        println!("{tell}");
        std::io::stdout().flush().expect("said");
        put(&cells_in, &(text + &next));
    }
}
