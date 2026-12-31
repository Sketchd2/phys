//! Which crystals a taught law finds, from random starts and nothing said of any (`learned::search`).
//!
//! ```sh
//! metal_search CELLS.txt ELEMENTS SOLVED.txt STARTS MOST SEEDS NET.large.. ; as: metal_search cu-1.txt 29 all.txt 100 8 1,2 copper-*.large
//! ```
//!
//! The law is the mean of the networks. CELLS and SOLVED are what they were taught: the room of those cells sets the range starts are drawn from and how near two atoms
//! may begin, and what they hold says how unlike them a find is. STARTS a size with symmetry and as many without, up to MOST atoms, once
//! for each of SEEDS. `PRESSURE=` bar, `KELVIN=` for the waves' free energy, `ROOM=least,most` (bohr^3 an atom) says the range
//! of starts instead, for a law that has been taught atoms far apart. `ASK=` how many of the lowest and of the least like are written out as cells for the electrons.
use phys::learned::{atoms, large::Large, search::{grow, unlike, within, Crystal, Found, Waves, Way}, Answer, Arrangement};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let read = |p: &String| std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let number = |name: &str, or: f64| std::env::var(name).map_or(or, |x| x.parse().unwrap_or_else(|e| panic!("{name}: {e}")));
    let elements: Vec<u32> = a[1].split(',').map(|x| x.parse().expect("an element's number")).collect();
    let (starts, most): (usize, usize) = (a[3].parse().expect("starts"), a[4].parse().expect("atoms"));
    let seeds: Vec<u64> = a[5].split(',').map(|x| x.parse().expect("a seed")).collect();
    let nets: Vec<Large> = a[6..].iter().map(|p| Large::read(&read(p)).expect("a network")).collect();
    let cells = atoms::cells(&read(&a[0]), &elements).expect("cells");
    let (boxes, _) = atoms::solved(&cells, &read(&a[2]), &vec![0.0; elements.len()]).expect("answers");
    let taught: Vec<Arrangement> = boxes.into_iter().map(|b| b.solved.a).collect();
    let law = |x: &Arrangement| -> Answer {
        let said: Vec<Answer> = nets.iter().map(|n| n.answer(x)).collect();
        let share = 1.0 / nets.len() as f64;
        let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; x.at.len()], stretch: 0.0 };
        for s in said {
            out.energy += share * s.energy;
            out.stretch += share * s.stretch;
            out.forces.iter_mut().zip(&s.forces).for_each(|(o, f)| (0..3).for_each(|k| o[k] += share * f[k]));
        }
        out
    };
    // Slabs have more room than any crystal: the range is of what fills its box, which a cell's nearest atoms' distance says.
    let nearest = |x: &Arrangement| (1..).map(|i| i as f64 * 0.1).find(|r| within(x, *r)).expect("atoms repeat");
    let room = |x: &Arrangement| x.edge.powi(3) / x.at.len() as f64;
    let full: Vec<&Arrangement> = taught.iter().filter(|x| room(x) < 3.0 * nearest(x).powi(3)).collect();
    let range = full.iter().map(|x| room(x)).fold([f64::INFINITY, 0.0], |r, v| [f64::min(r[0], v), f64::max(r[1], v)]);
    let range = std::env::var("ROOM").map_or(range, |x| {
        let v: Vec<f64> = x.split(',').map(|x| x.parse().expect("ROOM: least,most, bohr^3 an atom")).collect();
        [v[0], v[1]]
    });
    let least = taught.iter().map(nearest).fold(f64::INFINITY, f64::min);
    let kelvin = number("KELVIN", 300.0);
    let pressure = number("PRESSURE", 0.0) / 2.942_101_57e8;
    println!("taught {} cells; room {:.1} to {:.1} bohr^3, no nearer than {least:.1} bohr; {} networks", taught.len(), range[0], range[1], nets.len());
    let mut sets: Vec<Found> = Vec::new();
    for seed in &seeds {
        let way = Way { seed: *seed, room: range, least, pressure, gentle: 1e-5, energy: 2e-6, share: 3e-3 };
        let began = std::time::Instant::now();
        let (found, size, ended) = grow(&law, &way, &(0..elements.len()).collect::<Vec<_>>(), starts, most);
        println!("seed {seed}: {way:?}\n  {} crystals from boxes of up to {size}, {}; {} starts lost; {:.0} s", found.crystals.len(), if ended { "two sizes running with nothing lower" } else { "NOT ENDED: nothing larger was looked at" }, found.lost.len(), began.elapsed().as_secs_f64());
        for n in 1..=size {
            let n = n * elements.len();
            let ([(p, x), (q, y)], met) = ([false, true].map(|s| found.unseen(n, s)), found.crystals[0].met.iter().filter(|m| m.0 == n).count());
            println!("  {n} atoms: {p} at rest, unseen {x:.2}; with symmetry {q}, unseen {y:.2}; the lowest met {met}");
        }
        sets.push(found);
    }
    let masses: Vec<f64> = elements.iter().map(|z| phys::chem::elements::Element(*z as u8).mass_kg().expect("a mass") / 9.1093837139e-31).collect();
    let ev = 27211.386;
    // Every seed's finds together, one of each. Atoms too far apart to feel each other are one thing whatever their room, and the one with the least stands for all: their energy is what they have with nothing near.
    let one = |a: &Crystal, b: &Crystal| (a.energy - b.energy).abs() < 4e-6 && (a.room / b.room - 1.0).abs() < 0.01;
    let by_itself = |k: usize| law(&Arrangement { edge: 10.0 * nets[0].reach, sides: phys::learned::CUBE, lean: phys::learned::SQUARE, kinds: vec![k].into(), at: vec![[0.0; 3]] }).energy;
    let nothing: Vec<f64> = (0..elements.len()).map(by_itself).collect();
    let felt = |c: &Crystal| (c.energy - c.at.kinds.iter().map(|k| nothing[*k]).sum::<f64>() / c.at.kinds.len() as f64).abs() > 4e-6;
    let mut first: Vec<&Crystal> = Vec::new();
    let mut alone: Vec<&Crystal> = Vec::new();
    for c in sets.iter().flat_map(|s| &s.crystals) {
        let list = if felt(c) { &mut first } else { &mut alone };
        if !list.iter().any(|f| one(f, c)) {
            list.push(c);
        }
    }
    println!("{} crystals from all seeds together; {} more are atoms that do not feel each other, kept as one", first.len(), alone.len());
    first.extend(alone.into_iter().min_by(|a, b| a.room.total_cmp(&b.room)));
    first.sort_by(|a, b| a.energy.total_cmp(&b.energy));
    let floor = first[0].energy;
    let odd: Vec<f64> = first.iter().map(|c| unlike(&c.at, &taught)).collect();
    let mut by: Vec<usize> = (0..odd.len()).collect();
    by.sort_by(|i, j| odd[*j].total_cmp(&odd[*i]));
    let ask = number("ASK", 5.0) as usize;
    let mut asked: Vec<usize> = (0..ask.min(odd.len())).chain(by.into_iter().take(ask)).collect();
    asked.sort_unstable();
    asked.dedup();
    println!("number, meV an atom above the lowest, A^3 an atom, atoms, met by each seed, unlike the taught (bohr), waves' lowest (K), with the waves at {kelvin} K meV above the lowest that holds");
    let waves: Vec<Waves> = asked.iter().map(|&i| Waves::of(&law, &first[i].at, &masses, 15.0)).collect();
    let free: Vec<Option<f64>> = asked.iter().zip(&waves).map(|(&i, w)| w.free(kelvin).map(|f| f + first[i].energy)).collect();
    let best = free.iter().flatten().fold(f64::INFINITY, |m, x| m.min(*x));
    for ((&i, w), f) in asked.iter().zip(&waves).zip(&free) {
        let c = &first[i];
        let met = sets.iter().map(|r| r.crystals.iter().find(|d| one(d, c)).map_or(0, |d| d.met.len()).to_string()).collect::<Vec<_>>().join(",");
        println!("{i:4} {:8.1} {:7.2} {:2} {met:>7} {:6.2} {:7.0} {}", (c.energy - floor) * ev, c.room * 0.529177f64.powi(3), c.at.at.len(), odd[i], w.kelvins[0], f.map_or("does not hold at rest".into(), |f| format!("{:.1}", (f - best) * ev)));
    }
    for &i in &asked {
        let c = &first[i].at;
        println!("cell f{i:02} {}", c.box_said().replace(',', " "));
        c.at.iter().zip(c.kinds.iter()).for_each(|(x, k)| println!("{} {:.8} {:.8} {:.8}", elements[*k], x[0], x[1], x[2]));
    }
}

