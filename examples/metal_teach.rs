//! The large network taught a metal's cells and scored on those kept back.
//!
//! ```sh
//! metal_teach CELLS.txt ELEMENTS STARTS STEPS OUT SOLVED.txt.. ; as: metal_teach cu-1.txt 29 5 6800 copper solved/*.txt
//! ```
//! `EVEN=1` counts each cell by the size of its own forces. `LONE=f45` names the cell that is one atom out of every other's reach: every energy is then what is gained on
//! it, which holds of the law too (one element only).
//!
//! Kept back is every cell whose number is 4 more than a multiple of five. STARTS networks are begun apart, one after another, each
//! written to `OUT-SEED.large`; the score is printed for each and for their mean, all together and by kind of cell (its name's first letter).
//! `SEED=N` begins at another, so that starts can be shared out.
use phys::learned::{atoms, large::Large, teach::{Box, Course}};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let read = |p: &String| std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let elements: Vec<u32> = a[1].split(',').map(|x| x.parse().expect("an element's number")).collect();
    let (starts, steps): (u64, usize) = (a[2].parse().expect("starts"), a[3].parse().expect("steps"));
    let first: u64 = std::env::var("SEED").map_or(1, |s| s.parse().expect("SEED"));
    let said: String = a[5..].iter().map(read).collect();
    let cells = atoms::cells(&read(&a[0]), &elements).expect("cells");
    // What an atom has by itself: with one element any number serves, for the network takes the mean off.
    let (mut boxes, without) = atoms::solved(&cells, &said, &vec![0.0; elements.len()]).expect("answers");
    let lone = std::env::var("LONE").ok();
    if let Some(name) = &lone {
        assert!(elements.len() == 1, "a lone atom of each element is wanted");
        let at = boxes.iter().position(|b| b.name == *name).expect("the lone atom's answer");
        let it = boxes.remove(at).solved.energy;
        boxes.iter_mut().for_each(|b| b.solved.energy -= it * b.solved.a.at.len() as f64);
    }
    let (kept, shown): (Vec<Box>, Vec<Box>) = boxes.into_iter().partition(|b| b.name[1..].parse::<usize>().expect("a cell's number") % 5 == 4);
    println!("taught {} cells, kept back {}, without an answer {}", shown.len(), kept.iter().map(|b| b.name.as_str()).collect::<Vec<_>>().join(" "), without.join(" "));
    let nets: Vec<Large> = (first..first + starts).map(|seed| {
        let began = std::time::Instant::now();
        let course = Course { steps, seed, alone: lone.is_some() as usize, rest: lone.is_some().then_some(0.0), sizes: 0, even: std::env::var_os("EVEN").is_some(), ..Course::usual(elements.len()) };
        let net = atoms::teach(&shown, lone.is_some(), &course, &mut |_, _| {});
        std::fs::write(format!("{}-{seed}.large", a[4]), net.written()).expect("written");
        println!("start {seed}, {:.0} s", began.elapsed().as_secs_f64());
        score(&[&net], &shown, "taught");
        score(&[&net], &kept, "kept back");
        net
    }).collect();
    println!("the mean of {starts}");
    let all: Vec<&Large> = nets.iter().collect();
    score(&all, &shown, "taught");
    score(&all, &kept, "kept back");
}

/// The mean of the networks against the cells: energies in meV an atom, forces in meV/A, and beside them what the forces themselves come to.
fn score(nets: &[&Large], boxes: &[Box], what: &str) {
    let ev = 27211.386;
    let mut off: Vec<(char, f64, f64, f64, usize)> = Vec::new();
    for b in boxes {
        let n = b.solved.a.at.len();
        let said: Vec<_> = nets.iter().map(|x| x.answer(&b.solved.a)).collect();
        let energy = said.iter().map(|s| s.energy).sum::<f64>() / nets.len() as f64;
        let (mut miss, mut size) = (0.0, 0.0);
        for i in 0..n {
            for k in 0..3 {
                let f = said.iter().map(|s| s.forces[i][k]).sum::<f64>() / nets.len() as f64;
                miss += (f - b.solved.forces[i][k]).powi(2);
                size += b.solved.forces[i][k].powi(2);
            }
        }
        off.push((b.name.chars().next().expect("a name"), (energy - b.solved.energy) / n as f64 * ev, miss, size, 3 * n));
        if what == "kept back" && nets.len() > 1 {
            println!("    {} energy {:+.1}, forces {:.0} of {:.0}", b.name, off.last().expect("one").1, (miss / (3 * n) as f64).sqrt() * ev / 0.529177, (size / (3 * n) as f64).sqrt() * ev / 0.529177);
        }
    }
    let mut kinds: Vec<char> = off.iter().map(|o| o.0).collect();
    kinds.dedup();
    for of in std::iter::once(None).chain(kinds.into_iter().map(Some)) {
        let some: Vec<_> = off.iter().filter(|o| of.is_none_or(|k| k == o.0)).collect();
        let count = some.iter().map(|o| o.4).sum::<usize>() as f64;
        let rms = |x: f64, n: f64| (x / n).sqrt();
        println!("  {what} {}: {} cells, energy {:.1} meV an atom, forces {:.0} of {:.0} meV/A", of.map_or("all".into(), String::from), some.len(),
            rms(some.iter().map(|o| o.1 * o.1).sum(), some.len() as f64), rms(some.iter().map(|o| o.2).sum(), count) * ev / 0.529177, rms(some.iter().map(|o| o.3).sum(), count) * ev / 0.529177);
    }
}
