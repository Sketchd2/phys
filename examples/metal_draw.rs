//! A metal's next cells for the electrons, drawn from runs of the law they are to better.
//!
//! ```sh
//! metal_draw CELLS.txt ELEMENTS SOLVED.txt FIRST MANY SEED NET.large.. ; as: metal_draw cu-1.txt 29 all.txt 35 32 1 copper-*.large > new.txt
//! ```
//!
//! Each draw is eight atoms (`ATOMS=8`) run for `STEPS=1000` of `STEP=3` fs at a temperature drawn from `KELVIN=300,5000`, on the mean of the networks. Every other one begins as the lowest
//! crystal the search found (`CRYSTALS=`, a file of cells, taken in turn), the rest from a taught cell that is no crystal, so that both
//! what has not melted and what has not frozen are met; which each is at the end is the law's own affair. The box gives until the law pushes back as hard as
//! `BAR=0` asks, within the room of the taught cells that fill their boxes: a vapour is not the law's to say.
//! A run ends early where the networks part: where their forces differ among themselves by more than `LEAVE=0.4` of the forces' own size. There the law has
//! left what it was taught, a few steps on it may fall into a hole of its own making, and that arrangement is the one worth asking of. The number chooses what is asked and
//! nothing of what is answered.
//!
//! The last `CLOSE=4` have two neighbours pushed together, to between 0.6 and 0.9 of the nearest any taught two are: what no run
//! comes to by itself and every law must know to be a wall.
//! Names are `r` and a number from FIRST on. What is told of each stands before it as a remark.
use phys::learned::{atoms, large::Large, loose::{run, Bath}, search::within, Answer, Arrangement};
use phys::rng::{Purpose, Stream};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let read = |p: &str| std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"));
    let said = |name: &str, or: &str| std::env::var(name).unwrap_or(or.to_string());
    let elements: Vec<u32> = a[1].split(',').map(|x| x.parse().expect("an element's number")).collect();
    let [first, many, seed] = [3, 4, 5].map(|i| a[i].parse::<usize>().expect("a number"));
    let nets: Vec<Large> = a[6..].iter().map(|p| Large::read(&read(p)).expect("a network")).collect();
    let (atoms_in, steps): (usize, usize) = (said("ATOMS", "8").parse().expect("ATOMS"), said("STEPS", "1000").parse().expect("STEPS"));
    let step = said("STEP", "3").parse::<f64>().expect("STEP") / 0.024_188_843;
    let kelvin: Vec<f64> = said("KELVIN", "300,5000").split(',').map(|x| x.parse().expect("KELVIN")).collect();
    let asked = said("BAR", "0").parse::<f64>().expect("BAR") / 2.942_101_57e8;
    let cells = atoms::cells(&read(&a[0]), &elements).expect("cells");
    let (boxes, _) = atoms::solved(&cells, &read(&a[2]), &vec![0.0; elements.len()]).expect("answers");
    let room = |x: &Arrangement| x.edge.powi(3) / x.at.len() as f64;
    let nearest = |x: &Arrangement| (1..).map(|i| i as f64 * 0.1).find(|r| within(x, *r)).expect("atoms repeat");
    // What fills its box and is pulled about: no crystal, no slab.
    let loose: Vec<&Arrangement> = boxes.iter().filter(|b| b.solved.forces.iter().flatten().any(|f| f.abs() > 1e-3)).map(|b| &b.solved.a).filter(|x| x.at.len() == atoms_in && room(x) < 3.0 * nearest(x).powi(3)).collect();
    let bounds = loose.iter().map(|x| room(x)).fold([f64::INFINITY, 0.0], |r, v| [f64::min(r[0], v), f64::max(r[1], v)]);
    let crystals: Vec<Arrangement> = atoms::cells(&read(&said("CRYSTALS", "")), &elements).expect("crystals").into_iter().map(|c| c.1).collect();
    let least = boxes.iter().map(|b| nearest(&b.solved.a)).fold(f64::INFINITY, f64::min);
    let (leave, pushed) = (said("LEAVE", "0.4").parse::<f64>().expect("LEAVE"), said("CLOSE", "4").parse::<usize>().expect("CLOSE"));
    let masses: Vec<f64> = elements.iter().map(|z| phys::chem::elements::Element(*z as u8).mass_kg().expect("a mass") / 9.1093837139e-31).collect();
    println!("# metal_draw {}; room kept within {:.1} to {:.1} bohr^3; the taught no nearer than {least:.1} bohr", a.join(" "), bounds[0], bounds[1]);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let done = std::sync::Mutex::new(vec![String::new(); many]);
    std::thread::scope(|s| for _ in 0..std::thread::available_parallelism().map_or(1, |n| n.get()).min(many) {
        s.spawn(|| loop {
            let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            if i >= many { return; }
            let mut stream = Stream::at(seed as u64, (first + i) as u128, 0, Purpose::ThermalNoise);
            let t = kelvin[0] + (kelvin[1] - kelvin[0]) * stream.uniform();
            let cold = i % 2 == 0;
            let mut x = if cold { grown_to(&crystals[i / 2 % crystals.len()], atoms_in) } else { loose[(stream.uniform() * loose.len() as f64) as usize % loose.len()].clone() };
            let bath = Bath { kelvin: t, step, drag: 1.0 / (100.0 / 0.024_188_843) };
            let parted = std::cell::Cell::new(false);
            let of = |a: &Arrangement| {
                let all: Vec<Answer> = nets.iter().map(|n| n.answer(a)).collect();
                let n = all.len() as f64;
                let mut mean = Answer { energy: all.iter().map(|e| e.energy).sum::<f64>() / n, stretch: all.iter().map(|e| e.stretch).sum::<f64>() / n, forces: vec![[0.0; 3]; a.at.len()] };
                let (mut size, mut apart) = (0.0, 0.0);
                for j in 0..a.at.len() {
                    for k in 0..3 {
                        let f = all.iter().map(|e| e.forces[j][k]).sum::<f64>() / n;
                        mean.forces[j][k] = f;
                        size += f * f;
                        apart += all.iter().map(|e| (e.forces[j][k] - f).powi(2)).sum::<f64>() / (n - 1.0);
                    }
                }
                // A crystal at rest has forces of nothing: what heat would give it is the least they are set against.
                parted.set(apart.sqrt() > leave * size.sqrt().max((3 * a.at.len()) as f64 * 1e-3));
                mean
            };
            let warm = t * 3.166_811_563e-6;
            let (mut push, mut late) = (0.0, (0.0, 0));
            const TURN: usize = 25;
            let mut gone = 0;
            let mut last = x.clone();
            'run: for turn in 0..steps / TURN {
                let mut mean = 0.0;
                let volume = x.edge.powi(3);
                let mut left = false;
                (x, _) = run(&of, &x, &masses, bath, TURN, &mut stream, &mut |_, a, e| if !left {
                    gone += 1;
                    last = a.clone();
                    left = parted.get();
                    mean += (atoms_in as f64 * warm - e.stretch / 3.0) / volume / TURN as f64;
                });
                if left { break 'run; }
                push = 0.9 * push + 0.1 * (mean - asked);
                if 2 * turn > steps / TURN { late.0 += mean; late.1 += 1; }
                // Some hundredth of its room at most in one go, and by a stiffness no metal's is far from.
                let by = (1.0 + (push / 5e-3).clamp(-0.01, 0.01)).clamp(bounds[0] * atoms_in as f64 / volume, bounds[1] * atoms_in as f64 / volume).cbrt();
                x.edge *= by;
                x.at.iter_mut().flatten().for_each(|r| *r *= by);
            }
            let mut x = last;
            let mut close = String::new();
            if i + pushed >= many {
                let (one, other, d) = near(&x);
                let long = d.iter().map(|q| q * q).sum::<f64>().sqrt();
                let to = least * (0.6 + 0.3 * stream.uniform());
                for k in 0..3 {
                    let by = 0.5 * d[k] * (1.0 - to / long);
                    x.at[one][k] += by;
                    x.at[other][k] -= by;
                }
                close = format!(", two pushed to {to:.2} bohr");
            }
            let mut out = format!("# from {}, {t:.0} K, {:.2} A^3 an atom, {}, nearest {:.1} bohr{close}\ncell r{:02} {}\n", if cold { "a crystal" } else { "a crowd" }, room(&x) * 0.529177f64.powi(3), if gone < steps / TURN * TURN { format!("the networks part after {gone} steps") } else { format!("pushes {:.1} GPa", late.0 / late.1 as f64 * 29421.0) }, nearest(&x), first + i, if x.square() { x.box_of().map(|l| format!("{l:.8}")).join(" ") } else { x.box_said().replace(',', " ") });
            for (r, k) in x.at.iter().zip(x.kinds.iter()) { out += &format!("{} {:.8} {:.8} {:.8}\n", elements[*k], r[0], r[1], r[2]); }
            done.lock().expect("drawn")[i] = out;
        });
    });
    done.into_inner().expect("drawn").iter().for_each(|d| print!("{d}"));
}

/// A crystal repeated along whichever side is shortest until so many atoms are in its box.
fn grown_to(c: &Arrangement, atoms: usize) -> Arrangement {
    let mut x = c.clone();
    while x.at.len() < atoms {
        let mut rows = x.rows();
        let long = |r: [f64; 3]| r.iter().map(|x| x * x).sum::<f64>();
        let k = (0..3).min_by(|i, j| long(rows[*i]).total_cmp(&long(rows[*j]))).expect("three sides");
        let next: Vec<[f64; 3]> = x.at.iter().map(|r| std::array::from_fn(|q| r[q] + rows[k][q])).collect();
        let at = [x.at.clone(), next].concat();
        rows[k] = rows[k].map(|q| 2.0 * q);
        x = Arrangement::laid(rows, x.kinds.repeat(2).into(), &at);
    }
    assert_eq!(x.at.len(), atoms, "no {atoms} atoms are this crystal's doubled and doubled again");
    x
}

/// The two atoms of a box that are nearest, and the way from the first to the second.
fn near(x: &Arrangement) -> (usize, usize, [f64; 3]) {
    let rows = x.rows();
    let mut best = (0, 0, [f64::INFINITY; 3]);
    let long = |d: [f64; 3]| d.iter().map(|q| q * q).sum::<f64>();
    for i in 0..x.at.len() {
        for j in 0..i {
            for m in 0..27 {
                let s = [m % 3, m / 3 % 3, m / 9].map(|q| q as f64 - 1.0);
                let d: [f64; 3] = std::array::from_fn(|k| x.at[j][k] - x.at[i][k] + (0..3).map(|q| s[q] * rows[q][k]).sum::<f64>());
                if long(d) < long(best.2) { best = (i, j, d); }
            }
        }
    }
    best
}
