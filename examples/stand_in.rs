//! Answers in the electrons' place, with their program's arguments and files: a surface's own
//! parts and a large network, whose every property can be found beforehand. It is what
//! `phys-substance` is tried on before a day of the electrons is given to it.
//!
//! ```sh
//! cargo run --release --example stand_in -- BOXES.txt OUT ID...      # STAND_IN=water.surface[,A.large]
//! ```
use phys::learned::large::Large;
use phys::learned::teach::arrangements;
use phys::learned::Surface;
use std::fmt::Write;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let read = |f: &str| std::fs::read_to_string(f).unwrap_or_else(|e| panic!("{f}: {e}"));
    let given = std::env::var("STAND_IN").expect("STAND_IN=SURFACE,LARGE");
    // A surface by itself answers with its own small network.
    let (surface, large) = given.split_once(',').map_or((&given[..], None), |(s, l)| (s, Some(l)));
    let (surface, large) = (Surface::read(&read(surface)).expect("a surface"), large.map(|l| Large::read(&read(l)).expect("a network")));
    std::fs::create_dir_all(&a[1]).expect("a directory for the results");
    let atoms = surface.own.atoms;
    for (id, x) in arrangements(&surface, &read(&a[0])).expect("arrangements") {
        let done = format!("{}/{id}.txt", a[1]);
        if !a[2..].iter().any(|w| id.starts_with(w.as_str())) || std::path::Path::new(&done).exists() {
            continue;
        }
        // A molecule by itself is its own energy: the network was only taught to say nothing of it.
        let alone = x.at.len() == atoms;
        let (between, charges) = (large.as_ref().map_or_else(|| surface.network.answer(&x), |l| l.answer(&x)), surface.charges.answer(&x));
        let mut energy = if alone { 0.0 } else { between.energy } + charges.energy;
        let mut forces = charges.forces;
        if !alone {
            forces.iter_mut().zip(&between.forces).for_each(|(a, b)| (0..3).for_each(|k| a[k] += b[k]));
        }
        for (at, f) in x.at.chunks_exact(atoms).zip(forces.chunks_exact_mut(atoms)) {
            let mut own = vec![[0.0; 3]; atoms];
            energy += surface.own.answer(at, &mut own) + surface.own.rest.expect("a surface that says what a molecule at rest holds");
            f.iter_mut().zip(&own).for_each(|(a, b)| (0..3).for_each(|k| a[k] += b[k]));
        }
        let mut out = format!("box {id} edge {} atoms {}\nenergy {energy:.12}\nconverged true\n", x.edge, x.at.len());
        forces.iter().for_each(|f| writeln!(out, "gradient {:.12} {:.12} {:.12}", -f[0], -f[1], -f[2]).expect("text"));
        if alone {
            let d: [f64; 3] = std::array::from_fn(|k| x.at.iter().zip(&surface.charges.each).map(|(r, q)| r[k] * q).sum());
            writeln!(out, "dipole {:.12} {:.12} {:.12}", d[0], d[1], d[2]).expect("text");
        }
        std::fs::write(done, out).expect("a result");
    }
}
