//! What groups of molecules hold beyond their members, from Hartree-Fock up a ladder that has no constant in it:
//! MP2, CCSD, CCSD(T) (`runs/e8f/hogg/blind-match.md`).
//!
//! ```sh
//! cargo run --release --example blind_reference -- GROUPS.txt OUT ID...
//! ```
//! `GROUPS.txt` as for `surface_box`, isolated, every molecule `ATOMS=n` atoms. Every subset of the molecules is solved among
//! the whole group's functions (counterpoise), so what two or three hold beyond their parts follows by subtraction.
//! `BASIS=name` is one of [`functions`]; `UP=mp2|cc`. `LEAST=x` has the coupled clusters among the empty orbitals that hold more than `x`
//! of an electron by MP2, `mp2` then being that of the same few. `DUMP=file` writes the basis out and stops.
use phys::electrons::coupled::{coupled, trimmed};
use phys::electrons::functional::Functional;
use phys::electrons::hf::{frozen_core, hartree_fock, mp2};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::Problem;
use std::fmt::Write;

/// Every atom's own orbitals have these primitives beside them: `top` is the highest angular momentum of a heavy atom's (a
/// hydrogen's is one less), each angular momentum has one function more than the next above it, two at the top, and they go up from the widest by 2.5.
///
/// **A stand-in.** The widest exponents were set by hand from the size of the outer orbitals, the same for every element of the first
/// row, and a set of the engine's own derivation is still wanted. What they do is measured by how the energies settle as `top` grows.
fn functions(z: u32, top: usize) -> Vec<(usize, f64)> {
    let heavy = z > 2;
    let top = if heavy { top } else { top - 1 };
    let widest = if heavy { [0.08, 0.06, 0.2, 0.35, 0.6] } else { [0.03, 0.1, 0.25, 0.5, 0.9] };
    (0..=top).flat_map(|l| (0..top - l + 2).map(move |k| (l, widest[l] * 2.5f64.powi(k as i32)))).collect()
}

fn problem(m: &Molecule, basis: &str) -> Problem {
    match basis {
        "engine" => m.problem(Functional::Pbe),
        t => {
            let top: usize = t.strip_prefix("top").expect("engine or topN").parse().expect("a number");
            let extra: Vec<_> = m.z.iter().map(|z| functions(*z, top)).collect();
            m.problem_with(Functional::Pbe, Some(&extra))
        }
    }
}

fn dump(p: &Problem, file: &str) {
    let mut s = String::new();
    for (z, r) in &p.nuclei {
        writeln!(s, "atom {z} {} {} {}", r[0], r[1], r[2]).expect("a string");
    }
    for (what, b) in [("shell", &p.basis), ("aux", p.auxiliary.as_ref().expect("an auxiliary basis"))] {
        for h in &b.shells {
            writeln!(s, "{what} {} {} {} {} {:?} {:?}", h.l, h.centre[0], h.centre[1], h.centre[2], h.exponents, h.coefficients).expect("a string");
        }
    }
    std::fs::write(file, s).expect("the basis");
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the groups");
    std::fs::create_dir_all(&a[1]).expect("a directory for the results");
    let set = |name: &str, or: &str| std::env::var(name).unwrap_or(or.into());
    let each: usize = set("ATOMS", "3").parse().expect("a count");
    let (basis, up) = (set("BASIS", "engine"), set("UP", "mp2"));
    let least: Option<f64> = std::env::var("LEAST").ok().map(|x| x.parse().expect("a number"));
    let mut lines = text.lines();
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split_whitespace().collect();
        let (id, n) = (h[1], h[3].parse::<usize>().expect("a count"));
        let atoms: Vec<Vec<f64>> = lines.by_ref().take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
        let done = format!("{}/{id}.txt", a[1]);
        if !a[2..].iter().any(|w| id.starts_with(w.as_str())) || std::path::Path::new(&done).exists() {
            continue;
        }
        let z: Vec<u32> = atoms.iter().map(|x| x[0] as u32).collect();
        let whole = problem(&Molecule { z: z.clone(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }, &basis);
        if let Ok(f) = std::env::var("DUMP") {
            return dump(&whole, &f);
        }
        let many = n / each;
        let mut out = format!("group {id} molecules {many} basis {basis} functions {}\n", whole.basis.size);
        // The whole first, then every smaller part, each named by its members.
        // What is through is kept beside, so that a run that was stopped goes on where it was: `PARTS=directory`.
        let beside = std::env::var("PARTS").ok().map(|d| format!("{d}/{}-{id}-{basis}-{up}-{least:?}.parts", a[1].replace('/', "_")));
        let had = beside.as_ref().and_then(|f| std::fs::read_to_string(f).ok()).unwrap_or_default();
        for part in (1..1usize << many).rev() {
            let clock = std::time::Instant::now();
            let name: String = (0..many).filter(|i| part >> i & 1 == 1).map(|i| i.to_string()).collect();
            if let Some(l) = had.split_inclusive('\n').find(|l| l.ends_with('\n') && l.starts_with(&format!("part {name} "))) {
                out.push_str(l);
                continue;
            }
            let begun = out.len();
            let keep: Vec<usize> = (0..n).filter(|i| part >> (i / each) & 1 == 1).collect();
            let p = whole.with_ghosts(&keep, keep.iter().map(|i| z[*i]).sum::<u32>() as f64);
            let hf = hartree_fock(&p, 100, 1e-9);
            let cores = frozen_core(&z, &keep);
            let solved = clock.elapsed().as_secs_f64();
            write!(out, "part {name} converged {} hf {:.10}", hf.converged, hf.energy).expect("a string");
            if up == "cc" {
                let few = least.map(|x| trimmed(&p, &hf, cores, x));
                let c = coupled(&p, few.as_ref().unwrap_or(&hf), cores, 1e-8);
                write!(out, " mp2 {:.10} ccsd {:.10} triples {:.10} settled {} in {}", c.mp2, c.ccsd, c.triples, c.converged, c.iterations).expect("a string");
                few.iter().for_each(|f| write!(out, " among {}", f.m - f.occupied).expect("a string"));
            } else {
                let m = mp2(&p, &hf, cores);
                write!(out, " mp2 {:.10} same-spin {:.10}", m.correlation, m.same_spin).expect("a string");
            }
            writeln!(out, " seconds {solved:.1} {:.1}", clock.elapsed().as_secs_f64() - solved).expect("a string");
            if let Some(f) = &beside {
                use std::io::Write as _;
                std::fs::OpenOptions::new().create(true).append(true).open(f).and_then(|mut f| f.write_all(out[begun..].as_bytes())).expect("the part");
            }
        }
        std::fs::write(&done, &out).expect("the result");
        beside.iter().for_each(|f| drop(std::fs::remove_file(f)));
        print!("{out}");
    }
}
