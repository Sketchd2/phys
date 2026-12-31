//! What groups of molecules hold beyond their members by every functional the engine has, on the density of vdW-DF2, as the
//! boxes of a run were asked (`surface_box`, `OTHERS=1`): the other side of `blind_reference`'s ledger
//! (`runs/e8f/hogg/blind-match.md`).
//!
//! ```sh
//! ATOMS=3 cargo run --release --example blind_partners -- GROUPS.txt OUT ID...
//! ```
//! Every part of a group among the whole group's functions, one line each: `part 01 converged true df2 E pbe-df1 E ..`, hartree.
use phys::electrons::functional::Functional;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve, Inverse, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::vdw::{NonlocalSpec, PARTNERS};
use std::fmt::Write;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the groups");
    std::fs::create_dir_all(&a[1]).expect("a directory for the results");
    let each: usize = std::env::var("ATOMS").expect("ATOMS=n").parse().expect("a count");
    let tolerance: f64 = std::env::var("TOL").map_or(1e-7, |t| t.parse().expect("a tolerance"));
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
        let mut whole = Molecule { z: z.clone(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Rpw86XLdaC);
        whole.without_primitives_below(0.1);
        whole.nonlocal = Some(NonlocalSpec::smooth(-1.887));
        let settings = Settings { inverse: Inverse::WithoutRedundant(1e-8), grid_coulomb: Some(PoissonSpec::default()), others: PARTNERS.iter().map(|(_, f, z)| (*f, *z)).collect(), ..Settings::default() };
        let many = n / each;
        let mut out = format!("group {id} molecules {many} functions {}\n", whole.basis.size);
        for part in (1..1usize << many).rev() {
            let clock = std::time::Instant::now();
            let keep: Vec<usize> = (0..n).filter(|i| part >> (i / each) & 1 == 1).collect();
            let p = whole.with_ghosts(&keep, keep.iter().map(|i| z[*i]).sum::<u32>() as f64);
            let (s, report) = solve(&p, 40, tolerance, &settings);
            let name: String = (0..many).filter(|i| part >> i & 1 == 1).map(|i| i.to_string()).collect();
            write!(out, "part {name} converged {} solved {:.10}", s.converged, s.energy).expect("a string");
            for ((name, ..), e) in PARTNERS.iter().zip(&report.others) {
                write!(out, " {name} {:.10}", s.energy + e).expect("a string");
            }
            writeln!(out, " seconds {:.1}", clock.elapsed().as_secs_f64()).expect("a string");
        }
        std::fs::write(&done, &out).expect("the result");
        print!("{out}");
    }
}
