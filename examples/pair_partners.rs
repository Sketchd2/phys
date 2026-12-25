//! Pairs of molecules with dispersion, once for each exchange partner
//! (`runs/e8f/hogg/partners.md`, `docs/PLAY.md` E7): the electrons solved with
//! PBE, then on that one density the energy with each published pairing of an
//! exchange and a non-local correlation. Solving with the non-local term in the
//! field moved the water dimer's binding 0.004 kcal/mol (E7).
//!
//! ```sh
//! cargo run --release --example pair_partners -- BOXES.txt OUT ID...
//! ```
//! `BOXES.txt` as for `surface_box`, isolated only (an edge of 0). `ALONE=N`
//! treats the first N atoms and the rest as two molecules and does each again
//! among the other's functions (counterpoise). `GRIDS=20,6;50,12` are the
//! non-local grids.
use phys::electrons::functional::Functional;
use phys::electrons::grid::molecular_pruned;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve, Inverse, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::{exchange_correlation, Batches, Problem};
use phys::electrons::vdw;
use std::fmt::Write;

/// Every pairing: its name, its semilocal part, and the kernel's constant.
const PARTNERS: [(&str, Functional, f64); 6] = [
    ("pbe", Functional::Pbe, 0.0),
    ("pbe-df1", Functional::PbeXLdaC, -0.8491),
    ("df1", Functional::RevPbeXLdaC, -0.8491),
    ("cx", Functional::CxXLdaC, -0.8491),
    ("df2", Functional::Rpw86XLdaC, -1.887),
    ("rev-df2", Functional::B86rXLdaC, -1.887),
];

/// One problem's lines: `NAME GRID ENERGY` for each partner and grid.
fn energies(p: &Problem, tolerance: f64, grids: &[(usize, usize)], label: &str, out: &mut String) {
    let clock = std::time::Instant::now();
    let settings = Settings { inverse: Inverse::WithoutRedundant(1e-8), grid_coulomb: Some(PoissonSpec::default()), ..Settings::default() };
    let (s, _) = solve(p, 80, tolerance, &settings);
    let solved = clock.elapsed().as_secs_f64();
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let batches = Batches::new(&p.basis, &molecular_pruned(&atoms, p.radial, p.theta, p.prune));
    let xc = |f: Functional| exchange_correlation(&p.basis, &batches, f, &s.density_alpha, &s.density_beta).0;
    let semilocal: Vec<f64> = PARTNERS.iter().map(|(_, f, _)| xc(*f)).collect();
    let mut d = s.density_alpha.clone();
    d.a.iter_mut().zip(&s.density_beta.a).for_each(|(x, y)| *x += y);
    writeln!(out, "{label} converged {} steps {} solve {solved:.0} s", s.converged, s.iterations).expect("a string");
    writeln!(out, "{label} pbe - {:.12}", s.energy).expect("a string");
    for &(radial, theta) in grids {
        let grid = molecular_pruned(&atoms, radial, theta, false);
        let nb = Batches::new(&p.basis, &grid);
        let dens = vdw::density_on(&p.basis, &nb, &d, grid.points.len());
        let nl = |z: f64| {
            let sites = vdw::sites(&grid, &dens, z, vdw::FLOOR);
            if !ON_CARD.load(std::sync::atomic::Ordering::Relaxed) {
                return vdw::nonlocal_energy(&sites, vdw::kernel_table());
            }
            let points: Vec<vdw::RowPoint> = sites.iter().map(|s| vdw::RowPoint { r: s.r, wn: s.wn, q: s.q }).collect();
            0.5 * vdw::row_engine().rows(&points, vdw::kernel_table(), false).iter().zip(&points).map(|(r, p)| p.wn * r.a).sum::<f64>()
        };
        let (one, two) = (nl(-0.8491), nl(-1.887));
        for ((name, _, z), x) in PARTNERS.iter().zip(&semilocal).skip(1) {
            let e = s.energy - semilocal[0] + x + if *z == -0.8491 { one } else { two };
            writeln!(out, "{label} {name} {radial},{theta} {e:.12}").expect("a string");
        }
    }
    writeln!(out, "{label} seconds {:.0}", clock.elapsed().as_secs_f64()).expect("a string");
}

/// Whether the double sum goes to the installed row engine
/// (`gpu/examples/pair_partners.rs`) and not to the processor.
pub static ON_CARD: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

pub fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the arrangements");
    std::fs::create_dir_all(&a[1]).expect("a directory for the results");
    let tolerance: f64 = std::env::var("TOL").map_or(1e-8, |t| t.parse().expect("a tolerance"));
    let grids: Vec<(usize, usize)> = std::env::var("GRIDS").unwrap_or("20,6;50,12".into()).split(';').map(|g| {
        let (r, t) = g.split_once(',').expect("radial,theta");
        (r.parse().expect("a count"), t.parse().expect("a count"))
    }).collect();
    let alone: Option<usize> = std::env::var("ALONE").ok().map(|n| n.parse().expect("a count of atoms"));
    let mut lines = text.lines();
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split_whitespace().collect();
        let (id, n) = (h[1], h[3].parse::<usize>().expect("a count"));
        let atoms: Vec<Vec<f64>> = lines.by_ref().take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
        let done = format!("{}/{id}.txt", a[1]);
        if !a[2..].iter().any(|w| id.starts_with(w.as_str())) || std::path::Path::new(&done).exists() {
            continue;
        }
        assert_eq!(h[2].parse::<f64>().expect("an edge"), 0.0, "isolated molecules only");
        let z: Vec<u32> = atoms.iter().map(|x| x[0] as u32).collect();
        let mut p = Molecule { z: z.clone(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        p.without_primitives_below(0.1);
        let mut out = format!("box {id} atoms {n}\n");
        energies(&p, tolerance, &grids, "whole", &mut out);
        if let Some(first) = alone {
            for (label, keep) in [("first", 0..first), ("second", first..n)] {
                let electrons = keep.clone().map(|i| z[i]).sum::<u32>() as f64;
                let keep: Vec<usize> = keep.collect();
                energies(&p.with_ghosts(&keep, electrons), tolerance, &grids, label, &mut out);
            }
        }
        std::fs::write(&done, &out).expect("the result");
        println!("{id} done");
    }
}
