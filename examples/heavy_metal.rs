//! A face-centred metal in a box: the energy at listed lattice constants, with levels filled in part.
//!
//! ```sh
//! cargo run --profile fast --example heavy_metal -- Z TOLERANCE CUT CELL WAYS WIDTH RADIAL,ANGULAR,LMAX OUT A...
//! ```
//! `CELL` is `cube:i,j,k`, so many of the cube of four atoms along each side, or `post:i,j,k` of the
//! upright cell of two (`a/2^(1/2)`, `a/2^(1/2)`, `a`), its second atom in the middle. `WAYS` is
//! `none`, or `all` for the functions turning along every choice of sides (eight ways: the points of a grid twice as
//! fine), or `waves:i,j,k@q`, the waves `(n + q) / i` of a turn along each side (`smeared::waves`). `WIDTH` is the smearing, hartree. Lattice constants `A` in angstrom. Each result is a line of
//! `OUT`, energies an atom; one already there is skipped. `SIZE=x` as in `heavy_atom`; `SHIFT=x` moves the
//! first atom x bohr along the first side and prints the force on it; `FORCES=1` without moving it.
//! `RELATIVISTIC=1` for relativity in the basis and the electrons.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::sampled::smeared::waves;
use phys::electrons::linear::{solve, solve_with_gradient, Coarse, Inverse, Periodic, Settings};
use phys::electrons::molecule::{use_basis, Molecule};
use std::io::Write;

const ANGSTROM: f64 = 1.0 / 0.529177210903;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (z, tol, cut, width) = (a[0].parse::<u32>().unwrap(), a[1].parse::<f64>().unwrap(), a[2].parse::<f64>().unwrap(), a[5].parse::<f64>().unwrap());
    let list = |s: &str| s.split(',').map(|x| x.parse::<usize>().unwrap()).collect::<Vec<_>>();
    let (kind, times) = a[3].split_once(':').expect("cube:i,j,k");
    let (times, grid) = (list(times), list(&a[6]));
    let times = [times[0], times[1], times[2]];
    use_basis(common::basis_of(z, tol), Functional::Pbe);
    let given = |name: &str| std::env::var(name).ok().map(|x| x.parse::<f64>().unwrap());
    let (size, shift) = (given("SIZE"), given("SHIFT"));
    let turns: Vec<[bool; 3]> = if a[4] == "all" { (1..8).map(|k| [k & 1 > 0, k & 2 > 0, k & 4 > 0]).collect() } else { Vec::new() };
    let waves = a[4].strip_prefix("waves:").map_or(Vec::new(), |w| {
        let (times, by) = w.split_once('@').expect("waves:i,j,k@q");
        let times = list(times);
        waves([times[0], times[1], times[2]], by.parse().unwrap())
    });
    let forces = shift.is_some() || given("FORCES").is_some();
    let single = |x: Option<f64>| x.map_or("-".to_string(), |x| x.to_string());
    let mut head = format!("{z} {tol:e} cut {cut} {} {} width {width} grid {} size {} shift {}", a[3], a[4], a[6], single(size), single(shift));
    if let Some(x) = given("LEAST") {
        head += &format!(" least {x:e}");
    }
    if common::relativistic() {
        head += " relativistic";
    }
    for given_a in &a[8..] {
        let tag = format!("{head} | {given_a} |");
        if std::fs::read_to_string(&a[7]).is_ok_and(|t| t.contains(&tag)) {
            continue;
        }
        let edge = given_a.parse::<f64>().unwrap() * ANGSTROM;
        let (unit, places): ([f64; 3], Vec<[f64; 3]>) = match kind {
            "cube" => ([edge; 3], vec![[0.0; 3], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]]),
            "post" => ([edge / 2f64.sqrt(), edge / 2f64.sqrt(), edge], vec![[0.0; 3], [0.5; 3]]),
            _ => panic!("cube or post"),
        };
        let mut positions = Vec::new();
        for (i, j, k) in (0..times[0]).flat_map(|i| (0..times[1]).flat_map(move |j| (0..times[2]).map(move |k| (i, j, k)))) {
            positions.extend(places.iter().map(|x| [(x[0] + i as f64) * unit[0], (x[1] + j as f64) * unit[1], (x[2] + k as f64) * unit[2]]));
        }
        let n = positions.len();
        positions[0][0] += shift.unwrap_or(0.0);
        let clock = std::time::Instant::now();
        let mut p = Molecule { z: vec![z; n], positions, charge: 0, unpaired: 0 }.problem_of(Functional::Pbe, None, None, common::relativistic());
        p.without_primitives_below(cut);
        (p.radial, p.theta) = (grid[0], grid[1]);
        if let Some(x) = size {
            p.sizes = vec![x; n];
        }
        let settings = Settings {
            inverse: Inverse::WithoutRedundant(given("LEAST").unwrap_or(1e-8)),
            grid_coulomb: Some(PoissonSpec { radial: grid[0], theta: grid[1], lmax: grid[2], matrix_radial: grid[0], ..PoissonSpec::default() }),
            coarse: if std::env::var_os("FULL").is_some() { Coarse::Never } else { Coarse::Derived },
            periodic: Some(Periodic::new(Cell::of([0, 1, 2].map(|k| unit[k] * times[k] as f64)), 1.5)),
            turns: turns.clone(),
            waves: waves.clone(),
            smearing: width,
            ..Settings::default()
        };
        let (s, rep, g) = if forces {
            let (s, r, g) = solve_with_gradient(&p, 20, 1e-7, &settings);
            (s, r, Some(g))
        } else {
            let (s, r) = solve(&p, 20, 1e-7, &settings);
            (s, r, None)
        };
        let m = rep.smeared.as_ref().expect("smeared");
        let force = g.map_or(String::new(), |g| format!(" force {:.7} sum {:.1e}", g[0][0], g.iter().map(|x| x[0]).sum::<f64>()));
        // Resident memory at its highest, from the system.
        let peak = std::fs::read_to_string("/proc/self/status").ok().and_then(|t| t.lines().find(|l| l.starts_with("VmHWM")).and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok())).unwrap_or(0.0) / 1048576.0;
        let line = format!(
            "{tag} free {:.8} cold {:.8} heat {:.6} fermi {:.5} settled {} full {} coarse {} left {:.1e} functions {} kept {} least {:.1e}{force}, {:.0} s {peak:.1} GB",
            s.energy / n as f64, m.cold / n as f64, m.heat / n as f64, m.fermi, s.converged, s.iterations, rep.coarse_steps, m.left, s.density_alpha.n, s.kept, s.smallest_overlap, clock.elapsed().as_secs_f64()
        );
        println!("{line}");
        writeln!(std::fs::OpenOptions::new().create(true).append(true).open(&a[7]).unwrap(), "{line}").unwrap();
    }
}
