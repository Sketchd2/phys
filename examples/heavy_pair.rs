//! Two atoms at listed distances: energy, and the force against the energy's slope.
//!
//! ```sh
//! cargo run --profile fast --example heavy_pair -- Z1 Z2 TOLERANCE fit|grid RADIAL ANGULAR LMAX CUT OUT DISTANCE...
//! ```
//! Distances in angstrom; `atoms` among them for the two atoms alone, in the same functions of
//! their own. Each result is a line added to `OUT` as it is done, and one already there is skipped.
//! `RELATIVISTIC=1` for relativity in the basis and the electrons; `UNPAIRED=n` for the pair's spin, `SIZE=x` as in `heavy_atom`.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::functional::Functional;
use phys::electrons::gradient::gradient;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{self, Coarse, Inverse, Settings};
use phys::electrons::molecule::{use_basis, Molecule};
use phys::electrons::scf;
use std::io::Write;

const ANGSTROM: f64 = 1.0 / 0.529177210903;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let n = |k: usize| a[k].parse::<usize>().unwrap();
    let (z1, z2, tol, radial, theta, lmax, cut) = (n(0) as u32, n(1) as u32, a[2].parse::<f64>().unwrap(), n(4), n(5), n(6), a[7].parse::<f64>().unwrap());
    let given = std::env::var("UNPAIRED").ok().map(|u| u.parse::<u32>().unwrap());
    for z in [z1, z2] {
        use_basis(common::basis_of(z, tol), Functional::Pbe);
    }
    let size = std::env::var("SIZE").ok().map(|x| x.parse::<f64>().unwrap());
    let solve = |z: Vec<u32>, positions: Vec<[f64; 3]>, unpaired: u32| {
        let atoms = z.len();
        let mut p = Molecule { z, positions, charge: 0, unpaired }.problem_of(Functional::Pbe, None, None, common::relativistic());
        p.without_primitives_below(cut);
        (p.radial, p.theta) = (radial, theta);
        if let Some(x) = size {
            p.sizes = vec![x; atoms];
        }
        if a[3] == "fit" {
            let s = scf::solve(&p, 80, 1e-9);
            let g = gradient(&p, &s);
            (s, g)
        } else {
            let spec = PoissonSpec { radial, theta, lmax, matrix_radial: radial, ..PoissonSpec::default() };
            let (s, _, g) = linear::solve_with_gradient(&p, 80, 1e-9, &Settings { grid_coulomb: Some(spec), coarse: Coarse::Never, inverse: Inverse::WithoutRedundant(1e-8), ..Settings::default() });
            (s, g)
        }
    };
    let head = format!("{z1} {z2} {tol:e} {} {radial} {theta} {lmax} {cut} size {size:?} unpaired {given:?}", a[3]);
    let head = if common::relativistic() { format!("{head} relativistic") } else { head };
    for d in &a[9..] {
        let tag = format!("{head} | {d} |");
        if std::fs::read_to_string(&a[8]).is_ok_and(|t| t.contains(&tag)) {
            continue;
        }
        let clock = std::time::Instant::now();
        let said = if d == "atoms" {
            let one = |z: u32| solve(vec![z], vec![[0.0; 3]], common::basis_of(z, tol).unpaired).0;
            let (x, y) = (one(z1), one(z2));
            format!("energy {:.9} force 0 settled {} functions {}", x.energy + y.energy, x.converged && y.converged, x.density_alpha.n + y.density_alpha.n)
        } else {
            let r = d.parse::<f64>().unwrap() * ANGSTROM;
            let (s, g) = solve(vec![z1, z2], vec![[0.0; 3], [0.0, 0.0, r]], given.unwrap_or((z1 + z2) % 2));
            // The slope of the energy in the distance; the two halves' lack of balance shows the grid's.
            format!("energy {:.9} force {:.7} {:.7} settled {} in {} functions {} kept {}", s.energy, g[1][2], -g[0][2], s.converged, s.iterations, s.density_alpha.n, s.kept)
        };
        let line = format!("{tag} {said}, {:.0} s", clock.elapsed().as_secs_f64());
        println!("{line}");
        writeln!(std::fs::OpenOptions::new().create(true).append(true).open(&a[8]).unwrap(), "{line}").unwrap();
    }
}
