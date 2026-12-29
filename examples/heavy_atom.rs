//! One heavy atom in three dimensions against the same atom solved radially, in the same
//! contracted functions: what the grids, the Coulomb expansion and the functions each cost.
//!
//! ```sh
//! cargo run --profile fast --example heavy_atom -- Z TOLERANCE fit|grid RADIAL ANGULAR LMAX CUT [POISSON-RADIAL]
//! ```
//! `fit` is `scf::solve` with its fitted Coulomb, `grid` the linear solver with the Poisson one.
//! `SPHERICAL=1` leaves the polarisation functions out. `UNPAIRED=n` for another spin.
//! The three-dimensional basis is Cartesian, so its d shells bring an s function each and its f
//! shells a p: it can only lie at or below the radial answer, and by no more than the radial
//! answer lies above the primitives'.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::atom::solve_functions;
use phys::electrons::functional::Functional;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{self, Coarse, Inverse, Settings};
use phys::electrons::molecule::{use_basis, Molecule};
use phys::electrons::scf;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let n = |k: usize| a[k].parse::<usize>().unwrap();
    let (z, tol, radial, theta, lmax, cut) = (n(0) as u32, a[1].parse::<f64>().unwrap(), n(3), n(4), n(5), a[6].parse::<f64>().unwrap());
    let poisson = a.get(7).map_or(radial, |x| x.parse().unwrap());
    let mut b = common::basis_of(z, tol);
    if std::env::var_os("SPHERICAL").is_some() {
        b.polarisation.clear();
        let k = b.occupation.iter().filter(|o| o.0 > 0.0).count();
        (b.contracted.truncate(k), b.occupation.truncate(k));
    }
    let unpaired = std::env::var("UNPAIRED").map_or(b.unpaired, |u| u.parse().unwrap());
    let zf = z as f64;
    let (na, nb) = ((zf + unpaired as f64) / 2.0, (zf - unpaired as f64) / 2.0);
    // The same functions, radially.
    let top = b.shells.iter().map(|s| s.0).max().unwrap();
    let mut funcs = vec![Vec::new(); top + 1];
    for (l, t) in &b.contracted {
        let t: Vec<(f64, f64)> = t.iter().filter(|x| x.0 >= cut).cloned().collect();
        funcs[*l].push(t);
    }
    for (l, e) in b.free.iter().chain(&b.polarisation) {
        funcs[*l].extend(e.iter().filter(|e| **e >= cut).map(|e| vec![(*e, 1.0)]));
    }
    let r = solve_functions(zf, na, nb, &funcs, Functional::Pbe, 500, 1e-10);
    use_basis(b.clone(), Functional::Pbe);
    let m = Molecule { z: vec![z], positions: vec![[0.0; 3]], charge: 0, unpaired };
    let mut p = m.problem_with(Functional::Pbe, None);
    p.without_primitives_below(cut);
    (p.radial, p.theta) = (radial, theta);
    // SIZE=x for another scale of the radial points, bohr, than the covalent radius.
    if let Ok(x) = std::env::var("SIZE") {
        p.sizes = vec![x.parse().unwrap()];
    }
    let clock = std::time::Instant::now();
    let s = if a[2] == "fit" {
        scf::solve(&p, 60, 1e-9)
    } else {
        let spec = PoissonSpec { radial: poisson, theta, lmax, matrix_radial: radial, ..PoissonSpec::default() };
        linear::solve(&p, 60, 1e-9, &Settings { grid_coulomb: Some(spec), coarse: Coarse::Never, inverse: Inverse::WithoutRedundant(1e-8), ..Settings::default() }).0
    };
    println!(
        "Z {z} {} radial {radial}/{poisson} angular {theta} lmax {lmax} cut {cut}: {} functions, kept {}, overlap {:.1e}; 3D {:.6} radial atom {:.6} ({}) primitives {:.6}; 3D less radial {:+.2e}; settled {} in {}, {:.1} s",
        a[2], p.basis.size, s.kept, s.smallest_overlap, s.energy, r.energy, r.converged, b.energy, s.energy - r.energy, s.converged, s.iterations, clock.elapsed().as_secs_f64()
    );
    if !s.converged || std::env::var_os("SAY").is_some() {
        for h in &s.history { println!("    {:.6} {:.1e}", h.0, h.1); }
        println!("    alpha {:?}\n    beta {:?}", s.levels_alpha.iter().take(na as usize + 4).collect::<Vec<_>>(), s.levels_beta.iter().take(nb as usize + 4).collect::<Vec<_>>());
    }
}
