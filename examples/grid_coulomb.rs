//! The grid (multicentre Poisson) Coulomb against the exact four-index Coulomb
//! and the full fit, for one density, at several Poisson grids.
//!
//! ```sh
//! cargo run --profile fast --example grid_coulomb -- SNAPSHOT SIZE
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::grid::molecular_pruned;
use phys::electrons::linear::poisson::{GridCoulomb, PoissonSpec};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::{solve, Fitted, Repulsion};
use phys::pairs::Snapshot;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let size: usize = args[1].parse().unwrap();
    let snap = Snapshot::load(&args[0], 3);
    let mols = snap.cluster(0, size);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let s = solve(&p, 200, 1e-8);
    let n = p.basis.size;
    let mut d = s.density_alpha.clone();
    for k in 0..n * n {
        d.a[k] += s.density_beta.a[k];
    }
    let worst = |a: &phys::electrons::linalg::Matrix, b: &phys::electrons::linalg::Matrix| a.a.iter().zip(&b.a).fold(0.0f64, |w, (x, y)| w.max((x - y).abs()));
    let t = Instant::now();
    let exact = if size <= 1 { Some(Repulsion::new(&p.basis).coulomb(&d)) } else { None };
    let te = t.elapsed().as_secs_f64();
    let (ov, _, _) = phys::electrons::integrals::one_electron(&p.basis, &p.nuclei);
    let (jf, ef) = Fitted::new(&p.basis, p.auxiliary.as_ref().unwrap(), &ov).coulomb_and_energy(&d);
    let reference = exact.clone().unwrap_or_else(|| jf.clone());
    let eref = 0.5 * reference.dot(&d);
    println!("{size} waters, {n} functions; reference: {} (E_J {eref:.10}{})", if exact.is_some() { "exact four-index" } else { "full fit" }, if exact.is_some() { format!(", {te:.0} s") } else { String::new() });
    if exact.is_some() {
        println!("  full fit: E_J {ef:.10} ({:+.2e}), largest J difference {:.2e}", ef - eref, worst(&jf, &reference));
    }
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let egrid = molecular_pruned(&atoms, p.radial, p.theta, p.prune);
    for (radial, theta, lmax) in [(70, 12, 8), (100, 16, 12), (150, 20, 16), (200, 24, 20)] {
        let t = Instant::now();
        let g = GridCoulomb::new(&p.basis, &atoms, egrid.clone(), PoissonSpec { radial, theta, lmax, matrix_radial: 100, skip: 0.0, ..PoissonSpec::default() });
        let tb = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let (jg, eg) = g.build(&p.basis, &d);
        println!("  grid radial {radial} theta {theta} lmax {lmax}: E_J {eg:.10} ({:+.2e}), largest J difference {:.2e}; {} Poisson points, setup {tb:.1} s, build {:.1} s", eg - eref, worst(&jg, &reference), g.points().0, t.elapsed().as_secs_f64());
    }
}
