//! Is the grid Coulomb a symmetric operator? `J(D1).D2` against `J(D2).D1`, with D1 the
//! first water's functions and D2 the last water's (diagonal densities), for N waters.
//! A Coulomb operator is symmetric exactly; the grid one samples the density on the Poisson
//! grid and integrates the potential on the exchange-correlation grid, so it need not be.
//!
//! ```sh
//! cargo run --profile fast --example grid_symmetry -- SNAPSHOT N RADIAL
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::grid::molecular_pruned;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::poisson::{GridCoulomb, PoissonSpec};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::Repulsion;
use phys::pairs::Snapshot;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (snapshot, size, radial) = (&args[0], args[1].parse::<usize>().unwrap(), args[2].parse::<usize>().unwrap());
    let snap = Snapshot::load(snapshot, 3);
    let mols = snap.cluster(0, size);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let n = p.basis.size;
    let per = n / size;
    let diag = |lo: usize, hi: usize| {
        let mut d = Matrix::zeros(n);
        for i in lo..hi {
            d.a[i * n + i] = 1.0;
        }
        d
    };
    let (d1, d2) = (diag(0, per), diag(n - per, n));
    let (theta, lmax) = if radial >= 200 { (24, 20) } else if radial >= 150 { (20, 16) } else { (16, 12) };
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let egrid = molecular_pruned(&atoms, p.radial, p.theta, p.prune);
    let g = GridCoulomb::new(&p.basis, &atoms, egrid, PoissonSpec { radial, theta, lmax, matrix_radial: 100, skip: 0.0, ..PoissonSpec::default() });
    let (j1, _) = g.build(&p.basis, &d1);
    let (j2, _) = g.build(&p.basis, &d2);
    let (a, b) = (j1.dot(&d2), j2.dot(&d1));
    let (s11, s22) = (j1.dot(&d1), j2.dot(&d2));
    print!("{size} waters, grid {radial}: J(D1).D2 {a:.10}  J(D2).D1 {b:.10}  asymmetry {:.2e}  self {s11:.6} {s22:.6}", (a - b).abs() / a.abs());
    if size <= 1 {
        let r = Repulsion::new(&p.basis);
        let e = r.coulomb(&d1).dot(&d2);
        print!("  exact {e:.10}");
    }
    println!();
}
