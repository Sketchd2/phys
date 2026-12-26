//! Probe of the box's non-local correlation (`linear::box_vdw`): a water in a
//! box no image reaches against the cluster's sum on the same grid, and the
//! energy in a 9 bohr box as the cutoff grows.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::grid::{molecular_pruned_with, stratmann_share};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_vdw::nonlocal_in_box;
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, overlap_kinetic, Cell};
use phys::electrons::scf::Batches;
use phys::electrons::vdw::{density_and_gradient_on, kernel_table, nonlocal, Z_AB_DF1, FLOOR};

fn water(c: [f64; 3]) -> (Basis, Vec<([f64; 3], f64)>) {
    let at = |p: [f64; 3]| [p[0] + c[0], p[1] + c[1], p[2] + c[2]];
    let (o, h1, h2) = (at([0.0, 0.0, 0.0]), at([0.0, 1.43, 1.1]), at([0.0, -1.43, 1.1]));
    let mut sh = Vec::new();
    for k in 0..6 {
        sh.push(Shell::primitive(o, 0, 0.3 * 3f64.powi(k)));
    }
    for k in 0..3 {
        sh.push(Shell::primitive(o, 1, 0.4 * 3f64.powi(k)));
    }
    sh.push(Shell::primitive(o, 2, 0.8));
    for x in [h1, h2] {
        for k in 0..3 {
            sh.push(Shell::primitive(x, 0, 0.3 * 3f64.powi(k)));
        }
        sh.push(Shell::primitive(x, 1, 0.7));
    }
    (Basis::new(sh), vec![(o, 1.0), (h1, 0.6), (h2, 0.6)])
}

fn density(s: &Matrix) -> Matrix {
    let n = s.n;
    let mut d = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            d.a[i * n + j] = if i == j { 0.11 } else { 0.01 };
        }
    }
    let c = d.dot(s);
    for x in d.a.iter_mut() {
        *x *= 10.0 / c;
    }
    d
}

fn box_energy(basis: &Basis, atoms: &[([f64; 3], f64)], cell: Cell, d: &Matrix, cutoff: f64) -> (f64, usize) {
    let g = grid(&cell, atoms, 20, 6, false);
    let (lo, hi) = extent(&g);
    let bb = box_basis(basis, &cell, lo, hi);
    let dens = density_and_gradient_on(&bb.basis, &box_batches(&bb, &g), d, g.points.len());
    let nl = nonlocal_in_box(&cell, &g, &dens, Z_AB_DF1, FLOOR, kernel_table(), cutoff, None, false);
    (nl.nl.energy, g.points.len())
}

fn main() {
    let table = kernel_table();
    // A box no image reaches against the cluster on the same grid.
    let c = [50.0, 50.0, 50.0];
    let (basis, atoms) = water(c);
    let d = density(&overlap_kinetic(&basis, &Cell::cubic(1e5)).0);
    let g = molecular_pruned_with(&atoms, 20, 6, false, &stratmann_share);
    let dens = density_and_gradient_on(&basis, &Batches::new(&basis, &g), &d, g.points.len());
    let cluster = nonlocal(&g, &dens, Z_AB_DF1, FLOOR, table).energy;
    let qmin = dens.iter().zip(&g.weights).filter(|((n, _), w)| *n > 0.0 && (w.abs() * n) >= FLOOR).map(|((n, gr), _)| phys::electrons::vdw::q0(*n, gr[0] * gr[0] + gr[1] * gr[1] + gr[2] * gr[2], Z_AB_DF1)).fold(f64::INFINITY, f64::min);
    let (huge, np) = box_energy(&basis, &atoms, Cell::cubic(1e5), &d, 60.0);
    println!("cluster {cluster:.12}, box of 1e5 at cutoff 60: {huge:.12} ({:.2e}); {np} points, smallest q kept {qmin:.3}", huge - cluster);
    // A 9 bohr box as the cutoff grows.
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let d = density(&overlap_kinetic(&basis, &cell).0);
    for cutoff in [10.0, 15.0, 20.0, 30.0, 40.0] {
        let clock = std::time::Instant::now();
        let (e, _) = box_energy(&basis, &atoms, cell, &d, cutoff);
        println!("9 bohr box, cutoff {cutoff}: {e:.12}; {:.1} s", clock.elapsed().as_secs_f64());
    }
}
