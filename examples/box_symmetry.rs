//! Probe: is the box's Coulomb matrix the derivative of its energy? Along a
//! density perturbation `delta`, `(E(D + e delta) - E(D - e delta)) / 2e`
//! against `tr(J(D) delta)`, in a 9 bohr box and for the cluster.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::grid::molecular_pruned;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{BoxCoulomb, BoxSpec};
use phys::electrons::linear::periodic::{grid, overlap_kinetic, Cell};
use phys::electrons::linear::poisson::{GridCoulomb, PoissonSpec};

fn main() {
    let c = [4.5, 4.5, 4.0];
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
    let basis = Basis::new(sh);
    let atoms = vec![(o, 1.0), (h1, 0.6), (h2, 0.6)];
    let cell = Cell::cubic(9.0);
    let n = basis.size;
    let sb = overlap_kinetic(&basis, &cell).0;
    let mut d = Matrix::zeros(n);
    let mut delta = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            d.a[i * n + j] = if i == j { 0.11 } else { 0.01 };
            delta.a[i * n + j] = 0.01 * (((i * 7 + j * 7 + i * j) % 5) as f64 - 2.0);
        }
    }
    let cnt = d.dot(&sb);
    for x in d.a.iter_mut() {
        *x *= 10.0 / cnt;
    }
    let ps = PoissonSpec { radial: 100, theta: 12, lmax: 6, matrix_radial: 70, skip: 0.0, ..PoissonSpec::default() };
    let eps = 1e-4;
    let shift = |s: f64| {
        let mut m = d.clone();
        for (x, y) in m.a.iter_mut().zip(&delta.a) {
            *x += s * y;
        }
        m
    };
    let bc = BoxCoulomb::new(&basis, cell, &atoms, &[8.0, 1.0, 1.0], grid(&cell, &atoms, 70, 12, true), BoxSpec::new(ps, 1.5));
    let (j, _) = bc.build(&d);
    let fd = (bc.build(&shift(eps)).1 - bc.build(&shift(-eps)).1) / (2.0 * eps);
    println!("box:     tr(J delta) {:.10}, dE {fd:.10}, off {:.2e}", j.dot(&delta), j.dot(&delta) - fd);
    let gc = GridCoulomb::new(&basis, &atoms, molecular_pruned(&atoms, 70, 12, true), ps);
    let (j, _) = gc.build(&basis, &d);
    let fd = (gc.build(&basis, &shift(eps)).1 - gc.build(&basis, &shift(-eps)).1) / (2.0 * eps);
    println!("cluster: tr(J delta) {:.10}, dE {fd:.10}, off {:.2e}", j.dot(&delta), j.dot(&delta) - fd);
}
