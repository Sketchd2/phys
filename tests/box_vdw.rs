//! The non-local correlation in a periodic box (`electrons::linear::box_vdw`),
//! checked against the cluster's sum and against itself.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::grid::{molecular_pruned_with, stratmann_share};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_vdw::{nonlocal_in_box, BoxNonlocalGrid};
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, overlap_kinetic, Cell};
use phys::electrons::scf::Batches;
use phys::electrons::vdw::{density_and_gradient_on, kernel_table, nonlocal, NonlocalSpec, FLOOR, Z_AB_DF1};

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

/// `0.11` on the diagonal, `0.01` off it, ten electrons against `s`.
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

fn spec() -> NonlocalSpec {
    NonlocalSpec::in_the_field(Z_AB_DF1)
}

fn energy_at(basis: &Basis, atoms: &[([f64; 3], f64)], cell: Cell, d: &Matrix, cutoff: f64) -> f64 {
    let s = spec();
    let g = grid(&cell, atoms, s.radial, s.theta, false);
    let (lo, hi) = extent(&g);
    let bb = box_basis(basis, &cell, lo, hi);
    let dens = density_and_gradient_on(&bb.basis, &box_batches(&bb, &g), d, g.points.len());
    nonlocal_in_box(&cell, &g, &dens, s.z_ab, s.floor, kernel_table(), cutoff, false).nl.energy
}

/// In a box no image reaches, the box's sum is the cluster's on the same
/// (Stratmann) grid, to rounding (the box adds its points in their order in space,
/// the cluster in the grid's): no image is within the cutoff, and the tail is
/// `1 / Omega` small.
#[test]
fn a_box_too_large_for_any_image_has_the_clusters_nonlocal_energy() {
    let (basis, atoms) = water([50.0, 50.0, 50.0]);
    let cell = Cell::cubic(1e5);
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let s = spec();
    let g = molecular_pruned_with(&atoms, s.radial, s.theta, false, &stratmann_share);
    let dens = density_and_gradient_on(&basis, &Batches::new(&basis, &g), &d, g.points.len());
    let cluster = nonlocal(&g, &dens, s.z_ab, FLOOR, kernel_table()).energy;
    let boxed = energy_at(&basis, &atoms, cell, &d, 60.0);
    println!("  cluster {cluster:.15}, box {boxed:.15}");
    assert!((cluster - boxed).abs() < 1e-13 * cluster, "{:.1e}", cluster - boxed);
}

/// In a 9 bohr box the energy converges as the cutoff grows: the pairs past
/// it are carried by the kernel's asymptote spread over the cell. Measured
/// 0.0743826018, 0.0743822458, 0.0743822613 at 20, 30, 40.
#[test]
fn the_box_nonlocal_energy_converges_with_its_cutoff() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let e: Vec<f64> = [20.0, 30.0, 40.0].iter().map(|c| energy_at(&basis, &atoms, cell, &d, *c)).collect();
    println!("  20: {:.12}, 30: {:.12}, 40: {:.12}", e[0], e[1], e[2]);
    assert!((e[1] - e[2]).abs() < 1e-7 && (e[0] - e[2]).abs() < 1e-6, "{:.2e} {:.2e}", e[1] - e[2], e[0] - e[2]);
}

/// The box's non-local matrix is the derivative of its energy along a
/// change of the density matrix.
#[test]
fn the_box_nonlocal_matrix_is_the_derivative_of_its_energy() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let n = basis.size;
    let mut delta = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            delta.a[i * n + j] = 0.002 * ((((i + j) * 7 + i * j) % 5) as f64 - 2.0);
        }
    }
    for s in [spec(), NonlocalSpec { theta: 6, ..NonlocalSpec::smooth(Z_AB_DF1) }] {
    let g = BoxNonlocalGrid::new(&basis, &cell, &atoms, &s);
    let (_, v) = g.energy_and_matrix(&cell, &s, &d);
    let eps = 1e-4;
    let at = |x: f64| {
        let mut m = d.clone();
        for (a, b) in m.a.iter_mut().zip(&delta.a) {
            *a += x * b;
        }
        g.energy_and_matrix(&cell, &s, &m).0
    };
    let fd = (at(eps) - at(-eps)) / (2.0 * eps);
    println!("  tr(V delta) {:.12}, differences {fd:.12}", v.dot(&delta));
    assert!((v.dot(&delta) - fd).abs() < 1e-8, "{:.2e}", v.dot(&delta) - fd);
    }
}

/// The box's non-local gradient is the derivative of its energy: each atom
/// moved with its functions, the grid rebuilt, at a fixed density.
#[test]
fn the_box_nonlocal_gradient_is_its_derivative() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let owner: Vec<usize> = basis.shells.iter().map(|sh| atoms.iter().position(|a| a.0 == sh.centre).expect("on an atom")).collect();
    let d = density(&overlap_kinetic(&basis, &cell).0);
    for s in [spec(), NonlocalSpec { theta: 6, ..NonlocalSpec::smooth(Z_AB_DF1) }] {
    let positions: Vec<[f64; 3]> = atoms.iter().map(|a| a.0).collect();
    let g = BoxNonlocalGrid::new(&basis, &cell, &atoms, &s).gradient(&basis, &cell, &positions, &owner, &s, &d);
    let h = 1e-4;
    let mut worst = 0.0f64;
    for a in 0..3 {
        for k in 0..3 {
            let shifted = |x: f64| {
                let mut b = basis.clone();
                for (sh, o) in b.shells.iter_mut().zip(&owner) {
                    if *o == a {
                        sh.centre[k] += x;
                    }
                }
                let mut at = atoms.clone();
                at[a].0[k] += x;
                BoxNonlocalGrid::new(&b, &cell, &at, &s).energy_and_matrix(&cell, &s, &d).0
            };
            let fd = (shifted(h) - shifted(-h)) / (2.0 * h);
            println!("  atom {a} axis {k}: analytic {:.10}, differences {fd:.10}", g[a][k]);
            worst = worst.max((fd - g[a][k]).abs());
        }
    }
    let net: f64 = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("  worst {worst:.2e}, net {net:.2e}");
    assert!(worst < 1e-7, "{worst:.2e}");
    }
}

/// Moving an atom and its functions by a lattice vector changes nothing.
#[test]
fn a_lattice_vector_changes_nothing_in_the_nonlocal_energy() {
    let edge = 9.0;
    let cell = Cell::cubic(edge);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let mut moved = basis.clone();
    for sh in moved.shells.iter_mut() {
        if sh.centre == atoms[1].0 {
            sh.centre[0] += edge;
            sh.centre[2] -= edge;
        }
    }
    let mut moved_atoms = atoms.clone();
    moved_atoms[1].0[0] += edge;
    moved_atoms[1].0[2] -= edge;
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let a = energy_at(&basis, &atoms, cell, &d, 30.0);
    let b = energy_at(&moved, &moved_atoms, cell, &d, 30.0);
    println!("  {a:.15} against {b:.15}");
    assert!((a - b).abs() < 1e-12, "{:.2e}", a - b);
}
