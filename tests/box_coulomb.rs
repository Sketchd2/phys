//! The periodic box's electrostatics (`electrons::linear::box_coulomb`),
//! checked against the cluster they must reduce to and against themselves.
//!
//! Most take minutes, so they are `#[ignore]` by the owner's decision of
//! 2026-12-13, like `tests/linear_slow.rs`: `cargo test --test box_coulomb --
//! --ignored` runs them, about an hour in all. The two that take seconds stay.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::grid::{molecular_pruned, molecular_pruned_with, stratmann_share};
use phys::electrons::integrals::{dipole, one_electron};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{screened_attraction, BoxCoulomb, BoxSpec};
use phys::electrons::linear::periodic::{grid, overlap_kinetic, Cell};
use phys::electrons::linear::poisson::{potential_matrix, GridCoulomb, PoissonSpec};
use phys::electrons::scf::Batches;

/// A water in a small even-tempered basis (exponents from 0.3), centred on
/// `shift`, with its atoms and their grid scales.
fn water(shift: [f64; 3]) -> (Basis, Vec<([f64; 3], f64)>) {
    let at = |p: [f64; 3]| [p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]];
    let (o, h1, h2) = (at([0.0, 0.0, 0.0]), at([0.0, 1.43, 1.1]), at([0.0, -1.43, 1.1]));
    let mut sh = Vec::new();
    for k in 0..6 {
        sh.push(Shell::primitive(o, 0, 0.3 * 3f64.powi(k)));
    }
    for k in 0..3 {
        sh.push(Shell::primitive(o, 1, 0.4 * 3f64.powi(k)));
    }
    sh.push(Shell::primitive(o, 2, 0.8));
    for c in [h1, h2] {
        for k in 0..3 {
            sh.push(Shell::primitive(c, 0, 0.3 * 3f64.powi(k)));
        }
        sh.push(Shell::primitive(c, 1, 0.7));
    }
    (Basis::new(sh), vec![(o, 1.0), (h1, 0.6), (h2, 0.6)])
}

/// [`water`] with one contracted shell besides, an s on the oxygen of
/// exponents 0.4, 1.5 and 6.0: what the hybrid's split must keep as one
/// function across its tight and diffuse parts.
fn water_contracted(shift: [f64; 3]) -> (Basis, Vec<([f64; 3], f64)>) {
    let (basis, atoms) = water(shift);
    let mut shells = basis.shells.clone();
    shells.push(Shell::contracted(atoms[0].0, 0, vec![0.4, 1.5, 6.0], vec![0.3, 0.5, 0.4]));
    (Basis::new(shells), atoms)
}

const CHARGES: [f64; 3] = [8.0, 1.0, 1.0];

fn nuclei(atoms: &[([f64; 3], f64)]) -> Vec<(f64, [f64; 3])> {
    CHARGES.iter().zip(atoms).map(|(z, a)| (*z, a.0)).collect()
}

/// `0.11` on the diagonal and `0.01` off it, scaled so that `tr(D S) = 10`
/// with `s` the overlap it will be used with: the cell must be neutral.
fn density(s: &Matrix) -> Matrix {
    let n = s.n;
    let mut d = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            d.a[i * n + j] = if i == j { 0.11 } else { 0.01 };
        }
    }
    let count = d.dot(s);
    for x in d.a.iter_mut() {
        *x *= 10.0 / count;
    }
    d
}

/// The box's electrostatic energy for `d`: attraction, Coulomb, repulsion.
fn box_energy(basis: &Basis, atoms: &[([f64; 3], f64)], cell: Cell, d: &Matrix, spec: BoxSpec, matrix_radial: usize) -> f64 {
    let egrid = grid(&cell, atoms, matrix_radial, 16, true);
    let bc = BoxCoulomb::new(basis, cell, atoms, &CHARGES, egrid, spec);
    let v = bc.nuclear(basis);
    let (_, ej) = bc.build(d);
    let total = v.dot(d) + ej + bc.nuclear_repulsion();
    println!("  points {:?}: attraction {:.10}, Coulomb {ej:.10}, repulsion {:.10}, total {total:.10}", bc.points(), v.dot(d), bc.nuclear_repulsion());
    total
}

/// The screened attraction is the attraction when the screen's range is
/// infinite, and otherwise the attraction to `Z erfc(omega r) / r` that a fine
/// grid integrates (to its own accuracy near the nuclei, measured 2.3e-6 on
/// elements near 100 whatever `omega`).
#[test]
fn the_screened_attraction_is_the_attraction_to_a_point_less_a_gaussian() {
    let (basis, atoms) = water([0.0; 3]);
    let nuc = nuclei(&atoms);
    let (_, _, v) = one_electron(&basis, &nuc);
    // erf(omega r) / r is 2 omega / sqrt(pi) near omega = 0, so the screen
    // removes Z 2 omega / sqrt(pi) S: 1.1e-8 at omega 1e-9, measured.
    let far = screened_attraction(&basis, &nuc, 1e-15);
    let worst = v.a.iter().zip(&far.a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    println!("  omega 1e-15 against the attraction: {worst:.2e}");
    assert!(worst < 1e-10);
    let g = molecular_pruned(&atoms, 200, 30, false);
    let b = Batches::new(&basis, &g);
    for omega in [0.3, 1.0] {
        let sv = screened_attraction(&basis, &nuc, omega);
        let pot: Vec<f64> = g.points.iter().map(|p| {
            -nuc.iter().map(|(z, x)| {
                let r = ((p[0] - x[0]).powi(2) + (p[1] - x[1]).powi(2) + (p[2] - x[2]).powi(2)).sqrt();
                z * (1.0 - phys::induction::erf(omega * r)) / r
            }).sum::<f64>()
        }).collect();
        let vg = potential_matrix(&basis, &b, &pot);
        let worst = sv.a.iter().zip(&vg.a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        println!("  omega {omega} against a grid: {worst:.2e}");
        assert!(worst < 1e-5);
    }
}

/// A water in a box much larger than itself has the isolated water's
/// electrostatic energy less the tin-foil energy of a cubic lattice of its
/// dipole, `-2 pi mu^2 / (3 L^3)`, which is the box's only long-range
/// difference from the cluster. Against the cluster's grid Coulomb on the same
/// partition and Poisson grid, measured at 200 radial points: what is left is
/// `8e-7 + 150 / L^5` (7.0e-6, 2.3e-6 and 1.3e-6 at 30, 40 and 50 bohr), the
/// next lattice term and a quadrature floor, against a dipole term of 6.2e-4,
/// 2.6e-4 and 1.3e-4.
#[test]
#[ignore = "slow: a 30 bohr box, about 2 minutes; run with --ignored"]
fn a_water_in_a_large_box_is_the_cluster_less_its_dipole_lattice_energy() {
    let edge = 30.0;
    let c = 0.5 * edge;
    let (basis, atoms) = water([c, c, c]);
    let nuc = nuclei(&atoms);
    let cell = Cell::cubic(edge);
    let (s, _, v) = one_electron(&basis, &nuc);
    let d = density(&s);
    let sb = overlap_kinetic(&basis, &cell).0;
    assert!((d.dot(&sb) - 10.0).abs() < 1e-12, "the box's overlap is the cluster's");
    let spec = PoissonSpec { radial: 200, ..PoissonSpec::default() };
    let eg = molecular_pruned_with(&atoms, spec.matrix_radial, 16, true, &stratmann_share);
    let (_, ej) = GridCoulomb::with_share(&basis, &atoms, eg, spec, &stratmann_share).build(&basis, &d);
    let mut e_nn = 0.0;
    for (i, (zi, pi)) in nuc.iter().enumerate() {
        for (zj, pj) in nuc.iter().take(i) {
            e_nn += zi * zj / ((pi[0] - pj[0]).powi(2) + (pi[1] - pj[1]).powi(2) + (pi[2] - pj[2]).powi(2)).sqrt();
        }
    }
    let cluster = v.dot(&d) + ej + e_nn;
    let dm = dipole(&basis, [c, c, c]);
    let mu2: f64 = (0..3).map(|k| (nuc.iter().map(|(z, x)| z * (x[k] - c)).sum::<f64>() - dm[k].dot(&d)).powi(2)).sum();
    let lattice = -2.0 * std::f64::consts::PI * mu2 / (3.0 * edge.powi(3));
    let total = box_energy(&basis, &atoms, cell, &d, BoxSpec::new(spec, 1.5), spec.matrix_radial);
    let left = total - cluster - lattice;
    println!("  cluster {cluster:.10}; box - cluster {:.3e}, dipole lattice {lattice:.3e}, left {left:.3e}", total - cluster);
    assert!(left.abs() < 1.5e-5, "{left:.3e}");
}

/// In a box small enough that every function and every atom's charge reaches
/// its images (9 bohr), the total does not depend on how the charge is split
/// between the real-space and reciprocal sums. A constant left out of either
/// short sum, or a reciprocal term of the wrong phase, moves with the width.
#[test]
#[ignore = "slow: two box builds at 200 radial points, about 4 minutes; run with --ignored"]
fn the_box_electrostatics_do_not_depend_on_the_split() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let sb = overlap_kinetic(&basis, &cell).0;
    let d = density(&sb);
    let spec = PoissonSpec { radial: 200, ..PoissonSpec::default() };
    let a = box_energy(&basis, &atoms, cell, &d, BoxSpec::new(spec, 1.0), 100);
    let b = box_energy(&basis, &atoms, cell, &d, BoxSpec::new(spec, 1.5), 100);
    println!("  width 1.0 against 1.5: {:.3e}", a - b);
    assert!((a - b).abs() < 3e-6, "{:.3e}", a - b);
}

/// Moving an atom and its functions by a lattice vector changes nothing.
#[test]
#[ignore = "slow: two box builds, about 3 minutes; run with --ignored"]
fn a_lattice_vector_changes_nothing_in_the_electrostatics() {
    let edge = 9.0;
    let cell = Cell::cubic(edge);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let mut moved = basis.clone();
    for sh in moved.shells.iter_mut() {
        if sh.centre[1] > 5.0 {
            sh.centre[0] += edge;
            sh.centre[2] -= edge;
        }
    }
    let mut moved_atoms = atoms.clone();
    moved_atoms[1].0[0] += edge;
    moved_atoms[1].0[2] -= edge;
    let sb = overlap_kinetic(&basis, &cell).0;
    let d = density(&sb);
    let spec = PoissonSpec::default();
    let a = box_energy(&basis, &atoms, cell, &d, BoxSpec::new(spec, 1.5), 100);
    let b = box_energy(&moved, &moved_atoms, cell, &d, BoxSpec::new(spec, 1.5), 100);
    println!("  moved by a lattice vector: {:.3e}", a - b);
    assert!((a - b).abs() < 1e-9, "{:.3e}", a - b);
}

/// The linear solver in a box (`Settings::periodic`): one water in a 30 and a
/// 40 bohr box, each less the tin-foil energy of its own dipole's lattice,
/// agree. Measured -74.5193094 and -74.5193105 (1.1e-6) against lattice terms
/// of 3.5e-5 and 1.5e-5; the cluster is -74.5193443, of which 3.1e-5 is the
/// partition (Stratmann's grids against Becke's at the cluster's density) and
/// the rest the next lattice term. The nuclear attraction and repulsion of the
/// cluster in place of the box's are each off by order `1/L` and fail this.
#[test]
#[ignore = "slow: two solves in 30 and 40 bohr boxes, about 7 minutes; run with --ignored"]
fn a_water_solved_in_two_large_boxes_agrees_less_its_dipole_lattice_energy() {
    use phys::electrons::functional::Functional;
    use phys::electrons::linear::{solve, Periodic, Settings};
    use phys::electrons::scf::Problem;
    let spec = PoissonSpec { radial: 200, ..PoissonSpec::default() };
    let mut corrected = Vec::new();
    for edge in [30.0, 40.0] {
        let c = 0.5 * edge;
        let (basis, atoms) = water([c, c, c]);
        let p = Problem {
            basis,
            nuclei: nuclei(&atoms),
            sizes: atoms.iter().map(|a| a.1).collect(),
            alpha: 5.0,
            beta: 5.0,
            functional: Functional::Pbe,
            radial: 100,
            theta: 16,
            auxiliary: None,
            prune: true,
            guess: None,
            nonlocal: None,
            relativistic: false,
        };
        let (s, _) = solve(&p, 60, 1e-9, &Settings { grid_coulomb: Some(spec), periodic: Some(Periodic::new(Cell::cubic(edge), 1.5)), ..Settings::default() });
        assert!(s.converged);
        let mut d = s.density_alpha.clone();
        for (x, y) in d.a.iter_mut().zip(&s.density_beta.a) {
            *x += y;
        }
        let dm = dipole(&p.basis, [c, c, c]);
        let mu2: f64 = (0..3).map(|k| (p.nuclei.iter().map(|(z, x)| z * (x[k] - c)).sum::<f64>() - dm[k].dot(&d)).powi(2)).sum();
        let lattice = -2.0 * std::f64::consts::PI * mu2 / (3.0 * edge.powi(3));
        println!("  edge {edge}: {:.10} in {} steps, lattice {lattice:.3e}, less it {:.10}", s.energy, s.iterations, s.energy - lattice);
        corrected.push(s.energy - lattice);
    }
    let gap = corrected[0] - corrected[1];
    println!("  30 against 40: {gap:.3e}");
    assert!(gap.abs() < 5e-6, "{gap:.3e}");
}

/// The one-electron terms (overlap, kinetic and the screened attraction, over
/// images) and the Ewald repulsion differentiate to their analytic gradients
/// in a 9 bohr box, where every function and nucleus reaches its images: each
/// atom moved with its functions by `1e-4` bohr each way, at a fixed density
/// and energy-weighted density.
#[test]
fn the_box_one_electron_and_repulsion_gradients_are_their_derivatives() {
    use phys::electrons::linear::box_coulomb::{one_electron_gradient_in, repulsion_in_box, screened_attraction_box};
    let cell = Cell::cubic(9.0);
    let sigma = 1.5;
    let omega = 1.0 / (2.0f64.sqrt() * sigma);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let owner: Vec<usize> = basis.shells.iter().map(|sh| atoms.iter().position(|a| a.0 == sh.centre).expect("on an atom")).collect();
    let sb = overlap_kinetic(&basis, &cell).0;
    let d = density(&sb);
    let n = basis.size;
    let mut w = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            w.a[i * n + j] = 0.02 + 0.01 * ((i + j) % 3) as f64;
        }
    }
    let energy = |b: &Basis, at: &[[f64; 3]]| {
        let (s, t) = overlap_kinetic(b, &cell);
        let v = screened_attraction_box(b, &cell, at, &CHARGES, omega);
        t.dot(&d) + v.dot(&d) - s.dot(&w) + repulsion_in_box(&cell, at, &CHARGES, sigma).0
    };
    let positions: Vec<[f64; 3]> = atoms.iter().map(|a| a.0).collect();
    let mut g = one_electron_gradient_in(&basis, &cell, &positions, &CHARGES, omega, 0.0, &owner, &d, &w);
    for (x, y) in g.iter_mut().zip(repulsion_in_box(&cell, &positions, &CHARGES, sigma).1) {
        for k in 0..3 {
            x[k] += y[k];
        }
    }
    let h = 1e-4;
    let mut worst = 0.0f64;
    for a in 0..3 {
        for k in 0..3 {
            let shifted = |s: f64| {
                let mut b = basis.clone();
                for (sh, o) in b.shells.iter_mut().zip(&owner) {
                    if *o == a {
                        sh.centre[k] += s;
                    }
                }
                let mut at = positions.clone();
                at[a][k] += s;
                energy(&b, &at)
            };
            let fd = (shifted(h) - shifted(-h)) / (2.0 * h);
            println!("  atom {a} axis {k}: analytic {:.10}, differences {fd:.10}", g[a][k]);
            worst = worst.max((fd - g[a][k]).abs());
        }
    }
    let net: f64 = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("  worst {worst:.2e}, net {net:.2e}");
    assert!(worst < 1e-6 && net < 1e-8, "{worst:.2e} {net:.2e}");
}

/// The exchange-correlation gradient through the densities' factors is the one
/// through the density matrices, with the spins equal and with them different.
#[test]
fn the_exchange_correlation_gradient_through_the_factor_is_the_same() {
    use phys::electrons::functional::Functional;
    use phys::electrons::linalg::DENSITY_CUTOFF;
    use phys::electrons::linear::periodic::xc_gradient;
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let owner: Vec<usize> = basis.shells.iter().map(|sh| atoms.iter().position(|a| a.0 == sh.centre).expect("on an atom")).collect();
    // Three orbitals, made up: few enough for the factor to be taken.
    let n = basis.size;
    let mut a = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            a.a[i * n + j] = (0..3).map(|o| 0.09 * ((i * (o + 2)) as f64).cos() * ((j * (o + 2)) as f64).cos()).sum();
        }
    }
    let mut b = a.clone();
    b.a.iter_mut().for_each(|x| *x *= 0.7);
    for (name, b) in [("equal", &a), ("different", &b)] {
        let of = |cutoff| xc_gradient(&basis, &cell, &atoms, &owner, 24, 8, true, Functional::Pbe, &a, b, cutoff);
        let (whole, thin) = (of(0.0), of(DENSITY_CUTOFF));
        let worst = whole.iter().flatten().zip(thin.iter().flatten()).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        let largest = whole.iter().flatten().map(|x| x.abs()).fold(0.0, f64::max);
        println!("  spins {name}: {worst:.1e} apart, largest {largest:.2}");
        assert!(worst < 1e-8 && worst > 0.0 && largest > 0.01, "{worst:.1e} {largest:.1e}");
    }
}

/// The exchange-correlation energy in a 9 bohr box differentiates to its
/// analytic gradient (`periodic::xc_gradient`): functions and their images
/// moving with their atoms, points with theirs, Stratmann's partition over
/// every image. At a fixed density, the grid rebuilt at each displacement.
#[test]
#[ignore = "slow: nineteen box grids, about 4 minutes; run with --ignored"]
fn the_box_exchange_correlation_gradient_is_its_derivative() {
    use phys::electrons::functional::Functional;
    use phys::electrons::linear::periodic::{box_basis, box_batches, extent, xc_gradient};
    use phys::electrons::linear::xc::exchange_correlation_screened;
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let owner: Vec<usize> = basis.shells.iter().map(|sh| atoms.iter().position(|a| a.0 == sh.centre).expect("on an atom")).collect();
    let sb = overlap_kinetic(&basis, &cell).0;
    let mut half = density(&sb);
    for x in half.a.iter_mut() {
        *x *= 0.5;
    }
    let (radial, theta) = (40, 10);
    let f = Functional::Pbe;
    let energy = |b: &Basis, at: &[([f64; 3], f64)]| {
        let g = grid(&cell, at, radial, theta, true);
        let (lo, hi) = extent(&g);
        let bb = box_basis(b, &cell, lo, hi);
        exchange_correlation_screened(&bb.basis, &box_batches(&bb, &g), f, &half, &half, 0.0).0
    };
    let g = xc_gradient(&basis, &cell, &atoms, &owner, radial, theta, true, f, &half, &half, 0.0);
    let h = 1e-4;
    let mut worst = 0.0f64;
    for a in 0..3 {
        for k in 0..3 {
            let shifted = |s: f64| {
                let mut b = basis.clone();
                for (sh, o) in b.shells.iter_mut().zip(&owner) {
                    if *o == a {
                        sh.centre[k] += s;
                    }
                }
                let mut at = atoms.clone();
                at[a].0[k] += s;
                energy(&b, &at)
            };
            let fd = (shifted(h) - shifted(-h)) / (2.0 * h);
            println!("  atom {a} axis {k}: analytic {:.10}, differences {fd:.10}", g[a][k]);
            worst = worst.max((fd - g[a][k]).abs());
        }
    }
    let net: f64 = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("  worst {worst:.2e}, net {net:.2e}");
    assert!(worst < 1e-6, "{worst:.2e}");
}

/// The grid's electrostatic terms in a 9 bohr box, the Coulomb energy and the
/// attraction to the nuclei's Gaussians, with the analytic one-electron terms
/// beside them, differentiate to their analytic gradient
/// (`BoxCoulomb::gradient` with `one_electron_gradient`): every atom moved
/// with its functions, both grids and the Gaussians rebuilt, at a fixed
/// density, three components (one per atom).
///
/// At 100 radial points it agrees to 6e-8 and 9e-8 (`examples/box_gradient.rs`);
/// at 50 the same comparison is 6.1e-6 off, and the cluster's own
/// `GridCoulomb::gradient_exact` against its own energy is 5.0e-6 off there,
/// in a box of 30 bohr as of 9 and with `lmax` 0 as of 6: the method's
/// discretisation, which halves its error a hundredfold with the radial grid,
/// not a term the box leaves out.
#[test]
#[ignore = "slow: seven box builds at 100 radial points, about 10 minutes; run with --ignored"]
fn the_box_electrostatic_gradient_is_its_derivative() {
    electrostatic_gradient_against_differences(1.5);
}

/// The same with the nuclei's Gaussians narrower than the compensating ones
/// (`BoxSpec::nuclear_width` 0.75 against `width` 1.5), so that the nuclei's
/// reciprocal sum runs on vectors of its own.
#[test]
#[ignore = "slow: seven box builds at 100 radial points, about 10 minutes; run with --ignored"]
fn the_box_electrostatic_gradient_with_narrower_nuclei_is_its_derivative() {
    electrostatic_gradient_against_differences(0.75);
}

fn electrostatic_gradient_against_differences(nuclear_width: f64) {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let owner: Vec<usize> = basis.shells.iter().map(|sh| atoms.iter().position(|a| a.0 == sh.centre).expect("on an atom")).collect();
    let sb = overlap_kinetic(&basis, &cell).0;
    let d = density(&sb);
    let spec = BoxSpec { nuclear_width, ..BoxSpec::new(PoissonSpec { radial: 100, theta: 10, lmax: 6, matrix_radial: 100, skip: 0.0, ..PoissonSpec::default() }, 1.5) };
    let build = |b: &Basis, at: &[([f64; 3], f64)]| {
        let egrid = grid(&cell, at, 100, 10, true);
        BoxCoulomb::new(b, cell, at, &CHARGES, egrid, spec)
    };
    let energy = |b: &Basis, at: &[([f64; 3], f64)]| {
        let bc = build(b, at);
        let t = overlap_kinetic(b, &cell).1;
        t.dot(&d) + bc.nuclear(b).dot(&d) + bc.build(&d).1
    };
    let bc = build(&basis, &atoms);
    let zero = Matrix::zeros(basis.size);
    let mut g = bc.gradient(&basis, &d, &owner);
    for (x, y) in g.iter_mut().zip(bc.one_electron_gradient(&basis, &owner, &d, &zero)) {
        for k in 0..3 {
            x[k] += y[k];
        }
    }
    let h = 1e-4;
    let mut worst = 0.0f64;
    for (a, k) in [(0, 2), (1, 1), (2, 0)] {
        let shifted = |s: f64| {
            let mut b = basis.clone();
            for (sh, o) in b.shells.iter_mut().zip(&owner) {
                if *o == a {
                    sh.centre[k] += s;
                }
            }
            let mut at = atoms.clone();
            at[a].0[k] += s;
            energy(&b, &at)
        };
        let fd = (shifted(h) - shifted(-h)) / (2.0 * h);
        println!("  atom {a} axis {k}: analytic {:.10}, differences {fd:.10}", g[a][k]);
        worst = worst.max((fd - g[a][k]).abs());
    }
    let net: f64 = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("  worst {worst:.2e}, net {net:.2e}");
    assert!(worst < 5e-7 && net < 1e-8, "{worst:.2e} {net:.2e}");
}

/// The force in a box (`linear::gradient` with `Settings::periodic`) is the
/// slope of the solved energy: a water in a 9 bohr box, one hydrogen moved
/// with its functions by `2e-3` bohr each way and solved again. The net force
/// on the cell is zero.
///
/// At the default grids it agrees to 4.2e-6 (3.5e-6 at a step of 1e-3, so
/// about 3.3e-6 with no step), where the cluster through the same solver
/// agrees to 9.8e-7 on this water and to 2.4e-6 at worst on the engine's
/// (`runs/e8f/hogg/forces/w1-grid-exact.txt`); 200 radial Poisson points give
/// 4.1e-6. Every term agrees with differences of its own energy at a fixed
/// density (above), so what is left is the density's response: the solve is
/// stationary for its Fock matrix, which is the energy's derivative to the
/// grids' asymmetry (2.0e-5 along a perturbation in the box, 3.3e-5 in the
/// cluster, `examples/box_symmetry.rs`). At Poisson 100, matrix 70, `lmax` 6
/// and `theta` 12 the box and the cluster are both 1.9e-4 off.
#[test]
#[ignore = "slow: three solves in a 9 bohr box, about 28 minutes; run with --ignored"]
fn the_force_in_a_box_is_the_slope_of_its_energy() {
    use phys::electrons::functional::Functional;
    use phys::electrons::linear::{gradient, solve, solve_with_gradient, CoulombGradient, Periodic, Settings};
    use phys::electrons::scf::Problem;
    let problem = |shift: f64| {
        let (mut basis, mut atoms) = water([4.5, 4.5, 4.0]);
        for sh in basis.shells.iter_mut() {
            if sh.centre == atoms[1].0 {
                sh.centre[1] += shift;
            }
        }
        atoms[1].0[1] += shift;
        Problem {
            basis,
            nuclei: nuclei(&atoms),
            sizes: atoms.iter().map(|a| a.1).collect(),
            alpha: 5.0,
            beta: 5.0,
            functional: Functional::Pbe,
            radial: 100,
            theta: 16,
            auxiliary: None,
            prune: true,
            guess: None,
            nonlocal: None,
            relativistic: false,
        }
    };
    let settings = Settings {
        grid_coulomb: Some(PoissonSpec::default()),
        periodic: Some(Periodic::new(Cell::cubic(9.0), 1.5)),
        ..Settings::default()
    };
    let p0 = problem(0.0);
    let (s0, _) = solve(&p0, 60, 1e-11, &settings);
    assert!(s0.converged);
    let g = gradient(&p0, &s0, &settings, CoulombGradient::Exact);
    // And on what the solve kept, to the bit.
    assert_eq!(solve_with_gradient(&p0, 60, 1e-11, &settings).2, g);
    let h = 2e-3;
    let e = |x: f64| {
        let (s, _) = solve(&problem(x), 60, 1e-11, &settings);
        assert!(s.converged);
        s.energy
    };
    let fd = (e(h) - e(-h)) / (2.0 * h);
    let net: f64 = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("  energy {:.10}; hydrogen 1 along y: analytic {:.8}, differences {fd:.8}, off {:.2e}; net {net:.2e}", s0.energy, g[1][1], g[1][1] - fd);
    assert!((g[1][1] - fd).abs() < 1e-5 && net < 1e-8, "{:.2e} {net:.2e}", g[1][1] - fd);
}

/// The total does not depend on how wide the nuclei's Gaussians are either:
/// in the 9 bohr box, `nuclear_width` 0.75 against 1.5 at the same density.
/// A constant left at the compensating width, or the nuclei's reciprocal sum
/// on the wrong vectors, moves with it.
#[test]
#[ignore = "slow: two box builds at 200 radial points, about 4 minutes; run with --ignored"]
fn the_box_electrostatics_do_not_depend_on_the_nuclei_width() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let sb = overlap_kinetic(&basis, &cell).0;
    let d = density(&sb);
    let spec = PoissonSpec { radial: 200, ..PoissonSpec::default() };
    let a = box_energy(&basis, &atoms, cell, &d, BoxSpec::new(spec, 1.5), 100);
    let b = box_energy(&basis, &atoms, cell, &d, BoxSpec { nuclear_width: 0.75, ..BoxSpec::new(spec, 1.5) }, 100);
    println!("  nuclear width 1.5 against 0.75: {:.3e}", a - b);
    assert!((a - b).abs() < 3e-6, "{:.3e}", a - b);
}

/// The hybrid short-range attraction (`BoxSpec::grid_below`) is the analytic
/// one to the grid's quadrature: in the 9 bohr box, each function split at
/// exponent 1.0 (the test basis's diffuse parts are its 0.3, 0.9, 0.4, 0.7
/// and 0.8 primitives), the attraction between diffuse parts on the matrix
/// grid and the rest analytic, against every pair analytic. The basis has
/// one contracted shell (an s on the oxygen of exponents 0.4, 1.5 and 6.0),
/// whose diffuse part keeps its coefficient as it stands in the contraction:
/// renormalised on its own it is a different function and fails this.
#[test]
fn the_hybrid_attraction_is_the_analytic_one() {
    use phys::electrons::linear::box_coulomb::screened_attraction_parts;
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water_contracted([4.5, 4.5, 4.0]);
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let positions: Vec<[f64; 3]> = atoms.iter().map(|a| a.0).collect();
    let omega = 1.0 / (2.0f64.sqrt() * 1.5);
    let egrid = grid(&cell, &atoms, 100, 16, true);
    let (tight, on_grid, all) = screened_attraction_parts(&basis, &cell, &positions, &CHARGES, omega, 1.0, &egrid);
    let mut hybrid = tight.clone();
    for (x, y) in hybrid.a.iter_mut().zip(&on_grid.a) {
        *x += y;
    }
    let worst = hybrid.a.iter().zip(&all.a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
    let grid_part = on_grid.dot(&d);
    println!("  tr(V D): hybrid {:.10}, analytic {:.10} ({:.2e}); of which on the grid {grid_part:.6}; worst element {worst:.2e}", hybrid.dot(&d), all.dot(&d), hybrid.dot(&d) - all.dot(&d));
    assert!(grid_part.abs() > 1.0, "the grid takes a real share");
    assert!((hybrid.dot(&d) - all.dot(&d)).abs() < 1e-5 && worst < 1e-5, "{:.2e} {worst:.2e}", hybrid.dot(&d) - all.dot(&d));
}

/// With the hybrid attraction, what the hybrid changes in the one-electron
/// gradient (`BoxCoulomb::one_electron_gradient`, its analytic part without
/// the diffuse pairs and its grid part) is the derivative of what it changes
/// in the energy: `tr(D V_hybrid) - tr(D V_analytic)` on the same grids, the
/// kinetic, smooth and constant terms cancelling, every atom moved with its
/// functions, the grid and both boxes rebuilt, at a fixed density, split at
/// exponent 1.0 as above.
#[test]
#[ignore = "slow: thirty-eight box builds, about 8 minutes; run with --ignored"]
fn the_hybrid_one_electron_gradient_is_its_derivative() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water_contracted([4.5, 4.5, 4.0]);
    let owner: Vec<usize> = basis.shells.iter().map(|sh| atoms.iter().position(|a| a.0 == sh.centre).expect("on an atom")).collect();
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let analytic = BoxSpec::new(PoissonSpec { radial: 30, theta: 8, lmax: 2, matrix_radial: 70, skip: 0.0, ..PoissonSpec::default() }, 1.5);
    let hybrid = BoxSpec { grid_below: 1.0, ..analytic };
    let build = |b: &Basis, at: &[([f64; 3], f64)], spec: BoxSpec| BoxCoulomb::new(b, cell, at, &CHARGES, grid(&cell, at, 70, 12, true), spec);
    let change = |b: &Basis, at: &[([f64; 3], f64)]| build(b, at, hybrid).nuclear(b).dot(&d) - build(b, at, analytic).nuclear(b).dot(&d);
    let zero = Matrix::zeros(basis.size);
    let gh = build(&basis, &atoms, hybrid).one_electron_gradient(&basis, &owner, &d, &zero);
    let ga = build(&basis, &atoms, analytic).one_electron_gradient(&basis, &owner, &d, &zero);
    let g: Vec<[f64; 3]> = gh.iter().zip(&ga).map(|(x, y)| [x[0] - y[0], x[1] - y[1], x[2] - y[2]]).collect();
    println!("  the hybrid's change in the energy {:.3e}", change(&basis, &atoms));
    let h = 1e-4;
    let mut worst = 0.0f64;
    for a in 0..3 {
        for k in 0..3 {
            let shifted = |s: f64| {
                let mut b = basis.clone();
                for (sh, o) in b.shells.iter_mut().zip(&owner) {
                    if *o == a {
                        sh.centre[k] += s;
                    }
                }
                let mut at = atoms.clone();
                at[a].0[k] += s;
                change(&b, &at)
            };
            let fd = (shifted(h) - shifted(-h)) / (2.0 * h);
            println!("  atom {a} axis {k}: analytic {:.3e}, differences {fd:.3e}", g[a][k]);
            worst = worst.max((fd - g[a][k]).abs());
        }
    }
    let net: f64 = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("  worst {worst:.2e}, net {net:.2e}");
    assert!(worst < 1e-7, "{worst:.2e}");
}
