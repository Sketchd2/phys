//! Probe of the box electrostatics (`electrons::linear::box_coulomb`): the
//! screened attraction against a grid, and a water in a large box against the
//! isolated water's exact electrostatics less the tin-foil dipole lattice
//! energy `-2 pi mu^2 / (3 L^3)`.
//!
//! `cargo run --release --example box_coulomb -- [edge] [sigma...]`

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::grid::molecular_pruned;
use phys::electrons::integrals::{dipole, one_electron};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{screened_attraction, BoxCoulomb, BoxSpec};
use phys::electrons::linear::periodic::{grid, overlap_kinetic, Cell};
use phys::electrons::linear::poisson::{potential_matrix, PoissonSpec};
use phys::electrons::scf::{Batches, Repulsion};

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

fn main() {
    let args: Vec<f64> = std::env::args().skip(1).map(|a| a.parse().expect("a number")).collect();
    let edge = args.first().copied().unwrap_or(40.0);
    let sigmas: Vec<f64> = if args.len() > 1 { args[1..].to_vec() } else { vec![1.0] };
    let c = 0.5 * edge;
    let (basis, atoms) = water([c, c, c]);
    let charges = [8.0, 1.0, 1.0];
    let nuclei: Vec<(f64, [f64; 3])> = charges.iter().zip(&atoms).map(|(z, a)| (*z, a.0)).collect();
    let n = basis.size;

    // The screened attraction against a fine grid.
    for omega in [0.3, 0.7071, 2.0] {
        let v = screened_attraction(&basis, &nuclei, omega);
        let g = molecular_pruned(&atoms, 200, 30, false);
        let b = Batches::new(&basis, &g);
        let pot: Vec<f64> = g.points.iter().map(|p| {
            -nuclei.iter().map(|(z, x)| {
                let r = ((p[0] - x[0]).powi(2) + (p[1] - x[1]).powi(2) + (p[2] - x[2]).powi(2)).sqrt();
                z * (1.0 - phys::induction::erf(omega * r)) / r
            }).sum::<f64>()
        }).collect();
        let vg = potential_matrix(&basis, &b, &pot);
        let worst = v.a.iter().zip(&vg.a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        let big = v.a.iter().map(|x| x.abs()).fold(0.0, f64::max);
        println!("screened attraction, omega {omega}: analytic against grid worst {worst:.2e} (largest element {big:.3})");
    }

    // A density: 0.11 on the diagonal, 0.01 off, scaled to ten electrons.
    let (s, _, v) = one_electron(&basis, &nuclei);
    let mut d = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            d.a[i * n + j] = if i == j { 0.11 } else { 0.01 };
        }
    }
    let count = d.dot(&s);
    for x in d.a.iter_mut() {
        *x *= 10.0 / count;
    }
    let jx = Repulsion::new(&basis).coulomb(&d);
    let mut e_nn = 0.0;
    for (i, (zi, pi)) in nuclei.iter().enumerate() {
        for (zj, pj) in nuclei.iter().take(i) {
            e_nn += zi * zj / ((pi[0] - pj[0]).powi(2) + (pi[1] - pj[1]).powi(2) + (pi[2] - pj[2]).powi(2)).sqrt();
        }
    }
    let (ev, ej) = (v.dot(&d), 0.5 * jx.dot(&d));
    let cluster = ev + ej + e_nn;
    let dm = dipole(&basis, [c, c, c]);
    let mut mu = [0.0; 3];
    for k in 0..3 {
        mu[k] = nuclei.iter().map(|(z, x)| z * (x[k] - c)).sum::<f64>() - dm[k].dot(&d);
    }
    let mu2 = mu.iter().map(|x| x * x).sum::<f64>();
    println!("cluster: attraction {ev:.10}, Coulomb {ej:.10}, repulsion {e_nn:.10}, total {cluster:.10}; dipole {:.4}", mu2.sqrt());

    let radial: usize = std::env::var("PHYS_POISSON_RADIAL").ok().map(|v| v.parse().expect("a count")).unwrap_or(100);
    // The cluster's grid Coulomb on the box's partition (Stratmann's).
    let mut reference = cluster;
    {
        use phys::electrons::grid::{molecular_pruned_with, stratmann_share};
        use phys::electrons::linear::poisson::GridCoulomb;
        let spec = PoissonSpec { radial, ..PoissonSpec::default() };
        let eg = molecular_pruned_with(&atoms, spec.matrix_radial, 16, true, &stratmann_share);
        let gc = GridCoulomb::with_share(&basis, &atoms, eg, spec, &stratmann_share);
        let (_, ejg) = gc.build(&basis, &d);
        let eg = molecular_pruned(&atoms, spec.matrix_radial, 16, true);
        let (_, ejb) = GridCoulomb::new(&basis, &atoms, eg, spec).build(&basis, &d);
        println!("cluster grid Coulomb: Stratmann {ejg:.10} ({:.3e} from exact), Becke {ejb:.10} ({:.3e}); total on Stratmann {:.10}", ejg - ej, ejb - ej, ev + ejg + e_nn);
        reference = ev + ejg + e_nn;
    }
    let cell = Cell::cubic(edge);
    let sb = overlap_kinetic(&basis, &cell).0;
    println!("box {edge}: tr(D S) {:.12} (cluster 10)", d.dot(&sb));
    for sigma in sigmas {
        let clock = std::time::Instant::now();
        let spec = BoxSpec { poisson: PoissonSpec { radial, ..PoissonSpec::default() }, width: sigma };
        let egrid = grid(&cell, &atoms, spec.poisson.matrix_radial, 16, true);
        let bc = BoxCoulomb::new(&basis, cell, &atoms, &charges, egrid, spec);
        let t0 = clock.elapsed().as_secs_f64();
        let vb = bc.nuclear(&basis);
        let t1 = clock.elapsed().as_secs_f64();
        let (_, ejb) = bc.build(&d);
        let t2 = clock.elapsed().as_secs_f64();
        let enb = bc.nuclear_repulsion();
        let evb = vb.dot(&d);
        let total = evb + ejb + enb;
        let lattice = -2.0 * std::f64::consts::PI * mu2 / (3.0 * edge.powi(3));
        println!(
            "  sigma {sigma}: attraction {evb:.10}, Coulomb {ejb:.10}, repulsion {enb:.10}, total {total:.10}\n    box - cluster {:.3e}, dipole lattice {lattice:.3e}, left {:.3e} against exact, {:.3e} against the grid; points {:?}; setup {t0:.1} s, nuclear {:.1} s, build {:.1} s",
            total - cluster,
            total - cluster - lattice,
            total - reference - lattice,
            bc.points(),
            t1 - t0,
            t2 - t1
        );
    }
}
