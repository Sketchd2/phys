//! Probe: a water solved in periodic boxes of the given edges, and as a
//! cluster, by the linear solver with the grid Coulomb.
//!
//! `cargo run --release --example box_solve -- edge...`

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::integrals::dipole;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve, Periodic, Settings};
use phys::electrons::scf::Problem;

fn water(c: f64) -> Problem {
    let (o, h1, h2) = ([c, c, c], [c, c + 1.43, c + 1.1], [c, c - 1.43, c + 1.1]);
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
    Problem { basis: Basis::new(sh), nuclei: vec![(8.0, o), (1.0, h1), (1.0, h2)], sizes: vec![1.0, 0.6, 0.6], alpha: 5.0, beta: 5.0, functional: Functional::Pbe, radial: 100, theta: 16, auxiliary: None, prune: true, guess: None, nonlocal: None, relativistic: false }
}

fn main() {
    let edges: Vec<f64> = std::env::args().skip(1).map(|a| a.parse().expect("an edge")).collect();
    let radial: usize = std::env::var("PHYS_POISSON_RADIAL").ok().map(|v| v.parse().expect("a count")).unwrap_or(200);
    let spec = PoissonSpec { radial, ..PoissonSpec::default() };
    for &edge in &edges {
        let p = water(0.5 * edge);
        let periodic = if edge > 0.0 { Some(Periodic::new(Cell::cubic(edge), 1.5)) } else { None };
        let clock = std::time::Instant::now();
        let (s, _) = solve(&p, 60, 1e-9, &Settings { grid_coulomb: Some(spec), periodic, ..Settings::default() });
        let c = 0.5 * edge;
        let dm = dipole(&p.basis, [c, c, c]);
        let mut d = s.density_alpha.clone();
        for (x, y) in d.a.iter_mut().zip(&s.density_beta.a) {
            *x += y;
        }
        let mu2: f64 = (0..3).map(|k| (p.nuclei.iter().map(|(z, x)| z * (x[k] - c)).sum::<f64>() - dm[k].dot(&d)).powi(2)).sum();
        let lattice = if edge > 0.0 { -2.0 * std::f64::consts::PI * mu2 / (3.0 * edge.powi(3)) } else { 0.0 };
        if edge == 0.0 {
            // The partition's share of the cluster-box difference: XC and the
            // grid Coulomb at this density on Becke's and Stratmann's grids.
            use phys::electrons::grid::{becke_share, molecular_pruned_with, stratmann_share};
            use phys::electrons::linear::poisson::GridCoulomb;
            use phys::electrons::linear::xc::exchange_correlation_screened;
            use phys::electrons::scf::Batches;
            let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
            let mut out = Vec::new();
            for share in [&becke_share as &dyn Fn(&[[f64; 3]], usize, [f64; 3]) -> f64, &stratmann_share] {
                let g = molecular_pruned_with(&atoms, p.radial, p.theta, p.prune, share);
                let b = Batches::new(&p.basis, &g);
                let exc = exchange_correlation_screened(&p.basis, &b, p.functional, &s.density_alpha, &s.density_beta, 0.0).0;
                let eg = molecular_pruned_with(&atoms, spec.matrix_radial, p.theta, p.prune, share);
                let ej = GridCoulomb::with_share(&p.basis, &atoms, eg, spec, share).build(&p.basis, &d).1;
                out.push((exc, ej));
            }
            println!("  Stratmann less Becke at this density: XC {:.3e}, Coulomb {:.3e}, both {:.3e}", out[1].0 - out[0].0, out[1].1 - out[0].1, out[1].0 - out[0].0 + out[1].1 - out[0].1);
        }
        println!(
            "edge {edge}: energy {:.10} ({} steps, converged {}), dipole {:.4} (cluster-frame), tin-foil lattice {lattice:.3e}, energy less it {:.10}; {:.0} s",
            s.energy, s.iterations, s.converged, mu2.sqrt(), s.energy - lattice, clock.elapsed().as_secs_f64()
        );
    }
}
