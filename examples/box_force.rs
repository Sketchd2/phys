//! Probe: the force on one hydrogen of a water against differences of the
//! solved energy, in a 9 bohr box or as a cluster, at the given step.
//!
//! `cargo run --release --example box_force -- box|cluster step [poisson_radial matrix_radial lmax xc_radial theta]`

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{gradient, solve, CoulombGradient, Periodic, Settings};
use phys::electrons::scf::Problem;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let periodic = a[0] == "box";
    let h: f64 = a[1].parse().unwrap();
    let num = |i: usize, d: usize| a.get(i).map(|v| v.parse().unwrap()).unwrap_or(d);
    let (pr, mr, lmax, xr, theta) = (num(2, 100), num(3, 70), num(4, 6), num(5, 70), num(6, 12));
    let problem = |shift: f64| {
        let c = [4.5, 4.5, 4.0];
        let at = |p: [f64; 3]| [p[0] + c[0], p[1] + c[1], p[2] + c[2]];
        let (o, mut h1, h2) = (at([0.0, 0.0, 0.0]), at([0.0, 1.43, 1.1]), at([0.0, -1.43, 1.1]));
        h1[1] += shift;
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
        Problem { basis: Basis::new(sh), nuclei: vec![(8.0, o), (1.0, h1), (1.0, h2)], sizes: vec![1.0, 0.6, 0.6], alpha: 5.0, beta: 5.0, functional: Functional::Pbe, radial: xr, theta, auxiliary: None, prune: true, guess: None, nonlocal: std::env::var_os("NONLOCAL").map(|_| phys::electrons::vdw::NonlocalSpec::in_the_field(phys::electrons::vdw::Z_AB_DF1)), relativistic: false }
    };
    let settings = Settings {
        grid_coulomb: Some(PoissonSpec { radial: pr, theta, lmax, matrix_radial: mr, skip: 0.0, ..PoissonSpec::default() }),
        periodic: if periodic { Some(Periodic::new(Cell::cubic(9.0), 1.5)) } else { None },
        ..Settings::default()
    };
    let p0 = problem(0.0);
    let (s0, _) = solve(&p0, 80, 1e-12, &settings);
    let g = gradient(&p0, &s0, &settings, CoulombGradient::Exact);
    let e = |x: f64| solve(&problem(x), 80, 1e-12, &settings).0.energy;
    let fd = (e(h) - e(-h)) / (2.0 * h);
    let net: f64 = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("{}: energy {:.10} ({} steps), analytic {:.8}, differences {fd:.8}, off {:.2e}, net {net:.2e}", a[0], s0.energy, s0.iterations, g[1][1], g[1][1] - fd);
}
