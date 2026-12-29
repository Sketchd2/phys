//! Validation of Gamma-only sampling: a water in a cubic cell of edge `L`
//! against the same cell doubled (2x2x2 copies in a cell of edge `2L`), whose
//! Gamma point samples the small cell at eight k-points. Per water the two
//! must agree only as `L` grows.
//!
//! `cargo run --release --example box_supercell -- edge`

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve, Periodic, Settings};
use phys::electrons::scf::Problem;

fn waters(edge: f64, copies: usize) -> Problem {
    let mut sh = Vec::new();
    let mut nuclei = Vec::new();
    let mut sizes = Vec::new();
    for i in 0..copies {
        for j in 0..copies {
            for k in 0..copies {
                let c = [0.5 * edge + i as f64 * edge, 0.5 * edge + j as f64 * edge, 0.5 * edge - 0.5 + k as f64 * edge];
                let at = |p: [f64; 3]| [p[0] + c[0], p[1] + c[1], p[2] + c[2]];
                let (o, h1, h2) = (at([0.0, 0.0, 0.0]), at([0.0, 1.43, 1.1]), at([0.0, -1.43, 1.1]));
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
                nuclei.extend([(8.0, o), (1.0, h1), (1.0, h2)]);
                sizes.extend([1.0, 0.6, 0.6]);
            }
        }
    }
    let n = (copies * copies * copies) as f64;
    Problem { basis: Basis::new(sh), nuclei, sizes, alpha: 5.0 * n, beta: 5.0 * n, functional: Functional::Pbe, radial: 100, theta: 16, auxiliary: None, prune: true, guess: None, nonlocal: None, relativistic: false }
}

fn main() {
    let edge: f64 = std::env::args().nth(1).map(|v| v.parse().unwrap()).unwrap_or(9.0);
    let mut per = Vec::new();
    for copies in [1usize, 2] {
        let l = edge * copies as f64;
        let clock = std::time::Instant::now();
        let settings = Settings { grid_coulomb: Some(PoissonSpec::default()), periodic: Some(Periodic::new(Cell::cubic(l), 1.5)), ..Settings::default() };
        let (s, _) = solve(&waters(edge, copies), 80, 1e-10, &settings);
        let w = (copies * copies * copies) as f64;
        println!("cell {l}: {} waters, energy {:.10} ({} steps, converged {}), per water {:.10}; {:.0} s", w, s.energy, s.iterations, s.converged, s.energy / w, clock.elapsed().as_secs_f64());
        per.push(s.energy / w);
    }
    println!("edge {edge}: doubled less single, per water {:.3e}", per[1] - per[0]);
}
