//! The linear-scaling solver (`electrons::linear`) against the dense one on a
//! species' own molecule and basis: energies, iterations, time per part, and how
//! the overlap's inverse square root and the purifications converged.
//!
//! ```sh
//! cargo run --release --example linear_compare -- runs/e8f/species/water water
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::grow::Resume;
use phys::electrons::linear::{solve as linear_solve, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::solve;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (dir, name) = (&args[0], &args[1]);
    let filter: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1e-12);
    std::env::set_current_dir(dir).unwrap();
    let z = phys::pairs::atoms_of(name);
    let state = Resume::from_text(&std::fs::read_to_string(format!("grow-{name}.state")).unwrap()).unwrap();
    let mol = Molecule { z, positions: state.positions.clone(), charge: 0, unpaired: 0 };
    let mut p = mol.problem(Functional::Pbe);
    // Optional finer grid: radial points and angular order.
    if let (Some(r), Some(t)) = (args.get(3).and_then(|s| s.parse().ok()), args.get(4).and_then(|s| s.parse().ok())) {
        p.radial = r;
        p.theta = t;
    }
    let t = std::time::Instant::now();
    let d = solve(&p, 200, 1e-9);
    let td = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    let (l, rep) = linear_solve(&p, 200, 1e-9, &Settings { filter, ..Settings::default() });
    let tl = t.elapsed().as_secs_f64();
    println!("{name}: grid {} radial x {} angular; {} functions; smallest overlap eigenvalue {:.2e}; filter {filter:e}", p.radial, p.theta, p.basis.size, d.smallest_overlap);
    println!("  dense  {:.10} hartree, {} iterations, converged {}, {td:.1} s, parts {:?}", d.energy, d.iterations, d.converged, d.timing.map(|x| (x * 10.0).round() / 10.0));
    println!("  linear {:.10} hartree, {} iterations, converged {}, {tl:.1} s, parts {:?}", l.energy, l.iterations, l.converged, l.timing.map(|x| (x * 10.0).round() / 10.0));
    println!("  apart {:.2e} hartree; inverse square root {} steps (residual {:.1e}); last purification {} steps (idempotency {:.1e}); blocks stored {:.2} / {:.2}", (l.energy - d.energy).abs(), rep.inverse_sqrt.steps, rep.inverse_sqrt.residual, rep.purified[0].steps, rep.purified[0].residual, rep.fill.0, rep.fill.1);
}
