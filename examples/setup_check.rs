//! The linear solver's setup only, on a water cluster in the engine's basis or
//! a cut one: whether the overlap's inverse factor passes the gate that stopped
//! eight waters (`Z^T S Z` within 1e-6 of the identity, `linear::solve`), and
//! the overlap's smallest eigenvalue. No step of the solve is taken. A gate
//! that fails panics with its measured value, which is the result.
//!
//! ```sh
//! cargo run --release --example setup_check -- SNAPSHOT 8 [cut|dedup]
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::integrals::one_electron;
use phys::electrons::linalg::eigh;
use phys::electrons::linear::{poisson::PoissonSpec, solve as linear_solve, Settings};
use phys::electrons::molecule::Molecule;
use phys::pairs::Snapshot;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (snapshot, size) = (&args[0], args[1].parse::<usize>().unwrap());
    let variant = args.get(2).cloned().unwrap_or_else(|| "none".into());
    let snap = Snapshot::load(snapshot, 3);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = snap.cluster(0, size).iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let mut p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    match variant.as_str() {
        "none" => {}
        "dedup" => p.basis = p.basis.without_repeats(),
        cut => p.basis = p.basis.without_below(cut.parse().unwrap()),
    }
    p.guess = None;
    let (s, _, _) = one_electron(&p.basis, &p.nuclei);
    let ev = eigh(&s).0;
    println!("{size} waters, basis {variant}: {} functions, overlap's smallest eigenvalue {:.3e}", p.basis.size, ev[0]);
    let settings = Settings { grid_coulomb: Some(PoissonSpec::default()), ..Settings::default() };
    let (_, report) = linear_solve(&p, 0, 1e-10, &settings);
    println!("  gate passed: max |Z^T S Z - I| = {:.2e} ({:?}, {} steps)", report.whitening, settings.inverse, report.inverse_sqrt.steps);
}
