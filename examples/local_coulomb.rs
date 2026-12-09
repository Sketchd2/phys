//! Stage 2a's local Coulomb (`electrons::linear::coulomb`) against the full fit,
//! on water clusters cut from a snapshot, in the linear solver both times so the
//! only difference is the Coulomb build. One solve per process, so peak memory
//! is that solve's own.
//!
//! ```sh
//! cargo run --release --example local_coulomb -- SNAPSHOT SIZE MODE
//! #   MODE: full | near (every atom pair exact) | local (multipoles beyond 1e-8 overlap); then DOMAIN bohr (3)
//! #   MODE grid: the multicentre Poisson Coulomb; then 100, 150 or 200 (its radial points), then
//! #   optionally the screening tolerance of its density and matrix sums (PoissonSpec::skip, 0 by default)
//! #   then optionally the exchange-correlation build's own (Settings::xc_skip, 0 by default)
//! #   PHYS_BASIS_CUT=a leaves out every primitive below exponent a (runs/e8f/hogg/basis-cut.md)
//! #   PHYS_PROFILE=1 prints each step and each grid build's parts; PHYS_BREAKPOINT=FILE saves
//! #   the solve every five minutes and resumes from FILE if it is there
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::linear::{solve as linear_solve, Settings};
use phys::electrons::molecule::Molecule;
use phys::pairs::Snapshot;
use std::time::Instant;

fn peak_gb() -> f64 {
    std::fs::read_to_string("/proc/self/status").ok().and_then(|s| s.lines().find(|l| l.starts_with("VmHWM:")).and_then(|l| l.split_whitespace().nth(1).and_then(|v| v.parse::<f64>().ok()))).map(|kb| kb / 1024.0 / 1024.0).unwrap_or(f64::NAN)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (snapshot, size, mode) = (&args[0], args[1].parse::<usize>().unwrap(), args[2].as_str());
    let domain: f64 = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(3.0);
    let snap = Snapshot::load(snapshot, 3);
    let mols = snap.cluster(0, size);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let mut problem = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    // PHYS_BASIS_CUT=a: the engine's basis without primitives below exponent a
    // (`Basis::without_below`; runs/e8f/hogg/basis-cut.md), for timing a cut basis.
    if let Some(cut) = std::env::var("PHYS_BASIS_CUT").ok().and_then(|v| v.parse::<f64>().ok()) {
        problem.basis = problem.basis.without_below(cut);
        problem.guess = None;
    }
    let local_coulomb = match mode {
        "full" => None,
        "near" => Some((0.0, domain)),
        "local" => Some((1e-8, domain)),
        "grid" => None,
        m => panic!("mode {m}"),
    };
    let t = Instant::now();
    // For `grid`, DOMAIN is read as the Poisson grid's radial points with the
    // angular order and harmonics set from it: 150 -> (150, 20, 16), 200 -> (200, 24, 20).
    let grid_coulomb = (mode == "grid").then(|| {
        let r = domain as usize;
        let (theta, lmax) = if r >= 200 { (24, 20) } else if r >= 150 { (20, 16) } else { (16, 12) };
        phys::electrons::linear::poisson::PoissonSpec { radial: r, theta, lmax, matrix_radial: 100, skip: args.get(4).and_then(|v| v.parse().ok()).unwrap_or(0.0) }
    });
    let (s, _) = linear_solve(&problem, 200, 1e-10, &Settings { local_coulomb, grid_coulomb, breakpoint: std::env::var_os("PHYS_BREAKPOINT").map(std::path::PathBuf::from), xc_skip: args.get(5).and_then(|v| v.parse().ok()).unwrap_or(0.0), ..Settings::default() });
    println!(
        "{size} {mode} domain {domain} functions {} aux {} converged {} iterations {} energy {:.10} total_s {:.1} setup_s {:.1} coulomb_s {:.1} xc_s {:.1} purify_s {:.1} peak_gb {:.3}",
        problem.basis.size,
        problem.auxiliary.as_ref().map(|a| a.size).unwrap_or(0),
        s.converged,
        s.iterations,
        s.energy,
        t.elapsed().as_secs_f64(),
        s.timing[0],
        s.timing[2],
        s.timing[3],
        s.timing[4],
        peak_gb()
    );
}
