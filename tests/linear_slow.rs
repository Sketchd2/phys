//! The linear solver's slow cases: each takes minutes, so they are `#[ignore]`
//! and run only by name, by the owner's choice (2026-12-06) — not on every
//! small change, but before anything that touches the grid Coulomb is called
//! done:
//!
//! ```sh
//! cargo test --release --test linear_slow -- --ignored
//! ```

use phys::electrons::functional::Functional;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve as linear_solve, Settings};
use phys::electrons::molecule::Molecule;
use phys::pairs::Snapshot;

/// The full fit's converged energy of the same four waters in the same
/// solver (`examples/local_coulomb.rs ... 4 full`, 12 steps).
const FOUR_WATERS_FULL_FIT: f64 = -305.5650000197;

/// Four waters on the grid Coulomb converge, and to the full fit's energy
/// within the grid's own error.
///
/// With the Coulomb matrix integrated on the exchange-correlation grid's 70
/// radial points, they did not: the solve fell into a density of large
/// populations of both signs in nearly dependent diffuse functions, which
/// that grid under-repelled by 0.4805 hartree, and cycled between -305.56 and
/// -303.95 for 200 steps (`runs/e8f/hogg/grid-coulomb.md`). Measured against
/// that defect: with `matrix_radial: 70` this test reaches its step limit
/// unconverged. With 100 it converges in 12 steps to -305.5647961938, +2.0e-4
/// from the full fit, which is grid 100's error of about 6e-5 per water.
/// About 13 minutes.
#[test]
#[ignore = "slow: a four-water solve, about 13 minutes; run with --ignored"]
fn four_waters_converge_on_the_grid_coulomb() {
    let snap = Snapshot::load("runs/e8d/ewald/core_B7/bulk-water-298.snap", 3);
    let mols = snap.cluster(0, 4);
    let z: Vec<u32> = (0..4).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let spec = PoissonSpec { radial: 100, theta: 16, lmax: 12, ..PoissonSpec::default() };
    let (s, _) = linear_solve(&p, 30, 1e-10, &Settings { grid_coulomb: Some(spec), ..Settings::default() });
    println!("  four waters on the grid Coulomb: converged {} in {} steps, {:.10} against the full fit's {FOUR_WATERS_FULL_FIT:.10} ({:+.2e})", s.converged, s.iterations, s.energy, s.energy - FOUR_WATERS_FULL_FIT);
    assert!(s.converged, "did not converge in {} steps; last energy {:.10}", s.iterations, s.energy);
    assert!((s.energy - FOUR_WATERS_FULL_FIT).abs() < 5e-4, "{:.10} is {:+.2e} from the full fit", s.energy, s.energy - FOUR_WATERS_FULL_FIT);
}
