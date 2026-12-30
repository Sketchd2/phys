//! What of a solve that starts from its molecules goes to an engine, in a process
//! of its own because an engine is installed for all of one.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::linear::follow::{set_matrix_engine, MatrixEngine, PointMatrix, SinglePrecision};
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve, Coarse, CoarseGrid, Periodic, Settings, Start};
use phys::electrons::scf::{Batches, Problem};
use std::sync::{Arc, Mutex};

/// [`SinglePrecision`], and the order of every matrix it was made ready for.
#[derive(Default)]
struct Counted(Mutex<Vec<usize>>);

impl MatrixEngine for Counted {
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointMatrix>> {
        self.0.lock().unwrap().push(n);
        SinglePrecision.prepare(basis, batches, n)
    }

    fn name(&self) -> &str {
        "counted"
    }
}

/// The whole's matrices are an engine's and the lone molecules' are the
/// processor's. Eight waters' own went to the card one by one, five times over in
/// every step, and a step took 2 to 5 seconds that was to save one of 3.
#[test]
fn the_lone_molecules_keep_off_the_engine() {
    let mut shells = Vec::new();
    let mut nuclei = Vec::new();
    for by in [[0.0, 0.0, 0.0], [5.2, 0.6, 0.4]] {
        for (z, at) in [(8.0, [0.0, 0.0, 0.0]), (1.0, [0.0, 1.43, 1.1]), (1.0, [0.0, -1.43, 1.1])] {
            let at: [f64; 3] = std::array::from_fn(|k| at[k] + by[k]);
            nuclei.push((z, at));
            let (tight, count) = if z > 1.0 { (0.1, 8) } else { (0.06, 5) };
            shells.extend((0..count).map(|k| Shell::primitive(at, 0, tight * 3f64.powi(k))));
            shells.extend((0..if z > 1.0 { 4 } else { 1 }).map(|k| Shell::primitive(at, 1, if z > 1.0 { 0.15 * 3f64.powi(k) } else { 0.7 })));
        }
    }
    let p = Problem {
        basis: Basis::new(shells),
        nuclei,
        sizes: vec![1.0, 0.6, 0.6, 1.0, 0.6, 0.6],
        alpha: 10.0,
        beta: 10.0,
        functional: Functional::Pbe,
        radial: 60,
        theta: 12,
        auxiliary: None,
        prune: false,
        guess: None,
        nonlocal: None,
        relativistic: false,
    };
    let settings = |start| Settings {
        start,
        answering: usize::MAX,
        coarse: Coarse::At(CoarseGrid { radial: 40, angular: 8, lmax: 6 }),
        grid_coulomb: Some(PoissonSpec { radial: 60, theta: 12, lmax: 8, matrix_radial: 60, ..PoissonSpec::default() }),
        periodic: Some(Periodic::new(Cell::cubic(11.0), 1.5)),
        ..Settings::default()
    };
    let counted = Arc::new(Counted::default());
    set_matrix_engine(Some(counted.clone()));
    let (by_engine, _) = solve(&p, 60, 1e-7, &settings(Start::Molecules));
    set_matrix_engine(None);
    let orders = counted.0.lock().unwrap().clone();
    println!("  made ready for {orders:?} of {}", p.basis.size);
    assert!(!orders.is_empty() && orders.iter().all(|n| *n == p.basis.size));
    let (without, _) = solve(&p, 60, 1e-7, &settings(Start::Molecules));
    println!("  {:.10} with it, {:.1e} from without", by_engine.energy, by_engine.energy - without.energy);
    assert!(by_engine.converged && without.converged && (by_engine.energy - without.energy).abs() < 1e-7);
}
