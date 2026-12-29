//! What a solve in a box asks of the engine installed for the forces: its full grids'
//! densities at every visit and every first matrix, whole and in double, and the same
//! energy and forces for it. A program of its own, an engine being the whole process's.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::gradient::{set_force_engine, ForceEngine, Moving, PointForces};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::follow::{set_matrix_engine, SinglePrecision};
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::xc::{density_and_gradient, matrix_of_slopes, AtPoints};
use phys::electrons::linear::{solve_with_gradient, Coarse, CoarseGrid, Periodic, Settings};
use phys::electrons::scf::{Batches, Problem};
use phys::electrons::vdw::{NonlocalSpec, FLOOR};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// The processor's own sums as an engine's, counted: densities with their gradients,
/// densities alone, matrices with and without. One of the four may be made wrong by a
/// thousandth, to see whether it is used.
#[derive(Default)]
struct Counted([AtomicUsize; 4], Option<usize>);

struct On {
    basis: Basis,
    batches: Batches,
    n: usize,
    counts: Arc<Counted>,
}

struct Engine(Arc<Counted>);

impl ForceEngine for Engine {
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointForces>> {
        Some(Box::new(On { basis: basis.clone(), batches: batches.clone(), n, counts: self.0.clone() }))
    }

    fn prepare_alone(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointForces + Send>> {
        Some(Box::new(On { basis: basis.clone(), batches: batches.clone(), n, counts: self.0.clone() }))
    }

    fn name(&self) -> &str {
        "the processor, counted"
    }

    fn serves_solves(&self) -> bool {
        true
    }
}

impl On {
    /// What the answer is to be multiplied by.
    fn count(&self, what: usize) -> f64 {
        self.counts.0[what].fetch_add(1, Ordering::SeqCst);
        if self.counts.1 == Some(what) { 1.001 } else { 1.0 }
    }

    fn made(&self, l: &[f64], r: usize, points: usize) -> Vec<(f64, [f64; 3])> {
        let n = self.n;
        let d = Matrix { n, a: (0..n * n).map(|k| (0..r).map(|e| l[k / n * r + e] * l[k % n * r + e]).sum()).collect() };
        density_and_gradient(&self.basis, &self.batches, &d, points)
    }
}

impl PointForces for On {
    fn density(&mut self, l: &[f64], r: usize, points: usize) -> Option<AtPoints> {
        let by = self.count(0);
        let made = self.made(l, r, points);
        Some(std::array::from_fn(|c| made.iter().map(|(n, g)| by * if c == 0 { *n } else { g[c - 1] }).collect()))
    }

    /// The forces' own passes are the processor's.
    fn moving(&mut self, _: &[f64], _: usize, _: &AtPoints) -> Option<Moving> {
        None
    }

    fn density_alone(&mut self, l: &[f64], r: usize, points: usize) -> Option<Vec<f64>> {
        let by = self.count(1);
        Some(self.made(l, r, points).into_iter().map(|x| by * x.0).collect())
    }

    fn matrix(&mut self, s: &AtPoints, gradient: bool) -> Option<Matrix> {
        let by = self.count(if gradient { 2 } else { 3 });
        let mut m = matrix_of_slopes(&self.basis, &self.batches, s, self.n, gradient);
        m.a.iter_mut().for_each(|x| *x *= by);
        Some(m)
    }
}

#[test]
fn a_solve_in_a_box_asks_the_forces_engine_for_what_must_be_whole() {
    // A small basis: whether the sums are asked for and used is not a matter of its size.
    let nuclei = vec![(8.0, [4.5, 4.5, 4.0]), (1.0, [4.5, 5.93, 5.1]), (1.0, [4.5, 3.07, 5.1])];
    let mut shells: Vec<Shell> = (0..6).map(|k| Shell::primitive(nuclei[0].1, 0, 0.3 * 3f64.powi(k))).collect();
    shells.extend((0..3).map(|k| Shell::primitive(nuclei[0].1, 1, 0.3 * 3f64.powi(k))));
    shells.extend(nuclei[1..].iter().flat_map(|(_, x)| (0..3).map(|k| Shell::primitive(*x, 0, 0.15 * 3f64.powi(k)))));
    let p = Problem {
        basis: Basis::new(shells),
        nuclei,
        sizes: vec![1.1, 0.6, 0.6],
        alpha: 5.0,
        beta: 5.0,
        functional: Functional::Rpw86XLdaC,
        radial: 50,
        theta: 10,
        auxiliary: None,
        prune: true,
        guess: None,
        nonlocal: Some(NonlocalSpec { z_ab: -1.887, radial: 8, theta: 3, floor: FLOOR, smooth: true, far: None }),
        relativistic: false,
    };
    let settings = Settings {
        grid_coulomb: Some(PoissonSpec { radial: 50, matrix_radial: 50, theta: 10, ..PoissonSpec::default() }),
        periodic: Some(Periodic::new(Cell::cubic(9.0), 1.5)),
        coarse: Coarse::At(CoarseGrid { radial: 30, angular: 6, lmax: 6 }),
        ..Settings::default()
    };
    set_matrix_engine(Some(Arc::new(SinglePrecision)));
    let of = || solve_with_gradient(&p, 60, 1e-9, &settings);
    let (want, _, forces) = of();
    let by = |wrong: Option<usize>| {
        let counts = Arc::new(Counted(Default::default(), wrong));
        set_force_engine(Some(Arc::new(Engine(counts.clone()))));
        let made = of();
        set_force_engine(None);
        (made, counts)
    };
    let ((got, report, with), counts) = by(None);
    assert!(want.converged && got.converged);
    let off = forces.iter().flatten().zip(with.iter().flatten()).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
    let [both, alone, slopes, plain] = std::array::from_fn(|k| counts.0[k].load(Ordering::SeqCst));
    println!("  {} visits, {} coarse steps: energy off by {:.1e}, forces by {off:.1e}; {both} densities with gradients, {alone} alone, {slopes} matrices with slopes, {plain} without", got.iterations, report.coarse_steps, got.energy - want.energy);
    assert!((got.energy - want.energy).abs() < 1e-9 && off < 1e-7, "{:.1e} and {off:.1e}", got.energy - want.energy);
    // Exchange-correlation's and dispersion's densities at every visit, the coarse grid's
    // first, and the forces' own two; Coulomb's likewise, with its forces' two grids; the
    // first matrix on each of the full grids, and the nuclei's.
    assert_eq!([both, alone, slopes, plain], [2 * got.iterations + 3, got.iterations + 3, 2, 2]);
    // Asked for is not used: what is wrong must be felt.
    for (k, what) in ["densities with gradients", "densities alone", "matrices with slopes", "matrices without"].iter().enumerate() {
        let moved = (by(Some(k)).0.0.energy - want.energy).abs();
        println!("  {what} a thousandth out: energy moved by {moved:.1e}");
        assert!(moved > 1e-7, "{what} are asked for and not used: {moved:.1e}");
    }
    set_matrix_engine(None);
}
