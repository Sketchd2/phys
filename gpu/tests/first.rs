//! The electrostatic forces' functions on the grids, made on the card, against the
//! processor's: two waters in a box with every image, in chunks of several sizes; and an
//! engine that gives up part of the way.

use phys::electrons::basis::Basis;
use phys::electrons::functional::Functional;
use phys::electrons::gradient::{set_force_engine, ForceEngine, Moving, PointForces};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{BoxCoulomb, BoxSpec};
use phys::electrons::linear::periodic::{grid, overlap_kinetic, Cell};
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::xc::AtPoints;
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::Batches;
use phys_gpu::GpuForces;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// The card, counting what it did (one that declines everything would pass for an exact
/// one), and declining after the first so many.
struct Counted {
    card: GpuForces,
    did: Arc<AtomicUsize>,
    most: usize,
}

struct On(Box<dyn PointForces + Send>, Arc<AtomicUsize>, usize);

impl ForceEngine for Counted {
    fn prepare(&self, _: &Basis, _: &Batches, _: usize) -> Option<Box<dyn PointForces>> {
        unreachable!("the electrostatics want neither the density's gradient nor second derivatives")
    }

    fn prepare_alone(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointForces + Send>> {
        Some(Box::new(On(self.card.prepare_alone(basis, batches, n)?, self.did.clone(), self.most)))
    }

    fn name(&self) -> &str {
        self.card.name()
    }
}

impl On {
    fn may(&self) -> Option<()> {
        (self.1.fetch_add(1, Ordering::SeqCst) < self.2).then_some(())
    }
}

impl PointForces for On {
    fn density(&mut self, _: &[f64], _: usize, _: usize) -> Option<AtPoints> {
        None
    }

    fn moving(&mut self, _: &[f64], _: usize, _: &AtPoints) -> Option<Moving> {
        None
    }

    fn density_alone(&mut self, l: &[f64], r: usize, points: usize) -> Option<Vec<f64>> {
        self.may()?;
        self.0.density_alone(l, r, points)
    }

    fn moving_by_density(&mut self, l: &[f64], r: usize, v: &[f64]) -> Option<Moving> {
        self.may()?;
        self.0.moving_by_density(l, r, v)
    }
}

#[test]
fn the_cards_electrostatic_forces_are_the_processors() {
    let mut p = Molecule {
        z: vec![8, 1, 1, 8, 1, 1],
        positions: vec![[1.0, 1.0, 1.0], [2.4, 2.1, 1.0], [-0.4, 2.1, 1.0], [6.1, 5.0, 4.0], [7.5, 6.1, 4.0], [4.7, 6.1, 4.3]],
        charge: 0,
        unpaired: 0,
    }.problem(Functional::Pbe);
    p.without_primitives_below(0.3);
    let cell = Cell { lengths: [8.0, 9.0, 8.5] };
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let charges: Vec<f64> = p.nuclei.iter().map(|x| x.0).collect();
    let owner: Vec<usize> = p.basis.shells.iter().map(|s| p.nuclei.iter().position(|(_, x)| *x == s.centre).expect("on a nucleus")).collect();
    let spec = PoissonSpec { radial: 30, theta: 8, lmax: 12, matrix_radial: 20, ..PoissonSpec::default() };
    let c = BoxCoulomb::new(&p.basis, cell, &atoms, &charges, grid(&cell, &atoms, spec.matrix_radial, 8, true), BoxSpec::new(spec, 1.5));
    // Ten columns, twenty electrons.
    let n = p.basis.size;
    let of = |i: usize, e: usize| (((i + 1) * (e + 2)) as f64 * 0.37).sin();
    let mut d = Matrix { n, a: (0..n * n).map(|k| (0..10).map(|e| of(k / n, e) * of(k % n, e)).sum()).collect() };
    let by = 20.0 / d.dot(&overlap_kinetic(&p.basis, &cell).0);
    d.a.iter_mut().for_each(|x| *x *= by);
    set_force_engine(None);
    let want = c.gradient(&p.basis, &d, &owner);
    let largest = want.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
    let off = |engine: Counted| {
        set_force_engine(Some(Arc::new(engine)));
        let got = c.gradient(&p.basis, &d, &owner);
        set_force_engine(None);
        want.iter().flatten().zip(got.iter().flatten()).fold(0.0f64, |m, (x, y)| m.max((x - y).abs())) / largest
    };
    // Its own chunks, which take either grid whole here, and two smaller.
    for room in [None, Some(1 << 21), Some(1 << 19)] {
        let card = GpuForces::with(true, room).unwrap_or_else(|e| panic!("this test needs a GPU with double precision: {e}"));
        let did = Arc::new(AtomicUsize::new(0));
        let off = off(Counted { card, did: did.clone(), most: usize::MAX });
        println!("  a chunk in {room:?} bytes: off by {off:.1e} of {largest:.1e} Ha/bohr");
        assert_eq!(did.load(Ordering::SeqCst), 4, "both grids' densities and both grids' functions moving");
        assert!(off > 0.0 && off < 1e-12, "{room:?}: {off:.1e}");
    }
    // What it declines the processor does.
    for most in 0..4 {
        let off = off(Counted { card: GpuForces::new().expect("as above"), did: Arc::default(), most });
        println!("  after {most} of four: off by {off:.1e}");
        assert!(off < 1e-12, "after {most}: {off:.1e}");
    }
}
