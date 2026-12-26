//! The card's sums over atoms' images against the processor's in double: two waters
//! in a box, the potential at every point, the energy and the electrostatic forces.

use phys::electrons::functional::Functional;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{BoxCoulomb, BoxSpec};
use phys::electrons::linear::images::{set_image_engine, ImageEngine, Pulled, Reached};
use phys::electrons::linear::periodic::{grid, overlap_kinetic, Cell};
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::molecule::Molecule;
use phys_gpu::GpuImages;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// The card, counting what it did: an engine that declines everything would pass
/// for an exact one.
struct Counted(GpuImages, AtomicUsize);

impl ImageEngine for Counted {
    fn potential(&self, at: &Reached) -> Option<Vec<f64>> {
        self.0.potential(at).inspect(|_| {
            self.1.fetch_add(1, Ordering::SeqCst);
        })
    }

    fn pulled(&self, at: &Reached, weights: &[f64]) -> Option<Pulled> {
        self.0.pulled(at, weights).inspect(|_| {
            self.1.fetch_add(1, Ordering::SeqCst);
        })
    }

    fn name(&self) -> &str {
        self.0.name()
    }
}

#[test]
fn the_cards_images_are_the_processors_to_single_precision() {
    let clock = std::time::Instant::now();
    let gpu = GpuImages::new().unwrap_or_else(|e| panic!("this test needs a GPU: {e}"));
    println!("  {}", gpu.name());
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
    let owner: Vec<usize> = p.basis.shells.iter().map(|s| p.nuclei.iter().position(|(_, x)| (0..3).all(|k| (x[k] - s.centre[k]).abs() < 1e-10)).expect("every shell sits on a nucleus")).collect();
    let spec = PoissonSpec { radial: 30, theta: 8, lmax: 12, matrix_radial: 20, ..PoissonSpec::default() };
    let c = BoxCoulomb::new(&p.basis, cell, &atoms, &charges, grid(&cell, &atoms, spec.matrix_radial, 8, true), BoxSpec::new(spec, 1.5));
    // The free atoms' density, with something added that is not round about them,
    // made to hold twenty electrons.
    let n = p.basis.size;
    let s = overlap_kinetic(&p.basis, &cell).0;
    let guess = &p.guess.as_ref().expect("a guess").0;
    let mut d = Matrix { n, a: guess.a.iter().map(|x| 2.0 * x).collect() };
    for i in 0..n {
        for j in 0..n {
            d.a[i * n + j] += 0.002 * ((i + j) as f64).cos() / (1.0 + i.abs_diff(j) as f64);
        }
    }
    let by = 20.0 / d.dot(&s);
    d.a.iter_mut().for_each(|x| *x *= by);
    println!("  set up in {:.1} s", clock.elapsed().as_secs_f64());
    let (v, _) = c.potential_of(&d);
    let (_, e) = c.build(&d);
    let g = c.gradient(&p.basis, &d, &owner);
    println!("  the processor by {:.1} s", clock.elapsed().as_secs_f64());
    let card = Arc::new(Counted(gpu, AtomicUsize::new(0)));
    set_image_engine(Some(card.clone()));
    let (v1, _) = c.potential_of(&d);
    let (_, e1) = c.build(&d);
    let g1 = c.gradient(&p.basis, &d, &owner);
    set_image_engine(None);
    assert_eq!(card.1.load(Ordering::SeqCst), 3, "the card did all three");
    let off = v.iter().zip(&v1).fold(0.0f64, |w, (a, b)| w.max((a - b).abs()));
    let rms = (v.iter().zip(&v1).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / v.len() as f64).sqrt();
    let forces = g.iter().flatten().zip(g1.iter().flatten()).fold(0.0f64, |w, (a, b)| w.max((a - b).abs()));
    println!("  {} points: the potential off by {off:.1e} at most, {rms:.1e} rms; the energy {e:.6} by {:.1e}; the forces by {forces:.1e}", v.len(), e1 - e);
    assert!(rms < 5e-7, "{rms:.1e}");
    assert!((e1 - e).abs() < 5e-7, "{:.1e}", e1 - e);
    assert!(forces < 5e-7, "{forces:.1e}");
}
