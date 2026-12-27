//! A solve whose functions turn along the box's sides, with everything the card makes made
//! there, against the processor's.

use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::sampled::FACES;
use phys::electrons::linear::vdw_far::FarSpec;
use phys::electrons::linear::{solve_with_gradient, Coarse, CoarseGrid, Inverse, Periodic, Settings, Start};
use phys::electrons::molecule::Molecule;
use phys::electrons::vdw::NonlocalSpec;

#[test]
fn a_solve_with_functions_turning_is_the_processors() {
    let mut p = Molecule {
        z: vec![8, 1, 1],
        positions: vec![[1.0, 1.0, 1.0], [2.4, 2.1, 1.0], [-0.4 + 7.0, 2.1, 1.3]],
        charge: 0,
        unpaired: 0,
    }.problem(Functional::Rpw86XLdaC);
    p.without_primitives_below(0.3);
    (p.radial, p.theta) = (50, 10);
    p.nonlocal = Some(NonlocalSpec { far: Some(FarSpec::default()), ..NonlocalSpec::in_the_field(-1.887) });
    let settings = Settings {
        inverse: Inverse::WithoutRedundant(1e-8),
        grid_coulomb: Some(PoissonSpec { radial: 50, theta: 10, lmax: 6, matrix_radial: 50, ..PoissonSpec::default() }),
        coarse: Coarse::At(CoarseGrid { radial: 30, angular: 8, lmax: 4 }),
        periodic: Some(Periodic::new(Cell::of([7.0, 7.5, 6.5]), 1.5)),
        start: Start::Molecules,
        turns: FACES.to_vec(),
        ..Settings::default()
    };
    let (want, _, g) = solve_with_gradient(&p, 40, 1e-9, &settings);
    phys_gpu::install_images().unwrap_or_else(|e| panic!("this test needs a GPU: {e}"));
    phys_gpu::install_matrix().expect("as above");
    phys_gpu::install().expect("as above");
    println!("  {}", phys_gpu::install_forces().expect("a GPU with double precision"));
    let (got, _, h) = solve_with_gradient(&p, 40, 1e-9, &settings);
    let off = g.iter().flatten().zip(h.iter().flatten()).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
    println!("  {:.10} hartree, off by {:.1e}; forces off by {off:.1e}", want.energy, got.energy - want.energy);
    assert!(want.converged && got.converged && got.energy != want.energy);
    assert!((got.energy - want.energy).abs() < 1e-7 && off < 1e-5, "{:.1e} {off:.1e}", got.energy - want.energy);
}
