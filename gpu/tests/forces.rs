//! The card's sums for the forces against the processor's, both in double: water and
//! a density whose spins differ, in a box with every image; and the first density and
//! matrix of a solve, made by the same engine.

use phys::electrons::functional::Functional;
use phys::electrons::gradient::{nonlocal_gradient_on, set_force_engine, ForceEngine};
use phys::electrons::linalg::{DensityFactor, Matrix};
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, share_gradient, xc_gradient_on_grid, Cell};
use phys::electrons::linear::xc::{density_and_gradient, matrix_of_slopes};
use phys::electrons::molecule::Molecule;
use phys::electrons::vdw::{Nonlocal, NonlocalForces};
use phys_gpu::GpuForces;
use std::sync::Arc;

#[test]
fn the_cards_forces_are_the_processors() {
    // A chunk of a megabyte, for there to be many, one of the usual size holding all this grid.
    let card = Arc::new(GpuForces::with(true, Some(1 << 20)).unwrap_or_else(|e| panic!("this test needs a GPU with double precision: {e}")));
    println!("  {}", card.name());
    let mut p = Molecule {
        z: vec![8, 1, 1],
        positions: vec![[1.0, 1.0, 1.0], [2.4, 2.1, 1.0], [-0.4, 2.1, 1.3]],
        charge: 0,
        unpaired: 0,
    }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let cell = Cell::cubic(9.0).turning([true, true, false]);
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let owner: Vec<usize> = p.basis.shells.iter().map(|s| p.nuclei.iter().position(|(_, x)| *x == s.centre).expect("on a nucleus")).collect();
    let g = grid(&cell, &atoms, 30, 8, true);
    let (lo, hi) = extent(&g);
    let images = box_basis(&p.basis, &cell, lo, hi);
    let batches = box_batches(&images, &g);
    let n = p.basis.size;
    // Densities of a few columns: the free atoms' is of more than a quarter of so
    // small a basis, and would have no factor.
    let density = |r: usize| Matrix { n, a: (0..n * n).map(|k| (0..r).map(|e| {
        let c = |i: usize| 0.2 * (((i + 1) * (e + 2)) as f64 * 0.37).sin();
        c(k / n) * c(k % n)
    }).sum()).collect() };
    for (what, da, db) in [("equal spins", density(5), density(5)), ("unequal spins", density(18), density(4))] {
        let of = || xc_gradient_on_grid(&p.basis, &cell, &atoms, &owner, &g, &images.basis, &batches, Functional::Pbe, &da, &db, 1e-10);
        set_force_engine(None);
        let want = of();
        set_force_engine(Some(card.clone()));
        let got = of();
        set_force_engine(None);
        let off = want.iter().flatten().zip(got.iter().flatten()).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        let largest = want.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
        println!("  {what}: {} points, off by {off:.1e} of {largest:.1e}", g.points.len());
        // Not to the bit: were it, the card was not used.
        assert!(off > 0.0 && off < 1e-12 * largest, "{off:.1e} of {largest:.1e}");
    }

    // Dispersion's, for a made-up potential and pull: they come in only linearly.
    let d = density(5);
    let mut fowner = vec![0; n];
    for (i, s) in p.basis.shells.iter().enumerate() {
        fowner[p.basis.offsets[i]..p.basis.offsets[i] + s.size()].fill(owner[i]);
    }
    let dens = density_and_gradient(&images.basis, &batches, &d, g.points.len());
    let some = |a: f64, b: f64| g.points.iter().map(|x| a * (b * x[0] + 0.3 * x[1] - 0.2 * x[2]).sin()).collect::<Vec<f64>>();
    let forces = NonlocalForces {
        nl: Nonlocal { energy: 0.0, v_n: some(0.1, 0.7), v_g2: some(0.02, 0.5) },
        de_dw: some(0.05, 0.4),
        de_dr: g.points.iter().map(|x| [1e-4 * x[0], -2e-4 * x[1], 1e-4 * x[2].sin()]).collect(),
    };
    let places: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(a.0)).collect();
    let of = || nonlocal_gradient_on(&images.basis, &batches, &g, atoms.len(), &fowner, &d, &dens, &forces, &|own, x| share_gradient(&cell, &places, own, x));
    let want = of();
    set_force_engine(Some(card.clone()));
    let got = of();
    set_force_engine(None);
    let off = want.iter().flatten().zip(got.iter().flatten()).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
    let largest = want.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
    println!("  dispersion's: off by {off:.1e} of {largest:.1e}");
    assert!(off > 0.0 && off < 1e-12 * largest, "{off:.1e} of {largest:.1e}");

    // A solve's first density and first matrices.
    let l = DensityFactor::of(&d, 1e-10).expect("five columns");
    let mut on = card.prepare(&images.basis, &batches, n).expect("the card takes it");
    let mut alone = card.prepare_alone(&images.basis, &batches, n).expect("the card takes it");
    let at = on.density(&l.rows(&(0..n).collect::<Vec<_>>()), l.r, g.points.len()).expect("few columns");
    let want = density_and_gradient(&images.basis, &batches, &d, g.points.len());
    let off = |a: &mut dyn Iterator<Item = (f64, f64)>| a.fold((0.0f64, 0.0f64), |m, (x, y)| (m.0.max((x - y).abs()), m.1.max(x.abs())));
    let (worst, largest) = off(&mut want.iter().enumerate().flat_map(|(i, (x, g))| [(*x, at[0][i]), (g[0], at[1][i]), (g[1], at[2][i]), (g[2], at[3][i])]));
    println!("  the density: off by {worst:.1e} of {largest:.1e}");
    assert!(worst > 0.0 && worst < 1e-12 * largest, "{worst:.1e} of {largest:.1e}");
    let made = |f: &dyn Fn([f64; 3]) -> f64| g.points.iter().zip(&g.weights).map(|(x, w)| w * f(*x)).collect::<Vec<f64>>();
    let s = [made(&|x| (0.7 * x[0] + 0.2 * x[1]).sin()), made(&|x| 0.3 * (0.5 * x[2]).cos()), made(&|x| 0.2 * (0.4 * x[0]).sin()), made(&|x| 0.1 * (0.9 * x[1]).cos())];
    for gradient in [true, false] {
        let want = matrix_of_slopes(&images.basis, &batches, &s, n, gradient);
        // A grid made ready without slopes makes the matrix that wants none.
        assert!(on.matrix(&s, false).is_none());
        let got = if gradient { on.matrix(&s, true) } else { alone.matrix(&s, false) }.expect("the card makes it");
        let (worst, largest) = off(&mut want.a.iter().copied().zip(got.a.iter().copied()));
        println!("  the matrix, gradient {gradient}: off by {worst:.1e} of {largest:.1e}");
        assert!(worst > 0.0 && worst < 1e-12 * largest, "{worst:.1e} of {largest:.1e}");
    }
}
