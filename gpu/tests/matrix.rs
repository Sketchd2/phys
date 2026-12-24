//! The card's matrices of changes against the processor's in double: two waters
//! in a box, every image, with and without a gradient.

use phys::electrons::functional::Functional;
use phys::electrons::linear::follow::MatrixEngine;
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, Cell};
use phys::electrons::linear::xc::matrix_of_slopes;
use phys::electrons::molecule::Molecule;
use phys_gpu::GpuMatrices;

#[test]
fn the_cards_matrix_is_the_processors_to_single_precision() {
    let gpu = GpuMatrices::new().unwrap_or_else(|e| panic!("this test needs a GPU: {e}"));
    println!("  {}", gpu.name());
    let mut p = Molecule {
        z: vec![8, 1, 1, 8, 1, 1],
        positions: vec![[1.0, 1.0, 1.0], [2.4, 2.1, 1.0], [-0.4, 2.1, 1.0], [6.1, 5.0, 4.0], [7.5, 6.1, 4.0], [4.7, 6.1, 4.3]],
        charge: 0,
        unpaired: 0,
    }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let cell = Cell::cubic(11.75);
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let g = grid(&cell, &atoms, 30, 8, true);
    let (lo, hi) = extent(&g);
    let images = box_basis(&p.basis, &cell, lo, hi);
    let batches = box_batches(&images, &g);
    let n = p.basis.size;
    let mut card = gpu.prepare(&images.basis, &batches, n).expect("the card takes it");
    // Weighted slopes of a made-up potential, smooth and of both signs.
    let at = |f: &dyn Fn([f64; 3]) -> f64| g.points.iter().zip(&g.weights).map(|(x, w)| w * f(*x)).collect::<Vec<f64>>();
    let s = [at(&|x| (0.7 * x[0] + 0.2 * x[1]).sin()), at(&|x| 0.3 * (0.5 * x[2]).cos()), at(&|x| 0.2 * (0.4 * x[0]).sin()), at(&|x| 0.1 * (0.9 * x[1]).cos())];
    for gradient in [false, true, true] {
        let want = matrix_of_slopes(&images.basis, &batches, &s, n, gradient);
        let got = card.matrix(&s, gradient);
        // Each element against what its functions alone would give.
        let mut worst = 0.0f64;
        for i in 0..n {
            for j in 0..n {
                let scale = (want.a[i * n + i].abs() * want.a[j * n + j].abs()).sqrt().max(want.a[i * n + j].abs()).max(1e-3);
                worst = worst.max((want.a[i * n + j] - got.a[i * n + j]).abs() / scale);
            }
        }
        let rms = (want.a.iter().zip(&got.a).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / want.a.iter().map(|a| a * a).sum::<f64>()).sqrt();
        println!("  gradient {gradient}: {} points, order {n}, rms {rms:.1e} of the matrix, worst element {worst:.1e}", g.points.len());
        assert!(rms < 1e-6, "{rms:.1e}");
        assert!(worst < 1e-3, "{worst:.1e}");
    }
}
