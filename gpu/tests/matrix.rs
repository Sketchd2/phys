//! The card's matrices of changes against the processor's in double: two waters
//! in a box, every image, with and without a gradient.

use phys::electrons::functional::Functional;
use phys::electrons::linear::follow::MatrixEngine;
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, Cell};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::xc::{density_and_gradient, matrix_of_slopes};
use phys::electrons::molecule::Molecule;
use phys_gpu::GpuMatrices;

#[test]
fn the_cards_matrix_is_the_processors_to_single_precision() {
    // Room for a fifth of the grid at once: several chunks, whose sums meet.
    let gpu = GpuMatrices::with_room(12 << 20).unwrap_or_else(|e| panic!("this test needs a GPU: {e}"));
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

/// A density at every point of the box's grid from its factor, and a change of one,
/// against the processor's in single precision and the whole density in double.
#[test]
fn the_cards_density_is_the_processors_to_single_precision() {
    let gpu = GpuMatrices::with_room(2 << 20).unwrap_or_else(|e| panic!("this test needs a GPU: {e}"));
    let mut p = Molecule {
        z: vec![8, 1, 1],
        positions: vec![[1.0, 1.0, 1.0], [2.4, 2.1, 1.0], [-0.4, 2.1, 1.0]],
        charge: 0,
        unpaired: 0,
    }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let cell = Cell::cubic(9.0);
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let g = grid(&cell, &atoms, 20, 6, true);
    let (lo, hi) = extent(&g);
    let images = box_basis(&p.basis, &cell, lo, hi);
    let batches = box_batches(&images, &g);
    let (n, points) = (p.basis.size, g.points.len());
    let mut card = gpu.prepare(&images.basis, &batches, n).expect("the card takes it");
    // Eleven columns: more than the eight taken together, and not a multiple.
    let r = 11;
    let now: Vec<f64> = (0..n * r).map(|k| 0.2 * ((k / r + 1) as f64 * (k % r + 2) as f64 * 0.37).sin()).collect();
    let was: Vec<f64> = now.iter().enumerate().map(|(k, x)| x + 1e-4 * (k as f64 * 0.7).cos()).collect();
    let whole = |l: &[f64]| density_and_gradient(&images.basis, &batches, &Matrix { n, a: (0..n * n).map(|k| (0..r).map(|e| l[k / n * r + e] * l[k % n * r + e]).sum()).collect() }, points);
    let (new, old) = (whole(&now), whole(&was));
    // The same from what the card is given, in double: each batch from its own middle, the
    // positions, primitives and factor to single precision.
    let given = |a: &[f64], b: &[f64]| {
        let [a, b] = [a, b].map(|l| l.iter().map(|x| *x as f32 as f64).collect::<Vec<f64>>());
        let d = Matrix { n, a: (0..n * n).map(|k| (0..r).map(|e| 0.5 * (a[k / n * r + e] * b[k % n * r + e] + b[k / n * r + e] * a[k % n * r + e])).sum()).collect() };
        let mut all = vec![(0.0, [0.0; 3]); points];
        for b in 0..batches.batches.len() {
            let pts = &batches.batches[b].0;
            let middle: [f64; 3] = std::array::from_fn(|e| pts.iter().map(|p| p[e]).sum::<f64>() / pts.len() as f64);
            let near = |x: [f64; 3]| -> [f64; 3] { std::array::from_fn(|e| (x[e] - middle[e]) as f32 as f64) };
            let (mut basis, mut one) = (images.basis.clone(), batches.clone());
            for s in &mut basis.shells {
                s.centre = near(s.centre);
                s.exponents.iter_mut().chain(&mut s.coefficients).for_each(|x| *x = *x as f32 as f64);
            }
            one.batches.iter_mut().enumerate().filter(|(k, _)| *k != b).for_each(|(_, x)| {
                x.2.clear();
                x.3.clear();
            });
            one.batches[b].0.iter_mut().for_each(|p| *p = near(*p));
            let at = density_and_gradient(&basis, &one, &d, points);
            batches.points_of(b).iter().for_each(|&i| all[i] = at[i]);
        }
        all
    };
    let by = |f: fn(f64, f64) -> f64| now.iter().zip(&was).map(|(x, y)| f(*x, *y)).collect::<Vec<f64>>();
    for change in [false, true] {
        let (a, b) = if change { (by(|x, y| x - y), by(|x, y| x + y)) } else { (now.clone(), now.clone()) };
        let got = card.density(&a, &b, r, points).expect("the card makes densities");
        let given = given(&a, &b);
        let four = |x: &(f64, [f64; 3])| [x.0, x.1[0], x.1[1], x.1[2]];
        for c in 0..4 {
            let want: Vec<f64> = new.iter().zip(&old).map(|(x, y)| if change { four(x)[c] - four(y)[c] } else { four(x)[c] }).collect();
            let given: Vec<f64> = given.iter().map(|x| four(x)[c]).collect();
            let size = want.iter().map(|x| x * x).sum::<f64>().sqrt();
            let apart = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt() / size;
            let (off, made, from) = (apart(&want, &got[c]), apart(&given, &got[c]), apart(&want, &given));
            println!("  change {change}, {c}: {points} points, rms {off:.1e} of it: {made:.1e} the card's arithmetic, {from:.1e} what it is given");
            // A point 0.003 bohr from a nucleus, where the gradient is largest, is held to 1e-7
            // of that far or worse: how near the grid's nearest points come sets the second.
            assert!(size > 0.0 && made < 1e-6 && from < 1e-5, "{made:.1e} {from:.1e}");
        }
    }
}
