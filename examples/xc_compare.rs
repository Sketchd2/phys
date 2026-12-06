//! The previous exchange-correlation build (`scf::exchange_correlation_reference`)
//! against `linear::xc`'s with nothing screened (skip 1e-300), on the same density: whether they agree to
//! the bit, and how long each takes. `N` sets the number of waters (2).
//!
//! ```sh
//! cargo run --release --example xc_compare
//! N=1 valgrind --tool=callgrind target/release/examples/xc_compare
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::grid::molecular_pruned;
use phys::electrons::linalg::Matrix;
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::{exchange_correlation_reference, Batches};
use phys::electrons::linear::xc::exchange_correlation_screened;
use phys::pairs::Snapshot;
use std::time::Instant;
fn main() {
    let snap = Snapshot::load("runs/e8d/ewald/core_B7/bulk-water-298.snap", 3);
    let size: usize = std::env::var("N").ok().and_then(|v| v.parse().ok()).unwrap_or(2);
    let mols = snap.cluster(0, size);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let n = p.basis.size;
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let grid = molecular_pruned(&atoms, p.radial, p.theta, p.prune);
    let b = Batches::new(&p.basis, &grid);
    let mut d = Matrix::zeros(n);
    for i in 0..n { for j in 0..n { d.a[i * n + j] = 0.01 * (-((i as f64 - j as f64).abs()) / 20.0).exp(); } }
    for round in 0..2 {
        let t = Instant::now(); let (e0, a0, _) = exchange_correlation_reference(&p.basis, &b, p.functional, &d, &d); let t0 = t.elapsed().as_secs_f64();
        let t = Instant::now(); let (e1, a1, _, _) = exchange_correlation_screened(&p.basis, &b, p.functional, &d, &d, 1e-300); let t1 = t.elapsed().as_secs_f64();
        let worst = a0.a.iter().zip(&a1.a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        println!("round {round}: dense {t0:.2} s, new {t1:.2} s; energy {e0:.12} {e1:.12} same bits {}, matrix worst {worst:.1e}", e0 == e1);
    }
}
