//! How `electrons::linear::sparse::Sparse::mul` scales: banded symmetric
//! matrices whose elements decay away from the diagonal, as a nearsighted
//! system's do, at growing size with the same decay, against the dense product.
//! A linear-scaling product's time per block row stays flat as the size grows.
//!
//! ```sh
//! cargo run --release --example sparse_scaling
//! ```
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::sparse::{Layout, Sparse};

fn banded(n: usize, seed: u64) -> Matrix {
    let mut s = seed;
    let mut next = || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((s >> 11) as f64 / (1u64 << 53) as f64) - 0.5
    };
    let mut m = Matrix::zeros(n);
    let reach = 400usize; // beyond this the decay is below 1e-16
    for i in 0..n {
        for j in i.saturating_sub(reach)..=i {
            let v = if i == j { 2.0 + next() } else { next() * (-((i - j) as f64) / 12.0).exp() };
            m.a[i * n + j] = v;
            m.a[j * n + i] = v;
        }
    }
    m
}

fn main() {
    let block = 64;
    let filter = 1e-10;
    println!("block {block}, filter {filter:e}, threads {}", std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1));
    for n in [1024usize, 2048, 4096, 8192, 16384] {
        let layout = Layout::uniform(n, block);
        let m = banded(n, n as u64);
        let s = Sparse::from_dense(&m, &layout, filter);
        let t = std::time::Instant::now();
        let p = s.mul(&s, filter);
        let ts = t.elapsed().as_secs_f64();
        let dense = if n <= 4096 {
            let t = std::time::Instant::now();
            let d = m.mul(&m);
            let td = t.elapsed().as_secs_f64();
            let err = p.to_dense().a.iter().zip(&d.a).fold(0.0f64, |w, (x, y)| w.max((x - y).abs()));
            format!("dense {td:.3} s, largest difference {err:.1e}")
        } else {
            "dense not run".into()
        };
        println!("  n {n:>6}: sparse {ts:.3} s ({:.2} ms a block row), blocks stored {:.4}, {dense}", 1e3 * ts / layout.blocks() as f64, p.fill());
    }
}
