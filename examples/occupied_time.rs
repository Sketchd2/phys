//! The matrix work of a solve, taken apart, on matrices a solve wrote out:
//! `DIR/s.bin`, `DIR/f00.bin` ... (little-endian doubles), `DIR/offsets.txt`.
//!
//! ```sh
//! cargo run --release --example occupied_time -- DIR
//! cargo run --release --example occupied_time -- 3699   # the kinds of work alone, at an order
//! ```
use phys::electrons::linalg::{eigh, positive_definite, product_nt_shared, transpose, Matrix};
use phys::electrons::linear::occupied::{Following, Metric};
use phys::electrons::linear::sparse::{Layout, Sparse};
use std::time::Instant;

fn read(path: String) -> Option<Matrix> {
    let a: Vec<f64> = std::fs::read(path).ok()?.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().expect("eight"))).collect();
    Some(Matrix { n: (a.len() as f64).sqrt() as usize, a })
}

fn times(a: &Matrix, b: &Matrix) -> Matrix {
    let n = a.n;
    let (mut bt, mut out) = (vec![0.0; n * n], Matrix::zeros(n));
    transpose(&b.a, n, n, &mut bt);
    product_nt_shared(&a.a, &bt, n, n, n, &mut out.a);
    out
}

fn main() {
    let dir = std::env::args().nth(1).expect("a directory");
    if let Ok(n) = dir.parse::<usize>() {
        let mut m = Matrix { n, a: (0..n * n).map(|k| (k / n, k % n)).map(|(i, j)| ((i.max(j) * 7919 + i.min(j) * 104_729) as f64 * 0.37).sin()).collect() };
        let timed = |name: &str, f: &mut dyn FnMut()| {
            let clock = Instant::now();
            f();
            println!("{n}: {name} {:.3} s", clock.elapsed().as_secs_f64());
        };
        let mut out = vec![0.0; n * n];
        timed("a whole product", &mut || product_nt_shared(&m.a, &m.a, n, n, n, &mut out));
        timed("a product by a twenty-seventh", &mut || product_nt_shared(&m.a, &m.a, n, n / 27, n, &mut out));
        timed("levels and vectors", &mut || out = eigh(&m).1.a);
        (0..n).for_each(|i| m.a[i * n + i] += n as f64);
        timed("whether positive definite", &mut || assert!(positive_definite(&mut m.a, n)));
        return;
    }
    let s = read(format!("{dir}/s.bin")).expect("the overlap");
    let n = s.n;
    let count: f64 = std::fs::read_to_string(format!("{dir}/offsets.txt")).expect("the count").split(' ').next().expect("a word").parse().expect("a number");
    let r = count as usize;
    let clock = Instant::now();
    let (values, vectors) = eigh(&s);
    println!("{n} functions, {r} orbitals; the overlap's levels {:.3} s", clock.elapsed().as_secs_f64());
    let first = values.iter().take_while(|v| **v < 1e-8).count();
    let part = |of: std::ops::Range<usize>, by: &dyn Fn(f64) -> f64| -> Vec<f64> { (0..n).flat_map(|i| of.clone().map(move |k| (i, k))).map(|(i, k)| vectors.a[i * n + k] * by(values[k])).collect() };
    let v = part(first..n, &|x| x.powf(-0.25));
    let mut z = Matrix::zeros(n);
    let clock = Instant::now();
    product_nt_shared(&v, &v, n, n, n - first, &mut z.a);
    println!("one whole product {:.3} s", clock.elapsed().as_secs_f64());
    let z = Sparse::from_dense(&z, &Layout::uniform(n, 100), 0.0);
    let out = part(0..first, &|_| 1.0);
    let metric = Metric { overlap: &s, factor: &z, out: (first > 0).then_some(&out[..]) };
    let mut following = Following::default();
    let mut all = 0.0;
    for k in 0.. {
        let Some(f) = read(format!("{dir}/f{k:02}.bin")) else { break };
        let clock = Instant::now();
        let found = following.lowest(&f, &metric, r, 0);
        let took = clock.elapsed().as_secs_f64();
        let (d, w) = found.densities();
        let both = clock.elapsed().as_secs_f64();
        all += both;
        let ds = times(&d, &s);
        let dsd = times(&ds, &d);
        let far = |a: &Matrix, b: &Matrix| a.a.iter().zip(&b.a).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        let electrons: f64 = (0..n).map(|i| ds.a[i * n + i]).sum();
        let alone = Following::default().lowest(&f, &metric, r, 0);
        let (d0, w0) = alone.densities();
        let change = |a: &Matrix, b: &Matrix| times(&times(&s, &Matrix { n, a: a.a.iter().zip(&b.a).map(|(x, y)| x - y).collect() }), &s).a.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        println!(
            "{k:2}: {} steps, whole {}, left {:.1e}, gap {:?}; {took:.3} s and densities {:.3}; DSD-D {:.1e}, electrons off {:.1e}; from nothing: S (density) S {:.1e} off, weighted {:.1e}, levels' sum {:.1e}, {} steps",
            found.steps, found.whole, found.left, found.gap, both - took, far(&dsd, &d), electrons - count, change(&d, &d0), change(&w, &w0),
            found.levels.iter().sum::<f64>() - alone.levels.iter().sum::<f64>(), alone.steps
        );
    }
    println!("{all:.2} s for them all");
}
