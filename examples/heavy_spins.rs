//! What the radial atom does at each spin once d functions are there: whether it settles, where, and
//! which levels are filled. `derive` asks for the spin with s and p functions alone.
//!
//! ```sh
//! cargo run --profile fast --example heavy_spins -- Z
//! ```
use phys::electrons::atom::solve;
use phys::electrons::functional::Functional;

fn main() {
    let z: u32 = std::env::args().nth(1).unwrap().parse().unwrap();
    let zf = z as f64;
    // `derive`'s own starting ranges.
    let start = |l: usize| -> Vec<f64> { (0..((10.0 * zf * zf).ln() / 3f64.ln()).ceil() as i32 + 3).map(|k| 0.05 / (1 + l) as f64 * 3f64.powi(k)).collect() };
    for top in [1, 2] {
        let exps: Vec<Vec<f64>> = (0..=top).map(start).collect();
        let mut u = z % 2;
        while u <= 6 {
            let a = solve(zf, (zf + u as f64) / 2.0, (zf - u as f64) / 2.0, &exps, Functional::Pbe, 500, 1e-10);
            let names = ["s", "p", "d"];
            let mut said = String::new();
            for spin in 0..2 {
                // The last filled ones and the first empty one.
                let of: Vec<_> = a.levels.iter().filter(|l| l.1 == spin).collect();
                let full = of.iter().filter(|l| l.3 > 0.0).count();
                for l in &of[full.saturating_sub(3)..(full + 2).min(of.len())] {
                    said += &format!(" {}{:.4}x{:.2}", names[l.0], l.2, l.3 * (2 * l.0 + 1) as f64);
                }
                said += " |";
            }
            println!("Z {z} up to l {top} unpaired {u}: {:.6} settled {} in {};{said}", a.energy, a.converged, a.iterations);
            u += 2;
        }
    }
}
