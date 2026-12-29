//! One atom with a stated number of electrons of each spin, on a generous
//! basis: `heavy_trace <z> <alpha> <beta> <lda|pbe>`. Whether it settles, in
//! how many iterations, and what its outer levels hold.
use phys::electrons::{atom::solve, functional::Functional};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let x: Vec<f64> = a[1..4].iter().map(|x| x.parse().unwrap()).collect();
    let set = |first: f64, top: f64, ratio: f64| -> Vec<f64> { (0..).map(|k| first * f64::powi(ratio, k)).take_while(|a| *a < top).collect() };
    let full = [set(0.017, 2e8, 2.0), set(0.025, 2e5, 2.0), set(0.017, 5e4, 2.0)];
    let t = std::time::Instant::now();
    let s = solve(x[0], x[1], x[2], &full, if a[4] == "pbe" { Functional::Pbe } else { Functional::Lda }, 500, 1e-10);
    let shell: Vec<String> = s.levels.iter().filter(|l| l.3 > 0.0 && l.2 > -1.0).map(|l| format!("{}{}:{:.5}@{:.6}", ["s", "p", "d"][l.0], ["+", "-"][l.1], l.3 * (2 * l.0 + 1) as f64, l.2)).collect();
    println!("{:?} settled={} in {} ({:.1} s) E={:.7} {}", &a[1..5], s.converged, s.iterations, t.elapsed().as_secs_f64(), s.energy, shell.join(" "));
}
