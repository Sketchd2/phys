//! Why `element::derive` leaves iron and nickel without d electrons: the
//! atom solved on a fixed generous basis, with and without d functions, at
//! each number of unpaired electrons. `heavy_spin <z>`.
use phys::electrons::{atom::solve, functional::Functional};

fn main() {
    let z: u32 = std::env::args().nth(1).unwrap().parse().unwrap();
    let n = z as f64;
    let set = |first: f64, top: f64, ratio: f64| -> Vec<f64> { (0..).map(|k| first * f64::powi(ratio, k)).take_while(|a| *a < top).collect() };
    let full = [set(0.017, 2e7, 2.0), set(0.025, 2e5, 2.0), set(0.03, 6e3, 2.0)];
    for lmax in [2, 3] {
        let mut u = z % 2;
        while u <= 6 {
            for iterations in [30, 100, 500] {
                let s = solve(n, (n + u as f64) / 2.0, (n - u as f64) / 2.0, &full[..lmax], Functional::Lda, iterations, 1e-10);
                let shell: Vec<String> = s.levels.iter().filter(|l| l.3 > 0.0 && l.2 > -2.0).map(|l| format!("{}{}:{:.2}@{:.3}", ["s", "p", "d"][l.0], ["+", "-"][l.1], l.3 * (2 * l.0 + 1) as f64, l.2)).collect();
                println!("Z={z} l<{lmax} unpaired={u} converged={} in {} E={:.5} {}", s.converged, s.iterations, s.energy, shell.join(" "));
                if s.converged { break; }
            }
            u += 2;
        }
    }
}
