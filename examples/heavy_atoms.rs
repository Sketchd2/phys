//! The free atom as `element::derive` leaves it, for the heavy-element checks
//! (`runs/e8f/heavy/relativity.md`): `heavy_atoms <z> <lda|pbe>`.
use phys::electrons::{atom::solve, element::derive, functional::Functional};
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let z: u32 = a[1].parse().unwrap();
    let f = if a[2] == "pbe" { Functional::Pbe } else { Functional::Lda };
    let t = Instant::now();
    let b = derive(z, f, 1e-4);
    println!("Z={z} {} E={:.6} unpaired={} evals={} {:.0}s contraction_error={:.1e}", a[2], b.energy, b.unpaired, b.evaluations, t.elapsed().as_secs_f64(), b.contraction_error);
    for (l, e) in &b.shells {
        println!("  l={l} n={} {:.4e} .. {:.4e} ratio {:.3}", e.len(), e[0], e[e.len() - 1], e[1] / e[0]);
    }
    let contracted: usize = b.contracted.iter().map(|c| 2 * c.0 + 1).sum();
    let free: usize = b.free.iter().chain(&b.polarisation).map(|c| c.1.len() * (2 * c.0 + 1)).sum();
    println!("  functions in a molecule: {contracted} contracted + {free} free = {}", contracted + free);
    println!("  free {:?} polarisation {:?}", b.free.iter().map(|x| (x.0, x.1.len())).collect::<Vec<_>>(), b.polarisation.iter().map(|x| (x.0, x.1.len())).collect::<Vec<_>>());
    let ex: Vec<Vec<f64>> = b.shells.iter().take_while(|s| b.free.iter().any(|x| x.0 == s.0)).map(|s| s.1.clone()).collect();
    let (n, u) = (z as f64, b.unpaired as f64);
    let s = solve(n, (n + u) / 2.0, (n - u) / 2.0, &ex, f, 500, 1e-10);
    for (l, spin, e, occ) in &s.levels {
        if *occ > 0.0 {
            println!("  l={l} spin={spin} e={e:.6} electrons={:.3}", occ * (2 * l + 1) as f64);
        }
    }
    println!("  converged={} in {}", s.converged, s.iterations);
}
