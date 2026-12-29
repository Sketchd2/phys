//! An element's derived basis, described: how many functions it brings, the ends of
//! each angular momentum's exponents, and what a cut of the diffuse ones leaves.
//!
//! ```sh
//! cargo run --profile fast --example heavy_functions -- Z TOLERANCE
//! ```
#[path = "heavy/common.rs"]
mod common;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (z, tol): (u32, f64) = (a[0].parse().unwrap(), a[1].parse().unwrap());
    let clock = std::time::Instant::now();
    let b = common::basis_of(z, tol);
    println!("Z {z}: energy {:.6}, unpaired {}, {} atoms solved, contraction error {:.1e}, {:.0} s", b.energy, b.unpaired, b.evaluations, b.contraction_error, clock.elapsed().as_secs_f64());
    for (l, e) in &b.shells {
        println!("  l {l}: {} primitives, {:.4} to {:.3e}", e.len(), e[0], e[e.len() - 1]);
    }
    for ((l, t), o) in b.contracted.iter().zip(&b.occupation) {
        println!("  contracted l {l}, {} primitives, electrons {:.3} {:.3}", t.len(), o.0, o.1);
    }
    println!("  free {:?}\n  polarisation {:?}", b.free, b.polarisation);
    let whole = phys::electrons::basis::Basis::new(b.shells_at([0.0; 3]));
    for cut in [0.0, 0.03, 0.05, 0.1, 0.15, 0.2] {
        let c = whole.without_below(cut);
        println!("  cut {cut}: {} functions in {} shells", c.size, c.shells.len());
    }
}
