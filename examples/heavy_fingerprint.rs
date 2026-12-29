//! Elements' derived bases to the last bit, a line each: run before and after a change
//! of the atom or of `derive`, to see whom it touched.
//!
//! ```sh
//! cargo run --profile fast --example heavy_fingerprint -- TOLERANCE Z...
//! ```
use phys::electrons::element::derive;
use phys::electrons::functional::Functional;
use std::hash::{Hash, Hasher};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let tolerance: f64 = a[0].parse().unwrap();
    for z in a[1..].iter().map(|z| z.parse::<u32>().unwrap()) {
        let mut b = derive(z, Functional::Pbe, tolerance);
        // How many atoms it took is not the basis.
        let took = std::mem::take(&mut b.evaluations);
        let mut h = std::collections::hash_map::DefaultHasher::new();
        format!("{b:?}").hash(&mut h);
        println!("{z} {:016x} energy {:.9} unpaired {} | {took} atoms", h.finish(), b.energy, b.unpaired);
    }
}
