//! Probe: the engine's water basis, shell by shell (primitives and smallest exponent).
use phys::electrons::functional::Functional;
use phys::electrons::molecule::Molecule;
fn main() {
    let p = Molecule { z: vec![8, 1, 1], positions: vec![[0.0, 0.0, 0.0], [0.0, 1.43, 1.1], [0.0, -1.43, 1.1]], charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let mut counts = std::collections::BTreeMap::new();
    for sh in &p.basis.shells {
        *counts.entry(sh.exponents.len()).or_insert(0) += 1;
    }
    let mut ex: Vec<f64> = p.basis.shells.iter().map(|s| s.exponents.iter().cloned().fold(f64::INFINITY, f64::min)).collect();
    ex.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!("shells {} functions {}; primitives per shell -> count {:?}; smallest exponents {:?}", p.basis.shells.len(), p.basis.size, counts, &ex[..12.min(ex.len())]);
}
