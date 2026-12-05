//! A molecule's basis and auxiliary set broken down by atom and angular momentum.
use phys::electrons::functional::Functional;
use phys::electrons::molecule::Molecule;
fn main() {
    let mol = Molecule { z: vec![8, 1, 1], positions: vec![[0.0, 0.0, 0.0], [0.0, 1.43, 1.1], [0.0, -1.43, 1.1]], charge: 0, unpaired: 0 };
    let p = mol.problem(Functional::Pbe);
    for (label, basis) in [("basis", &p.basis), ("auxiliary", p.auxiliary.as_ref().unwrap())] {
        println!("{label}: {} functions", basis.size);
        for (a, (_, c)) in p.nuclei.iter().enumerate() {
            let shells: Vec<_> = basis.shells.iter().filter(|s| s.centre == *c).collect();
            let total: usize = shells.iter().map(|s| s.size()).sum();
            println!("  atom {a} ({}): {} shells, {total} functions", if a == 0 { "O" } else { "H" }, shells.len());
            for l in 0..=6 {
                let at: Vec<_> = shells.iter().filter(|s| s.l == l).collect();
                if at.is_empty() { continue; }
                let exps: Vec<String> = at.iter().map(|s| if s.exponents.len() == 1 { format!("{:.3}", s.exponents[0]) } else { format!("[{} prims {:.1}..{:.3}]", s.exponents.len(), s.exponents.iter().cloned().fold(0.0, f64::max), s.exponents.iter().cloned().fold(f64::INFINITY, f64::min)) }).collect();
                println!("    l={l} ({}): {} shells x {} = {} functions; exponents {}", ["s","p","d","f","g","h","i"][l], at.len(), at[0].size(), at.len() * at[0].size(), exps.join(" "));
            }
        }
    }
}
