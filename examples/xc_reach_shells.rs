//! One water's basis, shell by shell: angular momentum, smallest exponent, and the
//! distance beyond which the shell's value-and-gradient bound (as `scf::Batches`
//! screens) stays under 1e-8 and 1e-4. Companion to `xc_reach`.
use phys::electrons::functional::Functional;
use phys::electrons::molecule::Molecule;

fn bound(l: usize, a: f64, c: f64, d: f64) -> f64 {
    let peak = if l == 0 { 0.0 } else { (l as f64 / (2.0 * a)).sqrt() };
    let r = d.max(peak);
    c.abs() * r.powi(l as i32) * (-a * r * r).exp() * (1.0 + 2.0 * a * r + l as f64 / r.max(1e-12))
}

fn main() {
    let p = Molecule { z: vec![8, 1, 1], positions: vec![[0.0, 0.0, 0.0], [1.43, 1.1, 0.0], [-1.43, 1.1, 0.0]], charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    for (i, sh) in p.basis.shells.iter().enumerate() {
        let amin = sh.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
        let reach = |tau: f64| {
            let mut d = 0.0;
            while d < 200.0 && sh.exponents.iter().zip(&sh.coefficients).map(|(a, c)| bound(sh.l, *a, *c, d)).sum::<f64>() > tau {
                d += 0.1;
            }
            d
        };
        let atom = if sh.centre == [0.0, 0.0, 0.0] { "O" } else { "H" };
        println!("shell {i:2} {atom} l {} functions {} smallest exponent {:.4} reach 1e-8: {:.1} bohr, 1e-4: {:.1} bohr", sh.l, sh.size(), amin, reach(1e-8), reach(1e-4));
    }
}
