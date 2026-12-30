//! The linear solver's options against each other and the dense solver on a
//! cluster of waters (the test basis of `tests/electrons.rs`, 42 functions a
//! molecule, with a plain fitted Coulomb so the exact repulsion's memory, 13 GB at
//! eight waters, is not needed) set on a cubic lattice: products each method takes, time, energy.
//!
//! ```sh
//! cargo run --release --example linear_options -- 2    # 2x2x2 = 8 waters
//! ```
use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::linear::purify::Purifier;
use phys::electrons::linear::{solve as linear_solve, Inverse, Settings};
use phys::electrons::scf::{solve, Problem};

fn even_tempered(centre: [f64; 3], l: usize, first: f64, ratio: f64, count: usize) -> Vec<Shell> {
    (0..count).map(|k| Shell::primitive(centre, l, first * ratio.powi(k as i32))).collect()
}

fn main() {
    let side: usize = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(2);
    let spacing = 5.6; // bohr, about liquid water's O-O distance
    let (mut shells, mut nuclei, mut sizes, mut aux) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for i in 0..side {
        for j in 0..side {
            for k in 0..side {
                let o = [i as f64 * spacing, j as f64 * spacing, k as f64 * spacing];
                let h1 = [o[0], o[1] + 1.43, o[2] + 1.1];
                let h2 = [o[0], o[1] - 1.43, o[2] + 1.1];
                shells.extend(even_tempered(o, 0, 0.1, 3.0, 8));
                shells.extend(even_tempered(o, 1, 0.15, 3.0, 4));
                shells.push(Shell::primitive(o, 2, 0.8));
                for c in [h1, h2] {
                    shells.extend(even_tempered(c, 0, 0.06, 3.0, 5));
                    shells.push(Shell::primitive(c, 1, 0.7));
                }
                // A plain even-tempered fitting set: both solvers fit with it, so
                // it is the same problem for each; its quality is not at issue.
                aux.extend(even_tempered(o, 0, 0.2, 2.5, 10));
                aux.extend(even_tempered(o, 1, 0.3, 2.5, 5));
                aux.extend(even_tempered(o, 2, 0.4, 2.5, 3));
                for c in [h1, h2] {
                    aux.extend(even_tempered(c, 0, 0.12, 2.5, 6));
                    aux.extend(even_tempered(c, 1, 0.3, 2.5, 2));
                }
                nuclei.extend([(8.0, o), (1.0, h1), (1.0, h2)]);
                sizes.extend([1.0, 0.6, 0.6]);
            }
        }
    }
    let waters = side * side * side;
    let p = Problem { basis: Basis::new(shells), nuclei, sizes, alpha: 5.0 * waters as f64, beta: 5.0 * waters as f64, functional: Functional::Pbe, radial: 50, theta: 12, auxiliary: Some(Basis::new(aux)), prune: true, guess: None, nonlocal: None, relativistic: false };
    println!("{waters} waters, {} functions", p.basis.size);
    let t = std::time::Instant::now();
    let d = solve(&p, 100, 1e-9);
    println!("  dense {:.9} in {} iterations, {:.1} s (diagonalisation {:.1} s)", d.energy, d.iterations, t.elapsed().as_secs_f64(), d.timing[4]);
    for (purifier, inverse) in [(Purifier::Sp2, Inverse::NewtonSchulz), (Purifier::Trs4, Inverse::NewtonSchulz), (Purifier::Sp2, Inverse::Recursive), (Purifier::Trs4, Inverse::Recursive)] {
        for bound in [None, Some(1e-9)] {
            let st = Settings { filter: 1e-10, purifier, inverse, bound, ..Settings::default() };
            let t = std::time::Instant::now();
            let (l, r) = linear_solve(&p, 100, 1e-9, &st);
            println!(
                "  {purifier:?} {inverse:?} bound {bound:?}: {:.9} ({:.1e} from dense) in {} iterations, {:.1} s (purification and factor {:.1} s); inverse factor {} products, Z^T S Z off I {:.1e}; last purification {} products; blocks stored {:.2} / {:.2}",
                l.energy, (l.energy - d.energy).abs(), l.iterations, t.elapsed().as_secs_f64(), l.timing[4], r.inverse_sqrt.products, r.whitening, r.purified[0].products, r.fill.0, r.fill.1
            );
        }
    }
}
