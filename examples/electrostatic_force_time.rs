//! The grid electrostatics' forces alone (`BoxCoulomb::gradient`), from a
//! solution `force_time` stored: set-up, the forces, and their largest
//! difference from a reference, which is written if it is missing.
//!
//! `cargo run --release --example electrostatic_force_time -- BOXES.txt ID STATE REFERENCE`
use phys::electrons::functional::Functional;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{BoxCoulomb, BoxSpec};
use phys::electrons::linear::periodic::{grid, Cell};
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::molecule::Molecule;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the arrangements");
    let mut lines = text.lines().skip_while(|l| l.split_whitespace().nth(1) != Some(a[1].as_str()));
    let h: Vec<&str> = lines.next().expect("that arrangement").split_whitespace().collect();
    let (edge, n) = (h[2].parse::<f64>().expect("an edge"), h[3].parse::<usize>().expect("a count"));
    let atoms: Vec<Vec<f64>> = lines.take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
    let mut p = Molecule { z: atoms.iter().map(|x| x[0] as u32).collect(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let m = p.basis.size;
    let bytes = std::fs::read(&a[2]).expect("the stored solution");
    let one: Vec<f64> = bytes.chunks(8).take(m * m).map(|b| f64::from_le_bytes(b.try_into().expect("eight bytes"))).collect();
    let d = Matrix { n: m, a: one.iter().map(|x| 2.0 * x).collect() };
    let cell = Cell::cubic(edge);
    let sized: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let charges: Vec<f64> = p.nuclei.iter().map(|x| x.0).collect();
    let owner: Vec<usize> = p.basis.shells.iter().map(|s| p.nuclei.iter().position(|(_, x)| *x == s.centre).expect("a shell on a nucleus")).collect();
    let spec = PoissonSpec::default();
    let t = Instant::now();
    let g = grid(&cell, &sized, spec.matrix_radial, p.theta, p.prune);
    println!("matrix grid {:.1} s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let c = BoxCoulomb::new(&p.basis, cell, &sized, &charges, g, BoxSpec::new(spec, 1.5));
    println!("electrostatics' set-up {:.1} s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let g = c.gradient(&p.basis, &d, &owner);
    println!("forces {:.1} s", t.elapsed().as_secs_f64());
    let r = std::path::Path::new(&a[3]);
    if r.exists() {
        let q: Vec<f64> = std::fs::read_to_string(r).expect("the reference").split_whitespace().map(|x| x.parse().expect("a number")).collect();
        println!("largest difference from the reference {:.2e}", g.iter().flatten().zip(&q).fold(0.0f64, |w, (x, y)| w.max((x - y).abs())));
    } else {
        std::fs::write(r, g.iter().map(|x| format!("{:.17e} {:.17e} {:.17e}\n", x[0], x[1], x[2])).collect::<String>()).expect("the reference can be written");
    }
}
