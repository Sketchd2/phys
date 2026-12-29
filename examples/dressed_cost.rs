//! What relativity costs a box: eight waters, or fcc copper in its cube of four atoms. `dressed_cost water|copper CUT`, seconds for the matrix's blocks and for the gradient.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::dressed::Relativity;
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::molecule::{use_basis, Molecule};
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (m, edge) = if a[0] == "copper" {
        use_basis(common::basis_of(29, 1e-4), Functional::Pbe);
        let e = 3.65 / 0.529177;
        (Molecule { z: vec![29; 4], positions: vec![[0.0; 3], [0.0, 0.5 * e, 0.5 * e], [0.5 * e, 0.0, 0.5 * e], [0.5 * e, 0.5 * e, 0.0]], charge: 0, unpaired: 0 }, e)
    } else {
        let w = [[0.0, 0.0, 0.0], [0.0, 1.4309, 1.1072], [0.0, -1.4309, 1.1072]];
        let positions = (0..24).map(|i| std::array::from_fn(|e| 5.87 * ((i / 3 >> e) & 1) as f64 + w[i % 3][(e + i / 3) % 3])).collect();
        (Molecule { z: [8, 1, 1].repeat(8), positions, charge: 0, unpaired: 0 }, 11.74)
    };
    let mut p = m.problem_with(Functional::Pbe, None);
    p.without_primitives_below(a[1].parse().unwrap());
    let cell = Cell::cubic(edge);
    let clock = Instant::now();
    let r = Relativity::new(&p.basis, &p.nuclei, Some(&cell));
    let made = clock.elapsed().as_secs_f64();
    let clock = Instant::now();
    let h = r.blocks().matrix(Some(&cell));
    let blocks = clock.elapsed().as_secs_f64();
    let clock = Instant::now();
    let g = r.gradient(&[(Some(cell), &p.guess.as_ref().expect("a guess").0)]);
    println!("{} at {}: {} functions, the atoms {made:.1} s, blocks {blocks:.1} s, gradient {:.1} s; {:.12} {:?}", a[0], a[1], p.basis.size, clock.elapsed().as_secs_f64(), h.a.iter().map(|x| x * x).sum::<f64>(), g[..3].iter().map(|x| x.map(|x| (1e7 * x).round())).collect::<Vec<_>>());
}
