//! What the solvers answer with relativity off, to the last bit, for comparing two builds (`runs/e8f/heavy/relativity.md`, section 8):
//! a water by the dense solver and by the linear one, one in a box repeating, turning, and in waves with levels filled in part,
//! and eight in a box with forces. `dressed_unmoved [eight]`; energies and forces are printed as their bits.
use phys::electrons::functional::Functional;
use phys::electrons::gradient::gradient;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::sampled::smeared::waves;
use phys::electrons::linear::{solve_with_gradient, Inverse, Periodic, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::{solve, Problem};

/// `n^3` waters on a lattice of spacing `apart` bohr, turned by turns.
pub fn waters(n: usize, apart: f64) -> Molecule {
    let (mut z, mut positions) = (Vec::new(), Vec::new());
    for i in 0..n * n * n {
        let c = [i / (n * n), i / n % n, i % n];
        let w = [[0.0, 0.0, 0.0], [0.0, 1.4309, 1.1072], [0.0, -1.4309, 1.1072]];
        for (k, x) in w.iter().enumerate() {
            // A different axis along the molecule's for each, so that no two neighbours are alike.
            let s = (c[0] + 2 * c[1] + c[2]) % 3;
            z.push(if k == 0 { 8 } else { 1 });
            positions.push(std::array::from_fn(|e| c[e] as f64 * apart + 0.3 * (e as f64 + 1.0) + x[(e + s) % 3]));
        }
    }
    Molecule { z, positions, charge: 0, unpaired: 0 }
}

fn problem(m: &Molecule) -> Problem {
    // On only to be timed: then it is not the comparison.
    let mut p = m.problem_with(Functional::Pbe, None);
    p.relativistic = std::env::var_os("RELATIVISTIC").is_some();
    p.without_primitives_below(0.15);
    (p.radial, p.theta) = (50, 10);
    p
}

fn show(name: &str, energy: f64, g: &[[f64; 3]]) {
    let hash = g.iter().flatten().fold(0xcbf29ce484222325u64, |h, x| (h ^ x.to_bits()).wrapping_mul(0x100000001b3));
    println!("{name}: energy {energy:.9} {:016x}, first force {:.7}, all forces {hash:016x}", energy.to_bits(), g[0][2]);
}

fn main() {
    let spec = PoissonSpec { radial: 50, theta: 10, lmax: 8, matrix_radial: 50, ..PoissonSpec::default() };
    let in_box = |edge: f64| Settings { grid_coulomb: Some(spec), periodic: Some(Periodic::new(Cell::cubic(edge), 1.5)), inverse: Inverse::WithoutRedundant(1e-7), ..Settings::default() };
    if std::env::args().nth(1).as_deref() == Some("eight") {
        let (s, _, g) = solve_with_gradient(&problem(&waters(2, 5.87)), 40, 1e-7, &in_box(11.74));
        return show("eight waters in a box", s.energy, &g);
    }
    let one = waters(1, 0.0);
    let p = one.problem(Functional::Pbe);
    let s = solve(&p, 100, 1e-9);
    show("a water, dense", s.energy, &gradient(&p, &s));
    let p = problem(&one);
    let mut all = vec![("a water, linear", Settings { grid_coulomb: Some(spec), inverse: Inverse::WithoutRedundant(1e-7), ..Settings::default() }), ("a water in a box", in_box(9.0))];
    all.push(("a water in a box, turning", Settings { turns: vec![[true, false, false], [true; 3]], ..in_box(9.0) }));
    all.push(("a water in a box, waves", Settings { waves: waves([2, 1, 1], 0.25), smearing: 0.01, ..in_box(9.0) }));
    for (name, settings) in all {
        let (s, _, g) = solve_with_gradient(&p, 40, 1e-7, &settings);
        show(name, s.energy, &g);
    }
}
