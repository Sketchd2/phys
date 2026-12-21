//! Probe of `BoxCoulomb::gradient` against central differences.
//!
//! `cargo run --release --example box_gradient -- charge_scale step radial lmax atom:axis...`

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{BoxCoulomb, BoxSpec};
use phys::electrons::linear::periodic::{grid, overlap_kinetic, Cell};
use phys::electrons::linear::poisson::PoissonSpec;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let zs: f64 = args[0].parse().unwrap();
    let h: f64 = args[1].parse().unwrap();
    let radial: usize = args[2].parse().unwrap();
    let lmax: usize = args[3].parse().unwrap();
    let which: Vec<(usize, usize)> = args[4..].iter().map(|a| {
        let v: Vec<usize> = a.split(':').map(|x| x.parse().unwrap()).collect();
        (v[0], v[1])
    }).collect();
    let edge: f64 = std::env::var("EDGE").ok().map(|v| v.parse().unwrap()).unwrap_or(9.0);
    let cell = Cell::cubic(edge);
    let c = [0.5 * edge, 0.5 * edge, 0.5 * edge - 0.5];
    let at = |p: [f64; 3]| [p[0] + c[0], p[1] + c[1], p[2] + c[2]];
    let (o, h1, h2) = (at([0.0, 0.0, 0.0]), at([0.0, 1.43, 1.1]), at([0.0, -1.43, 1.1]));
    let mut sh = Vec::new();
    for k in 0..6 {
        sh.push(Shell::primitive(o, 0, 0.3 * 3f64.powi(k)));
    }
    for k in 0..3 {
        sh.push(Shell::primitive(o, 1, 0.4 * 3f64.powi(k)));
    }
    sh.push(Shell::primitive(o, 2, 0.8));
    for x in [h1, h2] {
        for k in 0..3 {
            sh.push(Shell::primitive(x, 0, 0.3 * 3f64.powi(k)));
        }
        sh.push(Shell::primitive(x, 1, 0.7));
    }
    let basis = Basis::new(sh);
    let atoms = vec![(o, 1.0), (h1, 0.6), (h2, 0.6)];
    let charges = [8.0 * zs, zs, zs];
    let owner: Vec<usize> = basis.shells.iter().map(|s| atoms.iter().position(|a| a.0 == s.centre).unwrap()).collect();
    let sb = overlap_kinetic(&basis, &cell).0;
    let n = basis.size;
    let mut d = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            d.a[i * n + j] = if i == j { 0.11 } else { 0.01 };
        }
    }
    let cnt = d.dot(&sb);
    for x in d.a.iter_mut() {
        *x *= 10.0 / cnt;
    }
    if std::env::var_os("CLUSTER").is_some() {
        use phys::electrons::grid::{molecular_pruned_with, stratmann_share};
        use phys::electrons::linear::poisson::GridCoulomb;
        let ps = PoissonSpec { radial, theta: 10, lmax, matrix_radial: radial, skip: 0.0, ..PoissonSpec::default() };
        let gc = |b: &Basis, at: &[([f64; 3], f64)]| GridCoulomb::new(b, at, phys::electrons::grid::molecular_pruned(at, radial, 10, true), ps);
        let fowner: Vec<usize> = (0..basis.shells.len()).flat_map(|i| std::iter::repeat_n(owner[i], basis.shells[i].size())).collect();
        let g = gc(&basis, &atoms).gradient_exact(&basis, &d, &fowner);
        for &(a, k) in &which {
            let e = |s: f64| {
                let mut b = basis.clone();
                for (sh, o) in b.shells.iter_mut().zip(&owner) {
                    if *o == a {
                        sh.centre[k] += s;
                    }
                }
                let mut at = atoms.clone();
                at[a].0[k] += s;
                gc(&b, &at).build(&b, &d).1
            };
            let fd = (e(h) - e(-h)) / (2.0 * h);
            println!("cluster atom {a} axis {k}: exact {:.10}, differences {fd:.10}, off {:.2e}", g[a][k], g[a][k] - fd);
        }
        return;
    }
    let spec = BoxSpec::new(PoissonSpec { radial, theta: 10, lmax, matrix_radial: radial, skip: 0.0, ..PoissonSpec::default() }, 1.5);
    let build = |b: &Basis, at: &[([f64; 3], f64)]| BoxCoulomb::new(b, cell, at, &charges, grid(&cell, at, radial, 10, true), spec);
    let energy = |b: &Basis, at: &[([f64; 3], f64)]| {
        let bc = build(b, at);
        bc.nuclear(b).dot(&d) + bc.build(&d).1
    };
    let bc = build(&basis, &atoms);
    let zero = Matrix::zeros(n);
    let mut g = bc.gradient(&basis, &d, &owner);
    let mut oe = bc.one_electron_gradient(&basis, &owner, &d, &zero);
    // one_electron_gradient includes the kinetic term; take it off with the
    // overlap-free kinetic differences below.
    let kin = |b: &Basis| overlap_kinetic(b, &cell).1.dot(&d);
    for (a, k) in which {
        let shifted = |s: f64, f: &dyn Fn(&Basis, &[([f64; 3], f64)]) -> f64| {
            let mut b = basis.clone();
            for (sh, o) in b.shells.iter_mut().zip(&owner) {
                if *o == a {
                    sh.centre[k] += s;
                }
            }
            let mut at = atoms.clone();
            at[a].0[k] += s;
            f(&b, &at)
        };
        let fd = (shifted(h, &energy) - shifted(-h, &energy)) / (2.0 * h);
        let fk = (shifted(h, &|b, _| kin(b)) - shifted(-h, &|b, _| kin(b))) / (2.0 * h);
        oe[a][k] -= fk;
        g[a][k] += oe[a][k];
        println!("atom {a} axis {k}: analytic {:.10}, differences {fd:.10}, off {:.2e}", g[a][k], g[a][k] - fd);
    }
}
