//! The set-up of a box's electrostatics and its one-electron parts, timed and
//! compared by themselves (`runs/e8f/hogg/children/one-electron.md`).
//!
//! `PHYS_PROFILE=1 cargo run --release --example one_electron_time -- BOXES.txt ID STATE KEPT`
//! takes the arrangement and the density `force_time` stored in `STATE`, and
//! makes the tables, the nuclear attraction, its matrix and the one-electron
//! gradient. What they come to is written to `KEPT` if it is not there, and
//! compared with it if it is.
use phys::electrons::functional::Functional;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{BoxCoulomb, BoxSpec};
use phys::electrons::linear::periodic::{self, Cell};
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::molecule::Molecule;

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
    let bytes = std::fs::read(&a[2]).expect("the stored solution (force_time writes it)");
    let x: Vec<f64> = bytes.chunks(8).map(|b| f64::from_le_bytes(b.try_into().expect("eight bytes"))).collect();
    let twice = |x: &[f64]| Matrix { n: m, a: x.iter().map(|x| 2.0 * x).collect() };
    let (d, w) = (twice(&x[..m * m]), twice(&x[m * m..]));
    let cell = Cell::cubic(edge);
    let spec = PoissonSpec::default();
    let sites: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let charges: Vec<f64> = p.nuclei.iter().map(|(z, _)| *z).collect();
    let owner: Vec<usize> = p.basis.shells.iter().map(|s| p.nuclei.iter().position(|(_, x)| *x == s.centre).expect("every shell sits on a nucleus")).collect();
    let mut clock = std::time::Instant::now();
    let mut lap = |name: &str| {
        println!("{name}: {:.2} s", clock.elapsed().as_secs_f64());
        clock = std::time::Instant::now();
    };
    let grid = periodic::grid(&cell, &sites, spec.matrix_radial, p.theta, p.prune);
    lap("the matrix grid");
    // WIDTH=1.2 for another split between the short halves and the smooth.
    let width = std::env::var("WIDTH").map_or(1.5, |t| t.parse().expect("a width"));
    let nuclear_width = std::env::var("NUCLEAR").map_or(width, |t| t.parse().expect("a width"));
    let c = BoxCoulomb::new(&p.basis, cell, &sites, &charges, grid, BoxSpec { nuclear_width, ..BoxSpec::new(spec, width) });
    lap("the tables");
    let v = c.nuclear(&p.basis);
    lap("the nuclear attraction");
    let g = c.one_electron_gradient(&p.basis, &owner, &d, &w);
    lap("the one-electron gradient");
    // The nuclei's Gaussians' pull belongs with the attraction's when the split
    // moves; at one split the two are compared apart.
    println!("tr(D V) {:.12}, repulsion {:.12}", v.dot(&d), c.nuclear_repulsion());
    let now: Vec<f64> = v.a.iter().copied().chain(g.iter().flatten().copied()).collect();
    let kept = std::path::Path::new(&a[3]);
    if kept.exists() {
        let old: Vec<f64> = std::fs::read(kept).expect("what was kept").chunks(8).map(|b| f64::from_le_bytes(b.try_into().expect("eight bytes"))).collect();
        let worst = |i: std::ops::Range<usize>| i.fold(0.0f64, |w, k| w.max((now[k] - old[k]).abs()));
        let old_v = Matrix { n: m, a: old[..m * m].to_vec() };
        println!("against {}: matrix {:.2e}, tr(D V) {:.2e}, gradient {:.2e}", a[3], worst(0..m * m), v.dot(&d) - old_v.dot(&d), worst(m * m..now.len()));
    } else {
        std::fs::write(kept, now.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).expect("it can be kept");
    }
}
