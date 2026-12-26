//! The forces' time, part by part, from a stored solution, so that a change to
//! them is measured without solving again (`runs/e8f/hogg/forces-time.md`).
//!
//! `PHYS_PROFILE=1 cargo run --release --example force_time -- BOXES.txt ID STATE [REFERENCE]`
//! solves the arrangement if `STATE` is not there and keeps its density and
//! energy-weighted density there; then takes the forces from them. With
//! `REFERENCE` they are written there if it is missing, and compared if not.
use phys::electrons::functional::Functional;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{gradient, solve, CoulombGradient, Inverse, Periodic, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::Solution;

pub fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the arrangements");
    let mut lines = text.lines().skip_while(|l| l.split_whitespace().nth(1) != Some(a[1].as_str()));
    let h: Vec<&str> = lines.next().expect("that arrangement").split_whitespace().collect();
    let (edge, n) = (h[2].parse::<f64>().expect("an edge"), h[3].parse::<usize>().expect("a count"));
    let atoms: Vec<Vec<f64>> = lines.take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
    let mut p = Molecule { z: atoms.iter().map(|x| x[0] as u32).collect(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let settings = Settings { inverse: Inverse::WithoutRedundant(1e-8), grid_coulomb: Some(PoissonSpec::default()), periodic: Some(Periodic::new(Cell::cubic(edge), 1.5)), ..Settings::default() };
    let stored = std::path::Path::new(&a[2]);
    let m = p.basis.size;
    // GUESS=1 stores the free atoms' density for one to be solved: no forces worth
    // having, but as long to take, for a system too large to solve here.
    if std::env::var_os("GUESS").is_some() && !stored.exists() {
        let (d, _) = p.guess.as_ref().expect("a guess");
        let bytes: Vec<u8> = d.a.iter().chain(&d.a).flat_map(|x| x.to_le_bytes()).collect();
        std::fs::write(stored, bytes).expect("the guess can be stored");
    }
    let s = if stored.exists() {
        // No iterations: only what the forces read is filled in.
        let bytes = std::fs::read(stored).expect("the stored solution");
        let x: Vec<f64> = bytes.chunks(8).map(|b| f64::from_le_bytes(b.try_into().expect("eight bytes"))).collect();
        assert_eq!(x.len(), 2 * m * m, "a solution of this basis");
        let (d, w) = (Matrix { n: m, a: x[..m * m].to_vec() }, Matrix { n: m, a: x[m * m..].to_vec() });
        Solution { energy: 0.0, converged: true, iterations: 0, levels_alpha: Vec::new(), levels_beta: Vec::new(), density_beta: d.clone(), density_alpha: d, weighted_beta: w.clone(), weighted_alpha: w, kinetic_and_nuclear: 0.0, coulomb: 0.0, exchange_correlation: 0.0, nuclear_repulsion: 0.0, nonlocal: 0.0, timing: [0.0; 5], history: Vec::new(), kept: m, smallest_overlap: 0.0, fitted: Vec::new() }
    } else {
        let (s, _) = solve(&p, 60, 1e-7, &settings);
        println!("{} {:.10} in {} visits", a[1], s.energy, s.iterations);
        let bytes: Vec<u8> = s.density_alpha.a.iter().chain(&s.weighted_alpha.a).flat_map(|x| x.to_le_bytes()).collect();
        std::fs::write(stored, bytes).expect("the solution can be stored");
        s
    };
    let clock = std::time::Instant::now();
    let g = gradient(&p, &s, &settings, CoulombGradient::Exact);
    println!("{} functions: forces in {:.1} s", m, clock.elapsed().as_secs_f64());
    let net = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("net force {net:.2e}");
    if let Some(r) = a.get(3) {
        let r = std::path::Path::new(r);
        if r.exists() {
            let t = std::fs::read_to_string(r).expect("the reference");
            let q: Vec<f64> = t.split_whitespace().map(|x| x.parse().expect("a number")).collect();
            let worst = g.iter().flatten().zip(&q).fold(0.0f64, |w, (x, y)| w.max((x - y).abs()));
            println!("largest difference from the reference {worst:.2e}");
        } else {
            std::fs::write(r, g.iter().map(|x| format!("{:.17e} {:.17e} {:.17e}\n", x[0], x[1], x[2])).collect::<String>()).expect("the reference can be written");
        }
    }
}
