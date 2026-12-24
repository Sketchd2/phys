//! Whether a solve converged first on a coarse grid needs few steps on the
//! full one (`runs/e8f/hogg/faster.md`).
//!
//! `cargo run --release --example coarse_first -- BOXES.txt ID RADIAL ANGULAR LMAX`
//! solves the arrangement on the full grid from the free atoms, then on the
//! coarse grid, then on the full one from the coarse answer, then as the solver
//! does it (`Settings::coarse`).
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve, Coarse, CoarseGrid, Inverse, Periodic, Settings};
use phys::electrons::molecule::Molecule;

fn main() {
    // SINGLE=1 makes the matrices of changes in single precision, on the processor.
    if std::env::var_os("SINGLE").is_some() {
        phys::electrons::linear::follow::set_matrix_engine(Some(std::sync::Arc::new(phys::electrons::linear::follow::SinglePrecision)));
    }
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the arrangements");
    let g: Vec<usize> = a[2..5].iter().map(|x| x.parse().expect("a count")).collect();
    let lines: Vec<&str> = text.lines().collect();
    let at = lines.iter().position(|l| l.starts_with("box") && l.split_whitespace().nth(1) == Some(a[1].as_str())).expect("that arrangement");
    let h: Vec<&str> = lines[at].split_whitespace().collect();
    let edge: f64 = h[2].parse().expect("an edge");
    let atoms: Vec<Vec<f64>> = lines[at + 1..at + 1 + h[3].parse::<usize>().expect("a count")].iter().map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
    let mut p = Molecule { z: atoms.iter().map(|x| x[0] as u32).collect(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let full = (p.radial, p.theta, 100, 16, 12);
    let run = |p: &mut phys::electrons::scf::Problem, name: &str, s: (usize, usize, usize, usize, usize), tolerance: f64, coarse: Coarse| {
        (p.radial, p.theta) = (s.0, s.1);
        let spec = PoissonSpec { radial: s.2, theta: s.3, lmax: s.4, matrix_radial: s.2, ..PoissonSpec::default() };
        let settings = Settings { inverse: Inverse::WithoutRedundant(1e-8), grid_coulomb: Some(spec), coarse, periodic: (edge > 0.0).then(|| Periodic::new(Cell::cubic(edge), 1.5)), ..Settings::default() };
        let clock = std::time::Instant::now();
        let (r, _) = solve(p, 60, tolerance, &settings);
        let all = clock.elapsed().as_secs_f64();
        let it = r.timing[2] + r.timing[3] + r.timing[4];
        println!("{name}: {:.10} in {} iterations; set-up {:.1} s, iterations {it:.1} s", r.energy, r.iterations, all - it);
        for (e, c) in &r.history {
            println!("    {e:.10} {c:.1e}");
        }
        r
    };
    let atoms = p.guess.clone();
    // ONLY=1 leaves the first three out, whose answers are known.
    if std::env::var_os("ONLY").is_none() {
        run(&mut p, "full, from the atoms", full, 1e-7, Coarse::Never);
        p.guess = atoms.clone();
        let c = run(&mut p, "coarse, from the atoms", (g[0], g[1], g[0], g[1], g[2]), 1e-7, Coarse::Never);
        p.guess = Some((c.density_alpha.clone(), c.density_beta.clone()));
        run(&mut p, "full, from the coarse", full, 1e-7, Coarse::Never);
    }
    p.guess = atoms;
    run(&mut p, "full, iterating on the coarse", full, 1e-7, Coarse::At(CoarseGrid { radial: g[0], angular: g[1], lmax: g[2] }));
}
