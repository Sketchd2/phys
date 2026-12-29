//! What a copper atom in a box costs beside a water: both through the solver with levels filled in part, at the
//! Gamma point, on the processor. One box a process, so that the peak memory is its own.
//!
//! ```sh
//! PHYS_PROFILE=1 cargo run --profile fast --example heavy_cost -- water|copper|bronze ACROSS,UP,DEEP CUT RADIAL,ANGULAR,LMAX STEPS [TOL]
//! ```
//! So many waters (at 203 bohr^3 each), or cubes of four copper atoms (3.75 A, about the liquid's
//! density at melting), or such cubes with one copper in four a tin and 4.0 A, along each side. `STEPS` full steps at most; the last line has seconds of
//! a full step's parts from the solve's own clocks.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve, Coarse, Inverse, Periodic, Settings};
use phys::electrons::molecule::{use_basis, Molecule};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let list = |s: &str| s.split(',').map(|x| x.parse::<usize>().unwrap()).collect::<Vec<_>>();
    let (times, cut, grid, steps) = (list(&a[1]), a[2].parse::<f64>().unwrap(), list(&a[3]), a[4].parse::<usize>().unwrap());
    let tol = a.get(5).map_or(1e-4, |x| x.parse::<f64>().unwrap());
    let edge = match a[0].as_str() { "water" => 203f64.cbrt(), "copper" => 3.75 / 0.529177210903, _ => 4.0 / 0.529177210903 };
    let (mut z, mut positions) = (Vec::new(), Vec::new());
    for n in 0..times[0] * times[1] * times[2] {
        let t = [n % times[0], n / times[0] % times[1], n / times[0] / times[1]];
        let mut put = |of: u32, x: [f64; 3]| {
            z.push(of);
            positions.push(std::array::from_fn(|k| x[k] + t[k] as f64 * edge));
        };
        if a[0] == "water" {
            // The bond 1.804 bohr, 104.5 degrees apart, turned about z and tipped from one to the next.
            let (turn, half) = (2.4 * n as f64, 52.25f64.to_radians());
            put(8, [0.5 * edge; 3]);
            for side in [-1.0, 1.0] {
                let (x, y) = (1.804 * half.cos(), 1.804 * half.sin() * side);
                let (y, w) = (y * (0.7 * n as f64).cos(), y * (0.7 * n as f64).sin());
                put(1, [0.5 * edge + x * turn.cos() - y * turn.sin(), 0.5 * edge + x * turn.sin() + y * turn.cos(), 0.5 * edge + w]);
            }
        } else {
            for (k, x) in [[0.0; 3], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]].iter().enumerate() {
                put(if a[0] == "bronze" && k == 0 { 50 } else { 29 }, x.map(|x| x * edge));
            }
        }
    }
    let water = a[0] == "water";
    if !water {
        use_basis(common::basis_of(29, tol), Functional::Pbe);
        if a[0] == "bronze" {
            use_basis(common::basis_of(50, tol), Functional::Pbe);
        }
    }
    let n = if water { z.len() / 3 } else { z.len() };
    let mut p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem_with(Functional::Pbe, None);
    p.without_primitives_below(cut);
    (p.radial, p.theta) = (grid[0], grid[1]);
    if !water {
        p.sizes.iter_mut().for_each(|x| *x = 1.0);
    }
    let settings = Settings {
        inverse: Inverse::WithoutRedundant(1e-8),
        grid_coulomb: Some(PoissonSpec { radial: grid[0], theta: grid[1], lmax: grid[2], matrix_radial: grid[0], ..PoissonSpec::default() }),
        coarse: Coarse::Derived,
        periodic: Some(Periodic::new(Cell::of([0, 1, 2].map(|k| edge * times[k] as f64)), 1.5)),
        smearing: 0.01,
        ..Settings::default()
    };
    let clock = std::time::Instant::now();
    let (s, rep) = solve(&p, steps, 1e-7, &settings);
    let peak = std::fs::read_to_string("/proc/self/status").ok().and_then(|t| t.lines().find(|l| l.starts_with("VmHWM")).and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok())).unwrap_or(0.0) / 1048576.0;
    println!("{} | {n} units, {} functions, full {} coarse {} settled {}: {:.0} s, {peak:.2} GB; one-electron {:.1}, grids {:.1}, Coulomb {:.1}, exchange-correlation and matrix {:.1}, levels {:.1}",
        a.join(" "), s.density_alpha.n, s.iterations, rep.coarse_steps, s.converged, clock.elapsed().as_secs_f64(), s.timing[0], s.timing[1], s.timing[2], s.timing[3], s.timing[4]);
}
