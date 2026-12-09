//! The linear solver's analytic gradient against central finite differences of
//! its own energy, on water clusters cut from a snapshot in the engine's basis
//! (`linear::gradient`). MODE `grid` uses the grid Coulomb (Poisson radial
//! points RADIAL, default 100) and `fit` the density-fitted Coulomb, whose
//! gradient is exact for its energy and so shows how much of a difference is
//! the finite differences' own noise. Each displaced solve starts from the
//! undisplaced density.
//!
//! ```sh
//! cargo run --release --example linear_forces -- SNAPSHOT WATERS MODE [RADIAL] [STEP]
//! # PHYS_BASIS_CUT=a: the basis without primitives below a; ATOMS=0,1: which atoms (default all);
//! # COULOMB_GRADIENT=differences|continuous: the grid Coulomb's term by differences of its energy,
//! #   or its exact-integral form, instead of the exact derivative (the default);
//! # MATRIX_RADIAL=n: radial points of the grid the Coulomb matrix is integrated on (100)
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::linear::{gradient, poisson::PoissonSpec, solve as linear_solve, CoulombGradient, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::Problem;
use phys::pairs::Snapshot;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (snapshot, size, mode) = (&args[0], args[1].parse::<usize>().unwrap(), args[2].as_str());
    let radial: usize = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(100);
    let h: f64 = args.get(4).and_then(|v| v.parse().ok()).unwrap_or(1e-3);
    let snap = Snapshot::load(snapshot, 3);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = snap.cluster(0, size).iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let cut: Option<f64> = std::env::var("PHYS_BASIS_CUT").ok().and_then(|v| v.parse().ok());
    let build = |pos: &[[f64; 3]]| -> Problem {
        let mut p = Molecule { z: z.clone(), positions: pos.to_vec(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        if let Some(c) = cut {
            p.basis = p.basis.without_below(c);
            p.guess = None;
        }
        p
    };
    let (theta, lmax) = if radial >= 200 { (24, 20) } else if radial >= 150 { (20, 16) } else { (16, 12) };
    let settings = Settings { grid_coulomb: (mode == "grid").then_some(PoissonSpec { radial, theta, lmax, matrix_radial: std::env::var("MATRIX_RADIAL").ok().and_then(|v| v.parse().ok()).unwrap_or(100), skip: 0.0 }), ..Settings::default() };
    let tol = 1e-11;
    let t = Instant::now();
    let p0 = build(&positions);
    let (s0, _) = linear_solve(&p0, 200, tol, &settings);
    assert!(s0.converged);
    let t_solve = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let term = match std::env::var("COULOMB_GRADIENT").as_deref() {
        Ok("continuous") => CoulombGradient::Continuous,
        Ok("differences") => CoulombGradient::Differences { step: 1e-3 },
        _ => CoulombGradient::Exact,
    };
    let g = gradient(&p0, &s0, &settings, term);
    let t_grad = t.elapsed().as_secs_f64();
    println!("{size} waters, {mode} (radial {radial}), Coulomb term {term:?}, {} functions, energy {:.10}, solve {t_solve:.1} s, gradient {t_grad:.1} s, step {h}", p0.basis.size, s0.energy);
    let atoms: Vec<usize> = std::env::var("ATOMS").ok().map(|v| v.split(',').filter_map(|x| x.parse().ok()).collect()).unwrap_or_else(|| (0..positions.len()).collect());
    let mut worst: f64 = 0.0;
    let mut sum_fd = [0.0f64; 3];
    let mut sum_an = [0.0f64; 3];
    for &a in &atoms {
        for e in 0..3 {
            let energy = |sign: f64| {
                let mut pos = positions.clone();
                pos[a][e] += sign * h;
                let mut p = build(&pos);
                p.guess = Some((s0.density_alpha.clone(), s0.density_beta.clone()));
                let (s, _) = linear_solve(&p, 200, tol, &settings);
                assert!(s.converged);
                s.energy
            };
            let fd = (energy(1.0) - energy(-1.0)) / (2.0 * h);
            let diff = g[a][e] - fd;
            worst = worst.max(diff.abs());
            sum_fd[e] += fd;
            sum_an[e] += g[a][e];
            println!("  atom {a} {}: analytic {:+.8e}  finite difference {:+.8e}  difference {:+.2e}", ["x", "y", "z"][e], g[a][e], fd, diff);
        }
    }
    println!("  worst difference {worst:.2e} hartree/bohr");
    if atoms.len() == positions.len() {
        println!("  net force (should be zero): analytic {:+.2e} {:+.2e} {:+.2e}, finite difference {:+.2e} {:+.2e} {:+.2e}", sum_an[0], sum_an[1], sum_an[2], sum_fd[0], sum_fd[1], sum_fd[2]);
    }
}
