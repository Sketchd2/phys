//! How much a solve is shortened by starting from the last step's answer, along
//! a path of small moves such as a simulation makes: the direct route of
//! `runs/e8f/hogg-method-1.html`, the electrons solved at every step.
//! (`runs/e8f/hogg/restart.md`)
//!
//! ```sh
//! PHYS_PROFILE=1 cargo run --release --example restart -- PATH.txt HOW TOLERANCE [forces]
//! ```
//! `PATH.txt` as `surface_box`'s, one arrangement a step. `HOW`:
//! - `cold`: every step from the free atoms' densities;
//! - `last`: the last step's occupied orbitals, made orthonormal in this
//!   step's overlap;
//! - `path K`: those of the last `K + 2` steps continued to this one
//!   (Kolafa's always-stable predictor, J. Comput. Chem. 25, 335, 2004).
//!   Written as `path0`, `path1`, `path2`.
use phys::electrons::functional::Functional;
use phys::electrons::linalg::{pivoted_factor, product_nt, transpose, Matrix};
use phys::electrons::linear::periodic::{overlap_kinetic, Cell};
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{gradient, solve, CoulombGradient, Inverse, Periodic, Settings};
use phys::electrons::molecule::Molecule;

/// `a` (`m x k`) times `b` (`k x n`).
fn times(a: &[f64], b: &[f64], m: usize, k: usize, n: usize) -> Vec<f64> {
    let mut bt = vec![0.0; k * n];
    transpose(b, k, n, &mut bt);
    let mut out = vec![0.0; m * n];
    product_nt(a, &bt, m, n, k, &mut out);
    out
}

fn turned(a: &[f64], m: usize, n: usize) -> Vec<f64> {
    let mut out = vec![0.0; m * n];
    transpose(a, m, n, &mut out);
    out
}

/// `l` made orthonormal in the overlap, by Newton-Schulz.
fn orthonormal(mut l: Vec<f64>, s: &Matrix, r: usize) -> Vec<f64> {
    let n = s.n;
    for _ in 0..30 {
        let m = times(&turned(&l, n, r), &times(&s.a, &l, n, n, r), r, n, r);
        let mut off = 0.0f64;
        let t: Vec<f64> = (0..r * r).map(|k| {
            let one = if k / r == k % r { 1.0 } else { 0.0 };
            off = off.max((m[k] - one).abs());
            1.5 * one - 0.5 * m[k]
        }).collect();
        l = times(&l, &t, n, r, r);
        if off < 1e-12 {
            return l;
        }
    }
    panic!("the predicted orbitals do not become orthonormal");
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the path");
    let how = a[1].as_str();
    let tolerance: f64 = a[2].parse().expect("a tolerance");
    let mut lines = text.lines();
    // The last steps' occupied orbitals and overlaps, newest first.
    let mut past: Vec<(Vec<f64>, Matrix)> = Vec::new();
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split_whitespace().collect();
        let (id, edge, n) = (h[1], h[2].parse::<f64>().expect("an edge"), h[3].parse::<usize>().expect("a count"));
        let atoms: Vec<Vec<f64>> = lines.by_ref().take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
        let mut p = Molecule { z: atoms.iter().map(|x| x[0] as u32).collect(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        p.without_primitives_below(0.1);
        let cell = Cell::cubic(edge);
        let (s, _) = overlap_kinetic(&p.basis, &cell);
        let (nf, r) = (s.n, p.alpha.round() as usize);
        if how != "cold" && !past.is_empty() {
            let wanted = how.strip_prefix("path").map(|k| k.parse::<usize>().expect("an order"));
            let l = match wanted {
                // Kolafa's coefficients, B_j = (-1)^(j+1) j C(2K+4, K+2-j) / C(2K+2, K+1).
                Some(k) if past.len() >= 2 => {
                    let k = k.min(past.len() - 2);
                    let choose = |n: usize, m: usize| (0..m).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
                    let mut sum = vec![0.0; nf * r];
                    for j in 1..=k + 2 {
                        let b = if j % 2 == 1 { 1.0 } else { -1.0 } * j as f64 * choose(2 * k + 4, k + 2 - j) / choose(2 * k + 2, k + 1);
                        // D_j S_j on the newest orbitals: the same space, one gauge.
                        let (lj, sj) = &past[j - 1];
                        let on = times(&turned(lj, nf, r), &times(&sj.a, &past[0].0, nf, nf, r), r, nf, r);
                        for (x, y) in sum.iter_mut().zip(times(lj, &on, nf, r, r)) {
                            *x += b * y;
                        }
                    }
                    sum
                }
                _ => past[0].0.clone(),
            };
            let l = orthonormal(l, &s, r);
            let mut d = Matrix::zeros(nf);
            product_nt(&l, &l, nf, nf, r, &mut d.a);
            p.guess = Some((d.clone(), d));
        }
        let settings = Settings { inverse: Inverse::WithoutRedundant(1e-8), grid_coulomb: Some(PoissonSpec::default()), periodic: Some(Periodic::new(cell, 1.5)), ..Settings::default() };
        let clock = std::time::Instant::now();
        let (sol, _) = solve(&p, 60, tolerance, &settings);
        let all = clock.elapsed().as_secs_f64();
        let steps = sol.timing[2] + sol.timing[3] + sol.timing[4];
        println!("{id} {how} {tolerance:e}: {:.10} in {} iterations ({}); set-up {:.0} s, iterations {steps:.0} s", sol.energy, sol.iterations, sol.converged, all - steps);
        past.insert(0, (pivoted_factor(&sol.density_alpha, r).expect("a density of that rank"), s));
        past.truncate(5);
        if a.get(3).is_some_and(|x| x == "forces") {
            let clock = std::time::Instant::now();
            for g in gradient(&p, &sol, &settings, CoulombGradient::Exact) {
                println!("G {:.12} {:.12} {:.12}", g[0], g[1], g[2]);
            }
            println!("forces {:.0} s", clock.elapsed().as_secs_f64());
        }
    }
}
