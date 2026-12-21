//! Where the grid Coulomb and the fitted one disagree, on N waters: on the full fit's
//! converged density, and on the density the grid solve reaches after STEPS steps (four
//! waters cycle into a state 1.6 hartree up from step 6). For each density, both Coulomb
//! energies, and the difference `(J_grid - J_fit) . D` split by basis shell, the shells
//! that carry most of it printed with their angular momentum and smallest exponent: if the
//! grid under-repels a diffuse density, it shows there.
//!
//! ```sh
//! cargo run --profile fast --example grid_vs_fit -- SNAPSHOT N RADIAL STEPS
//! ```
//! The full fit's density is kept in `grid_vs_fit-N.density`, the grid solve's in
//! `grid_vs_fit-N.STEPS.density`, and both are read back on a rerun. Further arguments
//! `RADIAL,THETA,PRUNE` (e.g. `140,32,0`) build the grid Coulomb's matrix on those grids
//! instead of the exchange-correlation one, to see which grid the disagreement is in.
use phys::electrons::functional::Functional;
use phys::electrons::integrals::one_electron;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve as linear_solve, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::{Fitted, Problem};
use phys::electrons::grid::molecular_pruned;
use phys::electrons::linear::poisson::GridCoulomb;
use phys::pairs::Snapshot;

fn total(da: &Matrix, db: &Matrix) -> Matrix {
    let mut d = da.clone();
    for (x, y) in d.a.iter_mut().zip(&db.a) {
        *x += y;
    }
    d
}

fn compare(label: &str, p: &Problem, grid: &GridCoulomb, fit: &Fitted, d: &Matrix) {
    let n = p.basis.size;
    let (jg, eg) = grid.build(&p.basis, d);
    let (jf, ef) = fit.coulomb_and_energy(d);
    let electrons: f64 = {
        let (s, _, _) = one_electron(&p.basis, &p.nuclei);
        s.dot(d)
    };
    println!("{label}: electrons {electrons:.6}; E_J grid {eg:.8}, fit {ef:.8}, grid - fit {:+.3e}", eg - ef);
    let mut worst = (0.0f64, 0usize, 0usize);
    for i in 0..n {
        for j in 0..n {
            let x = (jg.a[i * n + j] - jf.a[i * n + j]).abs();
            if x > worst.0 {
                worst = (x, i, j);
            }
        }
    }
    println!("  largest |J_grid - J_fit| {:.3e} at ({}, {})", worst.0, worst.1, worst.2);
    // (J_grid - J_fit) . D by shell row, halved so the rows sum to E_grid - E_fit.
    let mut rows: Vec<(f64, usize)> = Vec::new();
    for (k, sh) in p.basis.shells.iter().enumerate() {
        let lo = p.basis.offsets[k];
        let hi = lo + sh.size();
        let mut c = 0.0;
        for i in lo..hi {
            for j in 0..n {
                c += 0.5 * (jg.a[i * n + j] - jf.a[i * n + j]) * d.a[i * n + j];
            }
        }
        rows.push((c, k));
    }
    let sum: f64 = rows.iter().map(|r| r.0).sum();
    rows.sort_by(|a, b| b.0.abs().partial_cmp(&a.0.abs()).unwrap());
    println!("  by shell (sum {sum:+.3e}); largest ten:");
    for (c, k) in rows.iter().take(10) {
        let sh = &p.basis.shells[*k];
        let atom = p.nuclei.iter().position(|(_, r)| (r[0] - sh.centre[0]).abs() < 1e-9 && (r[1] - sh.centre[1]).abs() < 1e-9 && (r[2] - sh.centre[2]).abs() < 1e-9);
        let zmin = sh.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
        println!("    shell {k:4} atom {:?} (Z {}) l {} smallest exponent {zmin:.4}: {c:+.3e}", atom, atom.map(|a| p.nuclei[a].0).unwrap_or(0.0), sh.l);
    }
    // The same split by smallest exponent, in decades.
    let mut decades = std::collections::BTreeMap::new();
    for (c, k) in &rows {
        let zmin = p.basis.shells[*k].exponents.iter().cloned().fold(f64::INFINITY, f64::min);
        *decades.entry(zmin.log10().floor() as i32).or_insert(0.0) += c;
    }
    for (dec, c) in decades {
        println!("    shells whose smallest exponent is in [1e{dec}, 1e{}): {c:+.3e}", dec + 1);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (snapshot, size, radial, steps) = (&args[0], args[1].parse::<usize>().unwrap(), args[2].parse::<usize>().unwrap(), args[3].parse::<usize>().unwrap());
    let snap = Snapshot::load(snapshot, 3);
    let mols = snap.cluster(0, size);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let n = p.basis.size;
    let load = |path: &str| -> Option<Matrix> {
        let bytes = std::fs::read(path).ok()?;
        if bytes.len() != 8 * n * n {
            return None;
        }
        let mut d = Matrix::zeros(n);
        for (k, c) in bytes.chunks_exact(8).enumerate() {
            d.a[k] = f64::from_le_bytes(c.try_into().unwrap());
        }
        println!("density read from {path}");
        Some(d)
    };
    let save = |path: &str, d: &Matrix| std::fs::write(path, d.a.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).expect("density saved");
    let (theta, lmax) = if radial >= 200 { (24, 20) } else if radial >= 150 { (20, 16) } else { (16, 12) };
    let spec = PoissonSpec { radial, theta, lmax, matrix_radial: 100, skip: 0.0, ..PoissonSpec::default() };
    let fit_path = format!("grid_vs_fit-{size}.density");
    let d_fit = load(&fit_path).unwrap_or_else(|| {
        let (s, _) = linear_solve(&p, 200, 1e-10, &Settings::default());
        println!("full fit: converged {} in {} steps, energy {:.10}", s.converged, s.iterations, s.energy);
        let d = total(&s.density_alpha, &s.density_beta);
        save(&fit_path, &d);
        d
    });
    let high_path = format!("grid_vs_fit-{size}.{steps}.density");
    let d_high = load(&high_path).unwrap_or_else(|| {
        let (g, _) = linear_solve(&p, steps, 1e-10, &Settings { grid_coulomb: Some(spec), ..Settings::default() });
        println!("grid solve after {} steps: energy {:.10}", g.iterations, g.energy);
        let d = total(&g.density_alpha, &g.density_beta);
        save(&high_path, &d);
        d
    });
    let (s, _, _) = one_electron(&p.basis, &p.nuclei);
    let fit = Fitted::new(&p.basis, p.auxiliary.as_ref().expect("an auxiliary basis"), &s);
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let mut egrids: Vec<(usize, usize, bool)> = vec![(p.radial, p.theta, p.prune)];
    for a in &args[4..] {
        let v: Vec<usize> = a.split(',').map(|x| x.parse().unwrap()).collect();
        egrids.push((v[0], v[1], v[2] != 0));
    }
    for (r, t, pr) in egrids {
        let egrid = molecular_pruned(&atoms, r, t, pr);
        let points = egrid.points.len();
        let grid = GridCoulomb::new(&p.basis, &atoms, egrid, spec);
        println!("== matrix grid ({r}, {t}, prune {pr}): {points} points");
        compare("the full fit's converged density", &p, &grid, &fit, &d_fit);
        compare(&format!("the grid solve's density after {steps} steps"), &p, &grid, &fit, &d_high);
    }
}
