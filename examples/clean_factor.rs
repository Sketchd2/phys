//! Whether factoring the density in the orthonormal basis lets the density
//! factor run on the engine's own basis (`Settings::clean_density`,
//! `runs/e8f/perf/options/clean-factor.md`). Solves two waters in a box
//! of 11.75 bohr.
//!
//! ```sh
//! PHYS_PROFILE=1 cargo run --release --example clean_factor -- CUT plain|clean CUTOFF STEPS [forces]
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::periodic::{overlap_kinetic, Cell};
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{gradient, solve, CoulombGradient, Inverse, Periodic, Settings};
use phys::electrons::molecule::Molecule;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A uniform random rotation matrix (Shoemake).
fn rotation(rng: &mut Rng) -> [[f64; 3]; 3] {
    let (u1, u2, u3) = (rng.next(), rng.next(), rng.next());
    let tau = 2.0 * std::f64::consts::PI;
    let (a, b) = ((1.0 - u1).sqrt(), u1.sqrt());
    let (w, x, y, z) = (a * (tau * u2).sin(), a * (tau * u2).cos(), b * (tau * u3).sin(), b * (tau * u3).cos());
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// The waters' atoms (O, H, H per water), bohr.
fn waters(side: usize, spacing: f64) -> Vec<[f64; 3]> {
    let shape = [[0.0, 0.0, 0.0], [0.0, 1.43, 1.1], [0.0, -1.43, 1.1]];
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let mut out = Vec::new();
    for i in 0..side {
        for j in 0..side {
            for k in 0..side {
                let o = [(i as f64 + 0.5) * spacing, (j as f64 + 0.5) * spacing, (k as f64 + 0.5) * spacing];
                let r = rotation(&mut rng);
                for s in shape {
                    let mut p = o;
                    for a in 0..3 {
                        p[a] += r[a][0] * s[0] + r[a][1] * s[1] + r[a][2] * s[2];
                    }
                    out.push(p);
                }
            }
        }
    }
    out
}

fn mul(a: &Matrix, b: &Matrix) -> Matrix {
    let n = a.n;
    let mut c = Matrix::zeros(n);
    for i in 0..n {
        for k in 0..n {
            let x = a.a[i * n + k];
            for j in 0..n {
                c.a[i * n + j] += x * b.a[k * n + j];
            }
        }
    }
    c
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let cut: f64 = a[0].parse().expect("a cut");
    let clean = a[1] == "clean";
    let cutoff: f64 = a[2].parse().expect("a cutoff");
    let steps: usize = a[3].parse().expect("steps");
    // Eight waters' box at the liquid's 203 cubic bohr each; the two waters are
    // hydrogen-bonded, oxygens 5.5 bohr apart. (Two in a box of their own share
    // at that density, 7.4 bohr, fail the solver's conditioning gate at
    // cut 0.1: 7.8e-6 against 1e-6 allowed.)
    let edge = 2.0 * 203f64.cbrt();
    let positions: Vec<[f64; 3]> = [
        [0.0, 0.0, 0.0], [1.804, 0.0, 0.0], [-0.452, 1.746, 0.0],
        [5.5, 0.0, 0.0], [6.6, 0.0, 1.43], [6.6, 0.0, -1.43],
    ].iter().map(|x| [x[0] + 0.5 * edge - 3.0, x[1] + 0.5 * edge - 0.5, x[2] + 0.5 * edge]).collect();
    // WATERS=8: `box_cost`'s eight, for the noise and the time at that size.
    let positions = if std::env::var("WATERS").is_ok_and(|w| w == "8") { waters(2, 203f64.cbrt()) } else { positions };
    // SHIFT=0.005 moves the first oxygen along x, for the slope of the energy.
    let mut positions = positions;
    positions[0][0] += std::env::var("SHIFT").ok().map_or(0.0, |v| v.parse::<f64>().expect("a length"));
    let z: Vec<u32> = positions.chunks(3).flat_map(|_| [8, 1, 1]).collect();
    let mut p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    p.guess = None;
    if cut > 0.0 {
        p.basis = p.basis.cut_by(cut, &std::env::var("PHYS_BASIS_DROP").unwrap_or_default());
    }
    let cell = Cell::cubic(edge);
    println!("{} waters, box {edge:.3} bohr, cut {cut}, {} functions, {} density, factor cutoff {cutoff:e}", p.nuclei.len() / 3, p.basis.size, a[1]);
    let clock = std::time::Instant::now();
    // REDUNDANT=1e-8 leaves out the overlap's directions below it.
    let inverse = std::env::var("REDUNDANT").ok().map_or(Inverse::NewtonSchulz, |v| Inverse::WithoutRedundant(v.parse().expect("a threshold")));
    let settings = Settings { inverse, grid_coulomb: Some(PoissonSpec::default()), periodic: Some(Periodic::new(cell, 1.5)), clean_density: clean, density_cutoff: cutoff, ..Settings::default() };
    let (s, rep) = solve(&p, steps, 1e-9, &settings);
    let (sm, _) = overlap_kinetic(&p.basis, &cell);
    let ds = mul(&s.density_alpha, &sm);
    let dsd = mul(&ds, &s.density_alpha);
    let worst = |x: &Matrix, y: &Matrix| x.a.iter().zip(&y.a).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    let top = (0..sm.n).map(|i| s.density_alpha.a[i * sm.n + i]).fold(0.0, f64::max);
    let tr: f64 = (0..sm.n).map(|i| ds.a[i * sm.n + i]).sum();
    println!(
        "kept {} of {}; energy {:.12} ({} steps, converged {}); whitening {:.1e}; electrons off {:.1e}; DSD - D {:.1e} of a largest diagonal {top:.2e}; Coulomb {:.1} s, xc {:.1} s, purification {:.1} s; all {:.0} s",
        s.kept, sm.n, s.energy, s.iterations, s.converged, rep.whitening, tr - p.alpha, worst(&dsd, &s.density_alpha), s.timing[2], s.timing[3], s.timing[4], clock.elapsed().as_secs_f64()
    );
    // The forces, from the same density and its energy-weighted one.
    if a.get(4).is_some_and(|x| x == "forces") {
        let clock = std::time::Instant::now();
        for g in gradient(&p, &s, &settings, CoulombGradient::Exact) {
            println!("G {:.12} {:.12} {:.12}", g[0], g[1], g[2]);
        }
        println!("forces {:.1} s", clock.elapsed().as_secs_f64());
    }
}
