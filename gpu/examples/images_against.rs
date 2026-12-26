//! The card's sums over atoms' images against the processor's in double, on a
//! solved box: the potential point by point, the energy, the matrix, the forces.
//!
//! ```sh
//! cd gpu && cargo run --release --example images_against -- BOXES.txt ID STATE [RADIAL,THETA,LMAX]
//! ```
//! The first line of times is with sums that cost nothing (and mean nothing): what
//! the rest takes. `STATE` is the density `examples/force_time.rs` stored for that box. `FORCES=0`
//! leaves the forces out.
use phys::electrons::functional::Functional;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{BoxCoulomb, BoxSpec};
use phys::electrons::linear::images::{set_image_engine, ImageEngine, Pulled, Reached};
use phys::electrons::linear::periodic::{grid, Cell};
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::molecule::Molecule;
use std::sync::Arc;
use std::time::Instant;

/// Answers nothing, at once: what is left is what no card could take away.
struct Nothing;

impl ImageEngine for Nothing {
    fn potential(&self, at: &Reached) -> Option<Vec<f64>> {
        Some(vec![0.0; at.points.len()])
    }

    fn pulled(&self, at: &Reached, _: &[f64]) -> Option<Pulled> {
        Some(Pulled { potential: vec![0.0; at.points.len()], gradient: vec![[0.0; 3]; at.atoms.len()], sources: at.atoms.iter().map(|a| vec![0.0; a.u.len()]).collect() })
    }

    fn name(&self) -> &str {
        "nothing"
    }
}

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
    let bytes = std::fs::read(&a[2]).expect("the stored solution");
    let half: Vec<f64> = bytes.chunks(8).take(m * m).map(|b| f64::from_le_bytes(b.try_into().expect("eight bytes"))).collect();
    let d = Matrix { n: m, a: half.iter().map(|x| 2.0 * x).collect() };
    let mut spec = PoissonSpec::default();
    let mut theta = p.theta;
    if let Some(g) = a.get(3) {
        let g: Vec<usize> = g.split(',').map(|x| x.parse().expect("a count")).collect();
        spec = PoissonSpec { radial: g[0], theta: g[1], lmax: g[2], matrix_radial: g[0], ..spec };
        theta = g[1];
    }
    let cell = Cell::cubic(edge);
    let at: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let charges: Vec<f64> = p.nuclei.iter().map(|x| x.0).collect();
    let owner: Vec<usize> = p.basis.shells.iter().map(|s| p.nuclei.iter().position(|(_, x)| (0..3).all(|k| (x[k] - s.centre[k]).abs() < 1e-10)).expect("every shell sits on a nucleus")).collect();
    let g = grid(&cell, &at, spec.matrix_radial, theta, p.prune);
    let (weights, count) = (g.weights.clone(), g.points.len());
    let c = BoxCoulomb::new(&p.basis, cell, &at, &charges, g, BoxSpec::new(spec, 1.5));
    let forces = std::env::var("FORCES").map_or(true, |f| f != "0");
    let run = |what: &str| {
        let clock = Instant::now();
        let v = c.potential_of(&d).0;
        let t = clock.elapsed().as_secs_f64();
        let (j, e) = c.build(&d);
        let clock = Instant::now();
        let g = if forces { c.gradient(&p.basis, &d, &owner) } else { Vec::new() };
        println!("{what}: potential {t:.1} s, forces {:.1} s, energy {e:.10}", clock.elapsed().as_secs_f64());
        (v, j, e, g)
    };
    set_image_engine(Some(Arc::new(Nothing)));
    run("no images");
    set_image_engine(None);
    let want = run("processor");
    println!("{}", phys_gpu::install_images().unwrap_or_else(|why| panic!("no card: {why}")));
    let got = run("card");
    set_image_engine(None);
    let off: Vec<f64> = want.0.iter().zip(&got.0).map(|(a, b)| b - a).collect();
    let volume: f64 = weights.iter().sum();
    let rms = (off.iter().map(|x| x * x).sum::<f64>() / count as f64).sqrt();
    let by_volume = (off.iter().zip(&weights).map(|(x, w)| w * x * x).sum::<f64>() / volume).sqrt();
    println!("{count} points: the potential off by {:.2e} at most, {rms:.2e} rms, {by_volume:.2e} rms by volume", off.iter().fold(0.0f64, |w, x| w.max(x.abs())));
    println!("the energy off by {:.2e} Ha; the matrix by {:.2e} at most", got.2 - want.2, want.1.a.iter().zip(&got.1.a).fold(0.0f64, |w, (a, b)| w.max((a - b).abs())));
    if forces {
        let d: Vec<f64> = want.3.iter().flatten().zip(got.3.iter().flatten()).map(|(a, b)| b - a).collect();
        println!("the forces off by {:.2e} Ha/bohr at most, {:.2e} rms", d.iter().fold(0.0f64, |w, x| w.max(x.abs())), (d.iter().map(|x| x * x).sum::<f64>() / d.len() as f64).sqrt());
    }
}
