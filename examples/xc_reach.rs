//! How many basis functions each exchange-correlation batch must carry, on water
//! clusters cut from a snapshot, at the screen `scf::Batches` uses (a function
//! is kept where its value or gradient can exceed 1e-12 anywhere in the batch's
//! box) and at looser ones. No solve: geometry and basis only, so it runs at
//! sizes the solver cannot reach yet.
//!
//! The exchange-correlation build costs about `points x k^2` per batch (`X = Phi D`
//! and `Phi^T A`), so `sum np k^2` is its work, and how that grows with the number
//! of waters is the exponent `runs/e8f/hogg/timing8.txt` measured (3.04 over 1 to
//! 4 waters). If `k` stops growing once the cluster is wider than the functions
//! reach, the work becomes linear; this measures where that happens.
//!
//! ```sh
//! cargo run --release --example xc_reach -- SNAPSHOT 1 2 4 8 16 32
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::grid::molecular_pruned;
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::Batches;
use phys::pairs::Snapshot;
use std::time::Instant;

/// The same bound as `scf::shell_bound`: the largest `|r^l exp(-a r^2)|`, times
/// `(1 + 2 a r)` for the gradient, anywhere at distance `>= d` from the centre.
fn shell_bound(l: usize, a: f64, coef: f64, d: f64) -> f64 {
    let peak = if l == 0 { 0.0 } else { (l as f64 / (2.0 * a)).sqrt() };
    let r = d.max(peak);
    coef.abs() * r.powi(l as i32) * (-a * r * r).exp() * (1.0 + 2.0 * a * r + l as f64 / r.max(1e-12))
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let snap = Snapshot::load(&args[0], 3);
    let taus = [1e-12, 1e-10, 1e-8, 1e-6, 1e-4];
    // FLOOR=a: leave primitives with exponent below `a` out of the bound, an estimate of
    // what a basis without them would reach (not a real basis: nothing is renormalised).
    let floor: f64 = std::env::var("FLOOR").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
    println!("# primitives below exponent {floor} left out of the bound");
    println!("# waters functions points batches | per tau: mean k, max k, work sum(np k^2)/1e9  (taus {taus:?})");
    for size in args[1..].iter().map(|s| s.parse::<usize>().unwrap()) {
        let t = Instant::now();
        let mols = snap.cluster(0, size);
        let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
        let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
        let problem = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        let basis = &problem.basis;
        let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
        let grid = molecular_pruned(&atoms, problem.radial, problem.theta, problem.prune);
        let batches = Batches::new(basis, &grid);
        let mut line = format!("{size} {} {} {}", basis.size, grid.points.len(), batches.batches.len());
        for &tau in &taus {
            let (mut ksum, mut kmax, mut work, mut npts) = (0.0, 0usize, 0.0, 0.0);
            for (pts, _, _, shells) in &batches.batches {
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for p in pts {
                    for d in 0..3 {
                        lo[d] = lo[d].min(p[d]);
                        hi[d] = hi[d].max(p[d]);
                    }
                }
                let mut k = 0;
                for is in shells.all() {
                    let sh = &basis.shells[is];
                    let d2: f64 = (0..3)
                        .map(|d| {
                            let x = sh.centre[d];
                            let gap = if x < lo[d] { lo[d] - x } else if x > hi[d] { x - hi[d] } else { 0.0 };
                            gap * gap
                        })
                        .sum();
                    let bound: f64 = sh.exponents.iter().zip(&sh.coefficients).filter(|(a, _)| **a >= floor).map(|(a, c)| shell_bound(sh.l, *a, *c, d2.sqrt())).sum();
                    if bound > tau {
                        k += sh.size();
                    }
                }
                let np = pts.len() as f64;
                ksum += np * k as f64;
                npts += np;
                kmax = kmax.max(k);
                work += np * (k * k) as f64;
            }
            line += &format!(" | {:.0} {} {:.3}", ksum / npts, kmax, work / 1e9);
        }
        println!("{line}   ({:.1} s)", t.elapsed().as_secs_f64());
    }
}
