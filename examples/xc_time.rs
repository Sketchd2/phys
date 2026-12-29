//! The exchange-correlation's time in a box, taken apart, from a stored density
//! (`examples/force_time.rs` stores one), and its numbers against a reference
//! (`runs/e8f/hogg/children/exchange-correlation.md`).
//!
//! `cargo run --release --example xc_time -- BOXES.txt ID STATE REFERENCE [coarse full forces]`
//! writes `REFERENCE` (energies, matrices and forces) if it is missing and
//! compares with it if not. `TIMES=n` repeats each part and gives its least.
use phys::electrons::functional::Functional;
use phys::electrons::linalg::{Matrix, DENSITY_CUTOFF};
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, xc_gradient_on_grid, Cell};
use phys::electrons::linear::xc;
use phys::electrons::molecule::Molecule;
use phys::electrons::values;
use std::time::Instant;

pub fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the arrangements");
    let mut lines = text.lines().skip_while(|l| l.split_whitespace().nth(1) != Some(a[1].as_str()));
    let h: Vec<&str> = lines.next().expect("that arrangement").split_whitespace().collect();
    let (edge, n) = (h[2].parse::<f64>().expect("an edge"), h[3].parse::<usize>().expect("a count"));
    let atoms: Vec<Vec<f64>> = lines.take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
    let mut p = Molecule { z: atoms.iter().map(|x| x[0] as u32).collect(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let wants = |what: &str| a.len() < 5 || a[4..].iter().any(|w| w == what);
    let times: usize = std::env::var("TIMES").map_or(1, |t| t.parse().expect("a count"));
    let m = p.basis.size;
    let bytes = std::fs::read(&a[2]).expect("the stored solution");
    let d = Matrix { n: m, a: bytes.chunks(8).take(m * m).map(|b| f64::from_le_bytes(b.try_into().expect("eight bytes"))).collect() };
    let cell = Cell::cubic(edge);
    let at: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    fn least<T>(times: usize, name: &str, f: &dyn Fn() -> T) -> T {
        let mut best = f64::INFINITY;
        let mut out = None;
        for _ in 0..times {
            let clock = Instant::now();
            out = Some(f());
            best = best.min(clock.elapsed().as_secs_f64());
        }
        println!("  {name:<44} {best:8.3} s");
        out.expect("once at least")
    }
    // What is compared: a name and its numbers.
    let mut made: Vec<(String, Vec<f64>)> = Vec::new();
    for (level, radial, theta) in [("coarse", 50, 10), ("full", p.radial, p.theta)] {
        if !wants(level) && !(level == "full" && wants("forces")) {
            continue;
        }
        let g = least(1, "the grid", &|| grid(&cell, &at, radial, theta, p.prune));
        let (lo, hi) = extent(&g);
        let images = box_basis(&p.basis, &cell, lo, hi);
        let batches = least(1, "its batches", &|| box_batches(&images, &g));
        let (mut nk, mut np, mut nk2, mut ns) = (0, 0, 0.0, 0);
        for (pts, _, f, s) in &batches.batches {
            np += pts.len();
            nk += pts.len() * f.len();
            nk2 += pts.len() as f64 * (f.len() as f64).powi(2);
            ns += pts.len() * s.len();
        }
        println!("{level} ({radial}, {theta}): {np} points in {} batches, {:.0} functions and {:.0} shells a point; {:.1} GB of values and gradients; {:.2e} multiply-adds a matrix", batches.batches.len(), nk as f64 / np as f64, ns as f64 / np as f64, nk as f64 * 32.0 / 1e9, nk2);
        let basis = &images.basis;
        if wants(level) {
            for grad in [false, true] {
                least(times, if grad { "values and gradients alone" } else { "values alone" }, &|| {
                    let next = std::sync::atomic::AtomicUsize::new(0);
                    std::thread::scope(|s| {
                        for _ in 0..std::thread::available_parallelism().map_or(1, |w| w.get()) {
                            s.spawn(|| {
                                let mut v = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
                                loop {
                                    let bi = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                    let Some((pts, _, f, shells)) = batches.batches.get(bi) else { break };
                                    v.iter_mut().for_each(|v| v.resize(pts.len() * f.len(), 0.0));
                                    let [phi, x, y, z] = &mut v;
                                    values::over_points(basis, &shells.all(), batches.slots_of(bi), pts, phi, grad.then_some([x, y, z]));
                                }
                            });
                        }
                    });
                });
            }
            let (e, s) = least(times, "the slopes at the points", &|| xc::slopes(basis, &batches, g.points.len(), p.functional, &d, &d, DENSITY_CUTOFF, None));
            let v = least(times, "their matrix", &|| xc::matrix_of_slopes(basis, &batches, &s[0], m, true));
            made.push((format!("{level} energy"), vec![e]));
            made.push((format!("{level} matrix"), v.a));
            let (e, v, _) = least(times, "both as a step without a card makes them", &|| xc::exchange_correlation_and(basis, &batches, p.functional, &d, &d, DENSITY_CUTOFF, None));
            made.push((format!("{level} energy at once"), vec![e]));
            made.push((format!("{level} matrix at once"), v.a));
        }
        if level == "full" && wants("forces") {
            let owner: Vec<usize> = p.basis.shells.iter().map(|s| p.nuclei.iter().position(|(_, x)| *x == s.centre).expect("on a nucleus")).collect();
            let f = least(times, "forces", &|| xc_gradient_on_grid(&p.basis, &cell, &at, &owner, &g, basis, &batches, p.functional, &d, &d, DENSITY_CUTOFF));
            made.push(("forces".into(), f.into_iter().flatten().collect()));
        }
    }
    // One file a quantity: REFERENCE.name.
    for (name, x) in &made {
        let path = format!("{}.{}", a[3], name.replace(' ', "-"));
        match std::fs::read(&path) {
            Ok(b) => {
                let was: Vec<f64> = b.chunks(8).map(|b| f64::from_le_bytes(b.try_into().expect("eight bytes"))).collect();
                assert_eq!(was.len(), x.len(), "{name}: another size");
                let off = x.iter().zip(&was).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
                println!("{name}: off the reference by {off:.1e}");
            }
            Err(_) => std::fs::write(&path, x.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).expect("the reference can be written"),
        }
    }
}
