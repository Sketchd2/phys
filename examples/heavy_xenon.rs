//! Why xenon's PBE total differs from the published one: the same basis in
//! NIST's functional against NIST's total, then PBE over spacing, range and
//! points. A basis or grid at fault would move the second set.
use phys::electrons::{functional::{evaluate, Functional}, relativity::*};
#[path = "../tests/support/nist_functional.rs"]
mod nist_functional;

fn main() {
    let o: Occupation = [5, 4, 2].iter().enumerate().map(|(l, n)| vec![[(2 * l + 1) as f64; 2]; *n]).collect();
    let run = |xc: Xc, first: f64, more: f64, ratio: f64, points: usize| {
        let z = 54.0;
        let b: Vec<Vec<f64>> = (0..3).map(|l| even_tempered(first, z * z * [1e5, 1e4, 1e2][l] * more, ratio)).collect();
        solve(&Problem { z, nucleus: Nucleus::Point, light: LIGHT, treatment: Treatment::None, exponents: &b, electrons: &o, xc: Some(xc), frozen: None, replaced: None, contracted: None, points })
    };
    let pbe = |a: f64, b: f64, x: f64, y: f64, z: f64| evaluate(Functional::Pbe, a, b, x, y, z);
    let vwn = |a: f64, b: f64, _: f64, _: f64, _: f64| nist_functional::lsd_vwn(a, b);
    let run = &run;
    std::thread::scope(|s| {
        let mut h = vec![s.spawn(move || { let r = run(&vwn, 0.01, 1.0, 1.8, 300); format!("NIST's functional {:.6} (NIST -7228.856107) converged {}", r.energy, r.converged) })];
        for (first, more, ratio, points) in [(0.01, 1.0, 1.8, 300), (0.01, 1.0, 1.6, 300), (0.01, 1.0, 1.8, 600), (0.005, 10.0, 1.8, 400)] {
            h.push(s.spawn(move || { let r = run(&pbe, first, more, ratio, points); format!("PBE from {first} range x{more} ratio {ratio} points {points}: {:.6} converged {}", r.energy, r.converged) }));
        }
        for x in h { println!("{}", x.join().unwrap()); }
    });
}
