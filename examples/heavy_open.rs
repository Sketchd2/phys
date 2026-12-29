//! Open shells, no relativity: NIST's spin-polarised atoms on their stated
//! configurations, and where the energy's minimum over the 3d and 4s
//! occupations really is, which `element::derive` does not find for iron and
//! nickel. `[alpha, beta]` per open shell.
use phys::electrons::{functional::{evaluate, Functional}, relativity::*};
#[path = "../tests/support/nist_functional.rs"]
mod nist_functional;

fn main() {
    let build = |full: [usize; 3], open: &[(usize, [f64; 2])]| -> Occupation {
        let mut o: Occupation = (0..3).map(|l| vec![[(2 * l + 1) as f64; 2]; full[l]]).collect();
        for (l, x) in open { o[*l].push(*x); }
        while o.last().unwrap().is_empty() { o.pop(); }
        o
    };
    let run = |z: f64, o: &Occupation, xc: Xc| {
        let b: Vec<Vec<f64>> = (0..o.len()).map(|l| even_tempered(0.01, z * z * [1e5, 1e4, 1e2][l], 1.8)).collect();
        solve(&Problem { z, nucleus: Nucleus::Point, light: LIGHT, treatment: Treatment::None, exponents: &b, electrons: o, xc: Some(xc), frozen: None, replaced: None, contracted: None, points: 300 })
    };
    let lda = |a: f64, b: f64, x: f64, y: f64, z: f64| evaluate(Functional::Lda, a, b, x, y, z);
    let pbe = |a: f64, b: f64, x: f64, y: f64, z: f64| evaluate(Functional::Pbe, a, b, x, y, z);
    let vwn = |a: f64, b: f64, _: f64, _: f64, _: f64| nist_functional::lsd_vwn(a, b);
    let atoms: Vec<(&str, f64, Occupation, f64)> = vec![
        ("O", 8.0, build([2, 0, 0], &[(1, [3.0, 1.0])]), -74.527410),
        ("Cl", 17.0, build([3, 1, 0], &[(1, [3.0, 2.0])]), -458.671463),
        ("Fe d6s2", 26.0, build([4, 2, 0], &[(2, [5.0, 1.0])]), -1261.223291),
        ("Ni d8s2", 28.0, build([4, 2, 0], &[(2, [5.0, 3.0])]), -1505.615106),
        ("Ag", 47.0, build([4, 3, 2], &[(0, [1.0, 0.0])]), -5195.037351),
        ("Sn", 50.0, build([5, 3, 2], &[(1, [2.0, 0.0])]), -6019.972345),
        ("Cu", 29.0, build([3, 2, 1], &[(0, [1.0, 0.0])]), f64::NAN),
        ("Kr", 36.0, build([4, 3, 1], &[]), -2750.147940),
    ];
    std::thread::scope(|s| {
        let h: Vec<_> = atoms.iter().map(|(name, z, o, nist)| s.spawn(move || {
            let (v, l, p) = (run(*z, o, &vwn), run(*z, o, &lda), run(*z, o, &pbe));
            format!("{name}: NIST's functional {:.6} (NIST {nist:.6}); the engine's LDA {:.6}, PBE {:.6}; converged {} {} {}", v.energy, l.energy, p.energy, v.converged, l.converged, p.converged)
        })).collect();
        for x in h { println!("{}", x.join().unwrap()); }
    });
    // Published PBE, fully numerical: Lehtola 2023 (Ne, Ar) and 2020 (Xe).
    for (name, z, o, published) in [("Ne", 10.0, build([2, 1, 0], &[]), -128.8664277), ("Ar", 18.0, build([3, 2, 0], &[]), -527.3461288), ("Xe", 54.0, build([5, 4, 2], &[]), -7234.254478)] {
        println!("{name}: PBE {:.7} (published {published:.7})", run(z, &o, &pbe).energy);
    }
    // Iron with x minority electrons in 3d and 2 - x in 4s, and nickel likewise.
    for (name, z, whole) in [("Fe", 26.0, 1.0), ("Ni", 28.0, 3.0)] {
        for (fname, f) in [("LDA", &lda as &(dyn Fn(f64, f64, f64, f64, f64) -> (f64, [f64; 5]) + Sync)), ("PBE", &pbe)] {
            println!("{name} {fname}: electrons moved from minority 4s to 3d, energy, minority 3d and 4s levels");
            let (run, build) = (&run, &build);
            std::thread::scope(|s| {
                let h: Vec<_> = (0..=5).map(|k| s.spawn(move || {
                    let x = k as f64 * 0.2;
                    let r = run(z, &build([3, 2, 0], &[(0, [1.0, 1.0 - x]), (2, [5.0, whole + x])]), &|a, b, p, q, r| f(a, b, p, q, r));
                    let level = |l: usize, k: usize| r.levels.iter().find(|y| y.l == l && y.k == k && y.spin == 1).unwrap().energy;
                    format!("  {x:.1} {:.5} {:.4} {:.4}{}", r.energy, level(2, 0), level(0, 3), if r.converged { "" } else { " not converged" })
                })).collect();
                for x in h { println!("{}", x.join().unwrap()); }
            });
        }
    }
}
