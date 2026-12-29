//! The radial solver of `electrons::relativity` against NIST's atomic
//! reference data (Standard Reference Database 141), with NIST's functional:
//! `heavy_nist`. Sources and results in `runs/e8f/heavy/relativity.md`.
use phys::electrons::relativity::*;
#[path = "../tests/support/nist_functional.rs"]
mod nist_functional;
use nist_functional::*;

fn shells(core: &[usize], open: &[(usize, f64)]) -> Occupation {
    // `core[l]` full shells of each l, then the open ones.
    let mut o: Occupation = core.iter().enumerate().map(|(l, &n)| vec![[(2 * l + 1) as f64; 2]; n]).collect();
    for &(l, x) in open {
        o[l].push([x / 2.0; 2]);
    }
    o
}

fn main() {
    let atoms = [
        ("O", 8.0, shells(&[2, 0], &[(1, 4.0)])),
        ("Cl", 17.0, shells(&[3, 1], &[(1, 5.0)])),
        ("Fe", 26.0, shells(&[4, 2, 0], &[(2, 6.0)])),
        ("Ni", 28.0, shells(&[4, 2, 0], &[(2, 8.0)])),
        ("Cu", 29.0, shells(&[3, 2, 1], &[(0, 1.0)])),
        ("Kr", 36.0, shells(&[4, 3, 1], &[])),
        ("Ag", 47.0, shells(&[4, 3, 2], &[(0, 1.0)])),
        ("Sn", 50.0, shells(&[5, 3, 2], &[(1, 2.0)])),
    ];
    let c = 137.0359895;
    // What relativity in the *exchange* is worth to the valence: the Dirac
    // atom and its ion with and without it.
    if std::env::args().nth(1).as_deref() == Some("exchange") {
        for (name, z, o) in &atoms {
            let b: Vec<Vec<f64>> = (0..o.len()).map(|l| even_tempered(0.01, z * z * [1e6, 1e5, 1e3][l], 1.8)).collect();
            let mut ion = o.clone();
            // The outermost electron: p where the atom ends in p, else s.
            let l = if o[1].len() + 1 >= o[0].len() { 1 } else { 0 };
            for x in ion[l].last_mut().unwrap() { *x -= 0.5; }
            let found = [None, Some(c)].map(|light| {
                let xc = move |a: f64, b: f64, _: f64, _: f64, _: f64| lda_vwn(a, b, light);
                let run = |o: &Occupation| solve(&Problem { z: *z, nucleus: Nucleus::Point, light: c, treatment: Treatment::Dirac, exponents: &b, electrons: o, xc: Some(&xc), frozen: None, replaced: None, contracted: None, points: 300 });
                let (n, i) = (run(o), run(&ion));
                (n.energy, i.energy - n.energy, n.level(l, o[l].len() - 1), n.radius(l, o[l].len() - 1))
            });
            println!("{name}: relativistic exchange moves the total {:+.4} Ha, the ionisation {:+.6}, the outermost level {:+.6}, its radius {:+.4}%", found[1].0 - found[0].0, found[1].1 - found[0].1, found[1].2 - found[0].2, 100.0 * (found[1].3 / found[0].3 - 1.0));
        }
        return;
    }
    std::thread::scope(|s| {
        let runs: Vec<_> = atoms.iter().map(|(name, z, o)| s.spawn(move || {
            let mut text = String::new();
            let b: Vec<Vec<f64>> = (0..o.len()).map(|l| even_tempered(0.01, z * z * [1e6, 1e5, 1e3][l], 1.8)).collect();
            for t in [Treatment::None, Treatment::Dirac, Treatment::SpinFree] {
                let xc = |a: f64, b: f64, _: f64, _: f64, _: f64| lda_vwn(a, b, if t == Treatment::None { None } else { Some(c) });
                let r = solve(&Problem { z: *z, nucleus: Nucleus::Point, light: c, treatment: t, exponents: &b, electrons: o, xc: Some(&xc), frozen: None, replaced: None, contracted: None, points: 400 });
                text += &format!("{name} {t:?} E={:.6} converged={} {}\n   ", r.energy, r.converged, r.iterations);
                for x in r.levels.iter().filter(|x| x.spin == 0 && x.electrons > 0.0) {
                    text += &format!(" {}{}{} {:.6}", x.k + x.l + 1, ["s", "p", "d"][x.l], if x.j2 > 0 && x.l > 0 { format!("{}/2", x.j2) } else { String::new() }, x.energy);
                }
                text += "\n";
            }
            text
        })).collect();
        for r in runs { print!("{}", r.join().unwrap()); }
    });
}
