//! An atom in the engine's solver with relativity, against the Dirac equation without spin (`runs/e8f/heavy/relativity.md`, section 8).
//! `dressed_atoms Z...`: for each, its dressing's time; then, in LDA and in one generous basis, what relativity does to the total, to taking
//! the last s electron away and to the levels, in the engine and in the reference.
use phys::electrons::atom::{solve_dressed, Atom};
use phys::electrons::dressed::{nuclear_radius, Dressing};
use phys::electrons::functional::{evaluate, Functional};
use phys::electrons::relativity::{self, even_tempered, Nucleus, Occupation, Treatment, LIGHT};

fn e(n: &str, d: f64) -> f64 {
    std::env::var(n).map_or(d, |x| x.parse().unwrap())
}

fn main() {
    for z in std::env::args().skip(1).map(|x| x.parse::<u32>().unwrap()) {
        let clock = std::time::Instant::now();
        let d = Dressing::of(z);
        let took = clock.elapsed().as_secs_f64();
        let zf = z as f64;
        let exponents: Vec<Vec<f64>> = [(0.02, e("TS", 1e9)), (0.02, e("TP", 1e8)), (0.03, 1e4), (0.05, 1e3)].iter().map(|&(a, b)| even_tempered(a, b, 2.0)).collect();
        let functions: Vec<Vec<Vec<(f64, f64)>>> = exponents.iter().map(|e| e.iter().map(|&a| vec![(a, 1.0)]).collect()).collect();
        let unpaired = if z % 2 == 1 { 1.0 } else if z == 26 { 4.0 } else if z == 50 || z == 28 || z == 8 { 2.0 } else { 0.0 };
        let of = |more: f64, with: Option<&Dressing>| solve_dressed(zf, 0.5 * (zf + unpaired), 0.5 * (zf - unpaired) - more, &functions, Functional::Lda, 500, 1e-10, with);
        // Told the engine's own filling, the reference is the same state.
        let lda = |a: f64, b: f64, x: f64, y: f64, w: f64| evaluate(Functional::Lda, a, b, x, y, w);
        let reference = |a: &Atom, treatment| {
            let mut e: Occupation = vec![Vec::new(); 4];
            for (l, spin, _, share) in a.levels.iter().filter(|x| x.3 > 0.0) {
                let n = share * (2 * l + 1) as f64;
                match e[*l].iter_mut().find(|x| x[*spin] == 0.0) {
                    Some(x) => x[*spin] = n,
                    None => e[*l].push(if *spin == 0 { [n, 0.0] } else { [0.0, n] }),
                }
            }
            while e.last().is_some_and(|x| x.is_empty()) {
                e.pop();
            }
            let nucleus = Nucleus::Gaussian { rms: nuclear_radius(z) };
            relativity::solve(&relativity::Problem { z: zf, nucleus, light: LIGHT, treatment, exponents: &exponents[..e.len()], electrons: &e, xc: Some(&lda), frozen: None, replaced: None, contracted: None, points: 300 })
        };
        // What relativity does at one filling, so that a level crossing does not come into it: the relativistic atom's.
        let (atom, ion) = (of(0.0, Some(&d)), of(1.0, Some(&d)));
        let (ra, ri) = (reference(&atom, Treatment::SpinFree), reference(&ion, Treatment::SpinFree));
        println!("{z}: dressed in {took:.1} s with {} charges; settled {} {}", d.charges.len(), atom.converged, ion.converged);
        println!("  total {:.6}, Dirac's {:.6}; ionisation {:.6}, Dirac's {:.6}: {:+.3} mHa", atom.energy, ra.energy, ion.energy - atom.energy, ri.energy - ra.energy, 1e3 * (ion.energy - atom.energy - ri.energy + ra.energy));
        let plain = (of(0.0, None), of(1.0, None));
        println!("  relativity on the ionisation {:+.3} mHa", 1e3 * (ion.energy - atom.energy - plain.1.energy + plain.0.energy));
        for l in 0..4 {
            let mine: Vec<f64> = atom.levels.iter().filter(|x| x.0 == l && x.1 == 0 && x.3 > 0.0).map(|x| x.2).collect();
            let theirs: Vec<f64> = ra.levels.iter().filter(|x| x.l == l && x.spin == 0 && x.electrons > 0.0).map(|x| x.energy).collect();
            if !mine.is_empty() {
                println!("  l {l}: {}", mine.iter().zip(&theirs).map(|(a, b)| format!("{a:.4} ({:+.3})", 1e3 * (a - b))).collect::<Vec<_>>().join(" "));
            }
        }
    }
}
