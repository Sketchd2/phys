//! Whether an atom's derived basis changes with relativity: the search
//! `element::derive` makes (extend the tight and diffuse ends, narrow the
//! spacing, while the atom gains more than 1e-4 hartree), made again on the
//! atom's stated configuration with and without relativity; then the
//! contraction, as `derive` makes it, to the ions of half an electron either
//! way. `heavy_basis <Fe|Ni|Cu|Sn>`
use phys::electrons::{functional::{evaluate, Functional}, relativity::*};

type Ranges = Vec<(f64, f64, usize)>;
fn exps(r: &Ranges) -> Vec<Vec<f64>> {
    r.iter().map(|&(a, b, n)| (0..n).map(|k| a * b.powi(k as i32)).collect()).collect()
}

fn main() {
    let name = std::env::args().nth(1).unwrap();
    // Core shells per l, then (l, electrons) of the valence.
    let (z, full, open): (f64, [usize; 3], [(usize, f64); 2]) = match name.as_str() {
        "Fe" => (26.0, [3, 2, 0], [(0, 2.0), (2, 6.0)]),
        "Ni" => (28.0, [3, 2, 0], [(0, 2.0), (2, 8.0)]),
        "Cu" => (29.0, [3, 2, 0], [(0, 1.0), (2, 10.0)]),
        _ => (50.0, [4, 3, 2], [(0, 2.0), (1, 2.0)]),
    };
    // Charge moves on and off the s shell of a transition metal, the p of tin.
    let state = |q: f64| -> Occupation {
        let mut o: Occupation = (0..3).map(|l| vec![[(2 * l + 1) as f64; 2]; full[l]]).collect();
        for (i, (l, x)) in open.iter().enumerate() {
            let x = if (i == 0) == (z < 30.0) { x - q } else { *x };
            o[*l].push([x / 2.0; 2]);
        }
        o
    };
    let xc = |a: f64, b: f64, x: f64, y: f64, w: f64| evaluate(Functional::Lda, a, b, x, y, w);
    let neutral = state(0.0);
    let size = Nucleus::Gaussian { rms: 0.9e-5 * 1.88973 * (2.4 * z).cbrt() };
    let kinds = [("none", Treatment::None, Nucleus::Point), ("spin-free", Treatment::SpinFree, Nucleus::Point), ("spin-free, sized nucleus", Treatment::SpinFree, size), ("X2C-1e", Treatment::TwoComponent, Nucleus::Point)];
    std::thread::scope(|scope| {
        for (label, treatment, nucleus) in kinds {
            let (state, xc, neutral, name) = (&state, &xc, &neutral, &name);
            scope.spawn(move || {
                let solve_in = |r: &Ranges, o: &Occupation, contracted: Option<&[Vec<Vec<f64>>]>| {
                    let e = exps(r);
                    solve(&Problem { z, nucleus, light: LIGHT, treatment, exponents: &e, electrons: o, xc: Some(xc), frozen: None, replaced: None, contracted, points: 300 })
                };
                let energy = |r: &Ranges| { let s = solve_in(r, neutral, None); if s.converged { s.energy } else { f64::INFINITY } };
                let count = ((10.0 * z * z).ln() / 3f64.ln()).ceil() as usize + 3;
                let mut ranges: Ranges = (0..3).map(|l| (0.05 / (1 + l) as f64, 3.0, count)).collect();
                let mut e = energy(&ranges);
                loop {
                    let before = e;
                    for l in 0..3 {
                        for change in 0..3 {
                            loop {
                                let mut t = ranges.clone();
                                let (a, b, n) = t[l];
                                t[l] = match change {
                                    0 => (a / b, b, n + 1),
                                    1 => (a, b, n + 1),
                                    _ if b > 1.6 => { let span = b.powi(n as i32 - 1); let c = b.powf(0.85); (a, c, (span.ln() / c.ln()).ceil() as usize + 1) }
                                    _ => break,
                                };
                                let trial = energy(&t);
                                if trial >= e - 1e-4 { break; }
                                ranges = t;
                                e = trial;
                                if change == 2 { break; }
                            }
                        }
                    }
                    if e == before { break; }
                }
                let four = treatment == Treatment::SpinFree;
                let mut text = format!("{name} {label}: E {e:.5}");
                for (l, (a, b, n)) in ranges.iter().enumerate() {
                    text += &format!("  {} {n} from {a:.2e} to {:.2e} by {b:.3}", ["s", "p", "d"][l], a * b.powi(*n as i32 - 1));
                }
                if four {
                    // Four components are not contracted here.
                    println!("{text}");
                    return;
                }
                // The contraction: the atom's own orbitals, and diffuse
                // primitives freed until both ions are within 1e-4.
                let atom = solve_in(&ranges, neutral, None);
                let own: Vec<Vec<Vec<f64>>> = (0..3).map(|l| atom.levels.iter().filter(|x| x.l == l && x.spin == 0 && x.electrons > 0.0).map(|x| x.coefficients.clone()).collect()).collect();
                let ions = [state(0.5), state(-0.5)];
                let exact: Vec<f64> = ions.iter().map(|o| solve_in(&ranges, o, None).energy).collect();
                let error = |free: &[usize; 3]| -> f64 {
                    let mut c = own.clone();
                    for l in 0..3 {
                        for k in 0..free[l] {
                            let mut unit = vec![0.0; ranges[l].2];
                            unit[k] = 1.0;
                            c[l].push(unit);
                        }
                    }
                    ions.iter().zip(&exact).map(|(o, x)| (solve_in(&ranges, o, Some(&c)).energy - x).abs()).fold(0.0, f64::max)
                };
                let mut free = [1usize; 3];
                let mut err = error(&free);
                while err > 1e-4 && free.iter().sum::<usize>() < 30 {
                    let (l, best) = (0..3).map(|l| { let mut t = free; t[l] += 1; (l, error(&t)) }).min_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
                    free[l] += 1;
                    err = best;
                }
                let functions: usize = (0..3).map(|l| (2 * l + 1) * (own[l].len() + free[l])).sum();
                // The same, had the orbitals been contracted without relativity.
                let stale = {
                    let e = exps(&ranges);
                    let plain = solve(&Problem { z, nucleus, light: LIGHT, treatment: Treatment::None, exponents: &e, electrons: neutral, xc: Some(xc), frozen: None, replaced: None, contracted: None, points: 300 });
                    let c: Vec<Vec<Vec<f64>>> = (0..3).map(|l| {
                        let mut c: Vec<Vec<f64>> = plain.levels.iter().filter(|x| x.l == l && x.spin == 0 && x.electrons > 0.0).map(|x| x.coefficients.clone()).collect();
                        for k in 0..free[l] { let mut u = vec![0.0; ranges[l].2]; u[k] = 1.0; c.push(u); }
                        c
                    }).collect();
                    let q = solve_in(&ranges, neutral, Some(&c));
                    format!("orbitals contracted without relativity: energy {:.4} too high, last s level {:+.5} off", q.energy - atom.energy, q.level(0, own[0].len() - 1) - atom.level(0, own[0].len() - 1))
                };
                println!("{text}\n    {stale}\n    contracted {:?} + free {free:?} = {functions} functions without polarisation, ions within {err:.1e}", own.iter().map(|x| x.len()).collect::<Vec<_>>());
            });
        }
    });
}
