//! Every relativistic treatment of `electrons::relativity` on the same atoms,
//! basis, grid and functional, against the exact ones (stage E10's
//! measurement; `runs/e8f/heavy/relativity.md`). `heavy_candidates <lda|pbe> <atom>...`
//!
//! Energies in hartree, radii in bohr. `ionise` and `promote` are differences
//! of self-consistent totals between the configurations stated below, spins
//! equal, which is the only thing the Dirac equation can be asked here.
use phys::electrons::{functional::{evaluate, Functional}, relativity::*};

/// Name, charge, full shells of each `l`, the open or outermost shells, and the
/// same with one electron gone and with one moved. `(l, k, electrons)`.
type State = Vec<(usize, usize, f64)>;

fn atoms() -> Vec<(&'static str, f64, [usize; 3], State, State, State)> {
    vec![
        ("O", 8.0, [1, 0, 0], vec![(0, 1, 2.0), (1, 0, 4.0)], vec![(0, 1, 2.0), (1, 0, 3.0)], vec![(0, 1, 1.0), (1, 0, 5.0)]),
        ("Cl", 17.0, [2, 1, 0], vec![(0, 2, 2.0), (1, 1, 5.0)], vec![(0, 2, 2.0), (1, 1, 4.0)], vec![(0, 2, 1.0), (1, 1, 6.0)]),
        ("Fe", 26.0, [3, 2, 0], vec![(0, 3, 2.0), (2, 0, 6.0)], vec![(0, 3, 1.0), (2, 0, 6.0)], vec![(0, 3, 1.0), (2, 0, 7.0)]),
        ("Ni", 28.0, [3, 2, 0], vec![(0, 3, 2.0), (2, 0, 8.0)], vec![(0, 3, 1.0), (2, 0, 8.0)], vec![(0, 3, 1.0), (2, 0, 9.0)]),
        ("Cu", 29.0, [3, 2, 0], vec![(0, 3, 1.0), (2, 0, 10.0)], vec![(0, 3, 0.0), (2, 0, 10.0)], vec![(0, 3, 2.0), (2, 0, 9.0)]),
        ("Ag", 47.0, [4, 3, 1], vec![(0, 4, 1.0), (2, 1, 10.0)], vec![(0, 4, 0.0), (2, 1, 10.0)], vec![(0, 4, 2.0), (2, 1, 9.0)]),
        ("Sn", 50.0, [4, 3, 2], vec![(0, 4, 2.0), (1, 3, 2.0)], vec![(0, 4, 2.0), (1, 3, 1.0)], vec![(0, 4, 1.0), (1, 3, 3.0)]),
    ]
}

fn occupation(full: &[usize; 3], state: &State) -> Occupation {
    let lmax = (0..3).filter(|&l| full[l] > 0 || state.iter().any(|s| s.0 == l)).max().unwrap();
    let mut o: Occupation = (0..=lmax).map(|l| vec![[(2 * l + 1) as f64; 2]; full[l]]).collect();
    for &(l, k, x) in state {
        assert_eq!(o[l].len(), k);
        o[l].push([x / 2.0; 2]);
    }
    o
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let functional = if args[0] == "pbe" { Functional::Pbe } else { Functional::Lda };
    let xc = |a: f64, b: f64, x: f64, y: f64, z: f64| evaluate(functional, a, b, x, y, z);
    for (name, z, full, neutral, ion, moved) in atoms() {
        if args.len() > 1 && !args[1..].iter().any(|a| a == name) {
            continue;
        }
        let states = [&neutral, &ion, &moved].map(|s| occupation(&full, s));
        let exponents: Vec<Vec<f64>> = (0..states[0].len()).map(|l| even_tempered(0.01, z * z * [1e6, 1e5, 1e3][l], 1.8)).collect();
        let run = |treatment, electrons: &Occupation, frozen: Option<&Field>, replaced: Option<&Field>, nucleus| {
            let s = solve(&Problem { z, nucleus, light: LIGHT, treatment, exponents: &exponents, electrons, xc: Some(&xc), frozen, replaced, contracted: None, points: 400 });
            if !s.converged {
                println!("{name} {treatment:?} NOT CONVERGED");
            }
            s
        };
        let atom = run(Treatment::SpinFree, &states[0], None, None, Nucleus::Point);
        let own = |f: &Field| decoupled_field(&Problem { z, nucleus: Nucleus::Point, light: LIGHT, treatment: Treatment::TwoComponentInAtom, exponents: &exponents, electrons: &states[0], xc: Some(&xc), frozen: Some(f), replaced: None, contracted: None, points: 400 });
        let own_field = own(&atom.field);
        // The same field with its zero moved down by half a hartree: what the
        // tails of a molecule's or a crystal's other atoms do to it.
        let moved_zero = Field { v: atom.field.v.iter().map(|v| v - 0.5).collect(), w: atom.field.w.clone() };
        let z4 = |scaled, in_atom| Treatment::Zora { scaled, in_atom };
        // An rms radius of about the nucleus's size, 0.9 fm times A^(1/3) with A = 2.4 Z:
        // only to see whether the size matters at all.
        let size = Nucleus::Gaussian { rms: 0.9e-5 * 1.88973 * (2.4 * z).cbrt() };
        let list = [
            ("none", Treatment::None, None, Nucleus::Point),
            ("Dirac", Treatment::Dirac, None, Nucleus::Point),
            ("Dirac, sized nucleus", Treatment::Dirac, None, size),
            ("spin-free", Treatment::SpinFree, None, Nucleus::Point),
            ("X2C-1e", Treatment::TwoComponent, None, Nucleus::Point),
            ("X2C in atom", Treatment::TwoComponentInAtom, Some(&atom.field), Nucleus::Point),
            ("X2C in atom, own field", Treatment::TwoComponentInAtom, Some(&atom.field), Nucleus::Point),
            ("DKH2", Treatment::DouglasKroll, None, Nucleus::Point),
            ("ZORA", z4(false, false), None, Nucleus::Point),
            ("ZORA scaled", z4(true, false), None, Nucleus::Point),
            ("ZORA in atom", z4(false, true), Some(&atom.field), Nucleus::Point),
            ("ZORA in atom, scaled", z4(true, true), Some(&atom.field), Nucleus::Point),
            ("ZORA in atom, zero -0.5", z4(false, true), Some(&moved_zero), Nucleus::Point),
            ("X2C in atom, zero -0.5", Treatment::TwoComponentInAtom, Some(&moved_zero), Nucleus::Point),
        ];
        let rows: Vec<String> = std::thread::scope(|scope| {
            let handles: Vec<_> = list.iter().map(|(label, t, f, nucleus)| {
                let (run, states, neutral) = (&run, &states, &neutral);
                let own = &own_field;
                scope.spawn(move || {
                    let r: Vec<Solution> = states.iter().map(|o| run(*t, o, *f, if label.contains("own field") { Some(own) } else { None }, *nucleus)).collect();
                    let mut s = format!("{name:2} {label:24} E {:.6} ionise {:.6} promote {:.6} 1s {:.4}", r[0].energy, r[1].energy - r[0].energy, r[2].energy - r[0].energy, r[0].level(0, 0));
                    for &(l, k, _) in neutral {
                        s += &format!(" {}{} {:.6} r {:.5}", l + k + 1, ["s", "p", "d"][l], r[0].level(l, k), r[0].radius(l, k));
                    }
                    s
                })
            }).collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        println!("{}", rows.join("\n"));
    }
}
