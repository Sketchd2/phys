//! The recommended scalar treatment where it is least like the free atom it
//! was derived in: the ions of an oxide and an emptied core. Energy against
//! the neutral atom, each treatment less the spin-free Dirac equation's, mHa.
use phys::electrons::{functional::{evaluate, Functional}, relativity::*};
fn main() {
    let xc = |a: f64, b: f64, x: f64, y: f64, z: f64| evaluate(Functional::Pbe, a, b, x, y, z);
    // name, z, neutral shells per l (electrons), then changes (l, k, by).
    type Case = (&'static str, f64, Vec<Vec<f64>>, Vec<(&'static str, Vec<(usize, usize, f64)>)>);
    let core = |n: usize, l: usize| vec![(4 * l + 2) as f64; n];
    let mut fe = vec![core(4, 0), core(2, 1), vec![6.0]];
    let mut cu = vec![core(3, 0), core(2, 1), core(1, 2)];
    cu[0].push(1.0);
    let mut sn = vec![core(5, 0), core(3, 1), core(2, 2)];
    sn[1].push(2.0);
    let cases: Vec<Case> = vec![
        ("O", 8.0, vec![core(2, 0), vec![4.0]], vec![("O 2-, 1 e more", vec![(1, 0, 1.0)]), ("O 6+", vec![(1, 0, -4.0), (0, 1, -2.0)]), ("O with a 1s hole", vec![(0, 0, -1.0)])]),
        ("Fe", 26.0, std::mem::take(&mut fe), vec![("Fe 2+", vec![(0, 3, -2.0)]), ("Fe 3+", vec![(0, 3, -2.0), (2, 0, -1.0)]), ("Fe with a 2p hole", vec![(1, 0, -1.0)]), ("Fe with a 1s hole", vec![(0, 0, -1.0)])]),
        ("Cu", 29.0, cu, vec![("Cu 2+", vec![(0, 3, -1.0), (2, 0, -1.0)]), ("Cu with a 2p hole", vec![(1, 0, -1.0)])]),
        ("Sn", 50.0, sn, vec![("Sn 2+", vec![(1, 3, -2.0)]), ("Sn 4+", vec![(1, 3, -2.0), (0, 4, -2.0)]), ("Sn with a 3d hole", vec![(2, 0, -1.0)])]),
    ];
    std::thread::scope(|scope| for (_, z, shells, changes) in &cases {
        let xc = &xc;
        scope.spawn(move || {
            let occupy = |change: &[(usize, usize, f64)]| -> Occupation {
                let mut s = shells.clone();
                for &(l, k, by) in change { s[l][k] += by; }
                s.iter().map(|l| l.iter().map(|x| [x / 2.0; 2]).collect()).collect()
            };
            let neutral = occupy(&[]);
            let changed: Vec<Occupation> = changes.iter().map(|c| occupy(&c.1)).collect();
            let b: Vec<Vec<f64>> = (0..shells.len()).map(|l| even_tempered(0.01, z * z * [1e6, 1e5, 1e3][l], 1.8)).collect();
            let q = |treatment, electrons, frozen, replaced| Problem { z: *z, nucleus: Nucleus::Point, light: LIGHT, treatment, exponents: &b, electrons, xc: Some(xc), frozen, replaced, contracted: None, points: 300 };
            let atom = solve(&q(Treatment::SpinFree, &neutral, None, None));
            let own = decoupled_field(&q(Treatment::TwoComponentInAtom, &neutral, Some(&atom.field), None));
            let ways: Vec<(&str, Treatment, Option<&Field>, Option<&Field>)> = vec![("none", Treatment::None, None, None), ("Dirac", Treatment::Dirac, None, None), ("X2C-1e", Treatment::TwoComponent, None, None), ("DKH2", Treatment::DouglasKroll, None, None), ("ZORA in atom", Treatment::Zora { scaled: false, in_atom: true }, Some(&atom.field), None), ("X2C in atom, own field", Treatment::TwoComponentInAtom, Some(&atom.field), Some(&own))];
            let base: Vec<f64> = ways.iter().map(|w| solve(&q(w.1, &neutral, w.2, w.3)).energy).collect();
            for ((label, _), o) in changes.iter().zip(&changed) {
                let s = solve(&q(Treatment::SpinFree, o, None, None));
                let exact = s.energy - atom.energy;
                let mut line = format!("{label}: {exact:.5} Ha{}", if s.converged { "" } else { " (NOT CONVERGED)" });
                for (w, b) in ways.iter().zip(&base) {
                    let s = solve(&q(w.1, o, w.2, w.3));
                    line += &format!(" | {} {:+.3}{}", w.0, 1000.0 * (s.energy - b - exact), if s.converged { "" } else { "?" });
                }
                println!("{line}");
            }
        });
    });
}
