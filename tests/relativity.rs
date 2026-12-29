//! The radial relativistic atom against NIST's (Standard Reference Database
//! 141, https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations),
//! in NIST's functional and with NIST's speed of light. Planted: relativistic
//! exchange left out moves copper by 1.42 hartree and tin by 8.4; the lower
//! component left out of the density, 3.9 and 32.6.
use phys::electrons::relativity::*;
#[path = "support/nist_functional.rs"]
mod nist_functional;
use nist_functional::lda_vwn;

const NIST_LIGHT: f64 = 137.0359895;

fn atom(z: f64, treatment: Treatment, electrons: &Occupation) -> Solution {
    let exponents: Vec<Vec<f64>> = (0..electrons.len()).map(|l| even_tempered(0.01, z * z * [1e6, 1e5, 1e3][l], 1.8)).collect();
    let light = if treatment == Treatment::None { None } else { Some(NIST_LIGHT) };
    let xc = move |a: f64, b: f64, _: f64, _: f64, _: f64| lda_vwn(a, b, light);
    let s = solve(&Problem { z, nucleus: Nucleus::Point, light: NIST_LIGHT, treatment, exponents: &exponents, electrons, xc: Some(&xc), frozen: None, replaced: None, contracted: None, points: 400 });
    assert!(s.converged);
    s
}

fn holds(s: &Solution, total: f64, within: f64, levels: &[(usize, usize, usize, f64)]) {
    assert!((s.energy - total).abs() < within, "total {} against {total}", s.energy);
    for &(l, j2, k, e) in levels {
        let x = s.levels.iter().find(|x| x.l == l && x.j2 == j2 && x.k == k).unwrap();
        assert!((x.energy - e).abs() < 3e-6 + 1e-7 * e.abs(), "l={l} 2j={j2} k={k}: {} against {e}", x.energy);
    }
}

#[test]
fn copper_is_nists() {
    let o = vec![vec![[1.0; 2], [1.0; 2], [1.0; 2], [0.5; 2]], vec![[3.0; 2]; 2], vec![[5.0; 2]]];
    holds(&atom(29.0, Treatment::None, &o), -1637.785861, 1e-5, &[(0, 0, 0, -320.788520), (1, 0, 1, -2.609244), (2, 0, 0, -0.202272), (0, 0, 3, -0.172056)]);
    holds(&atom(29.0, Treatment::Dirac, &o), -1650.910397, 3e-5, &[(0, 1, 0, -323.589541), (1, 1, 0, -34.125121), (1, 3, 0, -33.376885), (2, 3, 0, -0.202240), (2, 5, 0, -0.192273), (0, 1, 3, -0.178039)]);
}

#[test]
fn tin_is_nists() {
    let o = vec![vec![[1.0; 2]; 5], vec![[3.0; 2], [3.0; 2], [3.0; 2], [1.0; 2]], vec![[5.0; 2]; 2]];
    holds(&atom(50.0, Treatment::None, &o), -6019.953353, 3e-5, &[(0, 0, 4, -0.369349), (1, 0, 3, -0.144450), (2, 0, 1, -1.004952)]);
    holds(&atom(50.0, Treatment::Dirac, &o), -6165.265632, 3e-4, &[(0, 1, 0, -1059.406319), (0, 1, 4, -0.395936), (1, 1, 3, -0.153892), (1, 3, 3, -0.136895), (2, 3, 1, -0.976190), (2, 5, 1, -0.937712)]);
}
