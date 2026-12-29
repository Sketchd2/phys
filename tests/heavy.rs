//! Atoms with d electrons, and what they need that light ones do not
//! (`runs/e8f/heavy/solver.md`).

use phys::electrons::atom::solve;
use phys::electrons::element::derive;
use phys::electrons::functional::Functional;

fn even_tempered(z: f64, l: usize) -> Vec<f64> {
    (0..((10.0 * z * z).ln() / 3f64.ln()).ceil() as i32 + 3).map(|k| 0.05 / (1 + l) as f64 * 3f64.powi(k)).collect()
}

/// Iron's 3d and 4s cross, and filling the lower one whole swaps an electron back and
/// forth for ever. The least energy has them level, with part of an electron in each.
#[test]
fn levels_that_cross_share_their_electrons() {
    let exponents: Vec<Vec<f64>> = (0..3).map(|l| even_tempered(26.0, l)).collect();
    let a = solve(26.0, 15.0, 11.0, &exponents, Functional::Pbe, 500, 1e-10);
    assert!(a.converged, "iron settles");
    let part: Vec<_> = a.levels.iter().filter(|x| x.1 == 1 && x.3 > 0.0 && x.3 < 1.0).collect();
    assert_eq!(part.iter().map(|x| x.0).collect::<std::collections::BTreeSet<_>>(), [0, 2].into(), "4s and 3d are both part full: {part:?}");
    assert!((part[0].2 - part[1].2).abs() < 2e-6, "and level: {} and {}", part[0].2, part[1].2);
    // Less than nearby whole fillings: iron with every spin beside it, which settle by themselves.
    let six = solve(26.0, 16.0, 10.0, &exponents, Functional::Pbe, 500, 1e-10);
    assert!(six.converged && a.energy < six.energy - 0.05, "{} against {}", a.energy, six.energy);
}

/// The spin is asked of a basis its electrons fit in. From s and p functions alone all
/// three came out paired, and iron and nickel then without any d function.
#[test]
fn a_d_shell_is_found_with_its_spin() {
    std::thread::scope(|s| {
        for (z, unpaired) in [(26, 4), (28, 2), (50, 2)] {
            s.spawn(move || {
                let b = derive(z, Functional::Pbe, 3e-2);
                assert_eq!(b.unpaired, unpaired, "element {z}");
                let d: f64 = b.contracted.iter().zip(&b.occupation).filter(|(c, _)| c.0 == 2).map(|(_, o)| o.0 + o.1).sum();
                assert!(d > 5.5, "element {z} holds {d} d electrons");
            });
        }
    });
}
