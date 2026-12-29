//! Free atoms with open d shells and heavy p ones, as `element::derive` finds
//! them for itself.
//!
//! **Each of these failed on the code as it was before the electrons at the
//! edge could be shared and the spin was tried with every angular momentum**:
//! iron came out with no d electrons and none unpaired, 5.9 hartree too high,
//! and tin with none unpaired.

use phys::electrons::atom;
use phys::electrons::element::derive;
use phys::electrons::functional::Functional;

/// Iron's minimum in LDA is not at a whole number of 3d electrons: the
/// minority 3d and 4s levels meet with about 1.39 and 0.61 in them. (That this
/// is the minimum, and its energy, are held to a second solver that is told the
/// occupation in `tests/relativity.rs`, where there is one.)
#[test]
fn iron_shares_its_electrons_where_the_levels_meet() {
    let a = atom::solve(26.0, 15.0, 11.0, &functions(), Functional::Lda, 500, 1e-10);
    assert!(a.converged);
    // Minority 4s (the fourth s) and 3d.
    let edge = |l: usize, k: usize| *a.levels.iter().filter(|x| x.0 == l && x.1 == 1).nth(k).unwrap();
    let ((_, _, es, ns), (_, _, ed, nd)) = (edge(0, 3), edge(2, 0));
    println!("  iron {:.6}: minority 4s {ns:.4} at {es:.6}, 3d {:.4} at {ed:.6}", a.energy, 5.0 * nd);
    assert!((es - ed).abs() < 2e-6, "the levels meet");
    assert!((ns + 5.0 * nd - 2.0).abs() < 1e-9);
    assert!(ns > 0.5 && ns < 0.7, "{ns}");
    assert!((a.energy + 1261.218825).abs() < 1e-5);
}

/// Nickel with half an electron too many, which `derive` contracts its basis
/// against. Its electrons held, its field sloshes 0.9 hartree wide for ever
/// under damping alone; extrapolated, it settles.
#[test]
fn nickels_anion_settles() {
    let a = atom::solve(28.0, 15.25, 13.25, &functions(), Functional::Lda, 500, 1e-10);
    println!("  nickel with half an electron more {:.6} in {}", a.energy, a.iterations);
    assert!(a.converged);
    // Loosely: the extra half electron is not bound, so the last millihartree is
    // the most diffuse function's.
    assert!((a.energy + 1505.687).abs() < 2e-3);
}

fn functions() -> Vec<Vec<f64>> {
    [2e7, 2e5, 6e3].iter().map(|&top| (0..).map(|k| 0.02 * 2f64.powi(k)).take_while(|&a| a < top).collect()).collect()
}

/// Iron by itself: four unpaired, d electrons, nothing unsettled. The limit is
/// this engine's LDA in a much larger basis at the shared occupation. The
/// tolerance is coarse to keep the test short; 1e-4 gives -1261.218795.
#[test]
fn iron_is_derived_with_its_d_electrons() {
    let b = derive(26, Functional::Lda, 3e-2);
    println!("  iron {:.4}, {} unpaired, {} atoms solved", b.energy, b.unpaired, b.evaluations);
    assert_eq!(b.unpaired, 4);
    assert_eq!(b.unsettled, 0);
    let d: f64 = b.contracted.iter().zip(&b.occupation).filter(|(c, _)| c.0 == 2).map(|(_, o)| o.0 + o.1).sum();
    assert!((d - 6.4).abs() < 0.1, "{d} d electrons");
    assert!(b.energy > -1261.2190 && b.energy < -1261.0, "{}", b.energy);
}

/// Tin by itself: two unpaired, which s and p functions alone do not show.
#[test]
fn tin_is_derived_with_two_unpaired_electrons() {
    let b = derive(50, Functional::Lda, 3e-2);
    println!("  tin {:.4}, {} unpaired, {} atoms solved", b.energy, b.unpaired, b.evaluations);
    assert_eq!(b.unpaired, 2);
    assert_eq!(b.unsettled, 0);
    assert!(b.energy > -6019.9515 && b.energy < -6019.7, "{}", b.energy);
}
