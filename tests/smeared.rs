//! Levels filled in part (`electrons::linear::sampled::smeared`): a small metal, and a molecule
//! that has no need of it.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::{solve, solve_with_gradient, Coarse, CoarseGrid, Inverse, Periodic, Settings};
use phys::electrons::scf::Problem;

/// Two lithium atoms in a body-centred cell a little out of true, `times` over.
const SIDES: [f64; 3] = [6.4, 6.9, 6.6];

fn problem(times: [usize; 3], atoms: &[(f64, [f64; 3])], s: (usize, f64), p: (usize, f64)) -> Problem {
    let mut shells = Vec::new();
    let mut nuclei = Vec::new();
    for cell in 0..times[0] * times[1] * times[2] {
        let t = [cell % times[0], cell / times[0] % times[1], cell / times[0] / times[1]];
        for (z, x) in atoms {
            let at = std::array::from_fn(|k| x[k] + t[k] as f64 * SIDES[k]);
            shells.extend((0..s.0).map(|k| Shell::primitive(at, 0, s.1 * 3f64.powi(k as i32))));
            shells.extend((0..p.0).map(|k| Shell::primitive(at, 1, p.1 * 3f64.powi(k as i32))));
            nuclei.push((*z, at));
        }
    }
    let pairs = 0.5 * nuclei.iter().map(|n| n.0).sum::<f64>();
    Problem { basis: Basis::new(shells), sizes: vec![1.5; nuclei.len()], nuclei, alpha: pairs, beta: pairs, functional: Functional::Pbe, radial: 50, theta: 10, auxiliary: None, prune: true, guess: None, nonlocal: None, relativistic: false }
}

fn metal(times: [usize; 3], moved: f64) -> Problem {
    problem(times, &[(3.0, [0.2 + moved, 0.1, 0.0]), (3.0, [3.3, 3.4, 3.5])], (6, 0.12), (2, 0.15))
}

fn settings(times: [usize; 3], turns: &[[bool; 3]], smearing: f64) -> Settings {
    Settings {
        inverse: Inverse::WithoutRedundant(1e-8),
        grid_coulomb: Some(PoissonSpec { radial: 50, theta: 10, lmax: 6, matrix_radial: 50, ..PoissonSpec::default() }),
        coarse: Coarse::At(CoarseGrid { radial: 30, angular: 8, lmax: 4 }),
        periodic: Some(Periodic::new(Cell::of(std::array::from_fn(|k| times[k] as f64 * SIDES[k])), 1.5)),
        turns: turns.to_vec(),
        smearing,
        ..Settings::default()
    }
}

const WIDTH: f64 = 0.01;

/// One atom to the cell, whose pair and a half its ways cannot have alike.
fn alone(times: [usize; 3]) -> Problem {
    problem(times, &[(3.0, [0.2, 0.1, 0.0])], (6, 0.12), (2, 0.15))
}

/// The cell with its functions turning along one side also is the cell doubled along it, electrons
/// moving between the ways as they do between the larger cell's levels.
#[test]
fn a_metals_ways_share_one_fermi_level() {
    let turns = [[true, false, false]];
    let (one, few, g) = solve_with_gradient(&alone([1; 3]), 40, 1e-10, &settings([1; 3], &turns, WIDTH));
    let (all, many, h) = solve_with_gradient(&alone([2, 1, 1]), 40, 1e-10, &settings([2, 1, 1], &[], WIDTH));
    let (few, many) = (few.smeared.unwrap(), many.smeared.unwrap());
    let far = g.iter().cycle().zip(&h).flat_map(|(a, b)| (0..3).map(move |e| (a[e] - b[e]).abs())).fold(0.0, f64::max);
    println!("free {:.9} against {:.9}, heat {:.7} against {:.7}, Fermi {:.6} against {:.6}, forces off {far:.1e}, levels {:?}", one.energy, all.energy / 2.0, few.heat, many.heat / 2.0, few.fermi, many.fermi, few.levels);
    assert!(one.converged && all.converged);
    // The ways do not hold as much as each other, or one Fermi level would prove nothing.
    let held: f64 = few.levels[0].iter().map(|e| 1.0 / (1.0 + ((e - few.fermi) / WIDTH).exp())).sum();
    assert!((held - 1.5).abs() > 0.05, "a way holds {held} pairs");
    assert!((one.energy - all.energy / 2.0).abs() < 1e-7 && (few.fermi - many.fermi).abs() < 1e-5 && far < 2e-6);
}

/// The forces are the free energy's slope, and the energy's alone is another.
#[test]
fn the_forces_are_the_free_energys_slope() {
    let s = settings([1; 3], &[[true, true, false]], WIDTH);
    let at = |x: f64| { let (s, r) = solve(&metal([1; 3], x), 40, 1e-11, &s); (s.energy, r.smeared.unwrap().heat) };
    let (_, _, g) = solve_with_gradient(&metal([1; 3], 0.4), 40, 1e-11, &s);
    let step = 0.01;
    let ((a, ta), (b, tb)) = (at(0.4 - step), at(0.4 + step));
    let (free, heat) = ((b - a) / (2.0 * step), (tb - ta) / (2.0 * step));
    println!("force {:.8}, free energy's slope {free:.8}, the heat's {heat:.2e}", g[0][0]);
    assert!((g[0][0] - free).abs() < 3e-6 && heat.abs() > 3e-5);
}

/// Where there is a gap much wider than the width, whole orbitals and the other solver's answer.
#[test]
fn with_a_gap_it_is_the_other_solvers_answer() {
    let helium = problem([1; 3], &[(2.0, [0.2, 0.1, 0.0]), (2.0, [2.6, 2.8, 2.4])], (5, 0.3), (1, 0.8));
    let turns = [[false, true, false]];
    let (filled, r, g) = solve_with_gradient(&helium, 40, 1e-11, &settings([1; 3], &turns, 0.005));
    let (whole, _, h) = solve_with_gradient(&helium, 40, 1e-11, &settings([1; 3], &turns, 0.0));
    let far = g.iter().zip(&h).flat_map(|(a, b)| (0..3).map(move |e| (a[e] - b[e]).abs())).fold(0.0, f64::max);
    println!("{:.10} against {:.10}, heat {:.1e}, forces off {far:.1e}", filled.energy, whole.energy, r.smeared.as_ref().unwrap().heat);
    assert!(filled.converged && whole.converged && r.smeared.unwrap().heat < 1e-12);
    assert!((filled.energy - whole.energy).abs() < 1e-9 && far < 1e-6);
}

/// Waves of none, a quarter, a half and three quarters of a turn are the functions of the cell doubled along
/// that side, repeating and turning. Two atoms out of true, that no mirror hides a sine's sign.
#[test]
fn waves_are_the_larger_cells_functions() {
    let waves = (0..4).map(|k| [0.25 * k as f64, 0.0, 0.0]).collect();
    let (one, few, g) = solve_with_gradient(&metal([1; 3], 0.4), 40, 1e-10, &Settings { waves, ..settings([1; 3], &[], WIDTH) });
    let (all, many, h) = solve_with_gradient(&metal([2, 1, 1], 0.4), 40, 1e-10, &settings([2, 1, 1], &[[true, false, false]], WIDTH));
    let (few, many) = (few.smeared.unwrap(), many.smeared.unwrap());
    let far = g.iter().cycle().zip(&h).flat_map(|(a, b)| (0..3).map(move |e| (a[e] - b[e]).abs())).fold(0.0, f64::max);
    println!("free {:.9} against {:.9}, heat {:.7} against {:.7}, Fermi {:.6} against {:.6}, forces {:.6?} off {far:.1e}", one.energy, all.energy / 2.0, few.heat, many.heat / 2.0, few.fermi, many.fermi, g[0]);
    assert!(one.converged && all.converged);
    assert!((one.energy - all.energy / 2.0).abs() < 1e-7 && (few.fermi - many.fermi).abs() < 1e-5 && far < 2e-6);
}

/// A finer grid of waves asked in the potential of a coarser one's density is, to second order in how the density would
/// have moved, the finer grid solved; and asked of the solve's own waves it moves nothing.
#[test]
fn a_finer_grid_in_the_same_potential_is_nearly_the_finer_solve() {
    use phys::electrons::linear::sampled::smeared::waves;
    let with = |times: [usize; 3], denser: Vec<([f64; 3], f64)>| {
        let (s, r) = solve(&metal([1; 3], 0.4), 40, 1e-10, &Settings { waves: waves(times, 0.5), denser, ..settings([1; 3], &[], WIDTH) });
        assert!(s.converged);
        (s.energy, r.smeared.unwrap())
    };
    let each = |times| -> Vec<([f64; 3], f64)> { waves(times, 0.5).into_iter().map(|w| (w, 1.0)).collect() };
    let (few, same) = with([2, 2, 2], each([2, 2, 2]));
    let same = same.denser.unwrap();
    assert!((same.free - few).abs() < 1e-9, "{} against {few}", same.free);
    // A wave and its opposite are one, so half of them with twice the weight are the grid; one here is told its half in two parts.
    let mut finer: Vec<([f64; 3], f64)> = each([4, 2, 2]).into_iter().filter(|w| w.0[0] < 0.5).map(|w| (w.0, 2.0)).collect();
    finer[0].1 = 0.5;
    finer.push((finer[0].0.map(|x| 1.0 - x), 1.5));
    let (_, asked) = with([2, 2, 2], finer);
    let asked = asked.denser.unwrap();
    let (many, solved) = with([4, 2, 2], Vec::new());
    println!("free: few {few:.7}, asked {:.7}, solved {many:.7}; heat {:.6} for {:.6}; Fermi {:.5} for {:.5}", asked.free, asked.heat, solved.heat, asked.fermi, solved.fermi);
    assert!((asked.free - many).abs() < 0.005 * (few - many).abs(), "{:.2e} of {:.2e}", asked.free - many, few - many);
    assert!((asked.cold - solved.cold).abs() < 0.005 * (few - many).abs() && asked.levels.len() == 9);
}

/// With relativity, and in a crystal: the waves its symmetry leaves are asked for the whole grid's answer.
#[test]
fn a_crystals_waves_are_asked_for_once() {
    use phys::electrons::linear::sampled::smeared::{standing, waves};
    // Body-centred, on a square post.
    let sides = [6.4, 6.4, 6.9];
    let atoms = [(3.0, [0.0; 3]), (3.0, [3.2, 3.2, 3.45])];
    let mut p = problem([1; 3], &atoms, (6, 0.12), (1, 0.15));
    p.relativistic = true;
    let ask = |denser| {
        let mut s = Settings { waves: waves([2, 2, 2], 0.5), denser, ..settings([1; 3], &[], WIDTH) };
        s.periodic = Some(Periodic::new(Cell::of(sides), 1.5));
        let (s, r) = solve(&p, 40, 1e-10, &s);
        (s.energy, r.smeared.unwrap().denser.unwrap())
    };
    let (own, same) = ask(waves([2, 2, 2], 0.5).into_iter().map(|w| (w, 1.0)).collect());
    let once = standing([4, 4, 2], 0.5, &Cell::of(sides), &atoms);
    // An eighth by the mirrors, and the two sides of the square are one.
    assert_eq!(once.iter().map(|w| w.1).collect::<Vec<_>>(), [8.0, 16.0, 8.0]);
    let (_, few) = ask(once);
    let (_, all) = ask(waves([4, 4, 2], 0.5).into_iter().map(|w| (w, 1.0)).collect());
    println!("own {own:.9} {:.9}; once {:.9}, all {:.9}", same.free, few.free, all.free);
    assert!((same.free - own).abs() < 1e-9 && (few.free - all.free).abs() < 1e-6 && (few.free - own).abs() > 1e-4);
    // One atom out of its place leaves only what it leaves.
    let moved = [atoms[0], (3.0, [3.3, 3.2, 3.45])];
    assert_eq!(standing([2, 2, 2], 0.5, &Cell::of(sides), &moved).len(), 1);
    assert_eq!(standing([4, 4, 2], 0.5, &Cell::of(sides), &moved).iter().map(|w| w.1).collect::<Vec<_>>(), [8.0; 4]);
}

/// Every wave together and from the orbitals is the same solve: energies, forces, and what a finer grid makes of it.
#[test]
fn waves_together_are_the_waves_one_by_one() {
    let with = |together| {
        let denser = vec![([0.1, 0.3, 0.2], 1.0), ([0.4, 0.15, 0.3], 2.0)];
        let s = Settings { waves: vec![[0.1, 0.2, 0.35], [0.3, 0.45, 0.6], [0.0, 0.0, 0.5]], denser, together, ..settings([1; 3], &[], WIDTH) };
        let (s, r, g) = solve_with_gradient(&metal([1; 3], 0.4), 40, 1e-11, &s);
        assert!(s.converged);
        (s.energy, r.smeared.unwrap(), g)
    };
    let ((one, a, g), (all, b, h)) = (with(false), with(true));
    let far = g.iter().zip(&h).flat_map(|(a, b)| (0..3).map(move |e| (a[e] - b[e]).abs())).fold(0.0, f64::max);
    let (x, y) = (a.denser.unwrap(), b.denser.unwrap());
    println!("{one:.11} against {all:.11}, Fermi {:.9} {:.9}, forces off {far:.1e}, finer {:.11} against {:.11}", a.fermi, b.fermi, x.free, y.free);
    assert!((one - all).abs() < 2e-9 && (a.fermi - b.fermi).abs() < 1e-7 && far < 1e-7 && (x.free - y.free).abs() < 5e-9);
}
