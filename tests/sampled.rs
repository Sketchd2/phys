//! A box whose functions turn along some of its sides (`electrons::linear::sampled`)
//! against the larger box they stand for, solved as it is.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::vdw_far::FarSpec;
use phys::electrons::linear::{solve_with_gradient, Coarse, CoarseGrid, Finish, Inverse, Periodic, Settings, Start};
use phys::electrons::scf::Problem;
use phys::electrons::vdw::NonlocalSpec;

/// A water in a box too small for it, in a small even-tempered basis, its second
/// hydrogen on the box's other side.
const SIDES: [f64; 3] = [6.0, 7.0, 6.5];

fn water(times: [usize; 3], moved: f64, dispersion: bool) -> Problem {
    let mut shells = Vec::new();
    let (mut nuclei, mut sizes) = (Vec::new(), Vec::new());
    let (o, h1, h2) = ([5.2, 1.0, 2.0 + moved], [5.6, 2.43, 3.0], [5.2, -0.4 + SIDES[1], 3.1]);
    for cell in 0..times[0] * times[1] * times[2] {
        let t = [cell % times[0], cell / times[0] % times[1], cell / times[0] / times[1]];
        let at = |p: [f64; 3]| std::array::from_fn(|k| p[k] + t[k] as f64 * SIDES[k]);
        for (at, z, size, s, p) in [(at(o), 8.0, 1.0, 5, 3), (at(h1), 1.0, 0.6, 3, 1), (at(h2), 1.0, 0.6, 3, 1)] {
            shells.extend((0..s).map(|k| Shell::primitive(at, 0, 0.3 * 3f64.powi(k))));
            shells.extend((0..p).map(|k| Shell::primitive(at, 1, 0.4 * 3f64.powi(k))));
            nuclei.push((z, at));
            sizes.push(size);
        }
    }
    let pairs = 5.0 * (nuclei.len() / 3) as f64;
    let nonlocal = dispersion.then(|| NonlocalSpec { far: Some(FarSpec::default()), ..NonlocalSpec::in_the_field(-1.887) });
    Problem { basis: Basis::new(shells), nuclei, sizes, alpha: pairs, beta: pairs, functional: if dispersion { Functional::Rpw86XLdaC } else { Functional::Pbe }, radial: 50, theta: 10, auxiliary: None, prune: true, guess: None, nonlocal, relativistic: false }
}

fn settings(times: [usize; 3], turns: &[[bool; 3]]) -> Settings {
    Settings {
        inverse: Inverse::WithoutRedundant(1e-8),
        grid_coulomb: Some(PoissonSpec { radial: 50, theta: 10, lmax: 6, matrix_radial: 50, ..PoissonSpec::default() }),
        coarse: Coarse::At(CoarseGrid { radial: 30, angular: 8, lmax: 4 }),
        periodic: Some(Periodic::new(Cell::of(std::array::from_fn(|k| times[k] as f64 * SIDES[k])), 1.5)),
        start: Start::Molecules,
        finish: Finish::Visited,
        turns: turns.to_vec(),
        ..Settings::default()
    }
}

/// The furthest any of the forces of `one` is from those of the same atom in every copy
/// of it in `more`.
fn far(one: &[[f64; 3]], more: &[[f64; 3]]) -> f64 {
    one.iter().cycle().zip(more).flat_map(|(a, b)| (0..3).map(move |e| (a[e] - b[e]).abs())).fold(0.0, f64::max)
}

/// The box with functions turning in the ways `turns` too, against the box `times` as
/// large along each side: the same energy for each water and the same forces, where the
/// box by itself is 1e-2 hartree off.
fn stands_for(times: [usize; 3], turns: &[[bool; 3]], dispersion: bool) {
    let copies = times.iter().product::<usize>() as f64;
    let (one, _, g) = solve_with_gradient(&water([1; 3], 0.0, dispersion), 60, 1e-11, &settings([1; 3], turns));
    let (all, _, h) = solve_with_gradient(&water(times, 0.0, dispersion), 60, 1e-11, &settings(times, &[]));
    let (alone, _, a) = solve_with_gradient(&water([1; 3], 0.0, dispersion), 60, 1e-11, &settings([1; 3], &[]));
    let whole = all.energy / copies;
    println!("{times:?}: {:.10} against {whole:.10}, off {:.1e}, the box alone {:.1e}; forces off {:.1e}, the box alone {:.1e}", one.energy, one.energy - whole, alone.energy - whole, far(&g, &h), far(&a, &h));
    println!("  parts off {:.1e} {:.1e} {:.1e} {:.1e} {:.1e}", one.kinetic_and_nuclear - all.kinetic_and_nuclear / copies, one.coulomb - all.coulomb / copies, one.exchange_correlation - all.exchange_correlation / copies, one.nonlocal - all.nonlocal / copies, one.nuclear_repulsion - all.nuclear_repulsion / copies);
    assert!(one.converged && all.converged && alone.converged);
    assert!((alone.energy - whole).abs() > 5e-3 && far(&a, &h) > 1e-3, "a box that needs no other ways proves nothing");
    assert!((one.energy - whole).abs() < 1e-7 && far(&g, &h) < 1e-6);
}

#[test]
fn turning_along_x_is_the_box_doubled_along_x() {
    stands_for([2, 1, 1], &[[true, false, false]], false);
}

#[test]
fn turning_along_y_is_the_box_doubled_along_y() {
    stands_for([1, 2, 1], &[[false, true, false]], false);
}

/// With dispersion, on a grid of its own.
#[test]
fn turning_along_z_is_the_box_doubled_along_z() {
    stands_for([1, 1, 2], &[[false, false, true]], true);
}

#[test]
fn turning_along_two_sides_is_the_box_doubled_along_both() {
    stands_for([2, 1, 2], &[[true, false, false], [false, false, true], [true, false, true]], false);
}

/// What another functional has the energy at, asked of this one's density: itself nothing
/// more, and another a little over what it has at its own, for that is where it is least, by far less
/// than the two functionals differ. In the box and for the molecule alone.
#[test]
fn another_functional_is_asked_of_the_same_electrons() {
    let (own, other) = ((Functional::Rpw86XLdaC, -1.887), (Functional::B86rXLdaC, -0.8491));
    for alone in [false, true] {
        let solved = |(f, z): (Functional, f64), others: &[(Functional, f64)]| {
            let mut p = water([1; 3], 0.0, true);
            (p.functional, p.nonlocal.as_mut().expect("dispersion").z_ab) = (f, z);
            let mut s = settings([1; 3], &[[true, false, false]]);
            if alone {
                p.nonlocal.as_mut().expect("dispersion").far = None;
                (s.periodic, s.turns) = (None, Vec::new());
                // Its second hydrogen back beside it.
                let beside = |c: &mut [f64; 3]| if c[1] > 6.0 { c[1] -= SIDES[1] };
                p.nuclei.iter_mut().for_each(|n| beside(&mut n.1));
                p.basis = Basis::new(p.basis.shells.iter().map(|x| { let mut x = x.clone(); beside(&mut x.centre); x }).collect());
            }
            s.others = others.to_vec();
            phys::electrons::linear::solve(&p, 60, 1e-10, &s)
        };
        let (one, said) = solved(own, &[own, other]);
        let (all, none) = solved(other, &[]);
        let [same, over] = said.others[..] else { panic!("two were asked") };
        let differ = all.energy - one.energy;
        println!("alone {alone}: itself {same:.1e}; the other {over:.8} over, by its own density {differ:.8}, {:.1e} less", over - differ);
        assert!(one.converged && all.converged && none.others.is_empty() && same == 0.0);
        assert!(over > differ && over - differ < 0.02 * differ.abs(), "{over} {differ}");
    }
}

/// The same solver with nothing that turns is the Gamma point's, and its answer is the same to the bit whether
/// what it puts aside is in memory or in files.
#[test]
fn a_box_solved_with_each_matrix_once_is_the_same_box() {
    let p = water([1; 3], 0.0, true);
    let solved = |once: bool| {
        let s = Settings { once, ..settings([1; 3], &[]) };
        solve_with_gradient(&p, 60, 1e-11, &s)
    };
    let (other, _, h) = solved(false);
    let (one, _, g) = solved(true);
    let was = phys::electrons::linear::aside::set_least_in_a_file(0);
    let (filed, _, f) = solved(true);
    phys::electrons::linear::aside::set_least_in_a_file(was);
    println!("{:.12} and by the other solver {:.1e} more; forces off {:.1e}", one.energy, other.energy - one.energy, far(&g, &h));
    assert!(one.converged && other.converged && filed.converged);
    assert!((one.energy - other.energy).abs() < 1e-9 && far(&g, &h) < 1e-7);
    assert!(one.energy.to_bits() == filed.energy.to_bits() && g == f && one.density_alpha == filed.density_alpha && one.weighted_alpha == filed.weighted_alpha);
}
