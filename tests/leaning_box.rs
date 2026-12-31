//! Cells whose corners are not square (`electrons::linear::periodic::Cell::leaning`).

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::sampled::smeared::standing;
use phys::electrons::linear::{solve_with_gradient, Coarse, CoarseGrid, Inverse, Periodic, Settings};
use phys::electrons::scf::Problem;
use phys::electrons::vdw::{NonlocalSpec, Z_AB_DF1};
use std::f64::consts::PI;

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sides(cell: &Cell) -> [[f64; 3]; 3] {
    [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map(|n| cell.vector(n))
}

fn some() -> impl FnMut() -> f64 {
    let mut seed = 5u64;
    move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// However a cell leans: its images are those of a plain search, the nearest is nearer than all of them, a wave turns as
/// often along each side as it says, a place upright is so far along the sides, and a slope there is the slope here.
#[test]
fn a_cells_geometry_however_it_leans() {
    let mut next = some();
    let mut rounded = 0;
    for _ in 0..200 {
        let lengths: [f64; 3] = std::array::from_fn(|_| 4.0 + 6.0 * next());
        let cell = Cell::leaning(lengths, std::array::from_fn(|_| 14.0 * (next() - 0.5)));
        let d: [f64; 3] = std::array::from_fn(|_| 30.0 * (next() - 0.5));
        let reach = 5.0 + 9.0 * next();
        let bits = |mut v: Vec<[f64; 3]>| { v.sort_by(|a, b| a.partial_cmp(b).unwrap()); v };
        assert_eq!(bits(cell.images_within(d, reach)), bits(cell.images_within_reference(d, reach)));
        let short = cell.shortest(d);
        let least = cell.images_within_reference(d, 12.0).iter().map(|t| [d[0] + t[0], d[1] + t[1], d[2] + t[2]]).map(|e| dot(e, e)).fold(f64::INFINITY, f64::min);
        assert!((dot(short, short) - least).abs() < 1e-9 * least, "{:?} is {} and {least} is nearest", cell, dot(short, short));
        let by: [f64; 3] = std::array::from_fn(|k| d[k] - short[k]);
        let n = cell.index(by);
        assert!((0..3).all(|k| (cell.vector(n.map(|n| n as i64))[k] - by[k]).abs() < 1e-9));
        let (up, along) = (cell.upright(d), cell.vector(cell.index(d).map(|n| n as i64)));
        let round = [d[0] - along[0], d[1] - along[1], d[2] - along[2]];
        rounded += (dot(round, round) > least * (1.0 + 1e-9)) as usize;
        let turns = [2, -1, 3];
        let wave = cell.wave_of(turns);
        for (k, side) in sides(&cell).into_iter().enumerate() {
            assert!((dot(wave, side) - 2.0 * PI * turns[k] as f64).abs() < 1e-9);
        }
        assert!((dot(wave, d) - 2.0 * PI * (0..3).map(|k| turns[k] as f64 * up[k] / lengths[k]).sum::<f64>()).abs() < 1e-9);
        let (g, moved) = ([0.3, -0.7, 1.1], [0.2, 0.5, -0.4]);
        assert!((dot(g, cell.upright(moved)) - dot(cell.leaned(g), moved)).abs() < 1e-12);
        let p = cell.wrap(d);
        assert!((0..3).all(|k| (-1e-12..=1.0 + 1e-12).contains(&(cell.upright(p)[k] / lengths[k]))));
    }
    assert!(rounded > 20, "rounding was wrong {rounded} times of 200: nothing here to be wrong about");
}

/// A crystal with a point in the middle of a box of these sides as at its corners.
const POST: [f64; 3] = [6.4, 6.9, 13.0];

/// Its own cell, half that box, with a side more along the first than it needs.
fn half() -> Cell {
    Cell::leaning([POST[0], POST[1], 0.5 * POST[2]], [POST[0], -0.5 * POST[0], 0.5 * POST[1]])
}

fn problem(atoms: &[(f64, [f64; 3])], s: (usize, f64), p: (usize, f64), nonlocal: bool) -> Problem {
    let shells = atoms.iter().flat_map(|(_, x)| (0..s.0).map(|k| Shell::primitive(*x, 0, s.1 * 3f64.powi(k as i32))).chain((0..p.0).map(|k| Shell::primitive(*x, 1, p.1 * 3f64.powi(k as i32)))).collect::<Vec<_>>()).collect();
    let pairs = 0.5 * atoms.iter().map(|n| n.0).sum::<f64>();
    let nonlocal = nonlocal.then(|| NonlocalSpec::in_the_field(Z_AB_DF1));
    Problem { basis: Basis::new(shells), sizes: vec![1.5; atoms.len()], nuclei: atoms.to_vec(), alpha: pairs, beta: pairs, functional: Functional::Pbe, radial: 40, theta: 10, auxiliary: None, prune: true, guess: None, nonlocal, relativistic: false }
}

fn settings(cell: Cell, smearing: f64) -> Settings {
    Settings {
        inverse: Inverse::WithoutRedundant(1e-8),
        grid_coulomb: Some(PoissonSpec { radial: 40, theta: 10, lmax: 6, matrix_radial: 40, ..PoissonSpec::default() }),
        coarse: Coarse::At(CoarseGrid { radial: 30, angular: 8, lmax: 4 }),
        periodic: Some(Periodic::new(cell, 1.5)),
        smearing,
        ..Settings::default()
    }
}

/// A crystal solved in its own leaning cell and in the square box that holds two of it: energies, the Fermi level and every
/// force. `wave` is the box's one wave, and the cell's are the two that is of it.
fn in_both(atoms: &[(f64, [f64; 3])], s: (usize, f64), p: (usize, f64), nonlocal: bool, relativistic: bool, wave: [f64; 3], together: bool) {
    let (cell, box_) = (half(), Cell::of(POST));
    let both: Vec<_> = [0.0, 0.5].iter().flat_map(|m| atoms.iter().map(move |(z, x)| (*z, std::array::from_fn(|k| x[k] + m * POST[k])))).collect();
    // How often a wave turns along each of the cell's sides.
    let of = |more: f64| sides(&cell).map(|t| (0..3).map(|k| (wave[k] + if k == 2 { more } else { 0.0 }) * t[k] / POST[k]).sum::<f64>());
    let ask = |atoms: &[(f64, [f64; 3])], cell, waves| {
        let p = Problem { relativistic, ..problem(atoms, s, p, nonlocal) };
        let (s, r, g) = solve_with_gradient(&p, 40, 1e-10, &Settings { waves, together, ..settings(cell, 0.01) });
        assert!(s.converged);
        (s.energy, r.smeared.unwrap(), g)
    };
    let (one, few, g) = ask(atoms, cell, vec![of(0.0), of(1.0)]);
    let (two, many, h) = ask(&both, box_, vec![wave]);
    let far = g.iter().cycle().zip(&h).flat_map(|(a, b)| (0..3).map(move |e| (a[e] - b[e]).abs())).fold(0.0, f64::max);
    println!("free {one:.10} against {:.10}, heat {:.8} against {:.8}, Fermi {:.7} against {:.7}, forces {:.6?} off {far:.1e}", 0.5 * two, few.heat, 0.5 * many.heat, few.fermi, many.fermi, g[0]);
    assert!((one - 0.5 * two).abs() < 1e-8 && far < 1e-6);
    // In a gap the Fermi level is anywhere.
    assert!(many.heat < 1e-9 || (few.fermi - many.fermi).abs() < 1e-6);
    assert!(g.iter().flatten().any(|g| g.abs() > 3e-4), "no force to compare");
}

const LITHIUM: [(f64, [f64; 3]); 2] = [(3.0, [0.4, 0.1, 0.0]), (3.0, [3.3, 3.4, 2.9])];

#[test]
fn a_metal_in_its_own_cell_is_the_one_in_a_square_box() {
    in_both(&LITHIUM, (6, 0.12), (2, 0.15), false, false, [0.2, 0.35, 0.1], true);
}

#[test]
fn so_are_its_waves_one_by_one_with_relativity() {
    in_both(&LITHIUM, (6, 0.12), (1, 0.15), false, true, [0.2, 0.35, 0.1], false);
}

#[test]
fn so_is_what_disperses() {
    in_both(&[(2.0, [0.2, 0.1, 0.0]), (2.0, [2.6, 2.8, 2.4])], (5, 0.3), (1, 0.8), true, false, [0.0, 0.25, 0.0], true);
}

/// The waves of a grid that are each other's by the symmetry of a crystal that has no square corners: the numbers known for
/// the face-centred lattice and for a sheet of triangles.
#[test]
fn a_leaning_crystals_waves_are_asked_for_once() {
    let one = [(29.0, [0.3, 0.2, 0.1])];
    let h = 0.75f64.sqrt();
    let close = Cell::leaning([5.0, 5.0 * h, 5.0 * (2.0f64 / 3.0).sqrt()], [2.5, 2.5, 2.5 * h / 1.5]);
    let sheet = Cell::leaning([5.0, 5.0 * h, 8.0], [2.5, 0.0, 0.0]);
    for (cell, times, many) in [(close, [4, 4, 4], 8), (sheet, [6, 6, 1], 7)] {
        let once = standing(times, 0.0, &cell, &one);
        assert_eq!((once.len(), once.iter().map(|w| w.1).sum::<f64>()), (many, times.iter().product::<usize>() as f64));
    }
}
