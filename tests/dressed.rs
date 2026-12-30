//! Relativity in the solvers (`electrons::dressed`): the matrix against the free atom's own by another route, its slope against
//! differences, a box against no box, and each solver's force against its energy.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::dressed::{Dressing, Relativity};
use phys::electrons::functional::Functional;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::sampled::smeared::waves;
use phys::electrons::linear::{solve_with_gradient, Inverse, Periodic, Settings};
use phys::electrons::scf::{solve, Problem};

/// Two functions of every angular momentum to d, of tight and loose primitives, and a loose one by itself.
fn functions(z: f64, l: usize) -> Vec<Vec<(f64, f64)>> {
    // None so loose that a small box has thousands of its images.
    let tight = z.max(8.0).powi(2) * [30.0, 3.0, 3.0][l];
    let of = |from: f64| (0..6).map(|k| (from / 4f64.powi(k), [0.05, 0.2, 0.5, 0.4, -0.3, 0.1][k as usize])).collect::<Vec<_>>();
    vec![of(tight), of(tight / 1.5), vec![(0.4, 1.0)]]
}

fn shells(z: f64, at: [f64; 3]) -> Vec<Shell> {
    (0..3).flat_map(|l| functions(z, l).into_iter().map(move |f| Shell::contracted(at, l, f.iter().map(|t| t.0).collect(), f.iter().map(|t| t.1).collect()))).collect()
}

fn largest(a: impl Iterator<Item = f64>) -> f64 {
    a.fold(0.0, |m, x| m.max(x.abs()))
}

/// One atom's matrix, made of integrals between three-dimensional functions, is the radial atom's, which is made without
/// them and is held to the Dirac equation (`runs/e8f/heavy/relativity.md`, section 8).
#[test]
fn an_atom_by_itself_is_the_radial_atom() {
    for z in [8.0, 29.0] {
        let at = [0.3, -0.2, 0.9];
        let d = Dressing::of(z as u32);
        let mut worst = 0.0f64;
        // An angular momentum at a time: a Cartesian d shell has an s function in it, which beside s ones would be coupled with them.
        for l in 0..3 {
            let basis = Basis::new(shells(z, at).into_iter().filter(|s| s.l == l).collect());
            let c = Relativity::new(&basis, &[(z, at)], None).blocks().matrix(None);
            // The shells are normalised as a whole.
            let (norm, _) = d.operator(l, &functions(z, l));
            let r = d.between(l, &functions(z, l));
            // Of d, xy, which is not in part that s function.
            let component = [0, 0, 1][l];
            for i in 0..3 {
                for j in 0..3 {
                    let (own, radial) = (c.get(basis.offsets[i] + component, basis.offsets[j] + component), r.get(i, j) / (norm.get(i, i) * norm.get(j, j)).sqrt());
                    worst = worst.max((own - radial).abs() / (1.0 + radial.abs()));
                    if i == j {
                        println!("  Z {z} l {l} function {i}: {own:.7} and {radial:.7}");
                    }
                }
            }
        }
        println!("  Z {z}: off by {worst:.1e}");
        assert!(worst < 1e-7, "{worst:e}");
    }
}

fn atoms() -> Vec<(f64, [f64; 3])> {
    vec![(29.0, [0.1, 0.2, 0.3]), (8.0, [0.4, 3.1, 0.9]), (1.0, [1.9, 3.9, 0.2])]
}

fn basis(nuclei: &[(f64, [f64; 3])]) -> Basis {
    Basis::new(nuclei.iter().flat_map(|&(z, x)| shells(z, x)).collect())
}

/// Any symmetric matrix.
fn some(n: usize) -> Matrix {
    let mut m = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            m.set(i, j, ((i * j + i + j) as f64).sin() * 0.1);
        }
    }
    m
}

/// The gradient is the slope of the matrix it is of, for a copper, an oxygen and a hydrogen by themselves and in a box whose functions turn.
#[test]
fn its_gradient_is_its_slope() {
    let at = atoms();
    let n = basis(&at).size;
    let d = some(n);
    for cell in [None, Some(Cell::of([7.0, 6.5, 8.0]).turning([true, false, true]))] {
        let energy = |at: &[(f64, [f64; 3])]| Relativity::new(&basis(at), at, cell.as_ref()).blocks().matrix(cell.as_ref()).dot(&d);
        let g = Relativity::new(&basis(&at), &at, cell.as_ref()).gradient(&[(cell, &d)]);
        println!("  net {:.1e}", largest((0..3).map(|e| g.iter().map(|g| g[e]).sum())));
        for (a, e) in [(0, 0), (0, 1), (1, 2), (2, 0)] {
            let moved = |by: f64| {
                let mut at = at.clone();
                at[a].1[e] += by;
                energy(&at)
            };
            const H: f64 = 2e-3;
            let slope = (8.0 * (moved(H) - moved(-H)) - (moved(2.0 * H) - moved(-2.0 * H))) / (12.0 * H);
            println!("  atom {a} axis {e}: {:.9} and {slope:.9}", g[a][e]);
            assert!((g[a][e] - slope).abs() < 1e-7, "{} against {slope}", g[a][e]);
        }
    }
}

/// In a box so large that no image is in reach it is the isolated one, and the cell an atom is stated in does not matter.
#[test]
fn a_large_box_is_no_box() {
    let at = atoms();
    let free = Relativity::new(&basis(&at), &at, None).blocks().matrix(None);
    let off = |cell: Cell, at: &[(f64, [f64; 3])], from: &Matrix| {
        let m = Relativity::new(&basis(at), at, Some(&cell)).blocks().matrix(Some(&cell));
        largest(m.a.iter().zip(&from.a).map(|(a, b)| a - b))
    };
    let large = off(Cell::cubic(60.0), &at, &free);
    let small = Cell::cubic(7.0);
    let in_small = Relativity::new(&basis(&at), &at, Some(&small)).blocks().matrix(Some(&small));
    let mut across = at.clone();
    across[1].1[0] -= 7.0;
    across[2].1[2] += 14.0;
    let (moved, images) = (off(small, &across, &in_small), largest(in_small.a.iter().zip(&free.a).map(|(a, b)| a - b)));
    println!("  a large box {large:.1e}, atoms stated in other cells {moved:.1e}; the small box's images {images:.1e}");
    assert!(large < 1e-9 && moved < 1e-9 && images > 1e-5);
}

fn water(shift: f64) -> Problem {
    let c = [4.5, 4.5, 4.0];
    let nuclei = vec![(8.0, c), (1.0, [c[0], c[1] + 1.43 + shift, c[2] + 1.1]), (1.0, [c[0], c[1] - 1.43, c[2] + 1.1])];
    let shells = nuclei.iter().flat_map(|&(z, x)| {
        let s = (0..if z > 1.0 { 7 } else { 3 }).map(move |k| Shell::primitive(x, 0, 0.3 * 3.5f64.powi(k)));
        s.chain((0..if z > 1.0 { 3 } else { 1 }).map(move |k| Shell::primitive(x, 1, 0.4 * 3f64.powi(k))))
    }).collect();
    Problem { basis: Basis::new(shells), sizes: vec![1.0, 0.6, 0.6], nuclei, alpha: 5.0, beta: 5.0, functional: Functional::Pbe, radial: 50, theta: 10, auxiliary: None, prune: true, guess: None, nonlocal: None, relativistic: true }
}

/// Every solver takes it into its energy, and into the force that is that energy's slope: the dense one, and the linear one
/// isolated, in a box, with functions turning, and with waves and levels filled in part.
#[test]
fn every_solver_has_it_in_the_energy_and_in_the_force() {
    let spec = PoissonSpec { radial: 50, theta: 10, lmax: 8, matrix_radial: 50, ..PoissonSpec::default() };
    let alone = Settings { grid_coulomb: Some(spec), inverse: Inverse::WithoutRedundant(1e-8), ..Settings::default() };
    let boxed = Settings { periodic: Some(Periodic::new(Cell::cubic(9.0), 1.5)), ..alone.clone() };
    let all = [
        ("isolated", alone),
        ("turning", Settings { turns: vec![[true, false, true]], ..boxed.clone() }),
        ("waves", Settings { waves: waves([1, 2, 1], 0.25), smearing: 0.01, ..boxed.clone() }),
        ("box", boxed),
    ];
    // What it does to the energy and to a force, by itself: the solvers' own misses between slope and force go out.
    let mut effects = Vec::new();
    for (name, settings) in &all {
        let of = |shift: f64, relativistic: bool| {
            let (s, _, g) = solve_with_gradient(&Problem { relativistic, ..water(shift) }, 60, 1e-11, settings);
            assert!(s.converged, "{name}");
            (s.energy, g[1][1])
        };
        const H: f64 = 0.02;
        let [plus, minus, here] = [H, -H, 0.0].map(|x| (of(x, true), of(x, false)));
        let slope = (plus.0 .0 - plus.1 .0 - minus.0 .0 + minus.1 .0) / (2.0 * H);
        let (energy, force) = (here.0 .0 - here.1 .0, here.0 .1 - here.1 .1);
        println!("  {name}: relativity {energy:.7} on the energy, {force:.8} on a force, slope {slope:.8}");
        assert!((force - slope).abs() < 2e-7, "{name}: {force} against {slope}");
        effects.push(energy);
    }
    let dense = solve(&water(0.0), 100, 1e-10).energy - solve(&Problem { relativistic: false, ..water(0.0) }, 100, 1e-10).energy;
    println!("  dense: {dense:.7}");
    assert!(dense < -0.03 && (dense - effects[0]).abs() < 2e-5);
    assert!(effects.iter().all(|e| (e - dense).abs() < 1e-3), "{effects:?}");
}

/// The atoms' changes stand in for the whole molecule decoupled at once. Hydrogen chloride, on the density of the free
/// atoms: a neighbour's function in a nucleus's field, and motion counted by every atom, each miss by far more than this.
#[test]
fn the_atoms_changes_are_the_whole_molecules() {
    let m = phys::electrons::molecule::Molecule { z: vec![17, 1], positions: vec![[0.0; 3], [0.0, 0.0, 2.41]], charge: 0, unpaired: 0 };
    let p = m.problem_with(Functional::Lda, None);
    let (a, b) = p.guess.as_ref().expect("a guess");
    let r = Relativity::new(&p.basis, &p.nuclei, None);
    let blocks = r.blocks();
    let of = |h: Matrix| h.dot(a) + h.dot(b);
    let (atoms, whole) = (of(blocks.matrix(None)), of(blocks.exact()));
    println!("  by atoms {atoms:.7}, whole {whole:.7}");
    assert!((atoms - whole).abs() < 1e-5 && whole < -1.0, "{atoms} against {whole}");
}
