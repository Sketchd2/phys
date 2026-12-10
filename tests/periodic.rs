//! The periodic box (`electrons::linear::periodic`), checked against the
//! cluster code it must reduce to and against sums made independently.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::integrals::{one_electron, one_electron_where};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::periodic::{overlap_kinetic, Cell};

/// A water in a small even-tempered basis with a d on the oxygen and a p on
/// each hydrogen, diffuse enough (exponents from 0.06) to reach its images in
/// a small box.
fn water_basis(shift: [f64; 3]) -> Basis {
    let at = |p: [f64; 3]| [p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]];
    let (o, h1, h2) = (at([0.0, 0.0, 0.0]), at([0.0, 1.43, 1.1]), at([0.0, -1.43, 1.1]));
    let mut sh = Vec::new();
    for k in 0..6 {
        sh.push(Shell::primitive(o, 0, 0.1 * 3f64.powi(k)));
    }
    for k in 0..3 {
        sh.push(Shell::primitive(o, 1, 0.15 * 3f64.powi(k)));
    }
    sh.push(Shell::primitive(o, 2, 0.8));
    for c in [h1, h2] {
        for k in 0..3 {
            sh.push(Shell::primitive(c, 0, 0.06 * 3f64.powi(k)));
        }
        sh.push(Shell::primitive(c, 1, 0.7));
    }
    Basis::new(sh)
}

fn worst(a: &Matrix, b: &Matrix) -> f64 {
    a.a.iter().zip(&b.a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
}

/// In a cell so large that no image is in reach, the Gamma-point overlap and
/// kinetic matrices are the cluster's, to the last bit.
#[test]
fn a_box_too_large_for_any_image_is_the_cluster() {
    let b = water_basis([0.0; 3]);
    let (s0, t0, _) = one_electron(&b, &[]);
    let (s, t) = overlap_kinetic(&b, &Cell::cubic(1000.0));
    assert_eq!(s.a, s0.a, "overlap");
    assert_eq!(t.a, t0.a, "kinetic");
}

/// Moving every function of one atom by a whole cell edge changes nothing:
/// a function and its image are the same function in a periodic box.
#[test]
fn a_lattice_vector_changes_nothing() {
    let cell = Cell::cubic(9.0);
    let b = water_basis([0.0; 3]);
    let mut moved = b.clone();
    for sh in moved.shells.iter_mut() {
        if sh.centre[1] > 1.0 {
            sh.centre[0] += 9.0;
            sh.centre[2] -= 9.0;
        }
    }
    let (s, t) = overlap_kinetic(&b, &cell);
    let (sm, tm) = overlap_kinetic(&moved, &cell);
    println!("  overlap moved by {:.1e}, kinetic by {:.1e}", worst(&s, &sm), worst(&t, &tm));
    assert!(worst(&s, &sm) < 1e-14 && worst(&t, &tm) < 1e-13);
}

/// In a small cell (9 bohr, every function reaching its images), the
/// Gamma-point sums against the cluster code applied to explicit copies: for
/// every cell out to four away (36 bohr, past the most diffuse pair's reach
/// of about 35), the cell's functions and that copy as one basis, one
/// `one_electron_where` over the pairs between them, and the sum over copies.
/// The two share no code but the primitive pair integrals, and the copies
/// reach further than the periodic code's own cutoff, so this also checks that
/// cutoff. (Two cells out, 18 bohr, left 3.7e-8 behind: the reference, not the
/// periodic sum, was short.)
#[test]
fn the_gamma_point_sums_match_explicit_copies() {
    let edge = 9.0;
    let cell = Cell::cubic(edge);
    let b = water_basis([0.0; 3]);
    let (s, t) = overlap_kinetic(&b, &cell);
    let (s_cluster, _, _) = one_electron(&b, &[]);
    let ns = b.shells.len();
    let n = b.size;
    let mut s_ref = Matrix::zeros(n);
    let mut t_ref = Matrix::zeros(n);
    let far = 4i32;
    for i in -far..=far {
        for j in -far..=far {
            for k in -far..=far {
                let tv = [i as f64 * edge, j as f64 * edge, k as f64 * edge];
                let mut shells = b.shells.clone();
                for sh in &b.shells {
                    let mut c = sh.clone();
                    for e in 0..3 {
                        c.centre[e] += tv[e];
                    }
                    shells.push(c);
                }
                let two = Basis::new(shells);
                // Pairs (copy shell, cell shell): the copy's index is the larger.
                let (sb, tb, _) = one_electron_where(&two, &[], &|a, bb| bb < ns && a >= ns);
                for r in 0..n {
                    for c in 0..n {
                        s_ref.a[r * n + c] += sb.a[(n + c) * two.size + r];
                        t_ref.a[r * n + c] += tb.a[(n + c) * two.size + r];
                    }
                }
            }
        }
    }
    let (ws, wt) = (worst(&s, &s_ref), worst(&t, &t_ref));
    let largest_image = worst(&s, &s_cluster);
    println!("  overlap {ws:.1e}, kinetic {wt:.1e} from explicit copies; the images move the overlap by up to {largest_image:.3}");
    assert!(largest_image > 0.05, "the cell is too large to test the images");
    assert!(ws < 1e-12 && wt < 1e-12);
}

fn water_atoms(shift: [f64; 3]) -> Vec<([f64; 3], f64)> {
    let at = |p: [f64; 3]| [p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]];
    vec![(at([0.0, 0.0, 0.0]), 1.0), (at([0.0, 1.43, 1.1]), 0.6), (at([0.0, -1.43, 1.1]), 0.6)]
}

/// In a box no image reaches (1e5 bohr; the grid's furthest points are a few
/// thousand bohr out, and an image only matters within 4.56^2 of the nearest
/// distance), the box's grid is the cluster's grid with Stratmann's partition,
/// point for point and weight for weight, to the last bit.
#[test]
fn a_box_too_large_for_any_image_has_the_clusters_grid() {
    use phys::electrons::grid::{molecular_pruned_with, stratmann_share};
    use phys::electrons::linear::periodic::grid;
    let atoms = water_atoms([10.0, 10.0, 10.0]);
    let g0 = molecular_pruned_with(&atoms, 70, 16, true, &stratmann_share);
    let g = grid(&Cell::cubic(1e5), &atoms, 70, 16, true);
    assert_eq!(g.points.len(), g0.points.len(), "points");
    assert_eq!(g.points, g0.points);
    assert_eq!(g.weights, g0.weights);
    assert_eq!(g.owner, g0.owner);
    assert_eq!(g.raw, g0.raw);
}

/// The box's partition covers space exactly once: at any point, the shares of
/// every atom and every image of it sum to one, to rounding. Points spread
/// through a 9-bohr cell holding one water, where every share competes with
/// images; an image `A + T`'s share at `p` is atom `A`'s at `p - T`. 25
/// points: one water in 729 bohr^3 is mostly empty, and a point far from every
/// atom needs every image within 4.56^2 times that distance, so 400 points
/// took nine minutes (they agreed to 2.0e-15). What it checks is that images
/// are treated consistently: a partition that ignores them sums to 140 here.
/// It cannot see a wrong but normalised partition (competitors cut at 1.5
/// times the nearest distance instead of 4.56 still sum to one); that is the
/// large-box test's, which demands Stratmann's weights to the bit and fails
/// against it.
#[test]
fn the_box_partition_sums_to_one_everywhere() {
    use phys::electrons::linear::periodic::share;
    let edge = 9.0;
    let cell = Cell::cubic(edge);
    let atoms: Vec<[f64; 3]> = water_atoms([2.0, 3.0, 4.0]).iter().map(|a| cell.wrap(a.0)).collect();
    let mut worst: f64 = 0.0;
    let mut seed: u64 = 12345;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    for _ in 0..25 {
        let p = [next() * edge, next() * edge, next() * edge];
        let mut total = 0.0;
        for a in &atoms {
            // Images of the atom near enough to take a share: within 4.56 times
            // the nearest distance, which is under half the cell's diagonal.
            for i in -4i32..=4 {
                for j in -4i32..=4 {
                    for k in -4i32..=4 {
                        let t = [i as f64 * edge, j as f64 * edge, k as f64 * edge];
                        total += share(&cell, &atoms, *a, [p[0] - t[0], p[1] - t[1], p[2] - t[2]]);
                    }
                }
            }
        }
        worst = worst.max((total - 1.0).abs());
    }
    println!("  25 points: the shares of every atom and image sum to one within {worst:.1e}");
    assert!(worst < 1e-12, "the partition does not sum to one: {worst:.1e}");
}

/// The box's grid integrates over the cell: the weights sum to the cell's
/// volume, to the quadrature's accuracy. Integrating a constant weighs the
/// empty space between atoms, where the partition's edges are, as much as the
/// nuclei, so it converges slowly with the grid: measured, -1.8e-3 at 70
/// radial and 16 angular points, +4.8e-4 at (100, 24), +4.5e-5 at (150, 32)
/// (the last took ten minutes, too long for the suite; the exact check of
/// coverage is `the_box_partition_sums_to_one_everywhere`). And an atom moved
/// by a lattice vector gives the same grid.
#[test]
fn the_box_grid_integrates_over_the_cell() {
    use phys::electrons::linear::periodic::grid;
    let edge = 9.0;
    let cell = Cell::cubic(edge);
    let atoms = water_atoms([2.0, 3.0, 4.0]);
    let g = grid(&cell, &atoms, 70, 16, true);
    let volume: f64 = g.weights.iter().sum();
    let rel = (volume - edge * edge * edge) / (edge * edge * edge);
    println!("  {} points, weights sum to {volume:.6} against the cell's {:.6} (relative {rel:+.2e})", g.points.len(), edge * edge * edge);
    assert!(rel.abs() < 2.5e-3, "the grid does not cover the cell: {rel:+.2e}");
    let mut moved = atoms.clone();
    moved[1].0[0] += edge;
    moved[2].0[2] -= 2.0 * edge;
    let gm = grid(&cell, &moved, 70, 16, true);
    assert_eq!(g.weights, gm.weights);
}
