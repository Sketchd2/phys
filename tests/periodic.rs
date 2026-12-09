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
