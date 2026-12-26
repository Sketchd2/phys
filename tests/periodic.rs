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
/// kinetic matrices are the cluster's, to rounding (the box adds the same terms
/// in another order, `linear::primitives`).
#[test]
fn a_box_too_large_for_any_image_is_the_cluster() {
    let b = water_basis([0.0; 3]);
    let (s0, t0, _) = one_electron(&b, &[]);
    let (s, t) = overlap_kinetic(&b, &Cell::cubic(1000.0));
    // The largest elements are 1 and some 30.
    println!("  overlap off by {:.1e}, kinetic by {:.1e}", worst(&s, &s0), worst(&t, &t0));
    assert!(worst(&s, &s0) < 2e-15, "overlap");
    assert!(worst(&t, &t0) < 3e-14, "kinetic");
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
/// point for point to the last bit and weight for weight to rounding: a share is
/// the same product of the same factors, multiplied in the order of the box's
/// lists (`linear::shares`) and not of the atoms. Two roundings, measured apart:
/// 4.8e-14 of a share at the points inside the cell (the worst 1200 bohr out,
/// where a share turns on small differences of large distances), and 7.5e-13 at
/// those outside it, which the lists bring into the cell by adding 1e5 bohr,
/// rounding a place to 1e-11. With the molecule in the cell's middle no point is
/// outside, and the shares are within 5e-16.
#[test]
fn a_box_too_large_for_any_image_has_the_clusters_grid() {
    use phys::electrons::grid::{molecular_pruned_with, stratmann_share};
    use phys::electrons::linear::periodic::grid;
    let atoms = water_atoms([10.0, 10.0, 10.0]);
    let g0 = molecular_pruned_with(&atoms, 70, 16, true, &stratmann_share);
    let g = grid(&Cell::cubic(1e5), &atoms, 70, 16, true);
    assert_eq!(g.points.len(), g0.points.len(), "points");
    assert_eq!(g.points, g0.points);
    let (mut inside, mut outside) = (0.0f64, 0.0f64);
    for i in 0..g.points.len() {
        let off = (g.weights[i] - g0.weights[i]).abs() / g.raw[i];
        let worst = if g.points[i].iter().all(|x| (0.0..1e5).contains(x)) { &mut inside } else { &mut outside };
        *worst = worst.max(off);
    }
    println!("  shares within {inside:.1e} inside the cell, {outside:.1e} outside");
    assert!(inside < 2e-13, "a share in the cell is off by {inside:.1e}");
    assert!(outside < 3e-12, "a share outside the cell is off by {outside:.1e}");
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
/// large-box test's, which demands Stratmann's weights to rounding and fails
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

/// A water in a tight even-tempered basis (every exponent from 0.3 up, so a
/// function reaches about 10 bohr and a point in a 9-bohr box sees a few dozen
/// copies rather than hundreds), with an s, p and d on the oxygen and an s and
/// p on each hydrogen.
fn tight_water_basis(shift: [f64; 3]) -> Basis {
    let at = |p: [f64; 3]| [p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]];
    let (o, h1, h2) = (at([0.0, 0.0, 0.0]), at([0.0, 1.43, 1.1]), at([0.0, -1.43, 1.1]));
    let mut sh = Vec::new();
    for k in 0..6 {
        sh.push(Shell::primitive(o, 0, 0.3 * 3f64.powi(k)));
    }
    for k in 0..3 {
        sh.push(Shell::primitive(o, 1, 0.4 * 3f64.powi(k)));
    }
    sh.push(Shell::primitive(o, 2, 0.8));
    for c in [h1, h2] {
        for k in 0..3 {
            sh.push(Shell::primitive(c, 0, 0.3 * 3f64.powi(k)));
        }
        sh.push(Shell::primitive(c, 1, 0.7));
    }
    Basis::new(sh)
}

/// A density matrix whose density is positive everywhere and couples every
/// pair of functions: `0.1 I + 0.01 J` (`J` all ones), so
/// `rho = 0.1 sum_i phi_i^2 + 0.01 (sum_i phi_i)^2`, with each `phi` the sum
/// over its images in a box. (A diagonal one only sees each function's overlap
/// with its own images, which for tight functions 9 bohr apart is 1e-6.)
fn some_density(n: usize) -> Matrix {
    let mut d = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            d.a[i * n + j] = if i == j { 0.11 } else { 0.01 };
        }
    }
    d
}

/// Exchange-correlation in a box no image reaches is the cluster's on the same
/// (Stratmann) grid, energy and matrix, to rounding: the box basis is the
/// cell's, the batches the cluster's, the code the same, and the shares the same
/// but for the order of their factors.
#[test]
fn a_box_too_large_for_any_image_has_the_clusters_exchange_correlation() {
    use phys::electrons::functional::Functional;
    use phys::electrons::grid::{molecular_pruned_with, stratmann_share};
    use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid};
    use phys::electrons::linear::xc::exchange_correlation_screened;
    use phys::electrons::scf::Batches;
    let shift = [10.0, 10.0, 10.0];
    let b = tight_water_basis(shift);
    let atoms = water_atoms(shift);
    let cell = Cell::cubic(1e5);
    let d = some_density(b.size);
    let g0 = molecular_pruned_with(&atoms, 70, 16, true, &stratmann_share);
    let (e0, a0, _, _) = exchange_correlation_screened(&b, &Batches::new(&b, &g0), Functional::Pbe, &d, &d, 0.0);
    let g = grid(&cell, &atoms, 70, 16, true);
    let (lo, hi) = extent(&g);
    let bb = box_basis(&b, &cell, lo, hi);
    assert_eq!(bb.basis.size, b.size, "an image was taken");
    let (e, a, _, _) = exchange_correlation_screened(&bb.basis, &box_batches(&bb, &g), Functional::Pbe, &d, &d, 0.0);
    let worst = a.a.iter().zip(&a0.a).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
    println!("  energy {:.1e} off, matrix {worst:.1e}", e - e0);
    assert!((e - e0).abs() < 1e-12 && worst < 1e-12, "{e} against {e0}, the matrix {worst:.1e}");
}

/// In a 9-bohr box, the box's density: (1) at a sample of grid points it is the
/// sum over explicit copies of every function (cell plus images out to three
/// cells, from the cluster code's function values, no periodic code), and (2)
/// it integrates over the box's grid to `tr(D S)` with the box's own overlap
/// (`overlap_kinetic`), not the cluster's. And moving an atom by a lattice
/// vector leaves the exchange-correlation energy as it was.
#[test]
fn the_box_density_is_the_sum_over_images() {
    use phys::electrons::functional::Functional;
    use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid};
    use phys::electrons::linear::xc::{density_screened, exchange_correlation_screened};
    use phys::electrons::values::at_shells;
    let edge = 9.0;
    let cell = Cell::cubic(edge);
    let shift = [2.0, 3.0, 4.0];
    let b = tight_water_basis(shift);
    let atoms = water_atoms(shift);
    let n = b.size;
    let d = some_density(n);
    let g = grid(&cell, &atoms, 70, 16, true);
    let (lo, hi) = extent(&g);
    let bb = box_basis(&b, &cell, lo, hi);
    let batches = box_batches(&bb, &g);
    let rho = density_screened(&bb.basis, &batches, Functional::Pbe, &d, &d, g.points.len(), 0.0);
    // (1) Explicit copies at every 997th point.
    let mut worst: f64 = 0.0;
    for (ip, p) in g.points.iter().enumerate().step_by(997) {
        let mut phi = vec![0.0; n];
        for i in -3i32..=3 {
            for j in -3i32..=3 {
                for k in -3i32..=3 {
                    let q = [p[0] - i as f64 * edge, p[1] - j as f64 * edge, p[2] - k as f64 * edge];
                    let mut v = vec![0.0; n];
                    at_shells(&b, &(0..b.shells.len()).collect::<Vec<_>>(), q, &mut v, None);
                    for f in 0..n {
                        phi[f] += v[f];
                    }
                }
            }
        }
        let brute: f64 = (0..n).flat_map(|f| (0..n).map(move |h| (f, h))).map(|(f, h)| d.a[f * n + h] * phi[f] * phi[h]).sum();
        worst = worst.max((rho[ip][0].0 - brute).abs() / brute.max(1e-3));
    }
    // (2) The integral.
    let integral: f64 = g.weights.iter().zip(&rho).map(|(w, r)| w * r[0].0).sum();
    let (s_box, _) = overlap_kinetic(&b, &cell);
    let (s_cluster, _, _) = one_electron(&b, &[]);
    let tr = |s: &Matrix| (0..n * n).map(|i| d.a[i] * s.a[i]).sum::<f64>();
    println!("  {} box functions for {n} cell functions; density against explicit copies within {worst:.1e} (relative); integral {integral:.8} against tr(D S) {:.8} in the box, {:.8} in the cluster", bb.basis.size, tr(&s_box), tr(&s_cluster));
    assert!(worst < 1e-12, "the box density is not the sum over images: {worst:.1e}");
    // Measured: the integral is 1.4e-7 (relative) off the box's tr(D S) and
    // the cluster's is 2.2e-5 off it, so the integral tells them apart.
    let (off_box, off_cluster) = ((integral - tr(&s_box)).abs(), (integral - tr(&s_cluster)).abs());
    assert!(off_box < 1e-6 * tr(&s_box), "integral {integral} against {}", tr(&s_box));
    assert!(off_cluster > 20.0 * off_box, "the integral cannot tell the box from the cluster");
    // A lattice vector.
    let (e, _, _, _) = exchange_correlation_screened(&bb.basis, &batches, Functional::Pbe, &d, &d, 0.0);
    let mut moved = b.clone();
    for sh in moved.shells.iter_mut() {
        if sh.centre[1] > shift[1] + 1.0 {
            sh.centre[0] += edge;
        }
    }
    let mut moved_atoms = atoms.clone();
    moved_atoms[1].0[0] += edge;
    let gm = grid(&cell, &moved_atoms, 70, 16, true);
    let (lo, hi) = extent(&gm);
    let bm = box_basis(&moved, &cell, lo, hi);
    let (em, _, _, _) = exchange_correlation_screened(&bm.basis, &box_batches(&bm, &gm), Functional::Pbe, &d, &d, 0.0);
    println!("  exchange-correlation {e:.12}, with an atom moved by a lattice vector {em:.12}");
    assert!((e - em).abs() < 1e-10);
}

/// The box partition's analytic gradient (`periodic::share_gradient`) is the
/// central difference of the share it differentiates
/// (`share_gradient_by_differences`), atom by atom, with every image moving
/// with its atom and the point moving with its owner. Two waters in a 9-bohr
/// cell, so a point's share competes with images of both; 200 points, each
/// 0.2 to 4 bohr from an owner drawn at random, which is where the cells'
/// edges are. Differences at `h = 1e-5` are good to about 1e-9 here, and the
/// largest gradient is order one, so a factor dropped from the chain rule
/// cannot hide under the tolerance; the test also asserts that it saw one.
#[test]
fn the_box_partition_gradient_is_its_derivative() {
    use phys::electrons::linear::periodic::{share_gradient, share_gradient_by_differences};
    let edge = 9.0;
    let cell = Cell::cubic(edge);
    let mut atoms: Vec<[f64; 3]> = water_atoms([2.0, 3.0, 4.0]).iter().map(|a| cell.wrap(a.0)).collect();
    atoms.extend(water_atoms([6.5, 7.0, 1.5]).iter().map(|a| cell.wrap(a.0)));
    let na = atoms.len();
    let mut seed: u64 = 987654321;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let dense = |v: Vec<(usize, [f64; 3])>| {
        let mut g = vec![[0.0; 3]; na];
        for (c, x) in v {
            for k in 0..3 {
                g[c][k] += x[k];
            }
        }
        g
    };
    let (mut worst, mut largest): (f64, f64) = (0.0, 0.0);
    for _ in 0..200 {
        let owner = ((next() * na as f64) as usize).min(na - 1);
        let (r, ct, ph) = (0.2 + 3.8 * next(), 2.0 * next() - 1.0, 2.0 * std::f64::consts::PI * next());
        let st = (1.0 - ct * ct).sqrt();
        let o = atoms[owner];
        let p = [o[0] + r * st * ph.cos(), o[1] + r * st * ph.sin(), o[2] + r * ct];
        let a = dense(share_gradient(&cell, &atoms, owner, p));
        let b = dense(share_gradient_by_differences(&cell, &atoms, owner, p));
        for (x, y) in a.iter().zip(&b) {
            for k in 0..3 {
                worst = worst.max((x[k] - y[k]).abs());
                largest = largest.max(y[k].abs());
            }
        }
    }
    println!("  200 points: analytic against differences within {worst:.1e}, largest component {largest:.3}");
    assert!(largest > 0.1, "no point tested a gradient: largest {largest:.1e}");
    assert!(worst < 1e-7, "the partition's gradient is not its derivative: {worst:.1e}");
}

/// The share that finds its few neighbours first is the share that looks at
/// every atom that could possibly matter: Stratmann's products written out in
/// full, over every image within `q^2` times the nearest distance, to the bit
/// (a share below 1e-19 may be zero).
/// Near points, far ones, and an empty corner of the box where hundreds of
/// images compete.
#[test]
fn a_share_is_the_whole_product() {
    use phys::electrons::grid::{stratmann_s, STRATMANN_RATIO};
    use phys::electrons::linear::periodic::share;
    let cell = Cell { lengths: [11.754, 11.754, 13.1] };
    let mut atoms: Vec<[f64; 3]> = water_atoms([2.0, 3.0, 4.0]).iter().map(|a| cell.wrap(a.0)).collect();
    atoms.extend(water_atoms([3.5, 7.0, 1.5]).iter().map(|a| cell.wrap(a.0)));
    let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    let full = |owner: [f64; 3], p: [f64; 3]| {
        let mut all = Vec::new();
        for x in &atoms {
            for i in -9i32..=9 {
                for j in -9i32..=9 {
                    for k in -9i32..=9 {
                        let y = [x[0] + i as f64 * cell.lengths[0], x[1] + j as f64 * cell.lengths[1], x[2] + k as f64 * cell.lengths[2]];
                        all.push((y, dist(p, y)));
                    }
                }
            }
        }
        let nearest = all.iter().map(|a| a.1).fold(f64::INFINITY, f64::min);
        let (mut mine, mut total) = (0.0, 0.0);
        for (xk, rk) in all.iter().filter(|a| a.1 < STRATMANN_RATIO * nearest) {
            let mut pk = 1.0;
            for (xj, rj) in all.iter().filter(|a| a.1 < STRATMANN_RATIO * STRATMANN_RATIO * nearest) {
                if xj != xk {
                    pk *= stratmann_s((rk - rj) / dist(*xk, *xj));
                }
                if pk == 0.0 {
                    break;
                }
            }
            total += pk;
            if *xk == owner {
                mine = pk;
            }
        }
        mine / total
    };
    let mut seed = 4242u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut between, mut whole, mut none) = (0, 0, 0);
    for i in 0..60 {
        let o = atoms[i % atoms.len()];
        let r = 0.3 + 7.0 * next().powi(2);
        let d = [next() - 0.5, next() - 0.5, next() - 0.5];
        let n = dist(d, [0.0; 3]);
        let p = [o[0] + r * d[0] / n, o[1] + r * d[1] / n, o[2] + r * d[2] / n];
        let (a, b) = (share(&cell, &atoms, o, p), full(o, p));
        assert!(a.to_bits() == b.to_bits() || (a == 0.0 && b < 1e-19), "at {p:?} of {o:?}: {a} against {b}");
        *(if a == 0.0 { &mut none } else if a == 1.0 { &mut whole } else { &mut between }) += 1;
    }
    println!("  60 points: {between} shared, {whole} whole, {none} none");
    assert!(between > 10 && none > 3 && whole > 3);
}

/// The narrowed image search returns what the whole-cube search returns, in
/// the same order and to the bit, over separations and reaches across and
/// beyond the cell, including reaches that land exactly on an image; and it
/// is faster.
#[test]
fn the_image_search_is_the_full_search() {
    let cell = Cell { lengths: [11.754, 11.754, 13.1] };
    let mut seed = 17u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut cases = Vec::new();
    for _ in 0..4000 {
        let d = [(next() - 0.5) * 30.0, (next() - 0.5) * 30.0, (next() - 0.5) * 30.0];
        let reach = 30.0 * next();
        cases.push((d, reach));
    }
    // Reaches exactly at an image's distance, where rounding decides.
    for i in 0..400 {
        let d = [(next() - 0.5) * 12.0, (next() - 0.5) * 12.0, 0.0];
        let t = [((i % 5) as f64 - 2.0) * 11.754, ((i / 5 % 5) as f64 - 2.0) * 11.754, 0.0];
        let reach = ((d[0] + t[0]).powi(2) + (d[1] + t[1]).powi(2) + (d[2] + t[2]).powi(2)).sqrt();
        cases.push((d, reach));
    }
    for (d, reach) in &cases {
        let a = cell.images_within(*d, *reach);
        let b = cell.images_within_reference(*d, *reach);
        assert_eq!(a.len(), b.len(), "{d:?} {reach}");
        for (x, y) in a.iter().zip(&b) {
            assert!(x.iter().zip(y).all(|(p, q)| p.to_bits() == q.to_bits()), "{d:?} {reach}");
        }
    }
    let time = |f: &dyn Fn([f64; 3], f64) -> usize| {
        let t = std::time::Instant::now();
        let mut s = 0;
        for _ in 0..20 {
            for (d, r) in &cases {
                s += f(*d, *r);
            }
        }
        (t.elapsed().as_secs_f64(), s)
    };
    let (tn, sn) = time(&|d, r| cell.images_within(d, r).len());
    let (to, so) = time(&|d, r| cell.images_within_reference(d, r).len());
    assert_eq!(sn, so);
    println!("  {} cases: narrowed {tn:.3} s, whole cube {to:.3} s ({:.2}x)", cases.len(), to / tn);
}
