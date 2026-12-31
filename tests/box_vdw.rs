//! The non-local correlation in a periodic box (`electrons::linear::box_vdw`),
//! checked against the cluster's sum and against itself.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::grid::{molecular_pruned_with, stratmann_share};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_vdw::{nonlocal_in_box, BoxNonlocalGrid};
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, overlap_kinetic, Cell};
use phys::electrons::scf::Batches;
use phys::electrons::linear::vdw_far::{far_own_rows, far_rows, FarSpec};
use phys::electrons::vdw::{density_and_gradient_on, kernel_table, nonlocal, Columns, CpuRows, Fade, NonlocalSpec, OwnColumns, OwnPoint, RowEngine, RowPoint, FLOOR, Z_AB_DF1};

fn water(c: [f64; 3]) -> (Basis, Vec<([f64; 3], f64)>) {
    let at = |p: [f64; 3]| [p[0] + c[0], p[1] + c[1], p[2] + c[2]];
    let (o, h1, h2) = (at([0.0, 0.0, 0.0]), at([0.0, 1.43, 1.1]), at([0.0, -1.43, 1.1]));
    let mut sh = Vec::new();
    for k in 0..6 {
        sh.push(Shell::primitive(o, 0, 0.3 * 3f64.powi(k)));
    }
    for k in 0..3 {
        sh.push(Shell::primitive(o, 1, 0.4 * 3f64.powi(k)));
    }
    sh.push(Shell::primitive(o, 2, 0.8));
    for x in [h1, h2] {
        for k in 0..3 {
            sh.push(Shell::primitive(x, 0, 0.3 * 3f64.powi(k)));
        }
        sh.push(Shell::primitive(x, 1, 0.7));
    }
    (Basis::new(sh), vec![(o, 1.0), (h1, 0.6), (h2, 0.6)])
}

/// `0.11` on the diagonal, `0.01` off it, ten electrons against `s`.
fn density(s: &Matrix) -> Matrix {
    let n = s.n;
    let mut d = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            d.a[i * n + j] = if i == j { 0.11 } else { 0.01 };
        }
    }
    let c = d.dot(s);
    for x in d.a.iter_mut() {
        *x *= 10.0 / c;
    }
    d
}

fn spec() -> NonlocalSpec {
    NonlocalSpec::in_the_field(Z_AB_DF1)
}

fn energy_at(basis: &Basis, atoms: &[([f64; 3], f64)], cell: Cell, d: &Matrix, cutoff: f64) -> f64 {
    let s = spec();
    let g = grid(&cell, atoms, s.radial, s.theta, false);
    let (lo, hi) = extent(&g);
    let bb = box_basis(basis, &cell, lo, hi);
    let dens = density_and_gradient_on(&bb.basis, &box_batches(&bb, &g), d, g.points.len());
    nonlocal_in_box(&cell, &g, &dens, s.z_ab, s.floor, kernel_table(), cutoff, None, false).nl.energy
}

/// In a box no image reaches, the box's sum is the cluster's on the same
/// (Stratmann) grid, to rounding (the box adds its points in their order in space,
/// the cluster in the grid's): no image is within the cutoff, and the tail is
/// `1 / Omega` small.
#[test]
fn a_box_too_large_for_any_image_has_the_clusters_nonlocal_energy() {
    let (basis, atoms) = water([50.0, 50.0, 50.0]);
    let cell = Cell::cubic(1e5);
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let s = spec();
    let g = molecular_pruned_with(&atoms, s.radial, s.theta, false, &stratmann_share);
    let dens = density_and_gradient_on(&basis, &Batches::new(&basis, &g), &d, g.points.len());
    let cluster = nonlocal(&g, &dens, s.z_ab, FLOOR, kernel_table()).energy;
    let boxed = energy_at(&basis, &atoms, cell, &d, 60.0);
    println!("  cluster {cluster:.15}, box {boxed:.15}");
    assert!((cluster - boxed).abs() < 1e-13 * cluster, "{:.1e}", cluster - boxed);
}

/// In a 9 bohr box the energy converges as the cutoff grows: the pairs past
/// it are carried by the kernel's asymptote spread over the cell. Measured
/// 0.0743826018, 0.0743822458, 0.0743822613 at 20, 30, 40.
#[test]
fn the_box_nonlocal_energy_converges_with_its_cutoff() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let e: Vec<f64> = [20.0, 30.0, 40.0].iter().map(|c| energy_at(&basis, &atoms, cell, &d, *c)).collect();
    println!("  20: {:.12}, 30: {:.12}, 40: {:.12}", e[0], e[1], e[2]);
    assert!((e[1] - e[2]).abs() < 1e-7 && (e[0] - e[2]).abs() < 1e-6, "{:.2e} {:.2e}", e[1] - e[2], e[0] - e[2]);
}

/// The box's non-local matrix is the derivative of its energy along a
/// change of the density matrix.
#[test]
fn the_box_nonlocal_matrix_is_the_derivative_of_its_energy() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let n = basis.size;
    let mut delta = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            delta.a[i * n + j] = 0.002 * ((((i + j) * 7 + i * j) % 5) as f64 - 2.0);
        }
    }
    for s in [spec(), NonlocalSpec { theta: 6, ..NonlocalSpec::smooth(Z_AB_DF1) }, NonlocalSpec { theta: 6, far: Some(FarSpec::default()), ..NonlocalSpec::smooth(Z_AB_DF1) }] {
    let g = BoxNonlocalGrid::new(&basis, &cell, &atoms, &s);
    let (_, v) = g.energy_and_matrix(&cell, &s, &d);
    let eps = 1e-4;
    let at = |x: f64| {
        let mut m = d.clone();
        for (a, b) in m.a.iter_mut().zip(&delta.a) {
            *a += x * b;
        }
        g.energy_and_matrix(&cell, &s, &m).0
    };
    let fd = (at(eps) - at(-eps)) / (2.0 * eps);
    println!("  tr(V delta) {:.12}, differences {fd:.12}", v.dot(&delta));
    assert!((v.dot(&delta) - fd).abs() < 1e-8, "{:.2e}", v.dot(&delta) - fd);
    }
}

/// The box's non-local gradient is the derivative of its energy: each atom
/// moved with its functions, the grid rebuilt, at a fixed density.
#[test]
fn the_box_nonlocal_gradient_is_its_derivative() {
    let cell = Cell::cubic(9.0);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let owner: Vec<usize> = basis.shells.iter().map(|sh| atoms.iter().position(|a| a.0 == sh.centre).expect("on an atom")).collect();
    let d = density(&overlap_kinetic(&basis, &cell).0);
    for s in [spec(), NonlocalSpec { theta: 6, ..NonlocalSpec::smooth(Z_AB_DF1) }, NonlocalSpec { theta: 6, far: Some(FarSpec::default()), ..NonlocalSpec::smooth(Z_AB_DF1) }] {
    let positions: Vec<[f64; 3]> = atoms.iter().map(|a| a.0).collect();
    let g = BoxNonlocalGrid::new(&basis, &cell, &atoms, &s).gradient(&basis, &cell, &positions, &owner, &s, &d);
    let h = 1e-4;
    let mut worst = 0.0f64;
    for a in 0..3 {
        for k in 0..3 {
            let shifted = |x: f64| {
                let mut b = basis.clone();
                for (sh, o) in b.shells.iter_mut().zip(&owner) {
                    if *o == a {
                        sh.centre[k] += x;
                    }
                }
                let mut at = atoms.clone();
                at[a].0[k] += x;
                BoxNonlocalGrid::new(&b, &cell, &at, &s).energy_and_matrix(&cell, &s, &d).0
            };
            let fd = (shifted(h) - shifted(-h)) / (2.0 * h);
            println!("  atom {a} axis {k}: analytic {:.10}, differences {fd:.10}", g[a][k]);
            worst = worst.max((fd - g[a][k]).abs());
        }
    }
    let net: f64 = (0..3).map(|k| g.iter().map(|x| x[k]).sum::<f64>().abs()).fold(0.0, f64::max);
    println!("  worst {worst:.2e}, net {net:.2e}");
    assert!(worst < 1e-7, "{worst:.2e}");
    }
}

/// Moving an atom and its functions by a lattice vector changes nothing.
#[test]
fn a_lattice_vector_changes_nothing_in_the_nonlocal_energy() {
    let edge = 9.0;
    let cell = Cell::cubic(edge);
    let (basis, atoms) = water([4.5, 4.5, 4.0]);
    let mut moved = basis.clone();
    for sh in moved.shells.iter_mut() {
        if sh.centre == atoms[1].0 {
            sh.centre[0] += edge;
            sh.centre[2] -= edge;
        }
    }
    let mut moved_atoms = atoms.clone();
    moved_atoms[1].0[0] += edge;
    moved_atoms[1].0[2] -= edge;
    let d = density(&overlap_kinetic(&basis, &cell).0);
    let a = energy_at(&basis, &atoms, cell, &d, 30.0);
    let b = energy_at(&moved, &moved_atoms, cell, &d, 30.0);
    println!("  {a:.15} against {b:.15}");
    assert!((a - b).abs() < 1e-12, "{:.2e}", a - b);
}

/// A box of unequal edges, and one that leans.
fn boxes() -> [Cell; 2] {
    [Cell::of([9.0, 10.5, 12.0]), Cell::leaning([9.0, 10.5, 12.0], [4.0, -3.5, 5.0])]
}

/// Points at random in a box, and every image of them within `reach` of it.
fn scattered(cell: &Cell, count: usize, reach: f64) -> (Vec<([f64; 3], [f64; 3])>, Vec<[f64; 3]>) {
    let mut seed = 5u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let points = (0..count).map(|_| ({
        let [x, y, z] = [next(), next(), next()];
        let [b, c] = [cell.vector([0, 1, 0]), cell.vector([0, 0, 1])];
        [cell.lengths[0] * x + b[0] * y + c[0] * z, b[1] * y + c[1] * z, c[2] * z]
    }, [next(), next(), next()])).collect();
    let span = cell.apart().map(|l| (reach / l).ceil() as i64);
    let mut shifts = Vec::new();
    for i in -span[0]..=span[0] {
        for j in -span[1]..=span[1] {
            shifts.extend((-span[2]..=span[2]).map(|k| cell.vector([i, j, k])));
        }
    }
    (points, shifts)
}

/// The largest difference of each number of the rows, and its largest size.
fn off<R>(a: &[R], b: &[R], of: &[&dyn Fn(&R) -> f64]) -> Vec<(f64, f64)> {
    of.iter().map(|f| a.iter().zip(b).fold((0.0f64, 0.0f64), |(w, m), (x, y)| (w.max((f(x) - f(y)).abs()), m.max(f(x).abs())))).collect()
}

/// The near part and the far part through the waves are the sum of every pair, in a
/// box of three different edges: the kernel carried on past its table, to a cutoff.
/// `q` from 1, so that the kernel has fallen to 2e-8 at the cutoff and where exactly a pair is
/// let go does not show.
///
/// What is left is the stored table's, which the pairs follow and waves smooth over:
/// 1.5e-7 of `a`'s 0.17 and 5.1e-6 of `b`'s 0.083, the same with 40 nodes or 120 and waves to
/// 6 or 8 a bohr; with a table twice as fine `b` is 1.0e-6 off.
#[test]
fn the_near_part_and_the_waves_are_every_pair() {
    boxes().iter().for_each(every_pair);
}

fn every_pair(cell: &Cell) {
    // No image of a point is at 31.7 from it: a pair just there is on either side.
    let (cutoff, table) = (31.7, kernel_table());
    let (points, shifts) = scattered(cell, 300, cutoff);
    let points: Vec<RowPoint> = points.iter().map(|(r, x)| RowPoint { r: *r, wn: 0.4 * x[0], q: 30f64.powf(x[1] * x[1]) }).collect();
    let mut among = Columns::default();
    for t in &shifts {
        points.iter().for_each(|p| among.push(std::array::from_fn(|k| p.r[k] + t[k]), p.wn, p.q));
    }
    // A step at the cutoff is no step.
    let whole = CpuRows.near_rows(&points, &among, &Fade::new(cutoff - 1e-9, cutoff, 1.0), table, true);
    let spec = FarSpec { cutoff, ..FarSpec::default() };
    let mut parts = CpuRows.near_rows(&points, &among, &spec.fade(), table, true);
    let near = parts.clone();
    for (p, f) in parts.iter_mut().zip(far_rows(&points, cell, &spec.fade(), table, &spec, true)) {
        p.a += f.a;
        p.b += f.b;
        p.c.iter_mut().zip(f.c).for_each(|(x, y)| *x += y);
    }
    let of: [&dyn Fn(&phys::electrons::vdw::RowSums) -> f64; 5] = [&|r| r.a, &|r| r.b, &|r| r.c[0], &|r| r.c[1], &|r| r.c[2]];
    let (off_by, without) = (off(&whole, &parts, &of), off(&whole, &near, &of));
    println!("  off by {off_by:?}\n  without the waves {without:?}");
    assert!(off_by.iter().zip([3e-7, 1e-5, 3e-6, 3e-6, 3e-6]).all(|((w, _), most)| *w < most), "{off_by:?}");
    assert!(without.iter().all(|(w, _)| *w > 1e-5), "the waves carry nothing here");
}

/// The same for the sums that take the kink off, `t` and the points with no term of their
/// own among them.
#[test]
fn the_near_part_and_the_waves_are_the_whole_of_the_kinks_sums() {
    boxes().iter().for_each(the_kinks_sums);
}

fn the_kinks_sums(cell: &Cell) {
    let (points, shifts) = scattered(cell, 300, 30.0);
    let w: Vec<f64> = points.iter().map(|(_, x)| x[0]).collect();
    // The density a uniform gas of that `q` has, or nothing.
    let points: Vec<OwnPoint> = points.iter().map(|(r, x)| { let q = 0.4 * 75f64.powf(x[1]); OwnPoint { r: *r, q, n2: if x[2] < 0.2 { 0.0 } else { (q.powi(3) / 30.0).powi(2) } } }).collect();
    let mut among = OwnColumns::default();
    for t in &shifts {
        points.iter().zip(&w).for_each(|(p, w)| among.push(std::array::from_fn(|k| p.r[k] + t[k]), *w, p.q, p.n2));
    }
    let whole = CpuRows.own_rows(&points, &among, true);
    let spec = FarSpec::default();
    let mut parts = CpuRows.own_near_rows(&points, &among, &spec.fade(), true);
    let near = parts.clone();
    for (p, f) in parts.iter_mut().zip(far_own_rows(&points, &w, cell, &spec.fade(), &spec, true)) {
        p.s += f.s;
        p.s1 += f.s1;
        p.t += f.t;
        p.c.iter_mut().zip(f.c).for_each(|(x, y)| *x += y);
    }
    // What each comes to in the energy: `s` with its point's own `n^2`.
    let scaled = |rows: Vec<phys::electrons::vdw::OwnRow>| rows.into_iter().zip(&points).map(|(mut r, p)| { r.s *= p.n2; r.s1 *= p.n2; r }).collect::<Vec<_>>();
    let (whole, parts, near) = (scaled(whole), scaled(parts), scaled(near));
    let of: [&dyn Fn(&phys::electrons::vdw::OwnRow) -> f64; 5] = [&|r| r.s, &|r| r.s1, &|r| r.t, &|r| r.c[0], &|r| r.c[2]];
    let (off_by, without) = (off(&whole, &parts, &of), off(&whole, &near, &of));
    println!("  off by {off_by:?}\n  without the waves {without:?}");
    assert!(off_by.iter().all(|(w, _)| *w < 1e-7), "{off_by:?}");
    assert!(without.iter().all(|(w, _)| *w > 1e-6), "the waves carry nothing here");
}
