//! The non-local correlation (vdW-DF, `electrons::vdw`) in a periodic box, by
//! the owner's choice of 2026-12-13: the cluster's direct double sum over grid
//! points, each point now summed against every other point *and its images*
//! within a cutoff `R_c`, and everything beyond the cutoff by the kernel's own
//! asymptote summed over the lattice as a continuum.
//!
//! The energy of a cell is
//!
//! ```text
//! E = 1/2 sum_(i in cell) sum_(j in cell) sum_T w_i n_i w_j n_j phi(q_i r, q_j r),
//! r = |r_i - r_j - T|,
//! ```
//!
//! which converges absolutely: the kernel falls as `r^-6`
//! (`phi -> -C / (d1^2 d2^2 (d1^2 + d2^2))`, `vdw::phi_asymptotic`). Pairs
//! within `R_c` are summed exactly as the cluster sums them, the table and its
//! clamping included. Beyond, each pair's images are spread uniformly over the
//! cell, `sum_(|r + T| > R_c) |r + T|^-6 -> 4 pi / (3 Omega R_c^3)`, which adds
//! to each row `sum_j w_j n_j phi_tail(q_i, q_j)`,
//! `phi_tail = -C 4 pi / (3 Omega R_c^3) / (q_i^2 q_j^2 (q_i^2 + q_j^2))`.
//! That is exact only as `R_c` grows: the kernel is its asymptote only where
//! both `q r` are past `vdw::ASYMPTOTIC_FROM`, and a low-density point between
//! molecules has `q` of a few tenths. How the energy converges with `R_c` is
//! measured (`tests/box_vdw.rs`). In a box no image reaches it is the cluster's
//! sum on the same grid, the tail vanishing with `1 / Omega`.

use super::super::grid::Grid;
use super::super::vdw::{q0_and_slopes, row_engine, take_kink_off, Columns, KernelTable, RowPoint, Nonlocal, NonlocalForces, ASYMPTOTE_C};
use super::super::scf::parallel_interleaved;
use super::periodic::Cell;

/// One kept point: its index on the grid, position, weight times density,
/// density, and `q0` with its slopes.
struct Point {
    at: usize,
    r: [f64; 3],
    wn: f64,
    n: f64,
    q: f64,
    dq_dn: f64,
    dq_dg2: f64,
}

/// The lattice vectors, the zero one first, whose images of points between `lo` and
/// `hi` can come within `cutoff` of one of them.
fn lattice(cell: &Cell, lo: [f64; 3], hi: [f64; 3], cutoff: f64) -> Vec<[i64; 3]> {
    let span: Vec<i64> = (0..3).map(|k| ((hi[k] - lo[k] + cutoff) / cell.lengths[k]).ceil() as i64).collect();
    let mut lattice = vec![[0i64; 3]];
    for i in -span[0]..=span[0] {
        for j in -span[1]..=span[1] {
            for k in -span[2]..=span[2] {
                if (i, j, k) != (0, 0, 0) {
                    lattice.push([i, j, k]);
                }
            }
        }
    }
    lattice
}

/// [`super::super::vdw::nonlocal_for_forces`] in the box: the energy, its
/// derivatives with respect to each point's density and gradient, and what
/// the forces read (`dE/dw` and `dE/dr` at fixed density, each point's images
/// moving with it). `grid` is the box's (`periodic::grid`), `density` the
/// density and gradient at its points.
#[allow(clippy::too_many_arguments)]
pub fn nonlocal_in_box(cell: &Cell, grid: &Grid, density: &[(f64, [f64; 3])], z_ab: f64, floor: f64, table: &KernelTable, cutoff: f64, with_c: bool) -> NonlocalForces {
    let points: Vec<Point> = grid
        .points
        .iter()
        .zip(&grid.weights)
        .zip(density)
        .enumerate()
        .filter_map(|(at, ((r, w), (n, g)))| {
            let wn = w * n;
            if *n <= 0.0 || wn.abs() < floor {
                return None;
            }
            let (q, dq_dn, dq_dg2) = q0_and_slopes(*n, g[0] * g[0] + g[1] * g[1] + g[2] * g[2], z_ab);
            Some(Point { at, r: *r, wn, n: *n, q, dq_dn, dq_dg2 })
        })
        .collect();
    // Every kept point and image that can be within the cutoff of a kept
    // point, lattice vector by lattice vector, the zero
    // vector first.
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in &points {
        for k in 0..3 {
            lo[k] = lo[k].min(p.r[k]);
            hi[k] = hi[k].max(p.r[k]);
        }
    }
    let mut images = Columns::default();
    for t in &lattice(cell, lo, hi, cutoff) {
        let tv = [t[0] as f64 * cell.lengths[0], t[1] as f64 * cell.lengths[1], t[2] as f64 * cell.lengths[2]];
        for p in &points {
            let y = [p.r[0] + tv[0], p.r[1] + tv[1], p.r[2] + tv[2]];
            let outside: f64 = (0..3).map(|k| if y[k] < lo[k] { lo[k] - y[k] } else if y[k] > hi[k] { y[k] - hi[k] } else { 0.0 }).map(|x| x * x).sum::<f64>().sqrt();
            if outside <= cutoff {
                images.push(y, p.wn, p.q);
            }
        }
    }
    let volume: f64 = cell.lengths.iter().product();
    let spread = 4.0 * std::f64::consts::PI / (3.0 * volume * cutoff.powi(3));
    let rows_of: Vec<RowPoint> = points.iter().map(|p| RowPoint { r: p.r, wn: p.wn, q: p.q }).collect();
    let near = row_engine().rows_among(&rows_of, &images, cutoff, table, with_c);
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        idx.map(|i| {
            let a = &points[i];
            let (mut sa, mut sb, sc) = (near[i].a, near[i].b, near[i].c);
            // Beyond the cutoff: the asymptote over a uniform spread of images.
            let qi2 = a.q * a.q;
            for b in &points {
                let qj2 = b.q * b.q;
                let s = qi2 + qj2;
                let f = -ASYMPTOTE_C * spread / (qi2 * qj2 * s);
                sa += b.wn * f;
                sb += b.wn * f * (-2.0 / a.q - 2.0 * a.q / s);
            }
            (i, sa, sb, sc)
        })
        .collect::<Vec<_>>()
    };
    let m = grid.points.len();
    let (mut energy, mut v_n, mut v_g2, mut de_dw, mut de_dr) = (0.0, vec![0.0; m], vec![0.0; m], vec![0.0; m], vec![[0.0; 3]; m]);
    let mut rows = vec![(0.0, 0.0, [0.0; 3]); points.len()];
    for part in parallel_interleaved(points.len(), &job) {
        for (i, sa, sb, sc) in part {
            rows[i] = (sa, sb, sc);
        }
    }
    for (p, (sa, sb, sc)) in points.iter().zip(&rows) {
        energy += 0.5 * p.wn * sa;
        v_n[p.at] = sa + p.n * sb * p.dq_dn;
        v_g2[p.at] = p.n * sb * p.dq_dg2;
        de_dw[p.at] = p.n * sa;
        de_dr[p.at] = [p.wn * sc[0], p.wn * sc[1], p.wn * sc[2]];
    }
    NonlocalForces { nl: Nonlocal { energy, v_n, v_g2 }, de_dw, de_dr }
}

/// The cutoff the solver uses, bohr. Measured on a water in a 9 bohr box
/// (`examples/box_vdw.rs`, the solve's grid (20, 6), the smallest `q` kept
/// 1.21): 0.0743826018 at 20, 0.0743822458 at 30, 0.0743822613 at 40, so 30
/// is within 1.6e-8 of 40.
pub const CUTOFF: f64 = 30.0;

/// What the box's non-local term reads from a density: the box's grid for
/// `spec`, the basis with images reaching it, and their batches.
pub struct BoxNonlocalGrid {
    pub grid: Grid,
    pub images: super::periodic::BoxBasis,
    pub batches: super::super::scf::Batches,
}

impl BoxNonlocalGrid {
    /// `atoms` with their grid scales; unpruned, as the cluster's is.
    pub fn new(basis: &super::super::basis::Basis, cell: &Cell, atoms: &[([f64; 3], f64)], spec: &super::super::vdw::NonlocalSpec) -> BoxNonlocalGrid {
        let grid = super::periodic::grid(cell, atoms, spec.radial, spec.theta, false);
        let (lo, hi) = super::periodic::extent(&grid);
        let images = super::periodic::box_basis(basis, cell, lo, hi);
        let batches = super::periodic::box_batches(&images, &grid);
        BoxNonlocalGrid { grid, images, batches }
    }

    /// The term as `spec` has it, of a density on this grid.
    fn nonlocal(&self, cell: &Cell, spec: &super::super::vdw::NonlocalSpec, dens: &[(f64, [f64; 3])], with_c: bool) -> NonlocalForces {
        let mut f = nonlocal_in_box(cell, &self.grid, dens, spec.z_ab, spec.floor, super::super::vdw::kernel_table(), CUTOFF, with_c);
        if spec.smooth {
            let (lo, hi) = super::periodic::extent(&self.grid);
            let images: Vec<[f64; 3]> = lattice(cell, lo, hi, CUTOFF).iter().map(|t| std::array::from_fn(|k| t[k] as f64 * cell.lengths[k])).collect();
            take_kink_off(&mut f, &self.grid, dens, spec.z_ab, spec.floor, &images, CUTOFF, with_c);
        }
        f
    }

    /// The non-local energy and its Kohn-Sham matrix (both spins) for the
    /// total density `d`.
    pub fn energy_and_matrix(&self, cell: &Cell, spec: &super::super::vdw::NonlocalSpec, d: &super::super::linalg::Matrix) -> (f64, super::super::linalg::Matrix) {
        let dens = super::super::vdw::density_and_gradient_on(&self.images.basis, &self.batches, d, self.grid.points.len());
        let f = self.nonlocal(cell, spec, &dens, false);
        let v = super::super::vdw::nonlocal_matrix_sized(&self.images.basis, &self.batches, &dens, &f.nl, d.n);
        (f.nl.energy, v)
    }

    /// The non-local energy's gradient, hartree per bohr per atom, at the
    /// total density `d`: `gradient::nonlocal_gradient_on` over the box's
    /// grid with Stratmann's partition over images. `owner[shell]` is the atom
    /// each shell sits on; `positions` the atoms (any image).
    pub fn gradient(&self, basis: &super::super::basis::Basis, cell: &Cell, positions: &[[f64; 3]], owner: &[usize], spec: &super::super::vdw::NonlocalSpec, d: &super::super::linalg::Matrix) -> Vec<[f64; 3]> {
        let dens = super::super::vdw::density_and_gradient_on(&self.images.basis, &self.batches, d, self.grid.points.len());
        let f = self.nonlocal(cell, spec, &dens, true);
        let mut fowner = vec![0usize; basis.size];
        for (is, sh) in basis.shells.iter().enumerate() {
            for k in 0..sh.size() {
                fowner[basis.offsets[is] + k] = owner[is];
            }
        }
        let wrapped: Vec<[f64; 3]> = positions.iter().map(|p| cell.wrap(*p)).collect();
        let sg = |own: usize, pt: [f64; 3]| super::periodic::share_gradient(cell, &wrapped, own, pt);
        super::super::gradient::nonlocal_gradient_on(&self.images.basis, &self.batches, &self.grid, positions.len(), &fowner, d, &dens, &f, &sg)
    }
}
