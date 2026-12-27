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
//!
//! With `NonlocalSpec::far` only pairs a few bohr apart are summed so, and the rest
//! of the kernel through the reciprocal lattice ([`super::vdw_far`]). The sums that
//! take the kink off always are.

use super::super::grid::Grid;
use super::super::vdw::{by_place, q0_and_slopes, row_engine, take_kink_off, whole_blocks, wrapped, Columns, KernelTable, RowPoint, Nonlocal, NonlocalForces, ASYMPTOTE_C};
use super::vdw_far::{far_rows, FarSpec};
use super::super::scf::parallel_interleaved;
use super::periodic::Cell;
use super::follow::{Followed, Whole};

/// What prints the seconds since it was last asked, where `PHYS_PROFILE` is set.
fn laps() -> impl FnMut(&str) {
    let on = std::env::var_os("PHYS_PROFILE").is_some();
    let mut clock = std::time::Instant::now();
    move |name| {
        if on {
            eprintln!("  non-local, {name}: {:.2} s", clock.elapsed().as_secs_f64());
        }
        clock = std::time::Instant::now();
    }
}

/// One kept point: its index on the grid, position, weight times density,
/// density, and `q0` with its slopes.
#[derive(Clone, Copy)]
struct Point {
    at: usize,
    r: [f64; 3],
    wn: f64,
    n: f64,
    q: f64,
    dq_dn: f64,
    dq_dg2: f64,
}

/// `T(q) = sum_j w_j n_j / (q^2 q_j^2 (q^2 + q_j^2))`, what every point's tail is, by a
/// cubic through values and slopes at steps of `ln q`: the sum itself is of every
/// point with every other.
struct Tail {
    from: f64,
    step: f64,
    nodes: Vec<(f64, f64)>,
}

impl Tail {
    fn new(points: &[Point]) -> Tail {
        const N: usize = 1024;
        let (lo, hi) = points.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| (lo.min(p.q.ln()), hi.max(p.q.ln())));
        let step = ((hi - lo) / N as f64).max(1e-12);
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            idx.map(|i| {
                // S(x) = q^2 T, x = ln q.
                let q2 = (2.0 * (lo + i as f64 * step)).exp();
                let (mut s, mut d) = (0.0, 0.0);
                for p in points {
                    let p2 = p.q * p.q;
                    let over = 1.0 / (q2 + p2);
                    let f = p.wn / p2 * over;
                    s += f;
                    d -= 2.0 * q2 * f * over;
                }
                (i, (s, d))
            }).collect::<Vec<_>>()
        };
        let mut nodes = vec![(0.0, 0.0); N + 1];
        for (i, x) in parallel_interleaved(N + 1, &job).into_iter().flatten() {
            nodes[i] = x;
        }
        Tail { from: lo, step, nodes }
    }

    /// `T` and its slope.
    fn at(&self, q: f64) -> (f64, f64) {
        let x = (q.ln() - self.from) / self.step;
        let i = (x.max(0.0) as usize).min(self.nodes.len().saturating_sub(2));
        let (t, h) = (x - i as f64, self.step);
        let ((a, da), (b, db)) = (self.nodes[i], self.nodes[i + 1]);
        let c = [a, h * da, 3.0 * (b - a) - h * (2.0 * da + db), 2.0 * (a - b) + h * (da + db)];
        let (s, d) = (((c[3] * t + c[2]) * t + c[1]) * t + c[0], ((3.0 * c[3] * t + 2.0 * c[2]) * t + c[1]) / h);
        (s / (q * q), (d - 2.0 * s) / (q * q * q))
    }
}

/// [`super::super::vdw::nonlocal_for_forces`] in the box: the energy, its
/// derivatives with respect to each point's density and gradient, and what
/// the forces read (`dE/dw` and `dE/dr` at fixed density, each point's images
/// moving with it). With `far` only the near part is summed pair by pair and the rest
/// through the waves (`linear::vdw_far`), to `far`'s own cutoff. `grid` is the box's (`periodic::grid`), `density` the
/// density and gradient at its points.
#[allow(clippy::too_many_arguments)]
pub fn nonlocal_in_box(cell: &Cell, grid: &Grid, density: &[(f64, [f64; 3])], z_ab: f64, floor: f64, table: &KernelTable, cutoff: f64, far: Option<&FarSpec>, with_c: bool) -> NonlocalForces {
    let mut lap = laps();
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
            Some(Point { at, r: wrapped(*r, cell.lengths), wn, n: *n, q, dq_dn, dq_dg2 })
        })
        .collect();
    // The kept points in the cell, neighbours next to one another, and every image that
    // can be within the cutoff of one of them.
    let order = by_place(&points.iter().map(|p| p.r).collect::<Vec<_>>());
    let points: Vec<Point> = order.iter().map(|&i| points[i]).collect();
    let far = far.filter(|f| f.to < cutoff && !points.is_empty());
    let fade = far.map(|f| f.fade());
    let cutoff = far.map_or(cutoff, |f| f.cutoff);
    let mut among = Columns::default();
    whole_blocks(&points.iter().map(|p| p.r).collect::<Vec<_>>(), cell.lengths, fade.as_ref().map_or(cutoff, |f| f.to), |r, i| match i {
        Some(i) => among.push(r, points[i].wn, points[i].q),
        None => among.push(r, 0.0, 1.0),
    });
    let volume: f64 = cell.lengths.iter().product();
    let spread = 4.0 * std::f64::consts::PI / (3.0 * volume * cutoff.powi(3));
    let rows_of: Vec<RowPoint> = points.iter().map(|p| RowPoint { r: p.r, wn: p.wn, q: p.q }).collect();
    lap(&format!("  {} rows and {} columns listed, q from {:.3}", points.len(), among.wn.len(), points.iter().map(|p| p.q).fold(f64::INFINITY, f64::min)));
    let near = match (far, &fade) {
        (Some(spec), Some(fade)) => {
            let mut near = row_engine().near_rows(&rows_of, &among, fade, table, with_c);
            lap("  the double sum, near");
            for (row, more) in near.iter_mut().zip(far_rows(&rows_of, cell.lengths, fade, table, spec, with_c)) {
                row.a += more.a;
                row.b += more.b;
                row.c.iter_mut().zip(more.c).for_each(|(x, y)| *x += y);
            }
            near
        }
        _ => row_engine().rows_among(&rows_of, &among, cutoff, table, with_c),
    };
    lap(if far.is_some() { "  the double sum, far" } else { "  the double sum" });
    // Beyond the cutoff: the asymptote over a uniform spread of images.
    let tail = Tail::new(&points);
    lap("  the tail");
    let m = grid.points.len();
    let (mut energy, mut v_n, mut v_g2, mut de_dw, mut de_dr) = (0.0, vec![0.0; m], vec![0.0; m], vec![0.0; m], vec![[0.0; 3]; m]);
    let rows: Vec<(f64, f64, [f64; 3])> = points.iter().zip(&near).map(|(p, row)| {
        let (f, slope) = tail.at(p.q);
        (row.a - ASYMPTOTE_C * spread * f, row.b - ASYMPTOTE_C * spread * slope, row.c)
    }).collect();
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
    /// Where the images reach.
    extent: ([f64; 3], [f64; 3]),
}

impl BoxNonlocalGrid {
    /// `atoms` with their grid scales; unpruned, as the cluster's is.
    pub fn new(basis: &super::super::basis::Basis, cell: &Cell, atoms: &[([f64; 3], f64)], spec: &super::super::vdw::NonlocalSpec) -> BoxNonlocalGrid {
        let grid = super::periodic::grid(cell, atoms, spec.radial, spec.theta, false);
        let (lo, hi) = super::periodic::extent(&grid);
        let images = super::periodic::box_basis(basis, cell, lo, hi);
        let batches = super::periodic::box_batches(&images, &grid);
        BoxNonlocalGrid { grid, images, batches, extent: (lo, hi) }
    }

    /// The images this grid's batches name, of the functions of `cell`, which may turn
    /// along its sides (`Cell::turned`).
    pub(super) fn images_of(&self, basis: &super::super::basis::Basis, cell: &Cell) -> super::super::basis::Basis {
        super::periodic::box_basis(basis, cell, self.extent.0, self.extent.1).basis
    }

    /// The term as `spec` has it, of a density on this grid.
    pub fn nonlocal(&self, cell: &Cell, spec: &super::super::vdw::NonlocalSpec, dens: &[(f64, [f64; 3])], with_c: bool) -> NonlocalForces {
        let mut f = nonlocal_in_box(cell, &self.grid, dens, spec.z_ab, spec.floor, super::super::vdw::kernel_table(), CUTOFF, spec.far.as_ref(), with_c);
        if spec.smooth {
            let mut lap = laps();
            take_kink_off(&mut f, &self.grid, dens, spec.z_ab, spec.floor, Some((cell.lengths, CUTOFF)), Some(&FarSpec::default()), with_c);
            lap("  taking the kink off");
        }
        f
    }

    /// The non-local energy and its Kohn-Sham matrix (both spins) for the
    /// total density `d`.
    pub fn energy_and_matrix(&self, cell: &Cell, spec: &super::super::vdw::NonlocalSpec, d: &super::super::linalg::Matrix) -> (f64, super::super::linalg::Matrix) {
        self.energy_and_matrix_followed(cell, spec, d, None)
    }

    /// This grid's density and matrix followed by their changes, if an engine is installed
    /// that can. The energy is taken of the density, so that is made whole.
    pub(super) fn followed(&self, n: usize) -> Option<Followed> {
        Followed::new(&self.images.basis, &self.batches, n, true)
    }

    /// [`BoxNonlocalGrid::energy_and_matrix`] through `follow`, if there is one.
    pub(super) fn energy_and_matrix_followed(&self, cell: &Cell, spec: &super::super::vdw::NonlocalSpec, d: &super::super::linalg::Matrix, mut follow: Option<&mut Followed>) -> (f64, super::super::linalg::Matrix) {
        let mut lap = laps();
        let (basis, points) = (&self.images.basis, self.grid.points.len());
        let dens = match &mut follow {
            Some(f) => {
                let [n, x, y, z] = f.density(basis, &self.batches, points, d, super::super::linalg::DENSITY_CUTOFF, true);
                (0..points).map(|i| (n[i], [x[i], y[i], z[i]])).collect()
            }
            None => super::super::vdw::density_and_gradient_on(basis, &self.batches, d, points),
        };
        lap("the density");
        let f = self.nonlocal(cell, spec, &dens, false);
        lap("the sums");
        let v = match follow {
            Some(follow) => follow.matrix(basis, &self.batches, d.n, super::super::vdw::nonlocal_slopes(&self.batches, &dens, &f.nl), true),
            None => super::super::vdw::nonlocal_matrix_sized(basis, &self.batches, &dens, &f.nl, d.n),
        };
        lap("the matrix");
        (f.nl.energy, v)
    }

    /// The non-local energy's gradient, hartree per bohr per atom, at the
    /// total density `d`: `gradient::nonlocal_gradient_on` over the box's
    /// grid with Stratmann's partition over images. `owner[shell]` is the atom
    /// each shell sits on; `positions` the atoms (any image).
    pub fn gradient(&self, basis: &super::super::basis::Basis, cell: &Cell, positions: &[[f64; 3]], owner: &[usize], spec: &super::super::vdw::NonlocalSpec, d: &super::super::linalg::Matrix) -> Vec<[f64; 3]> {
        let mut lap = laps();
        let points = self.grid.points.len();
        let whole = Whole::default().density(&self.images.basis, &self.batches, points, d, super::super::linalg::DENSITY_CUTOFF, true);
        let dens = whole.map_or_else(|| super::super::vdw::density_and_gradient_on(&self.images.basis, &self.batches, d, points), |[n, x, y, z]| (0..points).map(|i| (n[i], [x[i], y[i], z[i]])).collect());
        lap("the density");
        let f = self.nonlocal(cell, spec, &dens, true);
        lap("the sums");
        let g = self.gradient_of(basis, cell, positions, owner, d, &dens, &f);
        lap("the rest of the forces");
        g
    }

    /// [`BoxNonlocalGrid::gradient`] of sums already made.
    #[allow(clippy::too_many_arguments)]
    pub fn gradient_of(&self, basis: &super::super::basis::Basis, cell: &Cell, positions: &[[f64; 3]], owner: &[usize], d: &super::super::linalg::Matrix, dens: &[(f64, [f64; 3])], f: &NonlocalForces) -> Vec<[f64; 3]> {
        self.gradient_of_ways(basis, cell, positions, owner, &[(&self.images.basis, d)], dens, f)
    }

    /// [`BoxNonlocalGrid::gradient_of`] of a density with functions turning in more `ways`
    /// than one, each its images and its matrix; `dens` is their sum's.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn gradient_of_ways(&self, basis: &super::super::basis::Basis, cell: &Cell, positions: &[[f64; 3]], owner: &[usize], ways: &[(&super::super::basis::Basis, &super::super::linalg::Matrix)], dens: &[(f64, [f64; 3])], f: &NonlocalForces) -> Vec<[f64; 3]> {
        let mut fowner = vec![0usize; basis.size];
        for (is, sh) in basis.shells.iter().enumerate() {
            for k in 0..sh.size() {
                fowner[basis.offsets[is] + k] = owner[is];
            }
        }
        let wrapped: Vec<[f64; 3]> = positions.iter().map(|p| cell.wrap(*p)).collect();
        let shares = super::shares::Partition::new(cell, &wrapped);
        super::super::gradient::nonlocal_gradient_of_ways(ways, &self.batches, &self.grid, positions.len(), &fowner, dens, f, &shares)
    }
}
