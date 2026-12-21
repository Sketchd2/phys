//! The electrostatics of a periodic box: the Coulomb matrix, the nuclear
//! attraction and the nuclear repulsion at the Gamma point, by multipole
//! compensation and an Ewald sum (stage 3 of `electrons::linear`, the route the
//! owner chose on 2026-12-10: `runs/e8f/hogg/periodic.md`, option 1).
//!
//! In a box the three terms are each conditionally convergent and only their
//! sum, the energy of a neutral cell, is defined. Each is computed here in one
//! convention, the Ewald one: the periodic potential of a charge is its Fourier
//! series with the `G = 0` term left out (a uniform background of the opposite
//! charge, which cancels in the neutral total, or "tin-foil" boundaries).
//!
//! The charge is split three ways:
//!
//! - **Each atom's share of the electrons, compensated.** As in the cluster's
//!   [`super::poisson::GridCoulomb`], the density on each atom's grid is split
//!   by the partition (here Stratmann's over every atom and image,
//!   [`super::periodic::share`]) and each `(l, m)` component solved radially.
//!   Before the solve, a Gaussian multipole `kappa r^l exp(-r^2 / 2 sigma^2)`
//!   with the component's moment (by the same quadrature) is subtracted, so the
//!   solved potential has no tail: it is zero wherever the share and the
//!   Gaussian are, and a point sums it over the few images within reach.
//! - **The compensating Gaussians and the nuclei as Gaussians**, all of width
//!   `sigma`, carry the cell's whole charge, neutral. Their periodic potential
//!   is a reciprocal-space sum, exact to a tail set by `exp(-G^2 sigma^2 / 2)`.
//! - **Each nucleus less its Gaussian**, `Z erfc(r / sqrt(2) sigma) / r`,
//!   short-ranged and analytic: its matrix is a Gaussian integral
//!   (`integrals::nuclear_screened_block`) summed over the images in reach.
//!
//! A real-space sum over images of a charge with no multipoles differs from
//! its `G != 0` Fourier series by a constant, `-(2 pi / 3 Omega) int r^2
//! rho`: the `G -> 0` limit of `4 pi rho(G) / G^2 / Omega`. Both short pieces
//! are real-space sums, so each potential carries that constant back
//! (`-2 pi sigma^2 Z / Omega` per nucleus, the familiar Ewald background term,
//! and the electron shares' own). Without it each term would be in a different
//! convention and the total would move with `sigma`; that it does not is
//! measured (`tests/periodic.rs`).

use super::super::basis::Basis;
use super::super::grid::{radial, sphere, Grid};
use super::super::integrals::{nuclear_screened_block, one_electron_pair_gradient, screened_reach};
use super::super::linalg::{product_nt, DensityFactor, Matrix};
use super::super::scf::{parallel_interleaved, Batches};
use super::periodic::{self, BoxBasis, Cell};
use super::poisson::{density_on, interval_integrals, potential_matrix_sized, radial_node, radial_solve, Harmonics, PoissonSpec};

/// The Poisson grid's settings (as the cluster's) and the width of the
/// compensating Gaussians, bohr. The width trades the short sum's reach (about
/// `8.6 sigma`) against the reciprocal sum's size (`G` up to about `8 /
/// sigma`); the answer does not depend on it beyond quadrature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoxSpec {
    pub poisson: PoissonSpec,
    pub width: f64,
    /// The width of the nuclei's Gaussians, bohr: the nucleus less its
    /// Gaussian, `Z erfc(r / sqrt(2) nuclear_width) / r`, is the analytic
    /// short-range part, and the Gaussians the reciprocal sum's. The plan's
    /// choice is `width` (the same as the compensating Gaussians'); narrower
    /// shortens the analytic part's reach at the cost of more reciprocal
    /// vectors for the nuclei (owner's request of 2026-12-19, to be measured).
    pub nuclear_width: f64,
    /// The hybrid short-range attraction (owner's request of 2026-12-19, to be
    /// measured): each function is split into the primitives of exponent at
    /// least this (its tight part) and below (its diffuse part), and the
    /// attraction between two diffuse parts, `<phi_d| -sum Z erfc(w r)/r
    /// |phi_d>`, is integrated on the matrix grid instead of analytically.
    /// A diffuse product is smooth where the screened potential is singular,
    /// which is what lets the grid take it; it is also what spreads it over
    /// thousands of nucleus images. 0 is analytic throughout, the plan's.
    pub grid_below: f64,
}

impl BoxSpec {
    /// The plan's split: the nuclei's Gaussians as wide as the compensating
    /// ones, and every short-range attraction analytic.
    pub fn new(poisson: PoissonSpec, width: f64) -> BoxSpec {
        BoxSpec { poisson, width, nuclear_width: width, grid_below: 0.0 }
    }
}

/// The diffuse parts of a basis, for the hybrid attraction: each shell keeps
/// only its primitives of exponent below `below`, with their coefficients as
/// they are (not renormalised: `phi = phi_tight + phi_diffuse` exactly), and a
/// shell with none keeps its place, empty, so that its functions keep their
/// numbers.
pub fn diffuse_parts(basis: &Basis, below: f64) -> Basis {
    let shells = basis
        .shells
        .iter()
        .map(|sh| {
            let (exponents, coefficients): (Vec<f64>, Vec<f64>) = sh.exponents.iter().zip(&sh.coefficients).filter(|(a, _)| **a < below).map(|(a, c)| (*a, *c)).unzip();
            super::super::basis::Shell { centre: sh.centre, l: sh.l, exponents, coefficients }
        })
        .collect();
    Basis::new(shells)
}

/// A Gaussian of the reciprocal sum is kept to where `x^l exp(-x^2/2) /
/// (2l+1)!!`, `x = G sigma`, falls below this for every `l` kept: the
/// transform of a Gaussian multipole of moment `Q` is `Q (G sigma)^l ... /
/// (2l+1)!!` in units of `sigma^-l`.
const RECIPROCAL_TAIL: f64 = 1e-17;

/// The compensating Gaussian is kept on the radial grid while it is above
/// this fraction of its largest value there.
const GAUSSIAN_TAIL: f64 = 1e-18;

/// `erfc(x)` is below about `1e-17` from here.
const ERFC_REACH: f64 = 5.9;

/// One atom's short potential: `U_lm` at the radial nodes (as the cluster's),
/// and the radius beyond which it is zero.
///
/// `u` is node-major, `u[j * nlm + lm]`: each evaluation reads four
/// neighbouring nodes for every `lm`. Stored `lm`-major, as 169 separate
/// vectors at `lmax` 12, those reads landed on 676 scattered cache lines per
/// point; node-major they are four contiguous rows. The arithmetic and its
/// order are unchanged, so the values are the same to the bit.
struct Short {
    centre: [f64; 3],
    scale: f64,
    n: usize,
    nlm: usize,
    u: Vec<f64>,
    reach: f64,
}

impl Short {
    /// From `u_lm` at the nodes, one vector per `lm`, each `n + 2` long.
    fn new(centre: [f64; 3], scale: f64, n: usize, by_lm: Vec<Vec<f64>>, reach: f64) -> Short {
        let nlm = by_lm.len();
        let rows = by_lm.first().map_or(0, |v| v.len());
        let mut u = vec![0.0; rows * nlm];
        for (lm, col) in by_lm.iter().enumerate() {
            assert_eq!(col.len(), rows, "every lm on the same nodes");
            for (j, &x) in col.iter().enumerate() {
                u[j * nlm + lm] = x;
            }
        }
        Short { centre, scale, n, nlm, u, reach }
    }

    /// The potential's gradient at `v` from the centre (`r = |v|`), given the
    /// harmonics `y` at its direction and their gradients `gy`
    /// ([`Harmonics::at_with_gradient`]): the interpolant's slope in `r` along
    /// the direction, plus each radial value times its harmonic's gradient.
    /// `None` where `t = acos(x)` is singular in `r` (a point within about
    /// 1e-6 of the centre, or so far that `x` is 1), for the caller to
    /// difference instead.
    fn gradient(&self, r: f64, v: [f64; 3], y: &[f64], gy: &[[f64; 3]]) -> Option<[f64; 3]> {
        let x = (r - self.scale) / (r + self.scale);
        if 1.0 - x * x < 1e-12 {
            return None;
        }
        let t = x.acos();
        let h = std::f64::consts::PI / (self.n + 1) as f64;
        let s = t / h;
        let j0 = (s.floor() as isize - 1).clamp(0, self.n as isize + 2 - 4) as usize;
        let w: [f64; 4] = std::array::from_fn(|a| (0..4).filter(|&b| b != a).map(|b| (s - (j0 + b) as f64) / (a as f64 - b as f64)).product());
        // d w_a / ds: the product rule over the factors.
        let dw: [f64; 4] = std::array::from_fn(|a| {
            (0..4)
                .filter(|&c| c != a)
                .map(|c| (0..4).filter(|&b| b != a && b != c).map(|b| (s - (j0 + b) as f64) / (a as f64 - b as f64)).product::<f64>() / (a as f64 - c as f64))
                .sum()
        });
        // ds/dr = (1/h) dt/dx dx/dr, dt/dx = -1/sqrt(1 - x^2), dx/dr = 2 scale / (r + scale)^2.
        let dsdr = -1.0 / h / (1.0 - x * x).sqrt() * 2.0 * self.scale / ((r + self.scale) * (r + self.scale));
        let n = [v[0] / r, v[1] / r, v[2] / r];
        let mut g = [0.0; 3];
        let nlm = self.nlm;
        let (u0, u1, u2, u3) = self.rows(j0);
        for lm in 0..nlm {
            let u = [u0[lm], u1[lm], u2[lm], u3[lm]];
            let val = w[0] * u[0] + w[1] * u[1] + w[2] * u[2] + w[3] * u[3];
            let slope = (dw[0] * u[0] + dw[1] * u[1] + dw[2] * u[2] + dw[3] * u[3]) * dsdr;
            for e in 0..3 {
                g[e] += slope * y[lm] * n[e] + val * gy[lm][e];
            }
        }
        Some(g)
    }

    /// The potential at distance `r` in direction harmonics `y`.
    fn at(&self, r: f64, y: &[f64]) -> f64 {
        let x = (r - self.scale) / (r + self.scale);
        let t = x.clamp(-1.0, 1.0).acos();
        let h = std::f64::consts::PI / (self.n + 1) as f64;
        let s = t / h;
        let j0 = (s.floor() as isize - 1).clamp(0, self.n as isize + 2 - 4) as usize;
        let w: [f64; 4] = std::array::from_fn(|a| (0..4).filter(|&b| b != a).map(|b| (s - (j0 + b) as f64) / (a as f64 - b as f64)).product());
        let mut v = 0.0;
        let (u0, u1, u2, u3) = self.rows(j0);
        for lm in 0..self.nlm {
            v += (w[0] * u0[lm] + w[1] * u1[lm] + w[2] * u2[lm] + w[3] * u3[lm]) * y[lm];
        }
        v
    }

    /// Nodes `j0` to `j0 + 3`, each over every `lm`.
    fn rows(&self, j0: usize) -> (&[f64], &[f64], &[f64], &[f64]) {
        let nlm = self.nlm;
        let r = |j: usize| &self.u[j * nlm..(j + 1) * nlm];
        (r(j0), r(j0 + 1), r(j0 + 2), r(j0 + 3))
    }
}

/// A reciprocal vector of the half space (`G` and `-G` counted once), by its
/// integer indices, with `|G|`.
struct Wave {
    index: [i64; 3],
    g: [f64; 3],
    norm: f64,
}

/// The box's electrostatics for one cell, basis and set of nuclei.
pub struct BoxCoulomb {
    cell: Cell,
    spec: BoxSpec,
    /// The atoms brought into the cell, their grid scales and charges.
    atoms: Vec<[f64; 3]>,
    sizes: Vec<f64>,
    charges: Vec<f64>,
    /// The cell's functions and their images that reach either grid.
    images: BoxBasis,
    /// The cell's overlap, for the constants.
    overlap: Matrix,
    pgrid: Grid,
    pbatches: Batches,
    /// `(atom, shell, angular weight, direction, share)` per Poisson point,
    /// atom by atom (`starts`).
    layout: Vec<(usize, usize, f64, usize, f64)>,
    starts: Vec<usize>,
    harmonics: Vec<Vec<f64>>,
    egrid: Grid,
    ebatches: Batches,
    waves: Vec<Wave>,
    /// `max |index|` along each edge, for the phase tables.
    span: [i64; 3],
    /// The nuclei's own reciprocal vectors (`l = 0`, `nuclear_width`).
    nuclear_waves: Vec<Wave>,
    nuclear_span: [i64; 3],
    /// The nuclei's Gaussians' potential (reciprocal sum) at the matrix grid.
    nuclear_smooth: Vec<f64>,
    /// For the hybrid attraction: the diffuse parts' images and their folded
    /// batches on the matrix grid, and the screened potential of every nucleus
    /// image at the matrix grid's points.
    diffuse: Option<(BoxBasis, Batches, Vec<f64>)>,
}

fn double_factorial(n: usize) -> f64 {
    let mut out = 1.0;
    let mut k = n as i64;
    while k > 1 {
        out *= k as f64;
        k -= 2;
    }
    out
}

impl BoxCoulomb {
    /// `atoms` with their grid scales (`Problem::sizes`) and `charges`, the
    /// cell's basis, and the grid the matrices are integrated on (a
    /// [`periodic::grid`]).
    pub fn new(basis: &Basis, cell: Cell, atoms: &[([f64; 3], f64)], charges: &[f64], egrid: Grid, spec: BoxSpec) -> BoxCoulomb {
        let positions: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(a.0)).collect();
        let ps = spec.poisson;
        let (sph, sw) = sphere(ps.theta);
        // The Poisson grid: each atom's shells times its sphere, by share.
        let mut jobs = Vec::new();
        for (ia, (_, size)) in atoms.iter().enumerate() {
            let (rr, rw) = radial(ps.radial, *size);
            for (i, (r, wr)) in rr.iter().zip(&rw).enumerate() {
                jobs.push((ia, i, *r, *wr));
            }
        }
        let parts = parallel_interleaved(jobs.len(), &|idx: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            for j in idx {
                let (ia, i, r, wr) = jobs[j];
                let c = positions[ia];
                for (id, (d, wa)) in sph.iter().zip(&sw).enumerate() {
                    let p = [c[0] + r * d[0], c[1] + r * d[1], c[2] + r * d[2]];
                    let share = periodic::share(&cell, &positions, c, p);
                    if share < 1e-14 {
                        continue;
                    }
                    out.push((j, p, wr, *wa, ia, i, id, share));
                }
            }
            out
        });
        let mut all: Vec<_> = parts.into_iter().flatten().collect();
        all.sort_by_key(|x| (x.0, x.6));
        let mut pgrid = Grid::default();
        let mut layout = Vec::new();
        let mut starts = vec![0; atoms.len() + 1];
        for (_, p, wr, wa, ia, i, id, share) in all {
            pgrid.points.push(p);
            pgrid.weights.push(wr * wa * share);
            pgrid.raw.push(wr * wa);
            pgrid.owner.push(ia);
            layout.push((ia, i, wa, id, share));
            starts[ia + 1] = layout.len();
        }
        for a in 1..starts.len() {
            starts[a] = starts[a].max(starts[a - 1]);
        }
        let harmonics = sph.iter().map(|d| super::poisson::real_harmonics(ps.lmax, *d)).collect();
        let (mut lo, mut hi) = periodic::extent(&pgrid);
        let (elo, ehi) = periodic::extent(&egrid);
        for k in 0..3 {
            lo[k] = lo[k].min(elo[k]);
            hi[k] = hi[k].max(ehi[k]);
        }
        let images = periodic::box_basis(basis, &cell, lo, hi);
        let pbatches = periodic::box_batches(&images, &pgrid);
        let ebatches = periodic::box_batches(&images, &egrid);
        let overlap = periodic::overlap_kinetic(basis, &cell).0;
        let sigma = spec.width;
        let (waves, span) = reciprocal_vectors(&cell, sigma, ps.lmax);
        let sigma_n = spec.nuclear_width;
        let (nuclear_waves, nuclear_span) = reciprocal_vectors(&cell, sigma_n, 0);
        let mut out = BoxCoulomb {
            cell,
            spec,
            atoms: positions,
            sizes: atoms.iter().map(|a| a.1).collect(),
            charges: charges.to_vec(),
            images,
            overlap,
            pgrid,
            pbatches,
            layout,
            starts,
            harmonics,
            egrid,
            ebatches,
            waves,
            span,
            nuclear_waves,
            nuclear_span,
            nuclear_smooth: Vec::new(),
            diffuse: None,
        };
        let nuclear: Vec<[f64; 2]> = out.nuclear_waves.iter().map(|w| {
            let damp = (-0.5 * w.norm * w.norm * sigma_n * sigma_n).exp();
            let mut c = [0.0; 2];
            for (z, r) in out.charges.iter().zip(&out.atoms) {
                let phase = -(w.g[0] * r[0] + w.g[1] * r[1] + w.g[2] * r[2]);
                c[0] += z * damp * phase.cos();
                c[1] += z * damp * phase.sin();
            }
            c
        }).collect();
        out.nuclear_smooth = out.reciprocal_potential(&out.nuclear_waves, out.nuclear_span, &nuclear);
        if spec.grid_below > 0.0 {
            let dbasis = diffuse_parts(basis, spec.grid_below);
            let (lo, hi) = periodic::extent(&out.egrid);
            let dimages = periodic::box_basis(&dbasis, &cell, lo, hi);
            let dbatches = periodic::box_batches(&dimages, &out.egrid);
            let omega = 1.0 / (2.0f64.sqrt() * sigma_n);
            let u = screened_potential_at(&out.egrid.points, &cell, &out.atoms, &out.charges, omega);
            out.diffuse = Some((dimages, dbatches, u));
        }
        out
    }

    pub fn volume(&self) -> f64 {
        self.cell.lengths.iter().product()
    }

    /// The number of points of the Poisson grid and of the matrix grid, and
    /// the number of reciprocal vectors (half space).
    pub fn points(&self) -> (usize, usize, usize) {
        (self.pgrid.points.len(), self.egrid.points.len(), self.waves.len())
    }

    /// `(8 pi / Omega) sum_G Re[c(G) e^{iG.p}] / G^2` at every matrix grid
    /// point, for transform `c` over the half space: the `G != 0` potential of
    /// a real charge whose transform is `c`.
    fn reciprocal_potential(&self, waves: &[Wave], span: [i64; 3], c: &[[f64; 2]]) -> Vec<f64> {
        let scale = 8.0 * std::f64::consts::PI / self.volume();
        let coef: Vec<[f64; 2]> = waves.iter().zip(c).map(|(w, c)| {
            let f = scale / (w.norm * w.norm);
            [c[0] * f, c[1] * f]
        }).collect();
        let lengths = self.cell.lengths;
        let pts = &self.egrid.points;
        let parts = parallel_interleaved(pts.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            let mut tables: [Vec<[f64; 2]>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            for p in it {
                let pt = pts[p];
                for k in 0..3 {
                    let n = span[k];
                    let a = 2.0 * std::f64::consts::PI * pt[k] / lengths[k];
                    tables[k] = (-n..=n).map(|m| [(m as f64 * a).cos(), (m as f64 * a).sin()]).collect();
                }
                let mut v = 0.0;
                for (w, c) in waves.iter().zip(&coef) {
                    let x = tables[0][(w.index[0] + span[0]) as usize];
                    let y = tables[1][(w.index[1] + span[1]) as usize];
                    let z = tables[2][(w.index[2] + span[2]) as usize];
                    let xy = [x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]];
                    let e = [xy[0] * z[0] - xy[1] * z[1], xy[0] * z[1] + xy[1] * z[0]];
                    v += c[0] * e[0] - c[1] * e[1];
                }
                out.push((p, v));
            }
            out
        });
        let mut v = vec![0.0; pts.len()];
        for part in parts {
            for (p, x) in part {
                v[p] = x;
            }
        }
        v
    }

    /// The compensating Gaussian multipole of degree `l` on atom `a`'s radial
    /// nodes, `r^l exp(-r^2 / 2 sigma^2)` (zero below [`GAUSSIAN_TAIL`] of its
    /// largest), and its moment by the radial solve's own quadrature (the
    /// solve's tail).
    fn gaussian(&self, a: usize, l: usize) -> (Vec<f64>, f64) {
        let n = self.spec.poisson.radial;
        let sigma = self.spec.width;
        let scale = self.sizes[a];
        let raw: Vec<f64> = (0..n)
            .map(|s| {
                let r = radial_node(scale, n, s + 1);
                r.powi(l as i32) * (-0.5 * r * r / (sigma * sigma)).exp()
            })
            .collect();
        let top = raw.iter().cloned().fold(0.0, f64::max);
        let g: Vec<f64> = raw.iter().map(|&x| if x < GAUSSIAN_TAIL * top { 0.0 } else { x }).collect();
        let (_, tg) = radial_solve(l, scale, &g);
        (g, tg)
    }

    /// `A_l(G) (-i)^l` for `l <= lmax`, as `(re, im)`: the radial part of the
    /// transform of a unit Gaussian multipole, `4 pi sqrt(pi/2) sigma^(2l+3)
    /// G^l exp(-G^2 sigma^2 / 2)` (see [`BoxCoulomb::compensation_transform`]).
    fn transform_radial(&self, norm: f64) -> Vec<[f64; 2]> {
        let lmax = self.spec.poisson.lmax;
        let sigma = self.spec.width;
        let pi = std::f64::consts::PI;
        let damp = (-0.5 * norm * norm * sigma * sigma).exp();
        (0..=lmax)
            .map(|l| {
                let r = 4.0 * pi * (0.5 * pi).sqrt() * sigma.powi(2 * l as i32 + 3) * norm.powi(l as i32) * damp;
                match l % 4 {
                    0 => [r, 0.0],
                    1 => [0.0, -r],
                    2 => [-r, 0.0],
                    _ => [0.0, r],
                }
            })
            .collect()
    }

    /// Each atom's compensated short potential, the compensating Gaussians'
    /// coefficients `kappa[atom][lm]`, and the short charges' second moment
    /// summed over the atoms.
    fn solve(&self, d: &Matrix) -> (Vec<Short>, Vec<Vec<f64>>, f64) {
        let ps = self.spec.poisson;
        let nlm = (ps.lmax + 1) * (ps.lmax + 1);
        let n = ps.radial;
        let (rho, _) = density_on(&self.images.basis, &self.pbatches, d, self.pgrid.points.len(), 0.0, self.spec.poisson.density_cutoff);
        let na = self.atoms.len();
        let solved = parallel_interleaved(na, &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            for a in it {
                let mut proj = vec![vec![0.0; n]; nlm];
                for k in self.starts[a]..self.starts[a + 1] {
                    let (_, shell, wa, dir, share) = self.layout[k];
                    let v = wa * share * rho[k];
                    if v == 0.0 {
                        continue;
                    }
                    for (lm, yq) in self.harmonics[dir].iter().enumerate() {
                        proj[lm][shell] += v * yq;
                    }
                }
                let scale = self.sizes[a];
                let mut u = vec![Vec::new(); nlm];
                let mut kappa = vec![0.0; nlm];
                let mut outermost = n;
                let mut second = 0.0;
                for l in 0..=ps.lmax {
                    let (g, tg) = self.gaussian(a, l);
                    for m in 0..2 * l + 1 {
                        let lm = l * l + m;
                        let (_, tf) = radial_solve(l, scale, &proj[lm]);
                        let k = tf / tg;
                        let f: Vec<f64> = proj[lm].iter().zip(&g).map(|(x, y)| x - k * y).collect();
                        if let Some(s) = f.iter().position(|&x| x != 0.0) {
                            outermost = outermost.min(s);
                        }
                        if lm == 0 {
                            second = second_moment(scale, &f);
                        }
                        u[lm] = radial_solve(l, scale, &f).0;
                        kappa[lm] = k;
                    }
                }
                // Zero beyond the outermost node holding any charge; one node
                // further for the interpolation's stencil.
                let reach = if outermost >= n { 0.0 } else { radial_node(scale, n, outermost.max(1)) };
                out.push((a, Short::new(self.atoms[a], scale, n, u, reach), kappa, second));
            }
            out
        });
        let mut shorts: Vec<Option<Short>> = (0..na).map(|_| None).collect();
        let mut kappas = vec![Vec::new(); na];
        let mut seconds = vec![0.0; na];
        for part in solved {
            for (a, s, k, m) in part {
                shorts[a] = Some(s);
                kappas[a] = k;
                seconds[a] = m;
            }
        }
        (shorts.into_iter().map(|s| s.expect("every atom solved")).collect(), kappas, seconds.iter().sum())
    }

    /// The transform over the half space of the compensating Gaussians:
    /// `sum_A e^{-iG.R_A} sum_lm kappa_lm 4 pi sqrt(pi/2) sigma^(2l+3) (-i)^l
    /// G^l Y_lm(G^) exp(-G^2 sigma^2 / 2)`, from `int r^(l+2) r^l
    /// exp(-r^2/2s^2) j_l(Gr) dr = sqrt(pi/2) s^(2l+3) G^l exp(-G^2 s^2/2)`.
    fn compensation_transform(&self, kappa: &[Vec<f64>]) -> Vec<[f64; 2]> {
        let lmax = self.spec.poisson.lmax;
        let nlm = (lmax + 1) * (lmax + 1);
        let sigma = self.spec.width;
        let pi = std::f64::consts::PI;
        let parts = parallel_interleaved(self.waves.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            let mut h = Harmonics::new(lmax);
            let mut y = vec![0.0; nlm];
            for wi in it {
                let w = &self.waves[wi];
                h.at([w.g[0] / w.norm, w.g[1] / w.norm, w.g[2] / w.norm], &mut y);
                let damp = (-0.5 * w.norm * w.norm * sigma * sigma).exp();
                // radial[l] times (-i)^l, as (re, im).
                let radial: Vec<[f64; 2]> = (0..=lmax).map(|l| {
                    let r = 4.0 * pi * (0.5 * pi).sqrt() * sigma.powi(2 * l as i32 + 3) * w.norm.powi(l as i32) * damp;
                    match l % 4 {
                        0 => [r, 0.0],
                        1 => [0.0, -r],
                        2 => [-r, 0.0],
                        _ => [0.0, r],
                    }
                }).collect();
                let mut c = [0.0; 2];
                for (a, ka) in kappa.iter().enumerate() {
                    let mut s = [0.0; 2];
                    for l in 0..=lmax {
                        let mut t = 0.0;
                        for lm in l * l..(l + 1) * (l + 1) {
                            t += ka[lm] * y[lm];
                        }
                        s[0] += radial[l][0] * t;
                        s[1] += radial[l][1] * t;
                    }
                    let r = self.atoms[a];
                    let phase = -(w.g[0] * r[0] + w.g[1] * r[1] + w.g[2] * r[2]);
                    let (sn, cs) = phase.sin_cos();
                    c[0] += s[0] * cs - s[1] * sn;
                    c[1] += s[0] * sn + s[1] * cs;
                }
                out.push((wi, c));
            }
            out
        });
        let mut c = vec![[0.0; 2]; self.waves.len()];
        for part in parts {
            for (wi, x) in part {
                c[wi] = x;
            }
        }
        c
    }

    /// The short potentials summed over every atom and image in reach, at each
    /// matrix grid point.
    fn short_potential(&self, shorts: &[Short]) -> Vec<f64> {
        let lmax = self.spec.poisson.lmax;
        let nlm = (lmax + 1) * (lmax + 1);
        let pts = &self.egrid.points;
        let cell = self.cell;
        let parts = parallel_interleaved(pts.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            let mut h = Harmonics::new(lmax);
            let mut y = vec![0.0; nlm];
            for k in it {
                let p = pts[k];
                let mut v = 0.0;
                for s in shorts {
                    if s.reach == 0.0 {
                        continue;
                    }
                    let lo: [i64; 3] = std::array::from_fn(|e| ((p[e] - s.reach - s.centre[e]) / cell.lengths[e]).floor() as i64);
                    let hi: [i64; 3] = std::array::from_fn(|e| ((p[e] + s.reach - s.centre[e]) / cell.lengths[e]).ceil() as i64);
                    for i in lo[0]..=hi[0] {
                        for j in lo[1]..=hi[1] {
                            for kk in lo[2]..=hi[2] {
                                let c = [s.centre[0] + i as f64 * cell.lengths[0], s.centre[1] + j as f64 * cell.lengths[1], s.centre[2] + kk as f64 * cell.lengths[2]];
                                let dv = [p[0] - c[0], p[1] - c[1], p[2] - c[2]];
                                let r = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt();
                                if r > s.reach {
                                    continue;
                                }
                                let dir = if r > 0.0 { [dv[0] / r, dv[1] / r, dv[2] / r] } else { [0.0, 0.0, 1.0] };
                                h.at(dir, &mut y);
                                v += s.at(r, &y);
                            }
                        }
                    }
                }
                out.push((k, v));
            }
            out
        });
        let mut v = vec![0.0; pts.len()];
        for part in parts {
            for (k, x) in part {
                v[k] = x;
            }
        }
        v
    }

    /// The Coulomb matrix and energy `1/2 tr(D J)` of the total density `d`
    /// (cell functions), in the box.
    pub fn build(&self, d: &Matrix) -> (Matrix, f64) {
        let (shorts, kappa, second) = self.solve(d);
        let mut v = self.short_potential(&shorts);
        let smooth = self.reciprocal_potential(&self.waves, self.span, &self.compensation_transform(&kappa));
        // The short charges' real-space sum back into the G != 0 convention.
        let constant = 2.0 * std::f64::consts::PI / (3.0 * self.volume()) * second;
        for (x, y) in v.iter_mut().zip(&smooth) {
            *x += y;
        }
        let mut j = potential_matrix_sized(&self.images.basis, &self.ebatches, &v, d.n);
        for (x, s) in j.a.iter_mut().zip(&self.overlap.a) {
            *x += constant * s;
        }
        let e = 0.5 * j.dot(d);
        (j, e)
    }

    /// The nuclear attraction in the box: the short part analytic over images
    /// (`basis` is the cell's), the nuclei's Gaussians on the matrix grid, and
    /// the short part's constant.
    pub fn nuclear(&self, basis: &Basis) -> Matrix {
        let sigma = self.spec.nuclear_width;
        let mut v = screened_attraction_in(basis, &self.cell, &self.atoms, &self.charges, 1.0 / (2.0f64.sqrt() * sigma), self.spec.grid_below);
        if let Some((dimages, dbatches, u)) = &self.diffuse {
            let g = potential_matrix_sized(&dimages.basis, dbatches, u, basis.size);
            for (x, y) in v.a.iter_mut().zip(&g.a) {
                *x += y;
            }
        }
        let smooth = potential_matrix_sized(&self.images.basis, &self.ebatches, &self.nuclear_smooth, basis.size);
        let total: f64 = self.charges.iter().sum();
        let constant = 2.0 * std::f64::consts::PI * sigma * sigma * total / self.volume();
        for k in 0..v.a.len() {
            v.a[k] += -smooth.a[k] + constant * self.overlap.a[k];
        }
        v
    }

    /// The nuclei's repulsion in the box, by Ewald at the same split.
    pub fn nuclear_repulsion(&self) -> f64 {
        ewald_repulsion(&self.cell, &self.atoms, &self.charges, self.spec.nuclear_width, &self.nuclear_waves).0
    }
}

impl BoxCoulomb {
    /// The nuclear repulsion's gradient, hartree per bohr, one vector per atom.
    pub fn nuclear_repulsion_gradient(&self) -> Vec<[f64; 3]> {
        ewald_repulsion(&self.cell, &self.atoms, &self.charges, self.spec.nuclear_width, &self.nuclear_waves).1
    }

    /// The one-electron terms' gradient in the box, with every function's
    /// images: `tr(D dT) - tr(W dS)` and the screened attraction's own terms
    /// (functions and nuclei moving), with the attraction's constant
    /// `2 pi sigma^2 Z / Omega` times the overlap. `owner[shell]` is the atom
    /// a shell sits on; `d` and `w` the density and energy-weighted density.
    /// The nuclei's Gaussians, which are integrated on the grid, are not here.
    pub fn one_electron_gradient(&self, basis: &Basis, owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
        let sigma = self.spec.nuclear_width;
        let total: f64 = self.charges.iter().sum();
        let constant = 2.0 * std::f64::consts::PI * sigma * sigma * total / self.volume();
        let mut weighted = w.clone();
        for (x, y) in weighted.a.iter_mut().zip(&d.a) {
            *x -= constant * y;
        }
        let omega = 1.0 / (2.0f64.sqrt() * sigma);
        let mut g = one_electron_gradient_in(basis, &self.cell, &self.atoms, &self.charges, omega, self.spec.grid_below, owner, d, &weighted);
        if let Some((dimages, dbatches, u)) = &self.diffuse {
            let gd = self.diffuse_attraction_gradient(basis, dimages, dbatches, u, owner, d, omega);
            for (a, b) in g.iter_mut().zip(&gd) {
                for k in 0..3 {
                    a[k] += b[k];
                }
            }
        }
        g
    }

    /// The hybrid attraction's grid part's gradient: `E = sum_p w_p u(y_p)
    /// rho_d(y_p)`, `rho_d` the density of the diffuse parts (folded), `u` the
    /// nuclei images' screened potential. Its functions move with their atoms,
    /// its points with theirs (the density and `u` read further on), the
    /// partition moves, and each nucleus moves its own term of `u`.
    #[allow(clippy::too_many_arguments)]
    fn diffuse_attraction_gradient(&self, basis: &Basis, dimages: &BoxBasis, dbatches: &Batches, u: &[f64], owner: &[usize], d: &Matrix, omega: f64) -> Vec<[f64; 3]> {
        let n = d.n;
        let na = self.atoms.len();
        let mut fowner = vec![0usize; n];
        for (is, sh) in basis.shells.iter().enumerate() {
            for k in 0..sh.size() {
                fowner[basis.offsets[is] + k] = owner[is];
            }
        }
        let cell = self.cell;
        let egrid = &self.egrid;
        let reach = ERFC_REACH / omega;
        let sqpi = std::f64::consts::PI.sqrt();
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; na];
            for bi in idx {
                let (pts, _, funcs, _) = &dbatches.batches[bi];
                let k = funcs.len();
                if k == 0 {
                    continue;
                }
                let mut sub = vec![0.0; k * k];
                for (i, &fi) in funcs.iter().enumerate() {
                    for (j, &fj) in funcs.iter().enumerate() {
                        sub[i * k + j] = d.a[fi * n + fj];
                    }
                }
                let mut phi = vec![0.0; k];
                let mut g3 = vec![0.0; 3 * k];
                let mut x = vec![0.0; k];
                for (p, y) in pts.iter().enumerate() {
                    let gi = dbatches.indices[bi][p];
                    let (w, raw, own) = (egrid.weights[gi], egrid.raw[gi], egrid.owner[gi]);
                    dbatches.values(&dimages.basis, bi, *y, &mut phi, Some(&mut g3));
                    for i in 0..k {
                        x[i] = (0..k).map(|j| sub[i * k + j] * phi[j]).sum();
                    }
                    let rho: f64 = (0..k).map(|i| phi[i] * x[i]).sum();
                    let grho: [f64; 3] = [0, 1, 2].map(|e| 2.0 * (0..k).map(|i| g3[3 * i + e] * x[i]).sum::<f64>());
                    let uu = u[gi];
                    for i in 0..k {
                        let atom = fowner[funcs[i]];
                        for e in 0..3 {
                            g[atom][e] -= 2.0 * w * uu * g3[3 * i + e] * x[i];
                        }
                    }
                    for e in 0..3 {
                        g[own][e] += w * uu * grho[e];
                    }
                    for (c, sg) in periodic::share_gradient(&cell, &self.atoms, own, *y) {
                        for e in 0..3 {
                            g[c][e] += raw * sg[e] * uu * rho;
                        }
                    }
                    if rho == 0.0 {
                        continue;
                    }
                    // u = -sum Z f(|y - C|), f = erfc(w r) / r: the point moves
                    // with its atom, each nucleus with its own.
                    for (c, (z, x0)) in self.charges.iter().zip(&self.atoms).enumerate() {
                        let dd = [y[0] - x0[0], y[1] - x0[1], y[2] - x0[2]];
                        for t in cell.images_within(dd, reach) {
                            let v = [dd[0] + t[0], dd[1] + t[1], dd[2] + t[2]];
                            let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                            if r == 0.0 {
                                continue;
                            }
                            let fp = -erfc(omega * r) / (r * r) - 2.0 * omega / sqpi * (-omega * omega * r * r).exp() / r;
                            for e in 0..3 {
                                let du = -z * fp * v[e] / r;
                                g[own][e] += w * rho * du;
                                g[c][e] -= w * rho * du;
                            }
                        }
                    }
                }
            }
            g
        };
        let mut g = vec![[0.0; 3]; na];
        for part in parallel_interleaved(dbatches.batches.len(), &job) {
            for (a, b) in g.iter_mut().zip(&part) {
                for e in 0..3 {
                    a[e] += b[e];
                }
            }
        }
        g
    }
}

impl BoxCoulomb {
    /// The gradient, hartree per bohr per atom, at a fixed density `d`, of the
    /// grid's two electrostatic terms: the Coulomb energy `1/2 tr(D J)`
    /// ([`BoxCoulomb::build`]) and the attraction to the nuclei's Gaussians
    /// (the grid part of [`BoxCoulomb::nuclear`]). `basis` is the cell's and
    /// `owner[shell]` the atom each shell sits on.
    ///
    /// [`GridCoulomb::gradient_exact`](super::poisson::GridCoulomb::gradient_exact)
    /// carried into the box. Both terms are sums over the matrix grid,
    /// `sum_e w_e rho_e (v_e / 2 - phi_e)`, `v` the electrons' potential and
    /// `phi` the nuclei's Gaussians'. Everything that moves with an atom moves:
    /// its functions and every image of them, its points on both grids, its
    /// expansion centre and its Gaussians, and every point's Stratmann share.
    /// `v` is linear in the Poisson grid's density, through the projection,
    /// the compensation `f' = f - (tail(f) / tail(g)) g`, the radial solve, the
    /// interpolation, the reciprocal sum of the compensating Gaussians and the
    /// second-moment constant; the weights `w_e rho_e / 2` are carried back
    /// through the transpose of that chain to an adjoint potential at each
    /// Poisson point. The constant's overlap, `K / 2 tr(D S)`, moves with the
    /// overlap's own derivative.
    pub fn gradient(&self, basis: &Basis, d: &Matrix, owner: &[usize]) -> Vec<[f64; 3]> {
        let n = d.n;
        let na = self.atoms.len();
        let ps = self.spec.poisson;
        let lmax = ps.lmax;
        let nlm = (lmax + 1) * (lmax + 1);
        let nr = ps.radial;
        let cell = self.cell;
        let pi = std::f64::consts::PI;
        let volume = self.volume();
        let ib = &self.images.basis;
        let mut fowner = vec![0usize; n];
        for (is, sh) in basis.shells.iter().enumerate() {
            for k in 0..sh.size() {
                fowner[basis.offsets[is] + k] = owner[is];
            }
        }
        let (shorts, kappa, second) = self.solve(d);
        let mut v = self.short_potential(&shorts);
        let smooth = self.reciprocal_potential(&self.waves, self.span, &self.compensation_transform(&kappa));
        for (x, y) in v.iter_mut().zip(&smooth) {
            *x += y;
        }
        // The nuclei's Gaussians' transform, as `new` made it, on their own
        // reciprocal vectors.
        let sigma_n = self.spec.nuclear_width;
        let nuclear: Vec<[f64; 2]> = self
            .nuclear_waves
            .iter()
            .map(|w| {
                let damp = (-0.5 * w.norm * w.norm * sigma_n * sigma_n).exp();
                let mut c = [0.0; 2];
                for (z, r) in self.charges.iter().zip(&self.atoms) {
                    let phase = -(w.g[0] * r[0] + w.g[1] * r[1] + w.g[2] * r[2]);
                    c[0] += z * damp * phase.cos();
                    c[1] += z * damp * phase.sin();
                }
                c
            })
            .collect();
        // The smooth potentials the matrix grid's weights a_e = w rho / 2 read:
        // the electrons' Gaussians once and the nuclei's twice over, negated,
        // each on its own reciprocal vectors.
        let comp = self.compensation_transform(&kappa);
        let scale = 8.0 * pi / volume;
        let total_coef: Vec<[f64; 2]> = self
            .waves
            .iter()
            .zip(&comp)
            .map(|(w, c)| {
                let f = scale / (w.norm * w.norm);
                [c[0] * f, c[1] * f]
            })
            .collect();
        let nuclear_coef: Vec<[f64; 2]> = self
            .nuclear_waves
            .iter()
            .zip(&nuclear)
            .map(|(w, nu)| {
                let f = scale / (w.norm * w.norm);
                [-2.0 * nu[0] * f, -2.0 * nu[1] * f]
            })
            .collect();
        let span = self.span;
        let nspan = self.nuclear_span;
        let nw = self.waves.len();
        let nnw = self.nuclear_waves.len();
        let positions = self.atoms.clone();
        // D's factor (`linalg::DensityFactor`), once for both grids' passes.
        let factor = DensityFactor::of(d, self.spec.poisson.density_cutoff);
        let batch_fields = |batches: &Batches, bi: usize| {
            let (pts, _, funcs, _) = &batches.batches[bi];
            let k = funcs.len();
            let np = pts.len();
            let mut phi = vec![0.0; np * k];
            let mut gr = [vec![0.0; np * k], vec![0.0; np * k], vec![0.0; np * k]];
            let mut g3 = vec![0.0; 3 * k];
            for (p, pt) in pts.iter().enumerate() {
                batches.values(ib, bi, *pt, &mut phi[p * k..(p + 1) * k], Some(&mut g3));
                for i in 0..k {
                    for e in 0..3 {
                        gr[e][p * k + i] = g3[3 * i + e];
                    }
                }
            }
            if let Some(f) = factor.as_ref().filter(|f| f.fits(k)) {
                let ls = f.rows(funcs);
                let x = f.x(&f.project(&phi, np, &ls), np, &ls);
                return (phi, gr, x);
            }
            let mut sub = vec![0.0; k * k];
            for (i, &fi) in funcs.iter().enumerate() {
                for (j, &fj) in funcs.iter().enumerate() {
                    sub[i * k + j] = d.a[fi * n + fj];
                }
            }
            let mut x = vec![0.0; np * k];
            product_nt(&phi, &sub, np, k, k, &mut x);
            (phi, gr, x)
        };
        let dstep = 1e-6;
        let egrid = &self.egrid;
        let eb = &self.ebatches;
        // The matrix grid: the explicit terms, the adjoint sources at the
        // short potentials' nodes, and the weights' structure factor.
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; na];
            // Node-major, `src[b][j * nlm + lm]`: each point adds into four
            // neighbouring nodes for every `lm`, so the four rows are
            // contiguous (lm-major, as the merge below keeps it, they were
            // 4 nlm scattered lines per point). Same additions in the same
            // order, so the same bits.
            let mut src = vec![vec![0.0; (nr + 2) * nlm]; na];
            let mut structure = vec![[0.0; 2]; nw];
            let mut nstructure = vec![[0.0; 2]; nnw];
            let mut hb = Harmonics::new(lmax);
            let mut yb = vec![0.0; nlm];
            let mut yg = vec![[0.0; 3]; nlm];
            let mut tables: [Vec<[f64; 2]>; 3] = [Vec::new(), Vec::new(), Vec::new()];
            for bi in idx {
                let (pts, _, funcs, _) = &eb.batches[bi];
                let k = funcs.len();
                if k == 0 {
                    continue;
                }
                let (phi, gr, x) = batch_fields(eb, bi);
                for (p, y) in pts.iter().enumerate() {
                    let gi = eb.indices[bi][p];
                    let (w, raw, own) = (egrid.weights[gi], egrid.raw[gi], egrid.owner[gi]);
                    let r = p * k..(p + 1) * k;
                    let rho: f64 = phi[r.clone()].iter().zip(&x[r.clone()]).map(|(a, b)| a * b).sum();
                    let grho: [f64; 3] = [0, 1, 2].map(|e| 2.0 * gr[e][r.clone()].iter().zip(&x[r.clone()]).map(|(a, b)| a * b).sum::<f64>());
                    let u = 0.5 * v[gi] - self.nuclear_smooth[gi];
                    let b_e = w * u;
                    let a_e = 0.5 * w * rho;
                    for i in 0..k {
                        let q = p * k + i;
                        let atom = fowner[funcs[i]];
                        for e in 0..3 {
                            g[atom][e] -= 2.0 * b_e * gr[e][q] * x[q];
                        }
                    }
                    for e in 0..3 {
                        g[own][e] += b_e * grho[e];
                    }
                    for (c, sg) in periodic::share_gradient(&cell, &positions, own, *y) {
                        for e in 0..3 {
                            g[c][e] += raw * sg[e] * u * rho;
                        }
                    }
                    if a_e == 0.0 {
                        continue;
                    }
                    // The short potentials, every image in reach.
                    for (b, sh) in shorts.iter().enumerate() {
                        if sh.reach == 0.0 {
                            continue;
                        }
                        let lo: [i64; 3] = std::array::from_fn(|e| ((y[e] - sh.reach - sh.centre[e]) / cell.lengths[e]).floor() as i64);
                        let hi: [i64; 3] = std::array::from_fn(|e| ((y[e] + sh.reach - sh.centre[e]) / cell.lengths[e]).ceil() as i64);
                        for i in lo[0]..=hi[0] {
                            for j in lo[1]..=hi[1] {
                                for kk in lo[2]..=hi[2] {
                                    let c = [sh.centre[0] + i as f64 * cell.lengths[0], sh.centre[1] + j as f64 * cell.lengths[1], sh.centre[2] + kk as f64 * cell.lengths[2]];
                                    let dv = [y[0] - c[0], y[1] - c[1], y[2] - c[2]];
                                    let rr = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt();
                                    if rr > sh.reach {
                                        continue;
                                    }
                                    // The expansion moving relative to the point
                                    // (none for the point's own atom's images,
                                    // which move with it).
                                    // Whether yb already holds the harmonics at this point.
                                    let mut have = false;
                                    if b != own {
                                        hb.at_with_gradient(dv, &mut yb, &mut yg);
                                        have = true;
                                        if let Some(gv) = sh.gradient(rr, dv, &yb, &yg) {
                                            for e in 0..3 {
                                                g[own][e] += a_e * gv[e];
                                                g[b][e] -= a_e * gv[e];
                                            }
                                        } else {
                                        let at = |yy: [f64; 3], hb: &mut Harmonics, yb: &mut [f64]| {
                                            let dv = [yy[0] - c[0], yy[1] - c[1], yy[2] - c[2]];
                                            let r = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt();
                                            if r > sh.reach {
                                                return 0.0;
                                            }
                                            let dir = if r > 0.0 { [dv[0] / r, dv[1] / r, dv[2] / r] } else { [0.0, 0.0, 1.0] };
                                            hb.at(dir, yb);
                                            sh.at(r, yb)
                                        };
                                        for e in 0..3 {
                                            let (mut yp, mut ym) = (*y, *y);
                                            yp[e] += dstep;
                                            ym[e] -= dstep;
                                            let gv = (at(yp, &mut hb, &mut yb) - at(ym, &mut hb, &mut yb)) / (2.0 * dstep);
                                            g[own][e] += a_e * gv;
                                            g[b][e] -= a_e * gv;
                                        }
                                        have = false;
                                        }
                                    }
                                    // Where this point reads atom b's nodes.
                                    if !have {
                                        let dir = if rr > 0.0 { [dv[0] / rr, dv[1] / rr, dv[2] / rr] } else { [0.0, 0.0, 1.0] };
                                        hb.at(dir, &mut yb);
                                    }
                                    let xx = (rr - sh.scale) / (rr + sh.scale);
                                    let t = xx.clamp(-1.0, 1.0).acos();
                                    let h = pi / (sh.n + 1) as f64;
                                    let sx = t / h;
                                    let j0 = (sx.floor() as isize - 1).clamp(0, sh.n as isize + 2 - 4) as usize;
                                    for a in 0..4 {
                                        let wc: f64 = (0..4).filter(|&bb| bb != a).map(|bb| (sx - (j0 + bb) as f64) / (a as f64 - bb as f64)).product();
                                        let row = &mut src[b][(j0 + a) * nlm..(j0 + a + 1) * nlm];
                                        for lm in 0..nlm {
                                            row[lm] += a_e * yb[lm] * wc;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    // The smooth potential: the point moving, and the weights'
                    // structure factor for the centres and the adjoint.
                    let mut grad = [0.0; 3];
                    for (ws, sp, coef, st) in [(&self.waves, span, &total_coef, &mut structure), (&self.nuclear_waves, nspan, &nuclear_coef, &mut nstructure)] {
                        for e in 0..3 {
                            let nn = sp[e].max(span[e]).max(nspan[e]);
                            let ang = 2.0 * pi * y[e] / cell.lengths[e];
                            tables[e] = (-nn..=nn).map(|m| [(m as f64 * ang).cos(), (m as f64 * ang).sin()]).collect();
                        }
                        let off: [i64; 3] = [0, 1, 2].map(|e| sp[e].max(span[e]).max(nspan[e]));
                        for (wi, wv) in ws.iter().enumerate() {
                            let tx = tables[0][(wv.index[0] + off[0]) as usize];
                            let ty = tables[1][(wv.index[1] + off[1]) as usize];
                            let tz = tables[2][(wv.index[2] + off[2]) as usize];
                            let xy = [tx[0] * ty[0] - tx[1] * ty[1], tx[0] * ty[1] + tx[1] * ty[0]];
                            let ph = [xy[0] * tz[0] - xy[1] * tz[1], xy[0] * tz[1] + xy[1] * tz[0]];
                            st[wi][0] += a_e * ph[0];
                            st[wi][1] += a_e * ph[1];
                            let c = coef[wi];
                            // d/dy Re[c e^{iGy}] = -G Im[c e^{iGy}].
                            let im = c[0] * ph[1] + c[1] * ph[0];
                            for e in 0..3 {
                                grad[e] -= wv.g[e] * im;
                            }
                        }
                    }
                    for e in 0..3 {
                        g[own][e] += a_e * grad[e];
                    }
                }
            }
            (g, src, structure, nstructure)
        };
        let mut g = vec![[0.0; 3]; na];
        let mut src = vec![vec![vec![0.0; nr + 2]; nlm]; na];
        let mut structure = vec![[0.0; 2]; nw];
        let mut nstructure = vec![[0.0; 2]; nnw];
        for (pg, psrc, pst, pnst) in parallel_interleaved(eb.batches.len(), &job) {
            for b in 0..na {
                for e in 0..3 {
                    g[b][e] += pg[b][e];
                }
                for lm in 0..nlm {
                    for j in 0..nr + 2 {
                        src[b][lm][j] += psrc[b][j * nlm + lm];
                    }
                }
            }
            for (x, y) in structure.iter_mut().zip(&pst) {
                x[0] += y[0];
                x[1] += y[1];
            }
            for (x, y) in nstructure.iter_mut().zip(&pnst) {
                x[0] += y[0];
                x[1] += y[1];
            }
        }
        // The nuclei's Gaussians' centres moving: their transform is
        // -2 Z_b exp(-G^2 s_n^2 / 2) e^{-iGR_b} against the weights' S(G).
        for (w, st) in self.nuclear_waves.iter().zip(&nstructure) {
            let damp = (-0.5 * w.norm * w.norm * sigma_n * sigma_n).exp();
            let f = scale / (w.norm * w.norm);
            for b in 0..na {
                let r = self.atoms[b];
                let phase = -(w.g[0] * r[0] + w.g[1] * r[1] + w.g[2] * r[2]);
                let (sn, cs) = phase.sin_cos();
                let ps_ = [cs * st[0] - sn * st[1], cs * st[1] + sn * st[0]];
                let tb = -2.0 * self.charges[b] * damp;
                for e in 0..3 {
                    g[b][e] += f * w.g[e] * tb * ps_[1];
                }
            }
        }
        // The Gaussians' centres moving, and the adjoint of each compensating
        // coefficient: E_s = sum_G (8 pi / Omega) Re[T(G) S(G)] / G^2.
        let parts = parallel_interleaved(nw, &|it: &mut dyn Iterator<Item = usize>| {
            let mut gr = vec![[0.0; 3]; na];
            let mut adj = vec![vec![0.0; nlm]; na];
            let mut h = Harmonics::new(lmax);
            let mut y = vec![0.0; nlm];
            for wi in it {
                let w = &self.waves[wi];
                h.at([w.g[0] / w.norm, w.g[1] / w.norm, w.g[2] / w.norm], &mut y);
                let radial = self.transform_radial(w.norm);
                let f = scale / (w.norm * w.norm);
                let st = structure[wi];
                for b in 0..na {
                    let r = self.atoms[b];
                    let phase = -(w.g[0] * r[0] + w.g[1] * r[1] + w.g[2] * r[2]);
                    let (sn, cs) = phase.sin_cos();
                    // phase times S.
                    let ps_ = [cs * st[0] - sn * st[1], cs * st[1] + sn * st[0]];
                    let mut tb = [0.0, 0.0];
                    for l in 0..=lmax {
                        for lm in l * l..(l + 1) * (l + 1) {
                            let a = [radial[l][0] * y[lm], radial[l][1] * y[lm]];
                            tb[0] += kappa[b][lm] * a[0];
                            tb[1] += kappa[b][lm] * a[1];
                            adj[b][lm] += f * (a[0] * ps_[0] - a[1] * ps_[1]);
                        }
                    }
                    // d/dR_b Re[T_b e^{-iGR_b} S] = G Im[T_b e^{-iGR_b} S].
                    let im = tb[0] * ps_[1] + tb[1] * ps_[0];
                    for e in 0..3 {
                        gr[b][e] += f * w.g[e] * im;
                    }
                }
            }
            (gr, adj)
        });
        let mut adj_kappa = vec![vec![0.0; nlm]; na];
        for (pg, pa) in parts {
            for b in 0..na {
                for e in 0..3 {
                    g[b][e] += pg[b][e];
                }
                for lm in 0..nlm {
                    adj_kappa[b][lm] += pa[b][lm];
                }
            }
        }
        // The constant: 1/2 K tr(D S), K = (2 pi / 3 Omega) sum M2.
        let count = d.dot(&self.overlap);
        let k_constant = 2.0 * pi / (3.0 * volume) * second;
        let moment_weight = 0.5 * count * 2.0 * pi / (3.0 * volume);
        // The chain's transpose, atom by atom, to an adjoint on f[shell][lm].
        let adj: Vec<Vec<Vec<f64>>> = (0..na)
            .map(|b| {
                let scale_b = self.sizes[b];
                let mut out = vec![vec![0.0; nlm]; nr];
                let unit = |col: usize| {
                    let mut f = vec![0.0; nr];
                    f[col] = 1.0;
                    f
                };
                let second_row: Vec<f64> = (0..nr).map(|col| second_moment(scale_b, &unit(col))).collect();
                for l in 0..=lmax {
                    let (gl, tg) = self.gaussian(b, l);
                    let columns: Vec<(Vec<f64>, f64)> = (0..nr).map(|col| radial_solve(l, scale_b, &unit(col))).collect();
                    for lm in l * l..(l + 1) * (l + 1) {
                        // Adjoint on f' (the solved charge).
                        let mut af: Vec<f64> = columns.iter().map(|(u, _)| u.iter().zip(&src[b][lm]).map(|(a, s)| a * s).sum()).collect();
                        if lm == 0 {
                            for (x, w) in af.iter_mut().zip(&second_row) {
                                *x += moment_weight * w;
                            }
                        }
                        // f' = f - kappa(f) g, kappa = tail(f) / tg.
                        let through: f64 = af.iter().zip(&gl).map(|(a, x)| a * x).sum();
                        let ak = adj_kappa[b][lm] - through;
                        for col in 0..nr {
                            out[col][lm] = af[col] + ak * columns[col].1 / tg;
                        }
                    }
                }
                out
            })
            .collect();
        // The Poisson grid: c_q d(share rho)(x_q), c_q = wa sum_lm adj Y_lm.
        let pb = &self.pbatches;
        let pjob = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; na];
            for bi in idx {
                let (pts, _, funcs, _) = &pb.batches[bi];
                let k = funcs.len();
                if k == 0 {
                    continue;
                }
                let (phi, gr, x) = batch_fields(pb, bi);
                for (p, y) in pts.iter().enumerate() {
                    let qi = pb.indices[bi][p];
                    let (atom, shell, wa, dir, share) = self.layout[qi];
                    let c: f64 = wa * adj[atom][shell].iter().zip(&self.harmonics[dir]).map(|(a, h)| a * h).sum::<f64>();
                    if c == 0.0 {
                        continue;
                    }
                    let r = p * k..(p + 1) * k;
                    let rho: f64 = phi[r.clone()].iter().zip(&x[r.clone()]).map(|(a, b)| a * b).sum();
                    for i in 0..k {
                        let q = p * k + i;
                        let o = fowner[funcs[i]];
                        for e in 0..3 {
                            let t = 2.0 * gr[e][q] * x[q];
                            g[o][e] -= c * share * t;
                            g[atom][e] += c * share * t;
                        }
                    }
                    for (cc, sg) in periodic::share_gradient(&cell, &positions, atom, *y) {
                        for e in 0..3 {
                            g[cc][e] += c * rho * sg[e];
                        }
                    }
                }
            }
            g
        };
        for part in parallel_interleaved(pb.batches.len(), &pjob) {
            for (a, b) in g.iter_mut().zip(&part) {
                for e in 0..3 {
                    a[e] += b[e];
                }
            }
        }
        // The constant's overlap moving: + K/2 tr(D dS).
        let zero = Matrix::zeros(n);
        let mut w = d.clone();
        for x in w.a.iter_mut() {
            *x *= -0.5 * k_constant;
        }
        let gs = one_electron_gradient_in(basis, &cell, &[], &[], 1.0, 0.0, owner, &zero, &w);
        for (a, b) in g.iter_mut().zip(&gs) {
            for e in 0..3 {
                a[e] += b[e];
            }
        }
        g
    }
}

/// The reciprocal vectors of the half space a reciprocal sum of Gaussians of
/// width `sigma` and multipoles up to `lmax` needs ([`RECIPROCAL_TAIL`]), and
/// the largest index along each edge.
fn reciprocal_vectors(cell: &Cell, sigma: f64, lmax: usize) -> (Vec<Wave>, [i64; 3]) {
    let mut x = (lmax as f64).sqrt().max(1.0);
    loop {
        let worst = (0..=lmax).map(|l| x.powi(l as i32) / double_factorial(2 * l + 1)).fold(0.0, f64::max) * (-0.5 * x * x).exp();
        if worst < RECIPROCAL_TAIL {
            break;
        }
        x += 0.01;
    }
    let g_max = x / sigma;
    let two_pi = 2.0 * std::f64::consts::PI;
    let span: [i64; 3] = [0, 1, 2].map(|k| (g_max * cell.lengths[k] / two_pi).ceil() as i64);
    let mut waves = Vec::new();
    for i in 0..=span[0] {
        for j in -span[1]..=span[1] {
            for k in -span[2]..=span[2] {
                if i == 0 && (j < 0 || (j == 0 && k <= 0)) {
                    continue;
                }
                let g = [two_pi * i as f64 / cell.lengths[0], two_pi * j as f64 / cell.lengths[1], two_pi * k as f64 / cell.lengths[2]];
                let norm = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
                if norm <= g_max {
                    waves.push(Wave { index: [i, j, k], g, norm });
                }
            }
        }
    }
    (waves, span)
}

/// The point charges' repulsion in the box by Ewald at the split `sigma`,
/// with the tin-foil background term for a charged set, and its gradient:
/// `1/2 sum' Z Z erfc(w r)/r + (4 pi / Omega) sum_G exp(-G^2 s^2/2) / G^2
/// |S(G)|^2 - w / sqrt(pi) sum Z^2 - pi Q^2 s^2 / Omega`, `w = 1/(sqrt 2 s)`.
fn ewald_repulsion(cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], sigma: f64, waves: &[Wave]) -> (f64, Vec<[f64; 3]>) {
    let omega = 1.0 / (2.0f64.sqrt() * sigma);
    let reach = ERFC_REACH / omega;
    let pi = std::f64::consts::PI;
    let na = atoms.len();
    let volume: f64 = cell.lengths.iter().product();
    let mut e = 0.0;
    let mut g = vec![[0.0; 3]; na];
    for a in 0..na {
        for b in 0..na {
            let (ra, rb) = (atoms[a], atoms[b]);
            let d = [ra[0] - rb[0], ra[1] - rb[1], ra[2] - rb[2]];
            for t in cell.images_within(d, reach) {
                let v = [d[0] + t[0], d[1] + t[1], d[2] + t[2]];
                let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                if a == b && r == 0.0 {
                    continue;
                }
                let zz = charges[a] * charges[b];
                e += 0.5 * zz * erfc(omega * r) / r;
                // d/dr [erfc(w r) / r].
                let dr = -erfc(omega * r) / (r * r) - 2.0 * omega / pi.sqrt() * (-omega * omega * r * r).exp() / r;
                for k in 0..3 {
                    g[a][k] += zz * dr * v[k] / r;
                }
            }
        }
    }
    let scale = 4.0 * pi / volume;
    for w in waves {
        let mut s = [0.0; 2];
        for (z, r) in charges.iter().zip(atoms) {
            let phase = w.g[0] * r[0] + w.g[1] * r[1] + w.g[2] * r[2];
            s[0] += z * phase.cos();
            s[1] += z * phase.sin();
        }
        let f = scale * (-0.5 * w.norm * w.norm * sigma * sigma).exp() / (w.norm * w.norm);
        e += f * (s[0] * s[0] + s[1] * s[1]);
        for (a, (z, r)) in charges.iter().zip(atoms).enumerate() {
            let phase = w.g[0] * r[0] + w.g[1] * r[1] + w.g[2] * r[2];
            let c = 2.0 * z * (s[1] * phase.cos() - s[0] * phase.sin());
            for k in 0..3 {
                g[a][k] += f * c * w.g[k];
            }
        }
    }
    let total: f64 = charges.iter().sum();
    e -= omega / pi.sqrt() * charges.iter().map(|z| z * z).sum::<f64>();
    e -= pi * total * total * sigma * sigma / volume;
    (e, g)
}

/// The nuclear repulsion in a box and its gradient, with no grids: what
/// [`BoxCoulomb::nuclear_repulsion`] computes, from the positions alone.
pub fn repulsion_in_box(cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], sigma: f64) -> (f64, Vec<[f64; 3]>) {
    let (waves, _) = reciprocal_vectors(cell, sigma, 0);
    ewald_repulsion(cell, atoms, charges, sigma, &waves)
}

/// [`BoxCoulomb::one_electron_gradient`]'s sum: every shell pair `a <= b`,
/// over the images of `b` that overlap `a`, against the nucleus images the
/// screened attraction reaches, as [`screened_attraction_in`] builds it.
///
/// Each pair is evaluated once. `one_electron_pair_gradient` gives `a`'s
/// centre's derivative and each nucleus's pull, and `b`'s follows from
/// translational invariance: moving `a`, `b` and every nucleus together
/// changes no integral, so `dB = -(dA + sum_C dC)`, term by term (overlap and
/// kinetic have no nuclei, so there `dB = -dA`). The pair `(b, a)` at the
/// opposite image is the same terms again, so a pair with `a < b` counts
/// twice; `a = b` already meets both orders among its own images. This
/// replaced a loop over every ordered pair, which built each Hermite table
/// twice and was most of the box's one-electron gradient.
#[allow(clippy::too_many_arguments)]
pub fn one_electron_gradient_in(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, skip_below: f64, owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
    let n = basis.size;
    let shells = &basis.shells;
    let pairs: Vec<(usize, usize)> = (0..shells.len()).flat_map(|a| (a..shells.len()).map(move |b| (a, b))).collect();
    let r_screen = ERFC_REACH / omega;
    // With no charges (the overlap alone) the atoms are the shells' owners.
    let na = atoms.len().max(owner.iter().max().map_or(0, |m| m + 1));
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut g = vec![[0.0; 3]; na];
        let mut nuclei = Vec::new();
        let mut which = Vec::new();
        for (ia, ib) in idx.map(|i| pairs[i]) {
            let twice = if ia == ib { 1.0 } else { 2.0 };
            let (a, b) = (&shells[ia], &shells[ib]);
            let (sa, sb) = (a.size(), b.size());
            let mut db = vec![0.0; sa * sb];
            let mut wb = vec![0.0; sa * sb];
            for ka in 0..sa {
                for kb in 0..sb {
                    let k = (basis.offsets[ia] + ka) * n + basis.offsets[ib] + kb;
                    db[ka * sb + kb] = d.a[k];
                    wb[ka * sb + kb] = w.a[k];
                }
            }
            let dd = [b.centre[0] - a.centre[0], b.centre[1] - a.centre[1], b.centre[2] - a.centre[2]];
            let p_min = a.exponents.iter().cloned().fold(f64::INFINITY, f64::min) + b.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
            // The most diffuse primitive pair reaches furthest.
            let furthest = screened_reach(p_min, omega, a.l + b.l + 1, r_screen);
            for t in cell.images_within(dd, periodic::reach(a, b)) {
                let mut moved = b.clone();
                for e in 0..3 {
                    moved.centre[e] += t[e];
                }
                let mid = [0.5 * (a.centre[0] + moved.centre[0]), 0.5 * (a.centre[1] + moved.centre[1]), 0.5 * (a.centre[2] + moved.centre[2])];
                let half = 0.5 * ((dd[0] + t[0]).powi(2) + (dd[1] + t[1]).powi(2) + (dd[2] + t[2]).powi(2)).sqrt();
                let r = half + furthest;
                nuclei.clear();
                which.clear();
                for (c, (z, x)) in charges.iter().zip(atoms).enumerate() {
                    let dx = [x[0] - mid[0], x[1] - mid[1], x[2] - mid[2]];
                    for s in cell.images_within(dx, r) {
                        nuclei.push((*z, [x[0] + s[0], x[1] + s[1], x[2] + s[2]]));
                        which.push(c);
                    }
                }
                // `bra` is twice a's centre's derivative of D_ab H_ab (it
                // counted the ket's too); `pull` is each nucleus's, once.
                let (bra, pull) = one_electron_pair_gradient(a, &moved, &nuclei, Some(omega), r_screen, skip_below, &db, &wb, true);
                let mut moved_b = [0.0; 3];
                for k in 0..3 {
                    moved_b[k] = -0.5 * bra[k];
                }
                for (c, p) in which.iter().zip(&pull) {
                    for k in 0..3 {
                        g[*c][k] += twice * p[k];
                        moved_b[k] -= p[k];
                    }
                }
                for k in 0..3 {
                    g[owner[ia]][k] += twice * 0.5 * bra[k];
                    g[owner[ib]][k] += twice * moved_b[k];
                }
            }
        }
        g
    };
    let mut g = vec![[0.0; 3]; na];
    for part in parallel_interleaved(pairs.len(), &job) {
        for (x, y) in g.iter_mut().zip(&part) {
            for k in 0..3 {
                x[k] += y[k];
            }
        }
    }
    g
}

/// The screened attraction in the box, exposed for checking:
/// [`screened_attraction_in`].
pub fn screened_attraction_box(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64) -> Matrix {
    screened_attraction_in(basis, cell, atoms, charges, omega, 0.0)
}

/// `int r^2 f(r) dr` by the radial solve's quadrature in `t`, times
/// `sqrt(4 pi)`: the second moment `int r^2 rho d^3r` of a charge whose
/// `l = 0` component on the nodes is `f`.
fn second_moment(scale: f64, f: &[f64]) -> f64 {
    let n = f.len();
    let h = std::f64::consts::PI / (n + 1) as f64;
    let g: Vec<f64> = (0..n + 2).map(|j| {
        if j == 0 || j == n + 1 {
            return 0.0;
        }
        let t = j as f64 * h;
        let r = radial_node(scale, n, j);
        let drdt = 2.0 * scale * t.sin() / (1.0 - t.cos()).powi(2);
        r.powi(4) * f[j - 1] * drdt
    }).collect();
    interval_integrals(&g, h).iter().sum::<f64>() * (4.0 * std::f64::consts::PI).sqrt()
}

/// `erfc(x)` as `1 - erf(x)`: the real-space sum needs it to an absolute
/// `1e-16`, not a relative one, so the crate's series serves.
fn erfc(x: f64) -> f64 {
    1.0 - crate::induction::erf(x)
}

/// `<m| -sum_A Z_A erfc(omega |r - R_A|) / |r - R_A| |n>` with no images:
/// the screened attraction of a cluster, exposed so it can be checked against
/// a grid.
pub fn screened_attraction(basis: &Basis, nuclei: &[(f64, [f64; 3])], omega: f64) -> Matrix {
    let n = basis.size;
    let mut v = Matrix::zeros(n);
    for (ia, a) in basis.shells.iter().enumerate() {
        for (ib, b) in basis.shells.iter().enumerate().take(ia + 1) {
            let block = nuclear_screened_block(a, b, nuclei, omega, f64::INFINITY, 0.0);
            let nb = b.size();
            for ka in 0..a.size() {
                for kb in 0..nb {
                    let (row, col) = (basis.offsets[ia] + ka, basis.offsets[ib] + kb);
                    v.set(row, col, block[ka * nb + kb]);
                    v.set(col, row, block[ka * nb + kb]);
                }
            }
        }
    }
    v
}

/// The screened attraction in the box: each shell pair over every image of
/// its second shell that overlaps the first, against every nucleus image whose
/// screened potential can reach their product.
fn screened_attraction_in(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, skip_below: f64) -> Matrix {
    let n = basis.size;
    let shells = &basis.shells;
    let pairs: Vec<(usize, usize)> = (0..shells.len()).flat_map(|a| (0..=a).map(move |b| (a, b))).collect();
    let r_screen = ERFC_REACH / omega;
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        for (ia, ib) in idx.map(|i| pairs[i]) {
            let (a, b) = (&shells[ia], &shells[ib]);
            let d = [b.centre[0] - a.centre[0], b.centre[1] - a.centre[1], b.centre[2] - a.centre[2]];
            let p_min = a.exponents.iter().cloned().fold(f64::INFINITY, f64::min) + b.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
            // The most diffuse primitive pair reaches furthest.
            let furthest = screened_reach(p_min, omega, a.l + b.l + 1, r_screen);
            let mut sum: Option<Vec<f64>> = None;
            for t in cell.images_within(d, periodic::reach(a, b)) {
                let mut moved = b.clone();
                for e in 0..3 {
                    moved.centre[e] += t[e];
                }
                let mid = [0.5 * (a.centre[0] + moved.centre[0]), 0.5 * (a.centre[1] + moved.centre[1]), 0.5 * (a.centre[2] + moved.centre[2])];
                let half = 0.5 * ((d[0] + t[0]).powi(2) + (d[1] + t[1]).powi(2) + (d[2] + t[2]).powi(2)).sqrt();
                let r = half + furthest;
                let mut nuclei = Vec::new();
                for (z, x) in charges.iter().zip(atoms) {
                    let dx = [x[0] - mid[0], x[1] - mid[1], x[2] - mid[2]];
                    for s in cell.images_within(dx, r) {
                        nuclei.push((*z, [x[0] + s[0], x[1] + s[1], x[2] + s[2]]));
                    }
                }
                let block = nuclear_screened_block(a, &moved, &nuclei, omega, r_screen, skip_below);
                sum = Some(match sum {
                    None => block,
                    Some(mut s) => {
                        for (x, y) in s.iter_mut().zip(&block) {
                            *x += y;
                        }
                        s
                    }
                });
            }
            if let Some(block) = sum {
                out.push((ia, ib, block));
            }
        }
        out
    };
    let mut v = Matrix::zeros(n);
    for part in parallel_interleaved(pairs.len(), &job) {
        for (ia, ib, block) in part {
            let nb = shells[ib].size();
            for ka in 0..shells[ia].size() {
                for kb in 0..nb {
                    let (row, col) = (basis.offsets[ia] + ka, basis.offsets[ib] + kb);
                    v.set(row, col, block[ka * nb + kb]);
                    v.set(col, row, block[ka * nb + kb]);
                }
            }
        }
    }
    v
}

/// The screened potential of every nucleus image, `-sum Z erfc(w r) / r`, at
/// each of `points`: the images within the screen's reach of each.
fn screened_potential_at(points: &[[f64; 3]], cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64) -> Vec<f64> {
    let reach = ERFC_REACH / omega;
    let parts = parallel_interleaved(points.len(), &|it: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        for k in it {
            let p = points[k];
            let mut v = 0.0;
            for (z, x) in charges.iter().zip(atoms) {
                let d = [p[0] - x[0], p[1] - x[1], p[2] - x[2]];
                for t in cell.images_within(d, reach) {
                    let r = ((d[0] + t[0]).powi(2) + (d[1] + t[1]).powi(2) + (d[2] + t[2]).powi(2)).sqrt();
                    if r > 0.0 {
                        v -= z * erfc(omega * r) / r;
                    }
                }
            }
            out.push((k, v));
        }
        out
    });
    let mut v = vec![0.0; points.len()];
    for part in parts {
        for (k, x) in part {
            v[k] = x;
        }
    }
    v
}

/// The hybrid's analytic part and grid part of the screened attraction in a
/// box, separately, for checking: `(analytic without the diffuse pairs,
/// grid of the diffuse pairs, analytic of everything)`.
pub fn screened_attraction_parts(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, below: f64, egrid: &Grid) -> (Matrix, Matrix, Matrix) {
    let wrapped: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(*a)).collect();
    let tight = screened_attraction_in(basis, cell, &wrapped, charges, omega, below);
    let all = screened_attraction_in(basis, cell, &wrapped, charges, omega, 0.0);
    let dbasis = diffuse_parts(basis, below);
    let (lo, hi) = periodic::extent(egrid);
    let dimages = periodic::box_basis(&dbasis, cell, lo, hi);
    let dbatches = periodic::box_batches(&dimages, egrid);
    let u = screened_potential_at(&egrid.points, cell, &wrapped, charges, omega);
    let grid = potential_matrix_sized(&dimages.basis, &dbatches, &u, basis.size);
    (tight, grid, all)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    }

    /// The harmonics' gradient (`Harmonics::at_with_gradient`) is the derivative
    /// of its values, and its values are `Harmonics::at`'s: 300 directions at
    /// random lengths, with the poles and the axes among them, against central
    /// differences at a step of 1e-5. Differences at that step are good to
    /// about 1e-9 here, and the largest gradient component is order ten, so a
    /// term dropped or a sign wrong shows. One direction 1e-9 off the pole is
    /// compared apart: there `at` takes sin(theta) as sqrt(1 - cos^2), which
    /// rounds to zero, so `at` is 1e-8 out and the polynomial form is not
    /// (measured).
    #[test]
    fn the_harmonics_gradient_is_their_derivative() {
        let lmax = 12;
        let nlm = (lmax + 1) * (lmax + 1);
        let mut h = Harmonics::new(lmax);
        let (mut y, mut yg, mut a, mut b) = (vec![0.0; nlm], vec![[0.0; 3]; nlm], vec![0.0; nlm], vec![0.0; nlm]);
        let (mut ga, mut gb) = (vec![[0.0; 3]; nlm], vec![[0.0; 3]; nlm]);
        let mut seed = 77u64;
        let mut vs: Vec<[f64; 3]> = vec![[0.0, 0.0, 1.3], [0.0, 0.0, -0.7], [2.0, 0.0, 0.0], [0.0, -1.5, 0.0], [1e-9, 0.0, 1.0]];
        for _ in 0..300 {
            let v = [lcg(&mut seed) * 4.0 - 2.0, lcg(&mut seed) * 4.0 - 2.0, lcg(&mut seed) * 4.0 - 2.0];
            vs.push(v);
        }
        let unit = |v: [f64; 3]| {
            let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            [v[0] / r, v[1] / r, v[2] / r]
        };
        let (mut worst_v, mut near_pole, mut worst_g, mut largest): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
        let step = 1e-5;
        for v in vs {
            h.at_with_gradient(v, &mut y, &mut yg);
            h.at(unit(v), &mut a);
            let off_axis = (v[0] * v[0] + v[1] * v[1]).sqrt() / (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            for lm in 0..nlm {
                let d = (y[lm] - a[lm]).abs();
                if off_axis > 0.0 && off_axis < 1e-6 {
                    near_pole = near_pole.max(d);
                } else {
                    worst_v = worst_v.max(d);
                }
            }
            for e in 0..3 {
                let (mut vp, mut vm) = (v, v);
                vp[e] += step;
                vm[e] -= step;
                h.at_with_gradient(vp, &mut a, &mut ga);
                h.at_with_gradient(vm, &mut b, &mut gb);
                for lm in 0..nlm {
                    let fd = (a[lm] - b[lm]) / (2.0 * step);
                    worst_g = worst_g.max((fd - yg[lm][e]).abs());
                    largest = largest.max(fd.abs());
                }
            }
        }
        println!("  values against at: {worst_v:.1e} (1e-9 off the pole: {near_pole:.1e}); gradient against differences: {worst_g:.1e}, largest component {largest:.2}");
        assert!(worst_v < 1e-12, "values {worst_v:.1e}");
        assert!(largest > 1.0, "no gradient tested");
        assert!(worst_g < 1e-6, "gradient {worst_g:.1e}");
    }

    /// A short potential's gradient (`Short::gradient`) is the derivative of
    /// `Short::at` along with the harmonics: a made-up smooth radial table
    /// on 40 nodes, 200 points between 0.05 and 6 bohr, against central
    /// differences at 1e-6.
    #[test]
    fn a_short_potentials_gradient_is_its_derivative() {
        let lmax = 6;
        let nlm = (lmax + 1) * (lmax + 1);
        let n = 40;
        let mut seed = 5u64;
        let u: Vec<Vec<f64>> = (0..nlm)
            .map(|lm| {
                let (c, k) = (lcg(&mut seed) - 0.5, 1.0 + lm as f64 * 0.1);
                (0..n + 2).map(|j| c * (k * j as f64 / (n + 1) as f64).sin()).collect()
            })
            .collect();
        let sh = Short::new([0.0; 3], 1.5, n, u, 100.0);
        let mut h = Harmonics::new(lmax);
        let (mut y, mut yg) = (vec![0.0; nlm], vec![[0.0; 3]; nlm]);
        let value = |v: [f64; 3], h: &mut Harmonics, y: &mut [f64]| {
            let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            h.at([v[0] / r, v[1] / r, v[2] / r], y);
            sh.at(r, y)
        };
        let (mut worst, mut largest): (f64, f64) = (0.0, 0.0);
        let step = 1e-6;
        for _ in 0..200 {
            let r = 0.05 + 5.95 * lcg(&mut seed);
            let d = [lcg(&mut seed) - 0.5, lcg(&mut seed) - 0.5, lcg(&mut seed) - 0.5];
            let dn = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let v = [r * d[0] / dn, r * d[1] / dn, r * d[2] / dn];
            h.at_with_gradient(v, &mut y, &mut yg);
            let g = sh.gradient(r, v, &y, &yg).expect("regular");
            for e in 0..3 {
                let (mut vp, mut vm) = (v, v);
                vp[e] += step;
                vm[e] -= step;
                let fd = (value(vp, &mut h, &mut y) - value(vm, &mut h, &mut y)) / (2.0 * step);
                worst = worst.max((fd - g[e]).abs());
                largest = largest.max(fd.abs());
            }
        }
        println!("  gradient against differences: {worst:.1e}, largest component {largest:.2}");
        assert!(largest > 0.1, "no gradient tested");
        assert!(worst < 1e-6, "gradient {worst:.1e}");
    }
}
