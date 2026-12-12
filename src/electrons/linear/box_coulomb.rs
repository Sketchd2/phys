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
use super::super::integrals::{nuclear_screened_block, one_electron_pair_gradient};
use super::super::linalg::Matrix;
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
struct Short {
    centre: [f64; 3],
    scale: f64,
    n: usize,
    u: Vec<Vec<f64>>,
    reach: f64,
}

impl Short {
    /// The potential at distance `r` in direction harmonics `y`.
    fn at(&self, r: f64, y: &[f64]) -> f64 {
        let x = (r - self.scale) / (r + self.scale);
        let t = x.clamp(-1.0, 1.0).acos();
        let h = std::f64::consts::PI / (self.n + 1) as f64;
        let s = t / h;
        let j0 = (s.floor() as isize - 1).clamp(0, self.n as isize + 2 - 4) as usize;
        let w: Vec<f64> = (0..4).map(|a| (0..4).filter(|&b| b != a).map(|b| (s - (j0 + b) as f64) / (a as f64 - b as f64)).product()).collect();
        let mut v = 0.0;
        for (lm, u) in self.u.iter().enumerate() {
            v += (w[0] * u[j0] + w[1] * u[j0 + 1] + w[2] * u[j0 + 2] + w[3] * u[j0 + 3]) * y[lm];
        }
        v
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
    /// The nuclei's Gaussians' potential (reciprocal sum) at the matrix grid.
    nuclear_smooth: Vec<f64>,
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
            nuclear_smooth: Vec::new(),
        };
        let nuclear: Vec<[f64; 2]> = out.waves.iter().map(|w| {
            let damp = (-0.5 * w.norm * w.norm * sigma * sigma).exp();
            let mut c = [0.0; 2];
            for (z, r) in out.charges.iter().zip(&out.atoms) {
                let phase = -(w.g[0] * r[0] + w.g[1] * r[1] + w.g[2] * r[2]);
                c[0] += z * damp * phase.cos();
                c[1] += z * damp * phase.sin();
            }
            c
        }).collect();
        out.nuclear_smooth = out.reciprocal_potential(&nuclear);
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
    fn reciprocal_potential(&self, c: &[[f64; 2]]) -> Vec<f64> {
        let scale = 8.0 * std::f64::consts::PI / self.volume();
        let coef: Vec<[f64; 2]> = self.waves.iter().zip(c).map(|(w, c)| {
            let f = scale / (w.norm * w.norm);
            [c[0] * f, c[1] * f]
        }).collect();
        let span = self.span;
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
                for (w, c) in self.waves.iter().zip(&coef) {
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

    /// Each atom's compensated short potential, the compensating Gaussians'
    /// coefficients `kappa[atom][lm]`, and the short charges' second moment
    /// summed over the atoms.
    fn solve(&self, d: &Matrix) -> (Vec<Short>, Vec<Vec<f64>>, f64) {
        let ps = self.spec.poisson;
        let nlm = (ps.lmax + 1) * (ps.lmax + 1);
        let n = ps.radial;
        let sigma = self.spec.width;
        let (rho, _) = density_on(&self.images.basis, &self.pbatches, d, self.pgrid.points.len(), 0.0);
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
                    // The Gaussian multipole on the nodes, and its moment by
                    // the solve's own quadrature.
                    let raw: Vec<f64> = (0..n).map(|s| {
                        let r = radial_node(scale, n, s + 1);
                        r.powi(l as i32) * (-0.5 * r * r / (sigma * sigma)).exp()
                    }).collect();
                    let top = raw.iter().cloned().fold(0.0, f64::max);
                    let g: Vec<f64> = raw.iter().map(|&x| if x < GAUSSIAN_TAIL * top { 0.0 } else { x }).collect();
                    let (_, tg) = radial_solve(l, scale, &g);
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
                out.push((a, Short { centre: self.atoms[a], scale, n, u, reach }, kappa, second));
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
                    let lo: Vec<i64> = (0..3).map(|e| ((p[e] - s.reach - s.centre[e]) / cell.lengths[e]).floor() as i64).collect();
                    let hi: Vec<i64> = (0..3).map(|e| ((p[e] + s.reach - s.centre[e]) / cell.lengths[e]).ceil() as i64).collect();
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
        let smooth = self.reciprocal_potential(&self.compensation_transform(&kappa));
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
        let sigma = self.spec.width;
        let mut v = screened_attraction_in(basis, &self.cell, &self.atoms, &self.charges, 1.0 / (2.0f64.sqrt() * sigma));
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
        ewald_repulsion(&self.cell, &self.atoms, &self.charges, self.spec.width, &self.waves).0
    }
}

impl BoxCoulomb {
    /// The nuclear repulsion's gradient, hartree per bohr, one vector per atom.
    pub fn nuclear_repulsion_gradient(&self) -> Vec<[f64; 3]> {
        ewald_repulsion(&self.cell, &self.atoms, &self.charges, self.spec.width, &self.waves).1
    }

    /// The one-electron terms' gradient in the box, with every function's
    /// images: `tr(D dT) - tr(W dS)` and the screened attraction's own terms
    /// (functions and nuclei moving), with the attraction's constant
    /// `2 pi sigma^2 Z / Omega` times the overlap. `owner[shell]` is the atom
    /// a shell sits on; `d` and `w` the density and energy-weighted density.
    /// The nuclei's Gaussians, which are integrated on the grid, are not here.
    pub fn one_electron_gradient(&self, basis: &Basis, owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
        let sigma = self.spec.width;
        let total: f64 = self.charges.iter().sum();
        let constant = 2.0 * std::f64::consts::PI * sigma * sigma * total / self.volume();
        let mut weighted = w.clone();
        for (x, y) in weighted.a.iter_mut().zip(&d.a) {
            *x -= constant * y;
        }
        one_electron_gradient_in(basis, &self.cell, &self.atoms, &self.charges, 1.0 / (2.0f64.sqrt() * sigma), owner, d, &weighted)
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

/// [`BoxCoulomb::one_electron_gradient`]'s sum: every ordered shell pair, over
/// the images of its second shell that overlap the first, against the
/// nucleus images the screened attraction reaches, as
/// [`screened_attraction_in`] builds it. The bra's derivative counts twice
/// (the pair `(b, a)` at the opposite image is its ket's), the nuclei's pull
/// once.
#[allow(clippy::too_many_arguments)]
pub fn one_electron_gradient_in(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
    let n = basis.size;
    let shells = &basis.shells;
    let pairs: Vec<(usize, usize)> = (0..shells.len()).flat_map(|a| (0..shells.len()).map(move |b| (a, b))).collect();
    let r_screen = ERFC_REACH / omega;
    let na = atoms.len();
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut g = vec![[0.0; 3]; na];
        for (ia, ib) in idx.map(|i| pairs[i]) {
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
            let extent = (36.0 / p_min).sqrt();
            for t in cell.images_within(dd, periodic::reach(a, b)) {
                let mut moved = b.clone();
                for e in 0..3 {
                    moved.centre[e] += t[e];
                }
                let mid = [0.5 * (a.centre[0] + moved.centre[0]), 0.5 * (a.centre[1] + moved.centre[1]), 0.5 * (a.centre[2] + moved.centre[2])];
                let half = 0.5 * ((dd[0] + t[0]).powi(2) + (dd[1] + t[1]).powi(2) + (dd[2] + t[2]).powi(2)).sqrt();
                let r = r_screen + half + extent;
                let mut nuclei = Vec::new();
                let mut which = Vec::new();
                for (c, (z, x)) in charges.iter().zip(atoms).enumerate() {
                    let dx = [x[0] - mid[0], x[1] - mid[1], x[2] - mid[2]];
                    for s in cell.images_within(dx, r) {
                        nuclei.push((*z, [x[0] + s[0], x[1] + s[1], x[2] + s[2]]));
                        which.push(c);
                    }
                }
                let (bra, pull) = one_electron_pair_gradient(a, &moved, &nuclei, Some(omega), &db, &wb, true);
                for k in 0..3 {
                    g[owner[ia]][k] += bra[k];
                }
                for (c, p) in which.iter().zip(&pull) {
                    for k in 0..3 {
                        g[*c][k] += p[k];
                    }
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
    screened_attraction_in(basis, cell, atoms, charges, omega)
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
            let block = nuclear_screened_block(a, b, nuclei, omega);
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
fn screened_attraction_in(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64) -> Matrix {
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
            let extent = (36.0 / p_min).sqrt();
            let mut sum: Option<Vec<f64>> = None;
            for t in cell.images_within(d, periodic::reach(a, b)) {
                let mut moved = b.clone();
                for e in 0..3 {
                    moved.centre[e] += t[e];
                }
                let mid = [0.5 * (a.centre[0] + moved.centre[0]), 0.5 * (a.centre[1] + moved.centre[1]), 0.5 * (a.centre[2] + moved.centre[2])];
                let half = 0.5 * ((d[0] + t[0]).powi(2) + (d[1] + t[1]).powi(2) + (d[2] + t[2]).powi(2)).sqrt();
                let r = r_screen + half + extent;
                let mut nuclei = Vec::new();
                for (z, x) in charges.iter().zip(atoms) {
                    let dx = [x[0] - mid[0], x[1] - mid[1], x[2] - mid[2]];
                    for s in cell.images_within(dx, r) {
                        nuclei.push((*z, [x[0] + s[0], x[1] + s[1], x[2] + s[2]]));
                    }
                }
                let block = nuclear_screened_block(a, &moved, &nuclei, omega);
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
