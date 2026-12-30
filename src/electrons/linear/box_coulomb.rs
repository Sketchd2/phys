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

use std::sync::Arc;
use super::super::basis::Basis;
#[cfg(not(target_arch = "wasm32"))]
use super::super::gradient::columns;
use super::super::gradient::{engine as force_engine, ForceEngine, Moved};
use super::super::grid::{radial, sphere, Grid};
use super::super::integrals::{nuclear_screened_block, one_electron_pair_gradient, screened_reach};
use super::super::linalg::{product_nt, transpose, DensityFactor, Matrix};
use super::super::scf::{parallel_interleaved, Batches};
use super::super::values;
use super::beside::{Beside, Laps, Part, Spent, MATRIX, POISSON};
use super::follow::{Followed, Whole};
use super::images::{self, AtomTable, ImageEngine, Pulled, Reached};
use super::periodic::{self, BoxBasis, Cell};
use super::primitives;
use super::shares::{Partition, Working};
use super::poisson::{density_on, interval_integrals, potential_matrix_sized, radial_node, radial_solve, Harmonics, HarmonicsBlock, Lane, PoissonSpec, LANES};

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

/// A short potential is taken as nothing where the sum over its multipoles
/// cannot pass this, hartree: some two hundred images reach a point, so what
/// is left out of the energy is below `1e-12` an electron.
const SHORT_TAIL: f64 = 1e-14;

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

    /// The potential's gradient at `y` from the image at `c`, by differences:
    /// for the few points where the interpolation's variable is singular in `r`
    /// (within about 1e-6 of the centre, or so far that it is at its end).
    fn differences(&self, y: [f64; 3], c: [f64; 3], hb: &mut Harmonics, yb: &mut [f64]) -> [f64; 3] {
        let step = 1e-6;
        let mut at = |yy: [f64; 3]| {
            let dv = [yy[0] - c[0], yy[1] - c[1], yy[2] - c[2]];
            let r = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt();
            if r > self.reach {
                return 0.0;
            }
            let dir = if r > 0.0 { [dv[0] / r, dv[1] / r, dv[2] / r] } else { [0.0, 0.0, 1.0] };
            hb.at(dir, yb);
            self.at(r, yb)
        };
        std::array::from_fn(|e| {
            let (mut p, mut m) = (y, y);
            p[e] += step;
            m[e] -= step;
            (at(p) - at(m)) / (2.0 * step)
        })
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

/// Up to [`LANES`] points within reach of one image of an atom.
struct Block {
    /// Which of the batch's points, and how many.
    point: [usize; LANES],
    n: usize,
    /// From the image to each, and how far.
    d: [Lane; 3],
    r: Lane,
}

impl Block {
    fn new() -> Block {
        // The lanes left over in a block that is not full: a harmless point.
        Block { point: [0; LANES], n: 0, d: [[0.0; LANES], [0.0; LANES], [1.0; LANES]], r: [1.0; LANES] }
    }
}

/// What [`Short::sum`] makes of a block, and its working space.
struct Sum {
    harmonics: HarmonicsBlock,
    y: Vec<Lane>,
    radial: Vec<Lane>,
    slope: Vec<Lane>,
    /// The radial part and its slope point by point, before they are lanes.
    rows: [Vec<f64>; 2],
    /// The harmonics point by point, for [`Short::spread`].
    turned: Vec<f64>,
    /// The potential at each point and its gradient there.
    v: Lane,
    grad: [Lane; 3],
    /// The nodes each point reads, from which, and their weights.
    node: [usize; LANES],
    weight: [[f64; 4]; LANES],
    /// Where the gradient has no closed form ([`Short::differences`]).
    singular: [bool; LANES],
}

impl Sum {
    fn new(lmax: usize) -> Sum {
        let nlm = (lmax + 1) * (lmax + 1);
        let z = || vec![[0.0; LANES]; nlm];
        Sum { harmonics: HarmonicsBlock::new(lmax), y: z(), radial: z(), slope: z(), rows: [vec![0.0; LANES * nlm], vec![0.0; LANES * nlm]], turned: vec![0.0; LANES * nlm], v: [0.0; LANES], grad: [[0.0; LANES]; 3], node: [0; LANES], weight: [[0.0; 4]; LANES], singular: [false; LANES] }
    }
}

/// `sum_i a[i][q] b[i][q]` for each lane, in four sums side by side so that no
/// addition waits for the one before.
#[inline(always)]
fn lane_dot(a: &[Lane], b: &[Lane]) -> Lane {
    let mut sums = [[0.0; LANES]; 4];
    let (a, ra) = a.split_at(a.len() / 4 * 4);
    let (b, rb) = b.split_at(a.len());
    for (a, b) in a.chunks_exact(4).zip(b.chunks_exact(4)) {
        for ((s, a), b) in sums.iter_mut().zip(a).zip(b) {
            for q in 0..LANES {
                s[q] = a[q].mul_add(b[q], s[q]);
            }
        }
    }
    for (a, b) in ra.iter().zip(rb) {
        for q in 0..LANES {
            sums[0][q] = a[q].mul_add(b[q], sums[0][q]);
        }
    }
    let mut out = [0.0; LANES];
    for q in 0..LANES {
        out[q] = (sums[0][q] + sums[1][q]) + (sums[2][q] + sums[3][q]);
    }
    out
}

/// [`LANES`] rows of `n` turned so that `out[i][q] = rows[q * n + i]`.
#[inline(always)]
fn into_lanes(rows: &[f64], n: usize, out: &mut [Lane]) {
    let (rows, out) = (&rows[..LANES * n], &mut out[..n]);
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx") {
        // SAFETY: the processor has AVX, and the lengths are as just sliced.
        unsafe { turn_avx(rows, n, out.as_flattened_mut(), LANES, n, LANES) };
        return;
    }
    for (i, to) in out.iter_mut().enumerate() {
        for q in 0..LANES {
            to[q] = rows[q * n + i];
        }
    }
}

/// The other way: `out[q * n + i] = lanes[i][q]`.
#[inline(always)]
fn from_lanes(lanes: &[Lane], n: usize, out: &mut [f64]) {
    let (lanes, out) = (&lanes[..n], &mut out[..LANES * n]);
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx") {
        // SAFETY: the processor has AVX, and the lengths are as just sliced.
        unsafe { turn_avx(lanes.as_flattened(), LANES, out, n, LANES, n) };
        return;
    }
    for (i, from) in lanes.iter().enumerate() {
        for q in 0..LANES {
            out[q * n + i] = from[q];
        }
    }
}

/// The transpose of `rows` by `cols`, `from`'s rows `step` apart and `to`'s
/// `wide`, four by four.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
unsafe fn turn_avx(from: &[f64], step: usize, to: &mut [f64], wide: usize, cols: usize, rows: usize) {
    use std::arch::x86_64::*;
    assert!(from.len() >= (rows - 1) * step + cols && to.len() >= (cols - 1) * wide + rows);
    let (whole_r, whole_c) = (rows / 4 * 4, cols / 4 * 4);
    for i in (0..whole_r).step_by(4) {
        for j in (0..whole_c).step_by(4) {
            // SAFETY: i + 3 < rows and j + 3 < cols, inside both by the assertion.
            unsafe {
                let row = |k: usize| _mm256_loadu_pd(from.as_ptr().add((i + k) * step + j));
                let (a, b, c, d) = (row(0), row(1), row(2), row(3));
                let (e, f) = (_mm256_unpacklo_pd(a, b), _mm256_unpackhi_pd(a, b));
                let (g, h) = (_mm256_unpacklo_pd(c, d), _mm256_unpackhi_pd(c, d));
                let mut put = |k: usize, v: __m256d| _mm256_storeu_pd(to.as_mut_ptr().add((j + k) * wide + i), v);
                put(0, _mm256_permute2f128_pd::<0x20>(e, g));
                put(1, _mm256_permute2f128_pd::<0x20>(f, h));
                put(2, _mm256_permute2f128_pd::<0x31>(e, g));
                put(3, _mm256_permute2f128_pd::<0x31>(f, h));
            }
        }
    }
    for i in 0..rows {
        for j in if i < whole_r { whole_c } else { 0 }..cols {
            to[j * wide + i] = from[i * step + j];
        }
    }
}

impl Short {
    /// The potential at each of a block's points, with `GRADIENT` its gradient
    /// too: [`Short::at`] eight points at a time, and the interpolant's
    /// slope in `r` along the direction plus each radial value times its
    /// harmonic's gradient.
    fn sum<const GRADIENT: bool>(&self, b: &Block, s: &mut Sum) {
        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
                // SAFETY: the processor has the features the function is compiled for.
                return unsafe { self.sum_avx2::<GRADIENT>(b, s) };
            }
        }
        self.sum_body::<GRADIENT>(b, s);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn sum_avx2<const GRADIENT: bool>(&self, b: &Block, s: &mut Sum) {
        self.sum_body::<GRADIENT>(b, s);
    }

    /// The transpose of reading the potential at a block's points: `a[q]` times
    /// each harmonic and node weight added to the nodes read, `src[j nlm + lm]`.
    /// `s` holds the block's harmonics and nodes from [`Short::sum`].
    fn spread(&self, n: usize, a: &Lane, s: &mut Sum, src: &mut [f64]) {
        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
                // SAFETY: the processor has the features the function is compiled for.
                return unsafe { self.spread_avx2(n, a, s, src) };
            }
        }
        self.spread_body(n, a, s, src);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn spread_avx2(&self, n: usize, a: &Lane, s: &mut Sum, src: &mut [f64]) {
        self.spread_body(n, a, s, src);
    }

    #[inline(always)]
    fn spread_body(&self, n: usize, a: &Lane, s: &mut Sum, src: &mut [f64]) {
        let nlm = self.nlm;
        from_lanes(&s.y, nlm, &mut s.turned);
        for q in 0..n {
            if a[q] == 0.0 {
                continue;
            }
            let (rows, w) = (&mut src[s.node[q] * nlm..(s.node[q] + 4) * nlm], s.weight[q].map(|w| w * a[q]));
            let (r0, rest) = rows.split_at_mut(nlm);
            let (r1, rest) = rest.split_at_mut(nlm);
            let (r2, r3) = rest.split_at_mut(nlm);
            for (((y, r0), r1), (r2, r3)) in s.turned[q * nlm..(q + 1) * nlm].iter().zip(r0).zip(r1).zip(r2.iter_mut().zip(r3)) {
                *r0 = w[0].mul_add(*y, *r0);
                *r1 = w[1].mul_add(*y, *r1);
                *r2 = w[2].mul_add(*y, *r2);
                *r3 = w[3].mul_add(*y, *r3);
            }
        }
    }

    #[inline(always)]
    fn sum_body<const GRADIENT: bool>(&self, b: &Block, s: &mut Sum) {
        let nlm = self.nlm;
        let mut dir = b.d;
        for q in 0..LANES {
            if b.r[q] > 0.0 {
                for d in dir.iter_mut() {
                    d[q] /= b.r[q];
                }
            } else {
                (dir[0][q], dir[1][q], dir[2][q]) = (0.0, 0.0, 1.0);
            }
        }
        let h = std::f64::consts::PI / (self.n + 1) as f64;
        for q in 0..b.n {
            let r = b.r[q];
            let x = (r - self.scale) / (r + self.scale);
            let at = x.clamp(-1.0, 1.0).acos() / h;
            let j0 = (at.floor() as isize - 1).clamp(0, self.n as isize + 2 - 4) as usize;
            // Lagrange through four nodes, `f` the point's place among them.
            let f = at - j0 as f64;
            let (a, b, c, d) = (f, f - 1.0, f - 2.0, f - 3.0);
            let w = [-b * c * d / 6.0, a * c * d / 2.0, -a * b * d / 2.0, a * b * c / 6.0];
            s.node[q] = j0;
            s.weight[q] = w;
            let (u0, u1, u2, u3) = self.rows(j0);
            let (u0, u1, u2, u3) = (&u0[..nlm], &u1[..nlm], &u2[..nlm], &u3[..nlm]);
            // Each point's row by itself, then all of them turned into lanes.
            if GRADIENT {
                s.singular[q] = 1.0 - x * x < 1e-12;
                let dsdr = -1.0 / h / (1.0 - x * x).max(1e-12).sqrt() * 2.0 * self.scale / ((r + self.scale) * (r + self.scale));
                let dw = [-(c * d + b * d + b * c) / 6.0, (c * d + a * d + a * c) / 2.0, -(b * d + a * d + a * b) / 2.0, (b * c + a * c + a * b) / 6.0].map(|x| x * dsdr);
                let [radial, slope] = &mut s.rows;
                for (lm, (to, ds)) in radial[q * nlm..(q + 1) * nlm].iter_mut().zip(&mut slope[q * nlm..(q + 1) * nlm]).enumerate() {
                    let (u0, u1, u2, u3) = (u0[lm], u1[lm], u2[lm], u3[lm]);
                    *to = w[3].mul_add(u3, w[2].mul_add(u2, w[1].mul_add(u1, w[0] * u0)));
                    *ds = dw[3].mul_add(u3, dw[2].mul_add(u2, dw[1].mul_add(u1, dw[0] * u0)));
                }
            } else {
                for (lm, to) in s.rows[0][q * nlm..(q + 1) * nlm].iter_mut().enumerate() {
                    *to = w[3].mul_add(u3[lm], w[2].mul_add(u2[lm], w[1].mul_add(u1[lm], w[0] * u0[lm])));
                }
            }
        }
        into_lanes(&s.rows[0], nlm, &mut s.radial);
        if !GRADIENT {
            s.harmonics.at(&dir, &mut s.y);
            s.v = lane_dot(&s.y, &s.radial);
        } else {
            into_lanes(&s.rows[1], nlm, &mut s.slope);
            let (v, along, g) = s.harmonics.contract(&dir, &s.radial, &s.slope, &mut s.y);
            s.v = v;
            for q in 0..LANES {
                let out = g[0][q] * dir[0][q] + g[1][q] * dir[1][q] + g[2][q] * dir[2][q];
                for e in 0..3 {
                    s.grad[e][q] = along[q] * dir[e][q] + (g[e][q] - dir[e][q] * out) / b.r[q];
                }
            }
        }
    }
}

/// A reciprocal vector of the half space (`G` and `-G` counted once), by its
/// integer indices, with `|G|`.
struct Wave {
    index: [i64; 3],
    g: [f64; 3],
    norm: f64,
}

/// Coefficients on a set of reciprocal vectors laid out for summing at a point:
/// the vectors come in runs of consecutive `G_z` at one `(G_x, G_y)`, and a run
/// is summed along `z` first, many terms at a time.
struct Series<'a> {
    waves: &'a [Wave],
    /// `(first, one past the last)` of each run.
    runs: Vec<(usize, usize)>,
    re: Vec<f64>,
    im: Vec<f64>,
    gz: Vec<f64>,
}

/// `e^{i m a}` for `|m| <= n` along each edge, real and imaginary parts, with
/// `m = 0` at `n`.
struct Phases {
    n: [i64; 3],
    re: [Vec<f64>; 3],
    im: [Vec<f64>; 3],
}

impl Phases {
    fn new(n: [i64; 3]) -> Phases {
        let z = || n.map(|n| vec![0.0; 2 * n as usize + 1]);
        Phases { n, re: z(), im: z() }
    }

    /// The phases at `p`, each from the one before by the angle's addition.
    fn at(&mut self, p: [f64; 3], lengths: [f64; 3]) {
        for e in 0..3 {
            let n = self.n[e] as usize;
            let (s, c) = (2.0 * std::f64::consts::PI * p[e] / lengths[e]).sin_cos();
            let (mut x, mut y) = (1.0, 0.0);
            let (re, im) = (&mut self.re[e], &mut self.im[e]);
            for m in 0..=n {
                (re[n + m], im[n + m], re[n - m], im[n - m]) = (x, y, x, -y);
                (x, y) = (x * c - y * s, x * s + y * c);
            }
        }
    }
}

impl<'a> Series<'a> {
    fn new(waves: &'a [Wave], c: &[[f64; 2]]) -> Series<'a> {
        let mut runs: Vec<(usize, usize)> = Vec::new();
        for (i, w) in waves.iter().enumerate() {
            match runs.last_mut() {
                Some(r) if r.1 == i && waves[i - 1].index == [w.index[0], w.index[1], w.index[2] - 1] => r.1 = i + 1,
                _ => runs.push((i, i + 1)),
            }
        }
        Series { waves, runs, re: c.iter().map(|c| c[0]).collect(), im: c.iter().map(|c| c[1]).collect(), gz: waves.iter().map(|w| w.g[2]).collect() }
    }

    /// `sum_G Re[c(G) e^{iG.p}]` at the point `at` holds the phases of, and with
    /// `GRADIENT` its gradient; `weight` times each `e^{iG.p}` is then added to
    /// `structure` (real parts, imaginary parts).
    fn sum<const GRADIENT: bool>(&self, at: &Phases, weight: f64, structure: &mut [Vec<f64>; 2]) -> (f64, [f64; 3]) {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the processor has the features the function is compiled for.
            return unsafe { self.sum_avx2::<GRADIENT>(at, weight, structure) };
        }
        self.sum_body::<GRADIENT>(at, weight, structure)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn sum_avx2<const GRADIENT: bool>(&self, at: &Phases, weight: f64, structure: &mut [Vec<f64>; 2]) -> (f64, [f64; 3]) {
        self.sum_body::<GRADIENT>(at, weight, structure)
    }

    #[inline(always)]
    fn sum_body<const GRADIENT: bool>(&self, at: &Phases, weight: f64, structure: &mut [Vec<f64>; 2]) -> (f64, [f64; 3]) {
        const N: usize = 4;
        let (mut value, mut grad) = (0.0, [0.0; 3]);
        for &(from, to) in &self.runs {
            let w = &self.waves[from];
            let (ix, iy, iz) = ((w.index[0] + at.n[0]) as usize, (w.index[1] + at.n[1]) as usize, (w.index[2] + at.n[2]) as usize);
            let (xr, xi, yr, yi) = (at.re[0][ix], at.im[0][ix], at.re[1][iy], at.im[1][iy]);
            let (pr, pi) = (xr * yr - xi * yi, xr * yi + xi * yr);
            let m = to - from;
            let (zr, zi) = (&at.re[2][iz..iz + m], &at.im[2][iz..iz + m]);
            let (cr, ci, gz) = (&self.re[from..to], &self.im[from..to], &self.gz[from..to]);
            // The run's sum of c e^{i G_z z}, and of G_z times it, fused
            // (`exponential` says why that is the same everywhere).
            let mut four = [[0.0f64; N]; 4];
            let whole = m / N * N;
            for k in (0..whole).step_by(N) {
                let (zr, zi, cr, ci, gz) = (&zr[k..k + N], &zi[k..k + N], &cr[k..k + N], &ci[k..k + N], &gz[k..k + N]);
                for l in 0..N {
                    let (re, im) = (cr[l].mul_add(zr[l], -(ci[l] * zi[l])), cr[l].mul_add(zi[l], ci[l] * zr[l]));
                    four[0][l] += re;
                    four[1][l] += im;
                    if GRADIENT {
                        four[2][l] = gz[l].mul_add(re, four[2][l]);
                        four[3][l] = gz[l].mul_add(im, four[3][l]);
                    }
                }
            }
            let mut s = four.map(|f| f.iter().sum::<f64>());
            for k in whole..m {
                let (re, im) = (cr[k].mul_add(zr[k], -(ci[k] * zi[k])), cr[k].mul_add(zi[k], ci[k] * zr[k]));
                s[0] += re;
                s[1] += im;
                s[2] = gz[k].mul_add(re, s[2]);
                s[3] = gz[k].mul_add(im, s[3]);
            }
            value += pr * s[0] - pi * s[1];
            if GRADIENT {
                // d/dp Re[c e^{iGp}] = -G Im[c e^{iGp}].
                let im = pr * s[1] + pi * s[0];
                grad[0] -= w.g[0] * im;
                grad[1] -= w.g[1] * im;
                grad[2] -= pr * s[3] + pi * s[2];
                let (qr, qi) = (weight * pr, weight * pi);
                let [sr, si] = structure;
                for (((sr, si), zr), zi) in sr[from..to].iter_mut().zip(&mut si[from..to]).zip(zr).zip(zi) {
                    *sr = qr.mul_add(*zr, qi.mul_add(-*zi, *sr));
                    *si = qr.mul_add(*zi, qi.mul_add(*zr, *si));
                }
            }
        }
        (value, grad)
    }
}

/// Coefficients on a set of reciprocal vectors for the potential alone, at many
/// points: the vectors that differ by signs are taken together, as the eight
/// products of cosines and sines along the edges they are combinations of
/// (`sum_G Re[c(G) e^{iG.p}]` is real, so there are eight numbers for the four
/// complex ones). A quarter of the vectors with twice the arithmetic each, and
/// eight points at a time.
struct Octant {
    /// How many indices along each edge, from zero.
    n: [usize; 3],
    /// `(n_x, n_y, first, how many along z)`.
    runs: Vec<(usize, usize, usize, usize)>,
    /// `[cosine or sine along z][2 (along x) + (along y)]`.
    c: Vec<[[f64; 4]; 2]>,
}

/// The cosines and sines at [`LANES`] points, by edge and index.
struct Turns {
    along: [Vec<[Lane; 2]>; 3],
}

impl Octant {
    fn new(waves: &[Wave], span: [i64; 3], c: &[[f64; 2]]) -> Octant {
        let n = span.map(|s| s as usize + 1);
        let mut longest = vec![0usize; n[0] * n[1]];
        let place = |w: &Wave| (w.index[0].unsigned_abs() as usize, w.index[1].unsigned_abs() as usize, w.index[2].unsigned_abs() as usize);
        for w in waves {
            let (i, j, k) = place(w);
            longest[i * n[1] + j] = longest[i * n[1] + j].max(k + 1);
        }
        let (mut runs, mut from) = (Vec::new(), vec![0; n[0] * n[1]]);
        let mut total = 0;
        for i in 0..n[0] {
            for j in 0..n[1] {
                let len = longest[i * n[1] + j];
                if len > 0 {
                    runs.push((i, j, total, len));
                    from[i * n[1] + j] = total;
                    total += len;
                }
            }
        }
        let mut out = vec![[[0.0; 4]; 2]; total];
        for (w, [a, b]) in waves.iter().zip(c) {
            let (i, j, k) = place(w);
            // The product of (cos + i sign sin) along the edges, its real part
            // times a less its imaginary part times b.
            let [x, y, z] = w.index.map(|m| if m < 0 { -1.0 } else { 1.0 });
            let to = &mut out[from[i * n[1] + j] + k];
            to[0][0] += a;
            to[1][1] -= a * y * z;
            to[0][3] -= a * x * y;
            to[1][2] -= a * x * z;
            to[0][2] -= b * x;
            to[0][1] -= b * y;
            to[1][0] -= b * z;
            to[1][3] += b * x * y * z;
        }
        Octant { n, runs, c: out }
    }

    fn turns(&self) -> Turns {
        Turns { along: self.n.map(|n| vec![[[0.0; LANES]; 2]; n]) }
    }

    /// The sum at each of `p`.
    fn at(&self, p: &[[f64; 3]; LANES], lengths: [f64; 3], t: &mut Turns) -> Lane {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the processor has the features the function is compiled for.
            return unsafe { self.at_avx2(p, lengths, t) };
        }
        self.at_body(p, lengths, t)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn at_avx2(&self, p: &[[f64; 3]; LANES], lengths: [f64; 3], t: &mut Turns) -> Lane {
        self.at_body(p, lengths, t)
    }

    #[inline(always)]
    fn at_body(&self, p: &[[f64; 3]; LANES], lengths: [f64; 3], t: &mut Turns) -> Lane {
        for e in 0..3 {
            let (mut s, mut c) = ([0.0; LANES], [0.0; LANES]);
            for q in 0..LANES {
                (s[q], c[q]) = (2.0 * std::f64::consts::PI * p[q][e] / lengths[e]).sin_cos();
            }
            let mut now = [[1.0; LANES], [0.0; LANES]];
            for to in t.along[e].iter_mut() {
                *to = now;
                let [x, y] = *to;
                for q in 0..LANES {
                    now[0][q] = x[q] * c[q] - y[q] * s[q];
                    now[1][q] = x[q] * s[q] + y[q] * c[q];
                }
            }
        }
        let mut out = [0.0; LANES];
        let mut plane = [[0.0; LANES]; 2];
        for (r, &(i, j, from, len)) in self.runs.iter().enumerate() {
            let mut m = [[0.0; LANES]; 4];
            for (c, [cz, sz]) in self.c[from..from + len].iter().zip(&t.along[2][..len]) {
                for (k, m) in m.iter_mut().enumerate() {
                    for q in 0..LANES {
                        m[q] = c[1][k].mul_add(sz[q], c[0][k].mul_add(cz[q], m[q]));
                    }
                }
            }
            let [cy, sy] = &t.along[1][j];
            for (x, plane) in plane.iter_mut().enumerate() {
                for q in 0..LANES {
                    plane[q] += m[2 * x][q] * cy[q] + m[2 * x + 1][q] * sy[q];
                }
            }
            if self.runs.get(r + 1).is_none_or(|n| n.0 != i) {
                let [cx, sx] = &t.along[0][i];
                for q in 0..LANES {
                    out[q] += plane[0][q] * cx[q] + plane[1][q] * sx[q];
                }
                plane = [[0.0; LANES]; 2];
            }
        }
        out
    }
}

fn added(g: &mut [[f64; 3]], part: &[[f64; 3]]) {
    g.iter_mut().zip(part).for_each(|(a, b)| (0..3).for_each(|e| a[e] += b[e]));
}

/// Where each of `these` is among `all`: both every vector of the half space up
/// to some length, in one order ([`reciprocal_vectors`]), `all`'s no shorter.
fn places(these: &[Wave], all: &[Wave]) -> Vec<usize> {
    let mut i = 0;
    these
        .iter()
        .map(|w| {
            while all[i].index != w.index {
                i += 1;
            }
            i
        })
        .collect()
}

/// The cell's functions turning along some of its sides: their images, in the order of
/// the box's own, and their overlap.
struct Turned {
    cell: Cell,
    images: Basis,
    overlap: Arc<Matrix>,
}

/// Part of a box's density: a matrix `d` between the functions of one way of turning.
/// The whole is the sum over the ways, each `d` with its weight in it.
pub(super) struct PartOf<'a> {
    images: &'a Basis,
    overlap: &'a Matrix,
    d: &'a Matrix,
    factor: Option<DensityFactor>,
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
    /// The cell's overlap, for the constants: shared with whoever solves with it.
    overlap: Arc<Matrix>,
    /// The same functions turning along some sides of the cell (`Cell::turned`),
    /// where the density has those too ([`BoxCoulomb::turning`]).
    others: Vec<Turned>,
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
        let clock = std::time::Instant::now();
        let profile = std::env::var_os("PHYS_PROFILE").is_some();
        let lap = |name: &str| {
            if profile {
                eprintln!("    electrostatics' tables: {name} by {:.2} s", clock.elapsed().as_secs_f64());
            }
        };
        let (sph, sw) = sphere(ps.theta);
        // The Poisson grid: each atom's shells times its sphere, by share.
        let mut jobs = Vec::new();
        for (ia, (_, size)) in atoms.iter().enumerate() {
            let (rr, rw) = radial(ps.radial, *size);
            for (i, (r, wr)) in rr.iter().zip(&rw).enumerate() {
                jobs.push((ia, i, *r, *wr));
            }
        }
        let shares = Partition::new(&cell, &positions);
        let parts = parallel_interleaved(jobs.len(), &|idx: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            let mut working = Working::default();
            for j in idx {
                let (ia, i, r, wr) = jobs[j];
                let c = positions[ia];
                for (id, (d, wa)) in sph.iter().zip(&sw).enumerate() {
                    let p = [c[0] + r * d[0], c[1] + r * d[1], c[2] + r * d[2]];
                    let share = shares.share(ia, p, &mut working);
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
        lap("the Poisson grid");
        let harmonics = sph.iter().map(|d| super::poisson::real_harmonics(ps.lmax, *d)).collect();
        let (mut lo, mut hi) = periodic::extent(&pgrid);
        let (elo, ehi) = periodic::extent(&egrid);
        for k in 0..3 {
            lo[k] = lo[k].min(elo[k]);
            hi[k] = hi[k].max(ehi[k]);
        }
        let images = periodic::box_basis(basis, &cell, lo, hi);
        let pbatches = periodic::box_batches(&images, &pgrid);
        lap("its batches");
        let ebatches = periodic::box_batches(&images, &egrid);
        lap("the matrix grid's batches");
        let overlap = Arc::new(periodic::overlap_kinetic(basis, &cell).0);
        lap("the overlap");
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
            others: Vec::new(),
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
        lap("the nuclei's Gaussians");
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

    /// These electrostatics for a density that has functions turning along the sides
    /// `turns` says as well as the cell's own.
    pub fn turning(mut self, basis: &Basis, turns: &[[bool; 3]]) -> BoxCoulomb {
        let ((lo, hi), (elo, ehi)) = (periodic::extent(&self.pgrid), periodic::extent(&self.egrid));
        let (lo, hi) = (std::array::from_fn(|k| lo[k].min(elo[k])), std::array::from_fn(|k| hi[k].max(ehi[k])));
        self.others.extend(turns.iter().map(|&t| {
            let cell = self.cell.turning(t);
            let images = periodic::box_basis(basis, &cell, lo, hi);
            debug_assert!(images.cell_function == self.images.cell_function);
            Turned { cell, images: images.basis, overlap: Arc::new(periodic::overlap_kinetic(basis, &cell).0) }
        }));
        self
    }

    /// These electrostatics for a density of waves in place of the cell's own functions, `cells` being
    /// the cell with each wave: of a basis that has every shell twice, which these were made for with functions that
    /// repeat. The batches stay, for no image counts for less there than here.
    pub(super) fn waving(self, basis: &Basis, cells: &[Cell]) -> BoxCoulomb {
        let ((lo, hi), (elo, ehi)) = (periodic::extent(&self.pgrid), periodic::extent(&self.egrid));
        let (lo, hi) = (std::array::from_fn(|k| lo[k].min(elo[k])), std::array::from_fn(|k| hi[k].max(ehi[k])));
        let mut others: Vec<Turned> = cells.iter().map(|&cell| {
            let images = periodic::box_basis(basis, &cell, lo, hi);
            debug_assert!(images.cell_function == self.images.cell_function);
            Turned { cell, images: images.basis, overlap: Arc::new(periodic::overlap_kinetic(basis, &cell).0) }
        }).collect();
        let first = others.remove(0);
        let images = BoxBasis { basis: first.images, cell_function: self.images.cell_function };
        BoxCoulomb { cell: first.cell, images, overlap: first.overlap, others, ..self }
    }

    /// The two grids themselves, in [`BoxCoulomb::grids`]'s order.
    pub(super) fn whole_grids(&self) -> [&Grid; 2] {
        [&self.pgrid, &self.egrid]
    }

    /// One wave more after the others, for as long as `with` has it, by its number.
    pub(super) fn with_wave<T>(&mut self, basis: &Basis, cell: Cell, with: impl FnOnce(&BoxCoulomb, usize) -> T) -> T {
        let ((lo, hi), (elo, ehi)) = (periodic::extent(&self.pgrid), periodic::extent(&self.egrid));
        let (lo, hi) = (std::array::from_fn(|k| lo[k].min(elo[k])), std::array::from_fn(|k| hi[k].max(ehi[k])));
        self.others.push(Turned { cell, images: periodic::box_basis(basis, &cell, lo, hi).basis, overlap: Arc::new(periodic::overlap_kinetic(basis, &cell).0) });
        let out = with(self, self.others.len());
        self.others.pop();
        out
    }

    /// The images of the `k`th way of turning, the cell's own being the first, and the
    /// functions' overlap.
    pub(super) fn way(&self, k: usize) -> (&Basis, &Matrix) {
        match k {
            0 => (&self.images.basis, &self.overlap),
            k => (&self.others[k - 1].images, &self.others[k - 1].overlap),
        }
    }

    /// The overlap of the `k`th way, to be held no more than once.
    pub(super) fn overlap_of(&self, k: usize) -> Arc<Matrix> {
        if k == 0 { self.overlap.clone() } else { self.others[k - 1].overlap.clone() }
    }

    /// Takes the overlaps of `other`, the same functions' on other grids, for its own.
    pub(super) fn overlaps_as(&mut self, other: &BoxCoulomb) {
        assert!(*self.overlap == *other.overlap && self.others.len() == other.others.len(), "the same functions' overlap");
        self.overlap = other.overlap.clone();
        self.others.iter_mut().zip(&other.others).for_each(|(a, b)| a.overlap = b.overlap.clone());
    }

    pub(super) fn way_cell(&self, k: usize) -> Cell {
        if k == 0 { self.cell } else { self.others[k - 1].cell }
    }

    /// The Poisson grid's batches and how many points it has, and the matrix grid's.
    pub(super) fn grids(&self) -> [(&Batches, usize); 2] {
        [(&self.pbatches, self.pgrid.points.len()), (&self.ebatches, self.egrid.points.len())]
    }

    fn parts<'a>(&'a self, d: &[&'a Matrix]) -> Vec<PartOf<'a>> {
        d.iter().enumerate().map(|(k, d)| {
            let (images, overlap) = self.way(k);
            // D's factor (`linalg::DensityFactor`), once for both grids' passes.
            PartOf { images, overlap, d, factor: DensityFactor::of(d, self.spec.poisson.density_cutoff) }
        }).collect()
    }

    /// The parts' density on the points of `batches`.
    fn density_of_parts(&self, parts: &[PartOf], batches: &Batches, points: usize) -> Vec<f64> {
        parts.iter().map(|s| density_on(s.images, batches, s.d, points, 0.0, self.spec.poisson.density_cutoff).0).reduce(|mut all, more| {
            all.iter_mut().zip(&more).for_each(|(x, y)| *x += y);
            all
        }).expect("a density")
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
        let sum = Octant::new(waves, span, &coef);
        let blocks = pts.len().div_ceil(LANES);
        let parts = parallel_interleaved(blocks, &|it: &mut dyn Iterator<Item = usize>| {
            let mut turns = sum.turns();
            it.map(|b| {
                let here = &pts[b * LANES..((b + 1) * LANES).min(pts.len())];
                // The last block's empty lanes repeat a point.
                (b, sum.at(&std::array::from_fn(|q| here[q.min(here.len() - 1)]), lengths, &mut turns))
            }).collect::<Vec<_>>()
        });
        let mut v = vec![0.0; pts.len()];
        for (b, x) in parts.into_iter().flatten() {
            v[b * LANES..].iter_mut().zip(x).for_each(|(v, x)| *v = x);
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

    /// The density at the Poisson grid's points.
    fn density_of(&self, d: &Matrix) -> Vec<f64> {
        self.density_of_way(0, d)
    }

    /// The density at the Poisson grid's points of the matrix `d` between the `k`th way's
    /// functions.
    pub(super) fn density_of_way(&self, k: usize, d: &Matrix) -> Vec<f64> {
        density_on(self.way(k).0, &self.pbatches, d, self.pgrid.points.len(), 0.0, self.spec.poisson.density_cutoff).0
    }

    /// Each atom's compensated short potential, the compensating Gaussians'
    /// coefficients `kappa[atom][lm]`, and the short charges' second moment
    /// summed over the atoms, from the density at the Poisson grid's points.
    fn solve_of(&self, rho: &[f64]) -> (Vec<Short>, Vec<Vec<f64>>, f64) {
        let ps = self.spec.poisson;
        let nlm = (ps.lmax + 1) * (ps.lmax + 1);
        let n = ps.radial;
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
                let mut second = 0.0;
                for l in 0..=ps.lmax {
                    let (g, tg) = self.gaussian(a, l);
                    for m in 0..2 * l + 1 {
                        let lm = l * l + m;
                        let (_, tf) = radial_solve(l, scale, &proj[lm]);
                        let k = tf / tg;
                        let f: Vec<f64> = proj[lm].iter().zip(&g).map(|(x, y)| x - k * y).collect();
                        if lm == 0 {
                            second = second_moment(scale, &f);
                        }
                        u[lm] = radial_solve(l, scale, &f).0;
                        kappa[lm] = k;
                    }
                }
                // Out to one node past the outermost where the potential can be
                // more than [`SHORT_TAIL`] in any direction (nodes run inwards).
                // It vanishes well inside the outermost node holding any
                // charge, which was the reach before: 15 bohr for 17 on a
                // water's oxygen, 16 for 20 on its hydrogens, and the images in
                // reach go as the cube.
                let most = |j: usize| (0..nlm).map(|lm| u[lm][j].abs() * ((2 * (lm.isqrt()) + 1) as f64 / (4.0 * std::f64::consts::PI)).sqrt()).sum::<f64>();
                let reach = (1..=n).find(|&j| most(j) > SHORT_TAIL).map_or(0.0, |j| radial_node(scale, n, (j - 1).max(1)));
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
        let eb = &self.ebatches;
        if let Some(v) = images::engine().and_then(|e| self.by_engine(&*e, shorts, None)) {
            return v.potential;
        }
        let parts = parallel_interleaved(eb.batches.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            let mut sum = Sum::new(self.spec.poisson.lmax);
            for bi in it {
                let pts = &eb.batches[bi].0;
                let mut v = vec![0.0; pts.len()];
                self.near_images(pts, shorts, |_, short, _, block| {
                    short.sum::<false>(block, &mut sum);
                    for q in 0..block.n {
                        v[block.point[q]] += sum.v[q];
                    }
                });
                out.push((bi, v));
            }
            out
        });
        let mut v = vec![0.0; self.egrid.points.len()];
        for (bi, x) in parts.into_iter().flatten() {
            for (&gi, x) in eb.indices[bi].iter().zip(x) {
                v[gi] = x;
            }
        }
        v
    }

    /// The short potentials at each matrix grid point by `engine`, and with
    /// `weights` (a number a point) what those give through them; both in the
    /// grid's order. Each point's pair with the nearest image of its own atom,
    /// which holds the only large values, is done here in double
    /// ([`super::images`]). `None` where the engine cannot.
    fn by_engine(&self, engine: &dyn ImageEngine, shorts: &[Short], weights: Option<&[f64]>) -> Option<Pulled> {
        let l = self.cell.lengths;
        let order: Vec<usize> = self.ebatches.indices.iter().flatten().copied().collect();
        let points: Vec<[f64; 3]> = order.iter().map(|&i| self.egrid.points[i]).collect();
        let nearest = |atom: usize, p: [f64; 3]| -> [i32; 3] { std::array::from_fn(|e| ((p[e] - self.atoms[atom][e]) / l[e]).round() as i32) };
        let from = |atom: usize, k: [i32; 3], p: [f64; 3]| -> [f64; 3] { std::array::from_fn(|e| p[e] - (self.atoms[atom][e] + k[e] as f64 * l[e])) };
        let distance = |d: [f64; 3]| (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let without: Vec<(usize, [i32; 3])> = order.iter().zip(&points).map(|(&i, p)| (self.egrid.owner[i], nearest(self.egrid.owner[i], *p))).collect();
        // A gradient at another atom's nucleus has no closed form
        // ([`Short::differences`]); the processor has the way round it.
        if weights.is_some() && points.iter().zip(&without).any(|(p, (own, _))| (0..self.atoms.len()).any(|b| b != *own && distance(from(b, nearest(b, *p), *p)) < 1e-6)) {
            return None;
        }
        let atoms: Vec<AtomTable> = shorts.iter().map(|s| AtomTable { centre: s.centre, scale: s.scale, nodes: s.n, u: &s.u, reach: s.reach }).collect();
        let at = Reached { lengths: l, lmax: self.spec.poisson.lmax, points: &points, without: &without, atoms: &atoms };
        let mut got = match weights {
            None => Pulled { potential: engine.potential(&at)?, gradient: Vec::new(), sources: Vec::new() },
            Some(w) => engine.pulled(&at, &order.iter().map(|&i| w[i]).collect::<Vec<f64>>())?,
        };
        // Each point's own.
        let own = parallel_interleaved(shorts.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut sum = Sum::new(self.spec.poisson.lmax);
            it.map(|b| {
                let short = &shorts[b];
                let mut src = vec![0.0; if weights.is_some() { short.u.len() } else { 0 }];
                let mut v = Vec::new();
                let near: Vec<(usize, [f64; 3], f64)> = (0..points.len())
                    .filter(|&p| without[p].0 == b)
                    .map(|p| {
                        let d = from(b, without[p].1, points[p]);
                        (p, d, distance(d))
                    })
                    .filter(|x| x.2 <= short.reach)
                    .collect();
                for near in near.chunks(LANES) {
                    let mut block = Block::new();
                    let mut a = [0.0; LANES];
                    block.n = near.len();
                    for (q, (p, d, r)) in near.iter().enumerate() {
                        (block.point[q], block.r[q]) = (*p, *r);
                        for e in 0..3 {
                            block.d[e][q] = d[e];
                        }
                        a[q] = weights.map_or(0.0, |w| w[order[*p]]);
                    }
                    short.sum::<false>(&block, &mut sum);
                    if weights.is_some() {
                        short.spread(block.n, &a, &mut sum, &mut src);
                    }
                    v.extend((0..block.n).map(|q| (block.point[q], sum.v[q])));
                }
                (b, v, src)
            }).collect::<Vec<_>>()
        });
        for (b, v, src) in own.into_iter().flatten() {
            for (p, v) in v {
                got.potential[p] += v;
            }
            for (x, y) in got.sources.get_mut(b).into_iter().flatten().zip(&src) {
                *x += y;
            }
        }
        let mut potential = vec![0.0; self.egrid.points.len()];
        for (&i, v) in order.iter().zip(&got.potential) {
            potential[i] = *v;
        }
        Some(Pulled { potential, ..got })
    }

    /// Calls `with(atom, short, image centre, block)` until every pair of a
    /// point of `pts` and an image of a short potential that reaches it has been
    /// in one block. The points are a batch, near one another, so an image
    /// out of reach of the box round them is passed over once for all.
    fn near_images<'a>(&self, pts: &[[f64; 3]], shorts: &'a [Short], mut with: impl FnMut(usize, &'a Short, [f64; 3], &Block)) {
        let l = self.cell.lengths;
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in pts {
            for e in 0..3 {
                lo[e] = lo[e].min(p[e]);
                hi[e] = hi[e].max(p[e]);
            }
        }
        for (b, s) in shorts.iter().enumerate() {
            if s.reach == 0.0 {
                continue;
            }
            let from: [i64; 3] = std::array::from_fn(|e| ((lo[e] - s.reach - s.centre[e]) / l[e]).floor() as i64);
            let to: [i64; 3] = std::array::from_fn(|e| ((hi[e] + s.reach - s.centre[e]) / l[e]).ceil() as i64);
            for i in from[0]..=to[0] {
                for j in from[1]..=to[1] {
                    for k in from[2]..=to[2] {
                        let c = [s.centre[0] + i as f64 * l[0], s.centre[1] + j as f64 * l[1], s.centre[2] + k as f64 * l[2]];
                        let gap: f64 = (0..3).map(|e| (lo[e] - c[e]).max(c[e] - hi[e]).max(0.0).powi(2)).sum();
                        if gap > s.reach * s.reach * (1.0 + 1e-9) {
                            continue;
                        }
                        let mut block = Block::new();
                        for (p, y) in pts.iter().enumerate() {
                            let d = [y[0] - c[0], y[1] - c[1], y[2] - c[2]];
                            let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                            if r > s.reach {
                                continue;
                            }
                            let q = block.n;
                            block.point[q] = p;
                            block.r[q] = r;
                            for e in 0..3 {
                                block.d[e][q] = d[e];
                            }
                            block.n += 1;
                            if block.n == LANES {
                                with(b, s, c, &block);
                                block = Block::new();
                            }
                        }
                        if block.n > 0 {
                            with(b, s, c, &block);
                        }
                    }
                }
            }
        }
    }

    /// The Coulomb matrix and energy `1/2 tr(D J)` of the total density `d`
    /// (cell functions), in the box.
    pub fn build(&self, d: &Matrix) -> (Matrix, f64) {
        let (v, constant) = self.potential_of(d);
        let mut j = potential_matrix_sized(&self.images.basis, &self.ebatches, &v, d.n);
        for (x, s) in j.a.iter_mut().zip(&self.overlap.a) {
            *x += constant * s;
        }
        let e = 0.5 * j.dot(d);
        (j, e)
    }

    /// The potential of the total density `d` at the matrix grid's points, less
    /// a constant, and that constant (which a matrix takes times the overlap).
    pub fn potential_of(&self, d: &Matrix) -> (Vec<f64>, f64) {
        self.potential_followed(d, None)
    }

    /// [`BoxCoulomb::potential_of`], the density at the Poisson grid's points through
    /// `follow` if there is one ([`BoxCoulomb::followed_density`]).
    pub(super) fn potential_followed(&self, d: &Matrix, follow: Option<&mut Followed>) -> (Vec<f64>, f64) {
        let clock = std::time::Instant::now();
        let rho = match follow {
            Some(f) => {
                let [rho, ..] = f.density(&self.images.basis, &self.pbatches, self.pgrid.points.len(), d, self.spec.poisson.density_cutoff, false);
                rho
            }
            None => self.density_of(d),
        };
        self.potential_from(&rho, clock.elapsed().as_secs_f64())
    }

    /// [`BoxCoulomb::potential_followed`] of the density at the Poisson grid's points, which
    /// took so many seconds.
    pub(super) fn potential_from(&self, rho: &[f64], density: f64) -> (Vec<f64>, f64) {
        let profile = std::env::var_os("PHYS_PROFILE").is_some();
        let clock = std::time::Instant::now();
        let (shorts, kappa, second) = self.solve_of(rho);
        let solved = clock.elapsed().as_secs_f64();
        let mut v = self.short_potential(&shorts);
        let short = clock.elapsed().as_secs_f64();
        let transform = self.compensation_transform(&kappa);
        let transformed = clock.elapsed().as_secs_f64();
        let smooth = self.reciprocal_potential(&self.waves, self.span, &transform);
        if profile {
            eprintln!("    Coulomb on {} points: density {density:.2} s, radial solves {:.2} s, images {:.2} s, transform {:.2} s, smooth part {:.2} s", v.len(), solved, short - solved, transformed - short, clock.elapsed().as_secs_f64() - transformed);
        }
        for (x, y) in v.iter_mut().zip(&smooth) {
            *x += y;
        }
        // The short charges' real-space sum back into the G != 0 convention.
        (v, 2.0 * std::f64::consts::PI / (3.0 * self.volume()) * second)
    }

    /// The Coulomb matrix on the matrix grid, followed by its changes
    /// ([`super::follow`]), if an engine is installed that can.
    pub(super) fn followed(&self) -> Option<Followed> {
        Followed::new(&self.images.basis, &self.ebatches, self.overlap.n, false).map(Followed::whole_first)
    }

    /// The density at the Poisson grid's points, followed by its changes, if an engine
    /// is installed that makes them: for a grid whose energy does not count.
    pub(super) fn followed_density(&self) -> Option<Followed> {
        self.followed_density_by(&*super::follow::engine()?)
    }

    /// [`BoxCoulomb::followed_density`] by the engine given.
    pub(super) fn followed_density_by(&self, engine: &dyn super::follow::MatrixEngine) -> Option<Followed> {
        engine.makes_densities().then(|| Followed::by(engine, &self.images.basis, &self.pbatches, self.overlap.n, false))?
    }

    /// [`BoxCoulomb::build`], the matrix through `follow`. The density is made whole, for
    /// the energy is taken of it ([`Followed::density`]), by `whole` where that can.
    pub(super) fn build_followed(&self, d: &Matrix, follow: &mut Followed, whole: &mut Whole) -> (Matrix, f64) {
        let clock = std::time::Instant::now();
        let made = whole.density(&self.images.basis, &self.pbatches, self.pgrid.points.len(), d, self.spec.poisson.density_cutoff, false);
        let rho = made.map_or_else(|| self.density_of(d), |[rho, ..]| rho);
        let (v, constant) = self.potential_from(&rho, clock.elapsed().as_secs_f64());
        let half: Vec<f64> = v.iter().zip(&self.egrid.weights).map(|(v, w)| 0.5 * w * v).collect();
        let clock = std::time::Instant::now();
        let mut j = follow.matrix(&self.images.basis, &self.ebatches, d.n, [half, Vec::new(), Vec::new(), Vec::new()], false);
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("    Coulomb's matrix {:.2} s", clock.elapsed().as_secs_f64());
        }
        for (x, s) in j.a.iter_mut().zip(&self.overlap.a) {
            *x += constant * s;
        }
        let e = 0.5 * j.dot(d);
        (j, e)
    }

    /// The cell functions' overlap.
    pub(super) fn overlap(&self) -> &Matrix {
        &self.overlap
    }

    /// The nuclear attraction in the box: the short part analytic over images
    /// (`basis` is the cell's), the nuclei's Gaussians on the matrix grid, and
    /// the short part's constant.
    pub fn nuclear(&self, basis: &Basis) -> Matrix {
        let mut v = self.nuclear_short(basis, 0);
        for (x, y) in v.a.iter_mut().zip(&self.nuclear_smooth_matrix(basis.size, 0).a) {
            *x -= y;
        }
        v
    }

    /// The nuclei's Gaussians' potential on the matrix grid, which attracts.
    pub(super) fn nuclear_smooth(&self) -> &[f64] {
        &self.nuclear_smooth
    }

    /// Its matrix between the functions of the `k`th way of turning.
    pub(super) fn nuclear_smooth_matrix(&self, n: usize, k: usize) -> Matrix {
        let (images, clock) = (self.way(k).0, std::time::Instant::now());
        let slopes = [self.nuclear_smooth.iter().zip(&self.egrid.weights).map(|(v, w)| 0.5 * w * v).collect(), Vec::new(), Vec::new(), Vec::new()];
        let smooth = Whole::default().matrix(images, &self.ebatches, n, &slopes, false).unwrap_or_else(|| potential_matrix_sized(images, &self.ebatches, &self.nuclear_smooth, n));
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("    nuclear attraction on the grid {:.2} s", clock.elapsed().as_secs_f64());
        }
        smooth
    }

    /// [`BoxCoulomb::nuclear`] without what is on the grid, between the functions of the
    /// `k`th way of turning.
    pub(super) fn nuclear_short(&self, basis: &Basis, k: usize) -> Matrix {
        let overlap = self.way(k).1;
        let sigma = self.spec.nuclear_width;
        let clock = std::time::Instant::now();
        let mut v = screened_attraction_in(basis, &self.way_cell(k), &self.atoms, &self.charges, 1.0 / (2.0f64.sqrt() * sigma), self.spec.grid_below);
        assert!(k == 0 || self.diffuse.is_none(), "the hybrid attraction is for functions that repeat");
        if let Some((dimages, dbatches, u)) = &self.diffuse {
            let g = potential_matrix_sized(&dimages.basis, dbatches, u, basis.size);
            for (x, y) in v.a.iter_mut().zip(&g.a) {
                *x += y;
            }
        }
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("    nuclear attraction, analytic {:.2} s", clock.elapsed().as_secs_f64());
        }
        let total: f64 = self.charges.iter().sum();
        let constant = 2.0 * std::f64::consts::PI * sigma * sigma * total / self.volume();
        for k in 0..v.a.len() {
            v.a[k] += constant * overlap.a[k];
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
        self.one_electron_gradient_for(basis, owner, d, w, 0)
    }

    /// [`BoxCoulomb::one_electron_gradient`] for the functions of the `k`th way of turning.
    pub(super) fn one_electron_gradient_for(&self, basis: &Basis, owner: &[usize], d: &Matrix, w: &Matrix, k: usize) -> Vec<[f64; 3]> {
        let sigma = self.spec.nuclear_width;
        let total: f64 = self.charges.iter().sum();
        let constant = 2.0 * std::f64::consts::PI * sigma * sigma * total / self.volume();
        let mut weighted = w.clone();
        for (x, y) in weighted.a.iter_mut().zip(&d.a) {
            *x -= constant * y;
        }
        let omega = 1.0 / (2.0f64.sqrt() * sigma);
        let mut g = one_electron_gradient_in(basis, &self.way_cell(k), &self.atoms, &self.charges, omega, self.spec.grid_below, owner, d, &weighted);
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
        let shares = Partition::new(&cell, &self.atoms);
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; na];
            let mut working = Working::default();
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
                let (phi_all, gr) = dbatches.by_point(&dimages.basis, bi, true);
                let mut x = vec![0.0; k];
                for (p, y) in pts.iter().enumerate() {
                    let gi = dbatches.indices[bi][p];
                    let (w, raw, own) = (egrid.weights[gi], egrid.raw[gi], egrid.owner[gi]);
                    let phi = &phi_all[p * k..(p + 1) * k];
                    for i in 0..k {
                        x[i] = (0..k).map(|j| sub[i * k + j] * phi[j]).sum();
                    }
                    let rho: f64 = (0..k).map(|i| phi[i] * x[i]).sum();
                    let grho: [f64; 3] = [0, 1, 2].map(|e| 2.0 * (0..k).map(|i| gr[e][p * k + i] * x[i]).sum::<f64>());
                    let uu = u[gi];
                    for i in 0..k {
                        let atom = fowner[funcs[i]];
                        for e in 0..3 {
                            g[atom][e] -= 2.0 * w * uu * gr[e][p * k + i] * x[i];
                        }
                    }
                    for e in 0..3 {
                        g[own][e] += w * uu * grho[e];
                    }
                    shares.add_gradient(own, *y, raw * uu * rho, &mut working, &mut g);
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
        self.gradient_with(basis, d, owner, images::engine().as_deref())
    }

    /// [`BoxCoulomb::gradient`], the sums over images by `engine` if there is one
    /// that can.
    fn gradient_with(&self, basis: &Basis, d: &Matrix, owner: &[usize], engine: Option<&dyn ImageEngine>) -> Vec<[f64; 3]> {
        let (mut g, k_constant) = self.gradient_but_overlap_with(basis, d, owner, engine, force_engine().as_deref());
        // The constant's overlap moving: + K/2 tr(D dS).
        let mut w = d.clone();
        for x in w.a.iter_mut() {
            *x *= -0.5 * k_constant;
        }
        let gs = one_electron_gradient_in(basis, &self.cell, &[], &[], 1.0, 0.0, owner, &Matrix::zeros(d.n), &w);
        for (a, b) in g.iter_mut().zip(&gs) {
            for e in 0..3 {
                a[e] += b[e];
            }
        }
        g
    }

    /// [`BoxCoulomb::gradient`] but for its last term, `K / 2 tr(D dS)`, and that
    /// `K`: who has an overlap derivative to take anyway, against the
    /// energy-weighted density `W`, takes both at once with `W - K / 2 D` (two
    /// passes over every pair of shells and its images were one too many).
    pub fn gradient_but_overlap(&self, basis: &Basis, d: &Matrix, owner: &[usize]) -> (Vec<[f64; 3]>, f64) {
        self.gradient_but_overlap_with(basis, d, owner, images::engine().as_deref(), force_engine().as_deref())
    }

    /// [`BoxCoulomb::gradient_but_overlap`], the sums over images by `engine`, and
    /// the functions on the grids by `forces`, in a thread of its own beside the
    /// processor's share of the work ([`Beside`]).
    fn gradient_but_overlap_with(&self, basis: &Basis, d: &Matrix, owner: &[usize], engine: Option<&dyn ImageEngine>, forces: Option<&dyn ForceEngine>) -> (Vec<[f64; 3]>, f64) {
        self.gradient_of_parts(basis, &self.parts(&[d]), owner, engine, forces)
    }

    /// [`BoxCoulomb::gradient_but_overlap`] of a density in parts, one matrix for each way
    /// of turning, its weight in it.
    pub(super) fn gradient_but_overlap_for(&self, basis: &Basis, d: &[&Matrix], owner: &[usize]) -> (Vec<[f64; 3]>, f64) {
        self.gradient_of_parts(basis, &self.parts(d), owner, images::engine().as_deref(), force_engine().as_deref())
    }

    fn gradient_of_parts(&self, basis: &Basis, parts: &[PartOf], owner: &[usize], engine: Option<&dyn ImageEngine>, forces: Option<&dyn ForceEngine>) -> (Vec<[f64; 3]>, f64) {
        #[cfg(not(target_arch = "wasm32"))]
        if let Some(forces) = forces.filter(|_| parts.iter().all(|s| s.factor.is_some())) {
            let ls: Vec<(&Basis, Vec<f64>, usize)> = parts.iter().map(|s| (s.images, s.factor.as_ref().expect("looked at"), s.d.n)).map(|(b, f, n)| (b, columns(f, n), f.r)).collect();
            return std::thread::scope(|scope| {
                let (beside, served) = Beside::new();
                let ls = &ls;
                scope.spawn(move || served.serve(forces, parts[0].d.n, ls, self.grids()));
                self.gradient_passes(basis, parts, owner, engine, Some(&beside))
            });
        }
        #[cfg(target_arch = "wasm32")]
        let _ = forces;
        self.gradient_passes(basis, parts, owner, engine, None)
    }

    fn gradient_passes(&self, basis: &Basis, parts: &[PartOf], owner: &[usize], engine: Option<&dyn ImageEngine>, beside: Option<&Beside>) -> (Vec<[f64; 3]>, f64) {
        let mut laps = Laps::new();
        let n = parts[0].d.n;
        let na = self.atoms.len();
        let ps = self.spec.poisson;
        let lmax = ps.lmax;
        let nlm = (lmax + 1) * (lmax + 1);
        let nr = ps.radial;
        let cell = self.cell;
        let pi = std::f64::consts::PI;
        let volume = self.volume();
        // Of the shells' places and the functions they stand for, which every way of turning shares.
        let ib = &self.images.basis;
        let mut fowner = vec![0usize; n];
        for (is, sh) in basis.shells.iter().enumerate() {
            for k in 0..sh.size() {
                fowner[basis.offsets[is] + k] = owner[is];
            }
        }
        // The electrons' potential itself is summed below, in the same pass as
        // its gradient.
        let by_card = |grid: usize| beside.and_then(|b| b.density[grid].recv().ok().flatten());
        let prho = by_card(POISSON);
        laps.lap("the density on the Poisson grid by an engine", prho.is_some());
        let (shorts, kappa, second) = match &prho {
            Some(rho) => self.solve_of(rho),
            None => self.solve_of(&self.density_of_parts(parts, &self.pbatches, self.pgrid.points.len())),
        };
        laps.lap("the potential", true);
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
        // Both sets are every vector up to a length, so one holds the other, and
        // one sum over it serves both: the gradient wants the two potentials
        // together, and the nuclei's own value at each point is kept
        // (`nuclear_smooth`, less its factor of two). The weights' structure
        // factor is one thing, on whichever vectors it is asked for.
        let (every, span) = if self.nuclear_waves.len() > self.waves.len() { (&self.nuclear_waves, self.nuclear_span) } else { (&self.waves, self.span) };
        let (at_waves, at_nuclear) = (places(&self.waves, every), places(&self.nuclear_waves, every));
        let mut coef = vec![[0.0; 2]; every.len()];
        for (c, &i) in total_coef.iter().zip(&at_waves) {
            coef[i][0] += c[0];
            coef[i][1] += c[1];
        }
        for ((w, nu), &i) in self.nuclear_waves.iter().zip(&nuclear).zip(&at_nuclear) {
            let f = scale / (w.norm * w.norm);
            coef[i][0] -= 2.0 * nu[0] * f;
            coef[i][1] -= 2.0 * nu[1] * f;
        }
        let nw = self.waves.len();
        let new = every.len();
        let shares = Partition::new(&cell, &self.atoms);
        let smooth_series = Series::new(every, &coef);
        // `X = D phi`, by function, and the density at each point.
        let part_fields = |s: &PartOf, batches: &Batches, bi: usize, pts: &[[f64; 3]]| -> (Vec<f64>, Vec<f64>) {
            let (d, factor) = (s.d, s.factor.as_ref());
            let (_, _, funcs, shells) = &batches.batches[bi];
            let shells = &shells.all();
            let k = funcs.len();
            let np = pts.len();
            let mut phi = vec![0.0; np * k];
            values::over_points(s.images, shells, batches.slots_of(bi), pts, &mut phi, None);
            let mut by_point = vec![0.0; np * k];
            transpose(&phi, k, np, &mut by_point);
            if let Some(f) = factor.filter(|f| f.fits(k)) {
                let ls = f.rows(funcs);
                let p = f.project(&by_point, np, &ls);
                // `X` in the room `phi` is done with.
                product_nt(&ls, &p, k, np, f.r, &mut phi);
                return (phi, f.rho(&p, np));
            }
            let mut sub = vec![0.0; k * k];
            for (i, &fi) in funcs.iter().enumerate() {
                for (j, &fj) in funcs.iter().enumerate() {
                    sub[i * k + j] = d.a[fi * n + fj];
                }
            }
            let mut x = vec![0.0; np * k];
            product_nt(&sub, &by_point, k, np, k, &mut x);
            let mut rho = vec![0.0; np];
            for i in 0..k {
                for ((r, a), b) in rho.iter_mut().zip(&phi[i * np..(i + 1) * np]).zip(&x[i * np..(i + 1) * np]) {
                    *r += a * b;
                }
            }
            (x, rho)
        };
        // Every part's `X`, and the density they make together.
        let batch_fields = |batches: &Batches, bi: usize, pts: &[[f64; 3]]| -> (Vec<Vec<f64>>, Vec<f64>) {
            let (mut xs, mut rho) = (Vec::with_capacity(parts.len()), Vec::new());
            for s in parts {
                let (x, more) = part_fields(s, batches, bi, pts);
                xs.push(x);
                if rho.is_empty() {
                    rho = more;
                } else {
                    rho.iter_mut().zip(&more).for_each(|(a, b): (&mut f64, &f64)| *a += b);
                }
            }
            (xs, rho)
        };
        // The density's gradient against a weight `t` at each point: each
        // function moving with its atom, and each point with its own, `at`
        // giving the atom. `x` is `batch_fields`', and is used up. The functions'
        // gradients are contracted as they are made
        // ([`values::slopes_against`]): kept, for a thousand functions at each
        // point, they were most of what making and reading them cost.
        let pull = |g: &mut [[f64; 3]], batches: &Batches, bi: usize, pts: &[[f64; 3]], xs: Vec<Vec<f64>>, t: &[f64], at: &dyn Fn(usize) -> usize| for (s, mut x) in parts.iter().zip(xs) {
            let np = t.len();
            let shells = &batches.batches[bi].3.all();
            for row in x.chunks_exact_mut(np) {
                for (x, t) in row.iter_mut().zip(t) {
                    *x *= 2.0 * t;
                }
            }
            let mut points = [vec![0.0; np], vec![0.0; np], vec![0.0; np]];
            let [px, py, pz] = &mut points;
            let mut moved = |i: usize, v: [f64; 3]| {
                let to = &mut g[fowner[self.images.cell_function[ib.offsets[shells[i]]]]];
                for e in 0..3 {
                    to[e] -= v[e];
                }
            };
            values::slopes_against(s.images, shells, batches.slots_of(bi), pts, &x, &mut moved, [px, py, pz]);
            for p in 0..np {
                let to = &mut g[at(p)];
                for e in 0..3 {
                    to[e] += points[e][p];
                }
            }
        };
        let egrid = &self.egrid;
        let eb = &self.ebatches;
        // The images' sums by an engine, if there is one: it wants every point's
        // weight beforehand, which costs the density once more.
        let erho = by_card(MATRIX);
        laps.lap("the density on the matrix grid by an engine", erho.is_some());
        let pulled = engine.and_then(|e| {
            let made: Vec<f64>;
            let rho = match &erho {
                Some(rho) => rho,
                None => {
                    made = self.density_of_parts(parts, eb, egrid.points.len());
                    &made
                }
            };
            let a: Vec<f64> = egrid.weights.iter().zip(rho).map(|(w, r)| 0.5 * w * r).collect();
            self.by_engine(e, &shorts, Some(&a))
        });
        laps.lap("the images' sums by an engine", pulled.is_some());
        // A grid's functions moving: an engine's answer to the weights `t`, or, where
        // it declines, the pass made here.
        let moved = |g: &mut [[f64; 3]], grid: usize, batches: &Batches, t: &[f64], at: &(dyn Fn(usize) -> usize + Sync)| {
            if let Some((sums, points)) = beside.and_then(|b| b.moved[grid].recv().ok().flatten()) {
                for (i, v) in sums.iter().enumerate() {
                    (0..3).for_each(|e| g[fowner[i]][e] -= v[e]);
                }
                for i in 0..t.len() {
                    (0..3).for_each(|e| g[at(i)][e] += points[e][i]);
                }
                return;
            }
            for part in parallel_interleaved(batches.batches.len(), &|idx: &mut dyn Iterator<Item = usize>| {
                let mut g = vec![[0.0; 3]; na];
                for (bi, piece) in idx.flat_map(|bi| batches.pieces(bi)) {
                    if batches.batches[bi].2.is_empty() {
                        continue;
                    }
                    let (pts, of) = (&batches.batches[bi].0[piece.clone()], &batches.indices[bi][piece]);
                    let (x, _) = batch_fields(batches, bi, pts);
                    // `pull` doubles its weights itself.
                    let t: Vec<f64> = of.iter().map(|&i| 0.5 * t[i]).collect();
                    pull(&mut g, batches, bi, pts, x, &t, &|p| at(of[p]));
                }
                g
            }) {
                for (a, b) in g.iter_mut().zip(&part) {
                    (0..3).for_each(|e| a[e] += b[e]);
                }
            }
        };
        // The matrix grid: the explicit terms, the adjoint sources at the
        // short potentials' nodes, and the weights' structure factor.
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; na];
            // Node-major, `src[b][j * nlm + lm]`: each point adds into four
            // neighbouring nodes for every `lm`, so the four rows are
            // contiguous (lm-major, as the merge below keeps it, they were
            // 4 nlm scattered lines per point).
            let mut src = vec![vec![0.0; (nr + 2) * nlm]; na];
            let mut structure = [vec![0.0; new], vec![0.0; new]];
            let mut sum = Sum::new(lmax);
            let mut phases = Phases::new(span);
            let mut hb = Harmonics::new(lmax);
            let mut yb = vec![0.0; nlm];
            // The functions' weights, for an engine to move them by.
            let mut ts: Vec<(usize, f64)> = Vec::new();
            // The points whose shares move, all done together after.
            let mut moving: Vec<Moved> = Vec::new();
            let mut spent = Spent::new();
            for (bi, piece) in idx.flat_map(|bi| eb.pieces(bi)) {
                let (pts, _, funcs, _) = &eb.batches[bi];
                if funcs.is_empty() {
                    continue;
                }
                let (pts, of) = (&pts[piece.clone()], &eb.indices[bi][piece]);
                let np = pts.len();
                spent.from();
                let (x, rho) = match &erho {
                    Some(rho) => (Vec::new(), of.iter().map(|&i| rho[i]).collect()),
                    None => batch_fields(eb, bi, pts),
                };
                spent.on(Part::Fields);
                let a: Vec<f64> = (0..np).map(|p| 0.5 * egrid.weights[of[p]] * rho[p]).collect();
                let mut v = pulled.as_ref().map_or_else(|| vec![0.0; np], |x| of.iter().map(|&i| x.potential[i]).collect());
                // The short potentials, every image in reach.
                self.near_images(pts, if pulled.is_some() { &[] } else { &shorts[..] }, |b, sh, c, block| {
                    let mut weight = [0.0; LANES];
                    let mut others = false;
                    for q in 0..block.n {
                        weight[q] = a[block.point[q]];
                        others |= egrid.owner[of[block.point[q]]] != b;
                    }
                    if others { sh.sum::<true>(block, &mut sum) } else { sh.sum::<false>(block, &mut sum) }
                    sh.spread(block.n, &weight, &mut sum, &mut src[b]);
                    for q in 0..block.n {
                        let p = block.point[q];
                        v[p] += sum.v[q];
                        // The expansion moving relative to the point (none for
                        // the point's own atom's images, which move with it).
                        let own = egrid.owner[of[p]];
                        if own == b || weight[q] == 0.0 {
                            continue;
                        }
                        let gv = if sum.singular[q] { sh.differences(pts[p], c, &mut hb, &mut yb) } else { [sum.grad[0][q], sum.grad[1][q], sum.grad[2][q]] };
                        for e in 0..3 {
                            g[own][e] += weight[q] * gv[e];
                            g[b][e] -= weight[q] * gv[e];
                        }
                    }
                });
                spent.on(Part::Images);
                let mut t = vec![0.0; np];
                for (p, y) in pts.iter().enumerate() {
                    if a[p] == 0.0 {
                        continue;
                    }
                    let gi = of[p];
                    let own = egrid.owner[gi];
                    // The smooth potential: the point moving, and the weights'
                    // structure factor for the centres and the adjoint.
                    phases.at(*y, cell.lengths);
                    let (both, slope) = smooth_series.sum::<true>(&phases, a[p], &mut structure);
                    for e in 0..3 {
                        g[own][e] += a[p] * slope[e];
                    }
                    spent.on(Part::Reciprocal);
                    // `both` is the electrons' smooth potential less twice the
                    // nuclei's.
                    let u = 0.5 * (v[p] + both);
                    t[p] = egrid.weights[gi] * u;
                    moving.push(Moved { owner: own, at: *y, weight: egrid.raw[gi] * u * rho[p] });
                }
                if erho.is_some() {
                    ts.extend(of.iter().copied().zip(t));
                } else {
                    pull(&mut g, eb, bi, pts, x, &t, &|p| egrid.owner[of[p]]);
                }
                spent.on(Part::Pull);
            }
            let together = |s: [Vec<f64>; 2]| -> Vec<[f64; 2]> { s[0].iter().zip(&s[1]).map(|(a, b)| [*a, *b]).collect() };
            (g, src, together(structure), ts, moving, spent)
        };
        let mut g = vec![[0.0; 3]; na];
        let mut src = vec![vec![vec![0.0; nr + 2]; nlm]; na];
        let mut structure = vec![[0.0; 2]; new];
        let mut weights = vec![0.0; if erho.is_some() { egrid.points.len() } else { 0 }];
        let mut spent = Spent::new();
        let summed = parallel_interleaved(eb.batches.len(), &job);
        laps.lap("the matrix grid's points", true);
        let mut moving = Vec::new();
        for (pg, psrc, pst, ts, some, s) in summed {
            moving.extend(some);
            spent.add(&s);
            // Twice, as `pull` has it: a density is two functions.
            ts.into_iter().for_each(|(i, t)| weights[i] = 2.0 * t);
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
        }
        if let Some(p) = &pulled {
            for b in 0..na {
                for e in 0..3 {
                    g[b][e] += p.gradient[b][e];
                }
                for (row, from) in p.sources[b].chunks_exact(nlm).enumerate() {
                    for (lm, x) in from.iter().enumerate() {
                        src[b][lm][row] += x;
                    }
                }
            }
        }
        if let Some(b) = beside.filter(|_| erho.is_some()) {
            b.send(MATRIX, &weights);
        }
        laps.lap("its merging", true);
        added(&mut g, &shares.moved(&moving));
        laps.lap("its points' shares moving", true);
        // The nuclei's Gaussians' centres moving: their transform is
        // -2 Z_b exp(-G^2 s_n^2 / 2) e^{-iGR_b} against the weights' S(G).
        for (w, &i) in self.nuclear_waves.iter().zip(&at_nuclear) {
            let st = structure[i];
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
        let summed = parallel_interleaved(nw, &|it: &mut dyn Iterator<Item = usize>| {
            let mut gr = vec![[0.0; 3]; na];
            let mut adj = vec![vec![0.0; nlm]; na];
            let mut h = Harmonics::new(lmax);
            let mut y = vec![0.0; nlm];
            for wi in it {
                let w = &self.waves[wi];
                h.at([w.g[0] / w.norm, w.g[1] / w.norm, w.g[2] / w.norm], &mut y);
                let radial = self.transform_radial(w.norm);
                let f = scale / (w.norm * w.norm);
                let st = structure[at_waves[wi]];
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
        for (pg, pa) in summed {
            for b in 0..na {
                for e in 0..3 {
                    g[b][e] += pg[b][e];
                }
                for lm in 0..nlm {
                    adj_kappa[b][lm] += pa[b][lm];
                }
            }
        }
        laps.lap("the sums over reciprocal vectors", true);
        // The constant: 1/2 K tr(D S), K = (2 pi / 3 Omega) sum M2.
        let count = parts.iter().map(|s| s.d.dot(s.overlap)).sum::<f64>();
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
        laps.lap("the chain back to the Poisson grid", true);
        // The Poisson grid: c_q d(share rho)(x_q), c_q = wa sum_lm adj Y_lm.
        let pb = &self.pbatches;
        let pjob = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; na];
            let mut ts: Vec<(usize, f64)> = Vec::new();
            // The points whose shares move, all done together after.
            let mut moving: Vec<Moved> = Vec::new();
            let mut spent = Spent::new();
            for (bi, piece) in idx.flat_map(|bi| pb.pieces(bi)) {
                let (pts, _, funcs, _) = &pb.batches[bi];
                if funcs.is_empty() {
                    continue;
                }
                let (pts, of) = (&pts[piece.clone()], &pb.indices[bi][piece]);
                spent.from();
                let (x, rho) = match &prho {
                    Some(rho) => (Vec::new(), of.iter().map(|&i| rho[i]).collect()),
                    None => batch_fields(pb, bi, pts),
                };
                spent.on(Part::Fields);
                let mut t = vec![0.0; pts.len()];
                for (p, y) in pts.iter().enumerate() {
                    let (atom, shell, wa, dir, share) = self.layout[of[p]];
                    let c: f64 = wa * adj[atom][shell].iter().zip(&self.harmonics[dir]).map(|(a, h)| a * h).sum::<f64>();
                    if c == 0.0 {
                        continue;
                    }
                    t[p] = c * share;
                    moving.push(Moved { owner: atom, at: *y, weight: c * rho[p] });
                }
                if prho.is_some() {
                    ts.extend(of.iter().copied().zip(t));
                } else {
                    pull(&mut g, pb, bi, pts, x, &t, &|p| self.layout[of[p]].0);
                }
                spent.on(Part::Pull);
            }
            (g, ts, moving, spent)
        };
        let mut pweights = vec![0.0; if prho.is_some() { self.pgrid.points.len() } else { 0 }];
        let mut pspent = Spent::new();
        let mut moving = Vec::new();
        for (part, ts, some, s) in parallel_interleaved(pb.batches.len(), &pjob) {
            moving.extend(some);
            pspent.add(&s);
            ts.into_iter().for_each(|(i, t)| pweights[i] = 2.0 * t);
            for (a, b) in g.iter_mut().zip(&part) {
                for e in 0..3 {
                    a[e] += b[e];
                }
            }
        }
        laps.lap("the Poisson grid's points", true);
        if let Some(b) = beside.filter(|_| prho.is_some()) {
            b.send(POISSON, &pweights);
        }
        added(&mut g, &shares.moved(&moving));
        laps.lap("its points' shares moving", true);
        if erho.is_some() {
            moved(&mut g, MATRIX, eb, &weights, &|i| egrid.owner[i]);
        }
        laps.lap("the matrix grid's functions moving, waited for", erho.is_some());
        if prho.is_some() {
            moved(&mut g, POISSON, pb, &pweights, &|i| self.layout[i].0);
        }
        laps.lap("the Poisson grid's functions moving, waited for", prho.is_some());
        spent.say("the matrix grid");
        pspent.say("the Poisson grid");
        (g, k_constant)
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

/// The shell pairs `a <= b`, those on the same two centres together: they meet
/// the same images of the second centre and the same nuclei round them.
fn pairs_by_centres(basis: &Basis) -> Vec<Vec<(usize, usize)>> {
    let shells = &basis.shells;
    let mut centres: Vec<[u64; 3]> = Vec::new();
    let on: Vec<usize> = shells.iter().map(|s| {
        let c = s.centre.map(f64::to_bits);
        centres.iter().position(|x| *x == c).unwrap_or_else(|| {
            centres.push(c);
            centres.len() - 1
        })
    }).collect();
    let nc = centres.len();
    let mut groups = vec![Vec::new(); nc * nc];
    for a in 0..shells.len() {
        for b in a..shells.len() {
            groups[on[a] * nc + on[b]].push((a, b));
        }
    }
    groups.retain(|g| !g.is_empty());
    // Largest first, so that threads taking them in turn share them evenly.
    groups.sort_by_key(|g| std::cmp::Reverse(g.len()));
    groups
}

/// For every image of a group's second centre that any of its shell pairs
/// reaches: `with(nuclei, which, pairs)`, the images of the nuclei that the
/// screened attraction of any of those pairs can reach, which nucleus each is
/// of, and the pairs `(a, b, b's image)` themselves. A pair's own primitives
/// then pick from the nuclei those in their own reach. `more` is how many
/// orders beyond the pair's angular momenta its tables go.
#[allow(clippy::too_many_arguments)]
fn around_images(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, r_screen: f64, more: usize, group: &[(usize, usize)], with: &mut dyn FnMut(&[(f64, [f64; 3])], &[usize], &[(usize, usize, super::super::basis::Shell)])) {
    let shells = &basis.shells;
    let least = |s: &super::super::basis::Shell| s.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
    // Each pair's own reach, and how far its most diffuse product's attraction
    // carries.
    let reaches: Vec<(f64, f64)> = group.iter().map(|&(a, b)| {
        let (a, b) = (&shells[a], &shells[b]);
        (periodic::reach(a, b), screened_reach(least(a) + least(b), omega, a.l + b.l + more, r_screen))
    }).collect();
    let (x, y) = (shells[group[0].0].centre, shells[group[0].1].centre);
    let dd = [y[0] - x[0], y[1] - x[1], y[2] - x[2]];
    let widest = reaches.iter().map(|r| r.0).fold(0.0, f64::max);
    for t in cell.images_within(dd, widest) {
        let apart = [dd[0] + t[0], dd[1] + t[1], dd[2] + t[2]];
        let d2 = apart[0] * apart[0] + apart[1] * apart[1] + apart[2] * apart[2];
        let mut here = Vec::new();
        let mut furthest = 0.0f64;
        for (&(a, b), r) in group.iter().zip(&reaches) {
            if d2 <= r.0 * r.0 {
                let mut moved = shells[b].clone();
                for e in 0..3 {
                    moved.centre[e] += t[e];
                }
                here.push((a, b, moved));
                furthest = furthest.max(r.1);
            }
        }
        if here.is_empty() {
            continue;
        }
        let mid = [x[0] + 0.5 * apart[0], x[1] + 0.5 * apart[1], x[2] + 0.5 * apart[2]];
        let (mut nuclei, mut which) = (Vec::new(), Vec::new());
        for (c, (z, x)) in charges.iter().zip(atoms).enumerate() {
            for s in cell.images_within([x[0] - mid[0], x[1] - mid[1], x[2] - mid[2]], 0.5 * d2.sqrt() + furthest) {
                nuclei.push((*z, [x[0] + s[0], x[1] + s[1], x[2] + s[2]]));
                which.push(c);
            }
        }
        with(&nuclei, &which, &here);
    }
}

/// [`BoxCoulomb::one_electron_gradient`]'s sum ([`primitives::gradient`]).
#[allow(clippy::too_many_arguments)]
pub fn one_electron_gradient_in(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, skip_below: f64, owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
    primitives::gradient(basis, cell, atoms, charges, omega, ERFC_REACH / omega, skip_below, owner, d, w)
}

/// The screened attraction in the box ([`primitives::screened_attraction`]).
fn screened_attraction_in(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, skip_below: f64) -> Matrix {
    primitives::screened_attraction(basis, cell, atoms, charges, omega, ERFC_REACH / omega, skip_below)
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
pub fn one_electron_gradient_by_shells(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, skip_below: f64, owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
    let n = basis.size;
    let shells = &basis.shells;
    let groups = pairs_by_centres(basis);
    let r_screen = ERFC_REACH / omega;
    // With no charges (the overlap alone) the atoms are the shells' owners.
    let na = atoms.len().max(owner.iter().max().map_or(0, |m| m + 1));
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut g = vec![[0.0; 3]; na];
        for group in idx.map(|i| &groups[i]) {
            let (oa, ob) = (owner[group[0].0], owner[group[0].1]);
            around_images(basis, cell, atoms, charges, omega, r_screen, 1, group, &mut |nuclei, which, here| {
                let mut pull = vec![[0.0; 3]; nuclei.len()];
                let mut sum = [0.0; 3];
                for (ia, ib, moved) in here {
                    // A pair met once stands for both orders.
                    let twice = if ia == ib { 1.0 } else { 2.0 };
                    let block = |m: &Matrix| -> Vec<f64> {
                        let (sa, sb) = (shells[*ia].size(), shells[*ib].size());
                        (0..sa).flat_map(|ka| (0..sb).map(move |kb| (ka, kb))).map(|(ka, kb)| twice * m.a[(basis.offsets[*ia] + ka) * n + basis.offsets[*ib] + kb]).collect()
                    };
                    // `bra` is twice a's centre's derivative of D_ab H_ab (it
                    // counted the ket's too); `pull` is each nucleus's, once.
                    let bra = one_electron_pair_gradient(&shells[*ia], moved, nuclei, Some(omega), r_screen, skip_below, &block(d), &block(w), true, &mut pull);
                    for k in 0..3 {
                        sum[k] += 0.5 * bra[k];
                    }
                }
                for k in 0..3 {
                    g[oa][k] += sum[k];
                    g[ob][k] -= sum[k];
                }
                for (c, p) in which.iter().zip(&pull) {
                    for k in 0..3 {
                        g[*c][k] += p[k];
                        g[ob][k] -= p[k];
                    }
                }
            });
        }
        g
    };
    let mut g = vec![[0.0; 3]; na];
    for part in parallel_interleaved(groups.len(), &job) {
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
pub fn screened_attraction_by_shells(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, skip_below: f64) -> Matrix {
    let n = basis.size;
    let shells = &basis.shells;
    let groups = pairs_by_centres(basis);
    let r_screen = ERFC_REACH / omega;
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        for group in idx.map(|i| &groups[i]) {
            let mut blocks: std::collections::BTreeMap<(usize, usize), Vec<f64>> = std::collections::BTreeMap::new();
            around_images(basis, cell, atoms, charges, omega, r_screen, 0, group, &mut |nuclei, _, here| {
                for (ia, ib, moved) in here {
                    let block = nuclear_screened_block(&shells[*ia], moved, nuclei, omega, r_screen, skip_below);
                    match blocks.entry((*ia, *ib)) {
                        std::collections::btree_map::Entry::Vacant(e) => {
                            e.insert(block);
                        }
                        std::collections::btree_map::Entry::Occupied(mut e) => {
                            for (x, y) in e.get_mut().iter_mut().zip(&block) {
                                *x += y;
                            }
                        }
                    }
                }
            });
            out.extend(blocks.into_iter().map(|((ia, ib), block)| (ia, ib, block)));
        }
        out
    };
    let mut v = Matrix::zeros(n);
    for part in parallel_interleaved(groups.len(), &job) {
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

    /// [`ImageEngine`] written out plainly in double: every image of every atom, one
    /// point at a time, gradients by differences.
    struct Plain;

    impl Plain {
        /// `with(point, atom, separation)` for every pair that counts.
        fn pairs(at: &Reached, mut with: impl FnMut(usize, usize, [f64; 3])) {
            for (p, x) in at.points.iter().enumerate() {
                for (b, a) in at.atoms.iter().enumerate() {
                    let n = at.lengths.map(|l| ((a.reach + 30.0) / l) as i32 + 1);
                    for i in -n[0]..=n[0] {
                        for j in -n[1]..=n[1] {
                            for k in -n[2]..=n[2] {
                                let k = [i, j, k];
                                if at.without[p] != (b, k) {
                                    with(p, b, std::array::from_fn(|e| x[e] - a.centre[e] - k[e] as f64 * at.lengths[e]));
                                }
                            }
                        }
                    }
                }
            }
        }

        fn table(at: &Reached, b: usize) -> Short {
            let a = &at.atoms[b];
            Short { centre: a.centre, scale: a.scale, n: a.nodes, nlm: (at.lmax + 1).pow(2), u: a.u.to_vec(), reach: a.reach }
        }

        fn value(s: &Short, lmax: usize, d: [f64; 3]) -> f64 {
            let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            if r > s.reach { 0.0 } else { s.at(r, &super::super::poisson::real_harmonics(lmax, d.map(|x| x / r))) }
        }
    }

    impl ImageEngine for Plain {
        fn potential(&self, at: &Reached) -> Option<Vec<f64>> {
            let tables: Vec<Short> = (0..at.atoms.len()).map(|b| Plain::table(at, b)).collect();
            let mut v = vec![0.0; at.points.len()];
            Plain::pairs(at, |p, b, d| v[p] += Plain::value(&tables[b], at.lmax, d));
            Some(v)
        }

        fn pulled(&self, at: &Reached, weights: &[f64]) -> Option<Pulled> {
            let tables: Vec<Short> = (0..at.atoms.len()).map(|b| Plain::table(at, b)).collect();
            let nlm = (at.lmax + 1).pow(2);
            let mut out = Pulled { potential: self.potential(at)?, gradient: vec![[0.0; 3]; tables.len()], sources: tables.iter().map(|t| vec![0.0; t.u.len()]).collect() };
            Plain::pairs(at, |p, b, d| {
                let (s, own) = (&tables[b], at.without[p].0);
                let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
                if r > s.reach {
                    return;
                }
                // What a unit in each node and harmonic would give: linear in U.
                let y = super::super::poisson::real_harmonics(at.lmax, d.map(|x| x / r));
                let t = ((r - s.scale) / (r + s.scale)).acos() * (s.n + 1) as f64 / std::f64::consts::PI;
                let j0 = (t.floor() as isize - 1).clamp(0, s.n as isize - 2) as usize;
                for a in 0..4 {
                    let w: f64 = (0..4).filter(|&b| b != a).map(|b| (t - (j0 + b) as f64) / (a as f64 - b as f64)).product();
                    for lm in 0..nlm {
                        out.sources[b][(j0 + a) * nlm + lm] += weights[p] * w * y[lm];
                    }
                }
                if own != b {
                    for e in 0..3 {
                        let (mut up, mut down) = (d, d);
                        up[e] += 1e-5;
                        down[e] -= 1e-5;
                        let slope = (Plain::value(s, at.lmax, up) - Plain::value(s, at.lmax, down)) / 2e-5;
                        out.gradient[own][e] += weights[p] * slope;
                        out.gradient[b][e] -= weights[p] * slope;
                    }
                }
            });
            Some(out)
        }

        fn name(&self) -> &str {
            "plain"
        }
    }

    /// What an engine is asked for is what the processor does: the potentials, and
    /// the whole electrostatic gradient, with [`Plain`]'s sums in their place. Three
    /// atoms in a cell small enough that each has images in reach on every side,
    /// one of them outside the cell. The gradient is to the differences' accuracy
    /// (measured 1e-9).
    #[test]
    fn an_engine_is_asked_for_what_the_processor_does() {
        let atoms = [([0.4, 0.5, 0.6], 1.0), ([0.4, 1.9, 1.7], 0.6), ([-0.3, -0.9, 1.7], 0.6)];
        let mut shells = Vec::new();
        for (x, _) in &atoms {
            for a in [0.5, 1.8] {
                shells.push(super::super::super::basis::Shell::primitive(*x, 0, a));
            }
            shells.push(super::super::super::basis::Shell::primitive(*x, 1, 0.8));
        }
        let basis = Basis::new(shells);
        let owner: Vec<usize> = (0..9).map(|i| i / 3).collect();
        let cell = Cell::of([7.0, 8.0, 7.5]);
        let grid = periodic::grid(&cell, &atoms, 8, 4, true);
        let spec = BoxSpec::new(PoissonSpec { radial: 24, theta: 6, lmax: 4, matrix_radial: 8, ..PoissonSpec::default() }, 1.0);
        let c = BoxCoulomb::new(&basis, cell, &atoms, &[8.0, 1.0, 1.0], grid, spec);
        let mut d = Matrix::zeros(basis.size);
        for i in 0..basis.size {
            for j in 0..basis.size {
                d.a[i * basis.size + j] = if i == j { 0.6 } else { 0.1 / (1.0 + (i as f64 - j as f64).abs()) };
            }
        }
        let (shorts, _, _) = c.solve_of(&c.density_of(&d));
        let want = c.short_potential(&shorts);
        let got = c.by_engine(&Plain, &shorts, None).expect("plain takes anything").potential;
        let worst = want.iter().zip(&got).fold(0.0f64, |w, (a, b)| w.max((a - b).abs()));
        let largest = want.iter().fold(0.0f64, |w, a| w.max(a.abs()));
        println!("  {} points, potentials to {largest:.2}: worst {worst:.1e}", want.len());
        assert!(worst < 1e-11, "{worst:.1e}");
        let want = c.gradient_with(&basis, &d, &owner, None);
        let got = c.gradient_with(&basis, &d, &owner, Some(&Plain));
        let worst = want.iter().flatten().zip(got.iter().flatten()).fold(0.0f64, |w, (a, b)| w.max((a - b).abs()));
        println!("  the gradient {:.3?}: worst {worst:.1e}", want[0]);
        assert!(worst < 1e-7, "{worst:.1e}");
    }

    /// Points in blocks: each, and the lane it is in.
    fn blocks(vs: &[[f64; 3]]) -> Vec<Block> {
        vs.chunks(LANES).enumerate().map(|(c, vs)| {
            let mut b = Block::new();
            b.n = vs.len();
            for (q, v) in vs.iter().enumerate() {
                b.point[q] = c * LANES + q;
                b.r[q] = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                for e in 0..3 {
                    b.d[e][q] = v[e];
                }
            }
            b
        }).collect()
    }

    /// The harmonics eight at a time (`HarmonicsBlock`) are `Harmonics::at`'s,
    /// and their gradient, projected across the direction and over the length,
    /// is the derivative of their values: 300 directions at random lengths,
    /// with the poles and the axes among them, against central differences at a
    /// step of 1e-5. Differences at that step are good to about 1e-9 here, and
    /// the largest gradient component is order ten, so a term dropped or a sign
    /// wrong shows. One direction 1e-9 off the pole is compared apart: there
    /// `at` takes sin(theta) as sqrt(1 - cos^2), which rounds to zero, so `at`
    /// is 1e-8 out and the polynomial form is not (measured).
    #[test]
    fn the_harmonics_gradient_is_their_derivative() {
        let lmax = 12;
        let nlm = (lmax + 1) * (lmax + 1);
        let mut seed = 77u64;
        let mut vs: Vec<[f64; 3]> = vec![[0.0, 0.0, 1.3], [0.0, 0.0, -0.7], [2.0, 0.0, 0.0], [0.0, -1.5, 0.0], [1e-9, 0.0, 1.0]];
        for _ in 0..300 {
            vs.push([lcg(&mut seed) * 4.0 - 2.0, lcg(&mut seed) * 4.0 - 2.0, lcg(&mut seed) * 4.0 - 2.0]);
        }
        // Every value and gradient, `[point][lm]`.
        let all = |vs: &[[f64; 3]]| {
            let mut h = HarmonicsBlock::new(lmax);
            let z = || vec![[0.0; LANES]; nlm];
            let mut y = z();
            let mut out = Vec::new();
            for b in blocks(vs) {
                let n: [Lane; 3] = std::array::from_fn(|e| std::array::from_fn(|q| b.d[e][q] / b.r[q]));
                h.at(&n, &mut y);
                // One harmonic at a time, each against a coefficient of one.
                let of: Vec<(Lane, [Lane; 3])> = (0..nlm).map(|lm| {
                    let (mut one, mut two, mut again) = (z(), z(), z());
                    one[lm] = [1.0; LANES];
                    two[lm] = [2.0; LANES];
                    let (v, s, g) = h.contract(&n, &one, &two, &mut again);
                    assert_eq!(again, y);
                    for q in 0..LANES {
                        assert!((v[q] - y[lm][q]).abs() < 1e-14 && (s[q] - 2.0 * v[q]).abs() < 1e-14);
                    }
                    (v, g)
                }).collect();
                for q in 0..b.n {
                    out.push((0..nlm).map(|lm| {
                        let gn: [f64; 3] = std::array::from_fn(|e| of[lm].1[e][q]);
                        let along: f64 = (0..3).map(|e| gn[e] * n[e][q]).sum();
                        (y[lm][q], std::array::from_fn(|e| (gn[e] - n[e][q] * along) / b.r[q]))
                    }).collect::<Vec<(f64, [f64; 3])>>());
                }
            }
            out
        };
        let at = all(&vs);
        let mut one = Harmonics::new(lmax);
        let mut a = vec![0.0; nlm];
        let (mut worst_v, mut near_pole, mut worst_g, mut largest): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
        for (v, got) in vs.iter().zip(&at) {
            let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            one.at([v[0] / r, v[1] / r, v[2] / r], &mut a);
            let off_axis = (v[0] * v[0] + v[1] * v[1]).sqrt() / r;
            let worst = got.iter().zip(&a).map(|(x, y)| (x.0 - y).abs()).fold(0.0, f64::max);
            if off_axis > 0.0 && off_axis < 1e-6 { near_pole = near_pole.max(worst) } else { worst_v = worst_v.max(worst) }
        }
        let step = 1e-5;
        for e in 0..3 {
            let moved = |s: f64| vs.iter().map(|v| { let mut v = *v; v[e] += s; v }).collect::<Vec<_>>();
            let (p, m) = (all(&moved(step)), all(&moved(-step)));
            for ((p, m), at) in p.iter().zip(&m).zip(&at) {
                for lm in 0..nlm {
                    let fd = (p[lm].0 - m[lm].0) / (2.0 * step);
                    worst_g = worst_g.max((fd - at[lm].1[e]).abs());
                    largest = largest.max(fd.abs());
                }
            }
        }
        println!("  values against at: {worst_v:.1e} (1e-9 off the pole: {near_pole:.1e}); gradient against differences: {worst_g:.1e}, largest component {largest:.2}");
        assert!(worst_v < 1e-12, "values {worst_v:.1e}");
        assert!(largest > 1.0, "no gradient tested");
        assert!(worst_g < 1e-6, "gradient {worst_g:.1e}");
    }

    /// A short potential eight points at a time (`Short::sum`) is `Short::at`
    /// at each, its gradient is the derivative of that, and `Short::spread` is
    /// its transpose (`sum_q a_q v_q` is the nodes' values against what is
    /// spread on them): a made-up smooth radial table on 40 nodes, 203 points
    /// between 0.05 and 6 bohr, against central differences at 1e-6.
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
        let mut y = vec![0.0; nlm];
        let mut value = |v: [f64; 3]| {
            let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            h.at([v[0] / r, v[1] / r, v[2] / r], &mut y);
            sh.at(r, &y)
        };
        let vs: Vec<[f64; 3]> = (0..203).map(|_| {
            let r = 0.05 + 5.95 * lcg(&mut seed);
            let d = [lcg(&mut seed) - 0.5, lcg(&mut seed) - 0.5, lcg(&mut seed) - 0.5];
            let dn = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            [r * d[0] / dn, r * d[1] / dn, r * d[2] / dn]
        }).collect();
        let mut s = Sum::new(lmax);
        let mut src = vec![0.0; (n + 2) * nlm];
        let (mut weighted, mut worst_v, mut worst, mut largest): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
        let step = 1e-6;
        for b in blocks(&vs) {
            sh.sum::<true>(&b, &mut s);
            let a: Lane = std::array::from_fn(|q| 0.3 + q as f64);
            sh.spread(b.n, &a, &mut s, &mut src);
            for q in 0..b.n {
                let v = vs[b.point[q]];
                weighted += a[q] * s.v[q];
                worst_v = worst_v.max((s.v[q] - value(v)).abs());
                assert!(!s.singular[q]);
                for e in 0..3 {
                    let (mut vp, mut vm) = (v, v);
                    vp[e] += step;
                    vm[e] -= step;
                    let fd = (value(vp) - value(vm)) / (2.0 * step);
                    worst = worst.max((fd - s.grad[e][q]).abs());
                    largest = largest.max(fd.abs());
                }
            }
        }
        let read: f64 = src.iter().zip(&sh.u).map(|(a, b)| a * b).sum();
        println!("  values {worst_v:.1e}, transpose {:.1e}, gradient against differences {worst:.1e}, largest component {largest:.2}", read - weighted);
        assert!(largest > 0.1, "no gradient tested");
        assert!(worst_v < 1e-13, "values {worst_v:.1e}");
        assert!((read - weighted).abs() < 1e-11 * weighted.abs().max(1.0), "transpose {:.1e}", read - weighted);
        assert!(worst < 1e-6, "gradient {worst:.1e}");
    }

    /// The reciprocal sum in runs (`Series::sum`) is the sum over the vectors
    /// one by one: value, gradient and the structure factor added.
    #[test]
    fn a_series_in_runs_is_the_sum_over_its_vectors() {
        let cell = Cell::of([9.0, 11.0, 12.5]);
        let (waves, span) = reciprocal_vectors(&cell, 1.5, 4);
        let mut seed = 3u64;
        let c: Vec<[f64; 2]> = waves.iter().map(|_| [lcg(&mut seed) - 0.5, lcg(&mut seed) - 0.5]).collect();
        let series = Series::new(&waves, &c);
        assert!(series.runs.len() < waves.len() / 3, "the vectors come in runs");
        let octant = Octant::new(&waves, span, &c);
        let mut turns = octant.turns();
        let mut at = Phases::new(span.map(|n| n + 2));
        let mut worst = 0.0f64;
        for _ in 0..20 {
            let p = [20.0 * lcg(&mut seed) - 5.0, 20.0 * lcg(&mut seed) - 5.0, 20.0 * lcg(&mut seed) - 5.0];
            at.at(p, cell.lengths);
            let mut st = [vec![0.0; waves.len()], vec![0.0; waves.len()]];
            let (v, g) = series.sum::<true>(&at, 0.7, &mut st);
            assert!((v - series.sum::<false>(&at, 0.0, &mut [Vec::new(), Vec::new()]).0).abs() < 1e-13);
            let (mut v0, mut g0) = (0.0, [0.0; 3]);
            for (i, (w, c)) in waves.iter().zip(&c).enumerate() {
                let (s, k) = (w.g[0] * p[0] + w.g[1] * p[1] + w.g[2] * p[2]).sin_cos();
                v0 += c[0] * k - c[1] * s;
                for e in 0..3 {
                    g0[e] -= w.g[e] * (c[0] * s + c[1] * k);
                }
                worst = worst.max((st[0][i] - 0.7 * k).abs()).max((st[1][i] - 0.7 * s).abs());
            }
            worst = worst.max((v - v0).abs());
            let eight = std::array::from_fn(|q| [p[0] + q as f64, p[1], p[2] - 0.3 * q as f64]);
            let all = octant.at(&eight, cell.lengths, &mut turns);
            worst = worst.max((all[0] - v0).abs());
            at.at(eight[7], cell.lengths);
            worst = worst.max((all[7] - series.sum::<false>(&at, 0.0, &mut [Vec::new(), Vec::new()]).0).abs());
            for e in 0..3 {
                worst = worst.max((g[e] - g0[e]).abs());
            }
        }
        println!("  {} vectors in {} runs: worst {worst:.1e}", waves.len(), series.runs.len());
        assert!(worst < 1e-11, "{worst:.1e}");
    }
}
