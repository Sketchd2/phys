//! The Coulomb matrix with no auxiliary functions: Becke's multicentre
//! Poisson solver (Becke and Dickson, J. Chem. Phys. 89, 2993, 1988; the
//! Hartree potential of FHI-aims and of Delley's DMol), stage 2 of Hogg Method
//! 1's linear-scaling solver by the owner's choice of 2026-12-05.
//!
//! Why: the fitted Coulomb is where the dense solver's memory goes, and fitting
//! it locally to save that memory left parts of the density unfitted, with no
//! repulsion, and the field ran away into them (`coulomb.rs`). Here nothing is
//! fitted. The density itself is evaluated on atom-centred grids, split among
//! the atoms by Becke's fuzzy cells, each atom's share expanded in spherical
//! harmonics shell by shell, and the radial Poisson equation of each component
//! solved by integration:
//!
//! `V_lm(r) = 4 pi / (2l + 1) [ r^-(l+1) int_0^r s^(l+2) rho_lm(s) ds
//!                              + r^l int_r^inf s^(1-l) rho_lm(s) ds ]`.
//!
//! The potential at any point is then the sum of every atom's components, and
//! the Coulomb matrix is that potential integrated against each product of
//! basis functions on the exchange-correlation grid (`potential_matrix`, the
//! non-local correlation's sum without its gradient term, holding a few
//! batches at a time). Accuracy is set by the radial and angular grids
//! and by `lmax`, the highest harmonic kept, each measured against the exact
//! four-index Coulomb (`tests/linear.rs`, `examples/grid_coulomb.rs`).
//!
//! Radially the engine's grids are Gauss-Chebyshev nodes evenly spaced in the
//! angle `t` of Becke's map `r = R (1 + cos t) / (1 - cos t)`, so the two
//! integrals are cumulative sums in `t`, at fourth order. Every atom's
//! potential is evaluated at every point, which is `O(N^2)` with a small
//! constant; beyond where an atom's density reaches, its potential is its
//! multipoles exactly, which is where a fast multipole method would take over
//! when that is measured to matter.

use super::super::basis::Basis;
use super::super::grid::{radial, sphere, Grid};
use super::super::values;
use super::super::linalg::{product_nt, product_nt_upper, DensityFactor, Matrix, DENSITY_CUTOFF};
use super::super::scf::{parallel_interleaved, Batches};
use super::super::values::by_point;

/// The density `rho(p) = sum_ij D_ij phi_i(p) phi_j(p)` at every point of the
/// grid `batches` was built from, without its gradient: the Coulomb needs only
/// the density.
///
/// The same terms as `vdw::density_and_gradient_on`'s density, summed in the
/// same order, but each batch's `x = D phi` is one product over all its points
/// (`linalg::product_nt`) rather than a matrix-vector product per point, which
/// read the batch's whole `k x k` block of `D` once for every point.
///
/// With `cutoff` above zero the density is computed through `D`'s factor
/// (`linalg::DensityFactor`) wherever that is thinner than half a batch:
/// `rho = |phi L|^2` per point.
pub(super) fn density_on(basis: &Basis, batches: &Batches, d: &Matrix, points: usize, skip: f64, cutoff: f64) -> (Vec<f64>, Work) {
    // The matrix's size, not the basis's: a box's batches read the functions
    // of a basis holding images (`periodic::box_basis`) and name them by the
    // cell functions they stand for.
    let n = d.n;
    let factor = DensityFactor::of(d, cutoff);
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut out: Vec<(usize, f64)> = Vec::new();
        let mut work = Work::default();
        for bi in idx {
            let (pts, _, funcs, _) = &batches.batches[bi];
            let k = funcs.len();
            let np = pts.len();
            let (phi, _) = batches.by_point(basis, bi, false);
            let keep = if skip > 0.0 { density_keep(&phi, np, k, funcs, d, n, skip) } else { (0..k).collect() };
            let kk = keep.len();
            work.add(k, kk);
            if let Some(f) = factor.as_ref().filter(|f| f.fits(kk)) {
                let kept_phi: Vec<f64>;
                let ph: &[f64] = if kk == k {
                    &phi
                } else {
                    kept_phi = (0..np).flat_map(|p| keep.iter().map(move |&ki| (p, ki))).map(|(p, ki)| phi[p * k + ki]).collect();
                    &kept_phi
                };
                let kfuncs: Vec<usize> = keep.iter().map(|&ki| funcs[ki]).collect();
                let a = f.project(ph, np, &f.rows(&kfuncs));
                for (p, rho) in f.rho(&a, np).into_iter().enumerate() {
                    out.push((batches.indices[bi][p], rho));
                }
                continue;
            }
            let mut sub = vec![0.0; kk * kk];
            for (i, &ki) in keep.iter().enumerate() {
                for (j, &kj) in keep.iter().enumerate() {
                    sub[i * kk + j] = d.a[funcs[ki] * n + funcs[kj]];
                }
            }
            let phi = if kk == k {
                phi
            } else {
                let mut kept = vec![0.0; np * kk];
                for p in 0..np {
                    for (i, &ki) in keep.iter().enumerate() {
                        kept[p * kk + i] = phi[p * k + ki];
                    }
                }
                kept
            };
            // x[p][i] = sum_j phi[p][j] D[i][j].
            let mut x = vec![0.0; np * kk];
            product_nt(&phi, &sub, np, kk, kk, &mut x);
            for p in 0..np {
                let rho: f64 = (0..kk).map(|i| phi[p * kk + i] * x[p * kk + i]).sum();
                out.push((batches.indices[bi][p], rho));
            }
        }
        (out, work)
    };
    let mut values = vec![0.0; points];
    let mut work = Work::default();
    for (part, w) in parallel_interleaved(batches.batches.len(), &job) {
        work.merge(w);
        for (i, rho) in part {
            values[i] = rho;
        }
    }
    (values, work)
}

/// How much of the batches' work a screened sum kept: `sum k'^2` against
/// `sum k^2` over the batches, `k` the functions a batch would use and `k'`
/// those it kept. The products cost `k^2` per point.
#[derive(Debug, Default, Clone, Copy)]
pub struct Work {
    pub full: f64,
    pub kept: f64,
}

impl Work {
    fn add(&mut self, k: usize, kept: usize) {
        self.full += (k * k) as f64;
        self.kept += (kept * kept) as f64;
    }
    fn merge(&mut self, o: Work) {
        self.full += o.full;
        self.kept += o.kept;
    }
    /// The kept share, 1 when nothing was skipped.
    pub fn fraction(&self) -> f64 {
        if self.full > 0.0 { self.kept / self.full } else { 1.0 }
    }
}

/// The functions a batch keeps in its density sum. Function `i` adds at most
/// `r_i = max_p |phi_i(p)| sum_j |D_ij| max_p |phi_j(p)|` to the density at
/// any of the batch's points, counting each pair once from each side, so
/// dropping a set whose `r_i` add to at most `skip / 2` moves the density at
/// every point by at most `skip`. The smallest are dropped first.
fn density_keep(phi: &[f64], np: usize, k: usize, funcs: &[usize], d: &Matrix, n: usize, skip: f64) -> Vec<usize> {
    let mut big = vec![0.0f64; k];
    for p in 0..np {
        for i in 0..k {
            big[i] = big[i].max(phi[p * k + i].abs());
        }
    }
    let mut r: Vec<(f64, usize)> = (0..k)
        .map(|i| {
            let row: f64 = (0..k).map(|j| d.a[funcs[i] * n + funcs[j]].abs() * big[j]).sum();
            (big[i] * row, i)
        })
        .collect();
    r.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then(a.1.cmp(&b.1)));
    let mut dropped = 0.0;
    let mut cut = 0;
    while cut < k && dropped + r[cut].0 <= 0.5 * skip {
        dropped += r[cut].0;
        cut += 1;
    }
    let mut keep: Vec<usize> = r[cut..].iter().map(|x| x.1).collect();
    keep.sort_unstable();
    keep
}

/// Real spherical harmonics up to `lmax` at the unit vector `d`, orthonormal on
/// the sphere, in the order `(l, m)` with `m` from `-l` to `l`.
pub fn real_harmonics(lmax: usize, d: [f64; 3]) -> Vec<f64> {
    let mut h = Harmonics::new(lmax);
    let mut out = vec![0.0; (lmax + 1) * (lmax + 1)];
    h.at(d, &mut out);
    out
}

/// [`real_harmonics`] with its normalisations computed once and its Legendre
/// table reused, for evaluating at many directions: the potential takes one
/// set per grid point per atom. The same arithmetic in the same order, so the
/// values are the same to the last bit.
pub(super) struct Harmonics {
    lmax: usize,
    /// `sqrt((2l + 1) / 4 pi (l - m)! / (l + m)!)` at `l (l + 1) / 2 + m`.
    norm: Vec<f64>,
    /// `P_l^m` at `l (lmax + 1) + m`.
    p: Vec<f64>,
}

impl Harmonics {
    pub(super) fn new(lmax: usize) -> Harmonics {
        let fact = |n: usize| (1..=n).fold(1.0f64, |a, k| a * k as f64);
        let mut norm = Vec::with_capacity((lmax + 1) * (lmax + 2) / 2);
        for l in 0..=lmax {
            for m in 0..=l {
                norm.push(((2 * l + 1) as f64 / (4.0 * std::f64::consts::PI) * fact(l - m) / fact(l + m)).sqrt());
            }
        }
        Harmonics { lmax, norm, p: vec![0.0; (lmax + 1) * (lmax + 1)] }
    }

    pub(super) fn at(&mut self, d: [f64; 3], out: &mut [f64]) {
        let lmax = self.lmax;
        let w = lmax + 1;
        let (x, y, z) = (d[0], d[1], d[2]);
        let ct = z.clamp(-1.0, 1.0);
        let st = (1.0 - ct * ct).max(0.0).sqrt();
        // cos(phi) and sin(phi) from the direction itself, and cos(m phi),
        // sin(m phi) from them by the angle-addition recurrence, rather than an
        // atan2 and a sine and cosine per m: this runs for every grid point
        // against every atom image in reach, and the trigonometry was a
        // third of the box's potential evaluation (measured on eight waters).
        // On the z axis (rho = 0) the azimuth is taken as zero, which is what
        // atan2(0, 0) gave.
        let rho = (x * x + y * y).sqrt();
        let (c1, s1) = if rho > 0.0 { (x / rho, y / rho) } else { (1.0, 0.0) };
        // Associated Legendre P_l^m(ct) without the Condon-Shortley phase.
        let p = &mut self.p;
        p[0] = 1.0;
        for m in 1..=lmax {
            p[m * w + m] = p[(m - 1) * w + m - 1] * (2 * m - 1) as f64 * st;
        }
        for m in 0..lmax {
            p[(m + 1) * w + m] = (2 * m + 1) as f64 * ct * p[m * w + m];
        }
        // l outermost, so that the m chains (each serial in l, with a
        // division) run side by side instead of one after another: the same
        // values, from the same operations, without waiting on each division.
        for l in 2..=lmax {
            for m in 0..=l - 2 {
                p[l * w + m] = ((2 * l - 1) as f64 * ct * p[(l - 1) * w + m] - (l + m - 1) as f64 * p[(l - 2) * w + m]) / (l - m) as f64;
            }
        }
        let s2 = std::f64::consts::SQRT_2;
        let (mut cos, mut sin) = (1.0, 0.0);
        for m in 0..=lmax {
            if m > 0 {
                let c = cos * c1 - sin * s1;
                sin = sin * c1 + cos * s1;
                cos = c;
            }
            for l in m..=lmax {
                let norm = self.norm[l * (l + 1) / 2 + m];
                let base = l * l + l;
                if m == 0 {
                    out[base] = norm * p[l * w];
                } else {
                    out[base + m] = s2 * norm * p[l * w + m] * cos;
                    out[base - m] = s2 * norm * p[l * w + m] * sin;
                }
            }
        }
    }
}

/// Points taken together by [`HarmonicsBlock`].
pub(super) const LANES: usize = 8;

/// A number for each of a block's points.
pub(super) type Lane = [f64; LANES];

/// [`Harmonics`] at [`LANES`] directions at once, so that the recurrences run
/// along the processor's vectors, their divisions done once beforehand. Additions
/// are fused with the products before them, whose result is exactly specified:
/// the same bits on every processor (`linalg::product_nt`).
///
/// Each is taken as a polynomial in the direction cosines: `P_l^m(z) /
/// sin^m(theta)`, which the same recurrence gives without the `sin(theta)`
/// factor, times the real or imaginary part of `(x + i y)^m`, which carries
/// `sin^m(theta)` and the azimuth together. That is smooth everywhere, the poles
/// included, so it differentiates term by term.
pub(super) struct HarmonicsBlock {
    lmax: usize,
    /// At `l w + m`: the norm (with the square root of two for `m > 0`), and
    /// the recurrence's `(2l - 1) / (l - m)` and `(l + m - 1) / (l - m)`.
    norm: Vec<f64>,
    up: Vec<[f64; 2]>,
    p: Vec<Lane>,
    dp: Vec<Lane>,
}

impl HarmonicsBlock {
    pub(super) fn new(lmax: usize) -> HarmonicsBlock {
        let one = Harmonics::new(lmax);
        let w = lmax + 1;
        let (mut norm, mut up) = (vec![0.0; w * w], vec![[0.0; 2]; w * w]);
        for l in 0..=lmax {
            for m in 0..=l {
                norm[l * w + m] = one.norm[l * (l + 1) / 2 + m] * if m > 0 { std::f64::consts::SQRT_2 } else { 1.0 };
                if m < l {
                    up[l * w + m] = [(2 * l - 1) as f64 / (l - m) as f64, (l + m - 1) as f64 / (l - m) as f64];
                }
            }
        }
        HarmonicsBlock { lmax, norm, up, p: vec![[0.0; LANES]; w * w], dp: vec![[0.0; LANES]; w * w] }
    }

    /// `P~_l^m(z)`, and with `GRADIENT` its derivative, for every `l` and `m`.
    #[inline(always)]
    fn legendre<const GRADIENT: bool>(&mut self, z: &Lane) {
        let lmax = self.lmax;
        let w = lmax + 1;
        let (p, dp) = (&mut self.p[..w * w], &mut self.dp[..w * w]);
        let mut diagonal = 1.0;
        for m in 0..=lmax {
            if m > 0 {
                diagonal *= (2 * m - 1) as f64;
            }
            p[m * w + m] = [diagonal; LANES];
            dp[m * w + m] = [0.0; LANES];
            if m < lmax {
                let f = (2 * m + 1) as f64 * diagonal;
                for q in 0..LANES {
                    p[(m + 1) * w + m][q] = f * z[q];
                }
                dp[(m + 1) * w + m] = [f; LANES];
            }
        }
        for l in 2..=lmax {
            for m in 0..=l - 2 {
                let [a, b] = self.up[l * w + m];
                let (p1, p2) = (p[(l - 1) * w + m], p[(l - 2) * w + m]);
                let to = &mut p[l * w + m];
                for q in 0..LANES {
                    to[q] = (a * z[q]).mul_add(p1[q], -b * p2[q]);
                }
                if GRADIENT {
                    let (d1, d2) = (dp[(l - 1) * w + m], dp[(l - 2) * w + m]);
                    let to = &mut dp[l * w + m];
                    for q in 0..LANES {
                        to[q] = a.mul_add(z[q].mul_add(d1[q], p1[q]), -b * d2[q]);
                    }
                }
            }
        }
    }

    /// The harmonics at the directions `n` (unit vectors, by component) into
    /// `y`.
    #[inline(always)]
    pub(super) fn at(&mut self, n: &[Lane; 3], y: &mut [Lane]) {
        self.legendre::<false>(&n[2]);
        let lmax = self.lmax;
        let w = lmax + 1;
        // (x + i y)^m.
        let (mut re, mut im) = ([1.0; LANES], [0.0; LANES]);
        for m in 0..=lmax {
            if m > 0 {
                (re, im) = turned(&re, &im, n);
            }
            for l in m..=lmax {
                let f = self.norm[l * w + m];
                let base = l * l + l;
                let pl = &self.p[l * w + m];
                for q in 0..LANES {
                    y[base + m][q] = f * pl[q] * re[q];
                }
                if m > 0 {
                    for q in 0..LANES {
                        y[base - m][q] = f * pl[q] * im[q];
                    }
                }
            }
        }
    }

    /// The harmonics into `y`, and contracted as they are made: `sum_lm u_lm
    /// Y_lm`, `sum_lm s_lm Y_lm`, and the derivatives of the first in the
    /// components of `n` taken as independent (the gradient in the point is
    /// that projected across `n`, over the distance).
    ///
    /// Harmonics of one order `m` share their azimuth, so the sums over `l` are
    /// done first and the azimuth's three factors are applied once an order.
    /// Written out as tables of every harmonic's gradient and multiplied after,
    /// this was most of the short potentials' part of the forces.
    #[inline(always)]
    pub(super) fn contract(&mut self, n: &[Lane; 3], u: &[Lane], s: &[Lane], y: &mut [Lane]) -> (Lane, Lane, [Lane; 3]) {
        self.legendre::<true>(&n[2]);
        let lmax = self.lmax;
        let w = lmax + 1;
        let (mut value, mut along, mut g) = ([0.0; LANES], [0.0; LANES], [[0.0; LANES]; 3]);
        let (mut re, mut im) = ([1.0; LANES], [0.0; LANES]);
        for m in 0..=lmax {
            let (re0, im0) = (re, im);
            if m > 0 {
                (re, im) = turned(&re0, &im0, n);
            }
            // Over l, for the cosine's harmonics and the sine's: u P, s P, u P'.
            let mut plus = [[0.0; LANES]; 3];
            let mut minus = [[0.0; LANES]; 3];
            for l in m..=lmax {
                let f = self.norm[l * w + m];
                let base = l * l + l;
                let (pl, dl) = (&self.p[l * w + m], &self.dp[l * w + m]);
                let (up, sp) = (&u[base + m], &s[base + m]);
                let (mut fp, mut fd) = ([0.0; LANES], [0.0; LANES]);
                for q in 0..LANES {
                    fp[q] = f * pl[q];
                    fd[q] = f * dl[q];
                }
                for q in 0..LANES {
                    plus[0][q] = fp[q].mul_add(up[q], plus[0][q]);
                    plus[1][q] = fp[q].mul_add(sp[q], plus[1][q]);
                    plus[2][q] = fd[q].mul_add(up[q], plus[2][q]);
                    y[base + m][q] = fp[q] * re[q];
                }
                if m > 0 {
                    let (um, sm) = (&u[base - m], &s[base - m]);
                    for q in 0..LANES {
                        minus[0][q] = fp[q].mul_add(um[q], minus[0][q]);
                        minus[1][q] = fp[q].mul_add(sm[q], minus[1][q]);
                        minus[2][q] = fd[q].mul_add(um[q], minus[2][q]);
                        y[base - m][q] = fp[q] * im[q];
                    }
                }
            }
            let order = m as f64;
            for q in 0..LANES {
                value[q] = plus[0][q].mul_add(re[q], minus[0][q].mul_add(im[q], value[q]));
                along[q] = plus[1][q].mul_add(re[q], minus[1][q].mul_add(im[q], along[q]));
                g[2][q] = plus[2][q].mul_add(re[q], minus[2][q].mul_add(im[q], g[2][q]));
                // d (x + i y)^m = m (x + i y)^(m - 1) (dx + i dy).
                g[0][q] = order.mul_add(plus[0][q].mul_add(re0[q], minus[0][q] * im0[q]), g[0][q]);
                g[1][q] = order.mul_add(minus[0][q].mul_add(re0[q], -plus[0][q] * im0[q]), g[1][q]);
            }
        }
        (value, along, g)
    }
}

/// `(re + i im) (x + i y)`.
#[inline(always)]
fn turned(re: &Lane, im: &Lane, n: &[Lane; 3]) -> (Lane, Lane) {
    let mut out = ([0.0; LANES], [0.0; LANES]);
    for q in 0..LANES {
        out.0[q] = re[q].mul_add(n[0][q], -im[q] * n[1][q]);
        out.1[q] = re[q].mul_add(n[1][q], im[q] * n[0][q]);
    }
    out
}

/// One atom's solved potential: `U_lm` at its radial nodes, with the values at
/// `t = 0` (infinite r, zero) and `t = pi` (r = 0) appended for interpolation.
struct AtomPotential {
    centre: [f64; 3],
    scale: f64,
    n: usize,
    /// `[lm][j]`, `j = 0..n+2`: `t_j = j pi / (n + 1)`.
    u: Vec<Vec<f64>>,
    /// The multipoles `4 pi / (2l + 1) Q_lm`, for `r` beyond the last node.
    tail: Vec<f64>,
    /// The largest node radius.
    r_max: f64,
}

/// The settings of the Poisson grid, and of the grid the Coulomb matrix is
/// integrated on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PoissonSpec {
    pub radial: usize,
    pub theta: usize,
    pub lmax: usize,
    /// Radial points per atom of the grid the matrix is integrated on (its
    /// angular grid and pruning are the exchange-correlation grid's). Not the
    /// exchange-correlation grid's own 70: measured on four waters
    /// (`examples/grid_vs_fit.rs`), the density the grid solve cycled into had
    /// a Coulomb energy 0.4805 hartree below the fitted one on 70 radial points,
    /// pruned or not, and +0.017 on 100 (+0.012 on 150), while the converged
    /// density's agreed to 2e-4 on all of them. A density with large
    /// populations of both signs in nearly dependent diffuse functions (smallest
    /// exponents 0.01-0.1) was under-repelled on the coarse grid, so the solve
    /// fell into it and cycled between -305.56 and -303.95 for 200 steps.
    pub matrix_radial: usize,
    /// The screening tolerance of the density sum: in each batch of points, a
    /// function whose whole contribution is provably below it is left out
    /// (`density_keep`), so the density moves by at most `skip` at any point.
    /// Zero keeps every function the batch's own 1e-12 screen kept, which is
    /// the unscreened sum exactly, and is the default.
    ///
    /// The matrix sum is not screened. It was, by Cauchy-Schwarz within `skip`
    /// per element per batch, and on four waters at 1e-6 the solve settled
    /// 1.22e-2 hartree below the unscreened answer (`runs/e8f/hogg/skip.txt`).
    /// The same screen in the exchange-correlation build made one water diverge
    /// at 1e-6: the basis is nearly dependent (overlap's smallest eigenvalue
    /// 3e-9), and a matrix that is not the matrix of any potential is amplified
    /// along its near-null combinations (`linear::xc`). The matrix of the
    /// screened density's potential cannot be. Removed by the owner's decision
    /// of 2026-12-06.
    pub skip: f64,
    /// The density matrix's factor cutoff (`linalg::DensityFactor`): the
    /// density on the grid is computed through a pivoted-Cholesky factor of
    /// `D`, which reproduces every element of `D` to within this times its
    /// largest diagonal element. Zero computes it from `D` directly. The
    /// default and its measurements are at `linalg::DENSITY_CUTOFF`.
    pub density_cutoff: f64,
}

impl Default for PoissonSpec {
    fn default() -> PoissonSpec {
        PoissonSpec { radial: 100, theta: 16, lmax: 12, matrix_radial: 100, skip: 0.0, density_cutoff: DENSITY_CUTOFF }
    }
}

/// The Coulomb operator by the multicentre Poisson solve.
pub struct GridCoulomb {
    spec: PoissonSpec,
    atoms: Vec<[f64; 3]>,
    sizes: Vec<f64>,
    /// The Poisson grid (every atom's radial shells times its sphere) and,
    /// for each of its points, `(atom, shell, angular weight, direction on
    /// the sphere, Becke share)`. The points are laid down atom by atom, so
    /// atom `a`'s are `layout[starts[a]..starts[a + 1]]`.
    pgrid: Grid,
    pbatches: Batches,
    layout: Vec<(usize, usize, f64, usize, f64)>,
    starts: Vec<usize>,
    /// `real_harmonics(lmax, d)` for each direction `d` of the sphere, which
    /// is the same for every shell of every atom: `[direction][lm]`.
    harmonics: Vec<Vec<f64>>,
    /// The grid the matrix is integrated on.
    egrid: Grid,
    ebatches: Batches,
    /// The work the last build's density sum kept.
    work: std::sync::Mutex<Work>,
}

/// `int` of `g` over each interval of a uniform grid of spacing `h` with
/// `g[0]` and `g[last]` at the ends: fourth order inside, third at the ends.
pub(super) fn interval_integrals(g: &[f64], h: f64) -> Vec<f64> {
    let m = g.len();
    (0..m - 1)
        .map(|j| {
            if j == 0 || j + 2 >= m {
                // Simpson-like three-point rule on the interval nearest the end.
                if j == 0 {
                    h / 12.0 * (5.0 * g[0] + 8.0 * g[1] - g[2])
                } else {
                    h / 12.0 * (5.0 * g[j + 1] + 8.0 * g[j] - g[j - 1])
                }
            } else {
                h / 24.0 * (-g[j - 1] + 13.0 * g[j] + 13.0 * g[j + 1] - g[j + 2])
            }
        })
        .collect()
}

/// Node `j` of `n` radial nodes, `j = 0` being r = infinity and `j = n + 1`
/// r = 0: `t_j = j pi / (n + 1)`, `r_j = R (1 + cos t) / (1 - cos t)`.
pub(super) fn radial_node(scale: f64, n: usize, j: usize) -> f64 {
    let h = std::f64::consts::PI / (n + 1) as f64;
    let t = j as f64 * h;
    scale * (1.0 + t.cos()) / (1.0 - t.cos())
}

/// One `(l, m)` component's radial Poisson solve on an atom of grid scale
/// `scale`: from its projection `f[s]` on shell `s` (node `s + 1`) to `U_lm`
/// at the nodes `0..n+2` and the tail multipole `4 pi / (2l + 1) Q_lm`. Linear
/// in `f`, which is what lets [`GridCoulomb::gradient_exact`] apply its
/// transpose.
pub(super) fn radial_solve(l: usize, scale: f64, f: &[f64]) -> (Vec<f64>, f64) {
    let n = f.len();
    let pi = std::f64::consts::PI;
    let h = pi / (n + 1) as f64;
    let r_of = |j: usize| radial_node(scale, n, j);
    let drdt = |j: usize| {
        let t = j as f64 * h;
        2.0 * scale * t.sin() / (1.0 - t.cos()).powi(2)
    };
    let fj = |j: usize| if j == 0 || j == n + 1 { 0.0 } else { f[j - 1] };
    // Integrands in t (both vanish at the ends).
    let gin: Vec<f64> = (0..n + 2).map(|j| if j == 0 || j == n + 1 { 0.0 } else { r_of(j).powi(l as i32 + 2) * fj(j) * drdt(j) }).collect();
    let gout: Vec<f64> = (0..n + 2).map(|j| if j == 0 || j == n + 1 { 0.0 } else { r_of(j).powi(1 - l as i32) * fj(j) * drdt(j) }).collect();
    let iin = interval_integrals(&gin, h);
    let iout = interval_integrals(&gout, h);
    // inner[j] = int over t from t_j to pi (r from 0 to r_j);
    // outer[j] = int over t from 0 to t_j (r from r_j to inf).
    let mut inner = vec![0.0; n + 2];
    for j in (0..n + 1).rev() {
        inner[j] = inner[j + 1] + iin[j];
    }
    let mut outer = vec![0.0; n + 2];
    for j in 1..n + 2 {
        outer[j] = outer[j - 1] + iout[j - 1];
    }
    let c = 4.0 * pi / (2 * l + 1) as f64;
    let mut u = vec![0.0; n + 2];
    for j in 1..=n {
        let r = r_of(j);
        u[j] = c * (inner[j] / r.powi(l as i32 + 1) + outer[j] * r.powi(l as i32));
    }
    u[0] = 0.0;
    u[n + 1] = if l == 0 { c * outer[n + 1] } else { 0.0 };
    (u, c * inner[0])
}

impl GridCoulomb {
    /// `atoms` with their grid scales (`Problem::sizes`), the basis, and the
    /// grid the exchange-correlation is integrated on (its batches too).
    pub fn new(basis: &Basis, atoms: &[([f64; 3], f64)], egrid: Grid, spec: PoissonSpec) -> GridCoulomb {
        GridCoulomb::with_share(basis, atoms, egrid, spec, &super::super::grid::becke_share)
    }

    /// As [`GridCoulomb::new`] with the Poisson grid split among the atoms by
    /// `share` (`grid::stratmann_share` is the box's partition, which is what
    /// a box no image reaches is compared against).
    pub fn with_share(basis: &Basis, atoms: &[([f64; 3], f64)], egrid: Grid, spec: PoissonSpec, share: &dyn Fn(&[[f64; 3]], usize, [f64; 3]) -> f64) -> GridCoulomb {
        let positions: Vec<[f64; 3]> = atoms.iter().map(|a| a.0).collect();
        let (sph, sw) = sphere(spec.theta);
        let mut pgrid = Grid::default();
        let mut layout = Vec::new();
        let mut starts = Vec::with_capacity(atoms.len() + 1);
        for (ia, (centre, size)) in atoms.iter().enumerate() {
            starts.push(layout.len());
            let (rr, rw) = radial(spec.radial, *size);
            for (i, (r, wr)) in rr.iter().zip(&rw).enumerate() {
                for (id, (d, wa)) in sph.iter().zip(&sw).enumerate() {
                    let p = [centre[0] + r * d[0], centre[1] + r * d[1], centre[2] + r * d[2]];
                    let share = share(&positions, ia, p);
                    if share < 1e-14 {
                        continue;
                    }
                    pgrid.points.push(p);
                    pgrid.weights.push(wr * wa * share);
                    pgrid.raw.push(wr * wa);
                    pgrid.owner.push(ia);
                    layout.push((ia, i, *wa, id, share));
                }
            }
        }
        starts.push(layout.len());
        let harmonics = sph.iter().map(|d| real_harmonics(spec.lmax, *d)).collect();
        let pbatches = Batches::new(basis, &pgrid);
        let ebatches = Batches::new(basis, &egrid);
        GridCoulomb { spec, atoms: positions, sizes: atoms.iter().map(|a| a.1).collect(), pgrid, pbatches, layout, starts, harmonics, egrid, ebatches, work: std::sync::Mutex::new(Work::default()) }
    }

    pub fn points(&self) -> (usize, usize) {
        (self.pgrid.points.len(), self.egrid.points.len())
    }

    /// The density of `d` on the Poisson grid, screened at this operator's
    /// `skip`, and the share of the work kept.
    pub fn density(&self, basis: &Basis, d: &Matrix) -> (Vec<f64>, Work) {
        density_on(basis, &self.pbatches, d, self.pgrid.points.len(), self.spec.skip, self.spec.density_cutoff)
    }

    /// The share of the density work the last build kept.
    pub fn work(&self) -> Work {
        *self.work.lock().expect("the work record")
    }

    /// Each atom's potential components for the total density `d`.
    fn solve(&self, basis: &Basis, d: &Matrix) -> Vec<AtomPotential> {
        let spec = self.spec;
        let nlm = (spec.lmax + 1) * (spec.lmax + 1);
        let n = spec.radial;
        let (rho, work) = density_on(basis, &self.pbatches, d, self.pgrid.points.len(), self.spec.skip, self.spec.density_cutoff);
        *self.work.lock().expect("the work record") = work;
        // Project each atom's share: rho_lm[atom][shell][lm].
        let na = self.atoms.len();
        let parts = parallel_interleaved(na, &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            for a in it {
                let mut proj = vec![vec![0.0; nlm]; n];
                for k in self.starts[a]..self.starts[a + 1] {
                    let (_, shell, wa, dir, share) = self.layout[k];
                    let v = wa * share * rho[k];
                    if v == 0.0 {
                        continue;
                    }
                    for (q, yq) in proj[shell].iter_mut().zip(&self.harmonics[dir]) {
                        *q += v * yq;
                    }
                }
                out.push((a, proj));
            }
            out
        });
        let mut projections: Vec<Vec<Vec<f64>>> = vec![Vec::new(); na];
        for part in parts {
            for (a, p) in part {
                projections[a] = p;
            }
        }
        (0..na)
            .map(|a| {
                let scale = self.sizes[a];
                let mut u = vec![vec![0.0; n + 2]; nlm];
                let mut tail = vec![0.0; nlm];
                for l in 0..=spec.lmax {
                    for m in 0..2 * l + 1 {
                        let lm = l * l + m;
                        let f: Vec<f64> = (0..n).map(|s| projections[a][s][lm]).collect();
                        let (ul, tl) = radial_solve(l, scale, &f);
                        u[lm] = ul;
                        tail[lm] = tl;
                    }
                }
                AtomPotential { centre: self.atoms[a], scale, n, u, tail, r_max: radial_node(scale, n, 1) }
            })
            .collect()
    }

    /// The Coulomb potential of the total density `d` at every point of the
    /// matrix grid.
    fn potential(&self, pots: &[AtomPotential]) -> Vec<f64> {
        let lmax = self.spec.lmax;
        let nlm = (lmax + 1) * (lmax + 1);
        let pts = &self.egrid.points;
        let parts = parallel_interleaved(pts.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            let mut harmonics = Harmonics::new(lmax);
            let mut y = vec![0.0; nlm];
            for k in it {
                let p = pts[k];
                let mut v = 0.0;
                for ap in pots {
                    let dv = [p[0] - ap.centre[0], p[1] - ap.centre[1], p[2] - ap.centre[2]];
                    let r = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt();
                    let dir = if r > 0.0 { [dv[0] / r, dv[1] / r, dv[2] / r] } else { [0.0, 0.0, 1.0] };
                    harmonics.at(dir, &mut y);
                    if r >= ap.r_max {
                        for l in 0..=lmax {
                            let rl = r.powi(l as i32 + 1);
                            for lm in l * l..(l + 1) * (l + 1) {
                                v += ap.tail[lm] / rl * y[lm];
                            }
                        }
                        continue;
                    }
                    // t of r, and cubic Lagrange interpolation in t.
                    let x = (r - ap.scale) / (r + ap.scale);
                    let t = x.clamp(-1.0, 1.0).acos();
                    let h = std::f64::consts::PI / (ap.n + 1) as f64;
                    let s = t / h;
                    let j0 = (s.floor() as isize - 1).clamp(0, ap.n as isize + 2 - 4) as usize;
                    let w: Vec<f64> = (0..4)
                        .map(|a| {
                            (0..4).filter(|&b| b != a).map(|b| (s - (j0 + b) as f64) / (a as f64 - b as f64)).product()
                        })
                        .collect();
                    for lm in 0..nlm {
                        let u = &ap.u[lm];
                        let val = w[0] * u[j0] + w[1] * u[j0 + 1] + w[2] * u[j0 + 2] + w[3] * u[j0 + 3];
                        v += val * y[lm];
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

    /// The Coulomb energy's gradient through the basis functions moving with
    /// their atoms, hartree per bohr, one vector per atom (`owner[f]` is the
    /// atom function `f` sits on): `dE_J/dR_A = -2 sum_(mu on A) sum_nu D_mu,nu
    /// int v (d phi_mu) phi_nu`, with `v` the potential of `d` this operator
    /// solves for, integrated on its matrix grid.
    ///
    /// This is the derivative of the exact Coulomb energy evaluated with the
    /// grid's potential. It leaves out the grid's own response, the points and
    /// Becke's partition moving with the atoms, on both the Poisson grid and the
    /// matrix grid, which the exact energy does not have and the grid's energy
    /// does; how much that leaves between these forces and finite differences of
    /// the grid energy is measured, not assumed (`tests/linear.rs`,
    /// `runs/e8f/hogg`). The two uses of the potential are taken as one (the
    /// factor 2), which holds as far as the grid Coulomb is symmetric: to a few
    /// parts in 1e7 (`grid-coulomb.md`).
    pub fn gradient(&self, basis: &Basis, d: &Matrix, owner: &[usize], atoms: usize) -> Vec<[f64; 3]> {
        let n = basis.size;
        let pots = self.solve(basis, d);
        let v = self.potential(&pots);
        let batches = &self.ebatches;
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; atoms];
            for bi in idx {
                let (pts, ws, funcs, shells) = &batches.batches[bi];
                let shells = &shells.all();
                let k = funcs.len();
                let np = pts.len();
                if k == 0 {
                    continue;
                }
                let (phi, gr) = by_point(basis, shells, None, k, pts, true);
                let mut sub = vec![0.0; k * k];
                for (i, &fi) in funcs.iter().enumerate() {
                    for (j, &fj) in funcs.iter().enumerate() {
                        sub[i * k + j] = d.a[fi * n + fj];
                    }
                }
                // x[p][i] = sum_j D_ij phi_j(p).
                let mut x = vec![0.0; np * k];
                product_nt(&phi, &sub, np, k, k, &mut x);
                for p in 0..np {
                    let wv = ws[p] * v[batches.indices[bi][p]];
                    if wv == 0.0 {
                        continue;
                    }
                    for i in 0..k {
                        let q = p * k + i;
                        let atom = owner[funcs[i]];
                        for e in 0..3 {
                            g[atom][e] -= 2.0 * wv * gr[e][q] * x[q];
                        }
                    }
                }
            }
            g
        };
        let mut g = vec![[0.0; 3]; atoms];
        for part in parallel_interleaved(batches.batches.len(), &job) {
            for (a, b) in g.iter_mut().zip(&part) {
                for e in 0..3 {
                    a[e] += b[e];
                }
            }
        }
        g
    }

    /// The exact derivative of this operator's Coulomb energy
    /// `E = D . J(D) / 2 = 1/2 sum_e w_e v(y_e) rho(y_e)` (matrix-grid points `e`)
    /// with respect to the atoms, hartree per bohr, for a fixed density `d`:
    /// everything that moves with an atom moves, its basis functions, its
    /// Poisson-grid and matrix-grid points, its expansion centre, and every
    /// point's Becke share. `owner[f]` is the atom function `f` sits on.
    ///
    /// The potential is linear in the Poisson grid's density: each atom's share
    /// is projected on harmonics shell by shell, solved radially
    /// ([`radial_solve`]) and interpolated. So the energy's dependence through
    /// the potential is carried back to the Poisson grid by the transpose of
    /// that chain: the matrix grid's weights `1/2 w rho` are gathered by
    /// harmonic and interpolation node, put through the radial solve's
    /// transpose, and read at each Poisson point as an adjoint potential `c_q`.
    /// Then the derivative is a sum over both grids of the density's change at
    /// a point (its functions moving, or the point moving with its atom), each
    /// share's change ([`becke_share_gradient`], by differences of the share),
    /// and the potential's change as an expansion centre or a matrix point
    /// moves (by central differences of one atom's expansion, step 1e-6 bohr).
    pub fn gradient_exact(&self, basis: &Basis, d: &Matrix, owner: &[usize]) -> Vec<[f64; 3]> {
        use super::super::grid::becke_share_gradient;
        let n = basis.size;
        let na = self.atoms.len();
        let lmax = self.spec.lmax;
        let nlm = (lmax + 1) * (lmax + 1);
        let nr = self.spec.radial;
        let pots = self.solve(basis, d);
        let v = self.potential(&pots);
        // Values, gradients and X = Phi D over a batch's points.
        let batch_fields = |pts: &[[f64; 3]], funcs: &[usize], shells: &[usize]| {
            let k = funcs.len();
            let np = pts.len();
            let (phi, gr) = by_point(basis, shells, None, k, pts, true);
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
        // One atom's expansion at a point, and where the point falls on its nodes.
        let locate = |ap: &AtomPotential, r: f64| -> Option<(usize, [f64; 4])> {
            if r >= ap.r_max {
                return None;
            }
            let x = (r - ap.scale) / (r + ap.scale);
            let t = x.clamp(-1.0, 1.0).acos();
            let h = std::f64::consts::PI / (ap.n + 1) as f64;
            let s = t / h;
            let j0 = (s.floor() as isize - 1).clamp(0, ap.n as isize + 2 - 4) as usize;
            let mut w = [0.0; 4];
            for (a, wa) in w.iter_mut().enumerate() {
                *wa = (0..4).filter(|&b| b != a).map(|b| (s - (j0 + b) as f64) / (a as f64 - b as f64)).product();
            }
            Some((j0, w))
        };
        let value = |ap: &AtomPotential, y: [f64; 3], hb: &mut Harmonics, yb: &mut [f64]| -> f64 {
            let dv = [y[0] - ap.centre[0], y[1] - ap.centre[1], y[2] - ap.centre[2]];
            let r = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt();
            let dir = if r > 0.0 { [dv[0] / r, dv[1] / r, dv[2] / r] } else { [0.0, 0.0, 1.0] };
            hb.at(dir, yb);
            let mut out = 0.0;
            match locate(ap, r) {
                None => {
                    for l in 0..=lmax {
                        let rl = r.powi(l as i32 + 1);
                        for lm in l * l..(l + 1) * (l + 1) {
                            out += ap.tail[lm] / rl * yb[lm];
                        }
                    }
                }
                Some((j0, w)) => {
                    for lm in 0..nlm {
                        let u = &ap.u[lm];
                        out += (w[0] * u[j0] + w[1] * u[j0 + 1] + w[2] * u[j0 + 2] + w[3] * u[j0 + 3]) * yb[lm];
                    }
                }
            }
            out
        };
        let dstep = 1e-6;
        let egrid = &self.egrid;
        let eb = &self.ebatches;
        // The matrix grid: the density's and the potential's change there, the
        // shares, and the adjoint sources s[atom][lm][node] and tails t[atom][lm].
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; na];
            let mut src = vec![vec![vec![0.0; nr + 2]; nlm]; na];
            let mut tl = vec![vec![0.0; nlm]; na];
            let mut hb = Harmonics::new(lmax);
            let mut yb = vec![0.0; nlm];
            for bi in idx {
                let (pts, _, funcs, shells) = &eb.batches[bi];
                let shells = &shells.all();
                let k = funcs.len();
                if k == 0 {
                    continue;
                }
                let (phi, gr, x) = batch_fields(pts, funcs, shells);
                for (p, y) in pts.iter().enumerate() {
                    let gi = eb.indices[bi][p];
                    let (w, raw, own) = (egrid.weights[gi], egrid.raw[gi], egrid.owner[gi]);
                    let r = p * k..(p + 1) * k;
                    let rho: f64 = phi[r.clone()].iter().zip(&x[r.clone()]).map(|(a, b)| a * b).sum();
                    let grho: [f64; 3] = [0, 1, 2].map(|e| 2.0 * gr[e][r.clone()].iter().zip(&x[r.clone()]).map(|(a, b)| a * b).sum::<f64>());
                    let (a_e, b_e) = (0.5 * w * rho, 0.5 * w * v[gi]);
                    // The functions moving, at a fixed point: b_e d rho.
                    for i in 0..k {
                        let q = p * k + i;
                        let atom = owner[funcs[i]];
                        for e in 0..3 {
                            g[atom][e] -= 2.0 * b_e * gr[e][q] * x[q];
                        }
                    }
                    // The point moving with its atom: the density read further on.
                    for e in 0..3 {
                        g[own][e] += b_e * grho[e];
                    }
                    // Its share changing as any atom moves (the point with its own).
                    if na > 1 {
                        let sg = becke_share_gradient(&self.atoms, own, *y);
                        for (c, sgc) in sg.iter().enumerate() {
                            for e in 0..3 {
                                g[c][e] += 0.5 * raw * sgc[e] * v[gi] * rho;
                            }
                        }
                    }
                    if a_e == 0.0 {
                        continue;
                    }
                    for (b, ap) in pots.iter().enumerate() {
                        // The potential of atom b's expansion moving relative to the
                        // point: the point moves with `own`, the centre with `b`.
                        if b != own {
                            let mut gv = [0.0; 3];
                            for e in 0..3 {
                                let (mut yp, mut ym) = (*y, *y);
                                yp[e] += dstep;
                                ym[e] -= dstep;
                                gv[e] = (value(ap, yp, &mut hb, &mut yb) - value(ap, ym, &mut hb, &mut yb)) / (2.0 * dstep);
                            }
                            for e in 0..3 {
                                g[own][e] += a_e * gv[e];
                                g[b][e] -= a_e * gv[e];
                            }
                        }
                        // The adjoint source: where this point reads atom b's nodes.
                        let dv = [y[0] - ap.centre[0], y[1] - ap.centre[1], y[2] - ap.centre[2]];
                        let rr = (dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]).sqrt();
                        let dir = if rr > 0.0 { [dv[0] / rr, dv[1] / rr, dv[2] / rr] } else { [0.0, 0.0, 1.0] };
                        hb.at(dir, &mut yb);
                        match locate(ap, rr) {
                            None => {
                                for l in 0..=lmax {
                                    let rl = rr.powi(l as i32 + 1);
                                    for lm in l * l..(l + 1) * (l + 1) {
                                        tl[b][lm] += a_e * yb[lm] / rl;
                                    }
                                }
                            }
                            Some((j0, wt)) => {
                                for lm in 0..nlm {
                                    for (c, wc) in wt.iter().enumerate() {
                                        src[b][lm][j0 + c] += a_e * yb[lm] * wc;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            (g, src, tl)
        };
        let mut g = vec![[0.0; 3]; na];
        let mut src = vec![vec![vec![0.0; nr + 2]; nlm]; na];
        let mut tl = vec![vec![0.0; nlm]; na];
        for (pg, ps, pt) in parallel_interleaved(eb.batches.len(), &job) {
            for b in 0..na {
                for e in 0..3 {
                    g[b][e] += pg[b][e];
                }
                for lm in 0..nlm {
                    tl[b][lm] += pt[b][lm];
                    for j in 0..nr + 2 {
                        src[b][lm][j] += ps[b][lm][j];
                    }
                }
            }
        }
        // The radial solve's transpose: adj[atom][shell][lm] = sum_j M_js src_j + tail_s t.
        let mut adj = vec![vec![vec![0.0; nlm]; nr]; na];
        for b in 0..na {
            let scale = self.sizes[b];
            for l in 0..=lmax {
                for col in 0..nr {
                    let mut f = vec![0.0; nr];
                    f[col] = 1.0;
                    let (u, tail) = radial_solve(l, scale, &f);
                    for lm in l * l..(l + 1) * (l + 1) {
                        let mut a = tail * tl[b][lm];
                        for j in 0..nr + 2 {
                            a += u[j] * src[b][lm][j];
                        }
                        adj[b][col][lm] = a;
                    }
                }
            }
        }
        // The Poisson grid: c_q d(share rho)(x_q), with c_q = wa sum_lm adj Y_lm.
        let pb = &self.pbatches;
        let pjob = |idx: &mut dyn Iterator<Item = usize>| {
            let mut g = vec![[0.0; 3]; na];
            for bi in idx {
                let (pts, _, funcs, shells) = &pb.batches[bi];
                let shells = &shells.all();
                let k = funcs.len();
                if k == 0 {
                    continue;
                }
                let (phi, gr, x) = batch_fields(pts, funcs, shells);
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
                        let o = owner[funcs[i]];
                        for e in 0..3 {
                            // The functions moving at a fixed point, and the point
                            // moving with its atom (the density read further on).
                            let t = 2.0 * gr[e][q] * x[q];
                            g[o][e] -= c * share * t;
                            g[atom][e] += c * share * t;
                        }
                    }
                    if na > 1 {
                        let sg = becke_share_gradient(&self.atoms, atom, *y);
                        for (cc, sgc) in sg.iter().enumerate() {
                            for e in 0..3 {
                                g[cc][e] += c * rho * sgc[e];
                            }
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
        g
    }

    /// The Coulomb potential of the total density `d` at the matrix grid's
    /// points.
    pub(super) fn potential_of(&self, basis: &Basis, d: &Matrix) -> Vec<f64> {
        self.potential(&self.solve(basis, d))
    }

    /// The Coulomb matrix and energy for the total density `d`.
    pub fn build(&self, basis: &Basis, d: &Matrix) -> (Matrix, f64) {
        let clock = std::time::Instant::now();
        let pots = self.solve(basis, d);
        let t_solve = clock.elapsed().as_secs_f64();
        let v = self.potential(&pots);
        let t_potential = clock.elapsed().as_secs_f64() - t_solve;
        let j = potential_matrix(basis, &self.ebatches, &v);
        let dwork = *self.work.lock().expect("the work record");
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!(
                "  grid Coulomb: Poisson solve {t_solve:.1} s ({} points, {:.3} of the density work kept), potential {t_potential:.1} s ({} points x {} atoms), matrix {:.1} s",
                self.pgrid.points.len(),
                dwork.fraction(),
                self.egrid.points.len(),
                self.atoms.len(),
                clock.elapsed().as_secs_f64() - t_solve - t_potential
            );
        }
        let e = 0.5 * j.dot(d);
        (j, e)
    }
}

/// `V_mn = sum_p w_p v(p) phi_m(p) phi_n(p)`: a local potential on the grid
/// `batches` was built from, as a matrix.
///
/// The same sum as `vdw::nonlocal_matrix` with no gradient term, to rounding
/// (`tests/linear.rs`), without holding every batch's block to the end: that
/// was 11 GB for four waters' 2,127 batches of about 800 functions. Each block
/// is one product over its points (`linalg::product_nt_upper`), added at once
/// into its part of the matrix (`xc::summed_over_batches`), so the sum is the
/// same whatever the number of threads. (Blocks were first held 64 batches at
/// a time and added by one thread, which by eight waters was most of what the
/// others waited for.)
pub fn potential_matrix(basis: &Basis, batches: &Batches, v: &[f64]) -> Matrix {
    potential_matrix_sized(basis, batches, v, basis.size)
}

/// [`potential_matrix`] onto an `n x n` matrix, for batches whose functions
/// are named by the cell functions they stand for (`periodic::box_batches`).
pub fn potential_matrix_sized(basis: &Basis, batches: &Batches, v: &[f64], n: usize) -> Matrix {
    if n >= super::xc::STRIPS {
        let mut half = vec![0.0; v.len()];
        for ((_, ws, _, _), at) in batches.batches.iter().zip(&batches.indices) {
            ws.iter().zip(at).for_each(|(w, &i)| half[i] = 0.5 * w * v[i]);
        }
        return super::xc::matrix_of_slopes(basis, batches, &[half, Vec::new(), Vec::new(), Vec::new()], n, false);
    }
    super::xc::summed_over_batches(n, batches.batches.len(), &|it, m| {
        let (mut phi, mut weighted, mut block) = (Vec::new(), Vec::new(), Vec::new());
        for bi in it {
            let (pts, ws, funcs, shells) = &batches.batches[bi];
            let shells = &shells.all();
            let (k, np) = (funcs.len(), pts.len());
            if k == 0 {
                continue;
            }
            phi.resize(k * np, 0.0);
            weighted.resize(k * np, 0.0);
            block.resize(k * k, 0.0);
            // By function: phi[m][p] = phi_m(p), weighted[m][p] = w_p v(p) phi_m(p).
            values::over_points(basis, shells, batches.folds.as_ref().map(|f| &f[bi][..]), pts, &mut phi, None);
            let wv: Vec<f64> = ws.iter().zip(&batches.indices[bi]).map(|(w, &i)| w * v[i]).collect();
            for (to, row) in weighted.chunks_exact_mut(np).zip(phi.chunks_exact(np)) {
                for ((t, f), w) in to.iter_mut().zip(row).zip(&wv) {
                    *t = w * f;
                }
            }
            // The two triangles are the same sum rounded differently, so only
            // the upper one is computed.
            product_nt_upper(&phi, &weighted, k, np, &mut block);
            super::xc::add_block(m, funcs, &block, true);
        }
    }).0
}
