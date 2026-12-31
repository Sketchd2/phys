//! Non-local correlation: the van der Waals density functional's kernel —
//! `docs/PLAY.md` Phase 6, E7.
//!
//! # What it is
//!
//! A semilocal functional sees the density at a point and its gradient, and
//! so cannot see two molecules attract each other across a gap where neither
//! has any density: dispersion is a correlation between fluctuations in two
//! places at once. Dion, Rydberg, Schroder, Langreth and Lundqvist (2004)
//! wrote that correlation as a double integral over the density,
//!
//! ```text
//! E_c^nl = 1/2 ∫∫ n(r) phi(q0(r) |r - r'|, q0(r') |r - r'|) n(r') dr dr'
//! ```
//!
//! with a universal kernel `phi(d1, d2)` and a local wavevector `q0` set by
//! the density, its gradient and the uniform gas's correlation energy there.
//!
//! # What is derived and what is stored
//!
//! The kernel comes from a plasmon-pole model of the electron gas's response,
//! and nothing in it was fitted to a molecule: `gamma = 4 pi / 9` follows from
//! the model's small-wavevector limit, and the one constant in `q0`,
//! `Z_ab = -0.8491`, is the gradient expansion of the slowly varying gas's
//! exchange. It is a function of two numbers, computed here by numerical
//! integration of Dion's formula, once, and stored as a table — the shortcut —
//! rather than read from a published one. The exchange it is paired with is
//! the empirical part, and is chosen elsewhere (PLAY.md E7).
//!
//! The formula, eq. 14 of Dion et al., with `T`'s factor of one half folded
//! into the prefactor:
//!
//! ```text
//! phi(d1, d2) = 1/pi^2 ∫0^∞ ∫0^∞ a^2 b^2 W(a, b) T(nu(a), nu(b), nu'(a), nu'(b)) da db
//! W(a, b)     = 2 [(3 - a^2) b cos b sin a + (3 - b^2) a cos a sin b
//!                  + (a^2 + b^2 - 3) sin a sin b - 3 a b cos a cos b] / (a^3 b^3)
//! T(w,x,y,z)  = [1/(w + x) + 1/(y + z)] [1/((w + y)(x + z)) + 1/((w + z)(y + x))]
//! nu(y)       = y^2 / (2 h(y / d1)),  nu'(y) = y^2 / (2 h(y / d2)),
//! h(y)        = 1 - exp(-gamma y^2)
//! ```
//!
//! checked against Quantum ESPRESSO's kernel generator
//! (`generate_vdW_kernel_table.f90`), which writes the same integrand.

use super::linear::periodic::Cell;
use std::f64::consts::PI;

/// `gamma` in the kernel's `h(y) = 1 - exp(-gamma y^2)`: `4 pi / 9`.
pub const GAMMA: f64 = 4.0 * PI / 9.0;

/// The gradient coefficient in `q0` for vdW-DF1, from the slowly varying
/// electron gas's exchange: `Z_ab = -0.8491`.
pub const Z_AB_DF1: f64 = -0.8491;

/// The exchange partners there are, by the names the programs take: the semilocal part and the
/// kernel's constant. The last two are fitted by their authors to pairs of molecules.
pub const PARTNERS: [(&str, super::functional::Functional, f64); 7] = {
    use super::functional::Functional as F;
    [
        ("pbe-df1", F::PbeXLdaC, Z_AB_DF1),
        ("df1", F::RevPbeXLdaC, Z_AB_DF1),
        ("cx", F::CxXLdaC, Z_AB_DF1),
        ("df2", F::Rpw86XLdaC, -1.887),
        ("rev-df2", F::B86rXLdaC, -1.887),
        ("optb88", F::B88oXLdaC, Z_AB_DF1),
        ("optb86b", F::B86bXLdaC, Z_AB_DF1),
    ]
};

/// The kernel's large-separation limit: `phi -> -C / (d1^2 d2^2 (d1^2 + d2^2))`
/// with `C = 12 (4 pi / 9)^3`, which is what makes the energy between two
/// distant pieces of density fall as `R^-6`.
pub const ASYMPTOTE_C: f64 = 12.0 * GAMMA * GAMMA * GAMMA;

/// A quadrature for the kernel's double integral over `a` and `b` on
/// `[0, a_max]`: Gauss-Legendre in `atan(a)`, which crowds points near the
/// origin where `nu` changes fastest and thins them where the integrand only
/// oscillates and decays.
pub struct KernelQuadrature {
    a: Vec<f64>,
    /// `W(a_i, a_j) a_i^2 a_j^2` times both weights, the part of the integrand
    /// that does not depend on `d1` or `d2`.
    w: Vec<f64>,
}

impl KernelQuadrature {
    pub fn new(points: usize, a_max: f64) -> KernelQuadrature {
        let (x, wx) = super::grid::gauss_legendre(points);
        let (lo, hi) = (0f64.atan(), a_max.atan());
        let (mid, half) = (0.5 * (lo + hi), 0.5 * (hi - lo));
        let a: Vec<f64> = x.iter().map(|t| (mid + half * t).tan()).collect();
        // d a = (1 + a^2) d atan(a).
        let wa: Vec<f64> = wx.iter().zip(&a).map(|(w, a)| w * half * (1.0 + a * a)).collect();
        let n = a.len();
        let mut w = vec![0.0; n * n];
        for i in 0..n {
            let (ai, si, ci) = (a[i], a[i].sin(), a[i].cos());
            for j in 0..n {
                let (aj, sj, cj) = (a[j], a[j].sin(), a[j].cos());
                // a^2 b^2 W(a, b) = 2 [...] / (a b).
                let bracket = (3.0 - ai * ai) * aj * cj * si + (3.0 - aj * aj) * ai * ci * sj + (ai * ai + aj * aj - 3.0) * si * sj - 3.0 * ai * aj * ci * cj;
                w[i * n + j] = wa[i] * wa[j] * 2.0 * bracket / (ai * aj);
            }
        }
        KernelQuadrature { a, w }
    }

    /// `phi(d1, d2)` by this quadrature.
    pub fn phi(&self, d1: f64, d2: f64) -> f64 {
        if d1 == 0.0 && d2 == 0.0 {
            return 0.0;
        }
        let nu = |y: f64, d: f64| -> f64 {
            if d == 0.0 {
                // h -> 1 as d -> 0 at fixed y.
                0.5 * y * y
            } else {
                let h = 1.0 - (-GAMMA * y * y / (d * d)).exp();
                if h > 0.0 { 0.5 * y * y / h } else { 0.5 * d * d / GAMMA }
            }
        };
        let n = self.a.len();
        let v1: Vec<f64> = self.a.iter().map(|&y| nu(y, d1)).collect();
        let v2: Vec<f64> = self.a.iter().map(|&y| nu(y, d2)).collect();
        let mut sum = 0.0;
        for i in 0..n {
            let (w_, y) = (v1[i], v2[i]);
            for j in 0..n {
                let (x, z) = (v1[j], v2[j]);
                let t = (1.0 / (w_ + x) + 1.0 / (y + z)) * (1.0 / ((w_ + y) * (x + z)) + 1.0 / ((w_ + z) * (y + x)));
                sum += t * self.w[i * n + j];
            }
        }
        sum / (PI * PI)
    }
}

/// The kernel's large-separation form.
pub fn phi_asymptotic(d1: f64, d2: f64) -> f64 {
    -ASYMPTOTE_C / (d1 * d1 * d2 * d2 * (d1 * d1 + d2 * d2))
}

/// Where both arguments are at least this, the kernel is its asymptote:
/// measured with the converged quadrature, `phi / asymptote` is 1.0000 at
/// `(12, 12)` and 0.9999 at `(8, 12)` and `(10, 15)`, and the quadrature
/// itself turns noisy on the vanishing values beyond. With one argument
/// small it is nothing like the asymptote — 0.005 at `(23.8, 0.24)` — so this
/// is a test on the smaller argument.
pub const ASYMPTOTIC_FROM: f64 = 12.0;

/// The quadrature the stored kernel is computed with: 1024 points to
/// `a_max = 256`. Measured against 4096 to 512, the kernel agrees to about
/// 1e-9 for `d` up to 6; with too few points for its range a quadrature
/// under-resolves the oscillating integrand (1024 to 1024 is off by 1e-6),
/// so the points scale with the range.
pub fn converged_quadrature() -> KernelQuadrature {
    KernelQuadrature::new(1024, 256.0)
}

/// The kernel tabulated on a square grid in `u = d / (1 + d)`, for each
/// argument from 0 to `d_max`, with bicubic interpolation between nodes.
pub struct KernelTable {
    /// Nodes per side.
    pub m: usize,
    pub d_max: f64,
    /// `phi` at `(u_i, u_j)`, row-major, symmetric.
    pub values: Vec<f64>,
    /// The interpolant as each cell's own polynomial, `sum_kl c[k][l] tx^k ty^l`
    /// in the cell's fractions, row-major over `(m - 1) x (m - 1)` cells: what
    /// [`KernelTable::row`] reads, in one place where the nodes are in four.
    cells: Vec<[[f64; 4]; 4]>,
}

impl KernelTable {
    fn u_max(d_max: f64) -> f64 {
        d_max / (1.0 + d_max)
    }

    /// The argument at node `i`.
    pub fn node(m: usize, d_max: f64, i: usize) -> f64 {
        let u = Self::u_max(d_max) * i as f64 / (m - 1) as f64;
        u / (1.0 - u)
    }

    /// Compute the table: `m (m + 1) / 2` kernel values, by symmetry, spread
    /// across threads.
    pub fn build(m: usize, d_max: f64, q: &KernelQuadrature) -> KernelTable {
        let pairs: Vec<(usize, usize)> = (0..m).flat_map(|i| (0..=i).map(move |j| (i, j))).collect();
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            idx.map(|k| {
                let (i, j) = pairs[k];
                (i, j, q.phi(Self::node(m, d_max, i), Self::node(m, d_max, j)))
            }).collect::<Vec<_>>()
        };
        let mut values = vec![0.0; m * m];
        for part in super::scf::parallel_interleaved(pairs.len(), &job) {
            for (i, j, v) in part {
                values[i * m + j] = v;
                values[j * m + i] = v;
            }
        }
        let mut table = KernelTable { m, d_max, values, cells: Vec::new() };
        // Catmull-Rom's weights by powers of the fraction.
        const W: [[f64; 4]; 4] = [[0.0, 1.0, 0.0, 0.0], [-0.5, 0.0, 0.5, 0.0], [1.0, -2.5, 2.0, -0.5], [-0.5, 1.5, -1.5, 0.5]];
        table.cells = (0..(m - 1) * (m - 1)).map(|at| {
            let (i, j) = ((at / (m - 1)) as isize, (at % (m - 1)) as isize);
            let v: [[f64; 4]; 4] = std::array::from_fn(|p| std::array::from_fn(|q| table.at(i - 1 + p as isize, j - 1 + q as isize)));
            let half: [[f64; 4]; 4] = std::array::from_fn(|k| std::array::from_fn(|q| (0..4).map(|p| W[k][p] * v[p][q]).sum()));
            std::array::from_fn(|k| std::array::from_fn(|l| (0..4).map(|q| W[l][q] * half[k][q]).sum()))
        }).collect();
        table
    }

    /// `phi(d1, d2)`: the asymptote where both are at least
    /// [`ASYMPTOTIC_FROM`], otherwise the table, with an argument beyond
    /// `d_max` held at `d_max` (where the kernel is of order 1e-7; what that
    /// does to an energy is measured by moving `d_max`).
    pub fn phi(&self, d1: f64, d2: f64) -> f64 {
        if d1.min(d2) >= ASYMPTOTIC_FROM {
            return phi_asymptotic(d1, d2);
        }
        let (d1, d2) = (d1.min(self.d_max), d2.min(self.d_max));
        let scale = (self.m - 1) as f64 / Self::u_max(self.d_max);
        let (x, y) = (d1 / (1.0 + d1) * scale, d2 / (1.0 + d2) * scale);
        self.bicubic(x, y)
    }

    /// [`KernelTable::phi`] without the hold at `d_max`: past it the table's edge is
    /// carried on by how the kernel falls with one large argument ([`KernelTable::beyond`]).
    pub fn phi_continued(&self, d1: f64, d2: f64) -> f64 {
        self.phi(d1, d2) * self.beyond(d1, d2).0
    }

    /// What the held value is to be multiplied by where one argument is past `d_max`
    /// and the other short of [`ASYMPTOTIC_FROM`] (one everywhere else), and its
    /// slopes with respect to `d1` and `d2`. In Dion's integrand a large argument's two
    /// frequencies are `d^2 / 2 gamma` each and leave `d^-4`; written
    /// `D^2 (m^2 + D^2) / (d^2 (m^2 + d^2))`, `D` the edge and `m` the other argument, it meets
    /// the asymptote where that takes over, where the held value is up to
    /// `(d / D)^4` too large and jumps.
    #[inline(always)]
    pub fn beyond(&self, d1: f64, d2: f64) -> (f64, f64, f64) {
        let (m, d) = (d1.min(d2), d1.max(d2));
        if d <= self.d_max || m >= ASYMPTOTIC_FROM {
            return (1.0, 0.0, 0.0);
        }
        let (m2, d2_, e2) = (m * m, d * d, self.d_max * self.d_max);
        let g = e2 * (m2 + e2) / (d2_ * (m2 + d2_));
        let by_m = g * 2.0 * m * (1.0 / (m2 + e2) - 1.0 / (m2 + d2_));
        let by_d = g * (-2.0 / d - 2.0 * d / (m2 + d2_));
        if d1 < d2 { (g, by_m, by_d) } else { (g, by_d, by_m) }
    }

    /// `phi(d1, d2)` and its partial derivatives with respect to `d1` and
    /// `d2`, of exactly the function [`KernelTable::phi`] evaluates: the
    /// interpolant's own derivatives inside the table, the asymptote's where
    /// it is used, and zero along an argument held at `d_max`.
    pub fn phi_and_slopes(&self, d1: f64, d2: f64) -> (f64, f64, f64) {
        if d1.min(d2) >= ASYMPTOTIC_FROM {
            let f = phi_asymptotic(d1, d2);
            let s = d1 * d1 + d2 * d2;
            return (f, f * (-2.0 / d1 - 2.0 * d1 / s), f * (-2.0 / d2 - 2.0 * d2 / s));
        }
        let (c1, c2) = (d1.min(self.d_max), d2.min(self.d_max));
        let scale = (self.m - 1) as f64 / Self::u_max(self.d_max);
        let (x, y) = (c1 / (1.0 + c1) * scale, c2 / (1.0 + c2) * scale);
        let (f, fx, fy) = self.bicubic_with_slopes(x, y);
        // dx / dd = scale / (1 + d)^2 inside the table, nothing past its edge.
        let gx = if d1 < self.d_max { scale / ((1.0 + c1) * (1.0 + c1)) } else { 0.0 };
        let gy = if d2 < self.d_max { scale / ((1.0 + c2) * (1.0 + c2)) } else { 0.0 };
        (f, fx * gx, fy * gy)
    }

    fn bicubic(&self, x: f64, y: f64) -> f64 {
        self.bicubic_with_slopes(x, y).0
    }

    /// The interpolant's cells, `m - 1` to a side: each a polynomial `sum_kl c[k][l]
    /// tx^k ty^l` in its own fractions.
    pub fn cells(&self) -> &[[[f64; 4]; 4]] {
        &self.cells
    }

    /// The value at a node, the grid continued one past either edge by linear
    /// extrapolation.
    fn at(&self, a: isize, b: isize) -> f64 {
        let m = self.m;
        let ext = |k: isize| -> (usize, usize, f64) {
            if k < 0 {
                (0, 1, -1.0)
            } else if k as usize >= m {
                (m - 1, m - 2, -1.0)
            } else {
                (k as usize, k as usize, 0.0)
            }
        };
        let (a0, a1, fa) = ext(a);
        let (b0, b1, fb) = ext(b);
        let v = |p: usize, q: usize| self.values[p * m + q];
        let base = v(a0, b0);
        let da = if fa != 0.0 { base - v(a1, b0) } else { 0.0 };
        let db = if fb != 0.0 { base - v(a0, b1) } else { 0.0 };
        base + da + db
    }

    /// One row of the double sum over the columns `range` within `reach`
    /// of the point at `r` (infinite for all of them), the kernel times `fade`: [`RowSums`]'s `a`, and `b`
    /// and `c` as `what` asks. Each kernel value is [`KernelTable::phi_and_slopes`]'s,
    /// eight columns at a time.
    pub fn row(&self, r: [f64; 3], q: f64, columns: &Columns, range: std::ops::Range<usize>, reach: f64, fade: Option<&Fade>, what: RowPart) -> RowSums {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx2") {
                // Safety: the processor has just been found to support AVX2.
                return unsafe { self.row_avx2(r, q, columns, range, reach, fade, what) };
            }
        }
        self.row_body(r, q, columns, range, reach, fade, what)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn row_avx2(&self, r: [f64; 3], q: f64, columns: &Columns, range: std::ops::Range<usize>, reach: f64, fade: Option<&Fade>, what: RowPart) -> RowSums {
        self.row_body(r, q, columns, range, reach, fade, what)
    }

    #[inline(always)]
    fn row_body(&self, r: [f64; 3], q: f64, columns: &Columns, range: std::ops::Range<usize>, reach: f64, fade: Option<&Fade>, what: RowPart) -> RowSums {
        const L: usize = 8;
        let n = range.end;
        let reach2 = reach * reach;
        let side = self.m - 1;
        let scale = side as f64 / Self::u_max(self.d_max);
        let (mut a, mut b, mut c) = ([0.0f64; L], [0.0f64; L], [[0.0f64; L]; 3]);
        let mut start = range.start;
        while start < n {
            let count = (n - start).min(L);
            // The columns, the last few filled up with ones that add nothing.
            let take = |v: &[f64], fill: f64| -> [f64; L] {
                if count == L { v[start..start + L].try_into().expect("eight") } else { std::array::from_fn(|l| if l < count { v[start + l] } else { fill }) }
            };
            let (x, y, z) = (take(&columns.r[0], r[0]), take(&columns.r[1], r[1]), take(&columns.r[2], r[2]));
            let (qj, wn) = (take(&columns.q, 1.0), take(&columns.wn, 0.0));
            start += L;
            let mut d = [[0.0; L]; 3];
            let (mut dist, mut d1, mut d2, mut within) = ([0.0; L], [0.0; L], [0.0; L], [0.0; L]);
            for l in 0..L {
                d[0][l] = r[0] - x[l];
                d[1][l] = r[1] - y[l];
                d[2][l] = r[2] - z[l];
                let r2 = d[0][l] * d[0][l] + d[1][l] * d[1][l] + d[2][l] * d[2][l];
                within[l] = if r2 <= reach2 { wn[l] } else { 0.0 };
                dist[l] = r2.sqrt();
                d1[l] = q * dist[l];
                d2[l] = qj[l] * dist[l];
            }
            let mut stepping = [0.0; L];
            // The asymptote, good where both are past it.
            let (mut f, mut f1, mut f2) = ([0.0; L], [0.0; L], [0.0; L]);
            let mut near = [false; L];
            for l in 0..L {
                near[l] = !(d1[l] >= ASYMPTOTIC_FROM && d2[l] >= ASYMPTOTIC_FROM) && within[l] != 0.0;
                let (e1, e2) = (d1[l].max(1e-3), d2[l].max(1e-3));
                let (p1, p2) = (e1 * e1, e2 * e2);
                let over = 1.0 / (p1 + p2);
                f[l] = -ASYMPTOTE_C * over / (p1 * p2);
                f1[l] = f[l] * (-2.0 / e1 - 2.0 * e1 * over);
                f2[l] = f[l] * (-2.0 / e2 - 2.0 * e2 * over);
            }
            if near.iter().any(|x| *x) {
                let (mut u, mut v, mut gu, mut gv) = ([0.0; L], [0.0; L], [0.0; L], [0.0; L]);
                for l in 0..L {
                    let (c1, c2) = (d1[l].min(self.d_max), d2[l].min(self.d_max));
                    let (t1, t2) = (1.0 / (1.0 + c1), 1.0 / (1.0 + c2));
                    u[l] = (c1 * t1 * scale).min(side as f64);
                    v[l] = (c2 * t2 * scale).min(side as f64);
                    gu[l] = if d1[l] < self.d_max { scale * t1 * t1 } else { 0.0 };
                    gv[l] = if d2[l] < self.d_max { scale * t2 * t2 } else { 0.0 };
                }
                for l in 0..L {
                    if !near[l] {
                        continue;
                    }
                    let (i, j) = ((u[l] as usize).min(side - 1), (v[l] as usize).min(side - 1));
                    let (tu, tv) = (u[l] - i as f64, v[l] - j as f64);
                    let cell = &self.cells[i * side + j];
                    let mut along = [0.0; 4];
                    for (e, x) in along.iter_mut().enumerate() {
                        *x = ((cell[3][e] * tu + cell[2][e]) * tu + cell[1][e]) * tu + cell[0][e];
                    }
                    f[l] = ((along[3] * tv + along[2]) * tv + along[1]) * tv + along[0];
                    if what != RowPart::Energy {
                        let mut turning = [0.0; 4];
                        for (e, x) in turning.iter_mut().enumerate() {
                            *x = (3.0 * cell[3][e] * tu + 2.0 * cell[2][e]) * tu + cell[1][e];
                        }
                        f1[l] = (((turning[3] * tv + turning[2]) * tv + turning[1]) * tv + turning[0]) * gu[l];
                        f2[l] = ((3.0 * along[3] * tv + 2.0 * along[2]) * tv + along[1]) * gv[l];
                    }
                }
            }
            if let Some(fade) = fade {
                for l in 0..L {
                    // Of the kernel as the far part has it, carried on past its table.
                    let (by, slope) = fade.at(dist[l]);
                    let (g, g1, g2) = self.beyond(d1[l], d2[l]);
                    f1[l] = by * (f1[l] * g + f[l] * g1);
                    f2[l] = by * (f2[l] * g + f[l] * g2);
                    stepping[l] = slope * g * f[l];
                    f[l] *= by * g;
                }
            }
            for l in 0..L {
                a[l] += within[l] * f[l];
            }
            if what != RowPart::Energy {
                for l in 0..L {
                    b[l] += within[l] * dist[l] * f1[l];
                }
            }
            if what == RowPart::Forces {
                for l in 0..L {
                    let radial = if dist[l] > 0.0 { within[l] * (q * f1[l] + qj[l] * f2[l] + stepping[l]) / dist[l] } else { 0.0 };
                    c[0][l] += radial * d[0][l];
                    c[1][l] += radial * d[1][l];
                    c[2][l] += radial * d[2][l];
                }
            }
        }
        RowSums { a: a.iter().sum(), b: b.iter().sum(), c: c.map(|c| c.iter().sum()) }
    }

    /// Catmull-Rom bicubic interpolation at fractional node position `(x, y)`,
    /// with the grid continued past its edges by linear extrapolation.
    fn bicubic_with_slopes(&self, x: f64, y: f64) -> (f64, f64, f64) {
        let m = self.m;
        let last = (m - 2) as f64;
        let (x, y) = (x.clamp(0.0, (m - 1) as f64), y.clamp(0.0, (m - 1) as f64));
        let (i, j) = (x.floor().min(last) as isize, y.floor().min(last) as isize);
        let (tx, ty) = (x - i as f64, y - j as f64);
        let w = |t: f64| -> [f64; 4] {
            let (t2, t3) = (t * t, t * t * t);
            [-0.5 * t3 + t2 - 0.5 * t, 1.5 * t3 - 2.5 * t2 + 1.0, -1.5 * t3 + 2.0 * t2 + 0.5 * t, 0.5 * t3 - 0.5 * t2]
        };
        let dw = |t: f64| -> [f64; 4] {
            let t2 = t * t;
            [-1.5 * t2 + 2.0 * t - 0.5, 4.5 * t2 - 5.0 * t, -4.5 * t2 + 4.0 * t + 0.5, 1.5 * t2 - t]
        };
        let (wx, wy, dwx, dwy) = (w(tx), w(ty), dw(tx), dw(ty));
        let (mut s, mut sx, mut sy) = (0.0, 0.0, 0.0);
        for p in 0..4 {
            for q in 0..4 {
                let v = self.at(i - 1 + p as isize, j - 1 + q as isize);
                s += wx[p] * wy[q] * v;
                sx += dwx[p] * wy[q] * v;
                sy += wx[p] * dwy[q] * v;
            }
        }
        (s, sx, sy)
    }
}

/// The electron density and the square of its gradient at every point of a
/// grid, for the total of both spins: what the non-local functional reads.
/// One entry per grid point, in the grid's order.
pub fn density_on(basis: &super::basis::Basis, batches: &super::scf::Batches, d_total: &super::linalg::Matrix, points: usize) -> Vec<(f64, f64)> {
    density_and_gradient_on(basis, batches, d_total, points).iter().map(|(n, g)| (*n, g[0] * g[0] + g[1] * g[1] + g[2] * g[2])).collect()
}

/// The total density and its gradient vector at every point of a grid.
pub fn density_and_gradient_on(basis: &super::basis::Basis, batches: &super::scf::Batches, d_total: &super::linalg::Matrix, points: usize) -> Vec<(f64, [f64; 3])> {
    super::linear::xc::density_and_gradient(basis, batches, d_total, points)
}

/// `q0`, the local wavevector the kernel's arguments are scaled by (Dion et
/// al. eq. 11-12): `q0 = -(4 pi / 3) eps_xc^0`, with `eps_xc^0` the uniform
/// gas's exchange-correlation energy per electron corrected by the gradient
/// expansion of exchange, `- eps_x^LDA (Z_ab / 9) s^2`, `s = |grad n| / (2 k_F n)`.
pub fn q0(n: f64, grad2: f64, z_ab: f64) -> f64 {
    let kf = (3.0 * PI * PI * n).powf(1.0 / 3.0);
    let s2 = grad2 / (4.0 * kf * kf * n * n);
    let ex = -3.0 * kf / (4.0 * PI);
    let ec = super::functional::lda_correlation_per_electron(n);
    -(4.0 * PI / 3.0) * (ex + ec - ex * (z_ab / 9.0) * s2)
}

/// [`q0`] and its derivatives with respect to `n` and to `|grad n|^2`.
/// Written out, `q0 = k_F - (4 pi / 3) eps_c - Z_ab |grad n|^2 / (36 k_F n^2)`.
pub fn q0_and_slopes(n: f64, grad2: f64, z_ab: f64) -> (f64, f64, f64) {
    let kf = (3.0 * PI * PI * n).powf(1.0 / 3.0);
    let (ec, dec) = super::functional::lda_correlation_per_electron_and_slope(n);
    let q = kf - (4.0 * PI / 3.0) * ec - z_ab * grad2 / (36.0 * kf * n * n);
    let dkf = kf / (3.0 * n);
    let dq_dn = dkf - (4.0 * PI / 3.0) * dec + 7.0 * z_ab * grad2 / (108.0 * kf * n * n * n);
    let dq_dg2 = -z_ab / (36.0 * kf * n * n);
    (q, dq_dn, dq_dg2)
}

/// One point of density as the non-local energy sees it: where it is, its
/// weight times its density, and its `q0`.
#[derive(Debug, Clone, Copy)]
pub struct Site {
    pub r: [f64; 3],
    pub wn: f64,
    pub q: f64,
}

/// The sites of a density on a grid, dropping points whose weighted density
/// is below `floor` — what that drops is measured by moving `floor`.
pub fn sites(grid: &super::grid::Grid, density: &[(f64, f64)], z_ab: f64, floor: f64) -> Vec<Site> {
    grid.points.iter().zip(&grid.weights).zip(density).filter_map(|((r, w), (n, g2))| {
        let wn = w * n;
        (*n > 0.0 && wn.abs() >= floor).then(|| Site { r: *r, wn, q: q0(*n, *g2, z_ab) })
    }).collect()
}

/// `E_c^nl = 1/2 sum_i sum_j w_i n_i w_j n_j phi(q_i r_ij, q_j r_ij)`, every
/// pair once and the diagonal (`r = 0`, `phi(0, 0)`) included as the product
/// quadrature has it. Rows are spread across threads, and each row's sum is
/// its own, added in row order, so the result does not depend on the thread
/// count.
pub fn nonlocal_energy(sites: &[Site], table: &KernelTable) -> f64 {
    let mut columns = Columns::default();
    sites.iter().for_each(|p| columns.push(p.r, p.wn, p.q));
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        idx.map(|i| {
            let a = &sites[i];
            (i, a.wn * (0.5 * a.wn * table.phi(0.0, 0.0) + table.row(a.r, a.q, &columns, i + 1..sites.len(), f64::INFINITY, None, RowPart::Energy).a))
        }).collect::<Vec<_>>()
    };
    let mut rows = vec![0.0; sites.len()];
    for part in super::scf::parallel_interleaved(sites.len(), &job) {
        for (i, v) in part {
            rows[i] = v;
        }
    }
    rows.iter().sum()
}

/// The `C6` the non-local energy gives two systems far apart:
/// `E -> -C6 / R^6` with `C6 = C sum_(i in A) sum_(j in B) w_i n_i w_j n_j /
/// (q_i^2 q_j^2 (q_i^2 + q_j^2))`, from the kernel's asymptote.
pub fn c6(a: &[Site], b: &[Site]) -> f64 {
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        idx.map(|i| {
            let s = &a[i];
            let q2 = s.q * s.q;
            (i, b.iter().map(|t| { let p2 = t.q * t.q; s.wn * t.wn / (q2 * p2 * (q2 + p2)) }).sum::<f64>())
        }).collect::<Vec<_>>()
    };
    let mut rows = vec![0.0; a.len()];
    for part in super::scf::parallel_interleaved(a.len(), &job) {
        for (i, v) in part {
            rows[i] = v;
        }
    }
    ASYMPTOTE_C * rows.iter().sum::<f64>()
}

/// The non-local energy and its derivatives at every grid point: what a
/// self-consistent field and its forces need.
pub struct Nonlocal {
    pub energy: f64,
    /// `dE / dn` at each grid point, per unit weight.
    pub v_n: Vec<f64>,
    /// `dE / d|grad n|^2` at each grid point, per unit weight.
    pub v_g2: Vec<f64>,
}

/// [`nonlocal_energy`] with its derivatives. For each kept point `i`, over
/// every kept point `j` (itself included, at `phi(0, 0)`):
/// `A_i = sum_j w_j n_j phi(q_i r, q_j r)` and
/// `B_i = sum_j w_j n_j r d1phi(q_i r, q_j r)`; then `E = 1/2 sum_i w_i n_i A_i`,
/// `dE/dn_i = w_i (A_i + n_i B_i dq_i/dn)` and
/// `dE/d|grad n|^2_i = w_i n_i B_i dq_i/d|grad n|^2`. Each row is its own sum
/// over every point, twice the kernel evaluations of visiting each pair once,
/// so that rows can run on any thread and the result does not depend on how
/// many there are.
pub fn nonlocal(grid: &super::grid::Grid, density: &[(f64, [f64; 3])], z_ab: f64, floor: f64, table: &KernelTable) -> Nonlocal {
    nonlocal_using(&*row_engine(), grid, density, z_ab, floor, table)
}

/// [`nonlocal`] with its rows computed by `engine`.
pub fn nonlocal_using(engine: &dyn RowEngine, grid: &super::grid::Grid, density: &[(f64, [f64; 3])], z_ab: f64, floor: f64, table: &KernelTable) -> Nonlocal {
    struct Point { at: usize, r: [f64; 3], wn: f64, n: f64, q: f64, dq_dn: f64, dq_dg2: f64 }
    let points: Vec<Point> = grid.points.iter().zip(&grid.weights).zip(density).enumerate().filter_map(|(at, ((r, w), (n, g)))| {
        let wn = w * n;
        if *n <= 0.0 || wn.abs() < floor {
            return None;
        }
        let (q, dq_dn, dq_dg2) = q0_and_slopes(*n, g[0] * g[0] + g[1] * g[1] + g[2] * g[2], z_ab);
        Some(Point { at, r: *r, wn, n: *n, q, dq_dn, dq_dg2 })
    }).collect();
    let row_points: Vec<RowPoint> = points.iter().map(|p| RowPoint { r: p.r, wn: p.wn, q: p.q }).collect();
    let ab: Vec<(f64, f64)> = engine.rows(&row_points, table, false).iter().map(|r| (r.a, r.b)).collect();
    let mut energy = 0.0;
    let mut v_n = vec![0.0; grid.points.len()];
    let mut v_g2 = vec![0.0; grid.points.len()];
    for (p, (sa, sb)) in points.iter().zip(&ab) {
        energy += 0.5 * p.wn * sa;
        v_n[p.at] = sa + p.n * sb * p.dq_dn;
        v_g2[p.at] = p.n * sb * p.dq_dg2;
    }
    Nonlocal { energy, v_n, v_g2 }
}

/// The non-local correlation's Kohn-Sham matrix, the same for both spins:
/// `V_mn = sum_p w_p [v_n phi_m phi_n + 2 v_g2 grad n . grad(phi_m phi_n)]`.
/// Made as the exchange-correlation's is (`linear::xc::matrix_of_slopes`).
pub fn nonlocal_matrix(basis: &super::basis::Basis, batches: &super::scf::Batches, density: &[(f64, [f64; 3])], nl: &Nonlocal) -> super::linalg::Matrix {
    nonlocal_matrix_sized(basis, batches, density, nl, basis.size)
}

/// [`nonlocal_matrix`] onto an `n x n` matrix, for batches that name cell
/// functions (`linear::periodic::box_batches`).
pub fn nonlocal_matrix_sized(basis: &super::basis::Basis, batches: &super::scf::Batches, density: &[(f64, [f64; 3])], nl: &Nonlocal, n: usize) -> super::linalg::Matrix {
    super::linear::xc::matrix_of_slopes(basis, batches, &nonlocal_slopes(batches, density, nl), n, true)
}

/// The slopes [`nonlocal_matrix`] is made of (`linear::follow::Slopes`).
pub(crate) fn nonlocal_slopes(batches: &super::scf::Batches, density: &[(f64, [f64; 3])], nl: &Nonlocal) -> [Vec<f64>; 4] {
    // V = M + M^T, M_ml = sum_p phi_m w (v_n phi_l / 2 + 2 v_g2 grad n . grad phi_l).
    let mut slopes: [Vec<f64>; 4] = std::array::from_fn(|_| vec![0.0; density.len()]);
    for ((_, ws, _, _), at) in batches.batches.iter().zip(&batches.indices) {
        for (w, &i) in ws.iter().zip(at) {
            slopes[0][i] = 0.5 * w * nl.v_n[i];
            for e in 0..3 {
                slopes[e + 1][i] = 2.0 * w * nl.v_g2[i] * density[i].1[e];
            }
        }
    }
    slopes
}

/// What a self-consistent field needs to include non-local correlation: its
/// gradient constant, its grid, and the floor below which a point's weighted
/// density is dropped.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NonlocalSpec {
    pub z_ab: f64,
    pub radial: usize,
    pub theta: usize,
    pub floor: f64,
    /// Whether the kink is taken off the double sum ([`Own`]).
    pub smooth: bool,
    /// In a box, how the kernel's far part is summed through the reciprocal lattice
    /// (`linear::vdw_far`); without it every pair to 30 bohr is summed as it stands. The
    /// two are not the same number: the waves carry the kernel on past its table's edge
    /// and to twice the cutoff, 7e-6 hartree in eight waters
    /// (`runs/e8f/hogg/children/dispersion.md`), so it is asked for and not assumed.
    pub far: Option<super::linear::vdw_far::FarSpec>,
}

impl NonlocalSpec {
    /// The setting a field is solved with: the coarse grid (20, 6) and the
    /// floor. Measured on the water dimer with vdW-DF2's kernel, solving with
    /// it and taking the final non-local energy on (50, 12) gives 4.8364
    /// kcal/mol against 4.836 solved at (50, 12) throughout, in a tenth of the
    /// time (211 s against 2140); (30, 8) gives 4.8359. The final grid is
    /// chosen separately, by the boiling points (PLAY.md E7).
    pub fn in_the_field(z_ab: f64) -> NonlocalSpec {
        NonlocalSpec { z_ab, radial: 20, theta: 6, floor: FLOOR, smooth: false, far: None }
    }

    /// With the kink taken off, on the grid (20, 10), which leaves nothing for a
    /// finer one to do. A molecule's own energy, which must not change as it turns
    /// against the grid's fixed directions, spreads by 0.004 kcal/mol for carbon
    /// dioxide and 0.002 for water, where the sum as it stands spreads by 0.32 and
    /// 0.25 on (20, 6) and 0.03 and 0.05 on (50, 12); (20, 6) with the kink off is
    /// not enough, 0.05 and 0.02 (`runs/e8f/hogg/partners.md`).
    pub fn smooth(z_ab: f64) -> NonlocalSpec {
        NonlocalSpec { theta: 10, smooth: true, ..NonlocalSpec::in_the_field(z_ab) }
    }
}

/// The kernel table every solve shares: 128 x 128 to `d = 64`, built from the
/// converged quadrature the first time it is asked for (about 4 s) and kept
/// for the life of the process.
pub fn kernel_table() -> &'static KernelTable {
    static TABLE: std::sync::OnceLock<KernelTable> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| KernelTable::build(128, 64.0, &converged_quadrature()))
}

/// The density floor the owner set for the non-local term: points whose
/// weighted density is below it are dropped. Measured on the water dimer at
/// (50, 12), it drops a quarter of the points and moves the non-local binding
/// by 0.00001 kcal/mol.
pub const FLOOR: f64 = 1e-8;

/// The non-local energy of a solved problem's density, evaluated afresh on a
/// grid of its own: the field is solved with a coarse non-local grid and the
/// final energy taken on a fine one (PLAY.md E7). Returns the solution's total
/// energy with its non-local part replaced by this one.
pub fn energy_on_finer_grid(problem: &super::scf::Problem, solution: &super::scf::Solution, radial: usize, theta: usize) -> f64 {
    let spec = problem.nonlocal.expect("a problem with non-local correlation");
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let grid = super::grid::molecular_pruned(&atoms, radial, theta, false);
    let batches = super::scf::Batches::new(&problem.basis, &grid);
    let mut d = solution.density_alpha.clone();
    for k in 0..d.a.len() {
        d.a[k] += solution.density_beta.a[k];
    }
    let dens = density_and_gradient_on(&problem.basis, &batches, &d, grid.points.len());
    let mut fine = NonlocalForces { nl: nonlocal_using(&*fine_row_engine(), &grid, &dens, spec.z_ab, spec.floor, kernel_table()), de_dw: vec![0.0; dens.len()], de_dr: Vec::new() };
    if spec.smooth {
        take_kink_off(&mut fine, &grid, &dens, spec.z_ab, spec.floor, None, None, false);
    }
    let fine = fine.nl.energy;
    solution.energy - solution.nonlocal + fine
}

/// What the non-local forces need at each grid point, besides
/// [`Nonlocal`]'s derivatives: `dE/dw` (for the partition weights moving),
/// which is `n_i A_i`, and `dE/dr_i` at fixed density (for the points moving
/// apart), which is `w_i n_i sum_j w_j n_j (q_i d1phi + q_j d2phi) (r_i - r_j) / r_ij`
/// — a pair appears in both orders in the double sum, which is what the
/// energy's one half cancels.
pub struct NonlocalForces {
    pub nl: Nonlocal,
    pub de_dw: Vec<f64>,
    pub de_dr: Vec<[f64; 3]>,
}

/// [`nonlocal`] with what its forces need, by the same rows.
pub fn nonlocal_for_forces(grid: &super::grid::Grid, density: &[(f64, [f64; 3])], z_ab: f64, floor: f64, table: &KernelTable) -> NonlocalForces {
    struct Point { at: usize, r: [f64; 3], wn: f64, n: f64, q: f64, dq_dn: f64, dq_dg2: f64 }
    let points: Vec<Point> = grid.points.iter().zip(&grid.weights).zip(density).enumerate().filter_map(|(at, ((r, w), (n, g)))| {
        let wn = w * n;
        if *n <= 0.0 || wn.abs() < floor {
            return None;
        }
        let (q, dq_dn, dq_dg2) = q0_and_slopes(*n, g[0] * g[0] + g[1] * g[1] + g[2] * g[2], z_ab);
        Some(Point { at, r: *r, wn, n: *n, q, dq_dn, dq_dg2 })
    }).collect();
    let row_points: Vec<RowPoint> = points.iter().map(|p| RowPoint { r: p.r, wn: p.wn, q: p.q }).collect();
    let rows: Vec<(f64, f64, [f64; 3])> = row_engine().rows(&row_points, table, true).iter().map(|r| (r.a, r.b, r.c)).collect();
    let m = grid.points.len();
    let (mut energy, mut v_n, mut v_g2, mut de_dw, mut de_dr) = (0.0, vec![0.0; m], vec![0.0; m], vec![0.0; m], vec![[0.0; 3]; m]);
    for (p, (sa, sb, sc)) in points.iter().zip(&rows) {
        energy += 0.5 * p.wn * sa;
        v_n[p.at] = sa + p.n * sb * p.dq_dn;
        v_g2[p.at] = p.n * sb * p.dq_dg2;
        de_dw[p.at] = p.n * sa;
        de_dr[p.at] = [p.wn * sc[0], p.wn * sc[1], p.wn * sc[2]];
    }
    NonlocalForces { nl: Nonlocal { energy, v_n, v_g2 }, de_dw, de_dr }
}

/// One kept point as the row sums read it: where it is, its weight times its
/// density, and its `q0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RowPoint {
    pub r: [f64; 3],
    pub wn: f64,
    pub q: f64,
}

/// What a row is asked for: `a`; `a` and `b`; or all three.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RowPart {
    Energy,
    Field,
    Forces,
}

/// Points as [`KernelTable::row`] reads them, each number in a list of its own.
#[derive(Debug, Clone, Default)]
pub struct Columns {
    pub r: [Vec<f64>; 3],
    pub wn: Vec<f64>,
    pub q: Vec<f64>,
}

impl Columns {
    pub fn push(&mut self, r: [f64; 3], wn: f64, q: f64) {
        for (to, x) in self.r.iter_mut().zip(r) {
            to.push(x);
        }
        self.wn.push(wn);
        self.q.push(q);
    }
}

/// A smooth step in the distance, one below `from` and nothing past `to`: what cuts
/// the kernel into a near part and a far one (`linear::vdw_far`). Its slope is a
/// Kaiser-Bessel window, the shape whose own waves end soonest for its width.
#[derive(Debug, Clone)]
pub struct Fade {
    pub from: f64,
    pub to: f64,
    /// A cubic to each step between.
    pub cells: Vec<[f64; 4]>,
}

impl Fade {
    /// `beta` is the wave number at which the step's waves end times half its width.
    pub fn new(from: f64, to: f64, beta: f64) -> Fade {
        const N: usize = 1024;
        let i0 = |x: f64| {
            let (mut sum, mut term, mut k) = (1.0f64, 1.0f64, 1.0);
            while term > 1e-17 * sum {
                term *= 0.25 * x * x / (k * k);
                sum += term;
                k += 1.0;
            }
            sum
        };
        let window = |z: f64| i0(beta * (1.0 - z * z).max(0.0).sqrt());
        let (x, w) = super::grid::gauss_legendre(8);
        let long = 2.0 / N as f64;
        let mut below = vec![0.0];
        for i in 0..N {
            let part: f64 = x.iter().zip(&w).map(|(x, w)| 0.5 * long * w * window(-1.0 + long * (i as f64 + 0.5 * (1.0 + x)))).sum();
            below.push(below[i] + part);
        }
        let all = below[N];
        let node = |i: usize| (1.0 - below[i] / all, -window(-1.0 + long * i as f64) / all * long);
        let cells = (0..N).map(|i| {
            let ((a, da), (b, db)) = (node(i), node(i + 1));
            [a, da, 3.0 * (b - a) - (2.0 * da + db), 2.0 * (a - b) + (da + db)]
        }).collect();
        Fade { from, to, cells }
    }

    /// The step and its slope at `r`.
    #[inline(always)]
    pub fn at(&self, r: f64) -> (f64, f64) {
        let per = self.cells.len() as f64 / (self.to - self.from);
        let x = (r - self.from) * per;
        if x <= 0.0 {
            return (1.0, 0.0);
        }
        if r >= self.to {
            return (0.0, 0.0);
        }
        let i = (x as usize).min(self.cells.len() - 1);
        let (t, c) = (x - i as f64, &self.cells[i]);
        (((c[3] * t + c[2]) * t + c[1]) * t + c[0], ((3.0 * c[3] * t + 2.0 * c[2]) * t + c[1]) * per)
    }
}

/// One row of the double sum, over every point `j` (the row's own included):
/// `a = sum_j w_j n_j phi(q_i r, q_j r)`, `b = sum_j w_j n_j r d1phi`, and,
/// when asked for, `c = sum_j w_j n_j (q_i d1phi + q_j d2phi) (r_i - r_j) / r`.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct RowSums {
    pub a: f64,
    pub b: f64,
    pub c: [f64; 3],
}

/// What computes the double sum's rows: the one part of the non-local term
/// that grows as the square of the points, kept behind this so that it can be
/// done elsewhere. The CPU's ([`CpuRows`]) is the default and the reference;
/// the owner had a single-precision GPU one built (`gpu/`, PLAY.md E7), whose
/// precision is to be measured after E8. The core crate carries no GPU code:
/// a program that wants one installs it with [`set_row_engine`].
pub trait RowEngine: Send + Sync {
    /// Every row, in the order of `points`, over the columns `among` that lie within
    /// `reach` of its point; `c` only when `with_c`.
    fn rows_among(&self, points: &[RowPoint], among: &Columns, reach: f64, table: &KernelTable, with_c: bool) -> Vec<RowSums>;
    /// The rows of the near part alone: `fade` times the kernel carried on past its table
    /// ([`KernelTable::phi_continued`]), over the columns within the step's end.
    fn near_rows(&self, points: &[RowPoint], among: &Columns, fade: &Fade, table: &KernelTable, with_c: bool) -> Vec<RowSums> {
        rows_by_blocks(points, among, fade.to, Some(fade), table, with_c)
    }
    /// Every row over the points themselves.
    fn rows(&self, points: &[RowPoint], table: &KernelTable, with_c: bool) -> Vec<RowSums> {
        let mut among = Columns::default();
        points.iter().for_each(|p| among.push(p.r, p.wn, p.q));
        self.rows_among(points, &among, f64::INFINITY, table, with_c)
    }
    /// The rows of [`Own`]'s sums, over every column its reach takes in.
    fn own_rows(&self, points: &[OwnPoint], among: &OwnColumns, with_c: bool) -> Vec<OwnRow> {
        own_rows_by_blocks(points, among, None, with_c)
    }
    /// The same of `fade` times `psi`, over the columns within the step's end.
    fn own_near_rows(&self, points: &[OwnPoint], among: &OwnColumns, fade: &Fade, with_c: bool) -> Vec<OwnRow> {
        own_rows_by_blocks(points, among, Some(fade), with_c)
    }
    /// A name for reports.
    fn name(&self) -> &str;
}

/// The processor's rows, whole blocks of columns out of reach passed over.
fn rows_by_blocks(points: &[RowPoint], among: &Columns, reach: f64, fade: Option<&Fade>, table: &KernelTable, with_c: bool) -> Vec<RowSums> {
    let what = if with_c { RowPart::Forces } else { RowPart::Field };
    let blocks = blocks([&among.r[0], &among.r[1], &among.r[2]], |_| 0.0);
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        idx.map(|i| {
            let mut row = RowSums::default();
            for range in within(&blocks, among.wn.len(), points[i].r, reach, false) {
                let some = table.row(points[i].r, points[i].q, among, range, reach, fade, what);
                row.a += some.a;
                row.b += some.b;
                row.c.iter_mut().zip(some.c).for_each(|(x, y)| *x += y);
            }
            (i, row)
        }).collect::<Vec<_>>()
    };
    let mut rows = vec![RowSums::default(); points.len()];
    for part in super::scf::parallel_interleaved(points.len(), &job) {
        for (i, r) in part {
            rows[i] = r;
        }
    }
    rows
}

/// The processor's rows of [`Own`]'s sums, whole blocks of columns out of reach passed
/// over.
fn own_rows_by_blocks(points: &[OwnPoint], among: &OwnColumns, fade: Option<&Fade>, with_c: bool) -> Vec<OwnRow> {
    let end = fade.map_or(f64::INFINITY, |f| f.to);
    let mut blocks = own_blocks(among);
    blocks.iter_mut().for_each(|b| b.reach = b.reach.min(end));
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        idx.map(|i| {
            let mut row = OwnRow::default();
            let mine = if points[i].n2 > 0.0 { (OWN_REACH / points[i].q).min(end) } else { 0.0 };
            for range in within(&blocks, among.w.len(), points[i].r, mine, with_c) {
                own().row(&points[i], among, range, fade, with_c, &mut row);
            }
            (i, row)
        }).collect::<Vec<_>>()
    };
    let mut rows = vec![OwnRow::default(); points.len()];
    for (i, r) in super::scf::parallel_interleaved(points.len(), &job).into_iter().flatten() {
        rows[i] = r;
    }
    rows
}

/// The rows on the CPU, in double precision, each row its own sum in the
/// order of `points` so the result does not depend on the thread count.
pub struct CpuRows;

impl RowEngine for CpuRows {
    fn rows_among(&self, points: &[RowPoint], among: &Columns, reach: f64, table: &KernelTable, with_c: bool) -> Vec<RowSums> {
        rows_by_blocks(points, among, reach, None, table, with_c)
    }

    fn name(&self) -> &str {
        "cpu (f64)"
    }
}

static ROW_ENGINE: std::sync::Mutex<Option<std::sync::Arc<dyn RowEngine>>> = std::sync::Mutex::new(None);

/// Install what computes the double sum's rows for this process; `None`
/// goes back to the CPU's.
pub fn set_row_engine(engine: Option<std::sync::Arc<dyn RowEngine>>) {
    *ROW_ENGINE.lock().expect("the row engine") = engine;
}

static FINE_ROW_ENGINE: std::sync::Mutex<Option<std::sync::Arc<dyn RowEngine>>> = std::sync::Mutex::new(None);

/// Install what computes the rows of the *final* fine-grid non-local energy
/// ([`energy_on_finer_grid`]) alone, leaving the self-consistent field's on
/// whatever [`set_row_engine`] says: the GPU's single-precision rows can be
/// taken for the one evaluation that is 23% of a pair's time while the field,
/// whose potential must converge, keeps double precision. `None` goes back to
/// following [`set_row_engine`].
pub fn set_fine_row_engine(engine: Option<std::sync::Arc<dyn RowEngine>>) {
    *FINE_ROW_ENGINE.lock().expect("the fine row engine") = engine;
}

/// What computes the final fine-grid rows: its own engine if one is
/// installed, otherwise [`row_engine`].
pub fn fine_row_engine() -> std::sync::Arc<dyn RowEngine> {
    FINE_ROW_ENGINE.lock().expect("the fine row engine").clone().unwrap_or_else(row_engine)
}

/// Whether the rows are made by an engine installed for them and not the processor.
pub(crate) fn has_row_engine() -> bool {
    ROW_ENGINE.lock().expect("the row engine").is_some()
}

/// What computes the rows now: the installed engine, or the CPU's.
pub fn row_engine() -> std::sync::Arc<dyn RowEngine> {
    ROW_ENGINE.lock().expect("the row engine").clone().unwrap_or_else(|| std::sync::Arc::new(CpuRows))
}


/// Each point's own uniform gas: what takes the kink off the double sum.
///
/// The kernel depends on `|r - r'|`, which has a kink where the two points meet,
/// and a grid's sum over a kink converges slowly: at (20, 6) the water dimer's
/// non-local binding is 0.19 kcal/mol out of 1.6 too large and at (75, 18) still
/// 0.01. The kink is that of a uniform gas of the point's own density, whose
/// integral is known, so that is subtracted from the sum and put back:
///
/// `E += 1/2 sum_i w_i n_i^2 [K / q_i^3 - sum_j w_j psi(q_i r_ij)]`,
/// `psi(D) = phi(D, D) (1 - (D / 12)^2)^8`, `K` the integral of `psi` over all space.
///
/// Nothing is fitted and nothing added: the bracket is the error the grid makes in
/// an integral that is known, and is zero for a grid that makes none. The window
/// only keeps the sum near its point, and how wide it is is not felt (Gaussians of
/// range 3 to 7, this one being nearly that of 4.2, moved the binding above by 0.004
/// at (20, 6) and 0.001 at (30, 8)). It ends smoothly: a Gaussian cut off where it
/// was 1e-4 left the potential 3e-6 of itself from the energy's derivative.
pub struct Own {
    /// `psi`, a cubic to each step of `D`.
    pub cells: Vec<[f64; 4]>,
    /// `K`.
    pub integral: f64,
}

/// Where `psi` ends.
pub const OWN_REACH: f64 = 12.0;
/// Steps of `D` to one.
pub const OWN_STEPS: f64 = 128.0;

/// The process's one ([`kernel_table`]'s own).
pub fn own() -> &'static Own {
    static OWN: std::sync::OnceLock<Own> = std::sync::OnceLock::new();
    OWN.get_or_init(|| Own::build(kernel_table()))
}

/// A point as [`Own`]'s rows see it: `n2` is its density squared, zero for a point
/// that has no term of its own.
#[derive(Debug, Clone, Copy)]
pub struct OwnPoint {
    pub r: [f64; 3],
    pub q: f64,
    pub n2: f64,
}

/// The columns: every point of the grid with its weight, and in a box its images.
#[derive(Debug, Clone, Default)]
pub struct OwnColumns {
    pub r: [Vec<f64>; 3],
    pub w: Vec<f64>,
    pub q: Vec<f64>,
    pub n2: Vec<f64>,
}

impl OwnColumns {
    pub fn push(&mut self, r: [f64; 3], w: f64, q: f64, n2: f64) {
        for (to, x) in self.r.iter_mut().zip(r) {
            to.push(x);
        }
        self.w.push(w);
        self.q.push(q);
        self.n2.push(n2);
    }
}

/// One row: `s = sum_j w_j psi(q_i r)`, `s1 = sum_j w_j r psi'(q_i r)`, and for the
/// forces `t = sum_j w_j n_j^2 psi(q_j r)`, the point seen from the others, and
/// `c = sum_j w_j (n_i^2 q_i psi'(q_i r) + n_j^2 q_j psi'(q_j r)) (r_i - r_j) / r`.
#[derive(Debug, Clone, Copy, Default)]
pub struct OwnRow {
    pub s: f64,
    pub s1: f64,
    pub t: f64,
    pub c: [f64; 3],
}

impl Own {
    pub fn build(table: &KernelTable) -> Own {
        let h = 1.0 / OWN_STEPS;
        let psi = |d: f64| {
            let (f, a, b) = table.phi_and_slopes(d, d);
            let x = 1.0 - (d / OWN_REACH).powi(2);
            (f * x.powi(8), (a + b) * x.powi(8) - 16.0 * d / (OWN_REACH * OWN_REACH) * x.powi(7) * f)
        };
        let nodes: Vec<(f64, f64)> = (0..=(OWN_REACH * OWN_STEPS) as usize).map(|i| psi(i as f64 * h)).collect();
        // Hermite's cubic in the fraction of a step.
        let cells: Vec<[f64; 4]> = nodes.windows(2).map(|p| {
            let ((a, da), (b, db)) = (p[0], p[1]);
            [a, h * da, 3.0 * (b - a) - h * (2.0 * da + db), 2.0 * (a - b) + h * (da + db)]
        }).collect();
        // Of the cubics themselves, 4 pi D^2 against each term.
        let integral = cells.iter().enumerate().map(|(i, c)| {
            let i = i as f64;
            (0..4).map(|k| {
                let k1 = k as f64;
                c[k] * (i * i / (k1 + 1.0) + 2.0 * i / (k1 + 2.0) + 1.0 / (k1 + 3.0))
            }).sum::<f64>()
        }).sum::<f64>() * 4.0 * PI * h.powi(3);
        Own { cells, integral }
    }

    /// `psi` and its slope, for `d` below [`OWN_REACH`].
    #[inline(always)]
    pub fn at(&self, d: f64) -> (f64, f64) {
        let x = d * OWN_STEPS;
        let i = (x as usize).min(self.cells.len() - 1);
        let (t, c) = (x - i as f64, &self.cells[i]);
        (((c[3] * t + c[2]) * t + c[1]) * t + c[0], ((3.0 * c[3] * t + 2.0 * c[2]) * t + c[1]) * OWN_STEPS)
    }

    fn row(&self, p: &OwnPoint, among: &OwnColumns, range: std::ops::Range<usize>, fade: Option<&Fade>, with_c: bool, out: &mut OwnRow) {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx2") {
                // Safety: the processor has just been found to support AVX2.
                return unsafe { self.row_avx2(p, among, range, fade, with_c, out) };
            }
        }
        self.row_body(p, among, range, fade, with_c, out)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn row_avx2(&self, p: &OwnPoint, among: &OwnColumns, range: std::ops::Range<usize>, fade: Option<&Fade>, with_c: bool, out: &mut OwnRow) {
        self.row_body(p, among, range, fade, with_c, out)
    }

    #[inline(always)]
    fn row_body(&self, p: &OwnPoint, among: &OwnColumns, range: std::ops::Range<usize>, fade: Option<&Fade>, with_c: bool, out: &mut OwnRow) {
        const L: usize = 16;
        let most = OWN_REACH * OWN_REACH;
        let end2 = fade.map_or(f64::INFINITY, |f| f.to * f.to);
        let q2 = p.q * p.q;
        if p.n2 == 0.0 && !with_c {
            return;
        }
        for from in range.clone().step_by(L) {
            let to = (from + L).min(range.end);
            // Most columns are out of reach, sixteen at a time.
            let (mut r2, mut mine, mut theirs) = ([0.0f64; L], false, false);
            let (x, y, z, q, n2) = (&among.r[0][from..to], &among.r[1][from..to], &among.r[2][from..to], &among.q[from..to], &among.n2[from..to]);
            for l in 0..to - from {
                let (a, b, c) = (p.r[0] - x[l], p.r[1] - y[l], p.r[2] - z[l]);
                r2[l] = a * a + b * b + c * c;
                mine |= (r2[l] * q2 < most) & (r2[l] < end2);
                theirs |= (r2[l] * q[l] * q[l] < most) & (n2[l] > 0.0) & (r2[l] < end2);
            }
            if !((mine && p.n2 > 0.0) || (theirs && with_c)) {
                continue;
            }
            for l in 0..to - from {
                if r2[l] >= end2 {
                    continue;
                }
                let (r, w) = (r2[l].sqrt(), among.w[from + l]);
                let (by, step) = fade.map_or((1.0, 0.0), |f| f.at(r));
                let mut slope = 0.0;
                if p.n2 > 0.0 && r2[l] * q2 < most {
                    let (f, d) = self.at(p.q * r);
                    out.s += w * f * by;
                    out.s1 += w * r * d * by;
                    slope = p.n2 * (p.q * d * by + f * step);
                }
                if with_c && n2[l] > 0.0 && r2[l] * q[l] * q[l] < most {
                    let (f, d) = self.at(q[l] * r);
                    out.t += w * n2[l] * f * by;
                    slope += n2[l] * (q[l] * d * by + f * step);
                }
                if with_c && r > 0.0 {
                    let radial = w * slope / r;
                    out.c[0] += radial * (p.r[0] - x[l]);
                    out.c[1] += radial * (p.r[1] - y[l]);
                    out.c[2] += radial * (p.r[2] - z[l]);
                }
            }
        }
    }
}

/// Takes the kink off `f`, a double sum made on `grid` for `density`
/// ([`Own`]). In a box `edges` are its cell and how far its images go; with `far` what
/// is past its step is summed through the waves (`linear::vdw_far`), the same sums.
pub fn take_kink_off(f: &mut NonlocalForces, grid: &super::grid::Grid, density: &[(f64, [f64; 3])], z_ab: f64, floor: f64, edges: Option<(&Cell, f64)>, far: Option<&super::linear::vdw_far::FarSpec>, with_c: bool) {
    let reach = edges.map_or(f64::INFINITY, |e| e.1);
    let place = |r: &[f64; 3]| edges.map_or(*r, |(l, _)| wrapped(*r, l));
    let mut slopes = Vec::with_capacity(density.len());
    let points: Vec<OwnPoint> = grid.points.iter().zip(&grid.weights).zip(density).map(|((r, w), (n, g))| {
        if *n <= 0.0 || (w * n).abs() < floor {
            slopes.push((0.0, 0.0));
            return OwnPoint { r: place(r), q: 1.0, n2: 0.0 };
        }
        let (q, dn, dg2) = q0_and_slopes(*n, g[0] * g[0] + g[1] * g[1] + g[2] * g[2], z_ab);
        slopes.push((dn, dg2));
        // Where the gas is so thin that its own term would reach past the images
        // there is nothing of it to correct.
        OwnPoint { r: place(r), q, n2: if q * reach >= OWN_REACH { n * n } else { 0.0 } }
    }).collect();
    // Neighbours in space next to one another, so that whole blocks are out of reach.
    let order = by_place(&points.iter().map(|p| p.r).collect::<Vec<_>>());
    let sorted: Vec<OwnPoint> = order.iter().map(|&i| points[i]).collect();
    let mut among = OwnColumns::default();
    let far = far.filter(|_| edges.is_some());
    let fade = far.map(|f| f.fade());
    match edges {
        None => sorted.iter().zip(&order).for_each(|(p, &i)| among.push(p.r, grid.weights[i], p.q, p.n2)),
        Some((l, reach)) => whole_blocks(&sorted.iter().map(|p| p.r).collect::<Vec<_>>(), l, fade.as_ref().map_or(reach, |f| f.to), |r, i| match i {
            Some(i) => among.push(r, grid.weights[order[i]], sorted[i].q, sorted[i].n2),
            None => among.push(r, 0.0, 1.0, 0.0),
        }),
    }
    let k = own().integral;
    let rows = match (far, &fade, edges) {
        (Some(spec), Some(fade), Some((l, _))) => {
            let mut rows = row_engine().own_near_rows(&sorted, &among, fade, with_c);
            let w: Vec<f64> = order.iter().map(|&i| grid.weights[i]).collect();
            for (row, more) in rows.iter_mut().zip(super::linear::vdw_far::far_own_rows(&sorted, &w, l, fade, spec, with_c)) {
                row.s += more.s;
                row.s1 += more.s1;
                row.t += more.t;
                row.c.iter_mut().zip(more.c).for_each(|(x, y)| *x += y);
            }
            rows
        }
        _ => row_engine().own_rows(&sorted, &among, with_c),
    };
    for (row, &i) in rows.iter().zip(&order) {
        let (p, w, n, (dn, dg2)) = (&points[i], grid.weights[i], density[i].0, slopes[i]);
        if p.n2 > 0.0 {
            let left = k / p.q.powi(3) - row.s;
            // By q, and through it by the density and its gradient.
            let by_q = 0.5 * p.n2 * (-3.0 * k / p.q.powi(4) - row.s1);
            f.nl.energy += 0.5 * w * p.n2 * left;
            f.nl.v_n[i] += n * left + by_q * dn;
            f.nl.v_g2[i] += by_q * dg2;
            f.de_dw[i] += 0.5 * p.n2 * left;
        }
        if with_c {
            f.de_dw[i] -= 0.5 * row.t;
            for e in 0..3 {
                f.de_dr[i][e] -= 0.5 * w * row.c[e];
            }
        }
    }
}

/// The non-local term as `spec` has it, with what its forces need if `with_c`.
pub fn nonlocal_of(grid: &super::grid::Grid, density: &[(f64, [f64; 3])], spec: &NonlocalSpec, with_c: bool) -> NonlocalForces {
    let mut f = if with_c {
        nonlocal_for_forces(grid, density, spec.z_ab, spec.floor, kernel_table())
    } else {
        NonlocalForces { nl: nonlocal(grid, density, spec.z_ab, spec.floor, kernel_table()), de_dw: vec![0.0; density.len()], de_dr: Vec::new() }
    };
    if spec.smooth {
        take_kink_off(&mut f, grid, density, spec.z_ab, spec.floor, None, None, with_c);
    }
    f
}

/// `r` moved into the cell by lattice vectors.
pub(super) fn wrapped(r: [f64; 3], cell: &Cell) -> [f64; 3] {
    cell.brought_in(r).0
}

/// How far `y` is from the cell; of one that leans, from the planes of its faces, which is no further.
pub(super) fn outside(y: [f64; 3], cell: &Cell) -> f64 {
    let edges = cell.lengths;
    if !cell.is_square() {
        let (y, apart) = (cell.upright(y), cell.apart());
        return (0..3).map(|k| (-y[k]).max(y[k] - edges[k]) / edges[k] * apart[k]).fold(0.0, f64::max);
    }
    (0..3).map(|k| (-y[k]).max(y[k] - edges[k]).max(0.0).powi(2)).sum::<f64>().sqrt()
}

/// The lattice vectors whose images of the cell come within `reach` of it.
pub(super) fn images(cell: &Cell, reach: f64) -> Vec<[f64; 3]> {
    let edges = cell.apart();
    let span: [i64; 3] = std::array::from_fn(|k| (reach / edges[k]).ceil() as i64);
    let mut out = Vec::new();
    for i in -span[0]..=span[0] {
        for j in -span[1]..=span[1] {
            for k in -span[2]..=span[2] {
                let t = [i, j, k];
                let gaps = (0..3).map(|e| (t[e].abs() - 1).max(0) as f64 * edges[e]);
                // Between planes that are not square to each other only the widest gap is sure.
                let gap = if cell.is_square() { gaps.map(|g| g.powi(2)).sum::<f64>().sqrt() } else { gaps.fold(0.0, f64::max) };
                if gap <= reach {
                    out.push(cell.vector(t));
                }
            }
        }
    }
    out
}

/// The images of `r`, points of the cell in order of place, that may come within
/// `reach` of it: `push(position, Some(which))`, a whole block at a time, a short one
/// filled up with `None`s. A column's block is then a row's moved by a lattice vector,
/// and a point's own column stands exactly where it does (held to single precision
/// from blocks of its own, it was a rounding error away, in no true direction).
pub(super) fn whole_blocks(r: &[[f64; 3]], cell: &Cell, reach: f64, mut push: impl FnMut([f64; 3], Option<usize>)) {
    let by: [Vec<f64>; 3] = std::array::from_fn(|k| r.iter().map(|p| p[k]).collect());
    let blocks = blocks([&by[0], &by[1], &by[2]], |_| 0.0);
    for t in images(cell, reach) {
        let moved = |p: [f64; 3]| -> [f64; 3] { std::array::from_fn(|k| p[k] + t[k]) };
        for (b, block) in blocks.iter().enumerate() {
            if outside(moved(block.centre), cell) - block.radius > reach {
                continue;
            }
            for i in b * BLOCK..(b + 1) * BLOCK {
                if i < r.len() { push(moved(r[i]), Some(i)) } else { push(moved(r[b * BLOCK]), None) }
            }
        }
    }
}

/// The points' order along a curve that keeps neighbours together (Morton's).
pub(super) fn by_place(r: &[[f64; 3]]) -> Vec<usize> {
    let lo: [f64; 3] = std::array::from_fn(|k| r.iter().map(|p| p[k]).fold(f64::INFINITY, f64::min));
    let hi: [f64; 3] = std::array::from_fn(|k| r.iter().map(|p| p[k]).fold(f64::NEG_INFINITY, f64::max));
    let widest = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max).max(1e-300);
    let mut keyed: Vec<(u64, usize)> = r.iter().enumerate().map(|(i, p)| {
        let mut key = 0u64;
        for (k, x) in p.iter().enumerate() {
            let c = ((x - lo[k]) / widest * 2097151.0) as u64;
            for bit in 0..21 {
                key |= (c >> bit & 1) << (3 * bit + k);
            }
        }
        (key, i)
    }).collect();
    keyed.sort_unstable();
    keyed.into_iter().map(|(_, i)| i).collect()
}

/// Columns are looked at this many at a time: a block out of reach is passed over
/// whole.
pub const BLOCK: usize = 256;

/// The ball round a block's columns, and how far any of them reaches of itself.
#[derive(Debug, Clone, Copy)]
pub struct Block {
    pub centre: [f64; 3],
    pub radius: f64,
    pub reach: f64,
}

/// The blocks of columns at `r`, one after another; `reach` of each column.
pub fn blocks(r: [&[f64]; 3], reach: impl Fn(usize) -> f64) -> Vec<Block> {
    (0..r[0].len()).step_by(BLOCK).map(|from| {
        let range = from..(from + BLOCK).min(r[0].len());
        let centre: [f64; 3] = std::array::from_fn(|k| {
            let (lo, hi) = r[k][range.clone()].iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| (lo.min(*x), hi.max(*x)));
            0.5 * (lo + hi)
        });
        let radius = range.clone().map(|j| (0..3).map(|k| (r[k][j] - centre[k]).powi(2)).sum::<f64>()).fold(0.0, f64::max).sqrt();
        Block { centre, radius: radius * (1.0 + 1e-12), reach: range.map(&reach).fold(0.0, f64::max) }
    }).collect()
}

/// The blocks of [`Own`]'s columns.
pub fn own_blocks(among: &OwnColumns) -> Vec<Block> {
    blocks([&among.r[0], &among.r[1], &among.r[2]], |j| if among.n2[j] > 0.0 { OWN_REACH / among.q[j] } else { 0.0 })
}

/// The columns of the blocks that come within `reach` of `r`, or `r` within theirs if
/// `theirs`.
fn within<'a>(blocks: &'a [Block], columns: usize, r: [f64; 3], reach: f64, theirs: bool) -> impl Iterator<Item = std::ops::Range<usize>> + 'a {
    blocks.iter().enumerate().filter(move |(_, b)| {
        let d = (0..3).map(|k| (r[k] - b.centre[k]).powi(2)).sum::<f64>().sqrt();
        d - b.radius <= if theirs { reach.max(b.reach) } else { reach }
    }).map(move |(i, _)| i * BLOCK..((i + 1) * BLOCK).min(columns))
}
