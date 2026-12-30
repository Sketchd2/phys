//! Relativity in a spherical atom: the exact answer, and the short cuts to it.
//!
//! It measures what stage E10 of `docs/PLAY.md` rests on: which relativistic
//! treatment the electrons get was the owner's decision (30 December 2026), and
//! this file is where the candidates were held against the Dirac equation, in one basis, one grid and one functional, so
//! that the treatment is the only thing that differs between two numbers.
//!
//! # One matrix, many ways to use it
//!
//! In a basis `r^l exp(-a r^2)` orthonormalised so that the squared momentum
//! is diagonal, `p_i`, with the lower component spanned by `sigma.p` of the
//! same functions (kinetic balance, without which the lower component cannot
//! represent the kinetic energy and levels collapse), the Dirac equation is
//!
//! ```text
//! | V      c p           | |A|       |A|
//! | c p    W - 2 c^2     | |B|  =  E |B|     W_ij = <sigma.p i| V |sigma.p j> / (p_i p_j)
//! ```
//!
//! and every treatment here is a use of those two matrices, `V` and `W`:
//!
//! * [`Treatment::Dirac`]: solved as it stands for each `j`, which is exact.
//! * [`Treatment::SpinFree`]: with the spin-orbit part of `W` left out, exact
//!   otherwise. What a scalar treatment is trying to be.
//! * [`Treatment::TwoComponent`] (sfX2C-1e): the bare nucleus's equation is
//!   solved once, giving the exact `X = B A^-1` and from it an upper-component
//!   Hamiltonian with the same levels. The electrons' repulsion is added as it
//!   is, untransformed; that is its one approximation.
//! * [`Treatment::TwoComponentInAtom`]: the same, but decoupled in the free
//!   atom's own potential rather than its bare nucleus's, which puts the
//!   repulsion's share back. The atom is something the engine derives anyway.
//!   What is then taken away, for the live repulsion to replace, is the field
//!   of the *two-component* density ([`decoupled_field`]): the free atom comes
//!   out with the spin-free levels exactly, and only a change from it is
//!   approximate. Taking away the four-component field instead left copper's
//!   ionisation 9e-5 hartree off.
//! * [`Treatment::DouglasKroll`]: the decoupling as a series in `V`, to second
//!   order.
//! * [`Treatment::Zora`]: the regular approximation, `p c^2/(2 c^2 - V) p`. Its
//!   operator contains the potential, so it depends on where the potential's
//!   zero is, and must be rebuilt as the field changes or frozen to an atom's.
//!
//! # A sum over two `kappa`
//!
//! The radial part of `sigma.p` is `d/dr + s/r`, with `s = -l` for
//! `j = l + 1/2` and `s = l + 1` for `j = l - 1/2`. The spin-free operator is
//! the average of the two over their `2j + 1` states, exactly, so a channel is a
//! list of `(weight, s)` and nothing else in the file knows which it has.
//!
//! # The nucleus in closed form
//!
//! Tight functions live where the potential diverges; their integrals over the
//! nucleus are done analytically. Only the electrons' own potential, which is
//! finite there, goes through the grid — except in ZORA, whose kernel mixes
//! them, and is finite too.

use super::atom::{hartree, Radial, Series};
use super::linalg::{congruence, eigh, orthogonaliser, Matrix};

/// The speed of light in atomic units, the inverse fine-structure constant
/// (CODATA 2022).
pub const LIGHT: f64 = 137.035999177;

const PI: f64 = std::f64::consts::PI;

/// How the nuclear charge is spread.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Nucleus {
    Point,
    /// A Gaussian of this root-mean-square radius, bohr: a measured property of
    /// the nucleus, so it is given and never guessed here.
    Gaussian { rms: f64 },
}

/// What is done about relativity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Treatment {
    /// Schrodinger.
    None,
    Dirac,
    SpinFree,
    TwoComponent,
    TwoComponentInAtom,
    DouglasKroll,
    /// `scaled` divides each level by its own norm's correction, which mends
    /// the deep levels and most of the dependence on the potential's zero;
    /// `in_atom` takes the kernel's potential from the frozen atom.
    Zora { scaled: bool, in_atom: bool },
}

/// `(rho_a, rho_b, s_aa, s_ab, s_bb) -> (energy density, its derivatives)`.
pub type Xc<'a> = &'a dyn Fn(f64, f64, f64, f64, f64) -> (f64, [f64; 5]);

/// Electrons `[alpha, beta]` in each shell, `[l][k]`, `k` counting levels of
/// that `l` from the lowest. Stated rather than found: treatments are compared
/// on the same occupation, and an energy difference between two of them is a
/// promotion or an ionisation. Under [`Treatment::Dirac`] a shell is shared over
/// its two `j` by their number of states.
pub type Occupation = Vec<Vec<[f64; 2]>>;

/// One atom to solve.
pub struct Problem<'a> {
    pub z: f64,
    pub nucleus: Nucleus,
    pub light: f64,
    pub treatment: Treatment,
    /// Exponents per `l`.
    pub exponents: &'a [Vec<f64>],
    pub electrons: &'a Occupation,
    /// `None` leaves the electrons blind to each other: a hydrogen-like ion.
    pub xc: Option<Xc<'a>>,
    /// The free atom's own field, for the treatments that decouple in it: what
    /// a [`SpinFree`](Treatment::SpinFree) solution of it holds.
    pub frozen: Option<&'a Field>,
    /// The field that [`decoupled_field`] gives, for
    /// [`TwoComponentInAtom`](Treatment::TwoComponentInAtom); without it the
    /// frozen one is taken for it.
    pub replaced: Option<&'a Field>,
    /// Functions the orbitals are confined to, per `l`, each as coefficients
    /// over the normalised primitives: a contracted basis. The decoupling is
    /// still done in all the primitives, since it is what happens near the
    /// nucleus; only the self-consistent field is confined. Not for the
    /// four-component treatments.
    pub contracted: Option<&'a [Vec<Vec<f64>>]>,
    pub points: usize,
}

/// An electrons' potential on the grid: the part that multiplies the density
/// and the part that multiplies its slope. Averaged over spin.
#[derive(Debug, Clone)]
pub struct Field {
    pub v: Vec<f64>,
    pub w: Vec<f64>,
}

/// One level.
#[derive(Debug, Clone)]
pub struct Level {
    pub l: usize,
    /// Twice `j`, or 0 where spin-orbit is left out.
    pub j2: usize,
    pub spin: usize,
    /// Counting from the lowest of its `l` and `j`.
    pub k: usize,
    pub energy: f64,
    pub electrons: f64,
    /// Mean radius, bohr.
    pub radius: f64,
    /// The (upper) orbital over the normalised primitives.
    pub coefficients: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct Solution {
    pub energy: f64,
    pub converged: bool,
    pub iterations: usize,
    /// Every occupied level, and one empty one above them in each channel.
    pub levels: Vec<Level>,
    pub field: Field,
}

impl Solution {
    /// The level of shell `(l, k)`, averaged over spin and `j` by their number
    /// of states: what a scalar, unpolarised treatment has to reproduce.
    pub fn level(&self, l: usize, k: usize) -> f64 {
        self.average(l, k, |x| x.energy)
    }

    pub fn radius(&self, l: usize, k: usize) -> f64 {
        self.average(l, k, |x| x.radius)
    }

    fn average(&self, l: usize, k: usize, of: impl Fn(&Level) -> f64) -> f64 {
        let (mut sum, mut states) = (0.0, 0.0);
        for x in self.levels.iter().filter(|x| x.l == l && x.k == k) {
            let g = if x.j2 == 0 { 1.0 } else { (x.j2 + 1) as f64 };
            sum += g * of(x);
            states += g;
        }
        sum / states
    }
}

/// `integral r^n exp(-p r^2) dr` over `(0, inf)`.
fn gaussian(n: i32, p: f64) -> f64 {
    // Gamma((n + 1) / 2) / 2 by its recurrence.
    let mut g = if n % 2 == 0 { 0.5 * PI.sqrt() } else { 0.5 };
    let mut k = if n % 2 == 0 { 1 } else { 2 };
    while k < n + 1 {
        g *= k as f64 / 2.0;
        k += 2;
    }
    g / p.powf((n + 1) as f64 / 2.0)
}

/// `integral r^(2k+2) exp(-p r^2) (-v(r)) dr` for a unit nuclear charge.
fn attraction(k: i32, p: f64, nucleus: Nucleus) -> f64 {
    match nucleus {
        Nucleus::Point => gaussian(2 * k + 1, p),
        Nucleus::Gaussian { rms } => {
            // The potential of a Gaussian charge is erf(sqrt(q) r) / r. For
            // k = 0 the integral is sqrt(q) / (2 p sqrt(p + q)), and each r^2
            // is minus a derivative by p: Leibniz on 1/p and (p + q)^(-1/2).
            let q = 1.5 / (rms * rms);
            let mut sum = 0.0;
            let mut choose = 1.0;
            for i in 0..=k {
                // i-th derivative of (p + q)^(-1/2), (k - i)-th of 1/p, signs taken out.
                let mut a = (p + q).powf(-0.5);
                for m in 0..i {
                    a *= (0.5 + m as f64) / (p + q);
                }
                let mut b = 1.0 / p;
                for m in 0..(k - i) {
                    b *= (1 + m) as f64 / p;
                }
                sum += choose * a * b;
                choose *= (k - i) as f64 / (i + 1) as f64;
            }
            0.5 * q.sqrt() * sum
        }
    }
}

/// The nucleus's potential at `r`, for the one treatment that needs it there.
fn nuclear_potential(z: f64, r: f64, nucleus: Nucleus) -> f64 {
    match nucleus {
        Nucleus::Point => -z / r,
        Nucleus::Gaussian { rms } => {
            let q = (1.5f64).sqrt() / rms;
            -z * erf(q * r) / r
        }
    }
}

/// The error function to round-off: its series below 3, its continued fraction above.
pub(super) fn erf(x: f64) -> f64 {
    if x < 3.0 {
        let mut term = x;
        let mut sum = x;
        let mut n = 0.0;
        while term.abs() > 1e-17 * sum.abs() {
            n += 1.0;
            term *= -x * x / n;
            sum += term / (2.0 * n + 1.0);
            if n > 200.0 {
                break;
            }
        }
        sum * 2.0 / PI.sqrt()
    } else if x > 6.5 {
        1.0
    } else {
        let mut f = x;
        for k in (1..80).rev() {
            f = x + 0.5 * k as f64 / f;
        }
        1.0 - (-x * x).exp() / (PI.sqrt() * f)
    }
}

/// The points. The map is the square of the free atom's own (`atom::radial_grid`),
/// so that they reach 1e-9 bohr: a Dirac orbital is a fractional power of `r`
/// at a point nucleus, and the functions that build it are that tight.
fn grid(n: usize) -> Radial {
    let mut g = Radial { r: Vec::new(), t: Vec::new(), w: Vec::new(), drdt: Vec::new() };
    let h = PI / (n + 1) as f64;
    let scale = 0.5;
    for i in 1..=n {
        let t = i as f64 * h;
        // (1 + cos t) / (1 - cos t), kept exact where cos t is nearly -1.
        let u = (0.5 * t).cos().powi(2) / (0.5 * t).sin().powi(2);
        let r = scale * u * u;
        // |du/dt| = 2 sin t / (1 - cos t)^2, and 1 - cos t = 2 sin^2(t/2).
        let du = 2.0 * t.sin() / (2.0 * (0.5 * t).sin().powi(2)).powi(2);
        let drdt = 2.0 * scale * u * du;
        g.r.push(r);
        g.t.push(t);
        g.drdt.push(drdt);
        g.w.push(h * drdt * r * r);
    }
    g
}

/// Where a [`Field`] of `points` points holds its values, bohr, falling.
pub fn radii(points: usize) -> Vec<f64> {
    grid(points).r
}

/// Radial functions on the grid with their slopes, one row per function.
struct Rows {
    f: Vec<Vec<f64>>,
    d: Vec<Vec<f64>>,
}

impl Rows {
    /// `sum_p weight [ (v) f_i f_j + w (f_i f_j)' ]`.
    fn matrix(&self, g: &Radial, v: &[f64], w: &[f64]) -> Matrix {
        let m = self.f.len();
        let n = g.r.len();
        let mut out = Matrix::zeros(m);
        for i in 0..m {
            // f_i v + f_i' w, and f_i w: the products left are plain sums.
            let a: Vec<f64> = (0..n).map(|p| g.w[p] * (v[p] * self.f[i][p] + w[p] * self.d[i][p])).collect();
            let b: Vec<f64> = (0..n).map(|p| g.w[p] * w[p] * self.f[i][p]).collect();
            for j in 0..=i {
                let (fj, dj) = (&self.f[j], &self.d[j]);
                let mut s = 0.0;
                for p in 0..n {
                    s += a[p] * fj[p] + b[p] * dj[p];
                }
                out.set(i, j, s);
                out.set(j, i, s);
            }
        }
        out
    }

    /// The combination `c`, and its slope.
    fn combine(&self, c: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let n = self.f.first().map_or(0, |f| f.len());
        let (mut f, mut d) = (vec![0.0; n], vec![0.0; n]);
        for (i, &x) in c.iter().enumerate() {
            for p in 0..n {
                f[p] += x * self.f[i][p];
                d[p] += x * self.d[i][p];
            }
        }
        (f, d)
    }
}

/// One angular momentum's functions, and what of the Hamiltonian does not change.
struct Channel {
    l: usize,
    j2: usize,
    /// The share of a shell's electrons that are this channel's.
    share: f64,
    /// This basis over the normalised primitives, a column each, and the
    /// primitives' overlap.
    made: Vec<f64>,
    overlap: Matrix,
    /// Momentum of each function; the basis diagonalises its square.
    p: Vec<f64>,
    upper: Rows,
    /// `sigma.p` of the same functions over their momentum: `(weight, rows)`.
    lower: Vec<(f64, Rows)>,
    /// The nucleus between the upper functions, and between the lower.
    v: Matrix,
    w: Matrix,
}

/// Between normalised `r^l exp(-a r^2)`: overlap, kinetic energy, the potential `sum q erf(b^(1/2) r) / r` of the
/// Gaussian charges `(b, q)` (`b` infinite for a point), and `p V p` without spin.
pub(super) fn radial_matrices(l: usize, exponents: &[f64], charges: &[(f64, f64)]) -> [Matrix; 4] {
    let n = exponents.len();
    let (li, lf) = (l as i32, l as f64);
    let norm: Vec<f64> = exponents.iter().map(|a| 1.0 / gaussian(2 * li + 2, 2.0 * a).sqrt()).collect();
    // Of the slope of a function of `l`, `(l + 1) / (2 l + 1)` is of `l + 1` and the rest of `l - 1`.
    let parts = [((lf + 1.0) / (2.0 * lf + 1.0), 0.0), (lf / (2.0 * lf + 1.0), 2.0 * lf + 1.0)];
    let of = |k: i32, q: f64| -> f64 {
        charges.iter().map(|&(b, z)| z * attraction(k, q, if b.is_infinite() { Nucleus::Point } else { Nucleus::Gaussian { rms: (1.5 / b).sqrt() } })).sum()
    };
    let mut out = std::array::from_fn(|_| Matrix::zeros(n));
    for i in 0..n {
        for j in 0..n {
            let (a, b) = (exponents[i], exponents[j]);
            let (q, c) = (a + b, norm[i] * norm[j]);
            let (here, above) = (of(li, q), of(li + 1, q));
            let (mut t, mut w) = (0.0, 0.0);
            for (weight, lead) in parts {
                t += weight * 4.0 * a * b * gaussian(2 * li + 4, q);
                w += weight * 4.0 * a * b * above;
                if lead > 0.0 {
                    t += weight * (lead * lead * gaussian(2 * li, q) - 2.0 * lead * q * gaussian(2 * li + 2, q));
                    w += weight * (lead * lead * of(li - 1, q) - 2.0 * lead * q * here);
                }
            }
            out[0].set(i, j, c * gaussian(2 * li + 2, q));
            out[1].set(i, j, 0.5 * c * t);
            out[2].set(i, j, c * here);
            out[3].set(i, j, c * w);
        }
    }
    out
}

fn channel(l: usize, j2: usize, share: f64, parts: &[(f64, f64)], exponents: &[f64], z: f64, nucleus: Nucleus, g: &Radial) -> Channel {
    let n = exponents.len();
    let li = l as i32;
    let norm: Vec<f64> = exponents.iter().map(|a| 1.0 / gaussian(2 * li + 2, 2.0 * a).sqrt()).collect();
    let (mut s, mut t, mut v, mut w) = (Matrix::zeros(n), Matrix::zeros(n), Matrix::zeros(n), Matrix::zeros(n));
    // (d/dr + s/r) r^l e^(-a r^2) = [(l + s) r^(l-1) - 2 a r^(l+1)] e^(-a r^2).
    for i in 0..n {
        for j in 0..n {
            let (a, b) = (exponents[i], exponents[j]);
            let q = a + b;
            let c = norm[i] * norm[j];
            s.set(i, j, c * gaussian(2 * li + 2, q));
            v.set(i, j, -z * c * attraction(li, q, nucleus));
            let (mut tt, mut ww) = (0.0, 0.0);
            for &(weight, sk) in parts {
                let lead = l as f64 + sk;
                let mut tk = 4.0 * a * b * gaussian(2 * li + 4, q);
                let mut wk = 4.0 * a * b * attraction(li + 1, q, nucleus);
                if lead > 0.0 {
                    tk += lead * lead * gaussian(2 * li, q) - 2.0 * lead * q * gaussian(2 * li + 2, q);
                    wk += lead * lead * attraction(li - 1, q, nucleus) - 2.0 * lead * q * attraction(li, q, nucleus);
                }
                tt += weight * tk;
                ww += weight * wk;
            }
            t.set(i, j, c * tt); // p^2, twice the kinetic energy
            w.set(i, j, -z * c * ww);
        }
    }
    let (x, m) = orthogonaliser(&s, 1e-10);
    let (p2, u) = eigh(&congruence(&x, m, &t));
    let mut c = vec![0.0; n * m];
    for i in 0..n {
        for k in 0..m {
            for j in 0..m {
                c[i * m + j] += x[i * m + k] * u.get(k, j);
            }
        }
    }
    let p: Vec<f64> = p2.iter().map(|x| x.sqrt()).collect();
    let v = congruence(&c, m, &v);
    let mut w = congruence(&c, m, &w);
    for i in 0..m {
        for j in 0..m {
            w.set(i, j, w.get(i, j) / (p[i] * p[j]));
        }
    }
    // The same functions on the grid.
    let gather = |f: &dyn Fn(f64, f64) -> f64, over: &dyn Fn(usize) -> f64| -> Vec<Vec<f64>> {
        let raw: Vec<Vec<f64>> = exponents.iter().zip(&norm).map(|(&a, nn)| g.r.iter().map(|&r| {
            let e = (-a * r * r).exp();
            if e == 0.0 { 0.0 } else { nn * e * f(a, r) }
        }).collect()).collect();
        (0..m).map(|j| {
            let mut row = vec![0.0; g.r.len()];
            for i in 0..n {
                let q = c[i * m + j] / over(j);
                for (o, x) in row.iter_mut().zip(&raw[i]) {
                    *o += q * x;
                }
            }
            row
        }).collect()
    };
    let one = |_: usize| 1.0;
    let mom = |j: usize| p[j];
    // r^k with k possibly -1 or -2, wanted only where its factor is not zero.
    let pw = |c: f64, r: f64, k: i32| if c == 0.0 { 0.0 } else { c * r.powi(k) };
    let lf = l as f64;
    let upper = Rows {
        f: gather(&|_, r| r.powi(li), &one),
        d: gather(&|a, r| pw(lf, r, li - 1) - 2.0 * a * r.powi(li + 1), &one),
    };
    let lower = parts.iter().map(|&(weight, sk)| {
        let lead = lf + sk;
        (weight, Rows {
            f: gather(&|a, r| pw(lead, r, li - 1) - 2.0 * a * r.powi(li + 1), &mom),
            d: gather(&|a, r| pw(lead * (lf - 1.0), r, li - 2) - 2.0 * a * (lead + lf + 1.0) * r.powi(li) + 4.0 * a * a * r.powi(li + 2), &mom),
        })
    }).collect();
    Channel { l, j2, share, made: c, overlap: s, p, upper, lower, v, w }
}

impl Channel {
    /// `m x k` orthonormal columns spanning the given functions.
    fn confine(&self, functions: &[Vec<f64>]) -> (Vec<f64>, usize) {
        let (m, n, k) = (self.p.len(), self.overlap.n, functions.len());
        // made^T S f, the components of each function.
        let mut raw = vec![0.0; m * k];
        for (j, f) in functions.iter().enumerate() {
            for a in 0..n {
                let sf: f64 = (0..n).map(|b| self.overlap.get(a, b) * f[b]).sum();
                for i in 0..m {
                    raw[i * k + j] += self.made[a * m + i] * sf;
                }
            }
        }
        let mut s = Matrix::zeros(k);
        for i in 0..k {
            for j in 0..k {
                s.set(i, j, (0..m).map(|a| raw[a * k + i] * raw[a * k + j]).sum());
            }
        }
        let (x, kept) = orthogonaliser(&s, 1e-10);
        let mut out = vec![0.0; m * kept];
        for a in 0..m {
            for i in 0..k {
                for j in 0..kept {
                    out[a * kept + j] += raw[a * k + i] * x[i * kept + j];
                }
            }
        }
        (out, kept)
    }

    fn lower_matrix(&self, g: &Radial, v: &[f64], w: &[f64]) -> Matrix {
        let mut out = Matrix::zeros(self.p.len());
        for (weight, rows) in &self.lower {
            let m = rows.matrix(g, v, w);
            for (o, x) in out.a.iter_mut().zip(&m.a) {
                *o += weight * x;
            }
        }
        out
    }

    fn dirac(&self, v: &Matrix, w: &Matrix, c: f64) -> (Vec<f64>, Matrix, Matrix) {
        positive_levels(&self.p, v, w, c)
    }

    /// The exact two-component Hamiltonian of potential `(v, w)`.
    fn two_component(&self, v: &Matrix, w: &Matrix, c: f64) -> Matrix {
        let m = self.p.len();
        let (_, a, b) = self.dirac(v, w, c);
        // X A = B, solved as A^T X^T = B^T.
        let x = solve_linear(&a.transpose(), &b.transpose()).transpose();
        let xt = x.transpose();
        let mut cp = Matrix::zeros(m);
        let mut low = w.clone();
        for i in 0..m {
            cp.set(i, i, c * self.p[i]);
            low.add(i, i, -2.0 * c * c);
        }
        let mut h = v.clone();
        for part in [xt.mul(&cp), cp.mul(&x), xt.mul(&low.mul(&x))] {
            for (o, y) in h.a.iter_mut().zip(&part.a) {
                *o += y;
            }
        }
        let r = inverse_root(&x);
        r.mul(&h.mul(&r))
    }

    /// Douglas-Kroll-Hess to second order in the nucleus: the free particle's
    /// own decoupling first, which is exact, and then the potential's coupling
    /// between the two signs of energy removed to first order in itself.
    fn douglas_kroll(&self, c: f64) -> Matrix {
        let m = self.p.len();
        let e: Vec<f64> = self.p.iter().map(|p| (c * c * p * p + c.powi(4)).sqrt()).collect();
        let a: Vec<f64> = e.iter().map(|e| ((e + c * c) / (2.0 * e)).sqrt()).collect();
        let b: Vec<f64> = e.iter().zip(&self.p).map(|(e, p)| c * p / (e + c * c)).collect();
        let mut h = Matrix::zeros(m);
        let mut o = Matrix::zeros(m);
        for i in 0..m {
            // E - c^2 without the cancellation.
            h.set(i, i, c * c * self.p[i] * self.p[i] / (e[i] + c * c));
            for j in 0..m {
                let (v, w) = (self.v.get(i, j), self.w.get(i, j));
                h.add(i, j, a[i] * a[j] * (v + b[i] * w * b[j]));
                o.set(i, j, a[i] * a[j] * (b[i] * w - v * b[j]));
            }
        }
        for i in 0..m {
            for j in 0..m {
                let s: f64 = (0..m).map(|k| o.get(i, k) * o.get(j, k) * (1.0 / (e[i] + e[k]) + 1.0 / (e[j] + e[k]))).sum();
                h.add(i, j, 0.5 * s);
            }
        }
        h
    }
}

/// The positive-energy solutions of the Dirac matrix for functions of momenta
/// `p` in upper potential `v` and lower potential `w`: levels, and `(A, B)` as
/// columns.
fn positive_levels(p: &[f64], v: &Matrix, w: &Matrix, c: f64) -> (Vec<f64>, Matrix, Matrix) {
    let m = p.len();
    let mut h = Matrix::zeros(2 * m);
    for i in 0..m {
        for j in 0..m {
            h.set(i, j, v.get(i, j));
            h.set(m + i, m + j, w.get(i, j));
        }
        h.add(m + i, m + i, -2.0 * c * c);
        h.set(i, m + i, c * p[i]);
        h.set(m + i, i, c * p[i]);
    }
    let (e, u) = eigh(&h);
    // Half the solutions are the negative-energy sea; the electrons begin
    // above it.
    let (mut a, mut b) = (Matrix::zeros(m), Matrix::zeros(m));
    for i in 0..m {
        for k in 0..m {
            a.set(i, k, u.get(i, m + k));
            b.set(i, k, u.get(m + i, m + k));
        }
    }
    (e[m..].to_vec(), a, b)
}

/// The atom's operator and what couples its two components, over the orthonormal functions `c` (`n x m`) that diagonalise the
/// kinetic energy.
struct Coupled {
    c: Vec<f64>,
    m: usize,
    /// Each one's momentum.
    p: Vec<f64>,
    v: Matrix,
    /// `p V p` over both momenta.
    low: Matrix,
    /// From the upper rows to the lower ones, over their momenta.
    y: Matrix,
    r: Matrix,
}

fn coupled(s: &Matrix, t: &Matrix, v: &Matrix, w: &Matrix, light: f64) -> Coupled {
    let n = s.n;
    let (x, m) = orthogonaliser(s, 1e-10);
    let two: Matrix = Matrix { n, a: t.a.iter().map(|y| 2.0 * y).collect() };
    let (p2, u) = eigh(&congruence(&x, m, &two));
    let p: Vec<f64> = p2.iter().map(|y| y.sqrt()).collect();
    let mut c = vec![0.0; n * m];
    for i in 0..n {
        for k in 0..m {
            for j in 0..m {
                c[i * m + j] += x[i * m + k] * u.get(k, j);
            }
        }
    }
    let up = congruence(&c, m, v);
    let mut low = congruence(&c, m, w);
    for i in 0..m {
        for j in 0..m {
            low.set(i, j, low.get(i, j) / (p[i] * p[j]));
        }
    }
    let (_, a, b) = positive_levels(&p, &up, &low, light);
    let y = solve_linear(&a.transpose(), &b.transpose()).transpose();
    let r = inverse_root(&y);
    Coupled { c, m, p, v: up, low, y, r }
}

/// What the atom makes of any function `chi` by its overlaps `o` with the primitives: its large part is `chi + E o` and its small one, whose
/// `sigma.p / 2 c` is the lower component, `chi + G o`, these primitives' sums. `(E, G)`.
pub(super) fn changes(s: &Matrix, t: &Matrix, v: &Matrix, w: &Matrix, light: f64) -> (Matrix, Matrix) {
    let Coupled { c, m, p, y, r, .. } = coupled(s, t, v, w, light);
    let mut large = r.clone();
    let mut small = y.mul(&r);
    for i in 0..m {
        for j in 0..m {
            small.set(i, j, small.get(i, j) * 2.0 * light / p[i]);
        }
        small.add(i, i, -1.0);
        large.add(i, i, -1.0);
    }
    // c M c^T.
    let n = s.n;
    let rows: Vec<f64> = (0..m).flat_map(|j| (0..n).map(move |i| (i, j))).map(|(i, j)| c[i * m + j]).collect();
    (congruence(&rows, n, &large), congruence(&rows, n, &small))
}

/// What the decoupled operator has between the functions `over` (`n x k`, over the primitives) that `taken` has not, nor,
/// where `kinetic` says so, the kinetic energy. As
/// [`transformed`] less that, made between orthonormal functions: tight primitives close together cancel to more than a
/// matrix over the primitives themselves has digits for, and copper's lost all of them.
pub(super) fn added(s: &Matrix, t: &Matrix, v: &Matrix, w: &Matrix, taken: &Matrix, kinetic: bool, light: f64, over: &[f64]) -> Matrix {
    let Coupled { c, m, p, v, low, y, r } = coupled(s, t, v, w, light);
    let mut x = y;
    let mut inner = low;
    let mut across = Matrix::zeros(m);
    for i in 0..m {
        for j in 0..m {
            across.set(i, j, light * p[i] * x.get(i, j));
            inner.set(i, j, inner.get(i, j) - if i == j { 2.0 * light * light } else { 0.0 });
        }
    }
    let low = x.transpose().mul(&inner.mul(&x));
    x = Matrix::zeros(m);
    for i in 0..m {
        for j in 0..m {
            x.set(i, j, v.get(i, j) + across.get(i, j) + across.get(j, i) + low.get(i, j));
        }
    }
    let mut h = r.transpose().mul(&x.mul(&r));
    let u = congruence(&c, m, taken);
    for i in 0..m {
        for j in 0..m {
            h.add(i, j, -u.get(i, j) - if kinetic && i == j { 0.5 * p[i] * p[i] } else { 0.0 });
        }
    }
    // c^T S f.
    let n = s.n;
    let k = over.len() / n;
    let mut parts = vec![0.0; m * k];
    for i in 0..n {
        let sf: Vec<f64> = (0..k).map(|j| (0..n).map(|q| s.get(i, q) * over[q * k + j]).sum()).collect();
        for a in 0..m {
            for j in 0..k {
                parts[a * k + j] += c[i * m + a] * sf[j];
            }
        }
    }
    congruence(&parts, k, &h)
}

/// The exact two-component operator in any basis, one atom's or a molecule's:
/// from the overlap, kinetic energy, potential and `w = <p i| V . |p j>` (the
/// spin-free `p V p`), the coupling `X` and renormalisation `R` such that
///
/// ```text
/// h = R^T [ V + T X + X^T T + X^T (W / 4 c^2 - T) X ] R
/// ```
///
/// has the positive levels of the spin-free Dirac equation. `X` and `R` may be
/// made here for a molecule at once, or atom by atom and put on the
/// diagonal: [`transformed`] takes either.
pub fn decouple(s: &Matrix, t: &Matrix, v: &Matrix, w: &Matrix, light: f64) -> (Matrix, Matrix) {
    let n = s.n;
    let Coupled { c, m, p, y, r, .. } = coupled(s, t, v, w, light);
    // Back: a lower function over its momentum is 2 c / p of `sigma.p chi / 2 c`.
    let mut y = y;
    for i in 0..m {
        for j in 0..m {
            y.set(i, j, y.get(i, j) * 2.0 * light / p[i]);
        }
    }
    // c M c^T S.
    let back = |q: &Matrix| -> Matrix {
        let mut cs = vec![0.0; m * n]; // c^T S
        for i in 0..n {
            for k in 0..n {
                let f = s.get(i, k);
                for j in 0..m {
                    cs[j * n + k] += c[i * m + j] * f;
                }
            }
        }
        let mut cq = vec![0.0; n * m];
        for i in 0..n {
            for k in 0..m {
                for j in 0..m {
                    cq[i * m + j] += c[i * m + k] * q.get(k, j);
                }
            }
        }
        let mut out = Matrix::zeros(n);
        for i in 0..n {
            for k in 0..m {
                for j in 0..n {
                    out.add(i, j, cq[i * m + k] * cs[k * n + j]);
                }
            }
        }
        out
    };
    (back(&y), back(&r))
}

/// The operator [`decouple`] describes, of any `X` and `R`.
pub fn transformed(t: &Matrix, v: &Matrix, w: &Matrix, light: f64, x: &Matrix, r: &Matrix) -> Matrix {
    let n = t.n;
    let tx = t.mul(x);
    let low = Matrix { n, a: w.a.iter().zip(&t.a).map(|(w, t)| w / (4.0 * light * light) - t).collect() };
    let xlx = x.transpose().mul(&low.mul(x));
    let mut h = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            h.set(i, j, v.get(i, j) + tx.get(i, j) + tx.get(j, i) + xlx.get(i, j));
        }
    }
    r.transpose().mul(&h.mul(r))
}

/// `(1 + X^T X)^(-1/2)`.
fn inverse_root(x: &Matrix) -> Matrix {
    let m = x.n;
    let mut s = x.transpose().mul(x);
    for i in 0..m {
        s.add(i, i, 1.0);
    }
    let (e, u) = eigh(&s);
    let mut half = u.clone();
    for i in 0..m {
        for k in 0..m {
            half.set(i, k, u.get(i, k) / e[k].sqrt());
        }
    }
    half.mul(&u.transpose())
}

/// `A X = B` by elimination with pivoting.
fn solve_linear(a: &Matrix, b: &Matrix) -> Matrix {
    let n = a.n;
    let (mut a, mut b) = (a.clone(), b.clone());
    for k in 0..n {
        let pivot = (k..n).max_by(|&i, &j| a.get(i, k).abs().total_cmp(&a.get(j, k).abs())).unwrap();
        if pivot != k {
            for j in 0..n {
                a.a.swap(k * n + j, pivot * n + j);
                b.a.swap(k * n + j, pivot * n + j);
            }
        }
        for i in k + 1..n {
            let f = a.get(i, k) / a.get(k, k);
            if f == 0.0 {
                continue;
            }
            for j in k..n {
                let y = a.get(k, j);
                a.add(i, j, -f * y);
            }
            for j in 0..n {
                let y = b.get(k, j);
                b.add(i, j, -f * y);
            }
        }
    }
    for i in (0..n).rev() {
        for j in 0..n {
            let mut y = b.get(i, j);
            for k in i + 1..n {
                y -= a.get(i, k) * b.get(k, j);
            }
            b.set(i, j, y / a.get(i, i));
        }
    }
    b
}

/// The channels a treatment solves: one for each `j`, or one for each `l`.
fn channels(q: &Problem, g: &Radial) -> Vec<Channel> {
    let mut channels = Vec::new();
    for l in 0..q.electrons.len() {
        let lf = l as f64;
        // j = l + 1/2 has 2l + 2 states, j = l - 1/2 has 2l.
        let (above, below) = ((lf + 1.0) / (2.0 * lf + 1.0), lf / (2.0 * lf + 1.0));
        let mut push = |j2, share, parts: &[(f64, f64)]| {
            channels.push(channel(l, j2, share, parts, &q.exponents[l], q.z, q.nucleus, g));
        };
        if q.treatment == Treatment::Dirac {
            if l > 0 {
                push(2 * l - 1, below, &[(1.0, lf + 1.0)]);
            }
            push(2 * l + 1, above, &[(1.0, -lf)]);
        } else if l > 0 {
            push(0, 1.0, &[(above, -lf), (below, lf + 1.0)]);
        } else {
            push(0, 1.0, &[(1.0, 0.0)]);
        }
    }
    channels
}

/// What of a channel's Hamiltonian stays put as the field changes.
fn fixed(ch: &Channel, q: &Problem, g: &Radial, bare: bool) -> Matrix {
    let c = q.light;
    match q.treatment {
        Treatment::None => {
            let mut h = ch.v.clone();
            for i in 0..ch.p.len() {
                h.add(i, i, 0.5 * ch.p[i] * ch.p[i]);
            }
            h
        }
        Treatment::TwoComponent => ch.two_component(&ch.v, &ch.w, c),
        Treatment::TwoComponentInAtom => {
            let f = q.frozen.expect("decoupling in the atom needs its field");
            let up = ch.upper.matrix(g, &f.v, &f.w);
            let low = ch.lower_matrix(g, &f.v, &f.w);
            let (mut v, mut w) = (ch.v.clone(), ch.w.clone());
            for (o, x) in v.a.iter_mut().zip(&up.a) {
                *o += x;
            }
            for (o, x) in w.a.iter_mut().zip(&low.a) {
                *o += x;
            }
            let mut h = ch.two_component(&v, &w, c);
            // The frozen field came in to be decoupled; the live one replaces it.
            if !bare {
                let out = q.replaced.map(|f| ch.upper.matrix(g, &f.v, &f.w));
                for (o, x) in h.a.iter_mut().zip(&out.as_ref().unwrap_or(&up).a) {
                    *o -= x;
                }
            }
            h
        }
        Treatment::DouglasKroll => ch.douglas_kroll(c),
        _ => ch.v.clone(),
    }
}

/// What relativity adds to a free atom's one-electron operator, as numbers
/// `D^l_ij` over its own normalised primitives, one matrix per `l`:
///
/// ```text
/// correction = sum_lm sum_ij |chi_i lm> D^l_ij <chi_j lm|
/// ```
///
/// **Not to be given to a molecule through overlaps**, which is what it was
/// written for and what measuring it ruled out: a relativistic electron's
/// kinetic energy is not local to a nucleus, so *hydrogen's* correction, let act
/// on any function through its overlaps with hydrogen's primitives, acts on
/// chlorine's core, and moved HCl's binding by 11 kcal/mol where relativity is
/// worth a few tenths (`examples/heavy_molecules.rs`). Between an atom's own
/// functions it is right. `q` states a decoupled treatment
/// ([`TwoComponent`](Treatment::TwoComponent), [`TwoComponentInAtom`](Treatment::TwoComponentInAtom) or
/// [`DouglasKroll`](Treatment::DouglasKroll)).
pub fn correction(q: &Problem) -> Vec<Matrix> {
    let g = grid(q.points);
    channels(q, &g).iter().map(|ch| {
        let m = ch.p.len();
        let mut d = fixed(ch, q, &g, false);
        for (o, x) in d.a.iter_mut().zip(&ch.v.a) {
            *o -= x;
        }
        for i in 0..m {
            d.add(i, i, -0.5 * ch.p[i] * ch.p[i]);
        }
        // made^T S chi_i are the components of a primitive, so made D made^T
        // is what stands between two overlaps.
        let n = ch.overlap.n;
        let mut out = Matrix::zeros(n);
        for i in 0..n {
            let row: Vec<f64> = (0..m).map(|b| (0..m).map(|a| ch.made[i * m + a] * d.get(a, b)).sum()).collect();
            for j in 0..n {
                out.set(i, j, (0..m).map(|b| row[b] * ch.made[j * m + b]).sum());
            }
        }
        out
    }).collect()
}

/// Solve the atom.
pub fn solve(q: &Problem) -> Solution {
    run(q, false)
}

/// The field of the two-component density an atom has when its whole
/// potential, `q.frozen`, is decoupled: the orbitals of the operator that
/// [`Treatment::TwoComponentInAtom`] starts from, before anything is replaced.
pub fn decoupled_field(q: &Problem) -> Field {
    run(q, true).field
}

/// As [`solve`]; or, `bare`, two steps of it with nothing taken out of the
/// two-component operator: the first has no density, so its orbitals are that
/// operator's own, and the second works out their field.
fn run(q: &Problem, bare: bool) -> Solution {
    let g = grid(q.points);
    let n = q.points;
    let table = Series::new(n);
    let c = q.light;
    let four = matches!(q.treatment, Treatment::Dirac | Treatment::SpinFree);
    let zero = vec![0.0; n];

    let channels = channels(q, &g);

    // What of the Hamiltonian stays put as the field changes.
    let still: Vec<Matrix> = channels.iter().map(|ch| fixed(ch, q, &g, bare)).collect();

    let confined: Vec<Option<(Vec<f64>, usize)>> = channels.iter().map(|ch| q.contracted.map(|c| ch.confine(&c[ch.l]))).collect();

    let mut rho = [zero.clone(), zero.clone()];
    let mut drho = [zero.clone(), zero.clone()];
    let mut out = Solution { energy: 0.0, converged: false, iterations: 0, levels: Vec::new(), field: Field { v: zero.clone(), w: zero.clone() } };
    let spins = if q.treatment == Treatment::Dirac { 1 } else { 2 };
    let limit = if bare { 2 } else if q.xc.is_some() { 400 } else { 1 };
    for it in 0..limit {
        out.iterations = it + 1;
        // The field of the density as it stands.
        let mut v = [zero.clone(), zero.clone()];
        let mut w = [zero.clone(), zero.clone()];
        if let Some(xc) = q.xc {
            let total: Vec<f64> = (0..n).map(|p| rho[0][p] + rho[1][p]).collect();
            let vh = hartree(&g, &table, &total);
            for p in 0..n {
                let (a, b) = (drho[0][p], drho[1][p]);
                let (_, d) = xc(rho[0][p], rho[1][p], a * a, a * b, b * b);
                v[0][p] = vh[p] + d[0];
                v[1][p] = vh[p] + d[1];
                w[0][p] = 2.0 * d[2] * a + d[3] * b;
                w[1][p] = 2.0 * d[4] * b + d[3] * a;
            }
        }
        out.field = Field {
            v: (0..n).map(|p| 0.5 * (v[0][p] + v[1][p])).collect(),
            w: (0..n).map(|p| 0.5 * (w[0][p] + w[1][p])).collect(),
        };
        let mut new_rho = [zero.clone(), zero.clone()];
        let mut new_drho = [zero.clone(), zero.clone()];
        let mut one = 0.0;
        out.levels.clear();
        for (at, (ch, still)) in channels.iter().zip(&still).enumerate() {
            let m = ch.p.len();
            let shells = &q.electrons[ch.l];
            for spin in 0..spins {
                // Without spin the two densities are one, so either field is it.
                let up = ch.upper.matrix(&g, &v[spin], &w[spin]);
                let mut f = still.clone();
                for (o, x) in f.a.iter_mut().zip(&up.a) {
                    *o += x;
                }
                let mut low = None;
                let mut weigh = None;
                let (e, a, b) = 'levels: { if four {
                    let lw = ch.lower_matrix(&g, &v[spin], &w[spin]);
                    let mut fw = ch.w.clone();
                    for (o, x) in fw.a.iter_mut().zip(&lw.a) {
                        *o += x;
                    }
                    let (e, a, b) = ch.dirac(&f, &fw, c);
                    low = Some(lw);
                    (e, a, Some(b))
                } else {
                    if let Treatment::Zora { scaled, in_atom } = q.treatment {
                        // p K p over the momenta the lower rows were divided by.
                        let all: Vec<f64> = (0..n).map(|p| {
                            let e = if in_atom { q.frozen.expect("a kernel from the atom needs its field").v[p] } else { v[spin][p] };
                            nuclear_potential(q.z, g.r[p], q.nucleus) + e
                        }).collect();
                        let k1: Vec<f64> = all.iter().map(|x| c * c / (2.0 * c * c - x)).collect();
                        let k2: Vec<f64> = all.iter().map(|x| (c / (2.0 * c * c - x)).powi(2)).collect();
                        let kin = ch.lower_matrix(&g, &k1, &zero);
                        for i in 0..m {
                            for j in 0..m {
                                f.add(i, j, ch.p[i] * ch.p[j] * kin.get(i, j));
                            }
                        }
                        if scaled {
                            let mut s = ch.lower_matrix(&g, &k2, &zero);
                            for i in 0..m {
                                for j in 0..m {
                                    s.set(i, j, ch.p[i] * ch.p[j] * s.get(i, j));
                                }
                            }
                            weigh = Some(s);
                        }
                    }
                    let Some((x, kept)) = &confined[at] else {
                        let (e, u) = eigh(&f);
                        break 'levels (e, u, None);
                    };
                    let (e, u) = eigh(&congruence(x, *kept, &f));
                    let mut a = Matrix::zeros(m);
                    for i in 0..m {
                        for j in 0..*kept {
                            a.set(i, j, (0..*kept).map(|b| x[i * kept + b] * u.get(b, j)).sum());
                        }
                    }
                                        (e, a, None)
                } };
                for k in 0..=shells.len() {
                    // The empty one is not there to report in a basis of the full ones.
                    if confined[at].as_ref().map_or(false, |c| k >= c.1) {
                        assert!(k == shells.len(), "fewer functions than occupied shells");
                        break;
                    }
                    let electrons = shells.get(k).map_or(0.0, |x| if spins == 1 { ch.share * (x[0] + x[1]) } else { x[spin] });
                    let ca: Vec<f64> = (0..m).map(|i| a.get(i, k)).collect();
                    let form = |x: &Matrix, c: &[f64]| -> f64 { (0..m).map(|i| c[i] * (0..m).map(|j| x.get(i, j) * c[j]).sum::<f64>()).sum() };
                    let mut level = e[k];
                    if let Some(s) = &weigh {
                        level /= 1.0 + form(s, &ca);
                    }
                    let mut repulsion = form(&up, &ca);
                    let mut parts = vec![(1.0, ch.upper.combine(&ca))];
                    if let (Some(b), Some(low)) = (&b, &low) {
                        let cb: Vec<f64> = (0..m).map(|i| b.get(i, k)).collect();
                        repulsion += form(low, &cb);
                        for (weight, rows) in &ch.lower {
                            parts.push((*weight, rows.combine(&cb)));
                        }
                    }
                    let mut radius = 0.0;
                    for (weight, (f, d)) in &parts {
                        for p in 0..n {
                            radius += weight * g.w[p] * f[p] * f[p] * g.r[p];
                            for s in 0..2 {
                                let share = if spins == 1 { 0.5 } else if s == spin { 1.0 } else { 0.0 };
                                new_rho[s][p] += share * weight * electrons * f[p] * f[p] / (4.0 * PI);
                                new_drho[s][p] += share * weight * electrons * 2.0 * f[p] * d[p] / (4.0 * PI);
                            }
                        }
                    }
                    one += electrons * (level - repulsion);
                    out.levels.push(Level { l: ch.l, j2: ch.j2, spin, k, energy: level, electrons, radius, coefficients: (0..ch.overlap.n).map(|i| (0..m).map(|j| ch.made[i * m + j] * ca[j]).sum()).collect() });
                }
            }
        }
        let Some(xc) = q.xc else {
            out.energy = one;
            out.converged = true;
            break;
        };
        // The energy of the new density, every electron-electron term on it.
        let total: Vec<f64> = (0..n).map(|p| new_rho[0][p] + new_rho[1][p]).collect();
        let vh = hartree(&g, &table, &total);
        let mut energy = one;
        let mut moved = 0.0;
        for p in 0..n {
            let (a, b) = (new_drho[0][p], new_drho[1][p]);
            energy += 4.0 * PI * g.w[p] * (0.5 * total[p] * vh[p] + xc(new_rho[0][p], new_rho[1][p], a * a, a * b, b * b).0);
            moved += 4.0 * PI * g.w[p] * (0..2).map(|s| (new_rho[s][p] - rho[s][p]).abs()).sum::<f64>();
        }
        out.energy = energy;
        let mix = if it == 0 { 1.0 } else { 0.35 };
        for s in 0..2 {
            for p in 0..n {
                rho[s][p] += mix * (new_rho[s][p] - rho[s][p]);
                drho[s][p] += mix * (new_drho[s][p] - drho[s][p]);
            }
        }
        if moved < 1e-8 {
            out.converged = true;
            break;
        }
    }
    out
}

/// An even-tempered set from `first` up to at least `last`.
pub fn even_tempered(first: f64, last: f64, ratio: f64) -> Vec<f64> {
    let count = ((last / first).ln() / ratio.ln()).ceil() as i32;
    (0..=count).map(|k| first * ratio.powi(k)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ion(z: f64, l: usize, treatment: Treatment, light: f64, exponents: &[Vec<f64>]) -> Solution {
        let mut electrons: Occupation = vec![Vec::new(); l + 1];
        electrons[l] = vec![[1.0, 0.0], [0.0, 0.0]];
        solve(&Problem { z, nucleus: Nucleus::Point, light, treatment, exponents, electrons: &electrons, xc: None, frozen: None, replaced: None, contracted: None, points: 400 })
    }

    fn sommerfeld(z: f64, n: f64, j: f64) -> f64 {
        let k = j + 0.5;
        let x = z / LIGHT;
        let d = k - (k * k - x * x).sqrt();
        // E - c^2 = -c^2 y / (sqrt(1 + y) (1 + sqrt(1 + y))), without cancellation.
        let y = (x / (n - d)).powi(2);
        -LIGHT * LIGHT * y / ((1.0 + y).sqrt() * (1.0 + (1.0 + y).sqrt()))
    }

    fn wide(z: f64) -> Vec<Vec<f64>> {
        (0..3).map(|l| even_tempered(0.002 * z * z, z * z * [1e6, 1e5, 1e4][l], 1.8)).collect()
    }

    /// The hydrogen-like ion's levels are a formula, so the exact reference is
    /// held to one. Planted: `s = l` for `j = l - 1/2` moved tin's 2p1/2 by
    /// 4 hartree, and the lower potential left at zero by more.
    #[test]
    fn one_electron_has_diracs_levels() {
        for z in [1.0, 29.0, 50.0] {
            for l in 0..3usize {
                let s = ion(z, l, Treatment::Dirac, LIGHT, &wide(z));
                for x in s.levels.iter().filter(|x| x.l == l) {
                    let exact = sommerfeld(z, (l + 1 + x.k) as f64, 0.5 * x.j2 as f64);
                    let off = (x.energy - exact) / exact;
                    // j = l - 1/2 starts at a point nucleus as a fractional
                    // power below r^l, which no r^l Gaussian follows: 2e-6 of
                    // it is left however tight or dense the functions are.
                    let allowed = if x.j2 < 2 * l { 4e-6 } else { 1e-6 };
                    if x.k > 1 {
                        continue;
                    }
                    assert!(off.abs() < allowed, "Z={z} l={l} 2j={} k={}: {} against {exact}, {off:.1e}", x.j2, x.k, x.energy);
                }
            }
        }
    }

    /// For one electron the two-component Hamiltonian is the four-component one
    /// folded up: the same levels, to round-off. And Douglas-Kroll to second
    /// order is not, but is near. Planted: the renormalisation left out moved
    /// tin's 1s by 48 hartree, the second order's sign turned by 35.
    #[test]
    fn one_electron_is_exact_in_two_components() {
        let b = wide(50.0);
        for l in 0..3 {
            let exact = ion(50.0, l, Treatment::SpinFree, LIGHT, &b);
            let x = ion(50.0, l, Treatment::TwoComponent, LIGHT, &b);
            let d = ion(50.0, l, Treatment::DouglasKroll, LIGHT, &b);
            for k in 0..2 {
                let e = exact.level(l, k);
                assert!(((x.level(l, k) - e) / e).abs() < 1e-9, "l={l} k={k}: {} against {e}", x.level(l, k));
                let off = ((d.level(l, k) - e) / e).abs();
                assert!(off < 2e-3, "l={l} k={k}: Douglas-Kroll {} against {e}, {off:.1e}", d.level(l, k));
            }
        }
    }

    /// Leaving spin-orbit out leaves the average over `j`, to first order in
    /// `(Z/c)^2`: what is left between them is the next order. Planted: one
    /// `kappa` in both halves of the spin-free channel, which no other test
    /// here sees, put them half the shift apart.
    #[test]
    fn spin_free_is_the_average_over_j() {
        let b = wide(10.0);
        for l in 1..3 {
            let level = |t| ion(10.0, l, t, LIGHT, &b).level(l, 0);
            let (plain, dirac, free) = (level(Treatment::None), level(Treatment::Dirac), level(Treatment::SpinFree));
            assert!(((free - dirac) / (dirac - plain)).abs() < 0.02, "l={l}: {free} against {dirac}, {plain} without relativity");
        }
    }

    /// Where light is nearly infinitely fast every treatment is Schrodinger's:
    /// at 146 times its speed oxygen's 27 millihartree is 1.3 microhartree.
    #[test]
    fn slow_electrons_have_no_relativity() {
        let b = vec![even_tempered(0.05, 1e6, 1.9), even_tempered(0.05, 1e4, 1.9)];
        for l in 0..2 {
            let plain = ion(8.0, l, Treatment::None, 2e4, &b);
            for t in [Treatment::Dirac, Treatment::SpinFree, Treatment::TwoComponent, Treatment::DouglasKroll, Treatment::Zora { scaled: false, in_atom: false }, Treatment::Zora { scaled: true, in_atom: false }] {
                let s = ion(8.0, l, t, 2e4, &b);
                for k in 0..2 {
                    assert!((s.level(l, k) - plain.level(l, k)).abs() < 3e-6, "{t:?} l={l} k={k}: {} against {}", s.level(l, k), plain.level(l, k));
                }
            }
        }
    }

    /// A Gaussian nucleus shrunk away is a point, and one of tin's size lifts
    /// the 1s level by the little it should.
    #[test]
    fn a_nucleus_has_a_size() {
        let b = wide(50.0);
        let electrons: Occupation = vec![vec![[1.0, 0.0]]];
        let of = |nucleus| solve(&Problem { z: 50.0, nucleus, light: LIGHT, treatment: Treatment::Dirac, exponents: &b, electrons: &electrons, xc: None, frozen: None, replaced: None, contracted: None, points: 400 }).levels[0].energy;
        let point = of(Nucleus::Point);
        assert!((of(Nucleus::Gaussian { rms: 1e-9 }) - point).abs() < 1e-3);
        // First order, on the density of the exact orbital near the nucleus:
        // positive, and a few hundredths of a hartree.
        let lift = of(Nucleus::Gaussian { rms: 4.65e-5 * 1.88973 }) - point;
        assert!(lift > 0.0 && lift < 1.0, "lifted by {lift}");
    }

    /// Decoupled in its own field, the free atom has the spin-free levels, and
    /// ionised it keeps them nearly. Planted: the four-component field taken
    /// away in place of the two-component one moved argon's 1s by 0.04 hartree.
    #[test]
    fn an_atom_decoupled_in_itself_is_exact() {
        use crate::electrons::functional::{evaluate, Functional};
        let xc = |a: f64, b: f64, x: f64, y: f64, z: f64| evaluate(Functional::Pbe, a, b, x, y, z);
        let electrons: Occupation = vec![vec![[1.0; 2]; 3], vec![[3.0; 2]; 2]];
        let b = [even_tempered(0.02, 3e8, 2.0), even_tempered(0.02, 3e7, 2.0)];
        let mut q = Problem { z: 18.0, nucleus: Nucleus::Point, light: LIGHT, treatment: Treatment::SpinFree, exponents: &b, electrons: &electrons, xc: Some(&xc), frozen: None, replaced: None, contracted: None, points: 300 };
        let exact = solve(&q);
        q.treatment = Treatment::TwoComponentInAtom;
        q.frozen = Some(&exact.field);
        let own = decoupled_field(&q);
        q.replaced = Some(&own);
        let s = solve(&q);
        // Confined to its own orbitals the atom does not notice.
        let orbitals: Vec<Vec<Vec<f64>>> = (0..2).map(|l| s.levels.iter().filter(|x| x.l == l && x.spin == 0 && x.electrons > 0.0).map(|x| x.coefficients.clone()).collect()).collect();
        let few = solve(&Problem { contracted: Some(&orbitals), ..q });
        assert!((few.energy - s.energy).abs() < 1e-6, "{} against {}", few.energy, s.energy);
        for (l, k) in [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1)] {
            assert!((s.level(l, k) - exact.level(l, k)).abs() < 1e-5, "l={l} k={k}: {} against {}", s.level(l, k), exact.level(l, k));
        }
    }

    /// The correction as numbers over the atom's primitives acts on a function
    /// of the same atom that is none of them as if it were one, against the atom decoupled
    /// again with that function among its primitives.
    ///
    /// **It asks for a denser set than the energy does.** At the spacing 2 that
    /// `element::derive` settles on, a whole function is up to 2.7e-4 hartree
    /// off, because what little of it the set cannot follow is multiplied by
    /// the correction's enormous elements between tight functions; at 1.6 the
    /// valence ones are 1e-6 off. The set is only ever used for overlaps.
    ///
    /// And its size is right: hydrogen's 1s falls by `1 / 8 c^2`, to the 0.8% that
    /// an orbital not yet relaxed leaves (6% for oxygen's). Planted:
    /// the nucleus not taken out of the correction, and the spacing 2, each fail.
    #[test]
    fn the_correction_serves_other_functions() {
        let own = even_tempered(0.03, 1e7, 1.6);
        let of = |z: f64, exponents: &[f64]| -> (Channel, Matrix) {
            let set = [exponents.to_vec()];
            let electrons: Occupation = vec![Vec::new()];
            let q = Problem { z, nucleus: Nucleus::Point, light: LIGHT, treatment: Treatment::TwoComponent, exponents: &set, electrons: &electrons, xc: None, frozen: None, replaced: None, contracted: None, points: 100 };
            (channels(&q, &grid(100)).remove(0), correction(&q).remove(0))
        };
        let (ch, d) = of(1.0, &own);
        let orbital = ion(1.0, 0, Treatment::None, LIGHT, &[own.clone()]).levels[0].coefficients.clone();
        let s: Vec<f64> = (0..own.len()).map(|i| (0..own.len()).map(|j| ch.overlap.get(i, j) * orbital[j]).sum()).collect();
        let fall: f64 = (0..own.len()).map(|i| (0..own.len()).map(|j| s[i] * d.get(i, j) * s[j]).sum::<f64>()).sum();
        let expected = -1.0 / (8.0 * LIGHT * LIGHT);
        assert!((fall / expected - 1.0).abs() < 0.015, "{fall} against {expected}");
        let (_, d) = of(29.0, &own);
        for a in [0.1, 0.7, 4.0, 30.0] {
            let mut more = own.clone();
            more.push(a);
            let (ch, e) = of(29.0, &more);
            let n = own.len();
            let form = |d: &Matrix| -> f64 {
                (0..d.n).map(|i| (0..d.n).map(|j| ch.overlap.get(n, i) * d.get(i, j) * ch.overlap.get(n, j)).sum::<f64>()).sum()
            };
            let (stored, again) = (form(&d), form(&e));
            assert!((stored - again).abs() < 3e-6 + 4e-3 * again.abs(), "exponent {a}: {stored} against {again}");
        }
    }

    /// The general form in the atom's raw primitives is the radial solver's:
    /// the same levels as the spin-free Dirac equation, from `X` and `R`
    /// carried back to a basis that is not orthogonal. Planted: `R` left out,
    /// and `X` not carried back, each fail.
    #[test]
    fn the_general_form_is_the_atoms() {
        let b = [vec![1.0], even_tempered(0.3, 3e5, 2.0)];
        let g = grid(50);
        let z = 20.0;
        let ch = channel(1, 0, 1.0, &[(2.0 / 3.0, -1.0), (1.0 / 3.0, 2.0)], &b[1], z, Nucleus::Point, &g);
        // Its matrices over the primitives: made^-1 = made^T S.
        let (n, m) = (b[1].len(), ch.p.len());
        let mut inverse = vec![0.0; m * n];
        for i in 0..m {
            for k in 0..n {
                inverse[i * n + k] = (0..n).map(|a| ch.made[a * m + i] * ch.overlap.get(a, k)).sum();
            }
        }
        let mut t = Matrix::zeros(m);
        let mut w = Matrix::zeros(m);
        for i in 0..m {
            t.set(i, i, 0.5 * ch.p[i] * ch.p[i]);
            for j in 0..m {
                w.set(i, j, ch.w.get(i, j) * ch.p[i] * ch.p[j]);
            }
        }
        let [t, v, w] = [&t, &ch.v, &w].map(|q| congruence(&inverse, n, q));
        let (x, r) = decouple(&ch.overlap, &t, &v, &w, LIGHT);
        let h = transformed(&t, &v, &w, LIGHT, &x, &r);
        let (o, kept) = orthogonaliser(&ch.overlap, 1e-10);
        let (e, _) = eigh(&congruence(&o, kept, &h));
        let exact = ch.dirac(&ch.v, &ch.w, LIGHT).0;
        for k in 0..2 {
            assert!(((e[k] - exact[k]) / exact[k]).abs() < 1e-8, "{} against {}", e[k], exact[k]);
        }
    }

    #[test]
    fn the_error_function() {
        assert!((erf(1.0) - 0.8427007929497149).abs() < 1e-15);
        assert!((erf(2.999999) - erf(3.000001)).abs() < 1e-9);
    }
}
