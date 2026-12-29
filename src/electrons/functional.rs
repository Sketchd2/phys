//! Exchange-correlation functionals: LDA and PBE, spin-resolved.
//!
//! # What is derived and what is stored
//!
//! * **Exchange** of the uniform electron gas is exact and has no parameter:
//!   `-(3/4)(6/pi)^(1/3) (rho_a^(4/3) + rho_b^(4/3))`.
//! * **Correlation** of the uniform gas is not known in closed form. It was
//!   computed by quantum Monte Carlo (Ceperley and Alder, 1980) and Perdew and
//!   Wang (1992) gave it the analytic form used here, with its high- and
//!   low-density limits built in. Its constants are a *fit to that simulation*:
//!   a derived law of a model system, stored as a shortcut, which is the input
//!   every non-empirical functional is built on. The digits are libxc's
//!   (`PW_MOD`), so that this agrees with the reference implementation.
//! * **PBE** (Perdew, Burke and Ernzerhof, 1996) adds the density's gradient.
//!   Its constants are not fitted to anything chemical: `kappa = 0.804` is the
//!   Lieb-Oxford bound, `mu` makes exchange cancel correlation's gradient term
//!   to second order, `beta` is the high-density gradient expansion of
//!   correlation and `gamma = (1 - ln 2) / pi^2` its logarithmic limit.
//!
//! # Derivatives by arithmetic, not by hand
//!
//! A Kohn-Sham potential needs the energy density's derivatives with respect
//! to both spin densities and the three gradient invariants. PBE's are long,
//! and transcribing them is where implementations go wrong. Here the energy is
//! evaluated once in forward-mode dual numbers ([`D`]) carrying all five
//! partial derivatives, so the potential is exactly the derivative of the
//! energy that is evaluated — by construction rather than by care.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// A value and its derivatives with respect to
/// `(rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct D {
    pub v: f64,
    pub d: [f64; 5],
}

impl D {
    pub fn c(v: f64) -> D {
        D { v, d: [0.0; 5] }
    }
    fn var(v: f64, k: usize) -> D {
        let mut d = [0.0; 5];
        d[k] = 1.0;
        D { v, d }
    }
    fn chain(self, f: f64, df: f64) -> D {
        let mut d = self.d;
        for x in &mut d {
            *x *= df;
        }
        D { v: f, d }
    }
    pub fn ln(self) -> D {
        self.chain(self.v.ln(), 1.0 / self.v)
    }
    pub fn exp(self) -> D {
        let e = self.v.exp();
        self.chain(e, e)
    }
    pub fn sqrt(self) -> D {
        let s = self.v.sqrt();
        self.chain(s, 0.5 / s)
    }
    pub fn powf(self, p: f64) -> D {
        let f = self.v.powf(p);
        self.chain(f, if self.v == 0.0 { 0.0 } else { p * f / self.v })
    }
    pub fn powi(self, p: i32) -> D {
        self.chain(self.v.powi(p), p as f64 * self.v.powi(p - 1))
    }
}

impl Add for D {
    type Output = D;
    fn add(self, o: D) -> D {
        let mut d = self.d;
        for k in 0..5 {
            d[k] += o.d[k];
        }
        D { v: self.v + o.v, d }
    }
}
impl Sub for D {
    type Output = D;
    fn sub(self, o: D) -> D {
        let mut d = self.d;
        for k in 0..5 {
            d[k] -= o.d[k];
        }
        D { v: self.v - o.v, d }
    }
}
impl Mul for D {
    type Output = D;
    fn mul(self, o: D) -> D {
        let mut d = [0.0; 5];
        for k in 0..5 {
            d[k] = self.d[k] * o.v + self.v * o.d[k];
        }
        D { v: self.v * o.v, d }
    }
}
impl Div for D {
    type Output = D;
    fn div(self, o: D) -> D {
        let inv = 1.0 / o.v;
        let mut d = [0.0; 5];
        for k in 0..5 {
            d[k] = (self.d[k] - self.v * inv * o.d[k]) * inv;
        }
        D { v: self.v * inv, d }
    }
}
impl Neg for D {
    type Output = D;
    fn neg(self) -> D {
        let mut d = self.d;
        for x in &mut d {
            *x = -*x;
        }
        D { v: -self.v, d }
    }
}
impl Add<f64> for D {
    type Output = D;
    fn add(self, o: f64) -> D {
        D { v: self.v + o, d: self.d }
    }
}
impl Sub<f64> for D {
    type Output = D;
    fn sub(self, o: f64) -> D {
        D { v: self.v - o, d: self.d }
    }
}
impl Mul<f64> for D {
    type Output = D;
    fn mul(self, o: f64) -> D {
        let mut d = self.d;
        for x in &mut d {
            *x *= o;
        }
        D { v: self.v * o, d }
    }
}
impl Div<f64> for D {
    type Output = D;
    fn div(self, o: f64) -> D {
        self * (1.0 / o)
    }
}
impl Add<D> for f64 {
    type Output = D;
    fn add(self, o: D) -> D {
        o + self
    }
}
impl Sub<D> for f64 {
    type Output = D;
    fn sub(self, o: D) -> D {
        -o + self
    }
}
impl Mul<D> for f64 {
    type Output = D;
    fn mul(self, o: D) -> D {
        o * self
    }
}
impl Div<D> for f64 {
    type Output = D;
    fn div(self, o: D) -> D {
        D::c(self) / o
    }
}

/// Which functional.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Functional {
    /// Local spin density: Slater exchange, PW92 correlation.
    Lda,
    /// Perdew-Burke-Ernzerhof.
    Pbe,
    /// The semilocal part of a van der Waals density functional with PBE's
    /// exchange: PBE exchange and LDA correlation, the non-local correlation
    /// added on top (`vdw`). Nothing in it is fitted (PLAY.md E7).
    PbeXLdaC,
    /// The semilocal part of published vdW-DF1 (Dion et al. 2004): revPBE
    /// exchange — PBE's form with `kappa = 1.245`, the one constant Zhang and
    /// Yang fitted to atomic exchange energies — and LDA correlation.
    RevPbeXLdaC,
    /// The semilocal part of vdW-DF2 (Lee et al. 2010): refit PW86 exchange,
    /// `F(s) = (1 + 1.851 s^2 + 17.33 s^4 + 0.163 s^6)^(1/15)`, and LDA
    /// correlation. Here only to check the non-local implementation against
    /// published vdW-DF2 binding energies; its constants are refit.
    Rpw86XLdaC,
    /// The semilocal part of rev-vdW-DF2 (Hamada 2014): B86b's form with the
    /// gradient expansion's `mu = 10/81` and `kappa = 0.7114` from the
    /// large-gradient behaviour of B88 exchange, and LDA correlation. Here to be
    /// measured beside the others (`runs/e8f/hogg/partners.md`).
    B86rXLdaC,
    /// The semilocal part of vdW-DF-cx (Berland and Hyldgaard 2014): exchange
    /// that follows the kernel's own gradient expansion, `-Z_ab / 9`, at small
    /// gradients and refit PW86 at large, and LDA correlation. Here to be
    /// measured beside the others.
    CxXLdaC,
    /// The semilocal part of optB88-vdW (Klimes et al. 2010): B88's form with
    /// `mu = 0.22` and `mu / beta = 1.2`, both fitted by its authors to the binding of 22
    /// pairs of molecules, and LDA correlation. Here to be measured beside the others.
    B88oXLdaC,
    /// The semilocal part of optB86b-vdW (Klimes et al. 2011): B86b's form with
    /// `mu = 0.1234` and `kappa = 1`, the first from solids and the second by those pairs, and
    /// LDA correlation. Here to be measured beside the others.
    B86bXLdaC,
}

/// How exchange depends on the reduced gradient `s`.
#[derive(Debug, Clone, Copy)]
enum Enhancement {
    /// PBE's form, `1 + kappa - kappa / (1 + mu s^2 / kappa)`.
    Pbe { kappa: f64 },
    /// Refit PW86.
    Rpw86,
    /// `1 + mu s^2 / (1 + mu s^2 / kappa)^(4/5)`.
    B86 { mu: f64, kappa: f64 },
    /// `1 + mu s^2 / (1 + beta s arcsinh(c s))`, `c = 2^(4/3) (3 pi^2)^(1/3)`.
    B88 { mu: f64, beta: f64 },
    /// `(1 + mu s^2) / (1 + a s^6) + a s^6 / (b + a s^6) F_rPW86`.
    Cx,
}

impl Functional {
    pub fn needs_gradient(self) -> bool {
        !matches!(self, Functional::Lda)
    }

    fn enhancement(self) -> Option<Enhancement> {
        match self {
            Functional::Lda => None,
            Functional::Pbe | Functional::PbeXLdaC => Some(Enhancement::Pbe { kappa: 0.804 }),
            Functional::RevPbeXLdaC => Some(Enhancement::Pbe { kappa: 1.245 }),
            Functional::Rpw86XLdaC => Some(Enhancement::Rpw86),
            Functional::B86rXLdaC => Some(Enhancement::B86 { mu: 10.0 / 81.0, kappa: 0.7114 }),
            Functional::B86bXLdaC => Some(Enhancement::B86 { mu: 0.1234, kappa: 1.0 }),
            Functional::B88oXLdaC => Some(Enhancement::B88 { mu: 0.22, beta: 0.22 / 1.2 }),
            Functional::CxXLdaC => Some(Enhancement::Cx),
        }
    }

    /// Whether correlation has PBE's gradient term, or is the uniform gas's
    /// alone (as it is beneath a non-local correlation).
    fn gradient_correlation(self) -> bool {
        matches!(self, Functional::Pbe)
    }
}

/// Below this a spin density is treated as absent.
pub const DENSITY_FLOOR: f64 = 1e-14;

const PI: f64 = std::f64::consts::PI;

/// PW92's `G(rs)` for one parameter set.
fn pw_g(rs: D, a: f64, a1: f64, b1: f64, b2: f64, b3: f64, b4: f64) -> D {
    let srs = rs.sqrt();
    let den = 2.0 * a * (b1 * srs + b2 * rs + b3 * rs * srs + b4 * rs * rs);
    -2.0 * a * (1.0 + a1 * rs) * (1.0 + 1.0 / den).ln()
}

/// Uniform-gas correlation energy per electron, `(rs, zeta)`.
fn pw92(rs: D, zeta: D) -> D {
    let ec0 = pw_g(rs, 0.0310907, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294);
    let ec1 = pw_g(rs, 0.01554535, 0.20548, 14.1189, 6.1977, 3.3662, 0.62517);
    let mac = pw_g(rs, 0.0168869, 0.11125, 10.357, 3.6231, 0.88026, 0.49671);
    let fz20 = 1.709920934161365617563962776245;
    let fz = ((1.0 + zeta).powf(4.0 / 3.0) + (1.0 - zeta).powf(4.0 / 3.0) - 2.0) / (2f64.powf(4.0 / 3.0) - 2.0);
    let z4 = zeta.powi(4);
    ec0 - mac * fz * (1.0 - z4) / fz20 + (ec1 - ec0) * fz * z4
}

/// The uniform gas's correlation energy per electron at density `n`,
/// spin-unpolarised (PW92): what the non-local functional's `q0` is built on.
pub fn lda_correlation_per_electron(n: f64) -> f64 {
    lda_correlation_per_electron_and_slope(n).0
}

/// [`lda_correlation_per_electron`] and its derivative with respect to `n`,
/// by the same dual-number arithmetic as the rest of this module.
pub fn lda_correlation_per_electron_and_slope(n: f64) -> (f64, f64) {
    let nd = D::var(n, 0);
    let rs = (3.0 / (4.0 * PI) / nd).powf(1.0 / 3.0);
    let e = pw92(rs, D::c(0.0));
    (e.v, e.d[0])
}

/// Refit PW86's enhancement factor.
fn rpw86(s2: D) -> D {
    (1.0 + 1.851 * s2 + 17.33 * s2 * s2 + 0.163 * s2 * s2 * s2).powf(1.0 / 15.0)
}

/// Exchange energy density of a spin-unpolarised density `n` with
/// `|grad n|^2 = g2`, per volume: the spin-scaling relation builds the
/// polarised case from two of these.
fn exchange_unpolarised(n: D, g2: Option<(D, Enhancement)>) -> D {
    let ex_unif = -0.75 * (3.0 / PI).powf(1.0 / 3.0) * n.powf(4.0 / 3.0);
    match g2 {
        None => ex_unif,
        Some((g2, form)) => {
            let kf = (3.0 * PI * PI * n).powf(1.0 / 3.0);
            let s2 = g2 / (4.0 * kf * kf * n * n);
            let fx = match form {
                Enhancement::Pbe { kappa } => {
                    let mu = 0.2195149727645171;
                    1.0 + kappa - kappa / (1.0 + mu * s2 / kappa)
                }
                Enhancement::Rpw86 => rpw86(s2),
                Enhancement::B86 { mu, kappa } => {
                    let x = mu * s2;
                    1.0 + x * (1.0 + x / kappa).powf(-0.8)
                }
                Enhancement::B88 { mu, beta } => {
                    // `s arcsinh(c s)` is `c s^2` and less where `s` is nothing, whose root has no slope.
                    let c = 2f64.powf(4.0 / 3.0) * (3.0 * PI * PI).powf(1.0 / 3.0);
                    let x = c * c * s2;
                    let turns = if x.v < 1e-6 { c * s2 * (1.0 - x / 6.0) } else { s2.sqrt() * (x.sqrt() + (1.0 + x).sqrt()).ln() };
                    1.0 + mu * s2 / (1.0 + beta * turns)
                }
                Enhancement::Cx => {
                    let a = 0.02178 * s2 * s2 * s2;
                    (1.0 + 0.8491 / 9.0 * s2) / (1.0 + a) + a / (1.15 + a) * rpw86(s2)
                }
            };
            ex_unif * fx
        }
    }
}

/// Energy density per volume and its five partial derivatives.
pub fn evaluate(f: Functional, ra: f64, rb: f64, saa: f64, sab: f64, sbb: f64) -> (f64, [f64; 5]) {
    let ra_ = ra.max(0.0);
    let rb_ = rb.max(0.0);
    if ra_ + rb_ < DENSITY_FLOOR {
        return (0.0, [0.0; 5]);
    }
    let a = D::var(ra_, 0);
    let b = D::var(rb_, 1);
    let gaa = D::var(saa.max(0.0), 2);
    let gab = D::var(sab, 3);
    let gbb = D::var(sbb.max(0.0), 4);
    let form = f.enhancement();
    // Exchange, spin by spin: E_x[a, b] = (E_x[2a] + E_x[2b]) / 2.
    let mut e = D::c(0.0);
    if ra_ > DENSITY_FLOOR {
        e = e + 0.5 * exchange_unpolarised(2.0 * a, form.map(|f| (4.0 * gaa, f)));
    }
    if rb_ > DENSITY_FLOOR {
        e = e + 0.5 * exchange_unpolarised(2.0 * b, form.map(|f| (4.0 * gbb, f)));
    }
    // Correlation.
    let n = a + b;
    let zeta = ((a - b) / n).powf(1.0).clamp_unit();
    let rs = (3.0 / (4.0 * PI) / n).powf(1.0 / 3.0);
    let ec = pw92(rs, zeta);
    let mut ecorr = n * ec;
    if f.gradient_correlation() {
        let beta = 0.06672455060314922;
        let gamma = (1.0 - 2f64.ln()) / (PI * PI);
        let phi = ((1.0 + zeta).powf(2.0 / 3.0) + (1.0 - zeta).powf(2.0 / 3.0)) * 0.5;
        let kf = (3.0 * PI * PI * n).powf(1.0 / 3.0);
        let ks = (4.0 * kf / PI).sqrt();
        let g2 = gaa + 2.0 * gab + gbb;
        let t2 = g2 / (4.0 * phi * phi * ks * ks * n * n);
        let phi3 = phi.powi(3);
        let aa = (beta / gamma) / ((-ec / (gamma * phi3)).exp() - 1.0);
        let at2 = aa * t2;
        let h = gamma * phi3 * (1.0 + (beta / gamma) * t2 * (1.0 + at2) / (1.0 + at2 + at2 * at2)).ln();
        ecorr = ecorr + n * h;
    }
    e = e + ecorr;
    (e.v, e.d)
}

trait ClampUnit {
    fn clamp_unit(self) -> Self;
}
impl ClampUnit for D {
    /// Spin polarisation held inside `[-1, 1]`, where `(1 - zeta)^(4/3)` exists.
    fn clamp_unit(self) -> D {
        if self.v > 1.0 {
            D { v: 1.0, d: [0.0; 5] }
        } else if self.v < -1.0 {
            D { v: -1.0, d: [0.0; 5] }
        } else {
            self
        }
    }
}
