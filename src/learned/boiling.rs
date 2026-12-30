//! Liquid and gas side by side, out of one free energy ([`Free`]): where they are in balance at every
//! temperature the runs span, up to where they are one, and what is read off there.
//!
//! Both are the same function of temperature and density, so the gas is no more taken for ideal than the liquid
//! is. At a temperature the two have one pressure and one chemical potential, two equations for two densities, and
//! each temperature begins from the last one's answer. **The critical point** is where the pressure's first and second slopes
//! by density are both nothing. A few tens of molecules cannot show how the last few per cent before it go (their density cannot swing as
//! far as it would), so it and what is near it are the least sure.
//!
//! **Heat capacity** is the ideal gas's, at one pressure, and what the enthalpy between molecules adds. The ideal gas's is of a molecule
//! that moves and turns as things do that are not very cold, and whose waves about rest are
//! quantum ones ([`Waves`]), by its own energy.

use super::free::{Free, Of, R};
use super::Surface;
use crate::electrons::linalg::{eigh, Matrix};

/// A balance: kelvin, bar, and the liquid's and the gas's densities, g/cm3.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Balance {
    pub kelvin: f64,
    pub bar: f64,
    pub liquid: f64,
    pub gas: f64,
}

/// Every balance from the coldest up, and the critical point if the runs span it.
#[derive(Debug, Clone, Default)]
pub struct Curve {
    pub along: Vec<Balance>,
    /// Kelvin, bar, g/cm3.
    pub critical: Option<[f64; 3]>,
}

impl Free {
    /// The pressure over `kT` a molecule's mass, g/cm3, and the chemical potential over `kT`, but for what is the same at any density.
    pub(super) fn there(&self, t: f64, r: f64) -> [f64; 2] {
        let push = self.at(t, r, Of::Push);
        [r * (1.0 + push), r.ln() + self.at(t, r, Of::Whole) + push]
    }

    /// The first's slope by density.
    fn stiff(&self, t: f64, r: f64) -> f64 {
        let h = 1e-3 * r;
        let p = |r: f64| r * (1.0 + self.at(t, r, Of::Push));
        (p(r + h) - p(r - h)) / (2.0 * h)
    }

    /// The balance at a temperature, from two densities near it.
    fn balance(&self, t: f64, [mut l, mut g]: [f64; 2]) -> Option<Balance> {
        for _ in 0..60 {
            let ([pl, ml], [pg, mg]) = (self.there(t, l), self.there(t, g));
            let (p, m) = (pl - pg, ml - mg);
            let (sl, sg) = (self.stiff(t, l), self.stiff(t, g));
            if sl <= 0.0 || sg <= 0.0 {
                return None;
            }
            // dp = s dr and dmu = dp / r, in each.
            let more = (p / l - m) / (1.0 / l - 1.0 / g);
            let (dl, dg) = ((more - p) / sl, more / sg);
            let (was_l, was_g) = (l, g);
            l = (l + dl).clamp(0.8 * l, 1.2 * l);
            g = (g + dg).clamp(0.5 * g, 1.5 * g);
            if l <= 1.0001 * g {
                return None;
            }
            if (l / was_l - 1.0).abs() < 1e-10 && (g / was_g - 1.0).abs() < 1e-9 {
                return Some(Balance { kelvin: t, bar: self.pressure(t, g), liquid: l, gas: g });
            }
        }
        None
    }

    pub fn curve(&self) -> Curve {
        const PLACES: usize = 80;
        let place = |i: usize| 1.0 / ((1.0 - i as f64 / PLACES as f64) / self.span[0] + i as f64 / PLACES as f64 / self.span[1]);
        let mut along: Vec<Balance> = Vec::new();
        for t in (0..=PLACES).map(place) {
            let from = match along.last() {
                Some(b) => [b.liquid, b.gas],
                None => {
                    // The liquid under nothing, and a gas as thin as its chemical potential asks.
                    let Some(l) = self.density(t, 0.0) else { continue };
                    [l, self.there(t, l)[1].exp().min(0.1 * l)]
                }
            };
            match self.balance(t, from) {
                Some(b) => along.push(b),
                None if along.is_empty() => continue,
                None => break,
            }
        }
        let critical = along.last().filter(|b| b.kelvin < 0.999 * self.span[1]).and_then(|b| self.critical(*b));
        Curve { along, critical }
    }

    /// From the last balance found: the temperature at which the pressure no longer falls anywhere between the two.
    fn critical(&self, last: Balance) -> Option<[f64; 3]> {
        const PLACES: usize = 60;
        // The least the slope comes to between somewhat under the gas and the liquid, and where.
        let least = |t: f64| {
            let (a, b) = (0.7 * last.gas, last.liquid);
            let step = (b - a) / PLACES as f64;
            let (i, _) = (0..=PLACES).map(|i| (i, self.stiff(t, a + i as f64 * step))).min_by(|x, y| x.1.total_cmp(&y.1)).expect("places");
            let (mut a, mut b) = (a + (i as f64 - 1.0) * step, a + (i as f64 + 1.0) * step);
            for _ in 0..30 {
                let (x, y) = (a + 0.382 * (b - a), a + 0.618 * (b - a));
                if self.stiff(t, x) < self.stiff(t, y) { b = y } else { a = x }
            }
            let r = 0.5 * (a + b);
            (self.stiff(t, r), r)
        };
        let (mut cold, mut hot) = (last.kelvin, self.span[1]);
        if least(cold).0 >= 0.0 || least(hot).0 <= 0.0 {
            return None;
        }
        while hot - cold > 0.01 {
            let t = 0.5 * (cold + hot);
            if least(t).0 < 0.0 { cold = t } else { hot = t }
        }
        let (t, r) = (0.5 * (cold + hot), least(0.5 * (cold + hot)).1);
        Some([t, self.pressure(t, r), r])
    }

    /// The balance at a pressure.
    pub fn boils(&self, curve: &Curve, bar: f64) -> Option<Balance> {
        let w = curve.along.windows(2).find(|w| w[0].bar <= bar && bar < w[1].bar)?;
        let (mut a, mut b) = (w[0], w[1]);
        // ln p is all but straight in 1/T.
        for _ in 0..20 {
            let part = (bar / a.bar).ln() / (b.bar / a.bar).ln();
            let t = 1.0 / ((1.0 - part) / a.kelvin + part / b.kelvin);
            let on = |x: f64, y: f64| (x.ln() * (1.0 - part) + y.ln() * part).exp();
            let is = self.balance(t, [on(a.liquid, b.liquid), on(a.gas, b.gas)])?;
            if (is.bar / bar - 1.0).abs() < 1e-7 {
                return Some(is);
            }
            if is.bar < bar { a = is } else { b = is }
        }
        None
    }

    /// The enthalpy between molecules, kcal/mol, and the pressure's part of it, with the ideal gas's left out.
    fn enthalpy(&self, t: f64, r: f64) -> f64 {
        self.energy(t, r) + R * t * self.at(t, r, Of::Push)
    }

    /// What it takes to boil it, kcal/mol.
    pub fn takes(&self, b: &Balance) -> f64 {
        self.enthalpy(b.kelvin, b.gas) - self.enthalpy(b.kelvin, b.liquid)
    }

    /// A molecule's chemical potential at a temperature and a density, kcal/mol above one at rest by itself: `alike` as in [`Waves::free`].
    pub fn potential(&self, surface: &Surface, waves: &Waves, t: f64, r: f64, alike: f64) -> f64 {
        let grams = surface.masses.iter().sum::<f64>() / super::run::GRAM;
        let density = r / grams * super::run::CM.powi(3);
        waves.free(surface, t, density, alike) + R * t * (self.at(t, r, Of::Whole) + self.at(t, r, Of::Push))
    }

    /// What the molecules' hold on each other adds to the heat capacity at one pressure, cal/mol/K.
    pub fn holds(&self, t: f64, r: f64) -> f64 {
        const STEP: f64 = 0.01;
        let bar = self.pressure(t, r);
        let at = |t: f64| {
            let mut near = r;
            for _ in 0..30 {
                // Bar to g/cm3 over kT.
                let by = (bar - self.pressure(t, near)) * Free::bar(self.molar, t, 1.0) / self.stiff(t, near);
                near += by.clamp(-0.1 * near, 0.1 * near);
                if by.abs() < 1e-10 * near {
                    break;
                }
            }
            self.enthalpy(t, near)
        };
        1000.0 * (at(t * (1.0 + STEP)) - at(t * (1.0 - STEP))) / (2.0 * STEP * t)
    }

    /// How much of itself a bar takes off its room, 1/bar.
    pub fn gives(&self, t: f64, r: f64) -> f64 {
        Free::bar(self.molar, t, 1.0) / (r * self.stiff(t, r))
    }
}

/// A lone molecule's waves about rest, kelvin each, and whether its atoms lie on a line.
#[derive(Debug, Clone)]
pub struct Waves {
    pub kelvins: Vec<f64>,
    pub line: bool,
}

/// A lone molecule's curvature about rest over the roots of the masses it moves: hartree/bohr^2 an electron's mass.
fn curved(surface: &Surface) -> Matrix {
    let n = surface.own.atoms;
    const H: f64 = 1e-3;
    let mut m = Matrix::zeros(3 * n);
    for i in 0..3 * n {
        let pull = |by: f64| {
            let mut x = surface.own.shape.clone();
            x[i / 3][i % 3] += by;
            let mut f = vec![[0.0; 3]; n];
            surface.own.answer(&x, &mut f);
            f
        };
        let (a, b) = (pull(H), pull(-H));
        for j in 0..3 * n {
            m.a[i * 3 * n + j] = (b[j / 3][j % 3] - a[j / 3][j % 3]) / (2.0 * H) / (surface.masses[i / 3] * surface.masses[j / 3]).sqrt();
        }
    }
    for i in 0..3 * n {
        for j in 0..i {
            let mean = 0.5 * (m.a[i * 3 * n + j] + m.a[j * 3 * n + i]);
            (m.a[i * 3 * n + j], m.a[j * 3 * n + i]) = (mean, mean);
        }
    }
    m
}

/// The field of a lone molecule's own waves about its rest, hartree/bohr^2, its moving and turning left out.
pub fn field(surface: &Surface) -> Matrix {
    let own = Waves::of(surface).kelvins.len();
    let n = 3 * surface.own.atoms;
    let (w, by) = eigh(&curved(surface));
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|a, b| w[*b].total_cmp(&w[*a]));
    let root = |i: usize| surface.masses[i / 3].sqrt();
    let mut out = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            out.a[i * n + j] = order[..own].iter().map(|k| w[*k] * by.a[i * n + k] * by.a[j * n + k]).sum::<f64>() * root(i) * root(j);
        }
    }
    out
}

impl Waves {
    pub fn of(surface: &Surface) -> Waves {
        let n = surface.own.atoms;
        let m = curved(surface);
        // On a line if no atom is off the one the first two are on.
        let of = |i: usize| -> [f64; 3] { std::array::from_fn(|k| surface.own.shape[i][k] - surface.own.shape[0][k]) };
        let line = n < 3 || (2..n).all(|i| {
            let (a, b) = (of(1), of(i));
            let c = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
            let size = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
            size(c) < 1e-3 * size(a) * size(b)
        });
        // The stiffest are its own; the rest are its moving and turning.
        let mut all = eigh(&m).0;
        all.sort_by(|a, b| b.total_cmp(a));
        all.truncate((3 * n).saturating_sub(if n == 1 { 3 } else if line { 5 } else { 6 }));
        Waves { kelvins: all.into_iter().map(|w| w.max(0.0).sqrt() / crate::liquid::K_B).collect(), line: line && n > 1 }
    }

    /// How hard it is to turn about each of its own axes, the easiest first, electron masses by square bohrs.
    pub fn heavy(&self, surface: &Surface) -> Vec<f64> {
        let whole: f64 = surface.masses.iter().sum();
        let shape = &surface.own.shape;
        let middle: [f64; 3] = std::array::from_fn(|k| shape.iter().zip(&surface.masses).map(|(x, m)| m * x[k]).sum::<f64>() / whole);
        let mut heavy = Matrix::zeros(3);
        for (x, m) in shape.iter().zip(&surface.masses) {
            let d: [f64; 3] = std::array::from_fn(|k| x[k] - middle[k]);
            let size = d.iter().map(|x| x * x).sum::<f64>();
            for i in 0..3 {
                (0..3).for_each(|j| heavy.a[3 * i + j] += m * (if i == j { size } else { 0.0 } - d[i] * d[j]));
            }
        }
        eigh(&heavy).0
    }

    /// The free energy of a molecule of the ideal gas, kcal/mol above one at rest, at a density in molecules a cubic bohr: it moves
    /// and turns as things do that are not very cold, its waves are quantum ones, and `alike` is how many ways of turning it
    /// leave it as it was. What it is beyond that is [`super::alone`]'s.
    pub fn free(&self, surface: &Surface, t: f64, density: f64, alike: f64) -> f64 {
        const PI: f64 = std::f64::consts::PI;
        let kt = crate::liquid::K_B * t;
        let whole: f64 = surface.masses.iter().sum();
        // In atomic units h is 2 pi.
        let moving = (whole * kt / (2.0 * PI)).powf(1.5) / density;
        let about = self.heavy(surface);
        let turning = match (surface.own.atoms, self.line) {
            (1, _) => 1.0,
            (_, true) => 2.0 * about[2] * kt / alike,
            _ => PI.sqrt() / alike * about.iter().map(|i| (2.0 * i * kt).sqrt()).product::<f64>(),
        };
        let own: f64 = self.kelvins.iter().map(|w| 0.5 * w + t * (1.0 - (-w / t).exp()).ln()).sum();
        R * (own - t * (moving * turning).ln())
    }

    /// The ideal gas's heat capacity at one pressure, cal/mol/K; `atoms` in a molecule.
    pub fn heat(&self, t: f64, atoms: usize) -> f64 {
        let turning = if atoms == 1 { 0.0 } else if self.line { 1.0 } else { 1.5 };
        let own: f64 = self.kelvins.iter().map(|w| w / t).map(|x| if x < 1e-6 { 1.0 } else { (0.5 * x / (0.5 * x).sinh()).powi(2) }).sum();
        1000.0 * R * (2.5 + turning + own)
    }
}

#[cfg(test)]
mod tests {
    use super::super::free::tests::{fluid, told, B, C, MOLAR};
    use super::*;

    /// Van der Waals's fluid has its critical point at `8c/27b` and a third of `1/b`, and every balance
    /// can be found of its own equation.
    #[test]
    fn a_known_fluid_boils_along_its_whole_curve() {
        let f = fluid();
        let curve = f.curve();
        let mu = |t: f64, r: f64| r.ln() - (1.0 - B * r).ln() + 1.0 / (1.0 - B * r) - 2.0 * C * r / t;
        let mut seen = 0;
        for bar in [3.0, 10.0, 60.0, 150.0, 200.0] {
            let is = f.boils(&curve, bar).expect("it boils");
            // Truly: at its own temperature, by halving between the two turns of the pressure.
            let mut t = [230.0, 634.0];
            let (mut l, mut g) = (0.0, 0.0);
            for _ in 0..50 {
                let m = 0.5 * (t[0] + t[1]);
                let p = |r: f64| told(m, r).pressure[0];
                let places: Vec<f64> = (1..4000).map(|i| i as f64 * 3.5e-4).collect();
                let rises: Vec<bool> = places.windows(2).map(|w| p(w[1]) > p(w[0])).collect();
                let first = places[rises.iter().position(|r| !r).expect("a turn")];
                let last = places[rises.iter().rposition(|r| !r).expect("a turn") + 1];
                let root = |mut a: f64, mut b: f64| {
                    for _ in 0..60 {
                        let m = 0.5 * (a + b);
                        if p(m) < bar { a = m } else { b = m }
                    }
                    0.5 * (a + b)
                };
                // No gas so squeezed: it is colder than that; no liquid so little: hotter.
                let side = if p(first) < bar { -1.0 } else if p(last) > bar { 1.0 } else {
                    (l, g) = (root(last, 1.427), root(1e-9, first));
                    mu(m, l) - mu(m, g)
                };
                if side < 0.0 { t[0] = m } else { t[1] = m }
            }
            println!("{bar} bar: {:.2} K for {:.2}, liquid {:.4} for {l:.4}, gas {:.5} for {g:.5}", is.kelvin, t[0], is.liquid, is.gas);
            assert!((is.kelvin / t[0] - 1.0).abs() < 0.005 && (is.liquid / l - 1.0).abs() < 0.01 && (is.gas / g - 1.0).abs() < 0.04);
            // Its energy is -c rho whatever the temperature, and its pressure's part is of its own equation.
            let h = |r: f64| -R * C * r + R * is.kelvin * (1.0 / (1.0 - B * r) - C * r / is.kelvin);
            assert!((f.takes(&is) / (h(g) - h(l)) - 1.0).abs() < 0.03, "{} for {}", f.takes(&is), h(g) - h(l));
            seen += 1;
        }
        let [t, p, r] = curve.critical.expect("a critical point");
        let (tc, rc) = (8.0 * C / 27.0 / B, 1.0 / 3.0 / B);
        let pc = told(tc, rc).pressure[0];
        println!("critical {t:.1} K, {p:.0} bar, {r:.3} for {tc:.1}, {pc:.0}, {rc:.3}");
        assert!(seen == 5 && (t / tc - 1.0).abs() < 0.01 && (p / pc - 1.0).abs() < 0.05 && (r / rc - 1.0).abs() < 0.1);
        assert!(f.boils(&curve, 1.1 * pc).is_none());
        // Cp less Cv is T (dp/dT)^2 / (rho^2 dp/drho): by the fit's own slopes that is what it says to the last
        // thousandths; and it is near the fluid's, whose Cv has nothing between molecules (a second slope is where a fit is worst).
        let (t, r) = (350.0, 1.1);
        let (a, k) = (1.0 / (1.0 - B * r), 1.0 / (1.0 - B * r).powi(2) - 2.0 * C * r / t);
        let want = 1000.0 * R * (a * a / k - 1.0);
        let slope = |of: &dyn Fn(f64) -> f64| (of(t + 1.0) - of(t - 1.0)) / 2.0;
        let (warms, pushes) = (slope(&|t| f.energy(t, r)), slope(&|t| f.pressure(t, r)) * Free::bar(MOLAR, t, r));
        let whole = 1000.0 * (warms + R * ((t * pushes).powi(2) / f.stiff(t, r) - 1.0));
        println!("heat {:.3} for {whole:.3} and {want:.2}; gives {:.2e}", f.holds(t, r), f.gives(t, r));
        assert!((f.holds(t, r) / whole - 1.0).abs() < 0.005 && (f.holds(t, r) / want - 1.0).abs() < 0.15);
        let gives = Free::bar(MOLAR, t, r) / k;
        let by = 0.002 / (f.pressure(t, 1.001 * r) - f.pressure(t, 0.999 * r));
        assert!((f.gives(t, r) / by - 1.0).abs() < 0.005 && (f.gives(t, r) / gives - 1.0).abs() < 0.1, "{by}");
    }

    /// Water's own waves, by what the engine's electrons made of the molecule, and its gas's heat capacity.
    #[test]
    fn a_lone_waters_waves_and_heat() {
        let surface = Surface::read(include_str!("../../runs/e8f/hogg/simulation/trial/pc-water/small-0.surface")).expect("a surface");
        let w = Waves::of(&surface);
        println!("{:?} {:.3} {:.3}", w, w.heat(373.0, 3), w.heat(1000.0, 3));
        // Measured, harmonic: 3943, 3832 and 1649 cm-1 (1.4388 K each); the functional's are a few per cent softer.
        for (is, of) in w.kelvins.iter().zip([3943.0, 3832.0, 1649.0]) {
            assert!((is / (1.4388 * of) - 1.0).abs() < 0.08, "{is}");
        }
        // Measured: 8.14 and 9.87 cal/mol/K.
        assert!(!w.line && (w.heat(373.0, 3) - 8.14).abs() < 0.1 && (w.heat(1000.0, 3) - 9.87).abs() < 0.3);
        // Its entropy at 298.15 K and a bar, all but the waves' rest: measured, 45.1 cal/mol/K.
        let density = |t: f64| 1.0 / crate::liquid::BAR_PER_HARTREE_PER_BOHR3 / (crate::liquid::K_B * t);
        let g = |t: f64| w.free(&surface, t, density(t), 2.0);
        let entropy = -1000.0 * (g(298.65) - g(297.65));
        println!("entropy {entropy:.2} cal/mol/K");
        assert!((entropy - 45.10).abs() < 0.15, "{entropy}");
    }
}
