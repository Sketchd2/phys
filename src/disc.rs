//! The gas round a young star, in rings: how thick it lies, how it goes round,
//! what it gives its neighbours, and what it does to a grain or a rock.
//!
//! **What is here is what follows with no choice in it** (`docs/GAS.md`): weight
//! against warmth, turning kept, and gas particles hitting a ball. What is not:
//!
//! * **Why the gas moves inward.** [`spread`] is given each ring's stress and says
//!   what follows; nothing here says what the stress is. With none, no gas moves.
//! * **How warm it is.** That wants what dust takes up of light.
//! * **Drag where the flow past a ball breaks up** ([`drag`] says `None`).
//! * **The disc's own weight** on itself: a tenth of the star's or less.
//! * How grains lie in the layer: here they are mixed through it.

use crate::induction::erf;
use crate::units::{G, K_B};
use std::f64::consts::PI;

/// Where a node lies when it is a piece of a disc. It goes round with its ring.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sector {
    /// m from the middle.
    pub inner: f64,
    pub outer: f64,
    /// Radians; a ring not cut spans the whole turn.
    pub from: f64,
    pub span: f64,
}

impl Sector {
    pub fn ring(inner: f64, outer: f64) -> Sector {
        Sector { inner, outer, from: 0.0, span: 2.0 * PI }
    }
    /// m^2, seen from above.
    pub fn area(&self) -> f64 {
        0.5 * self.span * (self.outer * self.outer - self.inner * self.inner)
    }
    /// Half of its area lies within this.
    pub fn at(&self) -> f64 {
        (0.5 * (self.inner * self.inner + self.outer * self.outer)).sqrt()
    }
}

/// Grains of one size.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grains {
    /// Radius, m.
    pub size: f64,
    /// Of what a grain is made of, kg/m^3.
    pub density: f64,
    /// kg/m^2 of disc seen from above.
    pub mass: f64,
    /// m/s, against a round orbit there.
    pub inward: f64,
    pub around: f64,
}

/// One ring, or a piece of one.
#[derive(Debug, Clone, PartialEq)]
pub struct Ring {
    pub place: Sector,
    /// kg/m^2 seen from above.
    pub gas: f64,
    pub temperature: f64,
    /// Mass of one of its molecules, and how wide it is.
    pub molecule: f64,
    pub width: f64,
    pub inward: f64,
    pub around: f64,
    pub grains: Vec<Grains>,
}

impl Ring {
    pub fn mass(&self) -> f64 {
        self.gas * self.place.area()
    }
    /// How fast its molecules go in one direction, m/s: `sqrt(k T / m)`.
    pub fn warmth(&self) -> f64 {
        (K_B * self.temperature / self.molecule).sqrt()
    }
    /// How high it lies, m: where its weight in the star's pull has thinned it by
    /// `exp(-1/2)`. The star's pull down is as the height, near the middle plane.
    pub fn thickness(&self, star: f64) -> f64 {
        self.warmth() / turns(star, self.place.at())
    }
    /// kg/m^3 at a height.
    pub fn density(&self, star: f64, up: f64) -> f64 {
        let h = self.thickness(star);
        self.gas / ((2.0 * PI).sqrt() * h) * (-0.5 * (up / h).powi(2)).exp()
    }
    /// How it resists sliding, Pa s: Chapman and Enskog's hard spheres, as
    /// [`crate::transport::gas_conductivity`].
    pub fn viscosity(&self) -> f64 {
        5.0 / 16.0 * (PI * self.molecule * K_B * self.temperature).sqrt() / (PI * self.width * self.width)
    }
}

/// Radians a second of a round orbit.
pub fn turns(star: f64, r: f64) -> f64 {
    (G * star / (r * r * r)).sqrt()
}

/// What a round orbit carries of turning, m^2/s.
fn turning(star: f64, r: f64) -> f64 {
    (G * star * r).sqrt()
}

/// What left the rings in a [`spread`].
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Left {
    /// kg to the star, and the turning it took, kg m^2/s.
    pub mass: f64,
    pub turning: f64,
}

/// Gas and its grains moved between rings by the stress in them, for `dt`.
///
/// `slides(k)` is ring `k`'s stress over its gas, m^2/s^2: across a circle there, each
/// kilogram a square metre holds drags the outside round with this force a metre
/// (Pa m per kg/m^2). A stress carries turning outward, and a ring can only hold
/// what a round orbit there has: gas goes the way that keeps both. The outermost has
/// nothing outside it to drag on and bears no stress, so gas that comes to it stays:
/// there should be room for a disc to spread. What goes within the innermost is the star's.
///
/// Written as what crosses each edge, so mass is kept to rounding, and turning
/// too, whatever the step. The step is taken at its end (no step is too long to be
/// stable; one short of the time a ring takes to empty is right to a few hundredths).
pub fn spread(star: f64, rings: &mut [Ring], dt: f64, slides: impl Fn(usize) -> f64) -> Left {
    let n = rings.len();
    if n == 0 || !(dt > 0.0) {
        return Left::default();
    }
    let j: Vec<f64> = rings.iter().map(|r| turning(star, r.place.at())).collect();
    let within = turning(star, rings[0].place.inner);
    // The turning force across ring k is g[k] times the mass it will have.
    let g: Vec<f64> = (0..n).map(|k| {
        if k + 1 == n { return 0.0; }
        let p = &rings[k].place;
        p.at().powi(2) * p.span * slides(k) / p.area()
    }).collect();
    // Outward across the edge above k: (g[k] m[k] - g[k+1] m[k+1]) / (j[k+1] - j[k]).
    let up: Vec<f64> = (0..n - 1).map(|k| dt / (j[k + 1] - j[k])).collect();
    // Across the innermost edge, inward: g[0] m[0] / (j[0] - within).
    let down = dt / (j[0] - within);
    let was: Vec<f64> = rings.iter().map(Ring::mass).collect();
    let (mut c, mut d) = (vec![0.0; n], vec![0.0; n]);
    for k in 0..n {
        let below = if k == 0 { down } else { up[k - 1] };
        let above = if k + 1 < n { up[k] } else { 0.0 };
        let lower = if k == 0 { 0.0 } else { -g[k - 1] * below };
        let own = 1.0 + g[k] * (below + above);
        let upper = if k + 1 < n { -g[k + 1] * above } else { 0.0 };
        let (c0, d0) = if k == 0 { (0.0, 0.0) } else { (c[k - 1], d[k - 1]) };
        let w = own - lower * c0;
        c[k] = upper / w;
        d[k] = (was[k] - lower * d0) / w;
    }
    let mut now = d;
    for k in (0..n - 1).rev() {
        now[k] -= c[k] * now[k + 1];
    }
    // Out of the new masses only what crosses is taken, so that what one loses the
    // other gains to the last place.
    let across: Vec<f64> = (0..n - 1).map(|k| (g[k] * now[k] - g[k + 1] * now[k + 1]) * up[k]).collect();
    let star_gets = g[0] * now[0] * down;
    for k in 0..n {
        let came = if k == 0 { -star_gets } else { across[k - 1] };
        let went = if k + 1 < n { across[k] } else { 0.0 };
        let area = rings[k].place.area();
        rings[k].gas += (came - went) / area;
        // How fast that is, across its middle.
        rings[k].inward = if rings[k].gas > 0.0 { -0.5 * (came + went) / dt / (rings[k].gas * rings[k].place.span * rings[k].place.at()) } else { 0.0 };
    }
    Left { mass: star_gets, turning: star_gets * within }
}

/// How much slower than a round orbit gas goes at each ring, m/s, for being held
/// up in part by what presses from within: from the pressure in the middle plane.
pub fn headwind(star: f64, rings: &[Ring]) -> Vec<f64> {
    let p: Vec<(f64, f64)> = rings.iter().map(|r| (r.place.at().ln(), (r.density(star, 0.0) * r.warmth().powi(2)).ln())).collect();
    (0..rings.len()).map(|k| {
        let (a, b) = (k.saturating_sub(1), (k + 1).min(rings.len() - 1));
        if a == b || !p[a].1.is_finite() || !p[b].1.is_finite() {
            return 0.0;
        }
        let steep = (p[b].1 - p[a].1) / (p[b].0 - p[a].0);
        -0.5 * steep * rings[k].warmth().powi(2) / (turns(star, rings[k].place.at()) * rings[k].place.at())
    }).collect()
}

/// How the grains in a ring and its gas go past each other, all sizes at once:
/// each drags the gas and the gas drags each, and none is speeding up. Nakagawa,
/// Sekiya and Hayashi's (1986) for one size; the same equations for any number.
/// What the gas gets outward the grains lose inward, to rounding. Added to what
/// the gas had of its own ([`spread`]).
pub fn drift(star: f64, ring: &mut Ring, headwind: f64) {
    let own = ring.inward;
    let w = turns(star, ring.place.at());
    let stop: Vec<f64> = ring.grains.iter().map(|g| stopping(star, ring, g).map_or(f64::INFINITY, |t| t * w)).collect();
    let (mut a, mut b) = (1.0, 0.0);
    for (g, s) in ring.grains.iter().zip(&stop).filter(|(_, s)| s.is_finite()) {
        let much = g.mass / ring.gas / (1.0 + s * s);
        a += much;
        b += much * s;
    }
    // Against a round orbit, outward and around.
    let (out, around) = (2.0 * headwind * b / (a * a + b * b) - own, -headwind * a / (a * a + b * b));
    (ring.inward, ring.around) = (-out, around);
    for (g, s) in ring.grains.iter_mut().zip(&stop) {
        (g.inward, g.around) = if s.is_finite() {
            (-(out + 2.0 * s * around) / (1.0 + s * s), (around - 0.5 * s * out) / (1.0 + s * s))
        } else {
            (0.0, 0.0)
        };
    }
}

/// Grains carried from ring to ring at the speeds they have, for `dt`: what
/// crosses an edge comes from the side it leaves. Returns what the star got, kg.
/// Steps are cut so that no ring gives more than half of what it has.
pub fn carry_grains(rings: &mut [Ring], dt: f64) -> f64 {
    let sizes = rings.iter().map(|r| r.grains.len()).max().unwrap_or(0);
    let mut lost = 0.0;
    for s in 0..sizes {
        // Kilograms a second through a metre of edge for each kilogram in the ring.
        let quick: Vec<f64> = rings.iter().map(|r| r.grains.get(s).map_or(0.0, |g| {
            let edge = if g.inward > 0.0 { r.place.inner } else { r.place.outer };
            g.inward * r.place.span * edge / r.place.area()
        })).collect();
        let most = quick.iter().fold(0.0f64, |m, q| m.max(q.abs())) * dt;
        let parts = (2.0 * most).ceil().max(1.0);
        for _ in 0..parts as u64 {
            let went: Vec<f64> = rings.iter().zip(&quick).map(|(r, q)| r.grains.get(s).map_or(0.0, |g| g.mass * r.place.area() * q * dt / parts)).collect();
            for (k, &m) in went.iter().enumerate() {
                let to = if m > 0.0 { k.checked_sub(1) } else { Some(k + 1) };
                match to {
                    None => lost += m,
                    // The outermost edge lets nothing out.
                    Some(t) if t >= rings.len() || rings[t].grains.len() <= s => continue,
                    Some(t) => {
                        let area = rings[t].place.area();
                        rings[t].grains[s].mass += m.abs() / area;
                    }
                }
                let area = rings[k].place.area();
                rings[k].grains[s].mass -= m.abs() / area;
            }
        }
    }
    lost
}

/// Seconds in which gas brings a slow grain in the middle plane to its own speed.
pub fn stopping(star: f64, ring: &Ring, g: &Grains) -> Option<f64> {
    let slow = 1e-6 * ring.warmth();
    let f = drag(ring.density(star, 0.0), ring.warmth(), ring.viscosity(), g.size, slow)?;
    Some(4.0 / 3.0 * PI * g.size.powi(3) * g.density * slow / f)
}

/// The force of gas on a ball going through it at `v`, N.
///
/// **A ball small beside how far a molecule goes between hits** meets them one by one:
/// each comes with its own speed added to the ball's and bounces off. Summed over how
/// molecules' speeds are spread, that is Baines, Williams and Asebiomo's (1965), at any speed: slow, it is
/// Epstein's; fast, all the gas in its way is thrown aside.
///
/// **A large one** pushes a layer that clings to it: Stokes's. The lesser is taken, and
/// they meet at a ball some two free paths across.
///
/// **`None`** where the flow behind a large one no longer closes smoothly
/// (Reynolds' number past 1). What it does there is known from measuring it, and the
/// engine has not derived it.
pub fn drag(density: f64, warmth: f64, viscosity: f64, radius: f64, v: f64) -> Option<f64> {
    if !(density > 0.0 && warmth > 0.0 && v > 0.0) {
        return Some(0.0);
    }
    let s = v / (std::f64::consts::SQRT_2 * warmth);
    let shape = if s < 0.02 {
        // The two terms below each go as 1/s^2 or more and cancel: their series.
        16.0 / (3.0 * PI.sqrt()) * (1.0 + 0.2 * s * s) / s
    } else {
        let s2 = s * s;
        (2.0 * s2 + 1.0) / (PI.sqrt() * s2 * s) * (-s2).exp() + (4.0 * s2 * s2 + 4.0 * s2 - 1.0) / (2.0 * s2 * s2) * erf(s)
    };
    let apart = 0.5 * density * v * v * PI * radius * radius * shape;
    let clings = 6.0 * PI * viscosity * radius * v;
    if apart <= clings {
        return Some(apart);
    }
    (2.0 * radius * v * density / viscosity <= 1.0).then_some(clings)
}
