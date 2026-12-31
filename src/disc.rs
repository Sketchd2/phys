//! The gas round a young star, in rings: how thick it lies, how it goes round,
//! what it gives its neighbours, and what it does to a grain or a rock.
//!
//! **What is here is what follows with no choice in it** (`docs/GAS.md`): weight
//! against warmth, turning kept, and gas particles hitting a ball. What is not:
//!
//! * **Why the gas moves inward.** [`spread`] is given each ring's stress and says
//!   what follows; nothing here says what the stress is. With none, no gas moves.
//! * **What a grain smaller than light's wave takes up of it.** The owner, the same day: "Use the stand in light law as
//!   well, same limit for the final planet." [`Ring::opacity`] uses it, and a world that has says so.
//! * **Drag where the flow past a ball breaks up** ([`drag`] says `None`). The owner, 2026-12-31: "Use the 0.44 for the
//!   drag for now, until we replace it, but note that as a limit before we can publish the final planet." So it is used
//!   ([`drag_on_rock`]), and a world that has used it says so for good ([`World::stand_ins`]).
//! * **The disc's own weight** on itself: a tenth of the star's or less.
//! * How grains lie in the layer: here they are mixed through it.
//!
//! **In a world** each ring is a node ([`Piece`]), as a sea or an air is: a child of
//! what holds the star, centred on it and going where it goes.

use crate::induction::{erf, erf_fast};
use crate::engine::World;
use crate::ids::NodeIdx;
use crate::math::Vec3;
use crate::state::{Body, Composition, Matter};
use crate::units::{C, G, H_PLANCK, K_B, SIGMA_SB};
use crate::wire::{Reader, Result, Writer};
use std::f64::consts::{FRAC_1_SQRT_2, PI};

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
    /// kg of gas.
    pub fn mass(&self) -> f64 {
        self.gas * self.place.area()
    }
    /// kg of gas and grains.
    pub fn weight(&self) -> f64 {
        (self.gas + self.grains.iter().map(|g| g.mass).sum::<f64>()) * self.place.area()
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
    /// How much of light as a thing at `kelvin` gives off its grains stand in the way of, going straight up through all of it:
    /// it is let through by `exp(-this)`. And whether that is a law's to say.
    ///
    /// A grain wider than the light's wave takes what falls on its shadow. **A smaller one takes less, here as `2 pi a / wave`,
    /// which stands in** until it is worked out from what the grain is made of. The wave is the one most of the light has
    /// (Wien's). Gas with no grains in it lets all through.
    pub fn opacity(&self, kelvin: f64) -> (f64, bool) {
        let wave = WIEN / kelvin;
        self.grains.iter().filter(|g| g.mass > 0.0).fold((0.0, true), |(all, law), g| {
            let takes = 2.0 * PI * g.size / wave;
            (all + 0.75 * g.mass / (g.density * g.size) * takes.min(1.0), law && takes >= 1.0)
        })
    }
    /// What it gives off when it is at `kelvin`, both faces, W/m^2, less what the sky gives it; and how much of the star's light it takes up
    /// stays in it, the rest going straight out again.
    ///
    /// Two streams of light, up and down, through grains that take up and give off by one rule (Schuster's). An even slab of
    /// thickness `t` gives off `2 sigma T^4 (1 - exp(-2 t))`. Starlight stops at the faces: they send half of it in and
    /// half out, and in balance the slab's mean `sigma T^4` is a quarter of what came in, `(1 + 1/t)` times. That says the share.
    /// A thin one, all of it face, keeps all; a thick one half.
    pub fn sends(&self, kelvin: f64) -> (f64, f64) {
        let t = self.opacity(kelvin).0;
        if !(t > 0.0) {
            return (0.0, 0.0);
        }
        let shines = -(-2.0 * t).exp_m1();
        (2.0 * SIGMA_SB * (kelvin.powi(4) - SKY.powi(4)) * shines, shines * (1.0 + t) / (2.0 * t))
    }
    /// How it resists sliding, Pa s: Chapman and Enskog's hard spheres, as
    /// [`crate::transport::gas_conductivity`].
    pub fn viscosity(&self) -> f64 {
        5.0 / 16.0 * (PI * self.molecule * K_B * self.temperature).sqrt() / (PI * self.width * self.width)
    }
}

/// Wave of the most of the light a thing gives off, times how warm it is, m K: `h c / (4.965 k)`.
const WIEN: f64 = H_PLANCK * C / (4.965_114_231_744_276 * K_B);
/// The sky's own warmth, K.
const SKY: f64 = 2.725;

/// A star, for what it lights.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shine {
    /// W.
    pub light: f64,
    pub radius: f64,
}

impl Shine {
    /// How hot its face is, by what it sends out.
    pub fn kelvin(&self) -> f64 {
        (self.light / (4.0 * PI * self.radius * self.radius * SIGMA_SB)).powf(0.25)
    }
}

/// Of the star's light, what each ring takes up, W, both faces.
///
/// **Followed outward along straight lines**, each losing to every ring it goes through what stands in its way there. So
/// a ring lies in the shadow of those within it, one that swells more than they do rises into the light, and all of them
/// together take no more than there is. Half the light comes from above the middle plane, on the whole from `4 R / 3 pi`
/// up: this is how a flat disc is lit at all. The other half is the same, upside down.
pub fn lit(star: f64, rings: &[Ring], sun: Shine) -> Vec<f64> {
    let mut takes = vec![0.0; rings.len()];
    if rings.is_empty() || !(sun.light > 0.0 && sun.radius > 0.0) {
        return takes;
    }
    let kelvin = sun.kelvin();
    let high = 4.0 / (3.0 * PI) * sun.radius;
    // How thick it lies at its edges, evenly between one ring and the next, or each would be a stair with its face to the star.
    let lies: Vec<(f64, f64)> = rings.iter().map(|r| (r.place.at(), r.thickness(star) / r.place.at())).collect();
    let edge = |k: usize, r: f64| {
        let ((a, x), (b, y)) = (lies[k - 1], lies[k]);
        r * x * (y / x).powf((r / a).ln() / (b / a).ln())
    };
    // Where it begins and ends, how thick it is at each, and what stands along a level line through its middle.
    let slabs: Vec<(f64, f64, f64, f64, f64)> = rings.iter().enumerate().map(|(k, r)| {
        let (a, b) = (r.place.inner, r.place.outer);
        let from = if k > 0 { edge(k, a) } else { a * lies[k].1 };
        let to = if k + 1 < rings.len() { edge(k + 1, b) } else { b * lies[k].1 };
        (a, b, from, to, r.opacity(kelvin).0 / ((2.0 * PI).sqrt() * lies[k].0 * lies[k].1) * (b - a))
    }).collect();
    let (thin, fat) = lies.iter().fold((f64::INFINITY, 0.0f64), |(a, b), s| (a.min(s.1), b.max(s.1)));
    let far = 8.0 * fat + high / slabs[0].0;
    // What a ring takes changes with the angle over a fair part of its thickness, never faster: even steps do.
    let n = (2.0 * far / (0.1 * thin)).ceil().clamp(64.0, 20_000.0) as usize;
    let step = 2.0 * far / n as f64;
    for i in 0..n {
        let rise = -far + (i as f64 + 0.5) * step;
        // A half of the cosine is the share of all ways out that lie at this angle.
        let mut left = sun.light * 0.5 * step / (1.0 + rise * rise).powf(1.5);
        for (k, (a, b, from, to, level)) in slabs.iter().enumerate() {
            // In thicknesses up, where the line comes in and where it leaves; and the layer's bell between, evenly.
            let (u, v) = ((high + rise * a) / from, (high + rise * b) / to);
            let bell = if (v - u).abs() < 1e-3 {
                (-0.125 * (u + v) * (u + v)).exp()
            } else {
                (0.5 * PI).sqrt() * (erf_fast(v * FRAC_1_SQRT_2) - erf_fast(u * FRAC_1_SQRT_2)) / (v - u)
            };
            let stops = level * bell * (1.0 + rise * rise).sqrt();
            let took = -left * (-stops).exp_m1() * (rings[k].place.span / (2.0 * PI));
            takes[k] += took;
            left -= took;
            if !(left > 1e-12 * sun.light * step) {
                break;
            }
        }
    }
    takes
}

/// What goes sideways from ring to ring, and out of the face at each end, through the thick of the disc: W for a difference of one in `T^4`,
/// for each edge from the innermost to the outermost.
///
/// Light goes from grain to grain, and so down the way warmth falls, a third of the way it gets between two for each
/// share of a difference, but never faster than light (Levermore and Pomraning's limit). Most of it goes near the faces,
/// where it gets far; past where two thirds of a grain's worth is left above, it is gone. Of a layer that thin all through, nothing goes.
/// It is a hundredth of what the faces give off, and all the warmth there is in a shadow.
fn sideways(star: f64, rings: &[Ring]) -> Vec<f64> {
    let n = rings.len();
    let lies: Vec<f64> = rings.iter().map(|r| r.thickness(star)).collect();
    (0..=n).map(|e| {
        let (a, b) = (e.saturating_sub(1), e.min(n - 1));
        let (r, s) = (&rings[a], &rings[b]);
        let (hot, cold) = (r.temperature.max(s.temperature).powi(4), r.temperature.min(s.temperature).powi(4));
        let light = (0.5 * (hot + cold)).powf(0.25);
        let (h, t) = (0.5 * (lies[a] + lies[b]), 0.5 * (r.opacity(light).0 + s.opacity(light).0));
        // Half of it is above the middle: up to where 2/3 are left.
        let above = |x: f64| 0.5 * t * (1.0 - erf(x * FRAC_1_SQRT_2));
        if !(above(0.0) > 2.0 / 3.0) {
            return 0.0;
        }
        let (mut lo, mut hi) = (0.0, 8.0);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if above(mid) > 2.0 / 3.0 { lo = mid } else { hi = mid }
        }
        let edge = if e == 0 { r.place.inner } else { r.place.outer };
        let wide = edge * r.place.span;
        if a == b {
            // The face at an end: it shines as any does.
            return SIGMA_SB * wide * 2.0 * lo * h;
        }
        let apart = s.place.at() - r.place.at();
        let steep = 2.0 * (hot - cold) / (hot + cold) / apart;
        let m = 64;
        let gets: f64 = (0..m).map(|i| {
            let x = lo * (i as f64 + 0.5) / m as f64;
            1.0 / (3.0 * t / ((2.0 * PI).sqrt() * h) * (-0.5 * x * x).exp() + steep)
        }).sum::<f64>() * 2.0 * lo * h / m as f64;
        // What light holds is 4 sigma T^4 / c, and it goes at c.
        4.0 * SIGMA_SB * wide * gets / apart
    }).collect()
}

/// What the light did in a [`warm`].
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Warmed {
    /// J, from the star and to the sky.
    pub took: f64,
    pub sent: f64,
}

/// Rings warmed by their star and giving it off again for `dt`, where `holds` is what warms each by a degree, J/K.
///
/// At the warmth it comes to and not the one it had, as all that shines here is (`World::evolve_matter`): a thin ring
/// far out comes to its balance in days, and a step may be years.
///
/// Not counted: the light one ring's face throws on another's, and what lifting the gas costs as it swells.
/// **Nor the time warmth takes to get out from the middle**, where fine grains lie thick: ten thousand years at 1 AU, by `examples/disc_columns.rs`.
///
/// **Whether the shadows are real is not settled.** Each ring here is as high as its warmth holds it, at once. Discs reckoned so fall
/// into humps that shade what is behind them and walk inward (Watanabe and Lin 2008; Wu and Lithwick 2021), and so does this.
/// Where the gas is let move, in slices through the disc, some find that it carries the warmth off and the humps die (Melon Fuksman and
/// Klahr 2022), and some do not. Our own slice ([`crate::solvers::gasgrid`]) with light in it is to say.
pub fn warm(star: f64, rings: &mut [Ring], sun: Shine, holds: &[f64], dt: f64) -> Warmed {
    let n = rings.len();
    if !(dt > 0.0) || n == 0 {
        return Warmed::default();
    }
    let takes = lit(star, rings, sun);
    let had: Vec<f64> = rings.iter().map(|r| r.temperature).collect();
    // Each at its own balance with those beside it as they are, and again until none moves: what goes between them is
    // little beside what each gives off.
    for _ in 0..200 {
        let side = sideways(star, rings);
        let mut moved = 0.0f64;
        for k in 0..n {
            let r = &rings[k];
            if !(holds[k] > 0.0) {
                continue;
            }
            let area = r.place.area();
            let beside = |e: usize, to: Option<usize>| (side[e], to.map_or(SKY, |j| rings[j].temperature).powi(4));
            let (inner, outer) = (beside(k, k.checked_sub(1)), beside(k + 1, (k + 1 < n).then_some(k + 1)));
            // What it takes to be at `t` by the end, less what there was to do it with.
            let over = |t: f64| {
                let (sends, keeps) = r.sends(t);
                let goes = inner.0 * (t.powi(4) - inner.1) + outer.0 * (t.powi(4) - outer.1);
                holds[k] * (t - had[k]) + dt * (sends * area + goes - keeps * takes[k])
            };
            let (mut a, mut b) = (SKY.min(had[k]), r.temperature.max(SKY));
            while over(b) < 0.0 && b < 1e6 {
                (a, b) = (b, 2.0 * b);
            }
            for _ in 0..50 {
                let mid = (a * b).sqrt();
                if over(mid) < 0.0 { a = mid } else { b = mid }
            }
            let t = (a * b).sqrt();
            moved = moved.max((t / r.temperature - 1.0).abs());
            rings[k].temperature = t;
        }
        if moved < 1e-10 {
            break;
        }
    }
    let took = (0..n).filter(|&k| holds[k] > 0.0).map(|k| takes[k] * dt).sum::<f64>();
    Warmed { took, sent: took - (0..n).map(|k| holds[k] * (rings[k].temperature - had[k])).sum::<f64>() }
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
/// crosses an edge comes from the side it leaves. Steps are cut so that no ring gives
/// more than half of what it has.
///
/// **Gas goes the other way across the same edge, as much of it**: a round orbit further in has less
/// turning, and the gas is what takes it. So what a ring weighs and what turning it has
/// stay as they were. Grains lost to the star leave turning over, which lifts gas across the
/// next edge out. Where there is no gas to go the other way, the grains stay.
pub fn carry_grains(star: f64, rings: &mut [Ring], dt: f64) -> Left {
    let n = rings.len();
    let sizes = rings.iter().map(|r| r.grains.len()).max().unwrap_or(0);
    let mut left = Left::default();
    if n == 0 || !(dt > 0.0) {
        return left;
    }
    let j: Vec<f64> = rings.iter().map(|r| turning(star, r.place.at())).collect();
    let within = turning(star, rings[0].place.inner);
    let area: Vec<f64> = rings.iter().map(|r| r.place.area()).collect();
    for s in 0..sizes {
        // Kilograms a second through an edge for each kilogram in the ring.
        let quick: Vec<f64> = rings.iter().map(|r| r.grains.get(s).map_or(0.0, |g| {
            let edge = if g.inward > 0.0 { r.place.inner } else { r.place.outer };
            g.inward * r.place.span * edge / r.place.area()
        })).collect();
        let mut most = quick.iter().fold(0.0f64, |m, q| m.max(q.abs()));
        for k in 0..n {
            let goes = rings[k].grains.get(s).map_or(0.0, |g| g.mass) * area[k] * quick[k].abs();
            for to in [k.checked_sub(1), Some(k + 1)].into_iter().flatten().filter(|&t| t < n && rings[t].gas > 0.0) {
                most = most.max(goes / (rings[to].gas * area[to]));
            }
        }
        let parts = (2.0 * most * dt).ceil().max(1.0);
        for _ in 0..parts as u64 {
            let went: Vec<f64> = rings.iter().zip(&quick).zip(&area).map(|((r, q), a)| r.grains.get(s).map_or(0.0, |g| g.mass * a * q * dt / parts)).collect();
            for (k, &m) in went.iter().enumerate() {
                let much = m.abs();
                if m > 0.0 && k == 0 {
                    // To the star, with what a round orbit at its edge has.
                    let over = much * (j[0] - within);
                    let lift = if n > 1 { over / (j[1] - j[0]) } else { 0.0 };
                    if lift * 2.0 > rings[0].gas * area[0] {
                        continue;
                    }
                    if n > 1 {
                        rings[0].gas -= lift / area[0];
                        rings[1].gas += lift / area[1];
                    }
                    rings[0].grains[s].mass -= much / area[0];
                    left.mass += much;
                    left.turning += much * if n > 1 { within } else { j[0] };
                    continue;
                }
                let to = if m > 0.0 { k - 1 } else { k + 1 };
                // The outermost edge lets nothing out.
                if m == 0.0 || to >= n || rings[to].grains.len() <= s || !(rings[to].gas * area[to] > much) {
                    continue;
                }
                rings[to].grains[s].mass += much / area[to];
                rings[k].grains[s].mass -= much / area[k];
                rings[to].gas -= much / area[to];
                rings[k].gas += much / area[k];
            }
        }
    }
    left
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

/// A number that stands where a law should, by the owner's leave, until there is one. **None may be in the
/// planet that is published** (`docs/VIDEOS.md`): the world is made again without.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StandIn {
    /// [`drag_on_rock`]'s 0.44.
    RockDrag,
    /// [`Ring::opacity`]'s `2 pi a / wave`.
    SmallGrains,
}

impl StandIn {
    const ALL: [StandIn; 2] = [StandIn::RockDrag, StandIn::SmallGrains];
    fn bit(self) -> u32 {
        1 << self as u32
    }
    pub fn says(self) -> &'static str {
        match self {
            StandIn::RockDrag => "the gas's drag on large rocks went by 0.44, a measured number, and not by the flow behind them",
            StandIn::SmallGrains => "what grains smaller than light's wave take up of it went by their size over the wave, and not by what they are made of",
        }
    }
}

/// The force of gas on a rock of any size, N, and whether it was [`drag`]'s to say. Where the flow behind it breaks up,
/// `0.44` of what the gas in its way carries, measured on balls between Reynolds' numbers of a thousand and two hundred thousand and well under
/// the speed of sound; or as if it clung, if that is more. Between, from 1 to a thousand, balls are held some
/// times harder than this, and past sound's speed about twice.
pub fn drag_on_rock(density: f64, warmth: f64, viscosity: f64, radius: f64, v: f64) -> (f64, bool) {
    match drag(density, warmth, viscosity, radius, v) {
        Some(f) => (f, true),
        None => ((0.5 * 0.44 * density * v * v * PI * radius * radius).max(6.0 * PI * viscosity * radius * v), false),
    }
}

/// Turning given to ring `k`, kg m^2/s: a ring holds what a round orbit has, so gas goes over the next edge out (or in, for
/// turning taken) until that is so again. What it cannot take, for want of gas, is returned.
pub fn lift(star: f64, rings: &mut [Ring], k: usize, given: f64) -> f64 {
    let n = rings.len();
    if n < 2 || k >= n {
        return given;
    }
    let e = k.min(n - 2);
    let mass = given / (turning(star, rings[e + 1].place.at()) - turning(star, rings[e].place.at()));
    let (from, to) = if mass > 0.0 { (e, e + 1) } else { (e + 1, e) };
    if !(mass.abs() <= 0.5 * rings[from].mass()) {
        return given;
    }
    rings[from].gas -= mass.abs() / rings[from].place.area();
    rings[to].gas += mass.abs() / rings[to].place.area();
    0.0
}

/// The gas round a star as what goes through it meets it, root-aligned and from the star.
pub(crate) struct Wind {
    star: f64,
    up: Vec3,
    pub pieces: Vec<NodeIdx>,
    rings: Vec<Ring>,
    /// Turning given to each, about `up`; what else the rocks lost of it; and their motion that went to heat.
    pub given: Vec<f64>,
    pub aside: Vec3,
    pub lost: f64,
    pub stood_in: bool,
}

/// How much of what lies evenly from `inner` to `outer` lies within `r`.
pub fn share_within(inner: f64, outer: f64, r: f64) -> f64 {
    ((r * r - inner * inner) / (outer * outer - inner * inner)).clamp(0.0, 1.0)
}

impl Wind {
    /// What `h` seconds in it do to the speed of a ball at `pos` going at `vel`, both from the star.
    pub fn blow(&mut self, pos: Vec3, vel: Vec3, mass: f64, radius: f64, h: f64) -> Vec3 {
        let z = pos.dot(self.up);
        let out = pos - self.up.scale(z);
        let r = out.norm();
        let Some(k) = self.rings.iter().position(|g| r >= g.place.inner && r < g.place.outer) else { return Vec3::ZERO };
        let g = &self.rings[k];
        let out = out.scale(1.0 / r);
        // It turns at one rate all the way up, but for parts in a thousand.
        // Its nearer rings pull it as they pull the ball.
        let holds = self.star + self.rings.iter().map(|g| (g.gas + g.grains.iter().map(|d| d.mass).sum::<f64>()) * g.place.area() * share_within(g.place.inner, g.place.outer, r)).sum::<f64>();
        let gas = self.up.cross(out).scale(turns(holds, r) * r + g.around) - out.scale(g.inward);
        let past = vel - gas;
        let v = past.norm();
        if !(v > 0.0) || !(mass > 0.0) {
            return Vec3::ZERO;
        }
        let (f, law) = drag_on_rock(g.density(self.star, z), g.warmth(), g.viscosity(), radius, v);
        if !(f > 0.0) {
            return Vec3::ZERO;
        }
        self.stood_in |= !law;
        // As a pull that is as the speed over the step: never past the gas's own.
        let dv = past.scale((-f * h / (mass * v)).exp_m1());
        let turn = pos.cross(dv.scale(mass));
        let about = turn.dot(self.up);
        self.given[k] -= about;
        self.aside -= turn - self.up.scale(about);
        self.lost -= mass * (vel.dot(dv) + 0.5 * dv.norm2());
        dv
    }
}

/// What makes a node a piece of a disc.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    pub ring: Ring,
    /// Out of the disc, the way it turns about; and where angles are counted from.
    /// In the node's own axes, which do not turn.
    pub up: Vec3,
    pub start: Vec3,
    /// What the star weighed when the ring was last where it is, kg.
    pub star: f64,
}

impl Piece {
    pub fn put(&self, w: &mut Writer) {
        let r = &self.ring;
        w.vec3(self.up);
        w.vec3(self.start);
        w.f64(self.star);
        for x in [r.place.inner, r.place.outer, r.place.from, r.place.span, r.gas, r.temperature, r.molecule, r.width, r.inward, r.around] {
            w.f64(x);
        }
        w.seq(r.grains.len());
        for g in &r.grains {
            for x in [g.size, g.density, g.mass, g.inward, g.around] {
                w.f64(x);
            }
        }
    }

    pub fn get(r: &mut Reader) -> Result<Piece> {
        let (up, start, star) = (r.vec3()?, r.vec3()?, r.f64()?);
        let place = Sector { inner: r.f64()?, outer: r.f64()?, from: r.f64()?, span: r.f64()? };
        let (gas, temperature, molecule, width, inward, around) = (r.f64()?, r.f64()?, r.f64()?, r.f64()?, r.f64()?, r.f64()?);
        let n = r.seq("grains", 40)?;
        let grains = (0..n).map(|_| Ok(Grains { size: r.f64()?, density: r.f64()?, mass: r.f64()?, inward: r.f64()?, around: r.f64()? })).collect::<Result<_>>()?;
        Ok(Piece { ring: Ring { place, gas, temperature, molecule, width, inward, around, grains }, up, start, star })
    }

    /// A star that has grown pulls harder, and what goes round it keeps its turning by
    /// coming nearer: as one over what it weighs.
    fn draw_in(&mut self, star: f64) {
        let by = self.star / star;
        self.star = star;
        if by == 1.0 || !(by > 0.0) || !by.is_finite() {
            return;
        }
        let r = &mut self.ring;
        r.place.inner *= by;
        r.place.outer *= by;
        r.gas /= by * by;
        r.grains.iter_mut().for_each(|g| g.mass /= by * by);
    }

    /// The node's matter follows from the ring: its weight, its turning, and the
    /// energy of its going round, half of what the star's pull holds it by.
    fn tell(&self, star: f64, m: &mut Matter) {
        let (mass, r) = (self.ring.weight(), self.ring.place.at());
        let by = if m.mass > 0.0 { mass / m.mass } else { 1.0 };
        m.mass = mass;
        m.baryon_number *= by;
        m.lepton_number *= by;
        m.internal_energy *= by;
        m.radius = self.ring.place.outer;
        m.spin = self.up.scale(mass * turning(star, r));
        m.external_potential = -0.5 * G * star * mass / r;
    }
}

impl World {
    /// State a disc round the heaviest thing `parent` holds: a node for each ring. New matter, as
    /// [`crate::tree::Tree::place`]'s is. Empty where nothing there outweighs the rest.
    pub fn lay_disc(&mut self, parent: NodeIdx, rings: Vec<Ring>, up: Vec3, of: Composition) -> Vec<NodeIdx> {
        self.tree.refine(parent);
        let Some(star) = self.star_in(parent) else { return Vec::new() };
        // A star put in the middle of a disc is not what a draw would give again.
        self.tree.pin(parent);
        let up = up.unit();
        let start = if up.x.abs() < 0.9 { crate::math::v3(1.0, 0.0, 0.0) } else { crate::math::v3(0.0, 1.0, 0.0) };
        let start = (start - up.scale(start.dot(up))).unit();
        let spec = self.tree.nodes[parent.get()].spec;
        rings.into_iter().map(|ring| {
            let piece = Piece { ring, up, start, star: star.mass };
            let mut m = Matter::neutral(piece.ring.weight(), piece.ring.place.outer, piece.ring.temperature, of);
            let heat = m.internal_energy;
            piece.tell(star.mass, &mut m);
            let c = self.tree.place(parent, Body { pos: star.pos, vel: star.vel, mass: m.mass, radius: m.radius, temperature: m.temperature, composition: of, internal_energy: heat, ..Default::default() }, spec);
            if !c.is_none() {
                let n = &mut self.tree.nodes[c.get()];
                (n.matter.spin, n.matter.external_potential, n.matter.internal_energy, n.matter.luminosity) = (m.spin, m.external_potential, heat, 0.0);
                // It is not a ball that turns as one.
                n.motion.spin_rate = Vec3::ZERO;
                n.disc = Some(Box::new(piece));
            }
            c
        }).collect()
    }

    /// What outweighs all else in a node but its gas, where that is at the node's children's instant.
    fn star_in(&self, parent: NodeIdx) -> Option<Star> {
        let n = &self.tree.nodes[parent.get()];
        let child = |k: usize| Some(n.child_of(k)).filter(|c| !c.is_none() && self.tree.nodes[c.get()].alive);
        let b: Vec<Body> = n.bodies.iter().enumerate().map(|(k, b)| Body {
            mass: child(k).map_or(b.mass, |c| { let c = &self.tree.nodes[c.get()]; if c.disc.is_some() { 0.0 } else { c.matter.mass } }),
            ..*b
        }).collect();
        let slot = if b.len() == 1 { 0 } else { crate::solvers::orbits::heavy(&b)? };
        let node = child(slot).unwrap_or(NodeIdx::NONE);
        let (pos, vel) = if node.is_none() {
            // In axes that turn, a thing that goes straight does not.
            crate::tree::carry_in(b[slot].pos, b[slot].vel, self.tree.own_turning(parent), n.carried.max(n.time) - n.time, false)
        } else {
            let c = &self.tree.nodes[node.get()];
            (c.motion.offset, c.motion.velocity)
        };
        let radius = if node.is_none() { b[slot].radius } else { self.tree.nodes[node.get()].matter.radius };
        (b[slot].mass > 0.0).then_some(Star { slot, node, mass: b[slot].mass, radius, pos, vel })
    }

    /// The stand-ins this world has ever used. A world with any is not one to publish as finished.
    pub fn stand_ins(&self) -> Vec<StandIn> {
        StandIn::ALL.into_iter().filter(|s| self.stood_in & s.bit() != 0).collect()
    }

    fn pieces_in(&self, parent: NodeIdx) -> Vec<NodeIdx> {
        let inner = |c: &NodeIdx| self.tree.nodes[c.get()].disc.as_ref().map(|d| d.ring.place.inner);
        let mut pieces: Vec<NodeIdx> = self.tree.nodes[parent.get()].children.iter().copied().filter(|c| !c.is_none() && self.tree.nodes[c.get()].alive && inner(c).is_some()).collect();
        pieces.sort_by(|a, b| inner(a).unwrap_or(0.0).total_cmp(&inner(b).unwrap_or(0.0)));
        pieces
    }

    /// The gas in `parent`, for what goes through it.
    pub(crate) fn wind_in(&self, parent: NodeIdx) -> Option<Wind> {
        let pieces = self.pieces_in(parent);
        let first = self.tree.nodes[pieces.first()?.get()].disc.as_ref()?;
        let star = self.star_in(parent)?.mass;
        let up = self.tree.facing(pieces[0]).rotate(first.up);
        let rings: Vec<Ring> = pieces.iter().filter_map(|c| self.tree.nodes[c.get()].disc.as_ref()).map(|d| d.ring.clone()).collect();
        Some(Wind { star, up, given: vec![0.0; rings.len()], rings, pieces, aside: Vec3::ZERO, lost: 0.0, stood_in: false })
    }

    /// What went through the gas has given it: turning, which moves it, and heat.
    pub(crate) fn blown(&mut self, parent: NodeIdx, mut wind: Wind) {
        if wind.stood_in {
            self.stood_in |= StandIn::RockDrag.bit();
        }
        if wind.given.iter().all(|g| *g == 0.0) && wind.aside == Vec3::ZERO {
            return;
        }
        let Some(star) = self.star_in(parent) else { return };
        let mut over = wind.aside;
        for k in 0..wind.rings.len() {
            over += wind.up.scale(lift(wind.star, &mut wind.rings, k, wind.given[k]));
        }
        let was = self.held_by(&wind.pieces);
        self.write_rings(&wind.pieces, wind.rings, wind.star);
        // The heat goes to each by how much turning it was given.
        let heat = wind.lost + was - self.held_by(&wind.pieces);
        let all: f64 = wind.given.iter().map(|g| g.abs()).sum();
        for (c, g) in wind.pieces.iter().zip(&wind.given) {
            if all > 0.0 {
                let n = &mut self.tree.nodes[c.get()];
                n.matter.add_heat(heat * g.abs() / all);
                if let Some(d) = n.disc.as_mut() {
                    d.ring.temperature = n.matter.temperature;
                }
            }
        }
        // A disc does not tip: what would tip it is the star's.
        self.turn_star(parent, &star, over);
    }

    fn turn_star(&mut self, parent: NodeIdx, star: &Star, spin: Vec3) {
        if spin == Vec3::ZERO {
            return;
        }
        if star.node.is_none() {
            let own = self.tree.facing(parent).conjugate().rotate(spin);
            self.tree.nodes[parent.get()].bodies[star.slot].spin += own;
            return;
        }
        let own = self.tree.facing(star.node).conjugate().rotate(spin);
        let n = &mut self.tree.nodes[star.node.get()];
        n.matter.spin += spin;
        let all: f64 = n.bodies.iter().map(|b| b.mass).sum();
        n.bodies.iter_mut().for_each(|b| b.spin += own.scale(b.mass / all));
    }

    /// The energy of the rings' going round.
    fn held_by(&self, pieces: &[NodeIdx]) -> f64 {
        pieces.iter().map(|c| self.tree.nodes[c.get()].matter.external_potential).sum()
    }

    fn write_rings(&mut self, pieces: &[NodeIdx], rings: Vec<Ring>, star: f64) {
        for (c, ring) in pieces.iter().zip(rings) {
            let n = &mut self.tree.nodes[c.get()];
            let Some(mut d) = n.disc.take() else { continue };
            d.ring = ring;
            d.tell(star, &mut n.matter);
            n.disc = Some(d);
        }
    }

    /// Every disc, `dt` on: each stays with its star, which warms it, and its grains drift.
    ///
    /// Nothing here stirs gas yet: see the head of `disc.rs`.
    pub(crate) fn flow_discs(&mut self, dt: f64) {
        for i in 0..self.tree.nodes.len() {
            if !self.tree.nodes[i].alive {
                continue;
            }
            let pieces = self.pieces_in(NodeIdx(i as u32));
            if !pieces.is_empty() {
                self.flow_disc(NodeIdx(i as u32), &pieces, dt);
            }
        }
    }

    fn flow_disc(&mut self, parent: NodeIdx, pieces: &[NodeIdx], dt: f64) {
        // Back from a save, or folded away while nobody looked.
        self.tree.refine(parent);
        let Some(star) = self.star_in(parent) else { return };
        for c in pieces {
            let n = &mut self.tree.nodes[c.get()];
            (n.motion.offset, n.motion.velocity) = (star.pos, star.vel);
            if let Some(d) = n.disc.as_mut() {
                d.draw_in(star.mass);
            }
        }
        let mut rings: Vec<Ring> = pieces.iter().filter_map(|c| self.tree.nodes[c.get()].disc.as_ref()).map(|d| d.ring.clone()).collect();
        // Its light is what its surface sends out: what is a star's own node says so, and a piece of one has a warmth.
        let light = if star.node.is_none() {
            crate::state::stefan_boltzmann(star.radius, self.tree.nodes[parent.get()].bodies[star.slot].temperature)
        } else {
            self.tree.nodes[star.node.get()].matter.luminosity
        };
        let sun = Shine { light, radius: star.radius };
        let holds: Vec<f64> = pieces.iter().map(|c| self.tree.nodes[c.get()].matter.heat_capacity()).collect();
        let had: Vec<f64> = rings.iter().map(|r| r.temperature).collect();
        self.stats.radiated += warm(star.mass, &mut rings, sun, &holds, dt).sent;
        for ((c, r), (holds, had)) in pieces.iter().zip(&mut rings).zip(holds.iter().zip(&had)) {
            let m = &mut self.tree.nodes[c.get()].matter;
            m.add_heat(holds * (r.temperature - had));
            // One warmth, in both places.
            r.temperature = m.temperature;
        }
        if rings.iter().any(|r| !r.opacity(r.temperature).1) || light > 0.0 && rings.iter().any(|r| !r.opacity(sun.kelvin()).1) {
            self.stood_in |= StandIn::SmallGrains.bit();
        }
        let slow = headwind(star.mass, &rings);
        for (r, w) in rings.iter_mut().zip(&slow) {
            r.inward = 0.0;
            drift(star.mass, r, *w);
        }
        let left = carry_grains(star.mass, &mut rings, dt);
        let (was, warm) = (self.held_by(pieces), self.tree.nodes[pieces[0].get()].matter.internal_energy);
        self.write_rings(pieces, rings, star.mass);
        if left.mass > 0.0 {
            // What it had going round, and what it was warmed by, and what it gains by
            // falling: that last is what the star is then bound by.
            let first = &self.tree.nodes[pieces[0].get()];
            let (of, up) = (first.matter.composition, first.disc.as_ref().map_or(Vec3::ZERO, |d| d.up));
            let falls = G * star.mass * left.mass / star.radius.max(1.0);
            let heat = was - self.held_by(pieces) + warm - first.matter.internal_energy + falls;
            self.fall_in(parent, &star, left.mass, up.scale(left.turning), heat, falls, of);
        }
    }

    /// Matter come to a star, spread over all of it.
    fn fall_in(&mut self, parent: NodeIdx, star: &Star, mass: f64, spin: Vec3, heat: f64, bound: f64, of: Composition) {
        let into = |b: &mut Body, share: f64, spin: Vec3, heat: f64| {
            b.composition = Composition::blend(b.composition, b.mass, of, mass * share);
            b.mass += mass * share;
            b.spin += spin.scale(share);
            b.add_heat(heat * share);
        };
        if star.node.is_none() {
            let own = self.tree.facing(parent).conjugate().rotate(spin);
            into(&mut self.tree.nodes[parent.get()].bodies[star.slot], 1.0, own, heat - bound);
            return;
        }
        let own = self.tree.facing(star.node).conjugate().rotate(spin);
        let n = &mut self.tree.nodes[star.node.get()];
        let m = &mut n.matter;
        m.composition = Composition::blend(m.composition, m.mass, of, mass);
        m.mass += mass;
        m.baryon_number += mass * of.nucleons_per_kg();
        m.lepton_number += mass * of.nucleons_per_kg() * of.electrons_per_nucleon();
        m.spin += spin;
        m.gravitational_binding -= bound;
        m.add_heat(heat);
        // What it is drawn as, each by its share of the whole.
        let all: f64 = n.bodies.iter().map(|b| b.mass).sum();
        for b in n.bodies.iter_mut() {
            let share = b.mass / all;
            into(b, share, own, heat);
        }
    }

    /// What a client draws a piece of a disc by.
    pub(crate) fn disc_view(&self, idx: NodeIdx, d: &Piece) -> crate::view::DiscView {
        let star = self.star_in(self.tree.nodes[idx.get()].parent).map_or(0.0, |s| s.mass);
        let r = &d.ring;
        let thickness = if star > 0.0 { r.thickness(star) } else { 0.0 };
        crate::view::DiscView {
            middle: Vec3::ZERO,
            up: d.up,
            start: d.start,
            inner: r.place.inner,
            outer: r.place.outer,
            from: r.place.from,
            span: r.place.span,
            gas: r.gas,
            thickness,
            // Mixed through the gas, until how they settle is worked out.
            grains: r.grains.iter().map(|g| crate::view::GrainsView { size: g.size, mass: g.mass, settled: thickness, of: Vec::new() }).collect(),
        }
    }
}

/// What a disc goes round.
struct Star {
    slot: usize,
    node: NodeIdx,
    mass: f64,
    radius: f64,
    pos: Vec3,
    vel: Vec3,
}
