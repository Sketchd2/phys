//! The gas of a disc against what is known in closed form.

use phys::disc::{lit, warm, Shine, carry_grains, drag, drift, headwind, settle, spread, stopping, turns, Grains, Ring, Sector};
use phys::units::{G, K_B};
use std::f64::consts::PI;

const SUN: f64 = 1.989e30;
const AU: f64 = 1.496e11;
const YEAR: f64 = 3.15576e7;
const H2: f64 = 2.34 * 1.6605e-27;

fn ring(inner: f64, outer: f64, gas: f64, temperature: f64) -> Ring {
    Ring { place: Sector::ring(inner, outer), gas, temperature, molecule: H2, width: 2.7e-10, inward: 0.0, around: 0.0, grains: Vec::new(), layers: phys::disc::EVEN }
}

/// Gas as 1/r, 17,000 kg/m^2 and 138 K at the Earth's distance.
fn disc(n: usize, inner: f64, outer: f64) -> Vec<Ring> {
    let q = (outer / inner).powf(1.0 / n as f64);
    (0..n).map(|k| {
        let (a, b) = (inner * AU * q.powi(k as i32), inner * AU * q.powi(k as i32 + 1));
        let r = Sector::ring(a, b).at() / AU;
        ring(a, b, 17_000.0 / r, 138.0 * r.powf(-3.0 / 7.0))
    }).collect()
}

fn books(rings: &[Ring]) -> (f64, f64) {
    rings.iter().fold((0.0, 0.0), |(m, l), r| (m + r.mass(), l + r.mass() * (G * SUN * r.place.at()).sqrt()))
}

/// A layer whose weight is held up by its pressure, summed from the middle up.
#[test]
fn a_layer_lies_as_thick_as_its_warmth_holds() {
    let r = ring(0.99 * AU, 1.01 * AU, 17_000.0, 138.0);
    let (h, w, c2) = (r.thickness(SUN), turns(SUN, r.place.at()), K_B * 138.0 / H2);
    let dz = h / 2000.0;
    let (mut rho, mut all) = (r.density(SUN, 0.0), 0.0);
    for k in 0..20_000 {
        let z = (k as f64 + 0.5) * dz;
        let next = rho * (1.0 - 0.5 * w * w * z * dz / c2) / (1.0 + 0.5 * w * w * z * dz / c2);
        all += (rho + next) * dz;
        rho = next;
    }
    println!("h/r {:.4}, held up {:.6} of what is there", h / AU, all / r.gas);
    assert!((all / r.gas - 1.0).abs() < 1e-5);
}

/// One thin ring with a fixed viscosity spreads as Lynden-Bell and Pringle (1974)
/// solved it: most of it inward, and a little far out with the turning.
#[test]
fn a_ring_spreads_as_it_should() {
    let nu = 1e10;
    let at = |x: f64, t: f64| {
        // exp(-(1+x^2)/t) I_1/4(2x/t), the integral with the exponentials together.
        let z = 2.0 * x / t;
        let n = 20_000;
        let mut s = 0.0;
        for k in 0..n { let a = PI * (k as f64 + 0.5) / n as f64; s += (z * (a.cos() - 1.0)).exp() * (0.25 * a).cos() * PI / n as f64; }
        let mut tail = 0.0;
        for k in 0..n { let u = 20.0 * (k as f64 + 0.5) / n as f64; tail += (-z * (u.cosh() + 1.0) - 0.25 * u).exp() * 20.0 / n as f64; }
        let i = (s - (0.25 * PI).sin() * tail) / PI;
        i * (-(1.0 - x) * (1.0 - x) / t).exp() / (t * x.powf(0.25))
    };
    let go = |n: usize, steps: usize| {
        let mut b: Vec<Ring> = (0..n).map(|k| {
            let (a, c) = (AU * (0.02 + 3.0 * k as f64 / n as f64), AU * (0.02 + 3.0 * (k + 1) as f64 / n as f64));
            let x = Sector::ring(a, c).at() / AU;
            ring(a, c, 1000.0 * at(x, 0.016), 100.0)
        }).collect();
        let (from, to) = (0.016, 0.128);
        let time = |t: f64| t * AU * AU / (12.0 * nu);
        let (m0, l0) = books(&b);
        let (mut m, mut l) = (0.0, 0.0);
        let on: Vec<f64> = b.iter().map(|r| 1.5 * nu * turns(SUN, r.place.at())).collect();
        for _ in 0..steps {
            let left = spread(SUN, &mut b, time(to - from) / steps as f64, |k| on[k]);
            m += left.mass;
            l += left.turning;
        }
        let (m1, l1) = books(&b);
        let most = 1000.0 * (1..30).map(|k| at(0.1 * k as f64, to)).fold(0.0, f64::max);
        // The closed form goes on to no distance at all, and these end at 0.02: what is
        // next to that edge differs by where the edge is.
        let bad = |low: f64| b.iter().filter(|r| r.place.at() > low * AU).map(|r| (r.gas - 1000.0 * at(r.place.at() / AU, to)).abs()).fold(0.0, f64::max) / most;
        let off = bad(0.3);
        println!("{n} rings, {steps} steps: off by {:.1e} from 0.02, {:.1e} from 0.1, {off:.1e} from 0.3", bad(0.0), bad(0.1));
        (off, (m1 + m) / m0 - 1.0, (l1 + l) / l0 - 1.0, m / m0)
    };
    let (coarse, fine) = (go(75, 100), go(300, 1600));
    println!("off by {:.1e}, finer {:.1e} of the highest; mass {:.1e}, turning {:.1e}, {:.1e} into the star", coarse.0, fine.0, fine.1, fine.2, fine.3);
    assert!(fine.0 < 5e-3 && fine.0 < 0.2 * coarse.0);
    for x in [coarse, fine] { assert!(x.1.abs() < 1e-12 && x.2.abs() < 1e-12, "{x:?}"); }
    // However long the step, the books hold and nothing goes below nought.
    let long = go(75, 1);
    println!("one step: mass {:.1e}, turning {:.1e}, star {:.2e}", long.1, long.2, long.3);
    assert!(long.1.abs() < 1e-12 && long.2.abs() < 1e-12);
}

/// With no stress nothing moves.
#[test]
fn unstirred_gas_stays() {
    let mut b = disc(45, 0.3, 30.0);
    let was = b.clone();
    let left = spread(SUN, &mut b, 1e6 * YEAR, |_| 0.0);
    assert_eq!((left.mass, b), (0.0, was));
}

/// Gas goes a little slower than a round orbit, and by as much as its thinning asks.
#[test]
fn the_headwind_is_what_the_pressure_leaves() {
    let b = disc(45, 0.3, 30.0);
    let w = headwind(SUN, &b);
    for (k, r) in b.iter().enumerate().skip(1).take(43) {
        // Pressure as r^-(1 + 3/2 + (3/7)/2).
        let should = 0.5 * (2.5 + 1.5 / 7.0) * r.warmth().powi(2) / (turns(SUN, r.place.at()) * r.place.at());
        assert!((w[k] / should - 1.0).abs() < 1e-9, "{} {should}", w[k]);
    }
    println!("{:.1} m/s at {:.2} AU", w[12], b[12].place.at() / AU);
}

/// One size is the published answer; many keep what they give each other.
#[test]
fn grains_drift_in_and_the_gas_out() {
    let mut r = disc(45, 0.3, 30.0)[12].clone();
    let g = |size: f64, mass: f64| Grains { size, density: 1600.0, mass, inward: 0.0, around: 0.0, settled: 1.0 };
    r.grains = vec![g(0.05, 0.3 * r.gas)];
    let s = stopping(SUN, &r, &r.grains[0]).unwrap() * turns(SUN, r.place.at());
    drift(SUN, &mut r, 40.0);
    let should = 2.0 * 40.0 * s / (s * s + 1.3 * 1.3);
    println!("stops in {s:.3} of a radian; in at {:.4} m/s for {should:.4}", r.grains[0].inward);
    assert!((r.grains[0].inward / should - 1.0).abs() < 1e-12);

    r.inward = 0.0;
    r.grains = [1e-6, 1e-4, 1e-3, 1e-2, 0.1].map(|s| g(s, 0.002 * r.gas)).to_vec();
    drift(SUN, &mut r, 40.0);
    let push = r.gas * r.inward + r.grains.iter().map(|g| g.mass * g.inward).sum::<f64>();
    println!("gas {:.2e} in, grains {:?}", r.inward, r.grains.iter().map(|g| (g.inward * 1e4).round() * 1e-4).collect::<Vec<_>>());
    assert!(r.inward < 0.0 && push.abs() < 1e-12 * r.gas * 40.0);
    // With no headwind they go with the gas: fine ones wholly.
    r.inward = 1.0;
    drift(SUN, &mut r, 0.0);
    assert!((r.grains[0].inward - 1.0).abs() < 1e-6);
}

/// Carried over many rings nothing is lost, what falls in fell from somewhere, and the
/// gas has the turning.
#[test]
fn grains_are_carried_and_counted() {
    let mut b = disc(45, 0.3, 30.0);
    for r in &mut b { r.grains = vec![Grains { size: 1e-3, density: 1600.0, mass: 0.01 * r.gas, inward: 0.0, around: 0.0, settled: 1.0 }]; }
    let all = |b: &[Ring]| b.iter().fold((0.0, 0.0), |(m, l), r| (m + r.weight(), l + r.weight() * (G * SUN * r.place.at()).sqrt()));
    let dust = |b: &[Ring]| b.iter().map(|r| r.grains[0].mass * r.place.area()).sum::<f64>();
    let (was, had, (mut m, mut l)) = (all(&b), dust(&b), (0.0, 0.0));
    for _ in 0..200 {
        let w = headwind(SUN, &b);
        for (r, w) in b.iter_mut().zip(&w) { r.inward = 0.0; drift(SUN, r, *w); }
        let left = carry_grains(SUN, &mut b, 1000.0 * YEAR);
        m += left.mass;
        l += left.turning;
    }
    let now = all(&b);
    println!("millimetre grains, 200,000 years: {:.3} of them in the star, {:.1e} of the mass and {:.1e} of the turning unaccounted for", m / had, (now.0 + m) / was.0 - 1.0, (now.1 + l) / was.1 - 1.0);
    assert!(((now.0 + m) / was.0 - 1.0).abs() < 1e-12 && ((now.1 + l) / was.1 - 1.0).abs() < 1e-12);
    assert!(((dust(&b) + m) / had - 1.0).abs() < 1e-12 && m > 0.0 && b.iter().all(|r| r.grains[0].mass >= 0.0 && r.gas > 0.0));
}

/// Drag at its ends, and across the seam in its own arithmetic.
#[test]
fn drag_is_epsteins_newtons_and_stokess() {
    let (rho, c, eta) = (1e-6, 700.0, 7e-6);
    let mean = (8.0 / PI).sqrt() * c;
    let slow = drag(rho, c, eta, 1e-4, 1.0).unwrap();
    assert!((slow / (4.0 / 3.0 * PI * 1e-8 * rho * mean) - 1.0).abs() < 1e-6);
    let fast = drag(rho, c, eta, 1e-4, 3e5).unwrap();
    assert!((fast / (PI * 1e-8 * rho * 9e10) - 1.0).abs() < 1e-4);
    let v = 0.02 * 2f64.sqrt() * c;
    let (a, b) = (drag(rho, c, eta, 1e-4, v * (1.0 - 1e-9)).unwrap(), drag(rho, c, eta, 1e-4, v * (1.0 + 1e-9)).unwrap());
    assert!((a / b - 1.0).abs() < 1e-7, "{a} {b}");
    // Each molecule by itself: summed over their speeds, a tenth of a million of them.
    let s = 1.0f64;
    let v = s * 2f64.sqrt() * c;
    let (n, top) = (400, 6.0);
    let (mut f, d) = (0.0, 2.0 * top / n as f64);
    for i in 0..n { for k in 0..n / 2 {
        // Speed along, and across; the ball's own added; off a ball it carries away what it brought.
        let (x, y) = (-top + (i as f64 + 0.5) * d, (k as f64 + 0.5) * d);
        let (u, g) = (x + s, ((x + s).powi(2) + y * y).sqrt());
        f += (-x * x - y * y).exp() * 2.0 * y * g * u * d * d / PI.sqrt();
    } }
    let summed = f * rho * 2.0 * c * c * PI * 1e-8;
    println!("at {v:.0} m/s: {:.6} of the sum over molecules", drag(rho, c, eta, 1e-4, v).unwrap() / summed);
    assert!((drag(rho, c, eta, 1e-4, v).unwrap() / summed - 1.0).abs() < 2e-3);
    let big = drag(rho, c, eta, 2.0, 0.5).unwrap();
    assert!((big / (6.0 * PI * eta * 2.0 * 0.5) - 1.0).abs() < 1e-12);
    assert!(drag(1e-6, c, eta, 1e4, 40.0).is_none(), "a rock's wake is not known");
}

/// The Sun as it is, on rings with a hundredth of their gas in grains of a micrometre.
const LIGHT: f64 = 3.828e26;
const WIDE: f64 = 6.957e8;

fn dusty(n: usize, inner: f64, outer: f64, size: f64, share: f64) -> Vec<Ring> {
    let mut rings = disc(n, inner, outer);
    for r in &mut rings {
        r.grains = vec![Grains { size, density: 2600.0, mass: share * r.gas, inward: 0.0, around: 0.0, settled: 1.0 }];
    }
    rings
}

/// J to warm each a degree, as the engine counts it.
fn holds(rings: &[Ring]) -> Vec<f64> {
    rings.iter().map(|r| 1.5 * K_B * r.mass() / r.molecule).collect()
}

/// A flat disc is lit only for the star's being wide: `2/(3 pi) (R/r)^3` of what leaves its face, on each side.
#[test]
fn a_flat_disc_is_lit_by_a_wide_star() {
    let mut rings = dusty(60, 0.1, 3.0, 1e-3, 1.0);
    rings.iter_mut().for_each(|r| r.temperature = 1e-5 * AU / r.place.at());
    let takes = lit(SUN, &rings, Shine { light: LIGHT, radius: WIDE });
    let face = LIGHT / (4.0 * PI * WIDE * WIDE);
    for k in [15, 25, 35] {
        let p = &rings[k].place;
        // Over the ring: the integral of 2 faces times 2 pi r dr.
        let due = 2.0 * 2.0 / (3.0 * PI) * face * WIDE.powi(3) * 2.0 * PI * (1.0 / p.inner - 1.0 / p.outer);
        println!("{:.2} AU: {:.4} of what it should", p.at() / AU, takes[k] / due);
        assert!((takes[k] / due - 1.0).abs() < 0.03);
    }
}

/// Left long enough a disc gives off all it takes, takes no more than there is, and its inner edge, which faces the star,
/// stands high and shades what is behind it.
#[test]
fn a_disc_gives_off_what_it_takes() {
    let sun = Shine { light: LIGHT, radius: WIDE };
    let mut rings = dusty(48, 0.1, 60.0, 1e-6, 0.01);
    let c = holds(&rings);
    let (mut took, mut sent) = (0.0, 0.0);
    let heat = |r: &[Ring]| r.iter().zip(&c).map(|(r, c)| r.temperature * c).sum::<f64>();
    let was = heat(&rings);
    for _ in 0..80 {
        let w = warm(SUN, &mut rings, sun, &c, 5.0 * YEAR);
        (took, sent) = (took + w.took, sent + w.sent);
    }
    println!("takes {:.4} of the light, gives off {:.5} of that; {:.1} K at the edge, {:.1} K at {:.2} AU", took / (LIGHT * 400.0 * YEAR), sent / took, rings[0].temperature, rings[4].temperature, rings[4].place.at() / AU);
    assert!(took < LIGHT * 400.0 * YEAR && ((took - sent - heat(&rings) + was) / took).abs() < 1e-12);
    assert!(rings[0].temperature > 500.0 && rings[4].temperature < 0.5 * rings[0].temperature);
}

/// A wisp of large grains with nothing in the way is as warm as any small thing in sunlight: 278 K at the Earth's distance.
#[test]
fn a_wisp_is_as_warm_as_a_ball_there() {
    let mut r = dusty(1, 0.98, 1.02, 1e-3, 1e-7);
    let c = holds(&r);
    for _ in 0..50 { warm(SUN, &mut r, Shine { light: LIGHT, radius: WIDE }, &c, 1e6 * YEAR); }
    println!("{:.2} K", r[0].temperature);
    assert!((r[0].temperature / 278.3 - 1.0).abs() < 0.01);
}

/// Reckoned with light going only up and down, a disc falls into humps that shade what is behind them and walk inward for as long as one looks.
/// With light going every way it comes to rest, smooth, and the length of the steps makes no odds.
#[test]
fn no_shadows_walk_through_a_disc() {
    let sun = Shine { light: LIGHT, radius: WIDE };
    let go = |steps: usize, dt: f64| {
        let mut rings = dusty(24, 1.0, 12.0, 1e-6, 0.01);
        let c = holds(&rings);
        let mut was = Vec::new();
        for k in 0..steps {
            if k == steps / 2 { was = rings.iter().map(|r| r.temperature).collect(); }
            warm(SUN, &mut rings, sun, &c, dt * YEAR);
        }
        (was, rings.iter().map(|r| r.temperature).collect::<Vec<f64>>())
    };
    let ((was, now), (_, other)) = (go(60, 1000.0), go(150, 400.0));
    println!("{:?}", now.iter().map(|t| t.round()).collect::<Vec<_>>());
    let most = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| (a / b - 1.0).abs()).fold(0.0, f64::max);
    println!("moved by {:.1e} in its second half; by {:.1e} with other steps", most(&was, &now), most(&other, &now));
    assert!(most(&was, &now) < 0.01 && most(&other, &now) < 0.01);
    // The ends face nothing.
    for k in 2..22 { assert!((now[k] / (now[k - 1] * now[k + 1]).sqrt() - 1.0).abs() < 0.1, "a stair at {k}"); }
}

/// Micrometre grains sink as ones followed one at a time do, from every height, and the length of the steps makes no odds.
#[test]
fn grains_sink_as_each_would() {
    let start = dusty(1, 0.99, 1.01, 1e-6, 1e-9)[0].clone();
    let (h, w) = (start.thickness(SUN), turns(SUN, start.place.at()));
    let long = 1.0 / (stopping(SUN, &start, &start.grains[0]).unwrap() * w * w);
    for turns in [0.01, 0.1, 1.0, 3.0] {
        let n = 400;
        let (mut all, mut sq) = (0.0, 0.0);
        for k in 0..n {
            let z0 = (k as f64 + 0.5) * 6.0 / n as f64;
            let mut z = z0 * h;
            // Its own weight against its own drag, where it is; in short steps of how far it has come.
            let mut t = 0.0;
            while t < turns * long {
                let there = stopping(SUN, &start, &start.grains[0]).unwrap() * start.density(SUN, 0.0) / start.density(SUN, z);
                let dt = (0.01 / (there * w * w * (1.0 + (z / h).powi(2)))).min(turns * long - t);
                z *= (-there * w * w * dt).exp();
                t += dt;
            }
            let much = (-0.5 * z0 * z0).exp();
            (all, sq) = (all + much, sq + much * (z / h).powi(2));
        }
        let should = (sq / all).sqrt();
        let go = |n: usize| { let mut r = start.clone(); for _ in 0..n { settle(SUN, &mut r, 0.0, turns * long / n as f64); } r.grains[0].settled };
        println!("{:.0} years: {:.4} of the gas's thickness, for {should:.4}; {:.4} in fifty steps", turns * long / YEAR, go(1), go(50));
        assert!((go(1) / should - 1.0).abs() < 0.01 && (go(50) / go(1) - 1.0).abs() < 1e-3);
    }
}

/// Left alone they lie as a gas of such molecules would; many of them turn their own layer over first, and stay thicker than that.
#[test]
fn sunk_grains_rest_on_what_holds_them() {
    let r = dusty(1, 0.99, 1.01, 1e-6, 0.01)[0].clone();
    let grain = 4.0 / 3.0 * PI * 1e-18 * 2600.0;
    let mut still = r.clone();
    assert!(settle(SUN, &mut still, 0.0, 1e12 * YEAR) == 0.0);
    println!("in still gas {:.3e} of its thickness", still.grains[0].settled);
    assert!((still.grains[0].settled / (r.molecule / grain).sqrt() - 1.0).abs() < 1e-9);
    // With a headwind of 50 m/s: a slide of that over a layer `z` thick wants `z` of about `50 / (turns)` times a half over the root of 6.75, where it is heavy.
    for share in [0.0001, 0.001, 0.01, 0.03] {
        let mut b = r.clone();
        b.grains[0].mass = share * b.gas;
        let stir = settle(SUN, &mut b, 50.0, 1e12 * YEAR);
        let (f, wide) = (b.grains[0].settled, 50.0 / b.warmth());
        println!("{share}: {f:.4e} of its thickness, {:.3} of what the headwind crosses; as many as {:.2} of the gas there; stirs {stir:.1e}", f / wide, share / f);
        assert!(stir > 0.0 && f < 0.3 * wide);
        // It is at rest: longer changes nothing, and the same is come to from thinner.
        let mut c = b.clone();
        c.grains[0].settled = still.grains[0].settled;
        settle(SUN, &mut c, 50.0, 1.0);
        assert!((c.grains[0].settled / f - 1.0).abs() < 1e-3);
    }
    // Two sizes: the finer lies higher.
    let mut two = r.clone();
    two.grains = [1e-6, 1e-3].map(|size| Grains { size, density: 2600.0, mass: 0.005 * r.gas, inward: 0.0, around: 0.0, settled: 1.0 }).to_vec();
    settle(SUN, &mut two, 50.0, 1e12 * YEAR);
    println!("a micrometre {:.2e}, a millimetre {:.2e}", two.grains[0].settled, two.grains[1].settled);
    assert!(two.grains[0].settled > 5.0 * two.grains[1].settled);
}

/// Sunk grains and gas still give each other what they lose, and so many in so little gas go in more slowly.
#[test]
fn sunk_grains_carry_the_gas_with_them() {
    let mut r = dusty(1, 0.99, 1.01, 1e-3, 0.01)[0].clone();
    drift(SUN, &mut r, 50.0);
    let mixed = r.grains[0].inward;
    r.grains[0].settled = 0.003;
    r.inward = 0.0;
    drift(SUN, &mut r, 50.0);
    println!("in at {:.3} m/s mixed, {:.3} sunk", mixed, r.grains[0].inward);
    assert!(r.grains[0].inward < 0.3 * mixed && r.grains[0].inward > 0.0);
    assert!((r.gas * r.inward + r.grains[0].mass * r.grains[0].inward).abs() < 1e-12 * r.gas);
}
