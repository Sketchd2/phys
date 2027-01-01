//! A wedge of a disc, and light in it, against what is known.

use phys::solvers::gasgrid::{Rest, Slice};
use phys::solvers::gaslight::Light;
use phys::units::{C, G, K_B, SIGMA_SB};

const M: f64 = 2.34 * 1.6605e-27;
const AU: f64 = 1.496e11;
const SUN: f64 = 3.828e26;

fn disc(gas: f64, slope: f64, high: f64, n: [usize; 2]) -> Slice {
    let gm = G * 1.989e30;
    let warm = K_B * 138.0 / M;
    let h = (warm / (gm / AU)).sqrt() * AU;
    Slice::wedge(Rest::Disc { gm, at: AU, density: gas / ((2.0 * std::f64::consts::PI).sqrt() * h), thins: -2.5 - 0.5 * slope, warm, slope }, 1.4, AU, 2.0 * AU, high, n)
}

/// At rest it stays so, and a knocked one keeps its mass and turning.
#[test]
fn a_wedge_keeps_still_and_keeps_its_books() {
    let mut s = disc(17_000.0, -0.5, 0.12, [48, 48]);
    let kepler = (G * 1.989e30 / AU).sqrt();
    for _ in 0..500 { s.go(s.may_step()); }
    let most = (0..48 * 48).map(|k| { let w = s.gas(k % 48, k / 48); w[1].hypot(w[2]) }).fold(0.0, f64::max);
    println!("{:.1e} of the speed round", most / kepler);
    assert!(most < 1e-11 * kepler);
    let was = s.books();
    for j in 16..32 { for i in 10..20 { let mut w = s.gas(i, j); w[2] += 20.0; w[4] *= 1.02; s.put(i, j, w); } }
    for _ in 0..500 { s.go(s.may_step()); }
    let now = s.books();
    println!("mass {:.1e}, turning {:.1e}", now[0] / was[0] - 1.0, now[1] / was[1] - 1.0);
    assert!((now[0] / was[0] - 1.0).abs() < 1e-13 && (now[1] / was[1] - 1.0).abs() < 1e-13);
}

/// Lifted all together in its star's pull a thin layer swings back once in a turn.
#[test]
fn a_nudged_wedge_swings_once_a_turn() {
    let mut s = disc(17_000.0, 0.0, 0.14, [64, 64]);
    for j in 0..64 { for i in 0..64 { let mut w = s.gas(i, j); w[2] = 10.0; s.put(i, j, w); } }
    let i = 32;
    let r = s.place(i, 32)[0];
    let turn = std::f64::consts::TAU / (G * 1.989e30 / r.powi(3)).sqrt();
    let up = |s: &Slice| { let (mut m, mut p) = (0.0, 0.0); for j in 0..64 { let w = s.gas(i, j); m += w[0]; p += w[0] * w[2]; } p / m };
    // The second time it goes through nought is three quarters round.
    let (mut before, mut seen, mut at) = (up(&s), 0, 0.0);
    while seen < 2 {
        let dt = s.may_step();
        s.go(dt);
        let now = up(&s);
        if now * before < 0.0 { seen += 1; at = s.time - dt * now / (now - before); }
        before = now;
    }
    println!("{:.4} of a turn for 0.75", at / turn);
    assert!((at / turn - 0.75).abs() < 0.01);
}

fn grey(_: f64) -> f64 { 0.1 }
fn clear(_: f64) -> f64 { 1e-9 }

/// Thin gas alone in the light is as warm as what it takes says: `4 stops_at sigma T^4 = stops F`.
#[test]
fn thin_gas_in_the_light_comes_to_its_balance() {
    let mut s = disc(1e-3, -0.5, 0.12, [16, 16]);
    let mut l = Light::new(&s, SUN, 1e-9, clear, M);
    for _ in 0..40 { l.go(&mut s, 1e13); }
    for i in [2, 8, 13] {
        let [r, z] = s.place(i, 8);
        let should = (SUN / (4.0 * std::f64::consts::PI * (r * r + z * z)) / (4.0 * SIGMA_SB)).powf(0.25);
        let t = l.kelvin(&s, 8 * 16 + i);
        println!("{t:.2} K for {should:.2}");
        assert!((t / should - 1.0).abs() < 5e-3);
    }
}

/// Lit long, it gives off what it takes; and all the warmth and light in it are what came less what went.
#[test]
fn a_lit_wedge_keeps_its_books() {
    let mut s = disc(100.0, -0.5, 0.14, [32, 48]);
    let mut l = Light::new(&s, SUN, 1.0, grey, M);
    let cv = K_B / M / 0.4;
    let holds = |s: &Slice, l: &Light| (0..32 * 48).map(|k| { let w = s.gas(k % 32, k / 32); (w[0] * cv * l.kelvin(s, k) + l.own[k]) * s.room(k) }).sum::<f64>();
    let mut was = holds(&s, &l);
    let mut worst = 0.0f64;
    let mut last = Default::default();
    for _ in 0..60 {
        let dt = 3e6;
        last = l.go(&mut s, dt);
        let now = holds(&s, &l);
        worst = worst.max(((now - was) - (last.took - last.out)).abs() / last.took);
        was = now;
    }
    println!("off by {worst:.1e} of what came; gives off {:.4} of it; {} turns", last.out / last.took, last.rounds);
    assert!(worst < 1e-3);
    for _ in 0..20 { last = l.go(&mut s, 1e10); }
    println!("at last {:.6}", last.out / last.took);
    assert!((last.out / last.took - 1.0).abs() < 1e-3);
}

/// Deep in thick gas a warm band spreads as warmth does through grains, by `c / 3` of how far light gets: its height falls
/// as `1 / sqrt(1 + 4 D t / w^2)`.
#[test]
fn light_makes_its_way_through_thick_gas() {
    let n = [512, 16];
    let mut s = disc(1e6, 0.0, 0.08, n);
    let mut l = Light::new(&s, 0.0, 1.0, grey, M);
    // The gas is made to hold next to no warmth, so that the light is alone.
    l.molecule = M * 1e12;
    let row = 8 * n[0];
    let (mid, wide) = (256, 0.01 * AU);
    let at: Vec<f64> = (0..n[0]).map(|i| s.place(i, 8)[0]).collect();
    let one = 4.0 * SIGMA_SB / C * 100f64.powi(4);
    for k in 0..n[0] * n[1] {
        let e = 1.0 + 0.01 * (-((at[k % n[0]] - at[mid]) / wide).powi(2)).exp();
        l.own[k] = one * e;
        let mut w = s.gas(k % n[0], k / n[0]);
        w[4] = w[0] * K_B * 100.0 * e.powf(0.25) / l.molecule;
        s.put(k % n[0], k / n[0], w);
    }
    let d = C / (3.0 * 0.1 * s.gas(mid, 8)[0]);
    let time = 0.25 * wide * wide / d;
    for _ in 0..200 { l.go(&mut s, time / 200.0); }
    let left = (l.own[row + mid] / one - l.own[row + 40] / one) / 0.01;
    println!("{left:.4} of its height left for {:.4}", 0.5f64.sqrt());
    assert!((left / 0.5f64.sqrt() - 1.0).abs() < 0.02);
}
