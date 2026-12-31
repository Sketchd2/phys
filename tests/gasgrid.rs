//! Gas on a grid, held against what is known.

use phys::solvers::gasgrid::{Edge, Rest, Slice};
use std::f64::consts::TAU;

/// A sound wave goes once round and comes back as it was; a finer grid does it better, as the square.
#[test]
fn a_sound_wave_comes_back() {
    let off = |n: usize, way: usize| {
        let g = 1.4;
        let mut size = [4, 4];
        size[way] = n;
        let mut s = Slice::new(Rest::Even { density: 1.0, pressure: 1.0 / g }, g, [0.0; 2], [1.0; 2], size, [Edge::Joined; 2]);
        let a = 1e-4;
        let was = |x: f64| a * (TAU * x).sin();
        for j in 0..size[1] { for i in 0..size[0] {
            let x = was(s.place(i, j)[way]);
            let mut w = [1.0 + x, 0.0, 0.0, 0.0, 1.0 / g + x];
            w[1 + way] = x;
            s.put(i, j, w);
        } }
        while s.time < 1.0 { let dt = s.may_step().min(1.0 - s.time); s.go(dt); if 1.0 - s.time < 1e-12 { break; } }
        (0..n).map(|k| { let (i, j) = if way == 0 { (k, 1) } else { (1, k) }; (s.gas(i, j)[0] - 1.0 - was(s.place(i, j)[way])).abs() }).sum::<f64>() / n as f64 / a
    };
    for way in [0, 1] {
        let (a, b) = (off(32, way), off(128, way));
        println!("way {way}: off by {a:.2e}, four times finer {b:.2e}");
        assert!(b < 0.12 * a && b < 3e-3);
    }
}

/// Sod's tube: a shock, a fan and what was the wall between, against the exact answer.
#[test]
fn a_shock_goes_as_it_should() {
    let n = 400;
    for way in [0, 1] {
        let mut size = [4, 4];
        size[way] = n;
        let mut s = Slice::new(Rest::Even { density: 1.0, pressure: 1.0 }, 1.4, [0.0; 2], [1.0; 2], size, [Edge::Wall; 2]);
        for j in 0..size[1] { for i in 0..size[0] {
            let left = s.place(i, j)[way] < 0.5;
            s.put(i, j, if left { [1.0, 0.0, 0.0, 0.0, 1.0] } else { [0.125, 0.0, 0.0, 0.0, 0.1] });
        } }
        while s.time < 0.2 - 1e-12 { let dt = s.may_step().min(0.2 - s.time); s.go(dt); }
        let at = |x: f64| { let k = (x * n as f64) as usize; if way == 0 { s.gas(k, 1) } else { s.gas(1, k) } };
        // Behind the shock, between it and the old wall, and inside of that (Toro, table 4.2).
        let (shocked, inner) = (at(0.75), at(0.6));
        println!("{shocked:?}\n{inner:?}");
        for (w, density) in [(shocked, 0.26557), (inner, 0.42632)] {
            assert!((w[0] / density - 1.0).abs() < 3e-3 && (w[1 + way] / 0.92745 - 1.0).abs() < 3e-3 && (w[4] / 0.30313 - 1.0).abs() < 3e-3);
        }
        // Where the shock is.
        let front = (0..n).rev().map(|k| (k as f64 + 0.5) / n as f64).find(|&x| at(x)[0] > 0.19).unwrap();
        assert!((front - (0.5 + 0.2 * 1.75216)).abs() < 2.0 / n as f64, "{front}");
    }
}

/// Warmth `h^2` at one from a star of one: the layer is `h` thick there and turns once in 2 pi.
fn disc(h: f64, slope: f64, n: [usize; 2], wide: f64, high: f64) -> Slice {
    let rest = Rest::Disc { gm: 1.0, at: 1.0, density: 1.0, thins: -1.5, warm: h * h, slope };
    Slice::new(rest, 1.4, [1.0 - wide * h, -high * h], [1.0 + wide * h, high * h], n, [Edge::Wall; 2])
}

/// Three hundred steps and nothing has moved.
#[test]
fn a_disc_at_rest_stays() {
    let mut s = disc(0.05, -1.0, [32, 32], 3.0, 4.0);
    for _ in 0..300 { let dt = s.may_step(); s.go(dt); }
    let fast = (0..32).flat_map(|j| (0..32).map(move |i| (i, j))).map(|(i, j)| { let w = s.gas(i, j); w[1].abs().max(w[2].abs()) }).fold(0.0, f64::max);
    println!("{fast:.1e} of the speed round, after {:.2} turns", s.time / TAU);
    assert!(fast < 1e-13);
}

/// Knocked about, what it weighs and what turning it has stay.
#[test]
fn a_knocked_disc_keeps_its_books() {
    let mut s = disc(0.05, -1.0, [32, 32], 3.0, 4.0);
    for j in 0..32 { for i in 0..32 {
        let mut w = s.gas(i, j);
        w[1] += 0.01 * ((i * 7 + j * 3) as f64).sin();
        w[2] += 0.01 * ((i * 5 + j * 11) as f64).cos();
        s.put(i, j, w);
    } }
    let was = s.books();
    for _ in 0..300 { let dt = s.may_step(); s.go(dt); }
    let now = s.books();
    println!("mass {:.1e}, turning {:.1e}", now[0] / was[0] - 1.0, now[1] / was[1] - 1.0);
    assert!((now[0] / was[0] - 1.0).abs() < 1e-13 && (now[1] / was[1] - 1.0).abs() < 1e-13);
}

/// Pushed outward all alike, a disc swings in and out once a turn: the star's pull against turning kept.
#[test]
fn a_nudged_disc_swings_once_a_turn() {
    // Cold and even, so that the pressure has little say, and read in the middle.
    let h = 0.01;
    let rest = Rest::Disc { gm: 1.0, at: 1.0, density: 1.0, thins: 0.0, warm: h * h, slope: 0.0 };
    let mut s = Slice::new(rest, 1.4, [0.8, -2.0 * h], [1.2, 2.0 * h], [128, 8], [Edge::Wall; 2]);
    let tall = 1e-5;
    for j in 0..8 { for i in 0..128 { let mut w = s.gas(i, j); w[1] = tall; s.put(i, j, w); } }
    let (mut before, mut crossed) = (tall, Vec::new());
    while crossed.len() < 2 && s.time < 10.0 {
        let dt = s.may_step();
        s.go(dt);
        let v = s.gas(64, 4)[1];
        if before * v < 0.0 { crossed.push(s.time - dt * v / (v - before)); }
        before = v;
    }
    println!("turned about at {crossed:?}, for {:.4} and {:.4}", 0.25 * TAU, 0.75 * TAU);
    assert!((crossed[0] / (0.25 * TAU) - 1.0).abs() < 0.01 && (crossed[1] / (0.75 * TAU) - 1.0).abs() < 0.01);
}
