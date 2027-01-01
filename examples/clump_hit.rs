//! Two clumps of dust thrown at each other, speck by speck: up to what speed do they make one?
//!
//! `cargo run --profile fast --example clump_hit -- [log2 of the specks in each] [speck, m] [J/m^2] [roll, m] [seed] [the other so many doublings smaller] [speeds, as 3,4,6]`
//!
//! The clumps are made as still gas makes them, each of two like it that touched and stuck with nothing moved (fluffy), or by specks coming
//! one by one from every side (closer). Hit head on, and off the middle by a part (`off`) of how wide both are as even balls.

use phys::math::Vec3;
use phys::rng::Stream;
use phys::solvers::specks::{Face, Specks};

/// `b` brought to `a` from far off along a line through some part of both, until two specks touch.
fn meet(a: &[Vec3], b: &[Vec3], r: f64, rest: f64, s: &mut Stream) -> Option<Vec<Vec3>> {
    let mid = |v: &[Vec3]| v.iter().fold(Vec3::ZERO, |m, p| m + *p).scale(1.0 / v.len() as f64);
    let (ma, mb) = (mid(a), mid(b));
    let wide = |v: &[Vec3], m: Vec3| v.iter().map(|p| (*p - m).norm()).fold(0.0, f64::max) + r;
    let (wa, wb) = (wide(a, ma), wide(b, mb));
    let turn = phys::math::Quat::from_axis_angle(s.direction(), s.uniform() * std::f64::consts::TAU);
    let way = s.direction();
    let side = { let d = s.direction(); (d - way.scale(d.dot(way))).unit().scale((wa + wb) * s.uniform().sqrt()) };
    let b: Vec<Vec3> = b.iter().map(|p| turn.rotate(*p - mb) + side - way.scale(wa + wb)).collect();
    // How far it goes before the first two are at rest on each other.
    let mut go = f64::INFINITY;
    for p in a { for q in &b {
        let d = *p - ma - *q;
        let (l, c) = (d.dot(way), d.norm2());
        let q = l * l - c + rest * rest;
        if q > 0.0 && l - q.sqrt() > 0.0 { go = go.min(l - q.sqrt()); }
    } }
    go.is_finite().then(|| a.iter().map(|p| *p - ma).chain(b.iter().map(|p| *p + way.scale(go * (1.0 - 1e-12)))).collect())
}

fn main() {
    let arg = |k: usize, or: f64| std::env::args().nth(k).and_then(|a| a.parse().ok()).unwrap_or(or);
    let (doubles, size, energy, step, seed, less) = (arg(1, 7.0) as u32, arg(2, 1e-6), arg(3, 1.018), arg(4, 2.35e-10), arg(5, 1.0) as u64, arg(6, 0.0) as u32);
    let speeds: Vec<f64> = std::env::args().nth(7).unwrap_or("1,2,3,4,6,8,12,16".into()).split(',').filter_map(|v| v.parse().ok()).collect();
    let face = Face { energy, stiffness: 217e9, poisson: 0.3, density: 2644.0, step };
    let mut rng = Stream::at(seed, 7, 0, phys::rng::Purpose::Positions);
    let hold = face.hold(size, size);
    let one = Specks::new(vec![Vec3::ZERO], size, face);
    let rest = one.rest();
    // What the hit brings, over every speck in both: the lighter's share by the heavier's.
    let small = 1.0 / (1.0 + (1u64 << less) as f64);
    let per = |v: f64| { let e = 0.5 * small * (1.0 - small) * one.mass * v * v; (e / hold.part, e / hold.roll) };
    println!("{} specks of {:.2} um in each; {:.2e} J to part two, {:.2e} to roll one round", 1 << doubles, size * 1e6, hold.part, hold.roll);
    println!("  {:>7} {:>6} {:>5}  {:>8} {:>8}  {:>7} {:>6} {:>6} {:>8}  {:>6}", "kind", "m/s", "off", "hit/part", "hit/roll", "biggest", "clumps", "touch", "gyration", "s");
    println!("  (then how much lies in pieces of 1, 2-3, 4-7 and so on, the biggest left out)");
    for fluffy in [true, false] {
        let mut make = |doubles: u32| {
            let mut c = vec![Vec3::ZERO];
            while c.len() < 1 << doubles {
                let other = if fluffy { c.clone() } else { vec![Vec3::ZERO] };
                if let Some(n) = meet(&c, &other, size, rest, &mut rng) { c = n; }
            }
            c
        };
        let (a, b) = (make(doubles), make(doubles - less));
        for off in [0.0f64, 0.4, 0.8] {
            for &v in &speeds {
                let began = std::time::Instant::now();
                let mid = |v: &[Vec3]| v.iter().fold(Vec3::ZERO, |m, p| m + *p).scale(1.0 / v.len() as f64);
                let (ma, mb) = (mid(&a), mid(&b));
                let wide = |v: &[Vec3], m: Vec3| v.iter().map(|p| (*p - m).norm()).fold(0.0, f64::max) + size;
                let (wa, wb) = (wide(&a, ma), wide(&b, mb));
// As wide as an even ball that turns as hard.
                let ball = |v: &[Vec3], m: Vec3| (v.iter().map(|p| (*p - m).norm2()).sum::<f64>() / v.len() as f64 * 5.0 / 3.0).sqrt();
                let there = phys::math::v3(-(wa + wb), off * (ball(&a, ma) + ball(&b, mb)), 0.0);
                let mut s = Specks::new(a.iter().map(|p| *p - ma).chain(b.iter().map(|p| *p - mb + there)).collect(), size, face);
                let n = a.len();
                for (k, u) in s.vel.iter_mut().enumerate() { u.x = if k < n { -0.5 * v } else { 0.5 * v }; }
                let dt = s.step();
                // To meet and pass three times over, and for what is left to come to rest.
                let long = 4.0 * (wa + wb) / v;
                s.go((long / dt).ceil() as usize, dt);
                let (of, count) = s.clumps();
                let (big, most) = count.iter().copied().enumerate().max_by_key(|c| c.1).unwrap();
                let its: Vec<Vec3> = (0..s.pos.len()).filter(|&i| of[i] == big).map(|i| s.pos[i]).collect();
                let m = mid(&its);
                let gyr = (its.iter().map(|p| (*p - m).norm2()).sum::<f64>() / its.len() as f64).sqrt();
                let (part, roll) = per(v);
                println!("  {:>7} {v:6.2} {off:5.1}  {part:8.3} {roll:8.3}  {:7.3} {:6} {:6} {:8.2}  {:6.0}", if fluffy { "fluffy" } else { "closer" }, most as f64 / s.pos.len() as f64, count.len(), s.touches(), gyr / size, began.elapsed().as_secs_f64());
                let mut lies = vec![0usize; 64 - (s.pos.len() as u64).leading_zeros() as usize];
                for (k, &c) in count.iter().enumerate().filter(|c| c.0 != big) { let _ = k; lies[c.ilog2() as usize] += c; }
                println!("      {}", lies.iter().map(|m| format!("{:.3}", *m as f64 / s.pos.len() as f64)).collect::<Vec<_>>().join(" "));
            }
        }
    }
}
