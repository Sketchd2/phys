//! A disc from `INNER` to `OUTER` AU, `COUNT` rocks, `YEARS`: with one step for all
//! (`CLOCKS=0`) and with each at its own. Nothing meets: for energy and pace.
//! Years a second on a busy machine, 31 December 2026, 0.3 to 30 AU, one step and
//! own steps: 300 rocks 30 and 44; 1,000 2.8 and 10; 3,000 0.3 and 1.9.
use phys::math::{v3, Vec3};
use phys::solvers::orbits::{Orbits, Through};
use phys::state::Body;
use phys::units::G;
fn env(k: &str, d: f64) -> f64 { std::env::var(k).ok().and_then(|x| x.parse().ok()).unwrap_or(d) }
fn main() {
    let (n, inner, outer, sun, au, year) = (env("COUNT", 100.0) as usize, env("INNER", 0.3), env("OUTER", 30.0), 1.989e30, 1.496e11, 3.15576e7);
    let mass = env("EARTHS", 5.0) * 5.972e24 / n as f64;
    let mut seed = env("SEED", 1.0) as u64 * 0x9E37_79B9_7F4A_7C15;
    let mut draw = || { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; (seed >> 11) as f64 / (1u64 << 53) as f64 };
    let mut b = vec![Body { mass: sun, radius: 7e8, ..Default::default() }];
    let (p, stir) = (0.5, env("STIR", 0.02));
    for _ in 0..n {
        let r = au * (inner.powf(p) + draw() * (outer.powf(p) - inner.powf(p))).powf(1.0 / p);
        let (t, v) = (std::f64::consts::TAU * draw(), (G * sun / r).sqrt());
        let out = v3(t.cos(), t.sin(), 0.0);
        let kick = v3(draw() - 0.5, draw() - 0.5, 0.5 * (draw() - 0.5)) * (2.0 * stir * v);
        b.push(Body { mass, radius: (0.75 * mass / (std::f64::consts::PI * 3000.0)).cbrt(), pos: out * r, vel: v3(-t.sin(), t.cos(), 0.0) * v + kick, ..Default::default() });
    }
    let mut o = Orbits::of(&b, None).unwrap();
    let base = o.dt;
    if env("CLOCKS", 1.0) > 0.0 { o.clocks(None); }
    let years = env("YEARS", 1000.0);
    let long = ((years * year / o.dt).round() as u64).max(1);
    let (e0, l0) = (o.energy(), o.spin());
    let began = std::time::Instant::now();
    let mut worst = 0.0f64;
    for k in 0..long { o.step(&mut Through); if k % (long / 50).max(1) == 0 { worst = worst.max((o.energy() / e0 - 1.0).abs()); } }
    let took = began.elapsed().as_secs_f64();
    let went = o.time() / year;
    println!("{n} rocks {inner} to {outer} AU, step {:.2} days to {:.1}: {went:.0} years in {took:.2} s, {:.1} a second; energy {:+.2e} (worst {worst:.1e}), spin {:.1e}, {:.3} changes of step a year, {} small steps",
        base / 86400.0, o.dt / 86400.0, went / took, o.energy() / e0 - 1.0, (o.spin() - l0).norm() / l0.norm(), o.moves as f64 / went, o.fine);
    if env("BACK", 0.0) > 0.0 {
        for x in o.bodies.iter_mut() { x.vel = Vec3::ZERO - x.vel; }
        for _ in 0..long { o.step(&mut Through); }
        let off = o.bodies.iter().map(|x| (x.pos - (b[x.id as usize].pos - b[0].pos)).norm() / x.pos.norm()).fold(0.0, f64::max);
        println!("  and back: {off:.1e} of its distance out at most, energy {:+.1e}", o.energy() / e0 - 1.0);
    }
}
