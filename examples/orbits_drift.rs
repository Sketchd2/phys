//! How well `solvers::orbits` holds energy, and what a step costs, from a disc
//! as it was found late in a run (`STATE`: x y z (AU) u v w (m/s) mass (Earths),
//! f32), or 60 bodies stirred by `STIR` of their speed. Bodies go through each
//! other, so all that is lost is the method's. `YEARS DAYS`; `JUMPS=1` tells
//! what does not come back within 100 and 1,000 steps, which says far more than
//! where the energy happens to end.
use phys::math::{v3, Vec3};
use phys::solvers::orbits::*;
use phys::state::Body;
fn env(k: &str, d: f64) -> f64 { std::env::var(k).ok().and_then(|p| p.parse().ok()).unwrap_or(d) }
fn main() {
    let raw = std::env::var("STATE").map_or(vec![], |f| std::fs::read(f).unwrap());
    let x: Vec<f64> = raw.chunks(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).collect();
    let mut b = vec![Body { mass: 1.989e30, radius: 7e8, ..Default::default() }];
    for c in x.chunks(7) {
        let m = c[6] * 5.972e24;
        b.push(Body { mass: m, radius: (0.75 * m / (std::f64::consts::PI * 2644.0)).cbrt(), pos: v3(c[0], c[1], c[2]).scale(1.495978707e11), vel: v3(c[3], c[4], c[5]), ..Default::default() });
    }
    b[0].vel = b[1..].iter().fold(Vec3::ZERO, |s, x| s - x.vel.scale(x.mass / 1.989e30));
    if raw.is_empty() {
        let mut r = phys::rng::Stream::at(3, 0, 0, phys::rng::Purpose::Positions);
        b.truncate(1);
        b[0].vel = Vec3::ZERO;
        for _ in 0..60 {
            let (a, t) = (r.range(0.7, 1.0) * 1.495978707e11, r.range(0.0, std::f64::consts::TAU));
            let v = (6.674e-11 * 1.989e30 / a).sqrt();
            let (e, m) = (env("STIR", 0.1), 0.04 * 5.972e24);
            let j = v3(r.normal(), r.normal(), 0.5 * r.normal()).scale(e * v);
            b.push(Body { mass: m, radius: (0.75 * m / (std::f64::consts::PI * 2644.0)).cbrt(), pos: v3(a * t.cos(), a * t.sin(), 0.5 * e * a * r.normal()), vel: v3(-v * t.sin(), v * t.cos(), 0.0) + j, ..Default::default() });
        }
        b[0].vel = b[1..].iter().fold(Vec3::ZERO, |s, x| s - x.vel.scale(x.mass / 1.989e30));
    }
    let mut o = Orbits::of(&b, Some(env("DAYS", 4.0) * 86400.0)).unwrap();
    let e0 = o.energy();
    let l0 = o.spin();
    let years = env("YEARS", 20000.0);
    let (began, mut sum, mut top, mut k) = (std::time::Instant::now(), 0.0, 0.0f64, 0.0);
    let mut next = 0.0f64;
    let (jumps, mut all) = (std::env::var("JUMPS").is_ok(), vec![]);
    while o.time() < years * 3.15576e7 {
        let was = if jumps { o.energy() } else { 0.0 };
        o.step(&mut Through);
        if jumps {
            all.push((o.energy() - was) / e0);
        }
        if o.time() > next { let d = (o.energy() - e0) / e0; sum += d * d; top = top.max(d.abs()); k += 1.0; next += years * 3.15576e7 / 200.0; }
    }
    let t = began.elapsed().as_secs_f64();
    let n: u64 = (o.time() / o.dt).round() as u64;
    println!("bodies {} shortest orbit {:.0} d, steps of {:.1} d; energy end {:+.1e} rms {:.1e} most {:.1e}  spin {:.0e}  {:.1} us a step, {:.2} small steps in it, {:.2} h per million years", b.len() - 1, o.shortest() / 86400.0, o.dt / 86400.0, (o.energy() - e0) / e0, (sum / k).sqrt(), top, (o.spin() - l0).norm() / l0.norm(), 1e6 * t / n as f64, o.fine as f64 / n as f64, t / 3600.0 * 1e6 / years);
    // Net over a hundred and a thousand steps: what does not come back.
    for n in [100, 1000] { if jumps { let sum: Vec<f64> = all.chunks(n).map(|c| c.iter().sum::<f64>()).collect(); println!("   over {n}: {:.2e}", (sum.iter().map(|x| x * x).sum::<f64>() / sum.len() as f64).sqrt()); } }
}
