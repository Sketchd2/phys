//! For a disc made of smaller nodes: how long a meeting foretold from the
//! orbits alone stays true, and which rocks meet which.
//!
//! `COUNT SEED YEARS BEFORE DAYS`, and `RATE_ONLY` for the speed alone: `BEFORE` years with rocks that touch joining, to
//! lose what the first scatter put on top of each other; then `YEARS` with
//! nothing joining, held against the same rocks each alone on its orbit.
use phys::math::{v3, Vec3};
use phys::rng::{Purpose, Stream};
use phys::solvers::orbits::*;
use phys::state::Body;
use phys::units::G;

const AU: f64 = 1.495978707e11;
const DAY: f64 = 86400.0;
const YEAR: f64 = 3.15576e7;
const STAR: f64 = 1.989e30;
const EARTH: f64 = 5.972e24;

fn env(k: &str, d: f64) -> f64 { std::env::var(k).ok().and_then(|p| p.parse().ok()).unwrap_or(d) }
/// The distance inside which two rocks pull each other harder than the star
/// pulls them apart.
fn hold(a: &Moving, b: &Moving) -> f64 { 0.5 * (a.pos.norm() + b.pos.norm()) * ((a.mass + b.mass) / (3.0 * STAR)).cbrt() }

struct Seen(Vec<(f64, u64, u64, f64)>);
impl Meetings for Seen {
    fn within(&self, a: &Moving, b: &Moving) -> f64 { hold(a, b) }
    fn meet(&mut self, m: &Meeting) -> Option<Vec<Piece>> {
        self.0.push((m.time, m.a.id, m.b.id, (m.a.pos - m.b.pos).norm() / hold(&m.a, &m.b)));
        None
    }
}
fn mid(mut x: Vec<f64>, at: f64) -> f64 { x.sort_by(f64::total_cmp); if x.is_empty() { f64::NAN } else { x[((x.len() - 1) as f64 * at) as usize] } }

fn main() {
    let (n, seed, years) = (env("COUNT", 100.0) as usize, env("SEED", 1.0) as u64, env("YEARS", 100.0));
    let mut r = Stream::at(seed, 0, 0, Purpose::Positions);
    let m = 2.5 * EARTH / n as f64;
    let mut b = vec![Body { mass: STAR, radius: 7e8, ..Default::default() }];
    for _ in 0..n {
        let (a, t) = (r.range(0.7, 1.0) * AU, r.range(0.0, std::f64::consts::TAU));
        let v = (G * STAR / a).sqrt();
        let j = v3(r.normal(), r.normal(), r.normal()).scale(0.005 * v);
        b.push(Body { mass: m, radius: (0.75 * m / (std::f64::consts::PI * 2644.0)).cbrt(), pos: v3(a * t.cos(), a * t.sin(), 0.005 * a * r.normal()), vel: v3(-v * t.sin(), v * t.cos(), 0.0) + j, ..Default::default() });
    }
    let mut o = Orbits::of(&b, Some(env("DAYS", 4.0) * DAY)).unwrap();
    while o.time() < env("BEFORE", 30.0) * YEAR { o.step(&mut Join); }
    let (gm, start, t0) = (G * STAR, o.bodies.clone(), o.time());
    let at: std::collections::BTreeMap<u64, usize> = start.iter().enumerate().map(|(i, x)| (x.id, i)).collect();
    let alone = |x: &Moving, t: f64| -> Vec3 { let (mut q, mut v) = (x.pos, x.vel); along(gm, &mut q, &mut v, t); q };
    println!("{n} rocks, {} after joining; hold {:.2e} m, rock {:.2e} m", start.len(), hold(&start[0], &start[1]), start[0].radius);
    let was = o.energy();
    let mut seen = Seen(Vec::new());
    let (began, fine) = (std::time::Instant::now(), o.fine);
    for y in [0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0] {
        if y > years { break; }
        while o.time() - t0 < y * YEAR { o.step(&mut seen); }
        let off: Vec<f64> = o.bodies.iter().map(|x| (alone(&start[at[&x.id]], o.time() - t0) - x.pos).norm() / hold(x, x)).collect();
        println!("after {y:>5} yr | off its lone orbit by {:.2} holds (half), {:.2} (nine tenths)", mid(off.clone(), 0.5), mid(off, 0.9));
    }
    let took = began.elapsed().as_secs_f64();
    if let Ok(x) = std::env::var("RATE_ONLY") { println!("{x} {n} rocks, step {} days | {:.1} years a second | {} small steps a year | energy {:+.1e}", env("DAYS", 4.0), (o.time() - t0) / YEAR / took, ((o.fine - fine) as f64 / (o.time() - t0) * YEAR) as u64, o.energy() / was - 1.0); return; }
    println!("{:.0} years a second with no hit worked out; {} small steps, {} passes within a hold, {:.2} a year", (o.time() - t0) / YEAR / took, o.fine - fine, seen.0.len(), seen.0.len() as f64 / (o.time() - t0) * YEAR);
    // Each pass that happened: was it in the orbits at the start?
    for (lo, hi) in [(0.0, 1.0), (1.0, 3.0), (3.0, 10.0), (10.0, 30.0), (30.0, 100.0), (100.0, 300.0)] {
        let these: Vec<_> = seen.0.iter().filter(|x| { let t = (x.0 - t0) / YEAR; t >= lo && t < hi }).collect();
        if these.is_empty() { continue; }
        let (mut told, mut turn, mut gap) = (0, Vec::new(), Vec::new());
        for x in &these {
            let (p, q) = (&start[at[&x.1]], &start[at[&x.2]]);
            let near = (-60..=60).map(|k| { let t = x.0 - t0 + k as f64 * 0.5 * DAY; (alone(p, t) - alone(q, t)).norm() }).fold(f64::INFINITY, f64::min) / hold(p, q);
            told += (near < 1.0 + x.3) as usize;
            turn.push((p.pos.dot(q.pos) / (p.pos.norm() * q.pos.norm())).clamp(-1.0, 1.0).acos().to_degrees());
            gap.push((ellipse(gm, p.pos, p.vel).0 - ellipse(gm, q.pos, q.vel).0).abs() / hold(p, q));
        }
        println!("{lo:>4} to {hi:>4} yr | {:>5} passes | {:>3.0}% foretold | the two were {:.0} deg apart round the star (half), {:.0} (nine tenths) | {:.1} holds apart in distance from it (half), {:.1} (nine tenths)", these.len(), 100.0 * told as f64 / these.len() as f64, mid(turn.clone(), 0.5), mid(turn, 0.9), mid(gap.clone(), 0.5), mid(gap, 0.9));
    }
}
