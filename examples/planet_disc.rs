//! EXPERIMENT: rocks at their real sizes circling a star, for millions of years.
//!
//! The going round is the engine's own (`solvers::orbits`); so is keeping the
//! run and going on with it (`persist::Kept`). What is here is the disc to begin
//! with, what a meeting does, and the record.
//!
//! With `SOLVER` (the built `planet_hit`) each meeting is worked out there and
//! its pieces carry on here; without it **a meeting is taken as a merger**.
//! Taken as given either way: rocks meet cold, round and not spinning, and a
//! near miss's or hit's few hours pass at once. `FLOOR` is the smallest rock
//! made, as a part of a starting rock (0.2); `HITS` writes down each hit and
//! what came of it, and `PASSES` each near miss (how near is worked out:
//! `marks_within`).
//!
//! `COUNT EARTHS INNER OUTER YEARS DAYS SEED FRAMES OUT HITS PASSES MINUTES
//! BITS HITHOURS SAVE SAVE_EVERY MEETINGS`
//!
//! `MEETINGS` is the full record, hits and near misses alike, a line each: both
//! rocks' names, sizes, places and velocities as they met, and all that goes on
//! (`Meeting::line`), and how much of each piece was the first rock's. A rock
//! keeps its name until something changes it; its pieces get new ones, and the
//! line says whose they were. Names begin at 1, in the order of the first frame.
//!
//! `SAVE` keeps the whole run in a file every `SAVE_EVERY` minutes (5) and at
//! the end. Started again with the same file it goes on from there, to the same
//! bit; `YEARS` may be longer.
use phys::math::{v3, Vec3};
use phys::persist::{append_from, Kept};
use phys::solvers::orbits::{Meeting, Meetings, Moving, Orbits, Piece};
use phys::state::Body;
use phys::units::G;
use phys::wire;
use std::io::Write;

const AU: f64 = 1.495978707e11;
const DAY: f64 = 86400.0;
const YEAR: f64 = 3.15576e7;
const STAR: f64 = 1.989e30;
const EARTH: f64 = 5.972e24;
/// Silica's, as the engine derives it (`eos.rs`).
const ROCK: f64 = 2644.0;

fn env(k: &str, d: f64) -> f64 { std::env::var(k).ok().and_then(|p| p.parse().ok()).unwrap_or(d) }
fn size(m: f64) -> f64 { (0.75 * m / (std::f64::consts::PI * ROCK)).cbrt() }

/// How near two rocks must pass for the pull across either to leave a mark.
///
/// The pull across a rock stretches it by about 3 (M/m) (r/d)^3 of what its own
/// weight holds it together with, and crushed rock gives when it is sheared by
/// `BEARS` of that. A quarter of it is taken, since a rock bears least where
/// its weight presses least; the rock solver finds nothing at that distance.
fn marks_within(p: &Moving, q: &Moving) -> f64 {
    let one = |p: &Moving, q: &Moving| p.radius * (12.0 * q.mass / (BEARS * p.mass)).cbrt();
    one(p, q).max(one(q, p)).max(p.radius + q.radius)
}
/// `neighbourhood::friction` of a bonded solid: 1/(3 sqrt 3).
const BEARS: f64 = 0.19245008972987526;
/// The rock solver's own error in a pass's energy, of its speed squared over
/// two: measured, 6e-4 at 400 bits where the pass is too far to leave a mark.
const UNSURE: f64 = 2e-3;

/// Ask the rock solver. Pieces come back about the pair's centre of mass, in
/// the disc's own directions; then what got away and melted, and how much of
/// each piece was `p`'s.
fn ask(solver: &str, p: &Moving, q: &Moving, floor: f64) -> Option<(Vec<(f64, Vec3, Vec3)>, f64, f64, Vec<f64>)> {
    let (a, b) = if p.mass >= q.mass { (p, q) } else { (q, p) };
    let (d, v) = (b.pos - a.pos, b.vel - a.vel);
    let x = v.scale(-1.0 / v.norm());
    let side = d - x.scale(d.dot(x));
    let y = if side.norm() > 1e-9 * d.norm() { side.scale(1.0 / side.norm()) } else { let k = x.cross(v3(0.0, 0.0, 1.0)); k.scale(1.0 / k.norm()) };
    let z = x.cross(y);
    let m = a.mass + b.mass;
    // A rock already smaller than the smallest made is still a rock: most of it
    // flying on is not crumbs fallen back.
    let floor = floor.min(0.5 * b.mass);
    let (touch, near) = (a.radius + b.radius, d.norm().max(a.radius + b.radius));
    // At least 60 bits in the smaller, as far as can be paid for.
    let count = (60.0 * m / b.mass).clamp(env("BITS", 800.0), 3000.0);
    let out = std::process::Command::new(solver)
        .env("MASS1", format!("{:e}", a.mass / EARTH)).env("MASS2", format!("{:e}", b.mass / EARTH))
        .env("SPEED", v.norm().to_string()).env("ANGLE", side.norm().atan2(d.dot(x)).to_degrees().to_string())
        .env("NEAR", (near / touch).to_string()).env("FROM", (1.5 * marks_within(p, q).max(near) / touch).to_string())
        .env("COUNT", count.to_string()).env("HOURS", env("HITHOURS", 8.0).to_string()).env("FLOOR", format!("{floor:e}"))
        .env_remove("OUT").env_remove("MINUTES").env_remove("SHAPE").env_remove("T0").env_remove("COOL").env_remove("DEPTH").env_remove("WEIGHT").env_remove("FRAMES")
        .output().ok()?;
    let text = String::from_utf8_lossy(&out.stdout).into_owned();
    let line = |l: &str| l.split_whitespace().skip(1).map(|x| x.parse::<f64>().unwrap()).collect::<Vec<_>>();
    let mut got = vec![]; let mut own = vec![]; let (mut free, mut melt) = (0.0, 0.0);
    for l in text.lines() {
        if l.starts_with("PIECE") { let n = line(l); let turn = |i: usize| x.scale(n[i]) + y.scale(n[i + 1]) + z.scale(n[i + 2]); got.push((n[0], turn(1), turn(4))); let k = n.get(7).map_or(f64::NAN, |k| k / n[0]); own.push(if p.mass >= q.mass { k } else { 1.0 - k }); }
        if l.starts_with("FREE") { free = line(l)[0] / m; }
        if l.starts_with("MELT") { melt = line(l)[0]; }
    }
    if !out.status.success() || got.is_empty() { eprintln!("the rock solver failed: {}", String::from_utf8_lossy(&out.stderr)); return None; }
    // The bits do not add to the two rocks' mass exactly; the pieces do.
    let sum: f64 = got.iter().map(|g| g.0).sum();
    for g in got.iter_mut() { g.0 *= m / sum; }
    let (mp, mv) = got.iter().fold((Vec3::ZERO, Vec3::ZERO), |s, g| (s.0 + g.1.scale(g.0 / m), s.1 + g.2.scale(g.0 / m)));
    for g in got.iter_mut() { g.1 -= mp; g.2 -= mv; }
    Some((got, free, melt, own))
}

/// Whether the smaller rock is too small beside the other for the rock solver:
/// under four of the bits that can be paid for. **Not worked out, then:** one that
/// hits is taken in whole, one that passes flies on as it was. Written down
/// with no number for what gets away or melts.
fn crumb(p: &Moving, q: &Moving) -> bool { 3000.0 * p.mass.min(q.mass) < 4.0 * (p.mass + q.mass) }

type Log = Option<std::io::BufWriter<std::fs::File>>;

/// What a meeting does, and the record of it.
struct Hits { solver: Option<String>, floor: f64, hits: u64, passes: u64, marked: u64, log: Log, near_log: Log, all: Log, last: (f64, f64, Vec<f64>) }

impl Meetings for Hits {
    fn within(&self, p: &Moving, q: &Moving) -> f64 { if self.solver.is_some() { marks_within(p, q) } else { p.radius + q.radius } }
    fn meet(&mut self, x: &Meeting) -> Option<Vec<Piece>> {
        let (p, q, year) = (&x.a, &x.b, x.time / YEAR);
        let (d, v, m, touch) = (q.pos - p.pos, q.vel - p.vel, p.mass + q.mass, p.radius + q.radius);
        let (big, small) = (p.mass.max(q.mass) / EARTH, p.mass.min(q.mass) / EARTH);
        let made = |got: &[(f64, Vec3, Vec3)]| Some(got.iter().map(|g| Piece { mass: g.0, radius: size(g.0), pos: g.1, vel: g.2 }).collect());
        let one = |got: &[(f64, Vec3, Vec3)], k: usize| got.get(k).map_or(0.0, |g| g.0 / EARTH);
        if x.touching {
            self.hits += 1;
            let whole = vec![(m, Vec3::ZERO, Vec3::ZERO)];
            let (got, free, melt, own) = match &self.solver { Some(_) if crumb(p, q) => (whole, f64::NAN, f64::NAN, vec![p.mass / m]), Some(s) => ask(s, p, q, self.floor).expect("no answer from the rock solver"), None => (whole, 0.0, 0.0, vec![p.mass / m]) };
            self.last = (free, melt, own);
            let (escape, angle) = ((2.0 * G * m / touch).sqrt(), (d.cross(v).norm() / (d.norm() * v.norm())).min(1.0).asin().to_degrees());
            if let Some(f) = self.log.as_mut() { writeln!(f, "{year:.1},{big:.5},{small:.5},{:.0},{escape:.0},{angle:.1},{},{:.5},{:.5},{free:.4},{melt:.4}", v.norm(), got.len(), one(&got, 0), one(&got, 1)).unwrap(); f.flush().unwrap(); }
            return made(&got);
        }
        // Not touching, but near enough for the pull across them to tell: worked
        // out all the same, by the same solver, from the same laws.
        self.passes += 1;
        let fast = 0.5 * v.norm2();
        let was = fast - G * m / d.norm();
        if crumb(p, q) {
            if let Some(f) = self.near_log.as_mut() { writeln!(f, "{year:.1},{big:.5},{small:.5},{:.0},{:.3},{:.4},{:.4},2,{big:.5},{small:.5},NaN,NaN", v.norm(), d.norm() / touch, was / fast, was / fast).unwrap(); f.flush().unwrap(); }
            self.last = (f64::NAN, f64::NAN, vec![1.0, 0.0]);
            return None;
        }
        let (got, free, melt, own) = ask(self.solver.as_ref()?, p, q, self.floor).expect("no answer from the rock solver");
        let now = if got.len() == 2 { 0.5 * (got[1].2 - got[0].2).norm2() - G * m / (got[1].1 - got[0].1).norm() } else { f64::NAN };
        if let Some(f) = self.near_log.as_mut() { writeln!(f, "{year:.1},{big:.5},{small:.5},{:.0},{:.3},{:.4},{:.4},{},{:.5},{:.5},{free:.4},{melt:.4}", v.norm(), d.norm() / touch, was / fast, now / fast, got.len(), one(&got, 0), one(&got, 1)).unwrap(); f.flush().unwrap(); }
        if got.len() == 2 && (got[0].0 / EARTH - big).abs() < 1e-3 * m / EARTH && (now - was).abs() < UNSURE * fast { self.last = (free, melt, vec![1.0, 0.0]); return None }
        self.last = (free, melt, own);
        self.marked += 1;
        made(&got)
    }
    fn after(&mut self, x: &Meeting, left: &[Moving]) {
        let Some(f) = self.all.as_mut() else { return };
        let (free, melt, own) = &self.last;
        write!(f, "{},{:.3},{free:.5},{melt:.5},{}", self.hits + self.passes, x.time / YEAR, x.line(left)).unwrap();
        for k in own { write!(f, ",{k:.4}").unwrap(); }
        writeln!(f).unwrap(); f.flush().unwrap();
    }
}

/// The record of all meetings: what was written after the save gone on from is
/// cut off, by the number each line begins with.
fn meetings(path: &str, kept: u64) -> Log {
    let text = std::fs::read_to_string(path).unwrap_or_default();
    let good = |l: &&str| l.ends_with('\n') && (l.starts_with("number") || l.split(',').next().and_then(|n| n.parse::<u64>().ok()).is_some_and(|n| n <= kept));
    let len: usize = text.split_inclusive('\n').take_while(good).map(str::len).sum();
    let mut f = append_from(path.as_ref(), len as u64).unwrap_or_else(|e| panic!("{path}: {e}"));
    if len == 0 { writeln!(f, "number,year,got_away,melted,{},left_...,of_a_in_each", Meeting::HEAD).unwrap(); }
    Some(std::io::BufWriter::new(f))
}

/// The run as it is kept.
struct Run { orbits: Orbits, made: Vec<f64>, e0: f64, l0: Vec3, next: f64, said: f64, hits: u64, passes: u64, marked: u64, gone: u64, sizes: [u64; 3] }

impl Kept for Run {
    const KIND: &'static str = "planet_disc 2";
    fn put(&self, w: &mut wire::Writer) {
        self.orbits.put(w);
        w.seq(self.made.len());
        for x in &self.made { w.f64(*x); }
        for x in [self.e0, self.next, self.said] { w.f64(x); }
        w.vec3(self.l0);
        for x in [self.hits, self.passes, self.marked, self.gone] { w.u64(x); }
        for x in self.sizes { w.u64(x); }
    }
    fn get(r: &mut wire::Reader) -> wire::Result<Run> {
        let orbits = Orbits::get(r)?;
        let made = (0..r.seq("what a disc was made from", 8)?).map(|_| r.f64()).collect::<wire::Result<_>>()?;
        let (e0, next, said, l0) = (r.f64()?, r.f64()?, r.f64()?, r.vec3()?);
        let (hits, passes, marked, gone) = (r.u64()?, r.u64()?, r.u64()?, r.u64()?);
        Ok(Run { orbits, made, e0, l0, next, said, hits, passes, marked, gone, sizes: [r.u64()?, r.u64()?, r.u64()?] })
    }
}

/// The disc to begin with.
fn disc(n: usize, earths: f64) -> Orbits {
    let mut s = (env("SEED", 7.0) as u64).wrapping_mul(0x9E3779B97F4A7C15) | 1;
    let mut rnd = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 };
    let m = earths * EARTH / n as f64;
    let mut b = vec![Body { mass: STAR, radius: 7e8, ..Default::default() }];
    for _ in 0..n {
        let r = (env("INNER", 0.7) + (env("OUTER", 1.5) - env("INNER", 0.7)) * rnd()) * AU;
        let turn = rnd() * std::f64::consts::TAU;
        let mut j = || (rnd() + rnd() + rnd() - 1.5) * 0.01;
        let (a, c, d, z) = (j(), j(), j(), j());
        let (co, si) = (turn.cos(), turn.sin());
        b.push(Body { mass: m, radius: size(m), pos: v3(r * co, r * si, r * z), vel: v3(-si * (1.0 + a) + co * c, co * (1.0 + a) + si * c, d).scale((G * STAR / r).sqrt()), ..Default::default() });
    }
    Orbits::of(&b, Some(env("DAYS", 4.0) * DAY)).expect("a star that outweighs its disc")
}

pub fn main() {
    let (n, earths, years) = (env("COUNT", 200.0) as usize, env("EARTHS", 2.5), env("YEARS", 1e6));
    // What the disc was made from: a kept run goes on only with the same.
    let made = vec![n as f64, earths, env("INNER", 0.7), env("OUTER", 1.5), env("SEED", 7.0), env("FLOOR", 0.2)];
    let keep = std::env::var("SAVE").ok().map(std::path::PathBuf::from);
    let kept = keep.as_ref().and_then(|f| Run::go_on(f).unwrap_or_else(|e| panic!("{}: {e}", f.display())));
    let goes_on = kept.is_some();
    let mut run = kept.unwrap_or_else(|| {
        let orbits = disc(n, earths);
        Run { e0: orbits.energy(), l0: orbits.spin(), orbits, made: made.clone(), next: 0.0, said: 0.0, hits: 0, passes: 0, marked: 0, gone: 0, sizes: [0; 3] }
    });
    assert!(run.made == made, "the kept run was made from other COUNT EARTHS INNER OUTER SEED FLOOR: {:?}, not {made:?}", run.made);
    let days = env("DAYS", run.orbits.dt / DAY);
    if days * DAY != run.orbits.dt { run.orbits.stride(days * DAY); }
    if goes_on { println!("going on from {:.0} yr", run.orbits.time() / YEAR); }
    let sizes = run.sizes;
    let file = |k: &str, i: usize| -> Log { std::env::var(k).ok().map(|f| std::io::BufWriter::new(append_from(f.as_ref(), sizes[i]).unwrap_or_else(|e| panic!("{f}: {e}")))) };
    let mut out = file("OUT", 0);
    let mut hits = Hits { solver: std::env::var("SOLVER").ok(), floor: env("FLOOR", 0.2) * earths * EARTH / n as f64, hits: run.hits, passes: run.passes, marked: run.marked, log: file("HITS", 1), near_log: file("PASSES", 2),
        all: std::env::var("MEETINGS").ok().and_then(|f| meetings(&f, run.hits + run.passes)), last: (0.0, 0.0, vec![]) };
    let (frames, began, limit) = (env("FRAMES", 1500.0), std::time::Instant::now(), env("MINUTES", 1e9) * 60.0);
    let every = env("SAVE_EVERY", 5.0);
    let mut saved = began;
    loop {
        let (o, t) = (&run.orbits, run.orbits.time() / YEAR);
        // Every step: a moon falling in is a minute of the rock solver a pass.
        let last = t >= years || began.elapsed().as_secs_f64() > limit;
        if t >= run.next {
            if let Some(f) = out.as_mut() {
                f.write_all(&(t as f32).to_le_bytes()).unwrap();
                f.write_all(&(o.bodies.len() as u32).to_le_bytes()).unwrap();
                for x in &o.bodies { let r = x.pos.scale(1.0 / AU); for q in [r.x, r.y, r.z, x.vel.x, x.vel.y, x.vel.z, x.mass / EARTH] { f.write_all(&(q as f32).to_le_bytes()).unwrap(); } }
            }
            run.next += if t < 10.0 { 0.05 } else { years / frames };
        }
        if t >= run.said || last {
            let mut ms: Vec<f64> = o.bodies.iter().map(|x| x.mass / EARTH).collect();
            ms.sort_by(|a, b| b.total_cmp(a));
            println!("{t:>9.0} yr  rocks {:>4}  biggest {:.3?}  hits {}  near misses {}, {} left a mark  lost {}  energy {:+.1e}  spin {:+.1e}  fine steps {}  {:.0?}", ms.len(), &ms[..ms.len().min(4)], hits.hits, hits.passes, hits.marked, run.gone, (o.energy() - o.booked - run.e0) / run.e0, (o.spin() - run.l0).norm() / run.l0.norm(), o.fine, began.elapsed());
            if t >= run.said { run.said += years / 20.0; }
        }
        if let Some(f) = &keep { if last || saved.elapsed().as_secs_f64() > 60.0 * every {
            // The record first, so that what is kept never tells of more than is there.
            let size = |f: &mut Log| f.as_mut().map_or(0, |f| { f.flush().unwrap(); f.get_ref().sync_all().unwrap(); f.get_ref().metadata().unwrap().len() });
            run.sizes = [size(&mut out), size(&mut hits.log), size(&mut hits.near_log)];
            (run.hits, run.passes, run.marked) = (hits.hits, hits.passes, hits.marked);
            run.keep(f).unwrap();
            saved = std::time::Instant::now();
        } }
        if last { break; }
        run.orbits.step(&mut hits);
        // Into the star, or away for good: nearer than 0.1 AU the long step is
        // too long to follow it.
        run.gone += run.orbits.drop_where(|x| !(x.pos.norm() > 0.1 * AU && x.pos.norm() < 30.0 * AU)) as u64;
    }
}
