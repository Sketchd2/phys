//! EXPERIMENT: rocks at their real sizes circling a star, stepped finely only
//! where two of them are close.
//!
//! Each rock coasts round the star on its exact orbit, a big step at a time,
//! and every other rock's pull is given between coasts. Rocks near each other
//! are taken out and stepped by how fast that meeting is changing, down to
//! seconds. (Chambers 1999's hybrid: nothing is dropped, a close pair's pull is
//! handed over smoothly from the big step to the small ones.)
//!
//! With `SOLVER` (the built `planet_hit`) each meeting is worked out there and
//! its pieces carry on here; without it **a meeting is taken as a merger**.
//! Taken as given either way: rocks meet cold, round and not spinning, and a
//! near miss's or hit's few hours pass at once. `FLOOR` is the smallest rock made, as a part
//! of a starting rock (0.2); `HITS` writes down each hit and what came of it, and
//! `PASSES` each near miss (how near is worked out: `marks_within`).
//!
//! `COUNT EARTHS INNER OUTER YEARS DAYS SEED FRAMES OUT HITS PASSES MINUTES
//! BITS HITHOURS`
use phys::math::{v3, Vec3};
use phys::units::G;
use std::io::Write;

const AU: f64 = 1.495978707e11;
const DAY: f64 = 86400.0;
const YEAR: f64 = 3.15576e7;
const STAR: f64 = 1.989e30;
const EARTH: f64 = 5.972e24;
/// Silica's, as the engine derives it (`eos.rs`).
const ROCK: f64 = 2644.0;
const GM: f64 = G * STAR;

#[derive(Clone, Copy)]
struct Rock { q: Vec3, v: Vec3, m: f64, r: f64, reach: f64, id: u64 }

fn env(k: &str, d: f64) -> f64 { std::env::var(k).ok().and_then(|p| p.parse().ok()).unwrap_or(d) }
fn size(m: f64) -> f64 { (0.75 * m / (std::f64::consts::PI * ROCK)).cbrt() }

/// Along an orbit round the star, exactly.
fn coast(q: &mut Vec3, v: &mut Vec3, dt: f64) { along(GM, q, v, dt) }

/// Along an orbit round whatever pulls by `gm`, by universal variables.
fn along(gm: f64, q: &mut Vec3, v: &mut Vec3, dt: f64) {
    let (r0, v2, u) = (q.norm(), v.norm2(), q.dot(*v));
    let b = 2.0 * gm / r0 - v2;
    let mut s = dt / r0;
    let (mut g1, mut g2, mut g3, mut r) = (0.0, 0.0, 0.0, r0);
    for _ in 0..50 {
        let x = b * s * s;
        let (c2, c3) = if x.abs() < 1e-3 {
            (0.5 - x / 24.0 + x * x / 720.0, 1.0 / 6.0 - x / 120.0 + x * x / 5040.0)
        } else if x > 0.0 { let k = x.sqrt(); ((1.0 - k.cos()) / x, (k - k.sin()) / (x * k)) }
        else { let k = (-x).sqrt(); ((1.0 - k.cosh()) / x, (k.sinh() - k) / (-x * k)) };
        g2 = s * s * c2; g3 = s * s * s * c3; g1 = s - b * g3;
        let g0 = 1.0 - b * g2;
        let f = r0 * g1 + u * g2 + gm * g3 - dt;
        r = r0 * g0 + u * g1 + gm * g2;
        let ds = -f / r;
        s += ds;
        if ds.abs() < 1e-14 * s.abs() { break; }
    }
    let (f, g) = (1.0 - gm * g2 / r0, dt - gm * g3);
    let (df, dg) = (-gm * g1 / (r0 * r), 1.0 - gm * g2 / r);
    let (a, c) = (q.scale(f) + v.scale(g), q.scale(df) + v.scale(dg));
    *q = a; *v = c;
}

/// How much of a pair's pull the big step carries, and its slope.
fn share(d: f64, reach: f64) -> (f64, f64) {
    let y = (d / reach - 0.1) / 0.9;
    if y >= 1.0 { return (1.0, 0.0) }
    if y <= 0.0 { return (0.0, 0.0) }
    let z = 2.0 * y * y - 2.0 * y + 1.0;
    (y * y / z, (2.0 * y * z - y * y * (4.0 * y - 2.0)) / (z * z) / (0.9 * reach))
}

fn far_kick(b: &mut [Rock], h: f64) {
    let n = b.len();
    let mut a = vec![Vec3::ZERO; n];
    for i in 0..n { for j in i + 1..n {
        let d = b[j].q - b[i].q;
        let r2 = d.norm2();
        let reach = b[i].reach.max(b[j].reach);
        let r = r2.sqrt();
        let mut w = G / (r2 * r);
        if r < reach { let (k, s) = share(r, reach); w = G * (k / r2 - s / r) / r; }
        a[i] += d.scale(w * b[j].m);
        a[j] -= d.scale(w * b[i].m);
    } }
    for (x, a) in b.iter_mut().zip(a) { x.v += a.scale(h); }
}

/// The pulls inside a group.
fn near_pull(b: &[Rock], g: &[usize]) -> Vec<Vec3> {
    let mut a = vec![Vec3::ZERO; g.len()];
    for x in 0..g.len() { for y in x + 1..g.len() {
        let (p, q) = (&b[g[x]], &b[g[y]]);
        if p.m <= 0.0 || q.m <= 0.0 { continue; }
        let d = q.q - p.q;
        let r = d.norm();
        let reach = p.reach.max(q.reach);
        if r >= reach { continue; }
        let (k, s) = share(r, reach);
        let w = G * ((1.0 - k) / (r * r) + s / r) / r;
        a[x] += d.scale(w * q.m);
        a[y] -= d.scale(w * p.m);
    } }
    a
}

/// The next small step: a part of the time the quickest pair takes to change,
/// as it will be at the step's middle, from places and speeds at one moment.
/// It must come out the same run backwards, or a stretched orbit is rounded off
/// within decades. The times to pass and to fall are blended because a switch
/// between them, equal on a round orbit, does that too.
fn pace(b: &[Rock], g: &[usize]) -> f64 {
    let (mut h, mut turn) = (f64::INFINITY, 0.0);
    for x in 0..g.len() { for y in x + 1..g.len() {
        let (p, q) = (&b[g[x]], &b[g[y]]);
        if p.m <= 0.0 || q.m <= 0.0 { continue; }
        let (d, u, gm) = (q.q - p.q, q.v - p.v, G * (p.m + q.m));
        let r2 = d.norm2();
        let (pass, fall) = (u.norm2() / r2, gm / (r2 * r2.sqrt()));
        let time = 1.0 / (pass + fall).sqrt();
        if time < h { h = time; turn = 0.5 * time.powi(3) * d.dot(u) / r2 * (2.0 * pass + 5.0 * fall); }
    } }
    (0.05 * h / (1.0 - 0.025 * turn).max(0.5)).max(1.0)
}

/// How near two rocks must pass for the pull across either to leave a mark.
///
/// The pull across a rock stretches it by about 3 (M/m) (r/d)^3 of what its own
/// weight holds it together with, and crushed rock gives when it is sheared by
/// `BEARS` of that. A quarter of it is taken, since a rock bears least where
/// its weight presses least; the rock solver finds nothing at that distance.
fn marks_within(p: &Rock, q: &Rock) -> f64 {
    let one = |p: &Rock, q: &Rock| p.r * (12.0 * q.m / (BEARS * p.m)).cbrt();
    one(p, q).max(one(q, p)).max(p.r + q.r)
}
/// `neighbourhood::friction` of a bonded solid: 1/(3 sqrt 3).
const BEARS: f64 = 0.19245008972987526;
/// The rock solver's own error in a pass's energy, of its speed squared over
/// two: measured, 6e-4 at 400 bits where the pass is too far to leave a mark.
const UNSURE: f64 = 2e-3;

/// Two rocks bound close together with no other near: along their exact orbit
/// about each other, and their middle round the star. The star's pull across
/// so small an orbit is left out (under 1e-3 of their own). False if they will
/// touch, or are not such a pair.
fn waltz(b: &mut [Rock], g: &[usize], dt: f64, clear: impl Fn(&Rock, &Rock, f64, f64) -> bool) -> bool {
    let &[i, j] = g else { return false };
    let (p, q) = (b[i], b[j]);
    let (m, d, u) = (p.m + q.m, q.q - p.q, q.v - p.v);
    let gm = G * m;
    let w = 0.5 * u.norm2() - gm / d.norm();
    if w >= 0.0 { return false }
    let a = -0.5 * gm / w;
    let e = (1.0 - d.cross(u).norm2() / (gm * a)).max(0.0).sqrt();
    if a * (1.0 + e) > 0.025 * p.reach.max(q.reach) || a * (1.0 - e) <= p.r + q.r || !clear(&p, &q, a * (1.0 - e), (gm / a * (1.0 + e) / (1.0 - e)).sqrt()) { return false }
    let (mut mq, mut mv) = (p.q + d.scale(q.m / m), p.v + u.scale(q.m / m));
    coast(&mut mq, &mut mv, dt);
    let (mut d, mut u) = (d, u);
    along(gm, &mut d, &mut u, dt % (std::f64::consts::TAU * (a.powi(3) / gm).sqrt()));
    b[i].q = mq - d.scale(q.m / m); b[i].v = mv - u.scale(q.m / m);
    b[j].q = mq + d.scale(p.m / m); b[j].v = mv + u.scale(p.m / m);
    true
}

/// Ask the rock solver. Pieces come back about the pair's centre of mass, in
/// the disc's own directions.
fn ask(solver: &str, p: &Rock, q: &Rock, floor: f64) -> Option<(Vec<(f64, Vec3, Vec3)>, f64, f64)> {
    let (a, b) = if p.m >= q.m { (p, q) } else { (q, p) };
    let (d, v) = (b.q - a.q, b.v - a.v);
    let x = v.scale(-1.0 / v.norm());
    let side = d - x.scale(d.dot(x));
    let y = if side.norm() > 1e-9 * d.norm() { side.scale(1.0 / side.norm()) } else { let k = x.cross(v3(0.0, 0.0, 1.0)); k.scale(1.0 / k.norm()) };
    let z = x.cross(y);
    let m = a.m + b.m;
    let (touch, near) = (a.r + b.r, d.norm().max(a.r + b.r));
    // At least 60 bits in the smaller, as far as can be paid for.
    let count = (60.0 * m / b.m).clamp(env("BITS", 800.0), 3000.0);
    let out = std::process::Command::new(solver)
        .env("MASS1", format!("{:e}", a.m / EARTH)).env("MASS2", format!("{:e}", b.m / EARTH))
        .env("SPEED", v.norm().to_string()).env("ANGLE", side.norm().atan2(d.dot(x)).to_degrees().to_string())
        .env("NEAR", (near / touch).to_string()).env("FROM", (1.5 * marks_within(p, q).max(near) / touch).to_string())
        .env("COUNT", count.to_string()).env("HOURS", env("HITHOURS", 8.0).to_string()).env("FLOOR", format!("{floor:e}"))
        .env_remove("OUT").env_remove("MINUTES").env_remove("SHAPE").env_remove("T0").env_remove("COOL").env_remove("DEPTH").env_remove("WEIGHT").env_remove("FRAMES")
        .output().ok()?;
    let text = String::from_utf8_lossy(&out.stdout).into_owned();
    let line = |l: &str| l.split_whitespace().skip(1).map(|x| x.parse::<f64>().unwrap()).collect::<Vec<_>>();
    let mut got = vec![]; let (mut free, mut melt) = (0.0, 0.0);
    for l in text.lines() {
        if l.starts_with("PIECE") { let n = line(l); let turn = |i: usize| x.scale(n[i]) + y.scale(n[i + 1]) + z.scale(n[i + 2]); got.push((n[0], turn(1), turn(4))); }
        if l.starts_with("FREE") { free = line(l)[0] / m; }
        if l.starts_with("MELT") { melt = line(l)[0]; }
    }
    if !out.status.success() || got.is_empty() { eprintln!("the rock solver failed: {}", String::from_utf8_lossy(&out.stderr)); return None; }
    // The bits do not add to the two rocks' mass exactly; the pieces do.
    let sum: f64 = got.iter().map(|g| g.0).sum();
    for g in got.iter_mut() { g.0 *= m / sum; }
    let (mp, mv) = got.iter().fold((Vec3::ZERO, Vec3::ZERO), |s, g| (s.0 + g.1.scale(g.0 / m), s.1 + g.2.scale(g.0 / m)));
    for g in got.iter_mut() { g.1 -= mp; g.2 -= mv; }
    Some((got, free, melt))
}

struct Hit { t: f64, big: f64, small: f64, speed: f64, escape: f64, angle: f64 }

fn energy(b: &[Rock]) -> f64 {
    let p = b.iter().fold(Vec3::ZERO, |a, x| a + x.v.scale(x.m));
    let mut e = 0.5 * p.norm2() / STAR;
    for i in 0..b.len() {
        e += 0.5 * b[i].m * b[i].v.norm2() - GM * b[i].m / b[i].q.norm();
        for j in i + 1..b.len() { e -= G * b[i].m * b[j].m / (b[i].q - b[j].q).norm(); }
    }
    e
}
fn spin(b: &[Rock]) -> Vec3 { b.iter().fold(Vec3::ZERO, |a, x| a + x.q.cross(x.v).scale(x.m)) }
fn reach_of(m: f64, q: Vec3) -> f64 { 4.0 * q.norm() * (m / (3.0 * STAR)).cbrt() }

/// Passes the rock solver found to leave no mark: the two rocks, how near, and
/// how fast. It holds for the same two no nearer and no slower.
type Bare = std::collections::HashMap<(u64, u64), (f64, f64)>;
fn known(bare: &Bare, p: &Rock, q: &Rock, near: f64, fast: f64) -> bool { bare.get(&(p.id.min(q.id), p.id.max(q.id))).is_some_and(|x| near > 0.99 * x.0 && fast > 0.99 * x.1) }

fn main() {
    let mut bare = Bare::new();
    let (mut ids, mut passes, mut marked) = (0u64, 0u64, 0u64);
    let solver = std::env::var("SOLVER").ok();
    let (n, earths, years, dt) = (env("COUNT", 200.0) as usize, env("EARTHS", 2.5), env("YEARS", 1e6), env("DAYS", 8.0) * DAY);
    let mut s = (env("SEED", 7.0) as u64).wrapping_mul(0x9E3779B97F4A7C15) | 1;
    let mut rnd = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 };
    let m = earths * EARTH / n as f64;
    let mut b: Vec<Rock> = (0..n).map(|_| {
        let r = (env("INNER", 0.7) + (env("OUTER", 1.5) - env("INNER", 0.7)) * rnd()) * AU;
        let turn = rnd() * std::f64::consts::TAU;
        let mut j = || (rnd() + rnd() + rnd() - 1.5) * 0.01;
        let (a, c, d, z) = (j(), j(), j(), j());
        let (co, si) = (turn.cos(), turn.sin());
        let q = v3(r * co, r * si, r * z);
        Rock { q, v: v3(-si * (1.0 + a) + co * c, co * (1.0 + a) + si * c, d).scale((GM / r).sqrt()), m, r: size(m), reach: reach_of(m, q), id: { ids += 1; ids } }
    }).collect();
    // Velocities are the centre of mass's own; places are from the star.
    let p = b.iter().fold(Vec3::ZERO, |a, x| a + x.v.scale(x.m)).scale(1.0 / (STAR + earths * EARTH));
    for x in b.iter_mut() { x.v -= p; }
    let (e0, l0) = (energy(&b), spin(&b));
    let mut booked = 0.0;
    let mut hits: Vec<Hit> = Vec::new();
    let mut gone = 0;
    let file = |k: &str| std::env::var(k).ok().map(|f| std::io::BufWriter::new(std::fs::File::create(f).unwrap()));
    let (mut out, mut log, mut near_log) = (file("OUT"), file("HITS"), file("PASSES"));
    let frames = env("FRAMES", 1500.0);
    let (mut next, mut said, began, limit) = (0.0, 0.0, std::time::Instant::now(), env("MINUTES", 1e9) * 60.0);
    let (mut fine, mut finest) = (0u64, f64::INFINITY);
    let steps = (years * YEAR / dt) as u64;
    for k in 0..=steps {
        let t = k as f64 * dt / YEAR;
        let last = k == steps || (k % 1024 == 0 && began.elapsed().as_secs_f64() > limit);
        if t >= next {
            if let Some(f) = out.as_mut() {
                f.write_all(&(t as f32).to_le_bytes()).unwrap();
                f.write_all(&(b.len() as u32).to_le_bytes()).unwrap();
                for x in &b { let r = x.q.scale(1.0 / AU); for q in [r.x, r.y, r.z, x.v.x, x.v.y, x.v.z, x.m / EARTH] { f.write_all(&(q as f32).to_le_bytes()).unwrap(); } }
            }
            next += if t < 10.0 { 0.05 } else { years / frames };
        }
        if t >= said || last {
            let mut ms: Vec<f64> = b.iter().map(|x| x.m / EARTH).collect();
            ms.sort_by(|a, b| b.total_cmp(a));
            println!("{t:>9.0} yr  rocks {:>4}  biggest {:.3?}  hits {}  near misses {passes}, {marked} left a mark  lost {gone}  energy {:+.1e}  spin {:+.1e}  fine steps {fine}, shortest {finest:.0} s  {:.0?}", b.len(), &ms[..ms.len().min(4)], hits.len(), (energy(&b) - booked - e0) / e0, (spin(&b) - l0).norm() / l0.norm(), began.elapsed());
            said += years / 20.0;
        }
        if last { break; }
        far_kick(&mut b, 0.5 * dt);
        let jump = |b: &mut [Rock]| { let p = b.iter().fold(Vec3::ZERO, |a, x| a + x.v.scale(x.m / STAR)).scale(0.5 * dt); for x in b.iter_mut() { x.q += p; } };
        jump(&mut b);
        let start = b.clone();
        for x in b.iter_mut() { coast(&mut x.q, &mut x.v, dt); }
        // Who comes near whom in this step, grouped.
        let len = b.len();
        let mut group: Vec<usize> = (0..len).collect();
        fn top(g: &mut [usize], mut i: usize) -> usize { while g[i] != i { g[i] = g[g[i]]; i = g[i]; } i }
        for i in 0..len { for j in i + 1..len {
            let reach = start[i].reach.max(start[j].reach);
            let (d0, d1) = (start[j].q - start[i].q, b[j].q - b[i].q);
            let along = d1 - d0;
            let l2 = along.norm2();
            let at = if l2 > 0.0 { (-d0.dot(along) / l2).clamp(0.0, 1.0) } else { 0.0 };
            // The bend of two paths apart, over a step, with room to spare.
            if (d0 + along.scale(at)).norm2() < (1.1 * reach).powi(2) {
                let (x, y) = (top(&mut group, i), top(&mut group, j));
                group[x.max(y)] = x.min(y);
            }
        } }
        let mut sets: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
        for i in 0..len { let g = top(&mut group, i); sets.entry(g).or_default().push(i); }
        for mut g in sets.into_values().filter(|g| g.len() > 1) {
            for &i in &g { b[i] = start[i]; }
            if waltz(&mut b, &g, dt, |p, q, near, fast| solver.is_none() || near > marks_within(p, q) || known(&bare, p, q, near, fast)) { continue; }
            let mut done = 0.0;
            let mut a = near_pull(&b, &g);
            while done < dt {
                let step = pace(&b, &g).min(dt - done);
                let closing: Vec<bool> = if solver.is_some() { g.iter().flat_map(|&i| g.iter().map(move |&j| (i, j))).map(|(i, j)| (b[j].q - b[i].q).dot(b[j].v - b[i].v) < 0.0).collect() } else { vec![] };
                let width = g.len();
                for (k, &i) in g.iter().enumerate() { b[i].v += a[k].scale(0.5 * step); }
                for &i in &g { if b[i].m > 0.0 { let mut x = b[i]; coast(&mut x.q, &mut x.v, step); b[i] = x; } }
                fine += 1;
                finest = finest.min(step);
                done += step;
                a = near_pull(&b, &g);
                for (k, &i) in g.iter().enumerate() { b[i].v += a[k].scale(0.5 * step); }
                let mut met = false;
                for x in 0..g.len() { for y in x + 1..g.len() {
                    let (i, j) = (g[x], g[y]);
                    if b[i].m <= 0.0 || b[j].m <= 0.0 { continue; }
                    let (p, q) = (b[i], b[j]);
                    let (d, v) = (q.q - p.q, q.v - p.v);
                    if d.norm() >= p.r + q.r {
                        // Not touching. At their closest, and near enough for
                        // the pull across them to tell, it is worked out all
                        // the same: by the same solver, from the same laws.
                        let Some(s) = &solver else { continue };
                        if y >= width || !closing[x * width + y] || d.dot(v) < 0.0 || d.norm() >= marks_within(&p, &q) || known(&bare, &p, &q, d.norm(), v.norm()) { continue; }
                        passes += 1;
                        let (m, fast) = (p.m + q.m, 0.5 * v.norm2());
                        let was = fast - G * m / d.norm();
                        let (got, free, melt) = ask(s, &p, &q, env("FLOOR", 0.2) * earths * EARTH / n as f64).expect("no answer from the rock solver");
                        let now = if got.len() == 2 { 0.5 * (got[1].2 - got[0].2).norm2() - G * m / (got[1].1 - got[0].1).norm() } else { f64::NAN };
                        let same = got.len() == 2 && (got[0].0 - p.m.max(q.m)).abs() < 1e-3 * m && (now - was).abs() < UNSURE * fast;
                        if let Some(f) = near_log.as_mut() { writeln!(f, "{:.1},{:.5},{:.5},{:.0},{:.3},{:.4},{:.4},{},{:.5},{:.5},{:.4},{:.4}", t + done / YEAR, p.m.max(q.m) / EARTH, p.m.min(q.m) / EARTH, v.norm(), d.norm() / (p.r + q.r), was / fast, now / fast, got.len(), got[0].0 / EARTH, got.get(1).map_or(0.0, |g| g.0 / EARTH), free, melt).unwrap(); f.flush().unwrap(); }
                        if same { bare.insert((p.id.min(q.id), p.id.max(q.id)), (d.norm(), v.norm())); continue; }
                        marked += 1;
                        let before = energy(&b.iter().filter(|x| x.m > 0.0).copied().collect::<Vec<_>>());
                        let (mq, mv) = ((p.q.scale(p.m) + q.q.scale(q.m)).scale(1.0 / m), (p.v.scale(p.m) + q.v.scale(q.m)).scale(1.0 / m));
                        let mut rock = |g: &(f64, Vec3, Vec3)| Rock { q: mq + g.1, v: mv + g.2, m: g.0, r: size(g.0), reach: reach_of(g.0, mq), id: { ids += 1; ids } };
                        b[i] = rock(&got[0]);
                        b[j].m = 0.0;
                        if let Some(k) = got.get(1) { b[j] = rock(k); }
                        for k in got.iter().skip(2) { b.push(rock(k)); g.push(b.len() - 1); }
                        booked += energy(&b.iter().filter(|x| x.m > 0.0).copied().collect::<Vec<_>>()) - before;
                        met = true;
                        continue;
                    }
                    let m = p.m + q.m;
                    let before = energy(&b.iter().filter(|x| x.m > 0.0).copied().collect::<Vec<_>>());
                    let hit = Hit { t: t + done / YEAR, big: p.m.max(q.m) / EARTH, small: p.m.min(q.m) / EARTH, speed: v.norm(), escape: (2.0 * G * m / (p.r + q.r)).sqrt(), angle: (d.cross(v).norm() / (d.norm() * v.norm())).min(1.0).asin().to_degrees() };
                    if let Some(f) = log.as_mut() { write!(f, "{:.1},{:.5},{:.5},{:.0},{:.0},{:.1}", hit.t, hit.big, hit.small, hit.speed, hit.escape, hit.angle).unwrap(); }
                    hits.push(hit);
                    let (mq, mv) = ((p.q.scale(p.m) + q.q.scale(q.m)).scale(1.0 / m), (p.v.scale(p.m) + q.v.scale(q.m)).scale(1.0 / m));
                    let floor = env("FLOOR", 0.2) * earths * EARTH / n as f64;
                    let (got, free, melt) = match &solver { Some(s) => ask(s, &p, &q, floor).expect("no answer from the rock solver"), None => (vec![(m, Vec3::ZERO, Vec3::ZERO)], 0.0, 0.0) };
                    if let Some(f) = log.as_mut() { writeln!(f, ",{},{:.5},{:.5},{:.4},{:.4}", got.len(), got[0].0 / EARTH, got.get(1).map_or(0.0, |g| g.0 / EARTH), free, melt).unwrap(); f.flush().unwrap(); }
                    let mut rock = |g: &(f64, Vec3, Vec3)| Rock { q: mq + g.1, v: mv + g.2, m: g.0, r: size(g.0), reach: reach_of(g.0, mq), id: { ids += 1; ids } };
                    b[i] = rock(&got[0]);
                    b[j].m = 0.0;
                    if let Some(k) = got.get(1) { b[j] = rock(k); }
                    for k in got.iter().skip(2) { b.push(rock(k)); g.push(b.len() - 1); }
                    booked += energy(&b.iter().filter(|x| x.m > 0.0).copied().collect::<Vec<_>>()) - before;
                    met = true;
                } }
                if met { a = near_pull(&b, &g); }
            }
        }
        b.retain(|x| x.m > 0.0);
        jump(&mut b);
        far_kick(&mut b, 0.5 * dt);
        // Into the star, or away for good.
        let was = b.len();
        if b.iter().any(|x| !(x.q.norm() > 0.1 * AU && x.q.norm() < 30.0 * AU)) {
            let before = energy(&b);
            b.retain(|x| x.q.norm() > 0.1 * AU && x.q.norm() < 30.0 * AU);
            booked += energy(&b) - before;
            gone += was - b.len();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pair(e: f64) -> Vec<Rock> {
        let q = v3(0.8 * AU, 0.0, 0.0);
        let v = v3(0.0, (GM / q.norm()).sqrt(), 0.0);
        let (m, k) = (0.2087 * EARTH, 0.0167 * EARTH);
        let a = 1.1 * (size(m) + size(k)) / (1.0 - e);
        let rock = |m: f64, q: Vec3, v: Vec3| Rock { q, v, m, r: size(m), reach: reach_of(m, q), id: 0 };
        let (d, u) = (v3(a * (1.0 - e), 0.0, 0.0), v3(0.0, (G * (m + k) / a * (1.0 + e) / (1.0 - e)).sqrt(), 0.0));
        let part = k / (m + k);
        vec![rock(m, q - d.scale(part), v - u.scale(part)), rock(k, q + d.scale(1.0 - part), v + u.scale(1.0 - part))]
    }
    fn shape(b: &[Rock]) -> (f64, f64) {
        let (d, u, gm) = (b[1].q - b[0].q, b[1].v - b[0].v, G * (b[0].m + b[1].m));
        let a = -0.5 * gm / (0.5 * u.norm2() - gm / d.norm());
        (a, (1.0 - d.cross(u).norm2() / (gm * a)).max(0.0).sqrt())
    }

    /// A stretched orbit stays stretched, in small steps and on the exact path.
    #[test]
    fn a_moon_keeps_its_orbit() {
        for e in [0.1, 0.4, 0.8] {
            for exact in [false, true] {
                let mut b = pair(e);
                let (a0, e0) = shape(&b);
                let (g, dt) = ([0, 1], 4.0 * DAY);
                for _ in 0..(20.0 * YEAR / dt) as usize {
                    if exact { assert!(waltz(&mut b, &g, dt, |_, _, _, _| true)); continue; }
                    let mut done = 0.0;
                    let mut a = near_pull(&b, &g);
                    while done < dt {
                        let step = pace(&b, &g).min(dt - done);
                        for k in 0..2 { b[k].v += a[k].scale(0.5 * step); let mut x = b[k]; coast(&mut x.q, &mut x.v, step); b[k] = x; }
                        done += step;
                        a = near_pull(&b, &g);
                        for k in 0..2 { b[k].v += a[k].scale(0.5 * step); }
                    }
                }
                let (a1, e1) = shape(&b);
                println!("e {e} exact {exact}: size {:+.4}, stretch {e0:.4} -> {e1:.4}", a1 / a0 - 1.0);
                assert!((a1 / a0 - 1.0).abs() < 0.01 && (e1 - e0).abs() < 0.01);
            }
        }
    }
}
