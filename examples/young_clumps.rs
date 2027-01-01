//! Which clumps of dust stick, bounce or break, and into what: thousands of hits, speck by speck (`solvers::specks`).
//!
//! `cargo run --release --example young_clumps -- OUT HOURS [hits of each kind in a round]`
//!
//! Each hit is of two clumps made afresh and thrown along a line drawn evenly over all that touch, so that the mean over hits is what
//! a cloud of them comes to. Rounds are the same in kind and other in draw: stopped after any, what there is is whole.
//! `hits.csv`, a line a hit; speeds are also given as `hit`, the energy of the lighter for each of its own specks, over what parts two.
#[path = "young/common.rs"]
mod common;

use phys::math::{v3, Quat, Vec3};
use phys::rng::{Purpose, Stream};
use phys::solvers::specks::{Face, Specks};

#[derive(Clone, Copy, PartialEq)]
enum Made {
    /// Of two like it, again and again.
    Fluffy,
    /// Speck by speck from every side.
    Closer,
    /// Pressed together: about six touch each.
    Packed,
}

struct Hit { round: usize, made: Made, big: u32, less: u32, size: f64, face: f64, roll: f64, speed: f64 }

fn mid(v: &[Vec3]) -> Vec3 { v.iter().fold(Vec3::ZERO, |m, p| m + *p).scale(1.0 / v.len() as f64) }
fn wide(v: &[Vec3], m: Vec3, r: f64) -> f64 { v.iter().map(|p| (*p - m).norm()).fold(0.0, f64::max) + r }

/// `b` sent at `a` along a line drawn evenly over the widest both are, until two specks are `near`: where `b`'s are, `a`'s middle at nought, and how far off
/// the middle it goes, and the way. Drawn again until it touches.
fn meet(a: &[Vec3], b: &[Vec3], r: f64, near: f64, s: &mut Stream) -> (Vec<Vec3>, Vec3, f64) {
    let (ma, mb) = (mid(a), mid(b));
    let all = wide(a, ma, r) + wide(b, mb, r);
    loop {
        let turn = Quat::from_axis_angle(s.direction(), s.uniform() * std::f64::consts::TAU);
        let way = s.direction();
        let side = { let d = s.direction(); (d - way.scale(d.dot(way))).unit().scale(all * s.uniform().sqrt()) };
        let b: Vec<Vec3> = b.iter().map(|p| turn.rotate(*p - mb) + side - way.scale(all)).collect();
        let mut go = f64::INFINITY;
        for p in a { for q in &b {
            let d = *p - ma - *q;
            let (l, c) = (d.dot(way), d.norm2());
            let in_reach = l * l - c + near * near;
            if in_reach > 0.0 && l - in_reach.sqrt() > 0.0 { go = go.min(l - in_reach.sqrt()); }
        } }
        if go.is_finite() { return (b.iter().map(|p| *p + way.scale(go * (1.0 - 1e-12))).collect(), way, side.norm()); }
    }
}

fn make(made: Made, doubles: u32, size: f64, face: Face, s: &mut Stream) -> Vec<Vec3> {
    let rest = Specks::new(vec![Vec3::ZERO], size, face).rest();
    let n = 1usize << doubles;
    if made == Made::Packed {
        // Drawn to the middle from a loose ball, slowed all the while, then let go.
        let wide = size * (n as f64 / 0.15).cbrt();
        let mut at: Vec<Vec3> = Vec::new();
        while at.len() < n {
            let p = s.in_ball().scale(wide);
            if at.iter().all(|q| (*q - p).norm2() > 4.0 * size * size) { at.push(p); }
        }
        let mut c = Specks::new(at, size, face);
        let dt = c.step();
        // Hard enough to roll and slide them, far too soft to flatten them.
        let pull = 0.05 * c.hold.pull / (c.mass * wide);
        let slow = (pull).sqrt();
        for _ in 0..(12.0 / (slow * dt * 20.0)) as usize {
            for (v, p) in c.vel.iter_mut().zip(&c.pos) { *v = (*v - p.scale(pull * 20.0 * dt)).scale(1.0 - (slow * 20.0 * dt).min(0.5)); }
            c.spin.iter_mut().for_each(|w| *w = w.scale(1.0 - (slow * 20.0 * dt).min(0.5)));
            c.go(20, dt);
        }
        for _ in 0..200 { c.vel.iter_mut().chain(c.spin.iter_mut()).for_each(|v| *v = v.scale(0.8)); c.go(20, dt); }
        // What hangs together of it.
        let (of, count) = c.clumps();
        let big = count.iter().enumerate().max_by_key(|c| c.1).unwrap().0;
        return c.pos.iter().zip(of).filter(|p| p.1 == big).map(|p| *p.0).collect();
    }
    let mut c = vec![Vec3::ZERO];
    while c.len() < n {
        let other = if made == Made::Fluffy { c.clone() } else { vec![Vec3::ZERO] };
        let m = mid(&c);
        let b = meet(&c, &other, size, rest, s).0;
        c = c.iter().map(|p| *p - m).chain(b).collect();
    }
    c
}

fn hit(job: &common::Job, h: &Hit, name: &str) -> Option<String> {
    let began = std::time::Instant::now();
    let key = name.bytes().fold(0xcbf29ce484222325u128, |k, b| (k ^ b as u128).wrapping_mul(0x100000001b3) & u64::MAX as u128);
    let mut s = Stream::at(1, key, h.round as u32, Purpose::Structure);
    let face = Face { energy: h.face, stiffness: 217e9, poisson: 0.3, density: 2644.0, step: h.roll };
    let (a, b) = (make(h.made, h.big, h.size, face, &mut s), make(h.made, h.big - h.less, h.size, face, &mut s));
    let fill = |v: &[Vec3]| { let m = mid(v); v.len() as f64 * (h.size / (v.iter().map(|p| (*p - m).norm2()).sum::<f64>() / v.len() as f64 * 5.0 / 3.0).sqrt().max(h.size)).powi(3) };
    let filled = fill(&a);
    let (there, way, off) = meet(&a, &b, h.size, 2.0 * h.size * 1.0001, &mut s);
    let m = mid(&a);
    let (na, nb) = (a.len(), b.len());
    let all = wide(&a, m, h.size) + wide(&b, mid(&b), h.size);
    let mut c = Specks::new(a.iter().map(|p| *p - m).chain(there).collect(), h.size, face);
    let touched = c.touches();
    for (k, v) in c.vel.iter_mut().enumerate() { *v = way.scale(h.speed * if k < na { -(nb as f64) } else { na as f64 } / (na + nb) as f64); }
    let (dt, moves) = (c.step(), c.motion());
    // Until they would have passed each other twice; or sooner, when nothing more than trembles.
    let steps = (2.0 * all / h.speed / dt).ceil();
    let (mut gone, mut was, mut same) = (0.0, 0, 0);
    let part = (steps / 40.0).clamp(200.0, 20_000.0);
    while gone < steps {
        c.go(part as usize, dt);
        gone += part;
        if job.over() { return None; }
        let now = c.clumps().1.len();
        same = if now == was { same + 1 } else { 0 };
        was = now;
        if same >= 6 && now == 1 && c.motion() < 1e-3 * moves { break; }
    }
    let (of, count) = c.clumps();
    let mut order: Vec<usize> = (0..count.len()).collect();
    order.sort_by_key(|&k| std::cmp::Reverse(count[k]));
    let big = order[0];
    let its: Vec<Vec3> = (0..c.pos.len()).filter(|&i| of[i] == big).map(|i| c.pos[i]).collect();
    let mut lies = [0usize; 16];
    for &k in &order[1..] { lies[count[k].ilog2() as usize] += count[k]; }
    // Of the lighter clump's specks, those now on the largest piece; of the heavier's too.
    let on = |from: usize, to: usize| (from..to).filter(|&i| of[i] == big).count();
    let energy = 0.5 * c.mass * h.speed * h.speed / c.hold.part;
    // How fast the two largest part, of how fast they came: what bounces.
    let back = if order.len() > 1 && count[order[1]] * 4 > nb {
        let v = |k: usize| (0..c.vel.len()).filter(|&i| of[i] == k).fold(Vec3::ZERO, |s, i| s + c.vel[i]).scale(1.0 / count[k] as f64);
        (v(big) - v(order[1])).norm() / h.speed
    } else { 0.0 };
    Some(format!("{},{na},{nb},{:e},{:.3},{:e},{},{energy:.4},{:.3},{filled:.3},{touched},{},{},{},{},{},{},{back:.3},{:.3},{},{:.1}",
        match h.made { Made::Fluffy => "fluffy", Made::Closer => "closer", Made::Packed => "packed" }, h.size, h.face, h.roll, h.speed, off / all,
        c.touches(), count.len(), count[big], order.get(1).map_or(0, |&k| count[k]), on(0, na), on(na, na + nb), fill(&its), lies.map(|l| l.to_string()).join(" "), began.elapsed().as_secs_f64()))
}

fn main() {
    let job = common::Job::new("clumps");
    let rounds: usize = job.rest.first().map_or(40, |r| r.parse().expect("rounds"));
    let (weak, strong, atom) = (1.018, 4.205, 2.35e-10);
    let mut all = Vec::new();
    for round in 0..rounds {
        let first = all.len();
        for made in [Made::Fluffy, Made::Closer, Made::Packed] {
            // The speed that gives each speck of the lighter so many times what parts two, for micrometre specks that hold weakly.
            let mut add = |big: u32, less: u32, size: f64, face: f64, roll: f64, times: &[f64]| {
                let f = Face { energy: face, stiffness: 217e9, poisson: 0.3, density: 2644.0, step: roll };
                let one = Specks::new(vec![Vec3::ZERO], size, f);
                for t in times {
                    let speed = (2.0 * t * one.hold.part / one.mass).sqrt();
                    all.push(Hit { round, made, big, less, size, face, roll, speed: (speed * 1000.0).round() / 1000.0 });
                }
            };
            let times = [0.03, 0.3, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0];
            for less in [0, 2, 4, 6] { add(8, less, 1e-6, weak, atom, &times); }
            // Does size matter?
            for less in [0, 4] { add(10, less, 1e-6, weak, atom, &times[2..]); }
            // Do the specks' own size, how they hold, and how they roll, beyond what they do to what parts two?
            add(8, 2, 1e-7, weak, atom, &times[2..]);
            add(8, 2, 1e-5, weak, atom, &times[2..]);
            add(8, 2, 1e-6, strong, atom, &times[2..]);
            add(8, 2, 1e-6, weak, 10.0 * atom, &times[2..]);
            if round % 4 == 3 { for less in [0, 6] { add(12, less, 1e-6, weak, atom, &[5.0, 20.0, 80.0]); } }
        }
        // The quick ones first.
        all[first..].sort_by(|a: &Hit, b: &Hit| (b.speed / b.size / (1u64 << b.big) as f64).total_cmp(&(a.speed / a.size / (1u64 << a.big) as f64)));
    }
    let name = |h: &Hit| format!("{}-{}-{}-{}-{:e}-{}-{:e}-{}", h.round, h.made as u8, h.big, h.less, h.size, h.face, h.roll, h.speed);
    job.each("hits.csv", "name,made,heavier,lighter,speck_m,face_J_m2,roll_m,speed_m_s,hit,off,filled,touches_before,touches,pieces,biggest,second,of_heavier_on_it,of_lighter_on_it,back,filled_after,in_pieces_of_1_2_4_up,seconds", &all, 0, name, |h| hit(&job, h, &name(h)));
}
