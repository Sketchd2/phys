//! Bodies going round one that outweighs them (`solvers::orbits`).

use phys::math::{v3, Vec3};
use phys::persist::Kept;
use phys::rng::Stream;
use phys::solvers::orbits::*;
use phys::state::Body;
use phys::units::G;

const AU: f64 = 1.495978707e11;
const DAY: f64 = 86400.0;
const YEAR: f64 = 3.15576e7;
const STAR: f64 = 1.989e30;
const EARTH: f64 = 5.972e24;

fn body(mass: f64, radius: f64, pos: Vec3, vel: Vec3) -> Body {
    Body { mass, radius, pos, vel, ..Default::default() }
}

fn ball(m: f64) -> f64 {
    (0.75 * m / (std::f64::consts::PI * 2644.0)).cbrt()
}

/// A star and `n` rocks round it, stirred by `e`.
fn disc(n: usize, m: f64, e: f64, seed: u64) -> Vec<Body> {
    let mut r = Stream::at(seed, 0, 0, phys::rng::Purpose::Positions);
    let mut b = vec![body(STAR, 7e8, Vec3::ZERO, Vec3::ZERO)];
    for _ in 0..n {
        let (a, t) = (r.range(0.7, 1.0) * AU, r.range(0.0, std::f64::consts::TAU));
        let v = (G * STAR / a).sqrt();
        let j = v3(r.normal(), r.normal(), 0.5 * r.normal()).scale(e * v);
        b.push(body(m, ball(m), v3(a * t.cos(), a * t.sin(), 0.5 * e * a * r.normal()), v3(-v * t.sin(), v * t.cos(), 0.0) + j));
    }
    let p = b.iter().fold(Vec3::ZERO, |s, x| s + x.vel.scale(x.mass));
    b[0].vel -= p.scale(1.0 / STAR);
    b
}

#[test]
fn what_outweighs_the_rest_is_measured() {
    assert_eq!(heavy(&disc(5, EARTH, 0.01, 1)), Some(0));
    let mut b = disc(5, EARTH, 0.01, 1);
    b.swap(0, 3);
    assert_eq!(heavy(&b), Some(3));
    let two = vec![body(STAR, 7e8, Vec3::ZERO, Vec3::ZERO), body(0.5 * STAR, 7e8, v3(AU, 0.0, 0.0), Vec3::ZERO)];
    assert_eq!(heavy(&two), None);
    assert!(Orbits::of(&two, None).is_none());
}

/// One body round another is exact, however long the step.
#[test]
fn a_lone_orbit_comes_back_to_where_it_was() {
    for e in [0.0, 0.3, 0.9] {
        let (q, gm) = (AU * (1.0 - e), G * STAR);
        let v = (gm / AU * (1.0 + e) / (1.0 - e)).sqrt();
        let year = std::f64::consts::TAU * (AU.powi(3) / gm).sqrt();
        for cuts in [1u32, 7, 50] {
            let (mut pos, mut vel) = (v3(q, 0.0, 0.0), v3(0.0, v, 0.0));
            for _ in 0..100 * cuts {
                along(gm, &mut pos, &mut vel, year / cuts as f64);
            }
            let off = (pos - v3(q, 0.0, 0.0)).norm() / AU;
            // Rounding alone: a solve 10^4 times stricter is off by as much. The
            // nearer the star it goes, the more of the last digit it feels.
            assert!(off < 1e-10 / (1.0 - e).powi(2), "stretch {e}, {cuts} steps a turn: {off:e} off after 100 turns");
        }
    }
}

/// A body of no weight at its nearest to a star, `a` and `e` its plain orbit's.
fn falling(a: f64, e: f64) -> Vec<Body> {
    let v = (G * STAR / a * (1.0 + e) / (1.0 - e)).sqrt();
    vec![body(STAR, 1.0, Vec3::ZERO, Vec3::ZERO), body(1.0, 1.0, v3(a * (1.0 - e), 0.0, 0.0), v3(0.0, v, 0.0))]
}

/// Which way an orbit's nearest point lies, and how stretched it is.
fn lies(pos: Vec3, vel: Vec3) -> Vec3 {
    vel.cross(pos.cross(vel)).scale(1.0 / (G * STAR)) - pos.scale(1.0 / pos.norm())
}

/// Relativity turns Mercury's orbit by 43 arc seconds a century, and does
/// nothing else to it: not in energy, not in stretch.
#[test]
fn mercury_turns_as_it_does() {
    let (a, e) = (5.7909e10f64, 0.2056);
    let year = std::f64::consts::TAU * (a.powi(3) / (G * STAR)).sqrt();
    let mut o = Orbits::of(&falling(a, e), None).unwrap();
    let (was, first) = (o.energy(), lies(o.bodies[0].pos, o.bodies[0].vel));
    let mut wide = 0.0f64;
    while o.time() < 1000.0 * year {
        o.step(&mut Through);
        wide = wide.max((o.energy() / was - 1.0).abs());
    }
    let last = lies(o.bodies[0].pos, o.bodies[0].vel);
    let turned = first.cross(last).z.atan2(first.dot(last)) / o.time() * 3.15576e9 * 206264.8;
    let known = 6.0 * std::f64::consts::PI * G * STAR / (phys::units::C2 * a * (1.0 - e * e)) / year * 3.15576e9 * 206264.8;
    println!("turned {turned:.3} arc seconds a century against {known:.3}; energy within {wide:.1e}, stretch {:+.1e}", last.norm() - first.norm());
    assert!((turned / known - 1.0).abs() < 2e-3);
    assert!(wide < 1e-9 && (last.norm() - first.norm()).abs() < 1e-6);
}

/// The pieces add up to the textbook's equation of motion: what is between the
/// two is the next order, so it falls with the square of the pull's depth.
#[test]
fn relativity_is_the_textbooks_to_its_first_order() {
    let mut off = Vec::new();
    for deep in [1e-4, 1e-5] {
        let (gm, e) = (G * STAR, 0.4);
        let a = gm / (phys::units::C2 * deep);
        let year = std::f64::consts::TAU * (a.powi(3) / gm).sqrt();
        let b = falling(a, e);
        let (mut q, mut v) = (b[1].pos, b[1].vel);
        let h = 5.0 * year / 100_000.0;
        let pull = |q: Vec3, v: Vec3| {
            let r = q.norm();
            q.scale(-gm / (r * r * r)) + (q.scale(4.0 * gm / r - v.norm2()) + v.scale(4.0 * q.dot(v))).scale(gm / (phys::units::C2 * r * r * r))
        };
        for _ in 0..100_000 {
            let k1 = pull(q, v);
            let (q2, v2) = (q + v.scale(h / 2.0), v + k1.scale(h / 2.0));
            let k2 = pull(q2, v2);
            let (q3, v3) = (q + v2.scale(h / 2.0), v + k2.scale(h / 2.0));
            let k3 = pull(q3, v3);
            let (q4, v4) = (q + v3.scale(h), v + k3.scale(h));
            let k4 = pull(q4, v4);
            q += (v + v2.scale(2.0) + v3.scale(2.0) + v4).scale(h / 6.0);
            v += (k1 + k2.scale(2.0) + k3.scale(2.0) + k4).scale(h / 6.0);
        }
        let mut o = Orbits::of(&b, Some(5.0 * year / 20_000.0)).unwrap();
        for _ in 0..20_000 {
            o.step(&mut Through);
        }
        let mut c = b.clone();
        assert!(o.give(&mut c));
        let (mut plain, mut w) = (b[1].pos, b[1].vel);
        along(gm, &mut plain, &mut w, 5.0 * year);
        let gap = (c[1].pos - c[0].pos - q).norm() / a;
        println!("depth {deep:e}: {gap:.2e} of the orbit apart after 5 turns, relativity's whole part {:.2e}", (plain - q).norm() / a);
        off.push(gap);
    }
    let falls = off[0] / off[1];
    assert!((60.0..160.0).contains(&falls), "falls {falls}, not by the square");
}

/// The energy of a stirred disc wanders by under a millionth, and what may not
/// change at all does not.
#[test]
fn a_stirred_disc_keeps_its_energy_and_its_spin() {
    let b = disc(60, 0.04 * EARTH, 0.1, 3);
    let mut o = Orbits::of(&b, Some(4.0 * DAY)).unwrap();
    let (e, l, mut most) = (o.energy(), o.spin(), 0.0f64);
    while o.time() < 1000.0 * YEAR {
        o.step(&mut Through);
        most = most.max(((o.energy() - e) / e).abs());
    }
    let turned = (o.spin() - l).norm() / l.norm();
    println!("1,000 years: energy off by {most:.1e} at most, spin by {turned:.1e}, small steps {}", o.fine);
    assert!(most < 1e-6 && turned < 1e-12, "{most:e} {turned:e}");
    assert!(o.fine > 0, "nothing ever came near anything, so this tested nothing");
}

/// A disc so full that everybody is in somebody's long step's zone: it holds
/// its energy, and comes back the way it went. A hand-over that is not the same
/// backwards is a small push always the same way.
#[test]
fn a_crowded_disc_runs_the_same_backwards() {
    let b = disc(300, 0.008 * EARTH, 0.01, 5);
    let mut o = Orbits::of(&b, Some(4.0 * DAY)).unwrap();
    let (was, start) = (o.energy(), o.bodies.clone());
    let n = 180;
    let mut off = 0.0f64;
    for _ in 0..n {
        o.step(&mut Through);
        off = off.max((o.energy() / was - 1.0).abs());
    }
    let small = o.fine;
    let far = o.bodies.iter().zip(&start).map(|(x, y)| (x.pos - y.pos).norm()).fold(0.0, f64::max);
    for x in &mut o.bodies {
        x.vel = x.vel.scale(-1.0);
    }
    // Taken up anew the zones would be others: a kept pull is of places alone.
    for _ in 0..n {
        o.step(&mut Through);
    }
    let mut back: Vec<f64> = o.bodies.iter().zip(&start).map(|(x, y)| (x.pos - y.pos).norm()).collect();
    back.sort_by(f64::total_cmp);
    println!("{small} small steps; energy within {off:.1e}; back to within {:.1e} m (half), {:.1e} (all) of {far:.1e}", back[150], back[299]);
    assert!(small > 1000, "nobody came near anybody");
    assert!(off < 1e-8);
    // What passes close multiplies what little the small steps' pace leaves: not
    // halved at all, half are within 6e2 m and all within 9e5; halved to the end,
    // 1 and 6e4.
    assert!(back[150] < 3e4 && back[299] < 1e-4 * AU);
}

/// A disc from Mercury's place to beyond Saturn's, each rock at its own step: as
/// good as one step for all, and the same backwards. Some change step on the way.
#[test]
fn each_at_its_own_pace_is_as_good_as_all_at_one() {
    let mut b = disc(100, 0.04 * EARTH, 0.05, 3);
    let (n, sun) = (b.len(), b[0].mass);
    for (i, x) in b.iter_mut().enumerate().skip(1) {
        let far = 0.4 * AU * 30f64.powf(i as f64 / n as f64) / x.pos.norm();
        x.pos = x.pos * far;
        x.vel = x.vel * (1.0 / far.sqrt());
    }
    assert!(sun > 1e30);
    let run = |clocks: bool, years: f64| {
        let mut o = Orbits::of(&b, None).unwrap();
        if clocks { o.clocks(None); }
        let (e, l, mut most) = (o.energy(), o.spin(), 0.0f64);
        while o.time() < years * YEAR {
            o.step(&mut Through);
            most = most.max((o.energy() / e - 1.0).abs());
        }
        ((o.spin() - l).norm() / l.norm(), most, o)
    };
    let (_, one, _) = run(false, 300.0);
    let (turned, own, o) = run(true, 300.0);
    println!("energy off by {one:.1e} at one step, {own:.1e} each at its own; spin {turned:.1e}; {} small steps, {} changes of step", o.fine, o.moves);
    assert!(turned < 1e-12 && own < 2.0 * one + 1e-9, "{turned:e} {own:e} against {one:e}");
    assert!(o.fine > 0);

    // And back.
    let mut o = Orbits::of(&b, None).unwrap();
    o.clocks(None);
    let start = o.bodies.clone();
    for _ in 0..3 { o.step(&mut Through); }
    let moved = o.moves;
    for x in &mut o.bodies { x.vel = x.vel.scale(-1.0); }
    for _ in 0..3 { o.step(&mut Through); }
    let mut back: Vec<f64> = o.bodies.iter().zip(&start).map(|(x, y)| (x.pos - y.pos).norm() / y.pos.norm()).collect();
    back.sort_by(f64::total_cmp);
    println!("back to within {:.1e} (half), {:.1e} (all) of its distance; {moved} changes", back[n / 2], back[n - 2]);
    assert!(back[n / 2] < 1e-7);
}

/// A moon's stretched orbit stays stretched, near enough to its planet that
/// only small steps or the exact path will do.
#[test]
fn a_moon_keeps_its_orbit() {
    struct Asks;
    impl Meetings for Asks {
        // Asking about every pass keeps it off the exact path.
        fn within(&self, _: &Moving, _: &Moving) -> f64 { f64::INFINITY }
        fn meet(&mut self, _: &Meeting) -> Option<Vec<Piece>> { None }
    }
    for e in [0.1, 0.4, 0.8] {
        for exact in [false, true] {
            let (m, k) = (0.2087 * EARTH, 0.0167 * EARTH);
            let near = 1.1 * (ball(m) + ball(k));
            let a = near / (1.0 - e);
            let v = v3(0.0, (G * STAR / (0.8 * AU)).sqrt(), 0.0);
            let u = v3(0.0, (G * (m + k) / a * (1.0 + e) / (1.0 - e)).sqrt(), 0.0);
            let q = v3(0.8 * AU, 0.0, 0.0);
            let part = k / (m + k);
            let b = vec![
                body(STAR, 7e8, Vec3::ZERO, Vec3::ZERO),
                body(m, ball(m), q - v3(near * part, 0.0, 0.0), v - u.scale(part)),
                body(k, ball(k), q + v3(near * (1.0 - part), 0.0, 0.0), v + u.scale(1.0 - part)),
            ];
            let mut o = Orbits::of(&b, Some(4.0 * DAY)).unwrap();
            let shape = |o: &Orbits| ellipse(G * (m + k), o.bodies[1].pos - o.bodies[0].pos, o.bodies[1].vel - o.bodies[0].vel);
            let (a0, e0) = shape(&o);
            while o.time() < 5.0 * YEAR {
                if exact { o.step(&mut Through) } else { o.step(&mut Asks) }
            }
            let (a1, e1) = shape(&o);
            println!("stretch {e}, exact {exact}: size {:+.5}, stretch {e0:.4} -> {e1:.4}, small steps {}", a1 / a0 - 1.0, o.fine);
            assert!((a1 / a0 - 1.0).abs() < 0.01 && (e1 - e0).abs() < 0.01);
        }
    }
}

/// The star rocks a wide moon's lowest point in and out. A pass farther out
/// than one that did nothing is slower too, and still weaker: not asked again.
#[test]
fn a_weaker_pass_is_not_asked_about_again() {
    struct Asks(Vec<f64>, u64);
    impl Meetings for Asks {
        fn within(&self, _: &Moving, _: &Moving) -> f64 { f64::INFINITY }
        fn meet(&mut self, x: &Meeting) -> Option<Vec<Piece>> {
            self.0.push((x.b.pos - x.a.pos).norm());
            self.1 += 1;
            None
        }
    }
    let (m, k) = (0.393 * EARTH, 0.007 * EARTH);
    let near = 1.7 * (ball(m) + ball(k));
    let a = 0.35 * 0.8 * AU * ((m + k) / (3.0 * STAR)).cbrt();
    let e = 1.0 - near / a;
    let v = v3(0.0, (G * STAR / (0.8 * AU)).sqrt(), 0.0);
    let u = v3(0.0, (G * (m + k) / a * (1.0 + e) / (1.0 - e)).sqrt(), 0.0);
    let q = v3(0.8 * AU, 0.0, 0.0);
    let part = k / (m + k);
    let b = vec![
        body(STAR, 7e8, Vec3::ZERO, Vec3::ZERO),
        body(m, ball(m), q - v3(near * part, 0.0, 0.0), v - u.scale(part)),
        body(k, ball(k), q + v3(near * (1.0 - part), 0.0, 0.0), v + u.scale(1.0 - part)),
    ];
    let mut o = Orbits::of(&b, Some(4.0 * DAY)).unwrap();
    let mut asks = Asks(vec![], 0);
    while o.time() < 40.0 * YEAR { o.step(&mut asks) }
    let turns = 40.0 * YEAR / (std::f64::consts::TAU * (a.powi(3) / (G * (m + k))).sqrt());
    println!("{} asked of some {turns:.0} passes, at {:.3?}", asks.1, asks.0.iter().map(|d| d / near).collect::<Vec<_>>());
    assert!(asks.1 >= 1 && asks.1 < 10, "{} asked", asks.1);
    // Each one asked about is nearer than all before it.
    assert!(asks.0.windows(2).all(|w| w[1] < w[0]), "asked again about a weaker pass");
}

/// Stopped, written down, read back and gone on with: the same to the bit as
/// never stopped, through meetings and all.
#[test]
fn a_kept_run_goes_on_to_the_same_bit() {
    #[derive(Debug)]
    struct Run(Orbits);
    impl Kept for Run {
        const KIND: &'static str = "test orbits 1";
        fn put(&self, w: &mut phys::wire::Writer) { self.0.put(w) }
        fn get(r: &mut phys::wire::Reader) -> phys::wire::Result<Run> { Ok(Run(Orbits::get(r)?)) }
    }
    struct Other;
    impl Kept for Other {
        const KIND: &'static str = "something else";
        fn put(&self, _: &mut phys::wire::Writer) {}
        fn get(_: &mut phys::wire::Reader) -> phys::wire::Result<Other> { Ok(Other) }
    }
    for clocks in [false, true] {
    let path = std::env::temp_dir().join(format!("phys-orbits-{}", std::process::id()));
    assert!(Run::go_on(&path).unwrap().is_none(), "no file is a run not begun");
    // Fat rocks, so that some meet.
    let mut b = disc(60, 0.04 * EARTH, 0.05, 5);
    b[1..].iter_mut().for_each(|x| x.radius *= 200.0);
    let mut whole = Orbits::of(&b, Some(4.0 * DAY)).unwrap();
    if clocks { whole.clocks(Some(DAY)); }
    let mut parts = whole.clone();
    for part in 0..10 {
        for _ in 0..500 {
            whole.step(&mut Join);
            parts.step(&mut Join);
        }
        Run(parts).keep(&path).unwrap();
        parts = Run::go_on(&path).unwrap().unwrap().0;
        assert_eq!(whole.bodies, parts.bodies, "part {part}");
        assert_eq!((whole.booked.to_bits(), whole.fine, whole.met), (parts.booked.to_bits(), parts.fine, parts.met));
    }
    println!("{} meetings, {} bodies left", whole.met, whole.bodies.len());
    assert!(whole.met > 5);
    assert!(Other::go_on(&path).is_err(), "another kind of run was taken for this one");
    std::fs::remove_file(path).unwrap();
    }
}

/// What meetings take is booked, and nothing is lost but energy.
#[test]
fn joining_keeps_mass_and_momentum_and_books_the_energy() {
    for clocks in [false, true] {
    let mut b = disc(60, 0.04 * EARTH, 0.05, 6);
    b[1..].iter_mut().for_each(|x| x.radius *= 200.0);
    let mut o = Orbits::of(&b, Some(4.0 * DAY)).unwrap();
    if clocks { o.clocks(Some(DAY)); }
    let mass = |o: &Orbits| o.bodies.iter().map(|x| x.mass).sum::<f64>();
    let p = |o: &Orbits| o.bodies.iter().fold(Vec3::ZERO, |s, x| s + x.vel.scale(x.mass));
    let scale = b[1..].iter().map(|x| x.mass * x.vel.norm()).sum::<f64>();
    let (m0, e0) = (mass(&o), o.energy());
    // What the heavy one carries balances the rest, so it stands for both.
    while o.time() < 50.0 * YEAR { o.step(&mut Join); }
    let (_, v) = o.centre_at();
    let all = p(&o) + v.scale(o.centre);
    println!("met {}, energy {:.1e} of which booked {:.1e}, left over {:.1e}", o.met, (o.energy() - e0) / e0, o.booked / e0, (o.energy() - o.booked - e0) / e0);
    assert!(o.met > 5);
    assert!((mass(&o) / m0 - 1.0).abs() < 1e-13);
    assert!(all.norm() < 1e-9 * scale, "{:e}", all.norm() / scale);
    assert!(((o.energy() - o.booked - e0) / e0).abs() < 1e-6);
    }
}

/// Taken up and put back, the caller's bodies are where they were.
#[test]
fn bodies_come_back_in_their_own_frame() {
    let mut b = disc(9, EARTH, 0.01, 8);
    b.swap(0, 4);
    for x in b.iter_mut() { x.pos += v3(1e12, -3e11, 5e10); x.vel += v3(2e4, 1e3, -7e3); }
    let was = b.clone();
    let o = Orbits::of(&b, None).unwrap();
    assert!(o.give(&mut b));
    // To rounding, and not to what relativity makes of a push.
    assert!((b[4].vel - was[4].vel).norm() < 1e-10, "{:?}", b[4].vel - was[4].vel);
    for (x, y) in b.iter().zip(&was) {
        assert!((x.pos - y.pos).norm() < 1e-2 && (x.vel - y.vel).norm() < 1e-7, "{:?} {:?}", x.pos - y.pos, x.vel - y.vel);
    }
}

/// Four at a time gives what the tree gives with nothing left out.
#[test]
fn every_pair_at_once_is_the_tree_with_nothing_left_out() {
    use phys::solvers::{direct, gravity::{GravityParams, Octree}};
    for n in [1usize, 2, 3, 4, 5, 63, 64, 200] {
        let mut b = disc(n, EARTH, 0.1, n as u64);
        b.remove(0);
        let soft = 1e9;
        let look = 5e9;
        let (a, near) = direct::pulls(n, soft, |i| (b[i].pos, b[i].mass, look));
        let mut t = Octree::build(&b, GravityParams { theta: 0.0, softening: soft, post_newtonian: false, quadrupole: false });
        let most = b.iter().enumerate().map(|(i, x)| t.acceleration(x.pos, x.vel, i as i32)).collect::<Vec<_>>();
        let size = most.iter().map(|x| x.norm()).fold(0.0, f64::max);
        for (x, y) in a.iter().zip(&most) {
            assert!((*x - *y).norm() <= 1e-12 * size, "{n} bodies: {x:?} {y:?}");
        }
        let mut want = vec![];
        for i in 0..n { for j in i + 1..n { if (b[i].pos - b[j].pos).norm() < 2.0 * look { want.push((i as u32, j as u32)); } } }
        assert_eq!(near, want);
    }
    // Two in one place pull with nothing.
    let (a, _) = direct::pulls(2, 0.0, |_| (Vec3::ZERO, 1e20, 0.0));
    assert_eq!(a, vec![Vec3::ZERO; 2]);
}

/// Who met, and what goes on from it by name, told for a record.
#[test]
fn a_meeting_is_told_whole() {
    struct Told(Vec<(Meeting, Vec<Moving>)>);
    impl Meetings for Told {
        fn meet(&mut self, m: &Meeting) -> Option<Vec<Piece>> { Join.meet(m) }
        fn after(&mut self, m: &Meeting, left: &[Moving]) { self.0.push((*m, left.to_vec())); }
    }
    let m = 0.025 * EARTH;
    let v = v3(0.0, (G * STAR / AU).sqrt(), 0.0);
    let b = vec![
        body(STAR, 7e8, Vec3::ZERO, Vec3::ZERO),
        body(m, ball(m), v3(AU, 0.0, 0.0), v),
        body(m, ball(m), v3(AU + 10.0 * ball(m), 0.0, 0.0), v - v3(5e3, 0.0, 0.0)),
    ];
    let mut o = Orbits::of(&b, Some(4.0 * DAY)).unwrap();
    let mut told = Told(vec![]);
    o.step(&mut told);
    let (met, left) = &told.0[0];
    assert!(told.0.len() == 1 && met.touching && left.len() == 1 && left[0].id == o.bodies[0].id);
    assert!(left[0].id != met.a.id && left[0].id != met.b.id);
    assert!((met.a.mass + met.b.mass - left[0].mass).abs() < 1e-12 * m);
    // Head and line go together: nine for each that goes on.
    assert_eq!(met.line(left).split(',').count(), Meeting::HEAD.split(',').count() + 9);
}
