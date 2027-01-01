//! What goes round something keeps its orbit, whatever its parent has to do.

use phys::engine::World;
use phys::ids::NodeIdx;
use phys::math::{v3, Vec3};
use phys::sampler::{MassSpectrum, Profile, SampleSpec};
use phys::state::{BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::{Tier, G};

const SUN: f64 = 2.0e30;
const AU: f64 = 1.496e11;
const DAY: f64 = 86_400.0;

/// Two halves of a star round each other, 1.4e9 m apart, and one body of `mass` with them.
/// (More pieces than two do not stay together: a star's pieces are drawn with more
/// motion than their pull holds, and nothing presses between them.)
fn star(mass: f64, radius: f64, at: Vec3, vel: Vec3, frame_us: f64) -> (World, NodeIdx) {
    let spec = SampleSpec { count: 3, profile: Profile::Uniform, spectrum: MassSpectrum::Equal, kind: BodyKind::Grain, composition_scatter: 0.0, turbulent_fraction: 0.0 };
    let tree = Tree::new(0x5EA_50, Matter::neutral(SUN, 7.0e8, 5800.0, Composition::crustal()), Tier::Stellar, spec);
    let mut w = World::new(tree, 20.0);
    w.pace_fixed(DAY);
    assert!(w.experiment(Some(frame_us)));
    let s = w.tree.root;
    w.tree.refine(s);
    let p = w.tree.promote(s, 0, w.tree.nodes[s.get()].spec);
    let n = &mut w.tree.nodes[p.get()];
    n.matter = Matter::neutral(mass, radius, 280.0, Composition::crustal());
    n.motion.offset = at;
    n.motion.velocity = vel;
    let (half, apart) = (0.5 * SUN, 7.0e8);
    for (k, side) in [(1, 1.0), (2, -1.0)] {
        let b = &mut w.tree.nodes[s.get()].bodies[k];
        b.mass = half;
        b.pos = v3(apart * side, 0.0, 0.0);
        b.vel = v3(0.0, side * (G * half / (4.0 * apart)).sqrt(), 0.0);
    }
    (w, p)
}

/// The rest of the star's mass, its centre and how that goes, at the world's instant.
fn heart(w: &World) -> (f64, Vec3, Vec3) {
    let n = &w.tree.nodes[w.tree.root.get()];
    let (mut m, mut x, mut v) = (0.0, Vec3::ZERO, Vec3::ZERO);
    for (k, b) in n.bodies.iter().enumerate() {
        if n.child_of(k).is_none() {
            m += b.mass;
            x += b.pos * b.mass;
            v += b.vel * b.mass;
        }
    }
    let (x, v) = (x / m, v / m);
    (m, x + v * (w.time - n.time), v)
}

fn year(frame_us: f64, mass: f64) -> (f64, f64, f64, f64) {
    let (mut w, p) = star(mass, 500.0, v3(AU, 0.0, 0.0), Vec3::ZERO, frame_us);
    let (m, x, v) = heart(&w);
    let speed = (G * (m + mass) / AU).sqrt();
    w.tree.nodes[p.get()].motion.offset = x + v3(AU, 0.0, 0.0);
    w.tree.nodes[p.get()].motion.velocity = v + v3(0.0, speed, 0.0);
    let turn = std::f64::consts::TAU * AU / speed;
    let push = |w: &World| { let (m, _, v) = heart(w); v * m + w.tree.nodes[p.get()].motion.velocity * mass };
    let was = push(&w);
    let (mut near, mut far) = (f64::INFINITY, 0.0f64);
    let days = (turn / DAY).round();
    for _ in 0..days as u32 {
        w.step_frame(50_000.0);
        assert_eq!(w.tree.nodes[p.get()].carried, w.time);
        let r = (w.tree.nodes[p.get()].motion.offset - heart(&w).1).norm();
        near = near.min(r);
        far = far.max(r);
    }
    let r = w.tree.nodes[p.get()].motion.offset - heart(&w).1;
    let whole = r.y.atan2(r.x) - (days * DAY - turn) * speed / AU;
    let late = w.time - w.tree.nodes[w.tree.root.get()].time;
    println!("{frame_us} us, {mass:.1e} kg: {:.6} to {:.6} AU, {:+.2e} of a turn out, star {:.1} days late, momentum {:+.1e}",
        near / AU, far / AU, whole / std::f64::consts::TAU, late / DAY, (push(&w) - was).norm() / (mass * speed));
    (near / AU, far / AU, whole / std::f64::consts::TAU, (push(&w) - was).norm() / (mass * speed))
}

#[test]
fn a_planet_keeps_its_orbit_when_its_star_is_late() {
    for (frame, mass) in [(1_000.0, 2.4e9), (50_000.0, 2.4e9), (50_000.0, 1.9e27)] {
        let (near, far, out, push) = year(frame, mass);
        assert!(near > 0.999 && far < 1.001, "{near} to {far} AU");
        assert!(out.abs() < 1e-3, "{out} of a turn");
        assert!(push * mass / SUN < 1e-14 || push < 1e-9, "momentum moved by {push}");
    }
}

/// Mercury round a sun that is one body: the whole node is solved by orbits, and its near point
/// turns as general relativity has it, 42.98 arc seconds a century.
#[test]
fn mercury_turns_as_it_should_through_the_engine() {
    let (gm, a, e) = (1.32712440018e20, 5.7909e10, 0.20563);
    let spec = SampleSpec { count: 2, profile: Profile::Uniform, spectrum: MassSpectrum::Equal, kind: BodyKind::Grain, composition_scatter: 0.0, turbulent_fraction: 0.0 };
    let mut w = World::new(Tree::new(7, Matter::neutral(gm / G, 7.0e8, 5800.0, Composition::crustal()), Tier::Planetary, spec), 20.0);
    w.pace_fixed(DAY);
    w.experiment(Some(50_000.0));
    let s = w.tree.root;
    w.tree.refine(s);
    let p = w.tree.promote(s, 0, w.tree.nodes[s.get()].spec);
    {
        let n = &mut w.tree.nodes[s.get()];
        (n.bodies[1].mass, n.bodies[1].pos, n.bodies[1].vel) = (gm / G, Vec3::ZERO, Vec3::ZERO);
        let n = &mut w.tree.nodes[p.get()];
        n.matter = Matter::neutral(3.3e23, 2.44e6, 440.0, Composition::crustal());
        n.motion.offset = v3(a * (1.0 - e), 0.0, 0.0);
        n.motion.velocity = v3(0.0, (gm * (1.0 + 3.3e23 * G / gm) / a * (1.0 + e) / (1.0 - e)).sqrt(), 0.0);
    }
    // Which way the near point lies, and the energy.
    let look = |w: &World| {
        let (_, c, v) = heart(w);
        let n = &w.tree.nodes[p.get()].motion;
        let (x, u) = (n.offset - c, n.velocity - v);
        let gm = gm + 3.3e23 * G;
        let l = u.cross(x.cross(u)) / gm - x / x.norm();
        (l.y.atan2(l.x), 0.5 * u.norm2() - gm / x.norm())
    };
    // The near point wobbles within a turn: so between means over whole turns.
    let mean = |w: &mut World| { let mut s = (0.0, 0.0); for _ in 0..88 { w.step_frame(50_000.0); let l = look(w); s.0 += l.0 / 88.0; s.1 += l.1 / 88.0; } s };
    let first = mean(&mut w);
    for _ in 0..88 * 80 { w.step_frame(50_000.0); }
    let last = mean(&mut w);
    let century = (last.0 - first.0) * 36525.0 / (88.0 * 81.0) * 206264.806;
    println!("Mercury: {century:.3} arc seconds a century, energy {:+.1e}, at {:.1} years", last.1 / first.1 - 1.0, w.time / 3.15576e7);
    assert_eq!(w.tree.nodes[s.get()].time, w.time);
    assert!((century - 42.98).abs() < 0.5, "{century}");
}

/// A star stated as it is holds its eight pieces together, and the planet keeps its orbit.
#[test]
fn a_star_of_eight_pieces_keeps_its_planet() {
    let r = 7.0e8;
    let mut m = Matter::neutral(SUN, r, 5800.0, Composition::crustal());
    m.internal_energy = 0.3 * G * SUN * SUN / r;
    m.gravitational_binding = -0.6 * G * SUN * SUN / r;
    let spec = SampleSpec { count: 8, profile: Profile::Uniform, spectrum: MassSpectrum::Equal, kind: BodyKind::Grain, composition_scatter: 0.0, turbulent_fraction: 0.0 };
    let mut w = World::new(Tree::new(0x5EA_50, m, Tier::Stellar, spec), 20.0);
    w.pace_fixed(DAY);
    w.experiment(Some(1_000.0));
    let s = w.tree.root;
    w.tree.refine(s);
    let p = w.tree.promote(s, 0, w.tree.nodes[s.get()].spec);
    w.tree.nodes[p.get()].matter = Matter::neutral(2.4e9, 500.0, 280.0, Composition::crustal());
    let (m, x, v) = heart(&w);
    w.tree.nodes[p.get()].motion.offset = x + v3(AU, 0.0, 0.0);
    w.tree.nodes[p.get()].motion.velocity = v + v3(0.0, (G * m / AU).sqrt(), 0.0);
    let (mut near, mut far) = (f64::INFINITY, 0.0f64);
    for day in 0..=390 {
        let n = &w.tree.nodes[s.get()];
        let c = n.bodies.iter().enumerate().filter(|(k, _)| n.child_of(*k).is_none()).fold(Vec3::ZERO, |a, (_, b)| a + b.pos * (b.mass / m));
        let mut out: Vec<f64> = n.bodies.iter().enumerate().filter(|(k, _)| n.child_of(*k).is_none()).map(|(_, b)| (b.pos - c).norm() / r).collect();
        out.sort_by(f64::total_cmp);
        if day % 65 == 0 { println!("day {day}: star solved to {:.2} days, its pieces at {:.2?} radii", n.time / DAY, out); }
        let r = (w.tree.nodes[p.get()].motion.offset - heart(&w).1).norm() / AU;
        near = near.min(r);
        far = far.max(r);
        w.step_frame(50_000.0);
    }
    println!("eight pieces: {near:.6} to {far:.6} AU");
    assert!(near > 0.99 && far < 1.01);
}

fn about(w: &World, p: NodeIdx) -> (Vec3, Vec3) {
    let (_, x, v) = heart(w);
    let n = &w.tree.nodes[p.get()];
    (n.motion.offset - x, n.motion.velocity - v)
}

fn round_a_pair(frame: f64, mass: f64) -> (World, NodeIdx) {
    star(mass, 7.0e6, v3(AU, 0.0, 0.0), v3(0.0, 1.1 * (G * SUN / AU).sqrt(), 0.0), frame)
}

/// Saved halfway and taken up again, it goes on as if it had not been.
#[test]
fn an_orbit_goes_through_a_save() {
    let (mut w, p) = round_a_pair(1_000.0, 1.9e27);
    w.tree.pin(w.tree.root);
    for _ in 0..100 { w.step_frame(50_000.0); }
    let bytes = phys::persist::encode(w.view());
    let mut back = World::from_snapshot(phys::persist::decode(&bytes).unwrap(), 20.0);
    back.pace_fixed(DAY);
    back.experiment(Some(1_000.0));
    let (a, b) = (w.conserved(), back.conserved());
    println!("save: energy {:+.1e}, momentum {:.1e}", b.energy / a.energy - 1.0, (b.momentum - a.momentum).norm() / 1.9e27 / 3e4);
    assert!((b.momentum - a.momentum).norm() < 1e-9 * 1.9e27 * 3e4);
    for _ in 0..200 { w.step_frame(50_000.0); back.step_frame(50_000.0); }
    let (x, y) = (about(&w, p).0, about(&back, p).0);
    println!("save: {:.3e} m apart after 200 days more", (x - y).norm());
    assert!((x - y).norm() < 1.0, "{} m apart", (x - y).norm());
}

/// Folded up, what the star's node says it is holds what the orbit had.
#[test]
fn a_fold_keeps_what_the_orbit_had() {
    for frame in [1_000.0, 50_000.0] {
        let (mut w, p) = round_a_pair(frame, 1.9e27);
        for _ in 0..100 { w.step_frame(50_000.0); }
        let s = w.tree.root;
        let had = w.conserved();
        let n = &w.tree.nodes[p.get()].motion;
        let l = n.offset.cross(n.velocity).norm() * 1.9e27;
        w.tree.coarsen(s);
        let mut has = w.conserved();
        // A folded node's spin is about its own centre of mass.
        let m = &w.tree.nodes[s.get()].matter;
        has.angular_momentum += m.com.cross(m.momentum);
        println!("fold: momentum {:.1e} of the planet's, turning {:.1e}, energy {:.1e} of the orbit's",
            (has.momentum - had.momentum).norm() / (1.9e27 * 3e4), (has.angular_momentum - had.angular_momentum).norm() / l, (has.energy - had.energy) / (0.5 * 1.9e27 * 9e8));
        assert!((has.momentum - had.momentum).norm() < 1e-9 * 1.9e27 * 3e4 + 1e-12 * SUN);
        assert!((has.angular_momentum - had.angular_momentum).norm() < 1e-6 * l);
    }
}

/// Out of the star's node into the one that holds the star, and the orbit is the same.
#[test]
fn an_orbit_goes_on_when_its_planet_leaves_the_stars_node() {
    for frame in [1_000.0, 50_000.0] {
        let lost = leave(frame);
        assert!(lost < 1e-6, "{lost} of the planet's momentum");
    }
}

fn leave(frame: f64) -> f64 {
    let spec = |count| SampleSpec { count, profile: Profile::Uniform, spectrum: MassSpectrum::Equal, kind: BodyKind::Grain, composition_scatter: 0.0, turbulent_fraction: 0.0 };
    let mut w = World::new(Tree::new(3, Matter::neutral(SUN * 1.001, 1.0e13, 300.0, Composition::crustal()), Tier::Stellar, spec(2)), 20.0);
    w.pace_fixed(DAY);
    w.experiment(Some(frame));
    let root = w.tree.root;
    w.tree.refine(root);
    (w.tree.nodes[root.get()].bodies[1].mass, w.tree.nodes[root.get()].bodies[1].pos, w.tree.nodes[root.get()].bodies[1].vel) = (1.0e20, v3(0.0, 0.0, 5.0e12), v3(5.0e3, 0.0, 0.0));
    let s = w.tree.promote(root, 0, spec(3));
    {
        let n = &mut w.tree.nodes[s.get()];
        n.matter = Matter::neutral(SUN, 7.0e8, 5800.0, Composition::crustal());
        (n.motion.offset, n.motion.velocity, n.motion.spin_rate) = (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO);
    }
    w.tree.refine(s);
    let p = w.tree.promote(s, 0, spec(3));
    let speed = (G * SUN / AU).sqrt();
    {
        let half = 0.5 * SUN;
        for (k, side) in [(1, 1.0), (2, -1.0)] {
            let b = &mut w.tree.nodes[s.get()].bodies[k];
            (b.mass, b.pos, b.vel) = (half, v3(7.0e8 * side, 0.0, 0.0), v3(0.0, side * (G * half / 2.8e9).sqrt(), 0.0));
        }
        let n = &mut w.tree.nodes[p.get()];
        n.matter = Matter::neutral(6.0e24, 6.4e6, 280.0, Composition::crustal());
        (n.motion.offset, n.motion.velocity) = (v3(AU, 0.0, 0.0), v3(0.0, speed, 0.0));
    }
    let had = w.conserved();
    let (mut near, mut far) = (f64::INFINITY, 0.0f64);
    for _ in 0..365 {
        w.step_frame(50_000.0);
        let n = &w.tree.nodes[p.get()];
        let x = if n.parent == s { n.motion.offset } else { n.motion.offset - w.tree.nodes[s.get()].motion.offset };
        near = near.min(x.norm() / AU);
        far = far.max(x.norm() / AU);
    }
    let has = w.conserved();
    println!("crossing: in the star's node {}, {} crossings, {near:.6} to {far:.6} AU, momentum {:.1e} of the planet's", w.tree.nodes[p.get()].parent == s, w.stats.crossings, (has.momentum - had.momentum).norm() / (6.0e24 * speed));
    assert!(w.tree.nodes[p.get()].parent != s, "it never left");
    assert!(near > 0.999 && far < 1.001, "{near} to {far}");
    (has.momentum - had.momentum).norm() / (6.0e24 * speed)
}

/// What goes round a star still pulls its near half harder than its far one, and the
/// even part comes once: the two halves together go as fast as they should.
#[test]
fn what_goes_round_still_raises_a_tide() {
    let (away, frame) = (2.0e10, 100.0);
    let go = |mass: f64| {
        let speed = (G * (SUN + mass) / away).sqrt();
        let (mut w, p) = star(mass, 7.0e6, v3(away, 0.0, 0.0), v3(0.0, speed, 0.0), 50_000.0);
        w.pace_fixed(frame);
        // The even push is given up to now, the uneven as far as the star is solved.
        for _ in 0..20 { w.step_frame(50_000.0); }
        let n = &w.tree.nodes[w.tree.root.get()];
        assert!(w.tree.nodes[p.get()].round.is_some() && n.time > 0.5 * w.time, "solved to {} of {}", n.time, w.time);
        (n.bodies[1].vel, n.bodies[2].vel, n.time, w.time)
    };
    let mass = 0.009 * SUN;
    let (with, without) = (go(mass), go(1.0));
    let apart = (with.0 - with.1).x - (without.0 - without.1).x;
    let mean = 0.5 * (with.0 + with.1).x;
    assert_eq!((with.2, with.3), (without.2, without.3));
    let (solved, t) = (with.2, with.3);
    let d: f64 = 7.0e8;
    let (near, far) = (G * mass / (away - d).powi(2), G * mass / (away + d).powi(2));
    println!("tide: apart {:.5} of what it should be, together {:.5}", apart / ((near - far) * solved), mean / (G * mass / (away * away) * t));
    assert!((apart / ((near - far) * solved) - 1.0).abs() < 0.01);
    // Together they are pulled as a point is, but for the pair's own unevenness, 3 d^2 / r^2.
    assert!((mean / (G * mass / (away * away) * t) - 1.0).abs() < 0.01);
}

/// `small` of 3 kg and 10 cm goes round `big`, both in a node that lies in `sky` of its own, `far` off, if any.
fn cubesat(big: (f64, f64), out: f64, sky: Option<(f64, f64, f64)>, frame: f64, turns: f64) -> (f64, f64, World, NodeIdx) {
    let spec = SampleSpec { count: 2, profile: Profile::Uniform, spectrum: MassSpectrum::Equal, kind: BodyKind::Grain, composition_scatter: 0.0, turbulent_fraction: 0.0 };
    let top = sky.map_or((big.0, big.1), |s| (s.0, s.1));
    let tier = phys::tree::tier_for(top.1, Tier::Galactic);
    let mut w = World::new(Tree::new(11, Matter::neutral(top.0, top.1, 280.0, Composition::crustal()), tier, spec), 20.0);
    w.pace_fixed(frame);
    w.experiment(Some(50_000.0));
    let mut s = w.tree.root;
    w.tree.refine(s);
    if let Some((mass, _, far)) = sky {
        let c = w.tree.promote(s, 0, spec);
        let n = &mut w.tree.nodes[s.get()];
        (n.bodies[1].mass, n.bodies[1].pos, n.bodies[1].vel) = (mass, Vec3::ZERO, Vec3::ZERO);
        let n = &mut w.tree.nodes[c.get()];
        n.matter = Matter::neutral(big.0, big.1, 280.0, Composition::crustal());
        n.motion.offset = v3(far, 0.0, 0.0);
        n.motion.velocity = v3(0.0, (G * (mass + big.0) / far).sqrt(), 0.0);
        w.tree.sync_children(s);
        w.tree.refine(c);
        s = c;
    }
    let p = w.tree.promote(s, 0, spec);
    // A speed in a node is against the node's own turning.
    let turn = w.tree.own_turning(s);
    let speed = (G * (big.0 + 3.0) / out).sqrt();
    let n = &mut w.tree.nodes[s.get()];
    (n.bodies[1].mass, n.bodies[1].radius, n.bodies[1].pos, n.bodies[1].vel) = (big.0, big.1, Vec3::ZERO, Vec3::ZERO);
    let n = &mut w.tree.nodes[p.get()];
    n.matter = Matter::neutral(3.0, 0.1, 280.0, Composition::crustal());
    n.motion.offset = v3(out, 0.0, 0.0);
    n.motion.velocity = v3(0.0, speed * 0.8, speed * 0.6) - turn.cross(v3(out, 0.0, 0.0));
    w.tree.sync_children(s);
    let whole = turns * std::f64::consts::TAU * out / speed;
    let (mut near, mut far) = (f64::INFINITY, 0.0f64);
    for _ in 0..(whole / frame).ceil() as usize {
        w.step_frame(50_000.0);
        let b = &w.tree.nodes[s.get()].bodies[1];
        let r = (w.tree.position_at(p, w.time) - b.pos - b.vel.scale(w.time - w.tree.nodes[s.get()].time)).norm() / out;
        (near, far) = (near.min(r), far.max(r));
    }
    println!("{big:?} at {out:.3e} m, {sky:?}: {near:.7} to {far:.7} of it, tier {:?}", w.tree.nodes[s.get()].tier);
    (near, far, w, p)
}

/// How small a thing is says nothing of whether it goes round: 3 kg round an Earth, and round
/// rocks of 250 m and 5 m in the open, stay where they were put.
#[test]
fn a_cubesat_keeps_its_orbit() {
    for (big, out, frame) in [((5.972e24, 6.371e6), 6.791e6, 60.0), ((1.3e11, 250.0), 400.0, 200.0), ((1.4e6, 5.0), 9.0, 200.0)] {
        let (near, far, ..) = cubesat(big, out, None, frame, 50.0);
        assert!(near > 1.0 - 1e-6 && far < 1.0 + 1e-6, "{near} {far}");
    }
}

/// And round what itself goes round a sun, 1 AU out, and turns as it goes: an Earth and a small rock.
#[test]
fn a_cubesat_keeps_its_orbit_round_a_rock_that_goes_round_a_star() {
    for (big, out, frame) in [((5.972e24, 6.371e6), 6.791e6, 60.0), ((1.3e11, 250.0), 400.0, 200.0)] {
        let (near, far, w, _) = cubesat(big, out, Some((SUN, 7.0e8, AU)), frame, 20.0);
        assert!(w.tree.nodes.iter().any(|n| n.alive && !n.parent.is_none() && n.motion.spin_rate != Vec3::ZERO));
        assert!(near > 1.0 - 1e-5 && far < 1.0 + 1e-5, "{near} {far}");
    }
}
