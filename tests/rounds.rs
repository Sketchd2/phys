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
