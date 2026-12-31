//! What is seen by the light that has arrived, against where that light must have
//! left.
//!
//! Each world here is put through its paces by hand, so that where everything was
//! at every instant is a formula, and is said to the viewer the way any world is:
//! rendered, encoded, decoded. What the viewer makes of it is held against the
//! formula and never against itself.

use phys::engine::World;
use phys::ids::{NodeIdx, PathKey};
use phys::math::{v3, Quat, Vec3};
use phys::sampler::{MassSpectrum, Profile, SampleSpec};
use phys::state::{BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::{Tier, C};
use phys::view::{self, Client, Place, ViewRequest, Volume};
use phys_program::client::{Arrival, Known};

/// A light second, metres.
const LS: f64 = C;

/// Things in empty space, and somebody being told of them.
struct Stage {
    world: World,
    client: Client,
    known: Known,
    number: u64,
}

impl Stage {
    fn of(bodies: usize) -> Stage {
        let matter = Matter::neutral(1e25, 1000.0 * LS, 300.0, Composition::solar());
        let spec = SampleSpec::new(bodies, Profile::Uniform, MassSpectrum::Equal, BodyKind::Planet);
        let mut world = World::new(Tree::new(7, matter, Tier::Planetary, spec), 20.0);
        let root = world.tree.root;
        world.tree.refine(root);
        let n = &mut world.tree.nodes[root.get()];
        n.pinned = true;
        (n.motion.velocity, n.motion.spin_rate, n.motion.orientation) = (Vec3::ZERO, Vec3::ZERO, Quat::IDENTITY);
        for b in &mut n.bodies {
            (b.vel, b.radius) = (Vec3::ZERO, 1e6);
        }
        Stage { world, client: Client::new(), known: Known::default(), number: 0 }
    }

    fn promote(&mut self, slot: usize) -> NodeIdx {
        let root = self.world.tree.root;
        let i = self.world.tree.promote(root, slot, SampleSpec::new(8, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain));
        let n = &mut self.world.tree.nodes[i.get()];
        (n.motion.velocity, n.motion.spin_rate, n.motion.orientation) = (Vec3::ZERO, Vec3::ZERO, Quat::IDENTITY);
        n.matter.radius = 1e6;
        i
    }

    fn key(&self, i: NodeIdx) -> PathKey {
        self.world.tree.nodes[i.get()].key
    }

    fn put(&mut self, i: NodeIdx, at: Vec3, vel: Vec3) {
        let n = &mut self.world.tree.nodes[i.get()];
        (n.motion.offset, n.motion.velocity) = (at, vel);
    }

    /// The scene at `t`, by way of its bytes.
    fn say(&mut self, t: f64, from: NodeIdx) {
        self.world.time = t;
        self.number += 1;
        let volume = Volume { detail_angle: 1e-9, max_nodes: 4096, ..Default::default() };
        let ask = ViewRequest { volume: Some(volume), placed: true, outward: true, ..ViewRequest::of(from) };
        let (_, bytes) = self.client.frame_encoded(&self.world, &ask);
        let mut scene = view::decode(&bytes).expect("it decodes");
        scene.materialise().expect("it is made");
        self.known.take(Arrival { number: self.number, frame_seconds: 0.0, bytes: 0, scene });
    }

    /// Where a node is seen from `camera`, from the camera, which goes with `with`.
    fn seen(&self, i: NodeIdx, with: NodeIdx, camera: Vec3) -> Vec3 {
        let by = self.known.by_light(self.key(with), Place { at: camera, turn: Quat::IDENTITY });
        by.get(self.key(i)).expect("it is seen").place.at - camera
    }
}

/// Where a thing going by `path` was when the light left that is at `camera` at
/// `t`: by halving, of its near side.
fn truth(path: &dyn Fn(f64) -> Vec3, r: f64, camera: Vec3, t: f64) -> (f64, Vec3) {
    let (mut a, mut b) = (0.0, 1e5);
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if ((path(t - m) - camera).norm() - r).max(0.0) > C * m { a = m } else { b = m }
    }
    (t - a, path(t - a) - camera)
}

/// Half the speed of light, straight past, seen from the first scene on: where it
/// was before the viewer came is along its line.
#[test]
fn a_ship_is_seen_where_its_light_left_it() {
    let mut s = Stage::of(1);
    let root = s.world.tree.root;
    let ship = s.promote(0);
    let v = v3(0.5 * C, 0.1 * C, 0.0);
    let path = |t: f64| v3(-20.0 * LS, 0.0, 30.0 * LS) + v.scale(t);
    let mut most = 0.0f64;
    for k in 0..200 {
        let t = 0.5 * k as f64;
        s.put(ship, path(t), v);
        s.say(t, root);
        let (_, want) = truth(&path, 1e6, Vec3::ZERO, t);
        let got = s.seen(ship, root, Vec3::ZERO);
        most = most.max((got - path(t)).norm() / LS);
        assert!((got - want).norm() < 1e-4 * LS.min(want.norm()), "at {t} s it is seen {:?} light seconds off and was {:?}", got.scale(1.0 / LS), want.scale(1.0 / LS));
    }
    assert!(most > 10.0, "it was never more than {most} light seconds from where it is seen");
}

/// At rest, sent off at 0.6 c, and turned about: each turn is seen when its light
/// comes and not before.
#[test]
fn a_turn_is_seen_when_its_light_comes() {
    let mut s = Stage::of(1);
    let root = s.world.tree.root;
    let ship = s.promote(0);
    let from = v3(0.0, 5.0 * LS, 60.0 * LS);
    let v = v3(0.6 * C, 0.0, 0.0);
    let path = |t: f64| from + v.scale(if t < 100.0 { 0.0 } else if t < 130.0 { t - 100.0 } else { 160.0 - t });
    let speed = |t: f64| if t < 100.0 { Vec3::ZERO } else if t < 130.0 { v } else { v.scale(-1.0) };
    for k in 0..900 {
        let t = 0.25 * k as f64;
        s.put(ship, path(t), speed(t));
        s.say(t, root);
        let (left, want) = truth(&path, 1e6, Vec3::ZERO, t);
        let got = s.seen(ship, root, Vec3::ZERO);
        // A change is written down no finer than the scenes come.
        assert!((got - want).norm() < 0.6 * 0.26 * LS, "at {t} s, by light that left at {left:.1}, it is seen {:?} and was {:?}", got.scale(1.0 / LS), want.scale(1.0 / LS));
        if t > 1.0 && t < 160.0 {
            assert!((got - from).norm() < 1e-9 * LS, "nobody can know it has gone at {t} s");
        }
    }
    println!("  {} moments kept of 900", s.known.get(s.key(ship)).unwrap().past.moments().len());
    assert!(s.known.get(s.key(ship)).unwrap().past.moments().len() < 20);
}

/// A star that goes out goes on being seen.
#[test]
fn a_star_that_is_out_goes_on_shining() {
    let mut s = Stage::of(1);
    let root = s.world.tree.root;
    let star = s.promote(0);
    s.put(star, v3(0.0, 0.0, 30.0 * LS), Vec3::ZERO);
    let (mut dark, mut last) = (f64::INFINITY, 0.0);
    for k in 0..1200 {
        let t = 0.1 * k as f64;
        s.world.tree.nodes[star.get()].matter.luminosity = if t < 50.0 { 4e26 } else { 0.0 };
        s.say(t, root);
        let by = s.known.by_light(s.key(root), Place { at: Vec3::ZERO, turn: Quat::IDENTITY });
        let l = by.get(s.key(star)).unwrap().facts.luminosity;
        assert_eq!(s.known.get(s.key(star)).unwrap().facts.luminosity > 0.0, t < 50.0, "what there is, is told at once");
        if l > 0.0 { last = t } else { dark = dark.min(t) }
    }
    println!("  out at 50 s, 30 light seconds off, seen to go out at {dark:.1} s");
    assert!(last < dark, "it went out once");
    assert!(dark >= 80.0 - 0.01 && dark < 80.0 + 30.0 / 32.0 + 0.2, "seen to go out at {dark} s");
}

/// Two ships side by side at 0.3 c see each other where they are, and further off
/// ahead than the root says by what going shortens; and a star that stands still is
/// seen ahead of where it is, by what light does to somebody going.
#[test]
fn a_camera_goes_through_the_light() {
    let mut s = Stage::of(3);
    let root = s.world.tree.root;
    let [me, other, star] = [0, 1, 2].map(|k| s.promote(k));
    let v = v3(0.3 * C, 0.0, 0.0);
    let gamma = 1.0 / (1.0f64 - 0.09).sqrt();
    let (beside, still) = (v3(3.0 * LS, 4.0 * LS, 0.0), v3(40.0 * LS, 30.0 * LS, 10.0 * LS));
    for k in 0..100 {
        let t = 0.5 * k as f64;
        s.put(me, v.scale(t), v);
        s.put(other, v.scale(t) + beside, v);
        s.put(star, still, Vec3::ZERO);
        s.say(t, root);
        let here = v.scale(t);
        let got = s.seen(other, me, here);
        // Off by no more than its own size, from which side the light left.
        assert!((got - v3(gamma * beside.x, beside.y, 0.0)).norm() < 1e6, "{:?}", got.scale(1.0 / LS));
        let (rest, seen) = ((still - here).unit(), s.seen(star, me, here).unit());
        let want = (rest.x + 0.3) / (1.0 + 0.3 * rest.x);
        assert!((seen.x - want).abs() < 1e-4, "at {t} s seen at {:.5} to the way it goes, and {want:.5} by the rule", seen.x);
    }
}

/// Bodies that are not nodes are each seen where their own light left them, the
/// camera being in among them.
#[test]
fn each_of_a_crowd_has_its_own_light() {
    let mut s = Stage::of(300);
    let root = s.world.tree.root;
    s.world.tree.nodes[root.get()].motion.spin_rate = v3(0.0, 0.0, 1e-6);
    s.world.tree.nodes[root.get()].motion.orientation = Quat::from_axis_angle(v3(1.0, 2.0, 3.0), 0.7);
    for (k, b) in s.world.tree.nodes[root.get()].bodies.iter_mut().enumerate() {
        let a = k as f64;
        b.vel = v3((a * 0.7).sin(), (a * 1.3).cos(), (a * 2.9).sin()).scale(0.3 * C);
    }
    s.say(0.0, root);
    let camera = v3(100.0 * LS, -50.0 * LS, 20.0 * LS);
    let by = s.known.by_light(s.key(root), Place { at: camera, turn: Quat::IDENTITY });
    let (h, now) = (by.get(s.key(root)).unwrap(), s.known.get(s.key(root)).unwrap());
    let r = now.facts.radius;
    let (mut worst, mut went) = (0.0f64, 0.0f64);
    for b in &now.specks {
        let f = |x: [f32; 3]| v3(x[0] as f64, x[1] as f64, x[2] as f64).scale(r);
        let (p, v) = (f(b.pos), f(b.vel));
        let u = v + v3(0.0, 0.0, 1e-6).cross(p);
        let (_, want) = truth(&|t| p + u.scale(t), 0.0, camera, 0.0);
        let got = h.out(p, v) - camera;
        worst = worst.max((got - want).norm() / want.norm());
        went = went.max((want - (p - camera)).norm() / want.norm());
    }
    println!("  moved by up to {went:.2} of how far they are, and within {worst:.1e} of the truth");
    assert!(went > 0.2 && worst < 1e-3);
    // And a group is said to reach round all that are in it.
    let crowd = h.crowd();
    let mut groups = 0;
    crowd.walk(|met| {
        if let phys_program::crowd::Met::Group(c) = met {
            groups += 1;
            let p = c.at.scale(r);
            let (at, reach) = (h.out(p, c.vel.scale(r)), h.reach(p, c.reach * r, c.stray * r, 0.0));
            for k in c.first..c.last {
                let b = &h.specks[crowd.order[k] as usize];
                let f = |x: [f32; 3]| v3(x[0] as f64, x[1] as f64, x[2] as f64).scale(r);
                assert!((h.out(f(b.pos), f(b.vel)) - at).norm() <= reach * (1.0 + 1e-6), "one is out of its group");
            }
        }
        true
    });
    assert!(groups > 50);
}

/// A moon going round in the axes of a world that turns and flies by, and the
/// way the world faces: all as they were at the one instant the moon's own light
/// left, and the world's its own.
#[test]
fn a_moon_is_seen_where_its_world_had_it() {
    let mut s = Stage::of(1);
    let root = s.world.tree.root;
    let world = s.promote(0);
    s.world.tree.refine(world);
    for b in &mut s.world.tree.nodes[world.get()].bodies {
        b.vel = Vec3::ZERO;
    }
    let moon = s.world.tree.promote(world, 0, SampleSpec::new(8, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain));
    let turning = v3(2e-3, 0.0, 0.03);
    let (v, from) = (v3(0.1 * C, 0.15 * C, 0.0), v3(-10.0 * LS, 0.0, 50.0 * LS));
    let (own, start) = (v3(0.0, 0.05 * C, 0.02 * C), v3(8.0 * LS, 0.0, 0.0));
    let faces = |t: f64| Quat::from_rate(turning, t);
    let of_world = |t: f64| from + v.scale(t);
    let of_moon = |t: f64| of_world(t) + faces(t).rotate(start + own.scale(t));
    for k in 0..240 {
        let t = 0.25 * k as f64;
        let n = &mut s.world.tree.nodes[world.get()];
        (n.motion.offset, n.motion.velocity, n.motion.orientation, n.motion.spin_rate) = (of_world(t), v, faces(t), turning);
        let n = &mut s.world.tree.nodes[moon.get()];
        n.matter.radius = 1e6;
        (n.motion.offset, n.motion.velocity, n.motion.orientation, n.motion.spin_rate) = (start + own.scale(t), own, Quat::IDENTITY, Vec3::ZERO);
        s.say(t, root);
        // Before the first scene both are taken back along straight lines, which a
        // moon going round at this pace did not go.
        if t < 55.0 {
            continue;
        }
        for (i, path, r) in [(world, &of_world as &dyn Fn(f64) -> Vec3, s.world.tree.nodes[world.get()].matter.radius), (moon, &of_moon, 1e6)] {
            let (left, want) = truth(path, r, Vec3::ZERO, t);
            assert!(left > 0.0, "it is from after the first scene, {left}");
            let by = s.known.by_light(s.key(root), Place { at: Vec3::ZERO, turn: Quat::IDENTITY });
            let h = by.get(s.key(i)).unwrap();
            assert!((h.place.at - want).norm() < 1e-3 * want.norm(), "at {t} s seen {:?} and was {:?}", h.place.at.scale(1.0 / LS), want.scale(1.0 / LS));
            let off = h.place.turn.conjugate().then(faces(left));
            assert!(2.0 * off.v.norm() < 2e-3, "at {t} s it faced {:?} when the light left", faces(left));
        }
    }
}

/// A body that is let go of and becomes a thing of its own is seen where it was,
/// in what it came of, until light of its leaving comes.
#[test]
fn a_piece_is_seen_in_its_place_until_it_is_seen_to_leave() {
    let mut s = Stage::of(1);
    let root = s.world.tree.root;
    let whole = s.promote(0);
    let at = v3(0.0, 0.0, 40.0 * LS);
    s.put(whole, at, Vec3::ZERO);
    s.world.tree.refine(whole);
    let r = 10.0 * LS;
    let n = &mut s.world.tree.nodes[whole.get()];
    n.matter.radius = r;
    n.pinned = true;
    for b in &mut n.bodies {
        (b.vel, b.radius) = (Vec3::ZERO, 1e6);
    }
    let rest = v3(4.0 * LS, 2.0 * LS, 0.0);
    n.bodies[3].pos = rest;
    let camera = Vec3::ZERO;
    let mut piece = None;
    let v = v3(0.5 * C, 0.0, 0.0);
    let path = |t: f64| at + rest + v.scale((t - 60.0).max(0.0));
    for k in 0..560 {
        let t = 0.25 * k as f64;
        if t >= 60.0 && piece.is_none() {
            // It is told as a body like the rest until it goes.
            piece = Some(s.world.tree.promote(whole, 3, SampleSpec::new(8, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain)));
        }
        if let Some(i) = piece {
            s.put(i, path(t) - at, v);
            s.world.tree.nodes[i.get()].matter.radius = 1e6;
        }
        s.say(t, root);
        if let Some(i) = piece {
            let (left, want) = truth(&path, 1e6, camera, t);
            let got = s.seen(i, root, camera);
            assert!((got - want).norm() < 0.2 * LS, "at {t} s, by light that left at {left:.1} s, it is seen {:?} and was {:?}", got.scale(1.0 / LS), want.scale(1.0 / LS));
        }
    }
}

/// One become two: the second is not seen until its light comes.
#[test]
fn what_was_not_there_is_not_seen_yet() {
    let mut s = Stage::of(4);
    let root = s.world.tree.root;
    let one = s.promote(0);
    s.put(one, v3(0.0, 0.0, 30.0 * LS), Vec3::ZERO);
    let mut two = None;
    let mut first = f64::INFINITY;
    for k in 0..1000 {
        let t = 0.1 * k as f64;
        if t >= 50.0 && two.is_none() {
            let n = &mut s.world.tree.nodes[root.get()];
            let b = n.bodies[0];
            n.bodies.push(b);
            n.children.resize(5, NodeIdx::NONE);
            n.epoch += 1;
            two = Some(s.promote(4));
        }
        if let Some(i) = two {
            s.put(i, v3(1.0 * LS, 0.0, 30.0 * LS), Vec3::ZERO);
        }
        s.say(t, root);
        let by = s.known.by_light(s.key(root), Place { at: v3(0.0, 0.0, 1.0), turn: Quat::IDENTITY });
        assert!(by.get(s.key(one)).is_some());
        if two.is_some_and(|i| by.get(s.key(i)).is_some()) {
            first = first.min(t);
        }
    }
    println!("  made at 50 s, 30 light seconds off, first seen at {first:.1} s");
    assert!(first >= 79.9 && first < 82.0, "first seen at {first} s");
}

/// What never stops changing is kept no finer than a thirtieth of how long ago it
/// was, and what is seen of it is never newer than its light and that much older at
/// most.
#[test]
fn a_flicker_is_kept_as_finely_as_it_is_old() {
    let mut s = Stage::of(1);
    let root = s.world.tree.root;
    let star = s.promote(0);
    s.put(star, v3(0.0, 0.0, 90.0 * LS), Vec3::ZERO);
    let mut late = 0.0f64;
    for k in 0..6000 {
        let t = 0.1 * k as f64;
        // Its light says when it left.
        s.world.tree.nodes[star.get()].matter.luminosity = 1e20 * (0.05 * t).exp();
        s.say(t, root);
        if t < 95.0 {
            continue;
        }
        for off in [3.0, 30.0, 90.0] {
            let camera = v3(0.0, 0.0, (90.0 - off) * LS);
            let by = s.known.by_light(s.key(root), Place { at: camera, turn: Quat::IDENTITY });
            let left = (by.get(s.key(star)).unwrap().facts.luminosity / 1e20).ln() / 0.05;
            assert!(left <= t - off + 0.01, "at {t} s, {off} light seconds off, it is seen as it was at {left:.2} s");
            late = late.max((t - off - left - 0.3) / off);
        }
    }
    let kept = s.known.get(s.key(star)).unwrap().past.moments().len();
    println!("  {kept} moments of 6000, and late by {late:.3} of the way");
    assert!(late > 0.01 && late < 1.0 / 30.0 && kept < 400, "{kept} moments, late by {late:.3} of the way");
}
