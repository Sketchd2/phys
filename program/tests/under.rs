//! Water, from both sides of its surface: that it can be gone through, that the
//! ground under a sea is at the bottom of it, and that what is behind it is seen, and
//! seen where light by way of it would show it.

use std::time::Duration;

use phys::chem::{Arrangement, Bond, Element, Mixture, Order, Phase};
use phys::engine::World;
use phys::math::{v3, Quat, Vec3};
use phys::sampler::{MassSpectrum, Profile, SampleSpec};
use phys::state::{BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::Tier;
use phys::view::{self, Client, Described, ViewRequest, Volume};
use phys_program::camera::Camera;
use phys_program::client::{Arrival, Known};
use phys_program::gpu::{Image, Offscreen};
use phys_program::hud::Words;
use phys_program::net;
use phys_program::optics::Approximate;
use phys_program::picture::{compose, Ball, Choices, Lamp, Light, Picture, Puff, Under};
use phys_program::session::{attend, Hands, Session};
use phys_program::worlds;

const WIDE: u32 = 480;
const HIGH: u32 = 480;

fn screen() -> Offscreen {
    Offscreen::new(WIDE, HIGH, true).or_else(|_| Offscreen::new(WIDE, HIGH, false)).expect("something to draw with")
}

fn earth(mut then: impl FnMut(&mut Session) -> bool) {
    let (at, events) = net::listen("127.0.0.1:0").expect("a port");
    worlds::named("earth").expect("an Earth").open(at.to_string(), 1).expect("it opens");
    attend(&events, None, Duration::from_secs(120), |s| {
        s.picture(&Approximate, WIDE, HIGH);
        then(s)
    })
    .expect("it came");
}

/// Stand so high over the sea; and how high that is.
fn stand(s: &mut Session, over: f64) {
    let c = s.camera.as_ref().unwrap();
    let pose = c.pose(&s.known).unwrap();
    let (middle, radius) = s
        .known
        .iter()
        .find_map(|(_, h)| match &h.described {
            Some(Described::Sea(x)) => Some((s.known.get(h.facts.parent)?.place.at, x.radius)),
            _ => None,
        })
        .expect("a sea");
    let to = middle + (pose.at - middle).unit().scale(radius + over);
    let on = s.known.get(c.anchor).unwrap().place;
    let at = on.turn.conjugate().rotate(to - on.at);
    s.camera.as_mut().unwrap().at = at;
}

/// Look so far over the horizon, radians.
fn look(s: &mut Session, up: f64) {
    for by in [-3.2, 1.55 + up] {
        s.step(0.0, &Hands { look: [0.0, by], ..Default::default() }, true);
    }
}

fn differ(a: &Image, b: &Image) -> usize {
    differ_within(a, b, f64::INFINITY)
}

/// The same of what is so many dots from the middle.
fn differ_within(a: &Image, b: &Image, reach: f64) -> usize {
    let near = |i: &u32| ((i % WIDE) as f64 + 0.5 - 0.5 * WIDE as f64).hypot((i / WIDE) as f64 + 0.5 - 0.5 * HIGH as f64) < reach;
    (0..WIDE * HIGH).filter(near).filter(|i| (0..3).any(|k| (a.at(i % WIDE, i / WIDE)[k] as i32 - b.at(i % WIDE, i / WIDE)[k] as i32).abs() > 2)).count()
}

/// However fine the ground comes, none of it is seen through 2.8 km of water, and it
/// is there at the bottom.
#[test]
fn the_ground_under_a_sea_is_at_the_bottom_of_it() {
    let mut screen = screen();
    let (mut frames, mut step, mut fines) = (0, 0, vec![]);
    let heights = [9000.0, 700.0, 20.0, -2700.0];
    earth(|s| {
        frames += 1;
        if frames < 25 {
            if frames == 1 {
                stand(s, heights[step]);
            }
            return false;
        }
        frames = 0;
        for up in [-1.5, -0.7, -0.1] {
            look(s, up);
            let mut p = s.picture(&Approximate, WIDE, HIGH);
            assert!(!p.ground_faces.is_empty(), "there is ground");
            let with = screen.shoot(&p, &Words::none());
            p.ground_faces.clear();
            let n = differ(&with, &screen.shoot(&p, &Words::none()));
            println!("  {} m over the sea, looking {up}: {n} dots of ground", heights[step]);
            if heights[step] > 0.0 {
                assert_eq!(n, 0, "dots of ground, {} m up", heights[step]);
            } else if up == -1.5 {
                assert!(n > (WIDE * HIGH / 2) as usize, "the bottom is there to be seen: {n}");
            }
        }
        fines.push(s.known.iter().filter_map(|(_, h)| h.ground().map(|g| g.side / g.cells as f64)).fold(f64::INFINITY, f64::min));
        step += 1;
        step == heights.len()
    });
    println!("  the finest ground, m a cell: {fines:?}");
    // Finer than the sea is deep, or this is no test of it; and as fine as is seen from
    // here to the bottom, not to the surface.
    assert!(fines[0] < 1000.0 && fines[2] > 0.5 && fines[3] < 0.1);
}

/// Flying straight down goes into the sea, to its bottom, and out of it again, and so
/// does the wheel; and none of it takes for ever.
#[test]
fn water_is_gone_into_and_out_of() {
    let mut first = true;
    earth(|s| {
        if std::mem::take(&mut first) {
            return false;
        }
        for wheel in [false, true] {
            let on = |s: &mut Session| {
                let hands = if wheel { Hands { wheel: 1.0, ..Default::default() } } else { Hands { fly: [0.0, 0.0, 1.0], ..Default::default() } };
                s.step(if wheel { 0.0 } else { 0.1 }, &hands, true);
                s.picture(&Approximate, WIDE, HIGH)
            };
            stand(s, 1000.0);
            look(s, -1.55);
            s.picture(&Approximate, WIDE, HIGH);
            let mut down = 0;
            loop {
                let p = on(s);
                down += 1;
                assert!(down < 200, "{:?} under, and no further", p.under.map(|u| u.over));
                if p.under.is_some_and(|u| u.over > 2700.0) {
                    break;
                }
            }
            stand(s, -200.0);
            look(s, 1.5);
            s.picture(&Approximate, WIDE, HIGH);
            let mut up = 0;
            while on(s).under.is_some() {
                up += 1;
                assert!(up < 100, "it does not come out");
            }
            println!("  {}: down in {down}, out in {up}", if wheel { "the wheel" } else { "flying" });
        }
        true
    });
}

/// Clear water a metre and a half under its surface, and nothing in it.
fn water() -> Picture {
    let under = Under {
        up: [0.0, 1.0, 0.0],
        over: 1.5,
        deep: 1e4,
        bed: [0.0; 3],
        absorbs: [0.05; 3],
        scatters: [0.0; 3],
        index: 1.333,
        slope: 0.0,
        phase: 0.0,
        wave: [0.0; 3],
        left: [1.0; 3],
        slant: 0.0,
    };
    Picture { under: Some(under), fov: 1.5, nearest: 1.0, exposure: 1.0, up: [0.0, 1.0, 0.0], light: Some(Light { dir: [0.0, 1.0, 0.0], dist: 1e30, colour: [1.0; 3], lamp: true }), ..Default::default() }
}

fn glowing(at: Vec3, r: f64, light: f32) -> Ball {
    let d = at.norm();
    let u = at.unit();
    Ball { dir: [u.x, u.y, u.z].map(|x| x as f32), dist: d as f32, ratio: (r / d) as f32, clear: (1.0 - (r / d).powi(2)) as f32, rough: 1.0, metal: 0.0, albedo: [0.0; 3], pad: 0.0, glow: [light; 3], gas: 0.0 }
}

/// The middle of what is lit, across and up as sines of nothing: `x/z` and `y/z`; and
/// how bright the brightest of it is.
fn spot(i: &Image, fov: f64) -> Option<([f64; 2], u8)> {
    let t = (0.5 * fov).tan();
    let (mut at, mut all, mut top) = ([0.0; 2], 0.0, 0);
    for y in 0..HIGH {
        for x in 0..WIDE {
            let v = i.at(x, y)[1];
            top = top.max(v);
            if v > 40 {
                let w = v as f64;
                at[0] += w * ((x as f64 + 0.5) / WIDE as f64 * 2.0 - 1.0) * t;
                at[1] += w * (1.0 - (y as f64 + 0.5) / HIGH as f64 * 2.0) * t;
                all += w;
            }
        }
    }
    (all > 0.0).then(|| (at.map(|x| x / all), top))
}

/// A light over the water is seen from under it higher up than it is, by Snell's law.
/// One in the water is seen where it is, and fainter the further off.
#[test]
fn what_is_over_water_is_seen_from_under_it_where_its_light_comes_from() {
    let mut screen = screen();
    for slope in [0.25f64, 0.6, 1.2] {
        // So far over the horizon it is, as seen from the air. The camera looks up, or
        // nothing over the water would be on the screen: it is all in a cone.
        let (up, tilt) = (slope.atan(), 0.9f64);
        let mut p = water();
        p.up = [0.0, tilt.cos() as f32, tilt.sin() as f32];
        p.under.as_mut().unwrap().up = p.up;
        p.balls = vec![glowing(v3(0.0, (up - tilt).sin(), (up - tilt).cos()).scale(1e6), 2.5e4, 3.0)];
        let (at, _) = spot(&screen.shoot(&p, &Words::none()), p.fov).expect("it is seen");
        let water = (up.cos() / 1.333).acos();
        let seen = at[1].atan() + tilt;
        println!("  a light {up:.3} up is seen {seen:.3} up, and by Snell's law {water:.3}");
        assert!((seen - water).abs() < 0.01 && at[0].abs() < 0.01, "{seen} for {water}");
    }
    let mut last = 255;
    for off in [5.0, 15.0, 30.0] {
        let mut p = water();
        let to = v3(0.2, -0.3, 1.0);
        p.balls = vec![glowing(to.unit().scale(off), 0.05 * off, 1.0)];
        let (at, top) = spot(&screen.shoot(&p, &Words::none()), p.fov).expect("it is seen");
        println!("  one in the water {off} m off is seen at {at:?}, as bright as {top}");
        assert!((at[0] - 0.2).abs() < 0.01 && (at[1] + 0.3).abs() < 0.01);
        assert!(top + 10 < last, "it is no fainter");
        last = top;
    }
}

/// What is behind a drop of water is seen through it, and so is what is behind that.
#[test]
fn a_drop_is_seen_through() {
    let mut screen = screen();
    let drop = |off: f32, depth: f32| Puff { dir: [0.0, 0.0, 1.0], dist: off, ratio: 0.3, depth, point: -1.0, pad: 0.0, colour: [0.0; 3], pad2: 1.333 };
    let mut see = |puffs: Vec<Puff>| {
        let p = Picture { fov: 1.0, nearest: 1.0, exposure: 1.0, balls: vec![glowing(v3(0.0, 0.0, 10.0), 1.0, 0.5)], puffs, ..Default::default() };
        screen.shoot(&p, &Words::none()).at(WIDE / 2, HIGH / 2)[1] as i32
    };
    let (none, clear, two, dark, behind) = (see(vec![]), see(vec![drop(5.0, 0.01)]), see(vec![drop(6.0, 0.01), drop(5.0, 0.01)]), see(vec![drop(5.0, 4.0)]), see(vec![drop(50.0, 4.0)]));
    println!("  a light by itself {none}, through a drop {clear}, through two {two}, through a dark one {dark}, before one {behind}");
    assert!(none > 100 && clear > none * 9 / 10 && two > none * 8 / 10 && dark < none / 2 && behind == none);
}

/// The same from a world: a drop in front of a stone, both nodes. Of water it shows the
/// stone and does not hold the camera up; of ice it does neither. Drawn as itself, and as
/// the one body in it.
#[test]
fn a_drop_in_a_world_does_not_hide_what_is_behind_it() {
    let see = |phase: Phase, stone: bool, within: bool| {
        let spec = SampleSpec::new(2, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain);
        let mut w = World::new(Tree::new(7, Matter::neutral(1.0, 10.0, 300.0, Composition::solar()), Tier::Continuum, spec), 20.0);
        let mut made = |atoms: &[u8], bonds: &[(u8, u8)], order| {
            w.substances.intern(Arrangement::molecule(atoms.iter().map(|z| Element(*z)).collect(), bonds.iter().map(|b| Bond::new(b.0 as _, b.1 as _, order)).collect())).expect("it analyses")
        };
        let (water, rock) = (made(&[8, 1, 1], &[(0, 1), (0, 2)], Order::Single), made(&[14, 8, 8], &[(0, 1), (0, 2)], Order::Double));
        let root = w.tree.root;
        w.tree.refine(root);
        for (slot, (of, phase, density, at, radius)) in [(water, phase, 1000.0, 3.0, 0.5), (rock, Phase::Solid, 2600.0, 6.0, 0.25)].into_iter().enumerate() {
            let i = w.tree.promote(root, slot, SampleSpec::new(1, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain));
            let n = &mut w.tree.nodes[i.get()];
            (n.motion.velocity, n.motion.spin_rate, n.motion.orientation) = (Vec3::ZERO, Vec3::ZERO, Quat::IDENTITY);
            // Without it, it is behind the camera.
            n.motion.offset = v3(0.0, 0.0, if slot == 1 && !stone { -at } else { at });
            n.matter.radius = radius;
            n.matter.mass = density * 4.0 / 3.0 * std::f64::consts::PI * n.matter.radius.powi(3);
            n.matter.temperature = if phase == Phase::Liquid { 290.0 } else { 250.0 };
            n.matter.mixture = Mixture::new();
            n.matter.mixture.add(of, phase, 1.0);
        }
        let on = w.tree.nodes[root.get()].key;
        let ask = ViewRequest { volume: Some(Volume { detail_angle: 1e-9, max_nodes: 64, ..Default::default() }), placed: true, outward: true, ..ViewRequest::of(root) };
        let mut scene = view::decode(&Client::new().frame_encoded(&w, &ask).1).expect("it decodes");
        if within {
            scene.materialise().expect("it is made");
        }
        let mut known = Known::default();
        known.take(Arrival { number: 1, frame_seconds: 0.0, bytes: 0, scene });
        let from = |z: f64| {
            let c = Camera::new(on, v3(0.0, 0.0, z), v3(0.0, 0.0, 1.0), v3(0.0, 1.0, 0.0));
            compose(&known, &c, &Approximate, &Choices { lamp: Lamp::On, fov: 1.0, wide: 1.0, pixel: 1.0 / HIGH as f64, single: false, whole: false })
        };
        let (_, h) = known.iter().find(|(_, h)| (h.place.at.z - 3.0).abs() < 1e-6).expect("it was told");
        assert_eq!(h.specks.len(), within as usize);
        let near = 3.0 - h.facts.radius * h.specks.first().map_or(1.0, |s| s.radius as f64);
        // And how much room there is just before it.
        (from(0.0), near, from(near - 0.01).room)
    };
    let mut screen = screen();
    for (phase, clear, within) in [(Phase::Liquid, true, true), (Phase::Liquid, true, false), (Phase::Solid, false, true), (Phase::Solid, false, false)] {
        let ((with, drop, room), (without, ..)) = (see(phase, true, within), see(phase, false, within));
        // All that is seen by way of the drop, and none of its edge.
        let reach = ((3.0 - drop) / 3.0).asin().tan() / 0.5f64.tan() * 0.5 * HIGH as f64 - 2.0;
        let n = differ_within(&screen.shoot(&with, &Words::none()), &screen.shoot(&without, &Words::none()), reach);
        println!("  {phase:?}: the stone changes {n} dots, nearest {:.2} m, room {:.2} m", with.nearest, with.room);
        assert_eq!(with.puffs.iter().filter(|p| p.point < 0.0).count(), clear as usize);
        assert!((with.nearest - drop).abs() < 1e-6, "{} and not {drop}", with.nearest);
        assert!(if clear { room > 0.1 } else { (room - 0.01).abs() < 1e-6 }, "room for {room} m from 10 mm off");
        assert!(if clear { n > 100 } else { n == 0 }, "{n} dots");
    }
}
