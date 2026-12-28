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
use phys_program::picture::{compose, Ball, Choices, Corner, Lamp, Light, Picture, Puff, Under, WetCorner};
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
    let drop = |off: f32, depth: f32| Puff { dir: [0.0, 0.0, 1.0], dist: off, ratio: 0.3, depth, point: -1.0, bends: 0.0, colour: [0.0; 3], index: 1.333 };
    let mut see = |puffs: Vec<Puff>| {
        let p = Picture { fov: 1.0, nearest: 1.0, exposure: 1.0, balls: vec![glowing(v3(0.0, 0.0, 10.0), 1.0, 0.5)], puffs, ..Default::default() };
        screen.shoot(&p, &Words::none()).at(WIDE / 2, HIGH / 2)[1] as i32
    };
    let (none, clear, two, dark, behind) = (see(vec![]), see(vec![drop(5.0, 0.01)]), see(vec![drop(6.0, 0.01), drop(5.0, 0.01)]), see(vec![drop(5.0, 4.0)]), see(vec![drop(50.0, 4.0)]));
    println!("  a light by itself {none}, through a drop {clear}, through two {two}, through a dark one {dark}, before one {behind}");
    // And a dark one through one that bends what is behind it.
    let bent = see(vec![drop(6.0, 9.0), Puff { ratio: 0.2, bends: 1.0, ..drop(5.0, 0.01) }]);
    println!("  through a dark one behind one that bends {bent}");
    assert!(bent < none / 2, "{bent}");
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
        assert_eq!(with.puffs.iter().filter(|p| p.point < 0.0 && p.bends > 0.0).count(), clear as usize);
        assert!((with.nearest - drop).abs() < 1e-6, "{} and not {drop}", with.nearest);
        assert!(if clear { room > 0.1 } else { (room - 0.01).abs() < 1e-6 }, "room for {room} m from 10 mm off");
        assert!(if clear { n > 5 } else { n == 0 }, "{n} dots");
    }
}

/// The first of the numbers from `a` to `b` where `f` is not below nought, by halving.
fn root(mut a: f64, mut b: f64, f: impl Fn(f64) -> f64) -> f64 {
    for _ in 0..100 {
        let m = 0.5 * (a + b);
        if f(m) < 0.0 { a = m } else { b = m }
    }
    a
}

/// What is in water is seen from over it nearer the surface than it is, by Snell's law:
/// from right above, and aslant, where a stick would look broken.
#[test]
fn what_is_in_water_is_seen_from_over_it_where_its_light_comes_from() {
    let mut screen = screen();
    let mut worst = 0.0f64;
    // Metres to the water, from there down to a light, and to one side; and how far down
    // the camera looks.
    for (over, down, off, tilt) in [(3.0, 2.0, 0.5, 1.5), (3.0, 2.0, 3.0, 1.0), (2.0, 3.0, 6.0, 0.8), (1.0, 2.0, 7.0, 0.5), (0.5, 1.0, 8.0, 0.3)] {
        let up = v3(0.0, f64::cos(tilt), -f64::sin(tilt));
        let on = v3(0.0, f64::sin(tilt), f64::cos(tilt));
        // Down so far, and on so far, in the camera's axes.
        let at = |deep: f64, ahead: f64, aside: f64| on.scale(ahead) - up.scale(deep) + v3(aside, 0.0, 0.0);
        let f = |v: Vec3| [v.x as f32, v.y as f32, v.z as f32];
        let r = 0.012 * at(over + down, off, 0.0).norm();
        // Cut into pieces, none of them behind the camera by much.
        let square = |deep: f64| -> Vec<[f32; 3]> { [(-9.0, -40.0), (-9.0, 40.0), (60.0, 40.0), (60.0, -40.0)].map(|(a, b)| f(at(deep, a, b))).to_vec() };
        let p = Picture {
            fov: 1.5,
            nearest: over,
            exposure: 1.0,
            up: f(up),
            light: Some(Light { dir: f(up), dist: 1e30, colour: [1.0; 3], lamp: true }),
            balls: vec![glowing(at(over + down, off, 0.0), r, 30.0)],
            ground: square(over + down + r).into_iter().map(|at| Corner { at, normal: f(up), cell: [0.0; 2], albedo: [0.0; 3], glow: [0.0; 3] }).collect(),
            ground_faces: vec![0, 1, 2, 0, 2, 3],
            water: square(over).into_iter().map(|at| WetCorner { at, normal: f(up), absorbs: [0.01; 3], index: 1.333, scatters: [0.0; 3], deep: (down + r) as f32 }).collect(),
            water_faces: vec![0, 1, 2, 0, 2, 3],
            ..Default::default()
        };
        let i = screen.shoot(&p, &Words::none());
        // The way down it comes in by, from straight down.
        let to = root(0.0, 1.57, |a| over * a.tan() + down * (a.sin() / 1.333).asin().tan() - off);

        let Some((seen, _)) = bright(&i, 1.5) else { println!("  {down} m down and {off} m off: not seen at all, by Snell's law {to:.3}"); worst = 9.0; continue };
        let seen = std::f64::consts::FRAC_PI_2 - (tilt - seen[1].atan());
        println!("  {down} m down and {off} m off: seen {seen:.3} from straight down, by Snell's law {to:.3}, straight on {:.3}", (off / (over + down)).atan());
        worst = worst.max((seen - to).abs());
    }
    assert!(worst < 0.005, "out by {worst}");
}

/// The middle of what is as bright as anything can be drawn.
fn bright(i: &Image, fov: f64) -> Option<([f64; 2], usize)> {
    let t = (0.5 * fov).tan();
    let (mut at, mut n) = ([0.0; 2], 0);
    for (x, y) in (0..HIGH).flat_map(|y| (0..WIDE).map(move |x| (x, y))) {
        // Sky and glint are not so red as they are blue, or are nowhere near it.
        if i.at(x, y)[0] > 200 {
            at[0] += ((x as f64 + 0.5) / WIDE as f64 * 2.0 - 1.0) * t;
            at[1] += (1.0 - (y as f64 + 0.5) / HIGH as f64 * 2.0) * t;
            n += 1;
        }
    }
    (n > 0).then(|| (at.map(|x| x / n as f64), n))
}

/// Through a drop everything is the other way up, and where a ray in at its front and out
/// at its back comes from.
#[test]
fn what_is_behind_a_drop_is_seen_turned_over_by_it() {
    let mut screen = screen();
    let (drop, r, far) = (2.0, 0.3, 20.0);
    // How high a ray that leaves the camera at an angle is, that far off.
    let goes = |a: f64| {
        let (mut p, mut d) = ([0.0, 0.0], [a.cos(), a.sin()]);
        for ratio in [1.0 / 1.333, 1.333] {
            // To the side of the drop it comes to next.
            let c = [p[0] - drop, p[1]];
            let (b, q) = (c[0] * d[0] + c[1] * d[1], c[0] * c[0] + c[1] * c[1] - r * r);
            let t = if ratio < 1.0 { -b - (b * b - q).sqrt() } else { -b + (b * b - q).sqrt() };
            p = [p[0] + t * d[0], p[1] + t * d[1]];
            // What is along the surface goes on in proportion.
            let n = [(p[0] - drop) / r, p[1] / r];
            let along = [-n[1], n[0]];
            let s = (d[0] * along[0] + d[1] * along[1]) * ratio;
            let c = (1.0 - s * s).sqrt() * (d[0] * n[0] + d[1] * n[1]).signum();
            d = [s * along[0] + c * n[0], s * along[1] + c * n[1]];
        }
        p[1] + d[1] / d[0] * (far - p[0])
    };
    for high in [0.4, 1.0, 1.6] {
        let p = Picture {
            fov: 1.0,
            nearest: 1.0,
            exposure: 1.0,
            balls: vec![glowing(v3(0.0, high, far), 0.6, 3.0)],
            puffs: vec![Puff { dir: [0.0, 0.0, 1.0], dist: drop as f32, ratio: (r / drop) as f32, depth: 0.01, point: -1.0, bends: 1.0, colour: [0.0; 3], index: 1.333 }],
            ..Default::default()
        };
        let want = -root(0.0, 0.14, |a| goes(-a) - high).tan();
        let (seen, n) = bright(&screen.shoot(&p, &Words::none()), p.fov).expect("it is seen");
        println!("  a light {high} m up behind a drop is seen at {:.4}, by Snell's law {want:.4}, {n} dots", seen[1]);
        assert!((seen[1] - want).abs() < 0.004 && seen[0].abs() < 0.004);
    }
}

/// Something over water hides some of what light would come up from, and none of it is
/// taken for the thing itself: over a bed that is all alike there is no ghost beside it.
#[test]
fn what_stands_over_water_leaves_no_ghost_in_it() {
    let mut screen = screen();
    let tilt = 0.7f64;
    let (up, on) = (v3(0.0, tilt.cos(), -tilt.sin()), v3(0.0, tilt.sin(), tilt.cos()));
    let f = |v: Vec3| [v.x as f32, v.y as f32, v.z as f32];
    // So far on from under the camera.
    let square = |deep: f64, far: f64| [(-9.0, -40.0), (-9.0, 40.0), (far, 40.0), (far, -40.0)].map(|(a, b)| f(on.scale(a) - up.scale(deep) + v3(b, 0.0, 0.0)));
    // The bed ends where straight on nothing would be seen behind the top of the thing.
    let mut see = |ball: bool| {
        let p = Picture {
            fov: 1.0,
            nearest: 1.0,
            exposure: 1.0,
            up: f(up),
            light: Some(Light { dir: f(up), dist: 1e30, colour: [1.0; 3], lamp: true }),
            balls: if ball { vec![glowing(on.scale(1.6) - up.scale(1.2), 0.12, 30.0)] } else { vec![] },
            ground: square(3.0, 3.8).into_iter().map(|at| Corner { at, normal: f(up), cell: [0.0; 2], albedo: [0.4; 3], glow: [0.0; 3] }).collect(),
            ground_faces: vec![0, 1, 2, 0, 2, 3],
            water: square(1.5, 60.0).into_iter().map(|at| WetCorner { at, normal: f(up), absorbs: [0.1; 3], index: 1.333, scatters: [0.0; 3], deep: 1.5 }).collect(),
            water_faces: vec![0, 1, 2, 0, 2, 3],
            ..Default::default()
        };
        screen.shoot(&p, &Words::none())
    };
    let (with, without) = (see(true), see(false));
    let to = on.scale(1.6) - up.scale(1.2);
    let half = 0.5 * HIGH as f64 / 0.5f64.tan();
    let (x, y) = (0.5 * WIDE as f64 + half * to.x / to.z, 0.5 * HIGH as f64 - half * to.y / to.z);
    // Its own dots, and a rim for how the edge is smoothed.
    let own = half * 0.12 / to.z * 1.08 + 3.0;
    let bed = without.at(WIDE / 2, HIGH * 3 / 4)[1] as i32;
    let mut most = 0;
    for (i, j) in (0..HIGH).flat_map(|j| (0..WIDE).map(move |i| (i, j))) {
        if (i as f64 + 0.5 - x).hypot(j as f64 + 0.5 - y) > own {
            let (a, b) = (with.at(i, j)[1] as i32, without.at(i, j)[1] as i32);
            // Where there was no bed to be seen, whether there is some behind the thing is
            // not known. It is no more than bed.
            most = most.max(if b > bed - 20 { (a - b).abs() } else { a - bed });
        }
    }
    println!("  beside what stands over water it is as without it to {most} in 255");
    assert!(without.at(WIDE / 2, HIGH / 2)[1] > 60 && with.at(x as u32, y as u32)[1] > 200);
    assert!(most <= 3, "{most}");
}
