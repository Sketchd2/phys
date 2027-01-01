//! Phase 7's done-when: a lake, a beach under a tide and a planet from a loose
//! ball, all drawn through one path and checked by their pixels.
//!
//! Each opens one of the engine's own tests, as `phys-view test` does, and draws
//! what it sends off-screen. Nothing here is told what it is looking at: what a
//! picture *should* have in it is worked out from the decoded scene.

use std::time::Duration;

use phys::math::{v3, Vec3};
use phys::view::{Described, Place, SheetView};
use phys_program::camera::Camera;
use phys_program::gpu::{Image, Offscreen};
use phys_program::hud::Words;
use phys_program::launch::{self, Running};
use phys_program::net;
use phys_program::optics::Approximate;
use phys_program::picture::{pick, Picture};
use phys_program::session::{attend, Hands, Session};
use phys_program::worlds;

const WIDE: u32 = 640;
const HIGH: u32 = 480;

/// Run one of the engine's tests until `until` has seen enough of it.
fn watch(file: &str, test: &str, until: impl FnMut(&mut Session) -> bool) -> Session {
    let program = launch::build(file).expect("the test builds");
    let (address, events) = net::listen("127.0.0.1:0").expect("a port");
    let mut running = Running(launch::run(&program, Some(test), &address.to_string(), true).expect("it runs"));
    let s = attend(&events, Some(&mut running), Duration::from_secs(300), until).expect("it came");
    assert!(s.over.is_none(), "the test was over first: {:?}", s.over);
    s
}

/// The same picture on every machine that has an adapter made of software, and
/// one good enough on a machine that has not.
fn screen() -> Offscreen {
    let mut s = Offscreen::new(WIDE, HIGH, true).or_else(|_| Offscreen::new(WIDE, HIGH, false)).expect("something to draw on");
    s.renderer.ruled = false;
    s
}

fn picture(s: &mut Session) -> Picture {
    s.picture(&Approximate, WIDE, HIGH)
}

/// The same with nothing left out of it.
fn whole_picture(s: &mut Session) -> Picture {
    s.whole = true;
    let p = picture(s);
    s.whole = false;
    p
}

/// The pixel a place in the scene's frame is at, if it is on the screen.
fn pixel(s: &Session, at: Vec3) -> Option<(u32, u32)> {
    let c = s.camera.as_ref()?;
    let Place { at: eye, turn } = c.pose(&s.known)?;
    let p = turn.conjugate().rotate(at - eye);
    let f = 0.5 * HIGH as f64 / (0.5 * c.fov).tan();
    let (x, y) = (0.5 * WIDE as f64 + f * p.x / -p.z, 0.5 * HIGH as f64 - f * p.y / -p.z);
    (p.z < 0.0 && x >= 0.0 && y >= 0.0 && x < WIDE as f64 && y < HIGH as f64).then_some((x as u32, y as u32))
}

fn apart(a: [u8; 3], b: [u8; 3]) -> i32 {
    (0..3).map(|k| (a[k] as i32 - b[k] as i32).abs()).max().unwrap_or(0)
}

/// Stand over the middle of a sheet and look down on all of it.
fn over_the_sheet(s: &mut Session) -> (Place, SheetView) {
    let (under, sheet) = s
        .known
        .iter()
        .filter_map(|(_, h)| match &h.described {
            Some(Described::Sheet(x)) => Some((h.facts.parent, x.clone())),
            _ => None,
        })
        // Every piece of the ground may have one. The finest.
        .min_by(|a, b| a.1.dx.total_cmp(&b.1.dx))
        .expect("a sheet");
    let r = s.known.get(under).expect("its ground").facts.radius;
    s.camera = Some(Camera::new(under, sheet.up.scale(2.2 * r), Vec3::ZERO - sheet.up, sheet.u));
    (s.known.get(under).unwrap().place, sheet)
}

/// Where a column's own bed is, in the scene's frame.
fn bed(place: Place, s: &SheetView, i: usize, j: usize, over: f64) -> Vec3 {
    let k = j * s.nx as usize + i;
    let p = s.corner + s.u.scale(i as f64 * s.dx) + s.v.scale(j as f64 * s.dx) + s.up.scale(s.bed[k] as f64 + over);
    place.at + place.turn.rotate(p)
}

/// Look down on the finest sheet with its water and without, and count: wet
/// columns, those of them where taking the water away changes the picture, dry
/// columns, and those of them where it does.
///
/// A column counts as wet or dry only where its neighbours are too, so that an
/// edge a pixel out is not a mistake; and between a twentieth of a millimetre and
/// one, where water is let fade out, it counts as neither.
fn where_the_water_shows(s: &mut Session, screen: &mut Offscreen) -> [i32; 4] {
    let (place, sheet) = over_the_sheet(s);
    let mut p = picture(s);
    let with = screen.shoot(&p, &Words::none());
    p.water_faces.clear();
    let without = screen.shoot(&p, &Words::none());
    let (nx, ny) = (sheet.nx as usize, sheet.ny as usize);
    let deep = |i: usize, j: usize| sheet.depth[j * nx + i] as f64;
    let [mut wet, mut seen, mut dry, mut wrong] = [0; 4];
    for j in 2..ny - 2 {
        for i in 2..nx - 2 {
            if !sheet.bed[j * nx + i].is_finite() {
                continue;
            }
            let Some((x, y)) = pixel(s, bed(place, &sheet, i, j, deep(i, j))) else { continue };
            let changed = apart(with.at(x, y), without.at(x, y)) > 3;
            let around = (j - 2..=j + 2).flat_map(|b| (i - 2..=i + 2).map(move |a| (a, b)));
            let most = around.clone().map(|(a, b)| deep(a, b)).fold(0.0, f64::max);
            let least = around.map(|(a, b)| deep(a, b)).fold(f64::INFINITY, f64::min);
            if least > 1e-3 {
                wet += 1;
                seen += changed as i32;
            } else if most < 5e-5 {
                dry += 1;
                wrong += changed as i32;
            }
        }
    }
    println!("  {seen} of {wet} wet columns show water, {wrong} of {dry} dry ones do");
    [wet, seen, dry, wrong]
}

#[test]
fn a_lake_is_seen_where_its_water_stands_and_nowhere_else() {
    let mut s = watch("lake", "rain_on_a_basin_stands_as_a_lake", |s| s.known.number >= 40);
    let [wet, seen, dry, wrong] = where_the_water_shows(&mut s, &mut screen());
    assert!(wet > 500 && dry > 300, "the lake covers part of the patch: {wet} wet, {dry} dry");
    assert_eq!((seen, wrong), (wet, 0), "water that does not show, or is not there");
    from_in_it(&mut s);
    nothing_is_missed(&mut s);
}

/// In the deepest of a sheet the camera is under water, and as far as there is; over it
/// and under its bed it is in none.
fn from_in_it(s: &mut Session) {
    let (place, sheet) = over_the_sheet(s);
    let k = (0..sheet.depth.len()).max_by(|a, b| sheet.depth[*a].total_cmp(&sheet.depth[*b])).unwrap();
    let deep = sheet.depth[k] as f64;
    let (i, j) = (k % sheet.nx as usize, k / sheet.nx as usize);
    for up in [0.1, 0.6, 1.5, -0.5] {
        let to = bed(place, &sheet, i, j, up * deep);
        let c = s.camera.as_mut().unwrap();
        c.at = place.turn.conjugate().rotate(to - place.at);
        let under = picture(s).under;
        assert_eq!(under.is_some(), (0.0..1.0).contains(&up), "{up} of the way up {deep} m");
        if let Some(u) = under {
            assert!((u.over / ((1.0 - up) * deep) - 1.0).abs() < 0.05, "{} m under at {up} of {deep}", u.over);
        }
    }
}

/// From the other side of the world the beach and the moon over it are not worked
/// out, and the picture is the same to the pixel as if they had been; and coming
/// round to where the moon rises, neither it nor the ground at the edge is lost
/// before it is out of sight.
fn nothing_hidden_is_worked_out(s: &mut Session) {
    let mut screen = screen();
    let moon = s.known.iter().find(|(_, h)| h.facts.mass > 1e22 && h.facts.mass < 1e23).map(|(_, h)| h.place.at);
    let speck = |h: &phys_program::client::Held, k: usize| {
        let p = h.specks[k].at(h.carry(s.known.instant));
        h.place.at + h.place.turn.rotate(v3(p[0] as f64, p[1] as f64, p[2] as f64).scale(h.facts.radius))
    };
    let loose = || s.known.iter().find_map(|(_, h)| (0..h.specks.len()).find(|&k| h.specks[k].mass > 1e22 && h.specks[k].mass < 1e23).map(|k| speck(h, k)));
    let moon = moon.or_else(loose).expect("a moon");
    let (key, earth) = s.known.iter().find(|(_, h)| h.ground().is_some_and(|g| g.face == phys::recipe::WHOLE_BALL)).expect("a world");
    let (key, r, into) = (*key, earth.facts.radius, earth.place.turn.conjugate());
    let to_moon = into.rotate(moon - earth.place.at).unit();
    let side = to_moon.cross(v3(0.31, 0.2, 0.93)).unit();
    // Drawn as a ball or as haze, as it is made of what is said of it.
    let there = |p: &Picture| p.balls.len() + p.puffs.len();
    let (mut fewer, mut same, mut clear) = (0, 0, 0);
    for far in [1.02, 1.5, 6.0] {
        // Where the moon would go behind the edge, as an angle from right behind, if
        // it were endlessly far; it is near enough to go 0.016 on from there.
        let edge = (1.0f64 / far).asin();
        for turn in [0.0, 0.5 * edge, edge - 0.006, edge - 0.004, edge - 0.002, edge, edge + 0.012, edge + 0.016, edge + 0.02] {
            // Behind the world, off its line to the moon by that much, looking at
            // the moon.
            let at = to_moon.scale(-far * r * turn.cos()) + side.scale(far * r * turn.sin());
            s.camera = Some(Camera::new(key, at, (to_moon.scale((moon - s.known.get(key).unwrap().place.at).norm()) - at).unit(), side));
            let (mut whole, mut shown) = (whole_picture(s), picture(s));
            // The air is wider than the world, and the moon is dim through it.
            whole.airs.clear();
            shown.airs.clear();
            assert_eq!((shown.exposure, shown.fov), (whole.exposure, whole.fov));
            let (a, b) = (screen.shoot(&whole, &Words::none()), screen.shoot(&shown, &Words::none()));
            let differ = (0..WIDE * HIGH).filter(|i| a.at(i % WIDE, i / WIDE) != b.at(i % WIDE, i / WIDE)).count();
            assert_eq!(differ, 0, "pixels, {far} radii out and {turn} from the moon's line");
            if turn == 0.0 {
                assert!(there(&whole) > 0 && !whole.water.is_empty(), "nothing is there to be hidden: {} things, {} of water", there(&whole), whole.water.len());
                assert_eq!((there(&shown), shown.water.len()), (0, 0), "the moon and the beach's water, from behind the world");
            }
            if turn > edge + 0.018 {
                whole.balls.clear();
                whole.puffs.clear();
                let none = screen.shoot(&whole, &Words::none());
                let moon = (0..WIDE * HIGH).filter(|i| a.at(i % WIDE, i / WIDE) != none.at(i % WIDE, i / WIDE)).count();
                println!("  {far} radii out, clear of the edge: {moon} pixels of moon");
                clear += (moon > 5) as usize;
                whole = whole_picture(s);
            }
            if there(&shown) < there(&whole) { fewer += 1 } else { same += 1 }
        }
    }
    // And from over the beach it is in front of the world, and there.
    let (_, sheet) = over_the_sheet(s);
    let on = s.camera.as_ref().unwrap().anchor;
    s.camera = Some(Camera::new(on, sheet.up.scale(50.0), Vec3::ZERO - sheet.up, sheet.u));
    let (whole, shown) = (whole_picture(s), picture(s));
    assert!(!whole.water.is_empty());
    assert_eq!(shown.water.len(), whole.water.len(), "corners of the beach's water, from over it");
    println!("  the moon left out {fewer} times and not {same}");
    assert_eq!(clear, 3, "of 3 places to see the moon from, clear of the edge");
    assert!(fewer > 6 && same > 3, "the moon left out {fewer} times and not {same}");
}

/// All the way down to an Earth, looking about, the picture is the same to the pixel
/// as with nothing left out of it.
#[test]
fn nothing_is_lost_on_the_way_down() {
    let (at, events) = net::listen("127.0.0.1:0").expect("a port");
    worlds::named("earth").expect("an Earth").open(at.to_string(), 1).expect("it opens");
    let mut screen = screen();
    let (mut down, mut frames, mut bare, mut fewest, mut lowest, mut seams) = (0, 0, 0, f64::INFINITY, f64::INFINITY, 0);
    attend(&events, None, Duration::from_secs(120), |s| {
        frames += 1;
        picture(s);
        // The ground comes up under the camera a little at a time.
        if frames < 14 {
            return false;
        }
        frames = 0;
        let straight = s.camera.clone();
        // Straight down, then up to the horizon, then about it.
        for (yaw, pitch) in [(0.0, 0.0), (0.0, 0.8), (0.0, 0.6), (1.6, 0.0), (1.6, 0.0)] {
            s.step(0.0, &Hands { look: [yaw, pitch], ..Default::default() }, true);
            let (mut whole, mut shown) = (whole_picture(s), picture(s));
            // It opens over the sea, which would cover any ground that was lost.
            for p in [&mut whole, &mut shown] {
                p.water_faces.clear();
                p.seas.clear();
                p.airs.clear();
            }
            let (a, b) = (screen.shoot(&whole, &Words::none()), screen.shoot(&shown, &Words::none()));
            let differ = (0..WIDE * HIGH).filter(|i| a.at(i % WIDE, i / WIDE) != b.at(i % WIDE, i / WIDE)).count();
            let ground = (0..WIDE * HIGH).filter(|i| a.at(i % WIDE, i / WIDE).iter().any(|c| *c > 20)).count();
            bare += (ground > 1000) as usize;
            println!("  {:.2e} m up: {} corners of {}, {ground} pixels of ground, {differ} differ", shown.nearest, shown.ground.len(), whole.ground.len());
            assert_eq!(differ, 0, "pixels of {ground}, {:.2e} m up", shown.nearest);
            // Going round the sun at 30 km/s with the ground, none of that is seen
            // in it, and there is no seam between one piece and the next.
            s.by_light = true;
            let mut light = picture(s);
            s.by_light = false;
            light.water_faces.clear();
            light.seas.clear();
            light.airs.clear();
            let (far, _) = levels(&b, &screen.shoot(&light, &Words::none()));
            let many = far.iter().filter(|l| **l > 3).count();
            seams = seams.max(many);
            assert!(many <= 20, "{many} pixels between the ground as it is and by its light, {:.2e} m up", shown.nearest);
            lowest = lowest.min(shown.nearest);
            fewest = fewest.min(shown.ground.len() as f64 / whole.ground.len().max(1) as f64);
        }
        // The wheel goes by what the last picture had in the middle of it.
        s.camera = straight;
        picture(s);
        if down == 5 {
            return true;
        }
        for _ in 0..3 {
            s.step(1.0, &Hands { wheel: [10.0, 15.0, 15.0, 15.0, 15.0][down] / 3.0, ..Default::default() }, true);
            picture(s);
        }
        down += 1;
        false
    })
    .expect("it came");
    println!("  {seams} pixels at most between the ground as it is and by its light");
    assert!(bare >= 20, "ground in sight in only {bare} of 30");
    assert!(down == 5 && lowest < 100.0 && fewest < 0.2, "{down} steps down to {lowest} m, and {fewest:.2} of the corners at the least");
}

/// How far apart two pictures are, in levels of 255: the worst of each pixel's
/// colours, least first; and how much brighter all of the second is.
fn levels(a: &Image, b: &Image) -> (Vec<i32>, f64) {
    let each = || (0..WIDE * HIGH).map(|i| (a.at(i % WIDE, i / WIDE), b.at(i % WIDE, i / WIDE)));
    let mut far: Vec<i32> = each().map(|(a, b)| apart(a, b)).collect();
    far.sort_unstable();
    let sum = |c: [u8; 3]| c.iter().map(|x| *x as f64).sum::<f64>();
    let (x, y) = each().fold((0.0, 0.0), |s, (a, b)| (s.0 + sum(a), s.1 + sum(b)));
    (far, y / x)
}

/// A crowd is gone through by where its bodies are, and those that are close
/// beside how soft they are drawn are drawn as one. What is left out for being
/// out of sight changes nothing at all; what is drawn together cannot be told by
/// looking; and what is nearest, and what is in the middle, are as they were.
#[test]
fn a_crowd_drawn_in_groups_looks_as_it_did() {
    for (world, wheels, fewer) in [("galaxy", vec![8.0, 10.0, 20.0], 0.5), ("cloud", vec![5.0, 8.0], 0.9)] {
        let (at, events) = net::listen("127.0.0.1:0").expect("a port");
        worlds::named(world).expect("it is on the shelf").open(at.to_string(), 1).expect("it opens");
        let mut screen = screen();
        let (mut step, mut frames, mut least, mut stood) = (0, 0, 1.0f64, 0);
        attend(&events, None, Duration::from_secs(120), |s| {
            frames += 1;
            picture(s);
            // What is near is brought out a node at a time.
            if frames < 14 {
                return false;
            }
            frames = 0;
            let whole = whole_picture(s);
            s.single = true;
            let sight = picture(s);
            s.single = false;
            let shown = picture(s);
            let [a, b, c] = [&whole, &sight, &shown].map(|p| screen.shoot(p, &Words::none()));
            let ((exact, _), (far, brighter)) = (levels(&a, &b), levels(&a, &c));
            let (most, nearly) = (far[far.len() - 1], far[far.len() * 999 / 1000]);
            println!("  {world} {step}: {} drawn, {} in sight, {} together; 99.9% within {nearly} levels and all within {most}, {brighter:.4} as bright", whole.puffs.len(), sight.puffs.len(), shown.puffs.len());
            assert!(far.len() > 0 && a.at(WIDE / 2, HIGH / 2) != [0; 3], "a crowd in the middle");
            assert_eq!(exact[exact.len() - 1], 0, "levels, for what was out of sight");
            assert!(most <= 24 && nearly <= 6 && (brighter - 1.0).abs() < 0.01, "{world} {step}: drawn together it can be told");
            assert_eq!((whole.nearest, whole.middle), (sight.nearest, sight.middle));
            assert_eq!((whole.nearest, whole.middle), (shown.nearest, shown.middle));
            the_same_is_met(s);
            by_its_light(s, &mut screen);
            nodes_are_not_their_bodies(s, &mut screen);
            least = least.min(shown.puffs.len() as f64 / whole.puffs.len() as f64);
            stood = s.known.promoted.len();
            if step == wheels.len() {
                return true;
            }
            for _ in 0..3 {
                s.step(1.0, &Hands { wheel: wheels[step] / 3.0, ..Default::default() }, true);
                picture(s);
            }
            step += 1;
            false
        })
        .expect("it came");
        assert!(stood > 5, "nodes stand among the bodies");
        assert!(least < fewer, "{least:.2} of them drawn at the least");
    }
}

/// The same of what is seen by the light that has arrived: nothing out of sight is
/// missed, and the groups cannot be told.
fn by_its_light(s: &mut Session, screen: &mut Offscreen) {
    let now = picture(s);
    s.by_light = true;
    let whole = whole_picture(s);
    s.single = true;
    let sight = picture(s);
    s.single = false;
    let shown = picture(s);
    s.by_light = false;
    let [now, a, b, c] = [&now, &whole, &sight, &shown].map(|p| screen.shoot(p, &Words::none()));
    let ((moved, _), (exact, _), (far, brighter)) = (levels(&now, &a), levels(&a, &b), levels(&a, &c));
    println!("  by its light: {} levels from as it is, {} for what is out of sight, {} for the groups", moved[moved.len() - 1], exact[exact.len() - 1], far[far.len() - 1]);
    assert!(moved[moved.len() - 1] > 0, "it is another picture");
    assert_eq!(exact[exact.len() - 1], 0, "levels, for what was out of sight");
    assert!(far[far.len() - 1] <= 24 && (brighter - 1.0).abs() < 0.01, "drawn together it can be told");
    assert_eq!((whole.nearest, whole.middle), (shown.nearest, shown.middle));
}

/// A body that is a node is drawn as the node and not as well as it: from here,
/// and from so far that all of them are in groups.
fn nodes_are_not_their_bodies(s: &mut Session, screen: &mut Offscreen) {
    let here = s.camera.clone();
    let root = s.known.iter().max_by(|a, b| a.1.facts.radius.total_cmp(&b.1.facts.radius)).map(|(k, _)| *k).unwrap();
    for far in [0.0, 40.0, 4000.0] {
        if far > 0.0 {
            let r = s.known.get(root).unwrap().facts.radius;
            s.camera = Some(Camera::new(root, v3(0.0, 0.0, far * r), v3(0.0, 0.0, -1.0), v3(0.0, 1.0, 0.0)));
        }
        let pose = s.camera.as_ref().unwrap().pose(&s.known).unwrap();
        let whole = whole_picture(s);
        let drawn: std::collections::HashSet<(u32, u32)> = whole.puffs.iter().map(|p| (p.dist.to_bits(), p.ratio.to_bits())).collect();
        // Told by how far they are, which from furthest off is all the same.
        for (node, slot) in s.known.promoted.keys().filter(|_| far < 100.0) {
            let h = s.known.get(*node).unwrap();
            let Some(b) = h.speck_in(*slot).map(|k| &h.specks[k]) else { continue };
            let (r, p) = (h.facts.radius, b.at(h.carry(s.known.instant)));
            let d = (h.place.at + h.place.turn.rotate(v3(p[0] as f64, p[1] as f64, p[2] as f64).scale(r)) - pose.at).norm();
            assert!(!drawn.contains(&(((d) as f32).to_bits(), ((b.radius as f64 * r / d) as f32).to_bits())), "a node's body is drawn as well as the node, {far} radii off");
        }
        // A haze takes as much from what is behind it, of each colour, however it
        // is drawn: one body over in eight thousand would be more than this.
        s.single = true;
        let sight = picture(s);
        s.single = false;
        let shown = picture(s);
        let all = |p: &Picture| -> f64 {
            let least = 2.0 * (0.5 * p.fov).tan() / HIGH as f64 / phys_program::gpu::FINER as f64;
            let hazes = p.puffs.iter().filter(|q| q.point == 0.0);
            hazes.map(|q| q.colour.iter().map(|c| *c as f64).sum::<f64>() * q.depth as f64 * (q.ratio as f64).max(least).powi(2)).sum()
        };
        let (one, together) = (all(&sight), all(&shown));
        assert!((together - one).abs() <= 2e-5 * one, "{} of it taken, {far} radii off with {} nodes", together / one, s.known.promoted.len());
        assert!(far == 0.0 || shown.puffs.len() < sight.puffs.len(), "groups, from far off");
        let (far_off, _) = levels(&screen.shoot(&sight, &Words::none()), &screen.shoot(&shown, &Words::none()));
        // All of it is one dot from the furthest off, and a crowd of stars none of
        // which is let be too faint to see is brighter there than their light.
        assert!(far > 100.0 || far_off[far_off.len() - 1] <= 24, "{} levels, {far} radii off", far_off[far_off.len() - 1]);
    }
    s.camera = here;
    picture(s);
}

/// What a ray meets among the bodies is what going through every one of them says.
fn the_same_is_met(s: &Session) {
    let pose = s.camera.as_ref().unwrap().pose(&s.known).unwrap();
    let mut met = 0;
    for k in 0..60 {
        let ray = v3(0.55 * (k as f64 * 0.754).sin(), 0.4 * (k as f64 * 1.37).cos(), -1.0).unit();
        let way = pose.turn.rotate(ray);
        let mut first = f64::INFINITY;
        for (&key, h) in s.known.iter() {
            for (i, b) in h.specks.iter().enumerate() {
                if s.known.child_in(key, h.slot_of(i)).is_some() {
                    continue;
                }
                let (r, p) = (h.facts.radius, b.at(h.carry(s.known.instant)));
                let to = h.place.at + h.place.turn.rotate(v3(p[0] as f64, p[1] as f64, p[2] as f64).scale(r)) - pose.at;
                let (along, size) = (to.dot(way), b.radius as f64 * r);
                let miss = (to - way.scale(along)).norm();
                if along > 0.0 && miss < size + 0.004 * along && to.norm() > size {
                    first = first.min(along - (size * size - miss * miss).max(0.0).sqrt());
                }
            }
        }
        let hit = pick(&s.known, &pose, ray).map_or(f64::INFINITY, |h| h.distance);
        met += first.is_finite() as usize;
        assert!(hit == first || (hit / first - 1.0).abs() < 1e-6, "ray {k} meets something {hit:.4e} m off, and the first of them all is {first:.4e}");
    }
    assert!(met > 20, "{met} of 60 rays met anything");
}

/// What is to one side of the screen is not worked out, and the picture is the
/// same to the pixel as if it had been: looking all round from just over the
/// ground, where most of it is to one side.
fn nothing_is_missed(s: &mut Session) {
    let mut screen = screen();
    let (_, sheet) = over_the_sheet(s);
    let under = s.camera.as_ref().unwrap().anchor;
    let (mut all, mut some) = (0, 0);
    for k in 0..12 {
        let (sin, cos) = (k as f64 * std::f64::consts::TAU / 12.0).sin_cos();
        let down = [0.05, 0.4, 1.2][k % 3];
        let look = sheet.u.scale(cos) + sheet.v.scale(sin) - sheet.up.scale(down);
        s.camera = Some(Camera::new(under, sheet.up.scale([0.1, 0.6][k % 2]), look, sheet.up));
        let whole = whole_picture(s);
        let shown = picture(s);
        (all, some) = (all + whole.ground.len(), some + shown.ground.len());
        let (a, b) = (screen.shoot(&whole, &Words::none()), screen.shoot(&shown, &Words::none()));
        let differ = (0..WIDE * HIGH).filter(|i| a.at(i % WIDE, i / WIDE) != b.at(i % WIDE, i / WIDE)).count();
        assert_eq!(differ, 0, "pixels, looking {k} twelfths of the way round");
    }
    println!("  {some} corners of the ground worked out, of {all}");
    assert!(5 * some < 4 * all, "{some} of {all}");
}

#[test]
fn a_beach_has_its_sea_over_it_and_its_air_over_that() {
    let mut s = watch("tidal_beach", "a_beach_under_a_tide_for_a_year", |s| {
        // Until the sea is over part of the beach: 1458 of its 3025
        // columns, and 0.10 m at the deepest.
        s.known.iter().any(|(_, h)| match &h.described {
            Some(Described::Sheet(x)) if x.dx < 0.1 => x.depth.iter().filter(|d| **d > 1e-3).count() > 1000,
            _ => false,
        })
    });
    let mut screen = screen();
    let [wet, seen, dry, wrong] = where_the_water_shows(&mut s, &mut screen);
    assert!(wet > 500 && dry > 300, "the sea covers part of the beach: {wet} wet, {dry} dry");
    assert_eq!((seen, wrong), (wet, 0), "water that does not show, or is not there");
    nothing_hidden_is_worked_out(&mut s);
    let (_, sheet) = over_the_sheet(&mut s);
    let p = picture(&mut s);
    assert_eq!((p.seas.len(), p.airs.len()), (1, 1), "a sea and an air");

    // Along the shore: sky above the horizon, the shore below it, and the sky is blue
    // because of the air and black without it.
    let eye = s.camera.as_ref().unwrap().clone();
    s.camera = Some(Camera::new(eye.anchor, eye.at, sheet.u, sheet.up));
    let mut p = picture(&mut s);
    let out = screen.shoot(&p, &Words::none());
    p.airs.clear();
    let airless = screen.shoot(&p, &Words::none());
    let (up, below) = ((WIDE / 2, HIGH / 8), (WIDE / 2, HIGH * 7 / 8));
    let sky = out.at(up.0, up.1);
    println!("  sky {sky:?}, without its air {:?}, shore {:?}", airless.at(up.0, up.1), out.at(below.0, below.1));
    assert!(sky[2] > 40 && sky[2] as f64 > 1.2 * sky[0] as f64, "a sky that is not blue: {sky:?}");
    assert!(airless.at(up.0, up.1).iter().all(|c| *c < 12), "something else is up there");
    assert!(apart(out.at(below.0, below.1), sky) > 20, "no telling the shore from the sky");
}

/// Pixels that are not the dark behind everything, and how far the furthest is
/// from the middle.
fn lit(i: &Image) -> (usize, f64) {
    let mut n = 0;
    let mut far = 0.0f64;
    for y in 0..i.height {
        for x in 0..i.width {
            if i.at(x, y).iter().any(|c| *c > 24) {
                n += 1;
                let (dx, dy) = (x as f64 + 0.5 - 0.5 * i.width as f64, y as f64 + 0.5 - 0.5 * i.height as f64);
                far = far.max((dx * dx + dy * dy).sqrt());
            }
        }
    }
    (n, far)
}

#[test]
fn a_loose_ball_becomes_a_planet_on_the_screen() {
    let mut screen = screen();
    let mut loose = None;
    let mut s = watch("accretion", "a_loose_ball_of_matter_in_orbit_becomes_a_planet", |s| {
        if loose.is_none() && s.known.number >= 3 {
            let p = s.picture(&Approximate, WIDE, HIGH);
            loose = Some((lit(&screen.shoot(&p, &Words::none())), p.balls.len()));
        }
        s.known.number > 3 && s.known.iter().any(|(_, h)| h.ground().is_some())
    });
    let ((n, far), balls) = loose.expect("it was loose first");
    let filled = n as f64 / (std::f64::consts::PI * far * far);
    println!("  {balls} balls, {:.0}% of the round they lie in", 100.0 * filled);
    assert!(balls > 200 && filled < 0.8, "a loose ball has gaps in it: {balls} balls, {filled:.2}");

    // The planet, from three of its radii back.
    let (key, sphere) = s.known.iter().find_map(|(k, h)| Some((*k, h.ground()?.sphere))).expect("ground");
    s.camera = Some(Camera::new(key, v3(0.0, 0.0, 3.0 * sphere), v3(0.0, 0.0, -1.0), v3(0.0, 1.0, 0.0)));
    let p = picture(&mut s);
    let shot = screen.shoot(&p, &Words::none());
    let (n, far) = lit(&shot);
    let f = 0.5 * HIGH as f64 / (0.5 * p.fov).tan();
    let edge = f * (1.0f64 / 3.0).asin().tan();
    let whole = std::f64::consts::PI * edge * edge;
    let hot = shot.at(WIDE / 2, HIGH / 2);
    println!("  a disc {far:.1} pixels in radius against {edge:.1}, {:.1}% filled, glowing {hot:?}", 100.0 * n as f64 / whole);
    assert!((far - edge).abs() < 2.0, "a planet {edge:.1} pixels in radius is drawn {far:.1}");
    assert!((n as f64 / whole - 1.0).abs() < 0.02, "it is round, and whole");
    // 1740 K: orange, which is Planck's doing.
    assert!(hot[0] > hot[1] && hot[1] > hot[2], "rock at that heat is orange: {hot:?}");
}
