//! A viewer in another program, looking into a running world.
//!
//! What has to hold for a test to be opened in one: that nothing about the
//! world is different for being watched, that a test needs nothing said in it,
//! and that where things are said to be is where the engine has them.

use std::collections::HashMap;
use std::net::TcpListener;

use phys::chem::{Mixture, Phase};
use phys::engine::World;
use phys::erode::Deviation;
use phys::ids::{NodeIdx, PathKey};
use phys::material::substances;
use phys::math::{v3, Vec3};
use phys::observe::{Interaction, Observer};
use phys::sampler::{MassSpectrum, Profile, SampleSpec};
use phys::state::{BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::Tier;
use phys::view::{self, Client, Described, Scene, ViewRequest, Volume};
use phys::watch::{self, Ask, Eye, FromViewer, FromWorld, Hello};

const EARTH: f64 = 5.97e24;
const RADIUS: f64 = 6.371e6;
const CELLS: usize = 54;

/// A dry, turning Earth, an observer a metre over its ground, a bowl under them
/// and — when it is poured — water in it: `tests/lake.rs`'s basin, turning, so
/// that there is something for a frame to be turned by.
fn a_basin() -> (World, NodeIdx, Mixture) {
    let site = v3(0.6123, 0.0217, 0.7).unit();
    let spec = SampleSpec::new(CELLS * CELLS + 1, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain);
    let planet = Matter::neutral(EARTH, RADIUS, 290.0, Composition::crustal());
    let mut w = World::new(Tree::new(11, planet, Tier::Planetary, spec), 20.0);
    let earth = w.tree.root;
    let silica = w.substances.intern(substances::silica_arrangement()).unwrap();
    let h2o = w.substances.intern(substances::water_arrangement()).unwrap();
    let mut mix = Mixture::new();
    mix.add(silica, Phase::Solid, 1.0);
    let composition = mix.composition(&w.substances).0;
    {
        let n = &mut w.tree.nodes[earth.get()];
        n.matter = Matter::neutral(EARTH, RADIUS, 290.0, composition);
        n.matter.spin = v3(0.0, 0.0, std::f64::consts::TAU / 86_164.0 * n.matter.moment_of_inertia());
        n.sync_spin_rate();
    }
    w.set_mixture(earth, mix);
    assert!(w.assess_surface(earth), "an Earth has ground");
    w.add_observer(Observer { anchor: earth, offset: site.scale(RADIUS + 1.0), look: site.scale(-1.0), angular_resolution: 1.5, ..Default::default() });
    w.approach();
    let (patch, half) = the_patch(&w);
    let up = Vec3::ZERO - w.tree.nodes[patch.get()].gravity.unit();
    w.observers[0] = Observer { anchor: patch, offset: up, look: Vec3::ZERO - up, angular_resolution: 1.5, ..Default::default() };
    if let Some(m) = w.tree.nodes[patch.get()].morphology.as_mut() {
        m.field.push(Deviation::reshaped(0.0, 0.0, 0.8 * half, -0.03));
    }
    w.tree.refine(patch);
    let mut water = Mixture::new();
    water.add(h2o, Phase::Liquid, 1.0);
    w.pace_fixed(1.0);
    (w, patch, water)
}

/// The finest piece of ground there is, and its half-width.
fn the_patch(w: &World) -> (NodeIdx, f64) {
    w.tree
        .nodes
        .iter()
        .enumerate()
        .filter(|(_, n)| n.alive)
        .filter_map(|(i, n)| match n.morphology.as_ref().and_then(|m| m.recipe.as_ref()) {
            Some(phys::recipe::Recipe::Tiled(t)) if !t.is_ball() => Some((NodeIdx(i as u32), t.field_half())),
            _ => None,
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .expect("the observer reached the ground")
}

/// Twelve frames, with water poured part-way.
fn run(w: &mut World, patch: NodeIdx, water: Mixture) {
    twelve_frames(w, patch, water, |w| {
        w.step_frame(1.0e6);
    });
}

/// The same, for a world that is to be held against another.
///
/// The engine learns how fast the machine is and plans each frame by it, so a
/// world run on a busy one is not the same world twice, watched or not: of 12
/// processes run at once on four cores, 7 saw it come out two ways. With nothing
/// learned from one frame to the next, all 12 agree.
fn run_alike(w: &mut World, patch: NodeIdx, water: Mixture) {
    twelve_frames(w, patch, water, |w| {
        w.budget = phys::budget::FrameBudget::ups(20.0);
        w.step_frame(5.0e4);
    });
}

fn twelve_frames(w: &mut World, patch: NodeIdx, water: Mixture, step: impl Fn(&mut World)) {
    for f in 0..12 {
        if f == 3 {
            w.interact(Interaction::Pour { target: patch, mass: 229.0, liquid: water });
        }
        step(w);
    }
}

fn saved(w: &mut World) -> Vec<u8> {
    phys::persist::encode(w.view())
}

/// Be a viewer for as long as the world lasts: move the camera at every scene,
/// from the ground to orbit, and pause and step now and then. Returns what the
/// world said of itself and every scene it sent.
fn view_until_it_ends(at: TcpListener, first: Ask) -> (Hello, Vec<Scene>) {
    let (mut stream, _) = at.accept().expect("the world connects");
    let hello = match watch::from_world(&mut stream) {
        Ok(FromWorld::Hello(h)) => h,
        other => panic!("the first thing a world says is who it is, not {other:?}"),
    };
    let anchor = hello.observers.first().map(|e| e.anchor).unwrap_or(hello.root);
    let mut ask = Ask { eye: Eye { anchor, at: v3(0.0, 0.0, 1.0), look: v3(0.0, 0.0, -1.0) }, limit: 0.0, ..first };
    let mut scenes = Vec::new();
    loop {
        if watch::send(&mut stream, &FromViewer::Ask(ask).encode()).is_err() {
            break;
        }
        let Ok(FromWorld::Shown(s)) = watch::from_world(&mut stream) else { break };
        scenes.push(view::decode(&s.scene).expect("a scene decodes"));
        ask.taken = s.number;
        let n = scenes.len();
        ask.eye.at = v3(0.1, 0.2, 1.0).scale(10f64.powi(n as i32 % 8));
        ask.paused = n % 3 == 0;
        ask.steps += ask.paused as u32;
    }
    (hello, scenes)
}

/// **Watching does not change the physics.** The same world run with nobody
/// looking and with a viewer flying about it, pausing it and stepping it, saves
/// to the same bytes.
#[test]
fn a_watched_world_is_the_same_world() {
    let (mut alone, patch, water) = a_basin();
    run_alike(&mut alone, patch, water);
    let alone = saved(&mut alone);

    let at = TcpListener::bind("127.0.0.1:0").unwrap();
    let address = at.local_addr().unwrap().to_string();
    let viewer = std::thread::spawn(move || view_until_it_ends(at, Ask::default()));
    let (mut w, patch, water) = a_basin();
    w.open_to(&address, "a basin", false).expect("the viewer is there");
    run_alike(&mut w, patch, water);
    let watched = saved(&mut w);
    assert!(w.is_watched(), "the viewer was lost part-way, so this compares nothing");
    drop(w);
    let (hello, scenes) = viewer.join().unwrap();

    assert_eq!(hello.name, "a basin");
    assert!(!hello.steerable);
    assert_eq!(hello.observers.len(), 1, "the world already had an observer, and said where");
    assert!(scenes.len() >= 12, "the viewer saw {} scenes of twelve frames", scenes.len());
    assert!(alone == watched, "being watched changed the world");
}

/// **What cannot be seen goes on all the same.** A viewer leaves out of its
/// picture what is behind it, to one side, or behind a planet; the world is never
/// told, and is the same world whichever way it is looked at from one place.
///
/// Two worlds, because one is not enough. Water running into a bowl is moving, and
/// is worked out whoever is there; a galaxy's stars are worked out only for there
/// being somebody near, and an engine that forgot what was behind the camera
/// passed on the bowl alone.
#[test]
fn a_world_goes_on_behind_your_back() {
    let told = |mut w: World, was: Vec3| {
        // Where it was looking is part of what is saved, and is not the world.
        w.observers[0].look = was;
        (w.stats.bodies_stepped, w.tree.materialised_bodies(), saved(&mut w))
    };
    let turned = |w: &mut World, away: bool| {
        let was = w.observers[0].look;
        w.observers[0].look = if away { Vec3::ZERO - was } else { was };
        was
    };
    let bowl = |away| {
        let (mut w, patch, water) = a_basin();
        let was = turned(&mut w, away);
        run_alike(&mut w, patch, water);
        told(w, was)
    };
    let stars = |away| {
        let mut w = World::new(phys::engine::galaxy(0xAB1E, 1e9), 20.0);
        let (root, horizon) = (w.tree.root, 1e4 * phys::units::YEAR);
        w.add_observer(Observer { anchor: root, offset: v3(8.0 * phys::units::KPC, 0.0, 0.0), look: v3(-1.0, 0.0, 0.0), angular_resolution: 1e-8, horizon, ..Default::default() });
        w.gate = phys::causal::CausalGate::new(1e6 * phys::units::YEAR);
        let was = turned(&mut w, away);
        for _ in 0..4 {
            w.budget = phys::budget::FrameBudget::ups(20.0);
            w.step_frame(1.0e6);
        }
        told(w, was)
    };
    for (what, at_it, away) in [("a bowl", bowl(false), bowl(true)), ("a galaxy", stars(false), stars(true))] {
        println!("  {what}: {} bodies, {} steps of one, looked at; {} and {} looked away from", at_it.1, at_it.0, away.1, away.0);
        assert!(at_it.1 > 0, "{what} was not worked out, so this compares nothing");
        assert!(at_it == away, "{what} was different for being looked away from");
    }
}

/// See everything there is to see and touch nothing: how many frames had been
/// run at each scene.
fn count_frames(at: TcpListener) -> Vec<u64> {
    let (mut stream, _) = at.accept().expect("the world connects");
    let Ok(FromWorld::Hello(hello)) = watch::from_world(&mut stream) else { panic!("no hello") };
    let mut ask = Ask { eye: Eye { anchor: hello.root, at: v3(0.0, 0.0, 1.0), look: v3(0.0, 0.0, -1.0) }, limit: 0.0, ..Ask::default() };
    let mut seen = Vec::new();
    while watch::send(&mut stream, &FromViewer::Ask(ask).encode()).is_ok() {
        let Ok(FromWorld::Shown(s)) = watch::from_world(&mut stream) else { break };
        seen.push(view::decode(&s.scene).expect("a scene decodes").world.frames);
        ask.taken = s.number;
    }
    seen
}

/// **Advancing one node by hand is a frame to a viewer too**, which is all that
/// a ball loose in a box or water in a bucket ever does; and the nodes a frame
/// advances are not frames of their own, or a viewer would see half a frame.
#[test]
fn a_node_advanced_by_hand_is_seen_and_a_frame_is_seen_once() {
    let by_hand = |w: &mut World, patch: NodeIdx| {
        for _ in 0..12 {
            w.advance_node(patch, 1e-7);
        }
    };
    let (mut alone, patch, _) = a_basin();
    by_hand(&mut alone, patch);
    let alone = saved(&mut alone);

    let watched = |go: &mut dyn FnMut(&mut World, NodeIdx, Mixture)| {
        let at = TcpListener::bind("127.0.0.1:0").unwrap();
        let address = at.local_addr().unwrap().to_string();
        let viewer = std::thread::spawn(move || count_frames(at));
        let (mut w, patch, water) = a_basin();
        w.open_to(&address, "a basin", false).expect("the viewer is there");
        go(&mut w, patch, water);
        assert!(w.is_watched(), "the viewer was lost part-way");
        let saved = saved(&mut w);
        drop(w);
        (saved, viewer.join().unwrap())
    };
    let (saved, seen) = watched(&mut |w, patch, _| by_hand(w, patch));
    assert_eq!(saved, alone, "watching changed what advancing a node does");
    assert!(seen.len() > 1, "a node was advanced twelve times and seen {} times", seen.len());

    let (_, seen) = watched(&mut |w, patch, water| run(w, patch, water));
    assert!(seen.len() > 1 && seen.windows(2).all(|p| p[1] > p[0]), "a frame seen more than once: {seen:?}");
}

/// **A test needs nothing said in it.** This binary, run again with the
/// variable set and told to run one ordinary test, turns up at the address
/// under that test's name.
#[test]
fn a_test_is_opened_by_the_variable_alone() {
    let at = TcpListener::bind("127.0.0.1:0").unwrap();
    let address = at.local_addr().unwrap().to_string();
    let mut test = std::process::Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "an_ordinary_test", "--include-ignored"])
        .env(watch::WATCH, &address)
        .stdout(std::process::Stdio::null())
        .spawn()
        .unwrap();
    let (hello, scenes) = view_until_it_ends(at, Ask::default());
    assert!(test.wait().unwrap().success(), "the test it opened failed");
    assert_eq!(hello.name, "an_ordinary_test");
    assert!(!hello.steerable, "a test may be watched and not steered");
    assert!(!scenes.is_empty());
}

#[test]
fn an_ordinary_test() {
    let (mut w, patch, water) = a_basin();
    run(&mut w, patch, water);
}

/// A viewer that goes away leaves the world running.
#[test]
fn a_viewer_that_leaves_is_not_waited_for() {
    let at = TcpListener::bind("127.0.0.1:0").unwrap();
    let address = at.local_addr().unwrap().to_string();
    let viewer = std::thread::spawn(move || {
        let (mut stream, _) = at.accept().unwrap();
        let _ = watch::from_world(&mut stream);
        // Paused, and then gone.
        watch::send(&mut stream, &FromViewer::Ask(Ask { paused: true, ..Default::default() }).encode()).unwrap();
        let _ = watch::from_world(&mut stream);
    });
    let (mut w, ..) = a_basin();
    w.open_to(&address, "left", false).unwrap();
    for _ in 0..3 {
        w.step_frame(1.0e6);
    }
    viewer.join().unwrap();
    assert_eq!(w.stats.frames, 3);
    assert!(!w.is_watched());
}

/// Everything around a camera on the ground, up to the planet it is on, stands
/// where the engine has it, in the camera's own axes.
#[test]
fn a_node_is_placed_where_the_engine_has_it() {
    let (mut w, patch, water) = a_basin();
    run(&mut w, patch, water);
    let req = ViewRequest {
        volume: Some(Volume { detail_angle: 0.0, max_nodes: 4096, ..Default::default() }),
        placed: true,
        outward: true,
        ..ViewRequest::of(patch)
    };
    let scene = view::decode(&view::encode(&w.render(&req))).unwrap();
    let live = w.tree.nodes.iter().filter(|n| n.alive).count();
    assert_eq!(scene.nodes.len(), live, "looking outward from a patch of ground finds everything there is");
    assert!(live >= 6, "a planet, the pieces of it down to a metre, and a lake");
    let by_key: HashMap<PathKey, NodeIdx> =
        w.tree.nodes.iter().enumerate().filter(|(_, n)| n.alive).map(|(i, n)| (n.key, NodeIdx(i as u32))).collect();
    let into = w.tree.facing(patch).conjugate();
    let mut furthest = 0.0f64;
    for n in &scene.nodes {
        let idx = by_key[&n.facts.key];
        let place = n.place.expect("places were asked for");
        let sep = w.tree.separation(patch, Vec3::ZERO, idx, Vec3::ZERO);
        let off = (place.at - into.rotate(sep.value)).norm();
        // The two walk the same chain in opposite directions, so they may differ
        // by the rounding of the numbers in it.
        assert!(off <= 1e-14 * RADIUS + 1e-15 * sep.value.norm(), "{} is {off:.3e} m out", n.facts.key);
        let turn = into.then(w.tree.facing(idx)).conjugate().then(place.turn).angle();
        assert!(turn < 1e-7, "{} faces {turn:.3e} rad out", n.facts.key);
        furthest = furthest.max(sep.value.norm());
    }
    assert!(furthest > 1.0e6, "the planet's centre is a planet's radius away");
}

/// The ground a client is told of and the bed its water stands on are the same
/// surface, and the bowl that was cut in it is there.
#[test]
fn the_ground_described_is_the_ground_the_water_stands_on() {
    let (mut w, patch, water) = a_basin();
    run(&mut w, patch, water);
    let req = ViewRequest {
        volume: Some(Volume::default()),
        placed: true,
        outward: true,
        ..ViewRequest::of(patch)
    };
    let scene = view::decode(&view::encode(&w.render(&req))).unwrap();
    let ground = scene
        .nodes
        .iter()
        .find_map(|n| match &n.described {
            Some(Described::Ground(g)) if n.facts.key == scene.node().key => Some(g.clone()),
            _ => None,
        })
        .expect("the patch says it is ground");
    let sheet = scene
        .nodes
        .iter()
        .find_map(|n| match &n.described {
            Some(Described::Sheet(s)) => Some(s.clone()),
            _ => None,
        })
        .expect("the water says it is a sheet");
    let n = ground.cells as usize;
    assert_eq!(ground.heights.len(), n * n);
    let lowest = ground.heights.iter().cloned().fold(f32::INFINITY, f32::min);
    let highest = ground.heights.iter().cloned().fold(f32::NEG_INFINITY, f32::max);
    assert!((highest - lowest - 0.03).abs() < 0.01, "a bowl three centimetres deep: {lowest} to {highest} m");

    // Each cell, put where a client puts it, against the bed under it.
    let (frame, side) = (rule(&ground).frame(), sheet.dx);
    let (mut worst, mut met) = (0.0f64, 0);
    for c in 0..n * n {
        let dir = cell_direction(&ground, c);
        let at = frame.conjugate().rotate(dir.scale(ground.sphere + ground.heights[c] as f64) - ground.centre);
        let d = at - sheet.corner;
        let (i, j) = ((d.dot(sheet.u) / side).round(), (d.dot(sheet.v) / side).round());
        if i < 0.0 || j < 0.0 || i >= sheet.nx as f64 || j >= sheet.ny as f64 {
            continue;
        }
        let bed = sheet.bed[j as usize * sheet.nx as usize + i as usize];
        // The bed is a column's highest member, so at the edge of a step it is
        // the cell beside; the slope of the bowl is what that can differ by.
        if bed.is_finite() {
            met += 1;
            worst = worst.max((at.dot(sheet.up) - bed as f64).abs());
        }
    }
    assert!(met > n * n / 2, "only {met} cells met the bed");
    assert!(worst < 1.0e-3, "the ground and the water's bed are {worst:.2e} m apart");
}

fn rule(g: &view::GroundView) -> phys::recipe::Tiled {
    phys::recipe::Tiled {
        density: 0.0,
        sphere: g.sphere,
        face: g.face,
        level: g.level,
        u: g.u,
        v: g.v,
        cells: g.cells as _,
        side: g.side,
        depth: g.depth,
        relief: [0.0; 8],
    }
}

fn cell_direction(g: &view::GroundView, c: usize) -> Vec3 {
    rule(g).child(c).unwrap().centre_direction()
}

/// A client told of a world as it runs holds, at every frame, what it would be
/// told if it asked for everything afresh.
#[test]
fn a_client_told_of_changes_knows_what_the_ground_and_water_are() {
    let (mut w, patch, water) = a_basin();
    let req = ViewRequest {
        volume: Some(Volume::default()),
        placed: true,
        outward: true,
        ..ViewRequest::of(patch)
    };
    let mut client = Client::new();
    let mut known: HashMap<PathKey, Described> = HashMap::new();
    let mut substances = std::collections::BTreeSet::new();
    let (mut told, mut asked) = (0, 0);
    for f in 0..12 {
        if f == 3 {
            w.interact(Interaction::Pour { target: patch, mass: 229.0, liquid: water });
        }
        w.step_frame(1.0e6);
        let s = view::decode(&client.frame_encoded(&w, &req).1).unwrap();
        for k in &s.dropped {
            known.remove(k);
        }
        for x in &s.substances {
            assert!(substances.insert(x.id), "{} was told twice", x.hill());
        }
        for n in &s.nodes {
            if let Some(d) = &n.described {
                told += 1;
                known.insert(n.facts.key, d.clone());
            }
        }
        for n in &w.render(&req).nodes {
            let Some(d) = &n.described else { continue };
            asked += 1;
            // Compared as they go on the wire: a dry column's bed is NaN, which
            // is equal to nothing.
            let held = known.get(&n.facts.key).map(|k| format!("{k:?}"));
            assert_eq!(held, Some(format!("{d:?}")), "frame {f}: the client's {} is stale", n.facts.key);
        }
    }
    assert!(substances.len() >= 2, "silica and water");
    assert!(told < asked, "nothing was ever left unsaid: {told} of {asked}");
}

/// A world a viewer steers is a function of what it was asked: its inputs,
/// played back into the same world, make the same world — and the viewer's
/// camera is what brought the ground up under it.
#[test]
fn a_steered_world_is_its_inputs() {
    let build = || {
        let (mut w, ..) = a_basin();
        // Somebody else's eye would descend the ground for it.
        w.observers.clear();
        // What a world with much to do gets done in a frame hangs on how busy the machine is, but in an experiment.
        w.experiment(Some(1.0e6));
        w
    };
    let at = TcpListener::bind("127.0.0.1:0").unwrap();
    let address = at.local_addr().unwrap().to_string();
    let viewer = std::thread::spawn(move || view_until_it_ends(at, Ask { rate: 0.5, resolution: 0.02, ..Default::default() }));
    let mut w = build();
    w.open_to(&address, "steered", true).unwrap();
    let started = w.time;
    for _ in 0..12 {
        w.step_frame(1.0e6);
    }
    let covered = w.time - started;
    let log = w.inputs().expect("it is watched").clone();
    let steered = saved(&mut w);
    let approaches = w.stats.approaches;
    drop(w);
    viewer.join().unwrap();
    assert!((covered - 6.0).abs() < 1e-9, "at half its rate twelve one-second frames are six seconds, not {covered}");
    assert!(approaches > 0, "the viewer's camera did not bring the ground up");
    assert!(log.entries.iter().filter(|(_, i)| matches!(i, watch::Input::Look { .. })).count() > 3);

    let log = watch::InputLog::decode(&log.encode()).unwrap();
    let mut again = build();
    log.replay(&mut again, 12, 1.0e6);
    assert!(saved(&mut again) == steered, "the inputs do not reproduce the world");
}

/// A steered world whose viewer has gone can be opened again, and is one world
/// throughout: one log of inputs that still makes it, and one camera in it.
#[test]
fn a_world_opened_a_second_time_goes_on_from_where_it_was() {
    let build = || {
        let (mut w, ..) = a_basin();
        w.observers.clear();
        w.experiment(Some(1.0e6));
        w
    };
    let mut w = build();
    let mut inputs = Vec::new();
    for (rate, resolution) in [(0.5, 0.3), (2.0, 0.2)] {
        let at = TcpListener::bind("127.0.0.1:0").unwrap();
        let address = at.local_addr().unwrap().to_string();
        // It takes three scenes and goes.
        let viewer = std::thread::spawn(move || {
            let (mut s, _) = at.accept().unwrap();
            let mut taken = 0;
            while taken < 3 {
                if let FromWorld::Shown(x) = watch::from_world(&mut s).unwrap() {
                    taken = x.number;
                }
                let ask = Ask { rate, resolution, taken, limit: 0.0, ..Default::default() };
                watch::send(&mut s, &FromViewer::Ask(ask).encode()).unwrap();
            }
        });
        w.open_to(&address, "steered", true).unwrap();
        while w.is_watched() {
            w.step_frame(1.0e6);
        }
        viewer.join().unwrap();
        inputs.push(w.inputs().expect("it has been watched").entries.len());
    }
    assert!(inputs[0] > 1 && inputs[1] > inputs[0], "the log did not go on: {inputs:?}");
    assert_eq!(w.observers.len(), 1, "one camera");
    let (frames, log) = (w.stats.frames, w.inputs().unwrap().clone());
    let mut again = build();
    log.replay(&mut again, frames, 1.0e6);
    assert!(saved(&mut again) == saved(&mut w), "the inputs of both do not reproduce the world");
}

/// **A thing seen from its own middle, and then from outside, arrives whole; and
/// it is seen to move when it is advanced by hand.** A viewer's first scene is
/// asked for from a node's very centre, where the angle it covers is not a
/// number, and forty-eight walls of a box were sent as eight and left at that.
#[test]
fn a_thing_is_sent_whole_and_sent_again_when_it_moves() {
    let matter = Matter::neutral(1.0e3, 12.0, 290.0, Composition::crustal());
    let spec = SampleSpec::new(2, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain);
    let mut w = World::new(Tree::new(5, matter, Tier::Continuum, spec), 20.0);
    let root = w.tree.root;
    w.tree.refine(root);
    let thing = w.tree.promote(root, 0, SampleSpec::new(48, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain));
    w.tree.nodes[thing.get()].motion.offset = Vec3::ZERO;
    w.tree.refine(thing);
    let other = w.tree.promote(root, 1, SampleSpec::new(8, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain));
    w.tree.refine(other);
    let key = w.tree.nodes[thing.get()].key;

    let sent = |client: &mut Client, w: &World, eye: [f64; 3], bodies: usize| {
        let volume = Volume { eye, reach: f64::INFINITY, detail_angle: 1e-3, max_nodes: 64 };
        let scene = client.frame(w, &ViewRequest { node: root, max_bodies: bodies, volume: Some(volume), placed: true, outward: true, ..Default::default() });
        scene.nodes.iter().find(|n| n.facts.key == key).map(|n| n.detail.specks().len()).expect("it is in the scene")
    };
    let (middle, outside, plenty) = ([0.0; 3], [0.0, 0.0, 2.0], 200_000);
    let mut client = Client::new();
    assert_eq!(sent(&mut client, &w, middle, plenty), 48, "seen from its middle");
    assert_eq!(sent(&mut client, &w, outside, plenty), 0, "it has it already");
    w.advance_node(thing, 1e-9);
    assert_eq!(sent(&mut client, &w, outside, plenty), 48, "it was advanced");

    let mut client = Client::new();
    let few = sent(&mut client, &w, outside, 20);
    assert!(few > 0 && few < 48, "there was room for {few} of 48");
    assert_eq!(sent(&mut client, &w, outside, plenty), 48, "and now there is room for all of them");
    assert_eq!(sent(&mut client, &w, outside, plenty), 0, "once");
}
