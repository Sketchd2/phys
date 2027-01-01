//! A C ABI over the engine, so a browser can drive the real thing.
//!
//! Not a port and not a recording. The `.wasm` this compiles to *is* the engine
//! — the same growth model, the same conservation projection, the same
//! structural solver validated against the analytic truss. A viewer built on it
//! is watching physics happen, not replaying frames somebody exported.
//!
//! Deliberately a raw C ABI rather than a binding generator: nothing here needs
//! a dependency, and the interface is a dozen functions and a few slices of
//! linear memory. The host reads geometry straight out of the module's memory
//! with a typed array.
//!
//! Everything is `f32` on the wire — positions in a node's local frame span a
//! few orders of magnitude, which `f32` holds comfortably, and halving the
//! bytes crossing the boundary matters more than digits nobody will look at.

#![cfg(target_arch = "wasm32")]

use crate::engine::{default_spec, galaxy, World};
use crate::ids::NodeIdx;
use crate::math::{v3, Vec3};
use crate::morph::{Environment, Program};
use crate::solvers::fall::foot_of;
use crate::solvers::structure::{self as st, LoadField, Mechanism};
use crate::state::{Body, BodyKind, Matter};
use crate::units::{Tier, YEAR};
use crate::state::Composition;

/// Everything the host needs to keep between calls.
pub struct Session {
    world: World,
    node: NodeIdx,
    /// Interleaved member geometry: base xyz, tip xyz, radius, stress ratio.
    geometry: Vec<f32>,
    /// Scalar readouts, see `readout_*` indices below.
    readouts: [f32; 24],
    /// Standing conditions, re-applied every step.
    wind: f64,
    wind_dir: Vec3,
    snow_depth: f64,
    snow_density: f64,
    fire_temperature: f64,
    fire_height: f64,
    budget: usize,
    dirty: bool,
    /// Whether the structure is being integrated through real time.
    dynamic: bool,
    /// Wall-clock seconds of dynamics elapsed, for the gust model.
    shake_time: f64,
    /// Current turbulent fluctuation about the mean wind, m/s.
    gust: f64,
    /// Joints broken since the world was created. The per-call count is useless
    /// to watch: a standing load breaks what it can on the first frame and
    /// nothing after, so the live number reads zero while the structure is
    /// visibly coming apart.
    total_broken: u32,
    /// Floats of standing geometry, before any that fell is appended.
    standing_floats: usize,
}

static mut SESSION: Option<Session> = None;

fn session() -> &'static mut Session {
    // Single-threaded by construction: WebAssembly modules instantiated by the
    // viewer have one thread, and every entry point below runs to completion
    // before the host can call again.
    unsafe {
        let s = &raw mut SESSION;
        (*s).as_mut().expect("create() first")
    }
}

/// A planet of the Earth's mass and radius for a page's structures to stand on.
///
/// They used to be promoted straight out of the galaxy, which was right while
/// their weight was the constant `G_EARTH`. Once weight was derived from what a
/// thing is inside (`docs/PLAY.md` D6), they weighed nothing: utilisation read
/// 0.000 under any growth, and a 50 m/s wind broke nothing in twenty trees.
fn ground(world: &mut World) -> NodeIdx {
    let root = world.tree.root;
    world.tree.refine(root);
    let planet = world.tree.promote(root, 7, default_spec(Tier::Planetary));
    let n = &mut world.tree.nodes[planet.get()];
    n.matter = Matter::neutral(EARTH_MASS, EARTH_RADIUS, 290.0, Composition::crustal());
    n.spec.count = 8;
    // Rock, and not a gas that nobody described (`Matter::is_pressing_gas`).
    n.spec.kind = BodyKind::Grain;
    world.tree.refine(planet);
    planet
}

/// Ground and air for something to grow out of, on the planet at `x`, `y` from the top of it.
///
/// Put there beside what the planet is made of, and not made of one of its pieces: an eighth of an Earth turned into a tree
/// left the planet that much lighter at the first save, and the tree was drawn again in a weaker pull with thinner limbs.
fn plot(world: &mut World, planet: NodeIdx, x: f64, y: f64, mass: f64, of: Composition) -> NodeIdx {
    let body = Body { pos: v3(x, y, EARTH_RADIUS), mass, radius: 6.0, temperature: 291.0, composition: of, kind: BodyKind::GasParcel, ..Body::default() };
    let node = world.tree.place(planet, body, default_spec(Tier::Continuum));
    world.tree.nodes[node.get()].matter = Matter::neutral(mass, 6.0, 291.0, of);
    node
}

const EARTH_MASS: f64 = 5.972e24;
const EARTH_RADIUS: f64 = 6.371e6;

/// Create a world with one structure in it, ready to grow.
#[unsafe(no_mangle)]
pub extern "C" fn create(seed: u32, program: u32, reservoir_kg: f32, budget: u32) {
    let mut world = World::new(galaxy(seed as u64 | 0x5EED_0000, 1e9), 20.0);
    let planet = ground(&mut world);
    let prog = match program {
        1 => Program::Coral,
        2 => Program::Tower,
        3 => Program::Wall,
        4 => Program::Terrain,
        5 => Program::Settlement,
        _ => Program::Tree,
    };
    let of = match prog {
        Program::Tree | Program::Coral => Composition::organic(),
        _ => Composition::crustal(),
    };
    let node = plot(&mut world, planet, 0.0, 0.0, reservoir_kg as f64, of);
    world.tree.nodes[node.get()].spec.count = budget as usize;
    // The environment override is what the node actually grows in, so a
    // planned structure's labour rate has to go *in* it. Setting
    // `world.labour_rate` alone was silently ignored, and the tower never left
    // its foundations.
    let env = Environment {
        labour: if prog.is_planned() { 1.0 / (90.0 * 86400.0) } else { 0.0 },
        ..Environment::default()
    };
    world.plant(node, prog, Some(env));
    if prog.is_planned() {
        world.labour_rate = env.labour;
        if let Some(m) = world.tree.nodes[node.get()].morphology.as_mut() {
            m.design_mass = reservoir_kg as f64 * 0.5;
        }
    }
    unsafe {
        let s = &raw mut SESSION;
        *s = Some(Session {
            world,
            node,
            geometry: Vec::new(),
            readouts: [0.0; 24],
            wind: 0.0,
            wind_dir: v3(1.0, 0.0, 0.0),
            snow_depth: 0.0,
            snow_density: 300.0,
            fire_temperature: 0.0,
            fire_height: 0.0,
            budget: budget as usize,
            dirty: true,
            dynamic: false,
            shake_time: 0.0,
            gust: 0.0,
            total_broken: 0,
            standing_floats: 0,
        });
    }
}

/// Advance the world by `years` of simulated time, then apply standing
/// conditions and resolve any failures.
#[unsafe(no_mangle)]
pub extern "C" fn step(years: f32) {
    let s = session();
    let dt = years as f64 * YEAR;
    if dt > 0.0 {
        // Growth runs on the matter — the structure is not materialised for
        // this, however large it is.
        s.world.grow_node(s.node, dt);
        s.dirty = true;
    }

    let mut mechanisms: Vec<Mechanism> = Vec::new();
    if s.wind > 0.0 {
        mechanisms.push(st::weather::wind(s.wind, s.wind_dir));
    }
    if s.snow_depth > 0.0 {
        let crown = s
            .world
            .tree
            .nodes[s.node.get()]
            .morphology
            .as_ref()
            .map(|m| m.capture_area())
            .unwrap_or(0.0);
        mechanisms.push(st::weather::snow(s.snow_depth, s.snow_density, crown));
    }
    if s.fire_temperature > 0.0 {
        mechanisms.push(st::weather::fire(s.fire_temperature, s.fire_height, dt.max(1.0).min(60.0)));
    }
    if !mechanisms.is_empty() {
        let before = s.world.tree.nodes[s.node.get()]
            .morphology
            .as_ref()
            .map(|m| m.built)
            .unwrap_or(0.0);
        let out = s.world.damage(s.node, &mechanisms);
        let after = s.world.tree.nodes[s.node.get()]
            .morphology
            .as_ref()
            .map(|m| m.built)
            .unwrap_or(0.0);
        s.total_broken += out.broken_joints as u32;
        s.readouts[5] = out.peak_utilisation as f32;
        s.readouts[7] += (before - after).max(0.0) as f32;
        s.readouts[11] = if out.indeterminate { 1.0 } else { 0.0 };
        s.readouts[12] = out.solver_iterations as f32;
        s.dirty = true;
        let blowing = [st::weather::wind(s.wind, s.wind_dir)];
        land(&mut s.world, if s.wind > 0.0 { &blowing } else { &[] }, s.dynamic);
    }
    refresh(s);
}

/// Let what came away come down, where nobody is watching it fall: years go by in a step of growth, and a fall takes seconds.
/// Where the page runs in real time it is left to [`shake`].
fn land(world: &mut World, weather: &[Mechanism], watched: bool) {
    if watched {
        return;
    }
    for _ in 0..1200 {
        if world.falling().is_empty() {
            break;
        }
        world.drop_fragments_in(1.0 / 60.0, weather);
    }
}

/// Fire a discharge into the structure at a fraction of the way up.
#[unsafe(no_mangle)]
pub extern "C" fn strike(joules: f32, height_fraction: f32) {
    let s = session();
    s.world.tree.refine(s.node);
    let structural = s.world.tree.nodes[s.node.get()]
        .topology
        .as_ref()
        .map(|t| t.joints.iter().filter(|b| b.radius > 0.0).count())
        .unwrap_or(1);
    let entry = ((structural as f32 * height_fraction.clamp(0.0, 0.99)) as usize).min(structural.saturating_sub(1));
    let before = s.world.tree.nodes[s.node.get()]
        .morphology.as_ref().map(|m| m.built).unwrap_or(0.0);
    let out = s
        .world
        .damage(s.node, &[st::weather::lightning(joules as f64, entry as u32)]);
    let after = s.world.tree.nodes[s.node.get()]
        .morphology.as_ref().map(|m| m.built).unwrap_or(0.0);
    s.total_broken += out.broken_joints as u32;
    s.readouts[7] += (before - after).max(0.0) as f32;
    s.dirty = true;
    land(&mut s.world, &[], s.dynamic);
    refresh(s);
}

/// Set the standing wind.
#[unsafe(no_mangle)]
pub extern "C" fn set_wind(speed: f32, angle: f32) {
    let s = session();
    s.wind = speed as f64;
    s.wind_dir = v3(angle.cos() as f64, angle.sin() as f64, 0.0);
}

/// Set standing snow. Density distinguishes powder from wet snow, and it is the
/// distinction that decides whether anything breaks.
#[unsafe(no_mangle)]
pub extern "C" fn set_snow(depth: f32, density: f32) {
    let s = session();
    s.snow_depth = depth as f64;
    s.snow_density = density.max(50.0) as f64;
}

/// Set a fire front. Zero temperature puts it out.
#[unsafe(no_mangle)]
pub extern "C" fn set_fire(temperature: f32, flame_height: f32) {
    let s = session();
    s.fire_temperature = temperature as f64;
    s.fire_height = flame_height as f64;
}

/// Recompute geometry and readouts if anything changed.
fn refresh(s: &mut Session) {
    if !s.dirty {
        return;
    }
    s.dirty = false;
    let node = s.node;
    let bodies = s.world.tree.refine(node).to_vec();
    let topo = s.world.tree.nodes[node.get()].topology.clone().unwrap_or_default();

    // Current stress, so the viewer can colour by how hard each member is
    // working rather than only showing what has already failed.
    let ambient = s.world.tree.nodes[node.get()].matter.temperature;
    let mut field = LoadField::new(bodies.len(), ambient);
    if s.wind > 0.0 {
        field.apply(&st::weather::wind(s.wind, s.wind_dir), &bodies, &topo);
    }
    if s.snow_depth > 0.0 {
        let crown = s.world.tree.nodes[node.get()]
            .morphology
            .as_ref()
            .map(|m| m.capture_area())
            .unwrap_or(0.0);
        field.apply(
            &st::weather::snow(s.snow_depth, s.snow_density, crown),
            &bodies,
            &topo,
        );
    }
    // Derived from what the node is inside, not a constant. `PLAY.md` D6
    // retired `G_EARTH`, and this call site is invisible to `cargo test`
    // because the module is `#![cfg(target_arch = "wasm32")]`.
    field.apply(
        &st::weather::gravity(s.world.tree.gravity_at(node)),
        &bodies,
        &topo,
    );
    let (loads, indeterminate, iters) = st::analyse_with(&bodies, &topo, &field);

    s.geometry.clear();
    let foot = foot_of(&topo);
    let mut peak = 0.0f32;
    for i in 0..bodies.len().min(topo.joints.len()) {
        if topo.joints[i].radius <= 0.0 {
            continue;
        }
        let u = loads.get(i).map(|l| l.utilisation).unwrap_or(0.0) as f32;
        peak = peak.max(u);
        push_member(&mut s.geometry, topo.base[i] - foot, topo.tip[i] - foot, topo.joints[i].radius, u);
    }
    s.standing_floats = s.geometry.len();
    let members = (s.geometry.len() / 8) as f32;
    push_leaves(&mut s.geometry, &s.world.leaves(node, LEAVES_ALONE, None), foot.scale(-1.0));
    push_fallen(&mut s.geometry, &s.world, LEAVES_ALONE, s.world.tree.nodes[s.node.get()].parent, |n| on_page(&s.world, n));

    let n = &s.world.tree.nodes[node.get()];
    let m = n.morphology.as_ref();
    s.readouts[0] = m.map(|m| m.built).unwrap_or(0.0) as f32;
    s.readouts[1] = m.map(|m| m.height()).unwrap_or(0.0) as f32;
    s.readouts[2] = m.map(|m| m.age / YEAR).unwrap_or(0.0) as f32;
    s.readouts[3] = members;
    s.readouts[4] = m.map(|m| m.state_bytes()).unwrap_or(0) as f32;
    s.readouts[5] = peak;
    s.readouts[8] = n.matter.chemical_energy as f32;
    s.readouts[9] = n.matter.entropy_exported as f32;
    s.readouts[10] = m.map(|m| m.progress).unwrap_or(0.0) as f32;
    s.readouts[11] = if indeterminate { 1.0 } else { 0.0 };
    s.readouts[12] = iters as f32;
    s.readouts[13] = (n.matter.mass - m.map(|m| m.built).unwrap_or(0.0)) as f32;
    s.readouts[6] = s.total_broken as f32;
    s.readouts[14] = m.map(|m| m.events.len()).unwrap_or(0) as f32;
    s.readouts[15] = n.matter.temperature as f32;
}

/// One member of the geometry a page draws.
fn push_member(geometry: &mut Vec<f32>, base: Vec3, tip: Vec3, radius: f64, utilisation: f32) {
    geometry.extend_from_slice(&[base.x as f32, base.y as f32, base.z as f32, tip.x as f32, tip.y as f32, tip.z as f32, radius as f32, utilisation]);
}

/// How many leaves a page draws on a plant: on one by itself, and on each of a stand.
const LEAVES_ALONE: usize = 10_000;
const LEAVES_IN_A_STAND: usize = 1_000;

/// Leaves, as members told apart by a utilisation of less than nothing: the two ends of each, and half its width.
fn push_leaves(geometry: &mut Vec<f32>, leaves: &[crate::dna::Leaf], at: Vec3) {
    for l in leaves {
        // What is crushed under a fallen crown lies on the ground.
        let lie = |p: Vec3| Vec3 { z: (p.z + at.z).max(0.0), ..p + at };
        push_member(geometry, lie(l.base), lie(l.tip), l.half, -1.0);
    }
}

/// What came off the structures of `within`, falling and lying. `at` is where on the page a node of it stands.
///
/// Drawn at full utilisation while it falls, which is not a stress reading — it is not carrying anything — but it
/// is what an observer needs to see: this wood is no longer part of a structure. What lies there is wood again.
fn push_fallen(geometry: &mut Vec<f32>, world: &World, leaves: usize, within: NodeIdx, at: impl Fn(NodeIdx) -> Vec3) {
    for (node, piece) in world.falling() {
        let at = at(*node) + world.foot_from_node(*node);
        for ((a, b), j) in piece.members().into_iter().zip(&piece.topo.joints) {
            if j.radius > 0.0 {
                push_member(geometry, a + at, b + at, j.radius, 1.0);
            }
        }
    }
    for (node, on_it) in world.leaves_falling(leaves) {
        push_leaves(geometry, &on_it, at(node) + world.foot_from_node(node));
    }
    for node in world.lying(within) {
        let (at, turn) = (at(node), world.tree.nodes[node.get()].motion.orientation);
        let Some(parts) = world.tree.nodes[node.get()].morphology.as_ref().and_then(|m| m.assembly()) else { continue };
        for p in &parts.parts {
            let along = p.orientation.rotate(v3(0.0, 0.0, p.half.z));
            let end = |d: Vec3| at + turn.rotate(p.pos + d);
            push_member(geometry, end(along.scale(-1.0)), end(along), p.half.x * 2.0 / std::f64::consts::PI.sqrt(), 0.0);
        }
        let Some(f) = world.tree.nodes[node.get()].morphology.as_ref().and_then(|m| m.shed) else { continue };
        let shoots = parts.parts.iter().map(|p| {
            let along = p.orientation.rotate(v3(0.0, 0.0, p.half.z));
            (p.slot, turn.rotate(p.pos - along), turn.rotate(p.pos + along))
        });
        push_leaves(geometry, &f.on(shoots, leaves), at);
    }
}

/// Where a node on the planet is on the page, whose middle is the top of it.
fn on_page(world: &World, node: NodeIdx) -> Vec3 {
    world.tree.nodes[node.get()].motion.offset - v3(0.0, 0.0, EARTH_RADIUS)
}

/// Pointer to the interleaved member geometry in linear memory.
#[unsafe(no_mangle)]
pub extern "C" fn geometry_ptr() -> *const f32 {
    session().geometry.as_ptr()
}

/// Number of members currently in the geometry buffer.
#[unsafe(no_mangle)]
pub extern "C" fn geometry_len() -> u32 {
    (session().geometry.len() / 8) as u32
}

/// Pointer to the readout array.
#[unsafe(no_mangle)]
pub extern "C" fn readouts_ptr() -> *const f32 {
    session().readouts.as_ptr()
}

/// Materialisation budget, so the host can trade detail for frame time.
#[unsafe(no_mangle)]
pub extern "C" fn set_budget(budget: u32) {
    let s = session();
    s.budget = budget as usize;
    s.world.tree.nodes[s.node.get()].spec.count = s.budget;
    s.world.tree.nodes[s.node.get()].bodies.clear();
    s.world.tree.nodes[s.node.get()].topology = None;
    s.dirty = true;
    refresh(s);
}

/// Discard the structure's detail entirely — the engine's normal behaviour when
/// nobody is looking. The next frame regenerates it from the developmental
/// state, which is the claim worth being able to watch.
#[unsafe(no_mangle)]
pub extern "C" fn coarsen() -> u32 {
    let s = session();
    let before = s.world.tree.nodes[s.node.get()].bodies.len() as u32;
    s.world.tree.coarsen(s.node);
    s.dirty = true;
    before
}

/// Bytes of detail currently materialised.
#[unsafe(no_mangle)]
pub extern "C" fn detail_bytes() -> u32 {
    session().world.tree.detail_bytes() as u32
}


// ---------------------------------------------------------------------------
// Real time
// ---------------------------------------------------------------------------

/// Turn dynamics on or off.
///
/// With it off the viewer shows the structure where a quasi-static analysis
/// puts it, which is where it would sit under a load held forever. With it on
/// the structure has mass, and what is drawn is where it actually is at this
/// instant — leaning into a gust, swinging back out of one, ringing after a
/// limb goes.
#[unsafe(no_mangle)]
pub extern "C" fn set_dynamic(on: u32) {
    let s = session();
    s.dynamic = on != 0;
    if !s.dynamic {
        // What is in the air comes down first: it is wood like any other.
        land(&mut s.world, &[], false);
        s.world.stop_dynamics();
        s.dirty = true;
        refresh(s);
    }
}

/// Advance the structure by `seconds` of real time.
///
/// Separate from [`step`], which advances *growth* by years. The two run on
/// wildly different clocks and it would be a mistake to couple them: a tree
/// sways with a period of seconds and grows over decades, and a viewer wants
/// to watch one while fast-forwarding the other.
#[unsafe(no_mangle)]
pub extern "C" fn shake(seconds: f32) {
    let s = session();
    if !s.dynamic || seconds <= 0.0 {
        return;
    }
    let dt = (seconds as f64).min(0.25);
    s.shake_time += dt;

    // Turbulence as an Ornstein-Uhlenbeck process: the standard first-order
    // model of a gust, and three lines. The fluctuation decays towards zero
    // with a time constant of a few seconds and is kicked by noise whose size
    // is set by the mean speed, which is what gives the low-frequency energy a
    // real boundary layer has and a sine wave does not.
    if s.wind > 0.0 {
        let tau = 4.0;
        let intensity = 0.18 * s.wind;
        let mut stream = crate::rng::Stream::at(
            s.world.tree.world_seed,
            0,
            0,
            crate::rng::Purpose::ThermalNoise,
        )
        .split((s.shake_time * 1000.0) as u64);
        let decay = (-dt / tau).exp();
        s.gust = s.gust * decay
            + intensity * (1.0 - decay * decay).sqrt() * stream.normal();
    } else {
        s.gust = 0.0;
    }

    let mut mechanisms: Vec<Mechanism> = Vec::new();
    let speed = (s.wind + s.gust).max(0.0);
    if speed > 0.0 {
        mechanisms.push(st::weather::wind(speed, s.wind_dir));
    }
    if s.snow_depth > 0.0 {
        let crown = s.world.tree.nodes[s.node.get()]
            .morphology
            .as_ref()
            .map(|m| m.capture_area())
            .unwrap_or(0.0);
        mechanisms.push(st::weather::snow(s.snow_depth, s.snow_density, crown));
    }

    let out = s.world.shake(s.node, &mechanisms, dt);
    let blowing = [st::weather::wind(speed, s.wind_dir)];
    let fall = s.world.drop_fragments_in(dt, if speed > 0.0 { &blowing } else { &[] });
    s.total_broken += (out.broken_joints + fall.secondary_breaks) as u32;
    s.readouts[7] += (out.detached_mass + fall.secondary_mass) as f32;
    s.readouts[12] = out.iterations as f32;
    s.readouts[16] = speed as f32;
    s.readouts[17] = out.displacement as f32;
    s.readouts[18] = (out.kinetic + out.strain) as f32;
    s.readouts[19] = out.displacement_ratio as f32;
    s.readouts[6] = s.total_broken as f32;
    if out.broken_joints > 0 || fall.secondary_breaks > 0 {
        s.dirty = true;
        refresh(s);
        return;
    }
    s.geometry.truncate(s.standing_floats);
    write_deformed(s);
    push_fallen(&mut s.geometry, &s.world, LEAVES_ALONE, s.world.tree.nodes[s.node.get()].parent, |n| on_page(&s.world, n));
}

/// Overwrite the geometry buffer with where the structure actually is.
///
/// Only the endpoints move; the utilisation in the eighth slot is left at
/// whatever the last analysis put there, so the colouring stays meaningful
/// between analyses rather than flickering with every substep.
fn write_deformed(s: &mut Session) {
    let Some(ds) = s.world.shaken(s.node) else {
        return;
    };
    let members = ds.deformed_members();
    let topo = match s.world.tree.nodes[s.node.get()].topology.as_ref() {
        Some(t) => t,
        None => return,
    };
    let foot = foot_of(topo);
    let mut slot = 0usize;
    for i in 0..members.len().min(topo.joints.len()) {
        if topo.joints[i].radius <= 0.0 {
            continue;
        }
        let base = slot * 8;
        slot += 1;
        if base + 5 >= s.geometry.len() {
            break;
        }
        let (b, t) = (members[i].0 - foot, members[i].1 - foot);
        s.geometry[base] = b.x as f32;
        s.geometry[base + 1] = b.y as f32;
        s.geometry[base + 2] = b.z as f32;
        s.geometry[base + 3] = t.x as f32;
        s.geometry[base + 4] = t.y as f32;
        s.geometry[base + 5] = t.z as f32;
    }
    push_leaves(&mut s.geometry, &s.world.leaves(s.node, LEAVES_ALONE, Some(&members)), foot.scale(-1.0));
}

// ---------------------------------------------------------------------------
// A stand of trees
// ---------------------------------------------------------------------------

/// A field of independently grown trees under one wind.
///
/// The single-structure session above answers "what does this thing do". This
/// answers a different question, and the one that actually shows whether the
/// engine's claims hold: given twenty structures that were never designed,
/// grown from twenty different seeds to twenty different sizes, does a *shared*
/// gust produce twenty different responses — and are the differences the ones
/// the physics would give?
///
/// Nothing here is per-tree tuning. Each tree gets a seed and a reservoir; its
/// height, its taper, the period it sways at and the wind that takes its limbs
/// all follow from that.
pub struct Forest {
    world: World,
    trees: Vec<Stand>,
    /// Interleaved member geometry: base xyz, tip xyz, radius, utilisation.
    geometry: Vec<f32>,
    readouts: [f32; 24],
    /// Mean wind speed, m/s.
    wind: f64,
    /// Turbulence intensity as a fraction of the mean.
    turbulence: f64,
    wind_dir: Vec3,
    /// Current gust, m/s, one per tree — a gust front is not everywhere at once.
    gust: Vec<f64>,
    elapsed: f64,
    budget: usize,
    dynamic: bool,
    total_broken: u32,
    shed: f64,
    /// Floats of standing geometry, before any debris is appended.
    standing_floats: usize,
}

struct Stand {
    node: NodeIdx,
    /// Where the tree stands, metres.
    at: Vec3,
    /// Members currently drawn for it.
    drawn: usize,
    height: f32,
    sway: f32,
    utilisation: f32,
}

static mut FOREST: Option<Forest> = None;

fn forest() -> &'static mut Forest {
    unsafe {
        let f = &raw mut FOREST;
        (*f).as_mut().expect("create_forest() first")
    }
}

/// Plant `count` trees, scattered over a square `extent` metres across.
///
/// Positions and reservoirs come from the world's own deterministic stream, so
/// the same seed gives the same field — including which tree is the big one on
/// the windward edge that goes first.
#[unsafe(no_mangle)]
pub extern "C" fn create_forest(seed: u32, count: u32, extent: f32, budget: u32) {
    use crate::rng::{Purpose, Stream};

    let world_seed = seed as u64 | 0x5EED_0000;
    let mut world = World::new(galaxy(world_seed, 1e9), 20.0);
    let count = count.clamp(1, 64) as usize;
    let planet = ground(&mut world);
    let per_tree = (budget as usize / count).max(24);
    let mut trees = Vec::with_capacity(count);
    let mut stream = Stream::at(world_seed, 0, 0, Purpose::Structure);

    for i in 0..count {
        // Poisson-ish scatter: a jittered grid, so trees do not pile up and do
        // not look planted either.
        let side = (count as f64).sqrt().ceil();
        let cell = extent as f64 / side;
        let (gx, gy) = ((i as f64 % side), (i as f64 / side).floor());
        let jx = (stream.uniform() - 0.5) * cell * 0.8;
        let jy = (stream.uniform() - 0.5) * cell * 0.8;
        let at = v3(
            (gx + 0.5) * cell - extent as f64 * 0.5 + jx,
            (gy + 0.5) * cell - extent as f64 * 0.5 + jy,
            0.0,
        );
        // A real stand is not uniform: a few big trees, many small ones.
        let reservoir = 8000.0 * (0.35 + 1.9 * stream.uniform().powi(2));
        let node = plot(&mut world, planet, at.x, at.y, reservoir, Composition::organic());
        world.tree.nodes[node.get()].spec.count = per_tree;
        world.plant(node, Program::Tree, Some(Environment::default()));
        trees.push(Stand {
            node,
            at,
            drawn: 0,
            height: 0.0,
            sway: 0.0,
            utilisation: 0.0,
        });
    }

    unsafe {
        let f = &raw mut FOREST;
        *f = Some(Forest {
            world,
            trees,
            geometry: Vec::new(),
            readouts: [0.0; 24],
            wind: 0.0,
            turbulence: 0.25,
            wind_dir: v3(1.0, 0.0, 0.0),
            gust: vec![0.0; count],
            elapsed: 0.0,
            budget: per_tree,
            dynamic: true,
            total_broken: 0,
            shed: 0.0,
            standing_floats: 0,
        });
    }
    refresh_forest(forest());
}

/// Advance every tree's growth by `years`.
#[unsafe(no_mangle)]
pub extern "C" fn grow_forest(years: f32) {
    let f = forest();
    let dt = years as f64 * YEAR;
    if dt <= 0.0 {
        return;
    }
    let nodes: Vec<NodeIdx> = f.trees.iter().map(|t| t.node).collect();
    for node in nodes {
        f.world.grow_node(node, dt);
    }
    f.world.stop_swaying();
    refresh_forest(f);
}

/// Set the wind: a mean speed, a turbulence intensity, and a direction.
#[unsafe(no_mangle)]
pub extern "C" fn set_forest_wind(speed: f32, turbulence: f32, angle: f32) {
    let f = forest();
    f.wind = speed.max(0.0) as f64;
    f.turbulence = turbulence.clamp(0.0, 1.0) as f64;
    f.wind_dir = v3(angle.cos() as f64, angle.sin() as f64, 0.0);
}

/// Turn the dynamics on or off.
#[unsafe(no_mangle)]
pub extern "C" fn set_forest_dynamic(on: u32) {
    let f = forest();
    f.dynamic = on != 0;
    if !f.dynamic {
        land(&mut f.world, &[], false);
        f.world.stop_dynamics();
        refresh_forest(f);
    }
}

/// Advance the whole stand by `seconds` of real time under the current wind.
#[unsafe(no_mangle)]
pub extern "C" fn shake_forest(seconds: f32) {
    use crate::rng::{Purpose, Stream};
    let f = forest();
    if seconds <= 0.0 {
        return;
    }
    let dt = (seconds as f64).min(0.2);
    f.elapsed += dt;

    // Turbulence as an Ornstein-Uhlenbeck process per tree, correlated by a
    // shared gust front travelling downwind. A single fluctuation applied to
    // every tree at once would make the whole stand lean together, which is
    // exactly what a real gust does not look like.
    let tau = 3.5;
    let decay = (-dt / tau).exp();
    let front = self_gust_position(f);
    for (i, tree) in f.trees.iter().enumerate() {
        let mut stream = Stream::at(f.world.tree.world_seed, i as u128, 0, Purpose::ThermalNoise)
            .split((f.elapsed * 1000.0) as u64);
        let intensity = f.turbulence * f.wind;
        let along = tree.at.dot(f.wind_dir);
        // Trees the gust front has already passed are inside it.
        let exposure = 0.55 + 0.45 * ((front - along) * 0.08).sin();
        let target = intensity * exposure;
        f.gust[i] = f.gust[i] * decay
            + target * (1.0 - decay * decay).sqrt() * stream.normal();
    }

    if !f.dynamic || f.wind <= 0.0 {
        if !f.dynamic {
            return;
        }
    }

    let mut worst_sway = 0.0f32;
    let mut worst_util = 0.0f32;
    let mut broken = 0usize;
    for i in 0..f.trees.len() {
        let node = f.trees[i].node;
        let speed = (f.wind + f.gust[i]).max(0.0);
        let mut mechanisms: Vec<Mechanism> = Vec::new();
        if speed > 0.0 {
            mechanisms.push(st::weather::wind(speed, f.wind_dir));
        }
        let out = f.world.shake(node, &mechanisms, dt);
        broken += out.broken_joints;
        f.shed += out.detached_mass as f32 as f64;
        f.trees[i].sway = out.displacement as f32;
        worst_sway = worst_sway.max(out.displacement as f32);
        worst_util = worst_util.max(f.trees[i].utilisation);
    }
    // Whatever came away is falling now, and what it lands on has to answer
    // for it. This is where a stand becomes more than twenty independent
    // trees: a limb off one of them arrives on the branches below at a speed
    // the ordinary stress calculation has an opinion about.
    let blowing = [st::weather::wind(f.wind, f.wind_dir)];
    let fall = f.world.drop_fragments_in(dt, if f.wind > 0.0 { &blowing } else { &[] });
    f.total_broken += (broken + fall.secondary_breaks) as u32;
    f.shed += fall.secondary_mass;
    f.readouts[20] = fall.still_falling as f32;
    f.readouts[21] = fall.struck_members as f32;
    f.readouts[22] += fall.secondary_breaks as f32;
    if broken > 0 || fall.secondary_breaks > 0 {
        refresh_forest(f);
    } else {
        write_forest_geometry(f);
        write_debris(f);
    }
    f.readouts[16] = (f.wind + f.gust.iter().sum::<f64>() / f.gust.len().max(1) as f64) as f32;
    f.readouts[17] = worst_sway;
    f.readouts[5] = worst_util;
    f.readouts[6] = f.total_broken as f32;
    f.readouts[7] = f.shed as f32;
}

/// Where the gust front has travelled to, in metres along the wind.
fn self_gust_position(f: &Forest) -> f64 {
    // A front moves downwind at roughly the mean speed.
    f.elapsed * f.wind.max(1.0)
}

/// Rebuild the geometry and the per-tree readouts from scratch.
fn refresh_forest(f: &mut Forest) {
    f.geometry.clear();
    let mut worst_util = 0.0f32;
    let mut standing = 0.0f64;
    for i in 0..f.trees.len() {
        let node = f.trees[i].node;
        let at = f.trees[i].at;
        let bodies = f.world.tree.refine(node).to_vec();
        let topo = match f.world.tree.nodes[node.get()].topology.clone() {
            Some(t) => t,
            None => {
                f.trees[i].drawn = 0;
                continue;
            }
        };
        let ambient = f.world.tree.nodes[node.get()].matter.temperature;
        let mut field = LoadField::new(bodies.len(), ambient);
        let speed = (f.wind + f.gust.get(i).copied().unwrap_or(0.0)).max(0.0);
        if speed > 0.0 {
            field.apply(&st::weather::wind(speed, f.wind_dir), &bodies, &topo);
        }
        field.apply(
            &st::weather::gravity(f.world.tree.gravity_at(node)),
            &bodies,
            &topo,
        );
        let loads = st::analyse(&bodies, &topo, &field);

        let at = at - foot_of(&topo);
        let start = f.geometry.len();
        let mut peak = 0.0f32;
        for m in 0..bodies.len().min(topo.joints.len()) {
            if topo.joints[m].radius <= 0.0 {
                continue;
            }
            let u = loads.get(m).map(|l| l.utilisation).unwrap_or(0.0) as f32;
            peak = peak.max(u);
            push_member(&mut f.geometry, topo.base[m] + at, topo.tip[m] + at, topo.joints[m].radius, u);
        }
        f.trees[i].drawn = (f.geometry.len() - start) / 8;
        f.trees[i].utilisation = peak;
        worst_util = worst_util.max(peak);
        let m = f.world.tree.nodes[node.get()].morphology.as_ref();
        f.trees[i].height = m.map(|m| m.height()).unwrap_or(0.0) as f32;
        standing += m.map(|m| m.built).unwrap_or(0.0);
    }
    f.standing_floats = f.geometry.len();
    f.readouts[0] = standing as f32;
    f.readouts[1] = f
        .trees
        .iter()
        .map(|t| t.height)
        .fold(0.0f32, f32::max);
    f.readouts[2] = f.trees
        .first()
        .and_then(|t| f.world.tree.nodes[t.node.get()].morphology.as_ref())
        .map(|m| (m.age / YEAR) as f32)
        .unwrap_or(0.0);
    f.readouts[3] = (f.geometry.len() / 8) as f32;
    f.readouts[5] = worst_util;
    f.readouts[18] = f.trees.len() as f32;
    f.readouts[19] = f.budget as f32;
    write_debris(f);
}

/// Append the leaves where the wind has them, and what fell, to the geometry buffer.
fn write_debris(f: &mut Forest) {
    f.geometry.truncate(f.standing_floats);
    for t in &f.trees {
        let Some(topo) = f.world.tree.nodes[t.node.get()].topology.as_ref() else { continue };
        let swung = f.world.shaken(t.node).map(|ds| ds.deformed_members());
        push_leaves(&mut f.geometry, &f.world.leaves(t.node, LEAVES_IN_A_STAND, swung.as_deref()), t.at - foot_of(topo));
    }
    if let Some(t) = f.trees.first() {
        push_fallen(&mut f.geometry, &f.world, LEAVES_IN_A_STAND, f.world.tree.nodes[t.node.get()].parent, |n| on_page(&f.world, n));
    }
}

/// Overwrite the geometry with where every tree actually is.
fn write_forest_geometry(f: &mut Forest) {
    let mut slot = 0usize;
    for i in 0..f.trees.len() {
        let node = f.trees[i].node;
        let at = f.trees[i].at;
        let drawn = f.trees[i].drawn;
        let Some(ds) = f.world.shaken(node) else {
            slot += drawn;
            continue;
        };
        let members = ds.deformed_members();
        let topo = match f.world.tree.nodes[node.get()].topology.as_ref() {
            Some(t) => t,
            None => {
                slot += drawn;
                continue;
            }
        };
        let at = at - foot_of(topo);
        let mut written = 0usize;
        for m in 0..members.len().min(topo.joints.len()) {
            if topo.joints[m].radius <= 0.0 {
                continue;
            }
            let base = (slot + written) * 8;
            written += 1;
            if base + 5 >= f.geometry.len() {
                break;
            }
            let (b, t) = members[m];
            let (b, t) = (b + at, t + at);
            f.geometry[base] = b.x as f32;
            f.geometry[base + 1] = b.y as f32;
            f.geometry[base + 2] = b.z as f32;
            f.geometry[base + 3] = t.x as f32;
            f.geometry[base + 4] = t.y as f32;
            f.geometry[base + 5] = t.z as f32;
        }
        slot += drawn;
    }
}

#[unsafe(no_mangle)]
pub extern "C" fn forest_geometry_ptr() -> *const f32 {
    forest().geometry.as_ptr()
}

#[unsafe(no_mangle)]
pub extern "C" fn forest_geometry_len() -> u32 {
    (forest().geometry.len() / 8) as u32
}

#[unsafe(no_mangle)]
pub extern "C" fn forest_readouts_ptr() -> *const f32 {
    forest().readouts.as_ptr()
}

/// Per-tree state, for a table: height, sway, utilisation, members.
#[unsafe(no_mangle)]
pub extern "C" fn forest_tree_stat(index: u32, which: u32) -> f32 {
    let f = forest();
    let Some(t) = f.trees.get(index as usize) else {
        return 0.0;
    };
    match which {
        0 => t.height,
        1 => t.sway,
        2 => t.utilisation,
        3 => t.drawn as f32,
        4 => t.at.x as f32,
        5 => t.at.y as f32,
        _ => 0.0,
    }
}

#[unsafe(no_mangle)]
pub extern "C" fn forest_count() -> u32 {
    forest().trees.len() as u32
}

// ---------------------------------------------------------------------------
// The explorer: any scenario, any scale
// ---------------------------------------------------------------------------

/// A world being looked at, at whatever scale the observer has descended to.
///
/// # Why one viewer works at every scale
///
/// Because nothing here knows what scale it is at. Positions are emitted in
/// units of the node's own radius, so the numbers a renderer sees are of order
/// one whether the node is fifteen kiloparsecs across or four femtometres. That
/// is not a convenience for the viewer: it is the engine's own argument about
/// precision, which is that there is no global coordinate system and a body's
/// position only ever means something relative to the node holding it.
///
/// The solver, the timestep and the refinement policy are all chosen from the
/// tier, which the tree already knows. So descending is one call, and the frame
/// after it is drawn by exactly the same code as the frame before.
pub struct Explorer {
    world: World,
    /// Root first, current node last. Ascending is a pop.
    path: Vec<NodeIdx>,
    /// Interleaved: x, y, z (in units of the node radius), radius, mass,
    /// temperature, speed, kind.
    points: Vec<f32>,
    readouts: [f32; 32],
    scenario: usize,
    /// The seed the scenario was built from, so the viewer can offer another
    /// world without the caller having to remember what it asked for.
    seed: u32,
    budget: usize,
    /// Simulated seconds elapsed at the current node.
    elapsed: f64,
    /// The last scene handed over. Everything the client reports comes from
    /// here rather than from the world, so the two cannot drift apart.
    scene: crate::view::Scene,
    dirty: bool,
}

/// Floats per body in the point buffer.
const POINT_STRIDE: usize = 8;

static mut EXPLORER: Option<Explorer> = None;

fn explorer() -> &'static mut Explorer {
    unsafe {
        let e = &raw mut EXPLORER;
        (*e).as_mut().expect("scene_create() first")
    }
}

/// How many scenarios are on the shelf.
#[unsafe(no_mangle)]
pub extern "C" fn scene_count() -> u32 {
    crate::scenario::ALL.len() as u32
}

/// Load one. Everything below it is generated on demand from here.
#[unsafe(no_mangle)]
pub extern "C" fn scene_create(index: u32, seed: u32, budget: u32) {
    let s = crate::scenario::by_index(index as usize);
    let mut world = World::new(s.build(seed as u64 | 0x5EED_0000), 20.0);
    let root = world.tree.root;
    if s.tier < Tier::Atomic {
        world.tree.nodes[root.get()].spec.count = (budget as usize).clamp(64, 40_000);
    }
    unsafe {
        let e = &raw mut EXPLORER;
        *e = Some(Explorer {
            world,
            path: vec![root],
            points: Vec::new(),
            readouts: [0.0; 32],
            scenario: index as usize,
            seed,
            budget: budget as usize,
            elapsed: 0.0,
            scene: crate::view::Scene::default(),
            dirty: true,
        });
    }
    ensure_resolved(explorer());
    refresh_scene(explorer());
}

/// Descend into one of the bodies on show.
///
/// Promoting is what makes a body into a node: the statistical stand-in becomes
/// a thing with its own contents, generated from its own address. Nothing about
/// the body was stored — the child is built from the matter the body
/// represents, at the refinement policy its new tier calls for.
#[unsafe(no_mangle)]
pub extern "C" fn scene_descend(index: u32) -> u32 {
    let e = explorer();
    let Some(&here) = e.path.last() else {
        return 0;
    };
    let tier = e.world.tree.nodes[here.get()].tier;
    if tier == Tier::Nuclear {
        return 0;
    }
    e.world.tree.refine(here);
    if index as usize >= e.world.tree.nodes[here.get()].bodies.len() {
        return 0;
    }
    let spec = crate::engine::budgeted_spec(tier.finer(), e.budget);
    let child = e.world.tree.promote(here, index as usize, spec);
    if child.is_none() {
        return 0;
    }
    e.world.tree.nodes[child.get()].residency = crate::tree::Residency::Observed;
    e.path.push(child);
    // Watching something finer is what slows time down, and this is where it
    // is said: the pace follows the subject.
    e.world.pace_to(child);
    e.elapsed = 0.0;
    e.dirty = true;
    ensure_resolved(e);
    refresh_scene(e);
    1
}

/// Descend into whichever body is largest, which is usually the one worth
/// looking at and is always a defined choice.
#[unsafe(no_mangle)]
pub extern "C" fn scene_descend_largest() -> u32 {
    let e = explorer();
    let Some(&here) = e.path.last() else {
        return 0;
    };
    e.world.tree.refine(here);
    let best = {
        let n = &e.world.tree.nodes[here.get()];
        let mut bi = 0usize;
        let mut bm = f64::NEG_INFINITY;
        for (i, b) in n.bodies.iter().enumerate() {
            if b.mass > bm {
                bm = b.mass;
                bi = i;
            }
        }
        bi
    };
    scene_descend(best as u32)
}

/// Back out to the node above.
#[unsafe(no_mangle)]
pub extern "C" fn scene_ascend() -> u32 {
    let e = explorer();
    if e.path.len() <= 1 {
        return 0;
    }
    let leaving = e.path.pop().unwrap();
    // Coarsening on the way out is the point of the whole architecture: the
    // detail is thrown away, and going back in regenerates it.
    e.world.tree.coarsen(leaving);
    if let Some(&back) = e.path.last() {
        e.world.pace_to(back);
    }
    e.elapsed = 0.0;
    e.dirty = true;
    ensure_resolved(e);
    refresh_scene(e);
    1
}

/// Advance the **whole world** by one frame, paced to the node being watched.
///
/// It used to advance only the node on screen, one solver step at a time, which
/// is a fair description of what the engine used to be and no description at
/// all of what it is now. Every scale advances here: the galaxy this nucleus is
/// inside turns by exactly what its spin rate says, at the same instant, and
/// costs one add to do it.
///
/// `rate` is the user's time dial, multiplying a pace taken from the node being
/// watched — one frame is about one of its characteristic times, so a galaxy
/// advances millennia per frame and a carbon atom femtoseconds and both are
/// watchable. What the engine cannot keep up with comes back through the
/// lateness readout rather than through a longer frame.
#[unsafe(no_mangle)]
pub extern "C" fn scene_step(rate: f32) {
    let e = explorer();
    let Some(&here) = e.path.last() else {
        return;
    };
    if !(rate > 0.0) {
        return;
    }
    e.world.pace_to(here);
    e.world.time_rate = (rate as f64).clamp(1e-6, 1e6);
    let before = e.world.time;
    e.world.step_frame(50_000.0);
    e.elapsed += e.world.time - before;
    // The world readouts are not written here. They come back in the scene, so
    // there is exactly one path from the authoritative state to the client and
    // no chance of the two disagreeing.
    e.dirty = true;
    ensure_resolved(e);
    refresh_scene(e);
}

/// Throw away the detail and rebuild it, which is the claim worth watching.
#[unsafe(no_mangle)]
pub extern "C" fn scene_regenerate() -> u32 {
    let e = explorer();
    let Some(&here) = e.path.last() else {
        return 0;
    };
    let before = e.world.tree.nodes[here.get()].bodies.len() as u32;
    e.world.tree.coarsen(here);
    e.dirty = true;
    refresh_scene(e);
    before
}

/// Rebuild the same scenario from a different seed — another galaxy of the
/// same kind, another cloud, another nucleus.
#[unsafe(no_mangle)]
pub extern "C" fn scene_reseed(step: u32) {
    let e = explorer();
    let (scenario, budget) = (e.scenario as u32, e.budget as u32);
    let seed = e.seed.wrapping_add(step.max(1));
    scene_create(scenario, seed, budget);
}

/// Set how many bodies a node materialises into.
#[unsafe(no_mangle)]
pub extern "C" fn scene_set_budget(budget: u32) {
    let e = explorer();
    e.budget = (budget as usize).clamp(64, 40_000);
    let Some(&here) = e.path.last() else {
        return;
    };
    e.world.tree.nodes[here.get()].spec.count = e.budget;
    e.world.tree.coarsen(here);
    e.dirty = true;
    refresh_scene(e);
}

/// Make sure the node being watched actually has detail.
///
/// This is a *command*, and it lives on the solve side. Under the seam in
/// `view.rs` a client cannot materialise anything by looking at it: resolving a
/// node is a decision the authoritative world makes, and "I am watching this
/// one" is how the explorer asks for it. `refresh_scene` used to do this
/// silently, which is precisely the coupling Phase 2 removes.
fn ensure_resolved(e: &mut Explorer) {
    if let Some(&here) = e.path.last() {
        if !e.world.tree.nodes[here.get()].alive {
            return;
        }
        if !e.world.tree.nodes[here.get()].is_materialised() {
            e.world.tree.refine(here);
        }
    }
}

/// Flatten a [`Scene`] into the flat arrays the JavaScript side reads.
///
/// Everything below this line is a *client*. It holds a scene and nothing else
/// — no `World`, no `Tree`, no solver — and could as easily be reading bytes
/// off a socket as calling `render` in the same process. That is the whole
/// point of the phase: the code here cannot advance physics even by accident,
/// because it has nothing to advance.
fn refresh_scene(e: &mut Explorer) {
    if !e.dirty {
        return;
    }
    e.dirty = false;
    let Some(&here) = e.path.last() else {
        return;
    };

    let mut scene = e.world.render(&crate::view::ViewRequest {
        node: here,
        max_bodies: 0,
        trail: 16,
        // The explorer redraws from scratch each time rather than carrying its
        // own bodies forward, so it always wants them.
        since: f64::NEG_INFINITY,
        volume: None,
        // The explorer is a client, and it can run the sampler. So a node the
        // engine has not materialised draws anyway, out of its recipe — which
        // is the point of recipes made visible. The readouts still report
        // `materialised: false`, because it isn't.
        allow_recipes: true,
        placed: false,
        outward: false,
    });
    // If the sampler in this build cannot reproduce the recipe, draw nothing
    // rather than draw something wrong. There is no server to re-ask here.
    let _ = scene.materialise();
    e.scene = scene;

    e.points.clear();
    e.points.reserve(e.scene.bodies().len() * POINT_STRIDE);
    let mut fastest = 0.0f32;
    let mut hottest = 0.0f32;
    let mut heaviest = 0.0f32;
    for b in e.scene.bodies() {
        fastest = fastest.max(b.speed());
        hottest = hottest.max(b.temperature);
        heaviest = heaviest.max(b.mass);
        e.points.extend_from_slice(&[
            b.pos[0],
            b.pos[1],
            b.pos[2],
            b.radius,
            b.mass,
            b.temperature,
            b.speed(),
            b.kind as f32,
        ]);
    }

    let n = e.scene.node();
    let d = &e.scene.world;
    e.readouts[0] = n.mass as f32;
    e.readouts[1] = n.radius as f32;
    e.readouts[2] = n.temperature as f32;
    e.readouts[3] = e.scene.bodies().len() as f32;
    e.readouts[4] = n.tier as f32;
    e.readouts[5] = e.path.len() as f32 - 1.0;
    e.readouts[6] = heaviest;
    e.readouts[7] = fastest;
    e.readouts[8] = hottest;
    e.readouts[9] = n.timestep as f32;
    e.readouts[10] = e.elapsed as f32;
    e.readouts[11] = d.detail_bytes as f32;
    e.readouts[12] = n.internal_energy as f32;
    e.readouts[13] = n.binding_energy as f32;
    e.readouts[14] = n.luminosity as f32;
    e.readouts[15] = e.scenario as f32;
    e.readouts[16] = e.budget as f32;
    e.readouts[17] = n.solver as f32;
    e.readouts[18] = n.charge as f32;
    e.readouts[19] = d.materialised_bodies as f32;
    e.readouts[20] = d.worst_lateness as f32;
    e.readouts[21] = d.time_throttle as f32;
    e.readouts[22] = d.coasted as f32;
    e.readouts[23] = d.thermalised as f32;
    e.readouts[24] = d.detail_debt as f32;
    e.readouts[25] = d.live_nodes as f32;
}

/// One quantity about the current node, in full precision.
///
/// A galaxy weighs 10^39 kg and a nucleon 10^-27, which single precision cannot
/// hold at both ends: the readout array is `f32` for the bulk of the numbers a
/// renderer needs, and a galaxy's mass overflows it to infinity and prints as
/// zero. Anything spanning the whole ladder comes back through here instead.
#[unsafe(no_mangle)]
pub extern "C" fn scene_value(which: u32) -> f64 {
    let e = explorer();
    // Read from the scene, not from the world. If a number is not in the scene
    // then a real client could not have it either, and the readout would be
    // quietly lying about what the boundary carries.
    let n = e.scene.node();
    let d = &e.scene.world;
    match which {
        0 => n.mass,
        1 => n.radius,
        2 => n.temperature,
        3 => n.timestep,
        4 => e.elapsed,
        5 => n.internal_energy,
        6 => n.binding_energy,
        7 => n.luminosity,
        8 => e.scene.channel_range(|b| b.speed()).1 as f64,
        9 => d.detail_bytes as f64,
        10 => n.cadence,
        11 => d.frame_span,
        12 => d.time,
        13 => n.mixing_time,
        _ => 0.0,
    }
}

/// Radius in metres of the node `up` levels above the current one, in full
/// precision. See [`scene_value`].
#[unsafe(no_mangle)]
pub extern "C" fn scene_trail_metres(up: u32) -> f64 {
    let e = explorer();
    let len = e.path.len();
    if (up as usize) >= len {
        return 0.0;
    }
    if up == 0 {
        return e.scene.node().radius;
    }
    e.scene.trail.get(up as usize - 1).map(|t| t.radius).unwrap_or(0.0)
}

#[unsafe(no_mangle)]
pub extern "C" fn scene_points_ptr() -> *const f32 {
    explorer().points.as_ptr()
}

#[unsafe(no_mangle)]
pub extern "C" fn scene_points_len() -> u32 {
    (explorer().points.len() / POINT_STRIDE) as u32
}

#[unsafe(no_mangle)]
pub extern "C" fn scene_readouts_ptr() -> *const f32 {
    explorer().readouts.as_ptr()
}

/// Depth of the current node below the scenario's root.
#[unsafe(no_mangle)]
pub extern "C" fn scene_depth() -> u32 {
    explorer().path.len() as u32 - 1
}

/// Tier of the node `up` levels above the current one, as an index. Returns
/// 255 past the top, which is how the viewer knows where the trail ends.
#[unsafe(no_mangle)]
pub extern "C" fn scene_trail_tier(up: u32) -> u32 {
    let e = explorer();
    let len = e.path.len();
    if (up as usize) >= len {
        return 255;
    }
    if up == 0 {
        return e.scene.node().tier as u32;
    }
    // The trail travels in the scene, nearest ancestor first.
    e.scene.trail.get(up as usize - 1).map(|t| t.tier as u32).unwrap_or(255)
}

/// Radius in metres of the node `up` levels above the current one.
#[unsafe(no_mangle)]
pub extern "C" fn scene_trail_scale(up: u32) -> f32 {
    let e = explorer();
    let len = e.path.len();
    if (up as usize) >= len {
        return 0.0;
    }
    let idx = e.path[len - 1 - up as usize];
    e.world.tree.nodes[idx.get()].matter.radius as f32
}
