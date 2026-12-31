//! A client's world and a camera, turned into things to draw.
//!
//! One rule for each *shape* a thing on the wire can have — a ball, a box, a
//! bar, a piece of ground, a sheet, a sea, an air — and none for any scenario.
//!
//! Everything here is worked out from the camera, in `f64`, and only made `f32`
//! at the end: a ball is a direction, a distance and how big it is against that
//! distance, so a grain and a galaxy are the same size of number to the card.
//! The card's axes are `x` right, `y` up and `z` *away*.

use bytemuck::{Pod, Zeroable};
use phys::chem::Phase;
use phys::ids::PathKey;
use phys::math::{v3, Quat, Vec3};
use phys::recipe::{cube_to_sphere, face_axes, Tiled, WHOLE_BALL};
use phys::state::BodyKind;
use phys::units::{CoarseElement, Tier, G, M_SUN};
use phys::view::{Described, DiscView, GroundView, Place, SheetView, Speck};

use crate::camera::{Camera, Thing};
use crate::client::{Held, Known};
use crate::crowd::{Cell, Crowd, Met};
use crate::disc::{self, Disc, Piece};
use crate::optics::{glow, surface_temperature, Optics, Rgb, Stuff, Surface};

/// The Sun's light at the Earth, W/m^2, which is what a surface is lit by when
/// one is said to be lit by one.
const SUNLIGHT: f64 = 1361.0;
const SUN: f64 = 3.828e26;

/// A ball: solid, or bright enough not to be seen through.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable, PartialEq)]
pub struct Ball {
    pub dir: [f32; 3],
    /// Metres to its middle.
    pub dist: f32,
    /// Its radius over that.
    pub ratio: f32,
    /// `1 - ratio^2`, which near a planet is not to be had by subtracting.
    pub clear: f32,
    pub rough: f32,
    pub metal: f32,
    pub albedo: [f32; 3],
    pub pad: f32,
    pub glow: [f32; 3],
    /// Whether it is gas all through, which is brighter in the middle than at
    /// its edge.
    pub gas: f32,
}

/// A ball of something seen through, or a point of light.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct Puff {
    pub dir: [f32; 3],
    pub dist: f32,
    pub ratio: f32,
    /// How much it hides through its middle: optical depth.
    pub depth: f32,
    /// Whether it is a point of light, drawn the brighter for being smaller
    /// than a pixel can show.
    /// Less than none: a drop of clear liquid.
    pub point: f32,
    /// Whether what is behind a drop is seen by way of it, bent.
    pub bends: f32,
    pub colour: [f32; 3],
    /// How much a drop bends light.
    pub index: f32,
}

/// A box or a round bar: its three half-axes and its middle, metres.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct Solid {
    pub x: [f32; 3],
    pub rough: f32,
    pub y: [f32; 3],
    pub metal: f32,
    pub z: [f32; 3],
    pub pad: f32,
    pub at: [f32; 3],
    pub pad2: f32,
    pub albedo: [f32; 3],
    pub pad3: f32,
    pub glow: [f32; 3],
    pub pad4: f32,
}

/// A corner of the ground.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct Corner {
    pub at: [f32; 3],
    pub normal: [f32; 3],
    /// Counted in cells of the piece it is of, so its cells can be ruled.
    pub cell: [f32; 2],
    pub albedo: [f32; 3],
    pub glow: [f32; 3],
}

/// A corner of a sheet of water.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct WetCorner {
    pub at: [f32; 3],
    pub normal: [f32; 3],
    pub absorbs: [f32; 3],
    pub index: f32,
    pub scatters: [f32; 3],
    /// How deep it is there, m.
    pub deep: f32,
}

/// A whole sea: a ball of water, and the waves on it here.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct Sea {
    pub dir: [f32; 3],
    pub dist: f32,
    pub clear: f32,
    pub index: f32,
    /// Waves: slope, and phase under the camera.
    pub slope: f32,
    pub phase: f32,
    pub absorbs: [f32; 3],
    /// The first of its [`Hole`]s, and how many, as numbers a card takes.
    pub first: f32,
    /// Wave number and which way they go.
    pub wave: [f32; 3],
    pub holes: f32,
    pub scatters: [f32; 3],
    /// How deep it is, m.
    pub deep: f32,
}

/// How many drops at most show what is behind them bent.
pub const BENT_DROPS: usize = 16;

/// What share of the way to something solid a surface that can be gone through
/// counts as being off, however near it is.
pub const PASSING: f64 = 0.05;

/// Water, from inside it. Its surface is flat as far as can be seen through it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Under {
    /// Which way its surface is, and how far over the camera, m.
    pub up: [f32; 3],
    pub over: f64,
    /// How far down its bed is from the surface, m, and what that is like.
    pub deep: f64,
    pub bed: [f32; 3],
    pub absorbs: [f32; 3],
    pub scatters: [f32; 3],
    pub index: f32,
    /// Waves, as a [`Sea`] has them: slope, phase over the camera, and which way.
    pub slope: f32,
    pub phase: f32,
    pub wave: [f32; 3],
    /// What is left here of the light that fell on the surface, by bands, and how
    /// much further than straight down it has come.
    pub left: [f32; 3],
    pub slant: f32,
}

/// Where a sheet of water is what there is of a sea: the four planes through the
/// planet's centre that bound the piece of ground it is on, each a normal and how
/// far the camera is inside it, m.
pub type Hole = [[f32; 4]; 4];

/// The most of them that are drawn at once.
pub const HOLES: usize = 16;

/// An atmosphere.
#[repr(C)]
#[derive(Debug, Clone, Copy, Pod, Zeroable)]
pub struct Air {
    pub dir: [f32; 3],
    pub dist: f32,
    /// Radius of its bottom, and the camera's height over that, metres.
    pub base: f32,
    pub over: f32,
    pub height: f32,
    pub pad: f32,
    pub scatters: [f32; 3],
    pub pad2: f32,
}

/// What everything is lit by.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Light {
    /// Which way, from the camera, and how far, metres.
    pub dir: [f32; 3],
    pub dist: f32,
    pub colour: [f32; 3],
    /// Whether it is the viewer's own lamp.
    pub lamp: bool,
}

/// What a frame has in it.
#[derive(Default)]
pub struct Picture {
    pub balls: Vec<Ball>,
    pub puffs: Vec<Puff>,
    pub boxes: Vec<Solid>,
    pub bars: Vec<Solid>,
    pub ground: Vec<Corner>,
    pub ground_faces: Vec<u32>,
    pub water: Vec<WetCorner>,
    pub water_faces: Vec<u32>,
    pub seas: Vec<Sea>,
    pub holes: Vec<Hole>,
    pub airs: Vec<Air>,
    /// Young stars' discs, the furthest first.
    pub discs: Vec<Disc>,
    pub light: Option<Light>,
    /// Metres from the camera to the nearest surface of anything.
    pub nearest: f64,
    /// How far there is to go, which is what the camera's speed is by: to the
    /// nearest thing that would stop it, and past the surface of water or a haze
    /// a share of that, [`PASSING`], or nobody would ever be through one.
    pub room: f64,
    /// The water the camera is in, if it is in any.
    pub under: Option<Under>,
    /// Which way is up, in the card's axes; zero where nothing says.
    pub up: [f32; 3],
    pub fov: f64,
    /// World seconds, for what moves by a rule.
    pub instant: f64,
    /// What everything is multiplied by: the eye closing against something
    /// bright.
    pub exposure: f32,
    /// What is behind the middle of the screen, and how far.
    pub middle: Option<Hit>,
}

/// Something under a point of the screen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hit {
    pub thing: Thing,
    /// Metres along the ray.
    pub distance: f64,
    /// Where, in the last scene's frame.
    pub at: Vec3,
    /// A water surface, rather than the thing's own.
    pub water: bool,
    /// Metres along the ray to the first thing that cannot be gone through.
    pub solid: f64,
}

/// What a viewer may choose about a picture.
#[derive(Debug, Clone, Copy)]
pub struct Choices {
    /// The viewer's lamp: on whatever else shines, off, or on only where nothing
    /// else does.
    pub lamp: Lamp,
    pub fov: f64,
    /// Radians a pixel covers.
    pub pixel: f64,
    /// How wide the screen is against its height.
    pub wide: f64,
    /// Every body by itself, and none drawn as one with others; and everything
    /// there is in front, nothing left out for being to one side or behind
    /// something, which is each by itself too. For holding a picture against.
    pub single: bool,
    pub whole: bool,
}

impl Choices {
    /// The least a light is drawn, and a haze, in radians either way
    /// (`shaders.wgsl`, `puff_vs`).
    fn least_light(&self) -> f64 {
        2.2 * self.least_haze()
    }

    fn least_haze(&self) -> f64 {
        2.0 * (0.5 * self.fov).tan() * self.pixel / crate::gpu::FINER as f64
    }
}

/// What is on the screen: the sines and cosines of half its width and height.
struct Edges {
    across: (f64, f64),
    up: (f64, f64),
    /// The angle from the middle of it that a glow is dazzling within.
    dazzle: f64,
}

/// The least cosine of that, for a screen so high.
fn dazzling(fov: f64) -> f64 {
    (0.5 * fov).cos() * 0.8
}

impl Edges {
    fn of(choose: &Choices) -> Edges {
        let t = (0.5 * choose.fov).tan();
        Edges { across: (choose.wide * t).atan().sin_cos(), up: t.atan().sin_cos(), dazzle: dazzling(choose.fov).acos() }
    }

    /// Whether none of a ball at `at`, `reach` metres in radius, can be seen.
    fn miss(&self, at: Vec3, reach: f64) -> bool {
        let (s, c) = self.across;
        at.z * s - at.x.abs() * c < -reach || at.z * self.up.0 - at.y.abs() * self.up.1 < -reach
    }

    /// Whether none of it can dazzle.
    fn dark(&self, at: Vec3, reach: f64) -> bool {
        let d = at.norm();
        (at.z / d).clamp(-1.0, 1.0).acos() - (reach / d).min(1.0).asin() > self.dazzle
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lamp {
    IfDark,
    On,
    Off,
}

fn f3(v: Vec3) -> [f32; 3] {
    [v.x as f32, v.y as f32, v.z as f32]
}

fn rgb(c: Rgb) -> [f32; 3] {
    c.map(|x| x as f32)
}

/// The rule for a piece of ground, back from what was said of it.
pub fn rule_of(g: &GroundView) -> Tiled {
    Tiled {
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

/// From a camera to the card's axes.
struct Eye {
    at: Vec3,
    into: Quat,
}

impl Eye {
    fn dir(&self, v: Vec3) -> Vec3 {
        let c = self.into.rotate(v);
        v3(c.x, c.y, -c.z)
    }
    fn see(&self, p: Vec3) -> Vec3 {
        self.dir(p - self.at)
    }
}

/// A ball nothing shows through, for what is behind it.
struct Shade {
    dir: Vec3,
    /// Half the angle it covers, and how far off its edge is.
    half: f64,
    edge: f64,
}

/// The balls worth looking behind, widest first.
struct Shades(Vec<Shade>);

impl Shades {
    /// Every solid ball in the scene that covers more than a few pixels: a world,
    /// as far out as all of its ground reaches, and what is drawn as one whole.
    fn of(known: &Known, eye: &Eye, optics: &dyn Optics, choose: &Choices) -> Shades {
        // How far in the ground of each world goes, as told.
        let mut worlds: std::collections::HashMap<PathKey, f64> = std::collections::HashMap::new();
        for (&key, h) in known.iter() {
            if let Some(g) = h.ground() {
                let low = g.heights.iter().cloned().fold(0.0f32, f32::min) as f64;
                let over = if g.face == WHOLE_BALL { 0.0 } else { known.get(h.facts.parent).and_then(|p| Some(sits((p, p.ground()?), h, g))).unwrap_or(0.0).min(0.0) };
                // The deepest a coarse cell's bed is drawn (`bed_under`).
                let inside = g.sphere + low + over - sea_over(known, ball_of(known, key));
                let r = worlds.entry(ball_of(known, key)).or_insert(f64::INFINITY);
                *r = r.min(inside);
            }
        }
        let mut out: Vec<Shade> = known
            .iter()
            .filter_map(|(key, h)| {
                let r = match worlds.get(key) {
                    // Drawn in flat pieces, whose middles are under the round.
                    Some(r) => r * (1.0 - 1e-3),
                    None if h.described.is_none() && h.specks.is_empty() && !is_gas(&stuff_of(known, h, 0.0)) && Look::clear(h.facts.radius, &stuff_of(known, h, 0.0), optics).is_none() => h.facts.radius * (1.0 - 1e-6),
                    None => return None,
                };
                let to = eye.see(h.place.at);
                let d = to.norm();
                (d > r && r / d > 4.0 * choose.pixel).then(|| {
                    let edge = ((d - r) * (d + r)).sqrt();
                    Shade { dir: to.scale(1.0 / d), half: r.atan2(edge), edge }
                })
            })
            .collect();
        out.sort_by(|a, b| b.half.total_cmp(&a.half));
        out.truncate(8);
        Shades(out)
    }

    /// Whether all of a ball at `at`, `reach` metres in radius, is behind one.
    fn hide(&self, at: Vec3, reach: f64) -> bool {
        if self.0.is_empty() {
            return false;
        }
        let d = at.norm();
        self.0.iter().any(|s| d - reach > s.edge && (at.dot(s.dir) / d).clamp(-1.0, 1.0).acos() + (reach / d).min(1.0).asin() < s.half)
    }
}

/// What a node is made of, for the optics.
fn stuff_of<'a>(known: &'a Known, h: &Held, temperature: f64) -> Stuff<'a> {
    let r = h.facts.radius.max(1e-300);
    Stuff {
        elements: h.facts.elements,
        pools: h
            .facts
            .mixture
            .entries()
            .iter()
            .filter_map(|p| Some((known.substances.get(&p.substance.0)?, p.phase, p.fraction)))
            .collect(),
        density: h.facts.mass / (4.0 / 3.0 * std::f64::consts::PI * r * r * r),
        temperature,
    }
}

/// Whether a temperature here is one: at a galaxy's or a cluster's tier it is
/// how fast the stars go.
fn is_warmth(h: &Held) -> bool {
    h.facts.tier >= Tier::Planetary.index() as u8
}

/// Whether what this is made of is spread through its volume rather than being
/// a thing with a surface.
fn is_gas(s: &Stuff) -> bool {
    if s.pools.is_empty() {
        // Nobody has said. Hot enough to be nothing else, or too thin.
        return s.temperature > 4000.0 || s.density < 50.0;
    }
    s.pools.iter().filter(|p| p.1 == Phase::Gas).map(|p| p.2).sum::<f64>() > 0.5
}

/// Work out everything there is to draw.
pub fn compose(known: &Known, camera: &Camera, optics: &dyn Optics, choose: &Choices) -> Picture {
    let mut out = Picture { fov: choose.fov, instant: known.instant, nearest: f64::INFINITY, room: f64::INFINITY, ..Default::default() };
    let Some(pose) = camera.pose(known) else { return out };
    let eye = Eye { at: pose.at, into: pose.turn.conjugate() };
    if let (Some(up), Some(anchor)) = (camera.up(known), known.get(camera.anchor)) {
        out.up = f3(eye.dir(anchor.place.turn.rotate(up)));
    }

    let shades = Shades::of(known, &eye, optics, choose);

    // What shines, and how brightly here: watts a square metre.
    let mut shining: Vec<(f64, Vec3, f64, f64)> = Vec::new();
    let mut points: Vec<Point> = Vec::new();
    let edges = Edges::of(choose);
    // Pieces of discs, by whose disc they are of.
    let mut pieces: std::collections::BTreeMap<PathKey, Vec<(&Held, &DiscView)>> = Default::default();
    // What holds a disc is a star with that round it, and no ball of gas.
    let with_disc: std::collections::HashSet<PathKey> = known.iter().filter(|(_, h)| matches!(h.described, Some(Described::Disc(_)))).map(|(_, h)| h.facts.parent).collect();
    // Which bodies of which nodes are nodes themselves.
    let mut stood: std::collections::HashMap<PathKey, Vec<u32>> = std::collections::HashMap::new();
    for (node, slot) in known.promoted.keys() {
        stood.entry(*node).or_default().push(*slot);
    }

    for (&key, h) in known.iter() {
        let to = eye.see(h.place.at);
        let d = to.norm();
        let r = h.facts.radius;
        match &h.described {
            Some(Described::Ground(g)) => {
                ground(&mut out, known, key, h, g, &eye, optics, choose, &shades);
                if g.face == WHOLE_BALL {
                    // From the ground right under it, wherever that is drawn.
                    let under = h.place.turn.conjugate().rotate(eye.at - h.place.at).unit();
                    out.solid((d - g.sphere - ground_at(known, key, under).0).abs().max(1e-9));
                }
            }
            Some(Described::Sheet(s)) => {
                if let Some(under) = known.get(h.facts.parent) {
                    let middle = eye.see(under.place.at + under.place.turn.rotate(s.corner + s.u.scale(0.5 * s.nx as f64 * s.dx) + s.v.scale(0.5 * s.ny as f64 * s.dx)));
                    let tall = s.bed.iter().zip(&s.depth).filter(|(b, _)| b.is_finite()).map(|(b, d)| (b.abs() + d.abs()) as f64).fold(0.0, f64::max);
                    if !choose.whole && shades.hide(middle, (s.nx + s.ny) as f64 * s.dx + tall) {
                        continue;
                    }
                    let Some(level) = Level::shown(known, h.facts.parent, s) else { continue };
                    sheet(&mut out, &stuff_of(known, h, h.facts.temperature), under.place, &level, &eye, optics);
                }
                continue;
            }
            Some(Described::Sea(s)) => {
                let Some(planet) = known.get(h.facts.parent) else { continue };
                let from = eye.at - planet.place.at;
                let here = planet.place.turn.conjugate().rotate(from).unit();
                let cell = s.cells.iter().max_by(|a, b| dot(a.up, here).total_cmp(&dot(b.up, here)));
                let radius = s.radius + cell.map(|c| c.eta as f64).unwrap_or(0.0);
                let d = from.norm().max(1e-300);
                let m = optics.medium(&Stuff { density: s.density, ..stuff_of(known, h, h.facts.temperature) });
                let (wave, slope, phase) = cell.and_then(|c| waves_of(s, c, planet, here, radius, known.instant)).unwrap_or((Vec3::ZERO, 0.0, 0.0));
                let wave = eye.dir(wave);
                out.nearest = out.nearest.min((d - radius).abs().max(1e-9));
                let first = out.holes.len();
                for g in sheets_of(known, h.facts.parent).into_iter().take(HOLES - first) {
                    out.holes.push(sides_of(g).map(|n| {
                        let n = planet.place.turn.rotate(n);
                        let to = f3(eye.dir(n));
                        [to[0], to[1], to[2], n.dot(from) as f32]
                    }));
                }
                out.seas.push(Sea {
                    dir: f3(eye.dir(Vec3::ZERO - from).unit()),
                    dist: d as f32,
                    clear: ((d - radius) * (d + radius) / (d * d)) as f32,
                    index: m.index as f32,
                    slope: slope as f32,
                    phase: phase as f32,
                    absorbs: rgb(m.absorbs),
                    first: first as f32,
                    wave: f3(wave),
                    holes: (out.holes.len() - first) as f32,
                    scatters: rgb(m.scatters),
                    deep: s.depth as f32,
                });
                continue;
            }
            Some(Described::Air(a)) => {
                let Some(planet) = known.get(h.facts.parent) else { continue };
                let from = eye.at - planet.place.at;
                let d = from.norm().max(1e-300);
                let m = optics.medium(&Stuff { density: a.density, ..stuff_of(known, h, h.facts.temperature) });
                out.airs.push(Air {
                    dir: f3(eye.dir(Vec3::ZERO - from).unit()),
                    dist: d as f32,
                    base: a.base as f32,
                    over: (d - a.base) as f32,
                    height: a.height as f32,
                    pad: 0.0,
                    scatters: rgb(m.scatters),
                    pad2: 0.0,
                });
                continue;
            }
            Some(Described::Disc(v)) => {
                pieces.entry(h.facts.parent).or_default().push((h, v));
                continue;
            }
            None => {}
        }

        let warm = is_warmth(h);
        let hot = if warm {
            let t = surface_temperature(h.facts.luminosity, r);
            if t > 0.0 { t } else { h.facts.temperature }
        } else {
            0.0
        };
        let stuff = stuff_of(known, h, hot);
        let gas = is_gas(&stuff) && !with_disc.contains(&key);
        let ground = h.ground().is_some();
        if gas && inside_air(known, h) {
            // A planet's air at a planet's density, which its own description
            // is the drawing of.
            continue;
        }
        if warm && h.facts.luminosity > 0.0 && hot > 1500.0 {
            shining.push((h.facts.luminosity / (4.0 * std::f64::consts::PI * d * d), to, hot, r));
        }

        // Light it still sends elsewhere, and nothing here. Haze is drawn wider
        // than it is.
        if !choose.whole && h.specks.is_empty() && shades.hide(to, 3.0 * r) {
            continue;
        }

        // The node itself, where there is nothing in it to show instead — or
        // where there is and it cannot be seen for the glare.
        let thick = thickness(&stuff, r, optics);
        let solid = !gas || is_opaque(h, &stuff, r, optics);
        let whole = !ground && !with_disc.contains(&key) && (h.specks.is_empty() || (gas && solid && d > r));
        if whole {
            if solid {
                match Look::clear(r, &stuff, optics).filter(|_| !gas) {
                    Some(l) => {
                        out.nearest = out.nearest.min((d - r).max(0.1 * r));
                        puff(&mut points, &mut out, to, r, l, true);
                    }
                    None => push_ball(&mut out, to, r, &optics.surface(&stuff), glow(hot), gas),
                }
            } else {
                puff(&mut points, &mut out, to, r, Look::of(thick, h.facts.mass, &stuff, warm, optics, BodyKind::Super as u8), true);
            }
            if gas && solid {
                continue;
            }
        }
        if h.specks.is_empty() || (gas && solid && d > r) {
            continue;
        }

        // What is in it.
        let dt = h.carry(known.instant);
        let whole_surface = optics.surface(&stuff);
        let mut of_its_own: std::collections::HashMap<u32, Surface> = std::collections::HashMap::new();
        let turn = h.place.turn;
        let crowd = h.crowd();
        let looks = Looks::of(h, crowd, &stuff, warm, gas, optics);
        // Those that are nodes, which are drawn as what they are.
        let mut nodes: Vec<usize> = stood.get(&key).into_iter().flatten().filter_map(|&slot| crowd.place(h.speck_in(slot)?)).collect();
        nodes.sort_unstable();
        // A light is drawn twice as wide as its body (`puff_vs`), and nothing is
        // drawn under a few pixels.
        let hem = 3.0 * choose.pixel;
        crowd.walk(|met| {
            let i = match met {
                Met::One(i) => i,
                Met::Group(c) => {
                    if choose.whole {
                        return true;
                    }
                    let p = (c.at + c.vel.scale(dt as f64)).scale(r);
                    let at = eye.see(h.out(p, c.vel.scale(r)));
                    let (reach, most) = (h.reach(p, c.reach * r, c.stray * r, dt as f64), c.most * r);
                    if shades.hide(at, reach + 2.0 * most) {
                        return false;
                    }
                    let d = at.norm();
                    let l = looks.within(c.first, c.last);
                    if d - reach < out.nearest || l.solid > 0 && d - reach < out.room {
                        return true;
                    }
                    if at.z < -reach && l.solid == 0 || edges.miss(at, reach + most + hem * d) && (l.solid == 0 || edges.dark(at, reach)) {
                        return false;
                    }
                    let k = nodes.partition_point(|n| *n < c.first);
                    if nodes.get(k).is_some_and(|n| *n < c.last) {
                        return true;
                    }
                    return choose.single || !merge(&mut points, &mut out, c, &l, at, d, reach, r, h.apart(p, dt as f64), choose);
                }
            };
            if nodes.binary_search(&i).is_ok() {
                return false;
            }
            let s = &h.specks[crowd.order[i] as usize];
            let p = s.at(dt);
            let at = eye.see(h.out(v3(p[0] as f64, p[1] as f64, p[2] as f64).scale(r), v3(s.vel[0] as f64, s.vel[1] as f64, s.vel[2] as f64).scale(r)));
            let size = s.radius as f64 * r;
            let reach = size.max(s.half.iter().map(|x| *x as f64).sum::<f64>() * r);
            let look = looks.each[i];
            if at.z < -reach {
                let off = (at.norm() - reach).max(1e-9 * reach);
                if look == Look::Solid { out.solid(off) } else { out.nearest = out.nearest.min(off) }
                return false;
            }
            let hidden = shades.hide(at, 3.0 * reach);
            if hidden && !choose.whole {
                return false;
            }
            let own = |of_its_own: &mut std::collections::HashMap<u32, Surface>| -> Surface {
                if s.substance == u32::MAX {
                    return whole_surface;
                }
                *of_its_own.entry(s.substance).or_insert_with(|| match known.substances.get(&s.substance) {
                    Some(v) => optics.surface(&Stuff { pools: vec![(v, Phase::Solid, 1.0)], temperature: hot, density: v.density, ..Default::default() }),
                    None => whole_surface,
                })
            };
            let aside = edges.miss(at, reach + size + hem * at.norm());
            let heat = if warm { glow(s.temperature as f64) } else { [0.0; 3] };
            if !s.is_ball() {
                let half = s.half.map(|x| x as f64 * r);
                let thin = half.iter().cloned().fold(f64::INFINITY, f64::min);
                out.solid((at.norm() - reach).max(0.1 * thin));
                if aside && !choose.whole {
                    return false;
                }
                let q = Quat { w: s.turn[3] as f64, v: v3(s.turn[0] as f64, s.turn[1] as f64, s.turn[2] as f64) };
                let axis = |v: Vec3| f3(eye.dir(turn.rotate(q.rotate(v))));
                let look = own(&mut of_its_own);
                let x = Solid {
                    x: axis(v3(half[0], 0.0, 0.0)),
                    y: axis(v3(0.0, half[1], 0.0)),
                    z: axis(v3(0.0, 0.0, half[2])),
                    at: f3(at),
                    rough: look.rough as f32,
                    metal: look.metal as f32,
                    albedo: rgb(look.albedo),
                    glow: rgb(heat),
                    pad: 0.0,
                    pad2: 0.0,
                    pad3: 0.0,
                    pad4: 0.0,
                };
                if s.rod { &mut out.bars } else { &mut out.boxes }.push(x);
                return false;
            }
            let off = (at.norm() - size).max(1e-3 * size);
            match look {
                Look::Solid => out.solid(off),
                // Inside a haze there is as much way to go as there is of it.
                _ => out.nearest = out.nearest.min(off.max(0.1 * size)),
            }
            match look {
                Look::Light { .. } if aside && !choose.whole => {}
                Look::Haze { .. } | Look::Clear { .. } if aside && !choose.whole => {}
                Look::Solid if aside && !choose.whole && edges.dark(at, reach) => {}
                Look::Solid => push_ball(&mut out, at, size, &own(&mut of_its_own), heat, false),
                // Out of sight is no part of what the eye opens to.
                look => puff(&mut points, &mut out, at, size, look, !aside && !hidden),
            }
            false
        });
    }

    points_of_light(&mut out, points, choose);
    out.puffs.sort_by(|a, b| b.dist.total_cmp(&a.dist));
    // The picture so far is copied for each drop that bends what is behind it, so it is
    // done for the largest, where it can be seen. The rest are seen straight through.
    let mut drops: Vec<usize> = (0..out.puffs.len()).filter(|i| out.puffs[*i].point < 0.0 && out.puffs[*i].ratio as f64 > 4.0 * choose.pixel).collect();
    drops.sort_by(|a, b| out.puffs[*b].ratio.total_cmp(&out.puffs[*a].ratio));
    for i in drops.into_iter().take(BENT_DROPS) {
        out.puffs[i].bends = 1.0;
    }

    // How bright the screen is of what glows on it, by how much of it that is.
    let screen = 1.6 * choose.fov * choose.fov;
    let mut glare = 0.0;
    for b in &out.balls {
        let r = (b.ratio as f64).min(choose.fov);
        if b.dir[2] > dazzling(choose.fov) as f32 {
            glare += b.glow.iter().map(|x| *x as f64).sum::<f64>() / 3.0 * std::f64::consts::PI * r * r / screen;
        }
    }
    out.exposure = (1.0 / (1.0 + 3.0 * glare)).max(1e-9) as f32;
    out.under = under(known, &eye, optics);
    discs(&mut out, known, &eye, optics, &pieces, &shining);
    light(&mut out, shining, choose);
    out.middle = pick_past(known, &pose, v3(0.0, 0.0, -1.0), Some(optics));
    if !out.nearest.is_finite() {
        out.nearest = known.frame().and_then(|f| known.get(f)).map(|h| h.facts.radius).unwrap_or(1.0);
    }
    // Heights over ground are told by the ground.
    if let Some(m) = out.middle {
        out.nearest = out.nearest.min(m.distance);
        out.room = out.room.min(m.solid);
    }
    out.room = if out.room.is_finite() { out.nearest.max(PASSING * out.room).min(out.room) } else { out.nearest };
    out
}

impl Picture {
    /// There is something so far off that cannot be gone through.
    fn solid(&mut self, off: f64) {
        self.nearest = self.nearest.min(off);
        self.room = self.room.min(off);
    }
}

/// Optical depths in the radius of a ball of gas, in the band that goes furthest.
fn thickness(stuff: &Stuff, r: f64, optics: &dyn Optics) -> f64 {
    let m = optics.medium(stuff);
    r * (0..3).map(|k| m.absorbs[k] + m.scatters[k]).fold(f64::INFINITY, f64::min)
}

/// Whether that much of a gas has a surface to look at, as a star has.
fn is_opaque(h: &Held, stuff: &Stuff, r: f64, optics: &dyn Optics) -> bool {
    is_warmth(h) && thickness(stuff, r, optics) > 30.0
}

/// Whether one node is what another is in, at any remove.
fn holds(known: &Known, outer: PathKey, inner: PathKey) -> bool {
    let mut at = inner;
    while let Some(h) = known.get(at) {
        if h.facts.parent == at {
            return false;
        }
        at = h.facts.parent;
        if at == outer {
            return true;
        }
    }
    false
}

/// A gas in a planet's own air, which the air's description already draws.
fn inside_air(known: &Known, h: &Held) -> bool {
    known.iter().any(|(_, a)| match &a.described {
        // What the planet itself is in is not in its air.
        Some(Described::Air(_)) if holds(known, h.facts.key, a.facts.parent) => false,
        Some(Described::Air(x)) => known.get(a.facts.parent).is_some_and(|p| {
            let up = (h.place.at - p.place.at).norm() - h.facts.radius - x.base;
            let around = x.density * (-(up.max(0.0)) / x.height.max(1e-300)).exp();
            let own = h.facts.mass / (4.0 / 3.0 * std::f64::consts::PI * h.facts.radius.powi(3));
            up < 10.0 * x.height && own < 3.0 * around
        }),
        _ => false,
    })
}

fn dot(a: [f32; 3], b: Vec3) -> f64 {
    a[0] as f64 * b.x + a[1] as f64 * b.y + a[2] as f64 * b.z
}

fn push_ball(out: &mut Picture, to: Vec3, r: f64, s: &Surface, heat: Rgb, gas: bool) {
    let d = to.norm().max(1e-300);
    if to.z < -r {
        return;
    }
    out.solid((d - r).abs().max(1e-6 * r));
    let u = to.scale(1.0 / d);
    out.balls.push(Ball {
        dir: f3(u),
        dist: d as f32,
        ratio: (r / d) as f32,
        clear: ((d - r) / d * ((d + r) / d)) as f32,
        rough: s.rough as f32,
        metal: s.metal as f32,
        albedo: rgb(s.albedo),
        pad: 0.0,
        glow: rgb(heat),
        gas: gas as u8 as f32,
    });
}

/// How something small or thin looks, wherever it is looked at from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Look {
    /// A surface, which is worked out when it is drawn.
    Solid,
    /// Too thin to see.
    Nothing,
    /// Its light, watts over all the directions it goes in, and its colour.
    Light { power: f64, colour: Rgb },
    /// How deep it is through the middle, and its colour.
    Haze { depth: f64, colour: Rgb },
    /// A liquid light goes through: a surface, and what is behind it. As deep
    /// through the middle, and how much it bends light.
    Clear { depth: f64, colour: Rgb, index: f64 },
}

impl Look {
    /// Of a piece of a liquid `size` in radius, if light goes through that much.
    fn clear(size: f64, stuff: &Stuff, optics: &dyn Optics) -> Option<Look> {
        let of = |wet: bool| stuff.pools.iter().filter(|p| matches!(p.1, Phase::Liquid | Phase::Dissolved) == wet).map(|p| p.2).sum::<f64>();
        if of(true) <= 0.95 * (of(true) + of(false)) || !optics.is_clear(stuff, 2.0 * size) {
            return None;
        }
        let m = optics.medium(stuff);
        let all: Rgb = std::array::from_fn(|k| m.absorbs[k] + m.scatters[k]);
        let colour = std::array::from_fn(|k| 0.5 * m.scatters[k] / all[k].max(1e-300));
        Some(Look::Clear { depth: 2.0 * size * all.iter().sum::<f64>() / 3.0, colour, index: m.index })
    }

    /// Of something thin, or a light.
    fn of(thick: f64, mass: f64, stuff: &Stuff, warm: bool, optics: &dyn Optics, kind: u8) -> Look {
        let starry = kind == BodyKind::Star as u8 || kind == BodyKind::Super as u8 && !warm;
        if starry {
            // Starlight goes about as the mass of the stars, and what is not made of
            // anything that shines gives none.
            let bright = 1.0 - stuff.elements[phys::units::CoarseElement::Other as usize] as f64;
            let power = bright.max(0.0) * mass / M_SUN * SUN / (4.0 * std::f64::consts::PI);
            if !(power > 0.0) {
                return Look::Nothing;
            }
            // A star's surface is hotter the more there is of it; a crowd's
            // light is that of its middling members.
            let t = if kind == BodyKind::Star as u8 { 5772.0 * (mass / M_SUN).clamp(0.08, 60.0).powf(0.55) } else { 5000.0 };
            let c = glow(t);
            let top = c.iter().cloned().fold(0.0, f64::max).max(1e-300);
            return Look::Light { power, colour: c.map(|x| x / top) };
        }
        let heat = if warm { glow(stuff.temperature) } else { [0.0; 3] };
        // Too thin to see, unless the optics would have it shown all the same.
        let depth = thick.max(optics.least_haze());
        if depth < 1e-3 && heat[0] <= 0.0 {
            return Look::Nothing;
        }
        let m = optics.medium(stuff);
        let all: f64 = (0..3).map(|k| m.scatters[k] + m.absorbs[k]).sum::<f64>().max(1e-300) / 3.0;
        let share = 1.0 - (-depth).exp();
        Look::Haze { depth, colour: std::array::from_fn(|k| 0.35 * m.scatters[k] / all + heat[k] * share) }
    }
}

/// How the bodies of a node look, in its crowd's order, and what any run of them
/// comes to.
#[derive(Debug, Clone)]
pub struct Looks {
    /// What they were worked out from.
    of: (Vec<u32>, Vec<(u32, Phase, u32)>, bool, bool, [u64; 2]),
    each: Vec<Look>,
    /// All before each: a run's are one of these less another.
    sums: Vec<Sum>,
}

/// What some bodies come to together.
#[derive(Debug, Clone, Copy, Default)]
struct Sum {
    solid: u32,
    lights: u32,
    hazes: u32,
    power: f64,
    /// Depth by the square of the radius: what light it takes from behind it.
    takes: f64,
    /// The colours, by either of those.
    colour: Rgb,
}

impl Looks {
    fn of(h: &Held, crowd: &Crowd, stuff: &Stuff, warm: bool, gas: bool, optics: &dyn Optics) -> std::sync::Arc<Looks> {
        let of = (
            stuff.elements.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            h.facts.mixture.entries().iter().map(|p| (p.substance.0, p.phase, (p.fraction as f32).to_bits())).collect::<Vec<_>>(),
            warm,
            gas,
            // A node's size is what its bodies' are in units of.
            [h.facts.radius, optics.least_haze()].map(f64::to_bits),
        );
        if let Some(l) = crowd.looks.borrow().as_ref().filter(|l| l.of == of) {
            return l.clone();
        }
        let r = h.facts.radius;
        let mut each = Vec::with_capacity(crowd.order.len());
        let mut sums = Vec::with_capacity(crowd.order.len() + 1);
        let mut sum = Sum::default();
        sums.push(sum);
        for &k in &crowd.order {
            let s = &h.specks[k as usize];
            let look = look_of(s, r, stuff, warm, gas, optics);
            let add = |sum: &mut Sum, w: f64, c: Rgb| (0..3).for_each(|k| sum.colour[k] += w * c[k]);
            match look {
                Look::Nothing => {}
                // Never drawn as one with others, either.
                Look::Solid | Look::Clear { .. } => sum.solid += 1,
                Look::Light { power, colour } => {
                    sum.lights += 1;
                    sum.power += power;
                    add(&mut sum, power, colour);
                }
                Look::Haze { depth, colour } => {
                    let takes = depth * (s.radius as f64).powi(2);
                    sum.hazes += 1;
                    sum.takes += takes;
                    add(&mut sum, takes, colour);
                }
            }
            each.push(look);
            sums.push(sum);
        }
        let out = std::sync::Arc::new(Looks { of, each, sums });
        *crowd.looks.borrow_mut() = Some(out.clone());
        out
    }

    fn within(&self, first: usize, last: usize) -> Sum {
        let (a, b) = (&self.sums[first], &self.sums[last]);
        Sum {
            solid: b.solid - a.solid,
            lights: b.lights - a.lights,
            hazes: b.hazes - a.hazes,
            power: b.power - a.power,
            takes: b.takes - a.takes,
            colour: std::array::from_fn(|k| b.colour[k] - a.colour[k]),
        }
    }
}

/// How one body of a node looks.
fn look_of(s: &Speck, r: f64, stuff: &Stuff, warm: bool, gas: bool, optics: &dyn Optics) -> Look {
    if !s.is_ball() {
        return Look::Solid;
    }
    let size = s.radius as f64 * r;
    let kind = s.kind;
    let v = (4.0 / 3.0 * std::f64::consts::PI * size.powi(3)).max(1e-300);
    let here = Stuff { density: s.mass as f64 / v, temperature: if warm { s.temperature as f64 } else { 0.0 }, ..stuff.clone() };
    let floats = kind == BodyKind::GasParcel as u8
        || kind == BodyKind::Super as u8
        || kind == BodyKind::Star as u8
        // Where nobody has said what any of it is, each is what it is itself: a
        // moon is not a gas for there being nothing round it.
        || if stuff.pools.is_empty() { is_gas(&here) } else { gas };
    if !floats {
        return if s.substance == u32::MAX { Look::clear(size, &here, optics).unwrap_or(Look::Solid) } else { Look::Solid };
    }
    let m = optics.medium(&here);
    let thick = size * (0..3).map(|k| m.absorbs[k] + m.scatters[k]).fold(f64::INFINITY, f64::min);
    Look::of(thick, s.mass as f64, &here, warm, optics, kind)
}

/// Something thin, or a light. A light is put by until all of them are known.
fn puff(points: &mut Vec<Point>, out: &mut Picture, to: Vec3, r: f64, look: Look, seen: bool) {
    let d = to.norm().max(1e-300);
    if to.z < -r || !(r > 0.0) {
        return;
    }
    let p = Puff { dir: f3(to.scale(1.0 / d)), dist: d as f32, ratio: (r / d) as f32, depth: 0.0, point: 0.0, bends: 0.0, colour: [0.0; 3], index: 0.0 };
    match look {
        Look::Light { power, colour } => points.push(Point { flux: power / (d * d), puff: Puff { point: 1.0, ..p }, colour, many: 1.0, seen }),
        Look::Haze { depth, colour } => out.puffs.push(Puff { depth: depth as f32, colour: rgb(colour), ..p }),
        // The shader tells one by the sign.
        Look::Clear { depth, colour, index } => out.puffs.push(Puff { point: -1.0, depth: depth as f32, colour: rgb(colour), index: index as f32, ..p }),
        Look::Nothing | Look::Solid => {}
    }
}

/// A light, or some near enough together to be drawn as one.
struct Point {
    /// Watts a square metre, here.
    flux: f64,
    puff: Puff,
    colour: Rgb,
    /// How many it is.
    many: f64,
    seen: bool,
}

/// How far apart some bodies may be to be drawn as one, in the radii of the least
/// of them as it is drawn: a light and a haze have soft edges, and some that are
/// close beside that are as good as in one place.
const TOGETHER: f64 = 0.15;

/// Draw some bodies as one, if it would look the same: as much light, or as much
/// taken of what is behind, of the colour they are together.
/// Whether it was done.
#[allow(clippy::too_many_arguments)]
fn merge(points: &mut Vec<Point>, out: &mut Picture, c: &Cell, l: &Sum, at: Vec3, d: f64, reach: f64, r: f64, dt: f64, choose: &Choices) -> bool {
    if l.solid > 0 || l.lights > 0 && l.hazes > 0 {
        return false;
    }
    if l.lights + l.hazes == 0 {
        return true;
    }
    // What is far for one must be far for all.
    if at.z < reach || reach > 0.1 * d {
        return false;
    }
    let light = l.lights > 0;
    // As drawn: a light at twice its size, and either at no less than so many
    // pixels across.
    let (twice, floor) = if light { (2.0, choose.least_light()) } else { (1.0, choose.least_haze()) };
    let drawn = |size: f64| (twice * size * r / d).max(floor);
    let one_way = |x: f64| (x / 3f64.sqrt() + c.stray * dt.abs()) * r / d;
    // The furthest of them and not how far they are as a rule: a dim star well
    // away from a bright one is hardly any of the mass, and is seen all the same.
    if one_way(c.furthest) > TOGETHER * drawn(c.least) {
        return false;
    }
    let mut p = Puff { dir: f3(at.scale(1.0 / d)), dist: d as f32, ratio: 0.0, depth: 0.0, point: light as u8 as f32, bends: 0.0, colour: [0.0; 3], index: 0.0 };
    let size = c.square.sqrt();
    if light {
        p.ratio = (size * r / d) as f32;
        points.push(Point { flux: l.power / (d * d), puff: p, colour: l.colour.map(|x| x / l.power), many: l.lights as f64, seen: true });
        return true;
    }
    // A haze has more of an edge than a light, and is made as wide as they are
    // spread: its depth goes as `(1 - m^2)^(3/2)` across it, whose mean square
    // distance from the middle, one way, is a seventh.
    let one = drawn(size);
    let wide = (one * one + 7.0 * one_way(c.spread).powi(2)).sqrt();
    p.ratio = wide as f32;
    p.depth = (l.takes / c.square.max(1e-300) * (one / wide).powi(2)) as f32;
    p.colour = rgb(l.colour.map(|x| x / l.takes));
    out.puffs.push(p);
    true
}

/// Points of light, each as bright as the light it sends is spread: over its own
/// face, or over a pixel where it has none to speak of. The eye opens to what
/// there is of it — the brightest few places on the screen come out white, and
/// a crowd is as much brighter than a straggler as it is thicker.
fn points_of_light(out: &mut Picture, points: Vec<Point>, choose: &Choices) {
    // Light falling on each patch of the screen a fortieth of it high.
    let patch = choose.fov / 40.0;
    let up = (0.5 * choose.fov).tan() / patch;
    let (up, across) = (up.ceil() as i32, (choose.wide * up).ceil() as i32);
    let row = (2 * across + 1) as usize;
    let mut sky = vec![0.0f64; row * (2 * up + 1) as usize];
    let mut everywhere = 0.0;
    let least = 1.1 * choose.pixel * choose.fov;
    for Point { flux, puff: p, seen, .. } in &points {
        if p.dir[2] <= 0.0 || !seen {
            continue;
        }
        let (x, y) = ((p.dir[0] / p.dir[2]) as f64 / patch, (p.dir[1] / p.dir[2]) as f64 / patch);
        let wide = (p.ratio as f64 / patch).ceil() as i32;
        if wide > 6 {
            // It fills the view, or near enough: light over all of it.
            everywhere += flux / (std::f64::consts::PI * (p.ratio as f64).powi(2)) * patch * patch;
            continue;
        }
        let share = flux / ((2 * wide + 1) * (2 * wide + 1)) as f64;
        for j in (y as i32 - wide).max(-up)..=(y as i32 + wide).min(up) {
            for i in (x as i32 - wide).max(-across)..=(x as i32 + wide).min(across) {
                sky[(j + up) as usize * row + (i + across) as usize] += share;
            }
        }
    }
    let mut all: Vec<f64> = sky.into_iter().filter(|f| *f > 0.0 || everywhere > 0.0).collect();
    if all.is_empty() {
        return;
    }
    all.iter_mut().for_each(|f| *f += everywhere);
    let k = all.len() * 95 / 100;
    let top = *all.select_nth_unstable_by(k, |a, b| a.total_cmp(b)).1 / (patch * patch);
    for Point { flux, puff: mut p, colour, many, .. } in points {
        let r = (2.0 * p.ratio as f64).max(least);
        // A lone star is still a star: never too faint to see at all.
        let b = flux / many / (std::f64::consts::PI * r * r) / top.max(1e-300);
        let b = many * b.clamp(0.12 * (least / r).min(1.0), 40.0);
        p.colour = rgb(colour.map(|x| 1.2 * x * b));
        out.puffs.push(p);
    }
}

/// The discs round young stars, each gathered from its pieces.
///
/// Lit by the brightest thing within its inner edge, and against what the eye is
/// used to: what the star's light is where the camera is.
fn discs(out: &mut Picture, known: &Known, eye: &Eye, optics: &dyn Optics, pieces: &std::collections::BTreeMap<PathKey, Vec<(&Held, &DiscView)>>, shining: &[(f64, Vec3, f64, f64)]) {
    let used_to = shining.iter().map(|s| s.0).fold(0.0, f64::max);
    for of in pieces.values() {
        let (h, v) = of[0];
        let turned = |h: &Held, v: Vec3| h.place.turn.rotate(v);
        let middle = h.place.at + turned(h, v.middle);
        let up = turned(h, v.up).unit();
        let x = {
            let s = turned(h, v.start);
            (s - up.scale(s.dot(up))).unit()
        };
        let y = up.cross(x);
        let gathered: Vec<Piece> = of
            .iter()
            .map(|(h, v)| {
                let node = stuff_of(known, h, h.facts.temperature);
                let mut elements = [0.0; phys::units::COARSE_ELEMENTS];
                for e in [CoarseElement::Hydrogen, CoarseElement::Helium] {
                    elements[e as usize] = node.elements[e as usize];
                }
                let gas = Stuff {
                    elements,
                    pools: node.pools.iter().filter(|p| p.1 == Phase::Gas).cloned().collect(),
                    density: v.gas / (v.thickness * std::f64::consts::TAU.sqrt()).max(1e-300),
                    temperature: node.temperature,
                };
                let grains = v
                    .grains
                    .iter()
                    .map(|g| {
                        let pools: Vec<_> = g.of.iter().filter_map(|(id, share)| Some((known.substances.get(id)?, Phase::Solid, *share as f64))).collect();
                        if pools.is_empty() { disc::grains_of(&node) } else { Stuff { pools, temperature: node.temperature, ..Default::default() } }
                    })
                    .collect();
                let glow = if used_to > 0.0 { glow(node.temperature).map(|g| g * SUNLIGHT / used_to) } else { glow(node.temperature) };
                Piece { view: v, from: v.from + disc::angle_of(turned(h, v.start), x, y), gas, grains, glow }
            })
            .collect();
        let Some(mut d) = Disc::of(&gathered, optics) else { continue };
        let at = eye.see(middle);
        d.at = f3(at);
        d.axes = [x, y, up].map(|a| f3(eye.dir(a)));
        let star = shining.iter().filter(|s| (s.1 - at).norm() < (d.inner as f64).max(2.0 * s.3)).max_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((flux, to, t, _)) = star {
            let c = glow(*t);
            let top = c.iter().cloned().fold(0.0, f64::max).max(1e-300);
            d.light = rgb(c.map(|x| x / top * flux / used_to * to.norm2()));
        }
        out.nearest = out.nearest.min((at.norm() - d.outer as f64).max(0.02 * at.norm()).max(1.0));
        out.discs.push(d);
    }
    let far = |d: &Disc| v3(d.at[0] as f64, d.at[1] as f64, d.at[2] as f64).norm();
    out.discs.sort_by(|a, b| far(b).total_cmp(&far(a)));
}

/// What it is all lit by: the brightest thing in the sky, if it is bright
/// enough here to see by, or the viewer's lamp.
fn light(out: &mut Picture, mut shining: Vec<(f64, Vec3, f64, f64)>, choose: &Choices) {
    shining.sort_by(|a, b| b.0.total_cmp(&a.0));
    // A disc is lit by its star however far off it is looked at from.
    let least = if out.discs.is_empty() { 1e-3 * SUNLIGHT } else { 0.0 };
    let sun = shining.first().filter(|s| s.0 > least).copied();
    // Water takes some of it on the way down, and the eye opens to what is left.
    let mut here = 1.0;
    if let (Some(u), Some((_, to, ..))) = (&mut out.under, sun) {
        let sine = 1.0 - (to.unit().dot(v3(u.up[0] as f64, u.up[1] as f64, u.up[2] as f64)).max(0.0)).powi(2);
        let slant = 1.0 / (1.0 - sine / (u.index as f64).powi(2)).max(0.05).sqrt();
        let left = [0, 1, 2].map(|k| (-(u.absorbs[k] + u.scatters[k]) as f64 * slant * u.over).exp());
        here = left.iter().cloned().fold(0.0, f64::max);
        (u.slant, u.left) = (slant as f32, rgb(left));
    }
    let lamp = match choose.lamp {
        Lamp::On => true,
        Lamp::Off => false,
        Lamp::IfDark => sun.is_none_or(|s| s.0 * here < least),
    };
    if lamp {
        if let Some(u) = &mut out.under {
            // It goes with the camera, and no water is taken to be before it.
            (u.slant, u.left) = (0.0, [1.0; 3]);
        }
        // Over the left shoulder, and from above where there is an above.
        let up = v3(out.up[0] as f64, out.up[1] as f64, out.up[2] as f64);
        let from = if up.norm() > 0.5 { v3(-0.85, 0.0, -0.1) + up.scale(0.65) } else { v3(-0.45, 0.70, -0.55) };
        out.light = Some(Light { dir: f3(from.unit()), dist: 1e30, colour: [1.0; 3], lamp: true });
    } else if let Some((_, to, t, _)) = sun {
        let c = glow(t);
        let top = c.iter().cloned().fold(0.0, f64::max).max(1e-300);
        out.exposure /= here as f32;
        // The eye is taken to be used to it: what it lights here is as bright
        // as what the Sun lights.
        out.light = Some(Light { dir: f3(to.unit()), dist: to.norm() as f32, colour: rgb(c.map(|x| x / top)), lamp: false });
    }
}

/// How far under its sphere a piece of ground is drawn, m: at the bottom of the
/// sea, on a world that has one.
///
/// The engine's ground carries no seabed yet — it is the sphere the sea stands
/// at (`ocean`, "The seabed is flat for now") — while the sea says how deep it
/// is. The two at one height take turns to be seen, from one dot of the screen to
/// the next. What is drawn as it is told is ground that something has been said of:
/// it has relief, or water over it that is told by a sheet, and is cut finer than
/// the sea is deep; or it is a piece of such ground, or holds some.
fn bed_under(known: &Known, key: PathKey) -> f64 {
    known.beds.get_or_init(|| beds_of(known)).get(&key).copied().unwrap_or(0.0)
}

fn beds_of(known: &Known) -> std::collections::HashMap<PathKey, f64> {
    let depths: Vec<(PathKey, f64)> = known.iter().filter_map(|(_, h)| if let Some(Described::Sea(s)) = &h.described { Some((h.facts.parent, s.depth)) } else { None }).collect();
    if depths.is_empty() {
        return Default::default();
    }
    let sheets: std::collections::HashSet<PathKey> = known.iter().filter(|(_, h)| matches!(h.described, Some(Described::Sheet(_)))).map(|(_, h)| h.facts.parent).collect();
    let grounds: Vec<(PathKey, &GroundView, f64)> = known
        .iter()
        .filter_map(|(k, h)| {
            let g = h.ground()?;
            let ball = ball_of(known, *k);
            Some((*k, g, depths.iter().find(|d| d.0 == ball)?.1))
        })
        .collect();
    let fine = |g: &GroundView, depth: f64| g.side / g.cells.max(1) as f64 <= depth;
    let said: std::collections::HashSet<PathKey> = grounds.iter().filter(|(k, g, depth)| fine(g, *depth) && (sheets.contains(k) || g.heights.iter().any(|x| *x != 0.0))).map(|g| g.0).collect();
    let mut stands = said.clone();
    for (key, ..) in &grounds {
        // Everything on the way up from ground that is said, and everything on the
        // way down to a piece of it.
        let (mut way, mut at) = (vec![*key], *key);
        let mut found = said.contains(key);
        while let Some(p) = known.get(at).map(|h| h.facts.parent).filter(|p| *p != at && known.get(*p).is_some_and(|x| x.ground().is_some())) {
            if said.contains(&p) {
                stands.extend(way.iter());
            }
            if found {
                stands.insert(p);
            }
            found |= said.contains(&p);
            way.push(p);
            at = p;
        }
    }
    grounds.iter().map(|(k, g, depth)| (*k, if fine(g, *depth) && stands.contains(k) { 0.0 } else { *depth })).collect()
}

/// How deep the sea of a world is, if it has one.
fn sea_over(known: &Known, ball: PathKey) -> f64 {
    known.iter().find_map(|(_, h)| if let Some(Described::Sea(s)) = &h.described { (h.facts.parent == ball).then_some(s.depth) } else { None }).unwrap_or(0.0)
}

/// The world a piece of ground is a piece of.
fn ball_of(known: &Known, key: PathKey) -> PathKey {
    let mut ball = key;
    while let Some(h) = known.get(ball) {
        if h.ground().is_none_or(|g| g.face == WHOLE_BALL) || h.facts.parent == ball {
            break;
        }
        ball = h.facts.parent;
    }
    ball
}

/// The pieces of a world's ground whose water is told by a sheet rather than by
/// its sea, the widest of any that lie within one another, nearest the camera's
/// frame first.
///
/// The two are at the same height when the tide is in, and when it is out the sea
/// would stand over sand the sheet says is dry.
fn sheets_of(known: &Known, ball: PathKey) -> Vec<&GroundView> {
    let shown: std::collections::HashSet<PathKey> = known
        .iter()
        .filter_map(|(_, h)| match &h.described {
            Some(Described::Sheet(s)) if ball_of(known, h.facts.parent) == ball => Level::shown(known, h.facts.parent, s).map(|_| h.facts.parent),
            _ => None,
        })
        .collect();
    let within = |k: PathKey| {
        let mut up = k;
        while up != ball {
            match known.get(up) {
                Some(h) if h.facts.parent != up => up = h.facts.parent,
                _ => break,
            }
            if shown.contains(&up) {
                return true;
            }
        }
        false
    };
    let mut all: Vec<(f64, &GroundView)> = shown
        .iter()
        .filter(|k| !within(**k))
        .filter_map(|k| known.get(*k).and_then(|h| Some((h.place.at.norm(), h.ground()?))))
        .filter(|(_, g)| g.face != WHOLE_BALL)
        .collect();
    all.sort_by(|a, b| a.0.total_cmp(&b.0));
    all.into_iter().map(|(_, g)| g).collect()
}

/// The planes a piece of a sphere lies between, as normals pointing into it, in
/// the planet's own axes. An edge of a cell of a cube is a great circle.
fn sides_of(g: &GroundView) -> [Vec3; 4] {
    let (right, up, out) = phys::recipe::face_axes(g.face);
    let (a, b, half) = rule_of(g).face_span();
    [
        (right - out.scale(a - half)).unit(),
        (out.scale(a + half) - right).unit(),
        (up - out.scale(b - half)).unit(),
        (out.scale(b + half) - up).unit(),
    ]
}

/// How far a piece of ground sits over where its sphere would have it, m, by
/// the piece it is a cell of: a cell of a bowl is at the bottom of the bowl.
fn sits(above: (&Held, &GroundView), h: &Held, g: &GroundView) -> f64 {
    let (up, ug) = above;
    let at = ug.centre + rule_of(ug).frame().rotate(up.place.turn.conjugate().rotate(h.place.at - up.place.at));
    at.norm() - g.centre.norm()
}

/// The lowest of a cell and those round it, m over the sphere.
fn lowest_round(g: &GroundView, slot: usize) -> f64 {
    let n = g.cells as usize;
    if g.heights.is_empty() || slot >= n * n {
        return 0.0;
    }
    let (i, j) = (slot % n, slot / n);
    let round = (j.saturating_sub(1)..=(j + 1).min(n - 1)).flat_map(|b| (i.saturating_sub(1)..=(i + 1).min(n - 1)).map(move |a| b * n + a));
    round.filter_map(|k| g.heights.get(k)).cloned().fold(f32::INFINITY, f32::min) as f64
}

/// The cells of a piece of ground, drawn as the surface through their tops.
#[allow(clippy::too_many_arguments)]
fn ground(out: &mut Picture, known: &Known, key: PathKey, h: &Held, g: &GroundView, eye: &Eye, optics: &dyn Optics, choose: &Choices, shades: &Shades) {
    let rule = rule_of(g);
    let stuff = stuff_of(known, h, h.facts.temperature);
    let look = optics.surface(&stuff);
    let (albedo, heat) = (rgb(look.albedo), rgb(glow(h.facts.temperature)));
    // From the planet's own axes, by way of the piece's own place: near the
    // camera that is a sum of small numbers.
    let (frame, centre, place) = (rule.frame().conjugate(), g.centre, h.place);
    let put = |p: Vec3| eye.see(place.at + place.turn.rotate(frame.rotate(p - centre)));
    let turn = |v: Vec3| eye.dir(place.turn.rotate(frame.rotate(v)));
    let of_planet = |p: Vec3| centre + frame.conjugate().rotate(place.turn.conjugate().rotate(p - place.at));
    let from = of_planet(eye.at);
    let bed = bed_under(known, key);
    let over = (from.norm() - (g.sphere - bed)).max(1e-3);
    let here = from.unit();
    let bed_beside = bed_under(known, h.facts.parent);
    // The ground beside this piece, over the sphere this piece is drawn on.
    let beside = match known.get(h.facts.parent).and_then(|p| Some((p, p.ground()?))) {
        Some((p, pg)) if h.facts.parent != key && !pg.heights.is_empty() => lowest_round(pg, h.facts.slot as usize) - bed_beside - sits((p, pg), h, g),
        _ => -bed_beside,
    };
    let highest = g.heights.iter().cloned().fold(0.0f32, f32::max) as f64;
    let lowest = g.heights.iter().cloned().fold(0.0f32, f32::min) as f64;
    let edges = Edges::of(choose);
    // How far round the ball can be seen.
    let horizon = (g.sphere / (g.sphere + over)).acos() + (2.0 * highest / g.sphere).sqrt();

    let faces: Vec<(u32, Tiled)> = if rule.is_ball() { (0..6).filter_map(|c| Some((c, rule.child(c as usize)?))).collect() } else { vec![(u32::MAX, rule.clone())] };
    for (slot, piece) in faces {
        let (a0, b0, span) = piece.face_span();
        // A ball's faces are cells of it; a piece of a face is cells of its own.
        let cells = if slot == u32::MAX { g.cells as usize } else { 1 };
        let promoted = |c: u32| {
            known.child_in(key, c).and_then(|k| known.get(k)).is_some_and(|x| x.ground().is_some() && x.facts.radius > 2.0 * choose.pixel * (x.place.at - eye.at).norm())
        };
        if slot != u32::MAX && promoted(slot) {
            continue;
        }
        let (right, forth, _) = face_axes(piece.face);
        // Most pieces of the ground about somebody are to one side or behind.
        let all = 1.5 * span * g.sphere + highest - lowest + (bed + beside).abs();
        let middle = put(cube_to_sphere(piece.face, a0, b0).scale(g.sphere - bed));
        if !choose.whole && (edges.miss(middle, all) || shades.hide(middle, all)) {
            continue;
        }
        let hw = span / cells as f64;
        let lift = Lift::of(&g.heights, if slot == u32::MAX { cells } else { 0 });
        let step = 2.0 * hw * g.sphere;
        for j in 0..cells {
            for i in 0..cells {
                let c = (j * cells + i) as u32;
                let hole = slot == u32::MAX && promoted(c);
                let (a, b) = (a0 - span + (2 * i + 1) as f64 * hw, b0 - span + (2 * j + 1) as f64 * hw);
                let mid = cube_to_sphere(piece.face, a, b);
                let wide = 1.5 * hw;
                if cells > 1 && mid.dot(here).clamp(-1.0, 1.0).acos() > horizon + wide {
                    continue;
                }
                let middle = put(mid.scale(g.sphere - bed));
                let reach = wide * g.sphere + highest;
                if cells > 1 && middle.z < -reach {
                    continue;
                }
                // Cut fine enough that it is round to the eye.
                let d = (middle.norm() - reach).max(over);
                let flat = (8.0 * 0.5 * choose.pixel * d / g.sphere).sqrt();
                let k = ((2.0 * hw / flat).ceil().max(1.0) as usize).min(if cells > 1 { 24 } else { 96 });
                // Where finer ground stands in this cell's place, the sides of the
                // hole it stands in, down past the lowest of it.
                let floor = if hole {
                    let finer = known.child_in(key, c).and_then(|k| Some((k, known.get(k)?)));
                    finer.and_then(|(k, x)| Some((k, x, x.ground()?))).map_or(-bed, |(k, x, f)| {
                        let low = f.heights.iter().cloned().reduce(f32::min).unwrap_or(0.0) as f64;
                        low + sits((h, g), x, f) - bed_under(known, k)
                    })
                } else {
                    beside
                };
                if !choose.whole && edges.miss(middle, reach - lowest + (bed + floor).abs()) {
                    continue;
                }
                // How far this surface stands over the finer ground in the hole,
                // or the coarser ground beside it, at each corner.
                let mut over_it: Vec<f64> = Vec::new();
                let first = out.ground.len() as u32;
                let edge = |x: usize| x as f64 / k as f64;
                for q in 0..=k {
                    for p in 0..=k {
                        let (s, t) = (edge(p), edge(q));
                        let dir = cube_to_sphere(piece.face, a + (2.0 * s - 1.0) * hw, b + (2.0 * t - 1.0) * hw);
                        let (up, gx, gy) = lift.at(i, j, s, t);
                        let ex = (right - dir.scale(right.dot(dir))).unit();
                        let ey = (forth - dir.scale(forth.dot(dir))).unit();
                        let n = (dir - ex.scale(gx / step) - ey.scale(gy / step)).unit();
                        over_it.push(up - bed - floor);
                        out.ground.push(Corner {
                            at: f3(put(dir.scale(g.sphere + up - bed))),
                            normal: f3(turn(n)),
                            cell: [i as f32 + s as f32, j as f32 + t as f32],
                            albedo,
                            glow: heat,
                        });
                    }
                }
                let w = (k + 1) as u32;
                for q in 0..if hole { 0 } else { k as u32 } {
                    for p in 0..k as u32 {
                        let v = first + q * w + p;
                        out.ground_faces.extend([v, v + 1, v + w, v + 1, v + w + 1, v + w]);
                    }
                }
                // A hem at the edge of the piece, so that the coarser ground
                // beside it, cut flatter, shows no sky between.
                if hole || cells > 1 && (i == 0 || j == 0 || i + 1 == cells || j + 1 == cells) {
                    let little = 0.1 * step.min(over.max(step * 0.02));
                    let mut hem = |along: &dyn Fn(u32) -> u32| {
                        let base = out.ground.len() as u32;
                        for q in 0..=k as u32 {
                            // The corners again and not the same ones: a wall
                            // runs along the line between two cells, and is
                            // not all of it that line.
                            let mut v = out.ground[(first + along(q)) as usize];
                            v.cell = [i as f32 + 0.5, j as f32 + 0.5];
                            out.ground.push(v);
                            let n = turn(mid);
                            let drop = over_it[along(q) as usize].max(0.0) + little;
                            v.at = f3(v3(v.at[0] as f64, v.at[1] as f64, v.at[2] as f64) - n.scale(drop));
                            out.ground.push(v);
                        }
                        for q in 0..k as u32 {
                            let t = base + 2 * q;
                            out.ground_faces.extend([t, t + 2, t + 1, t + 2, t + 3, t + 1]);
                        }
                    };
                    let last = k as u32;
                    if hole || i == 0 {
                        hem(&|q| q * w);
                    }
                    if hole || i + 1 == cells {
                        hem(&|q| q * w + last);
                    }
                    if hole || j == 0 {
                        hem(&|q| q);
                    }
                    if hole || j + 1 == cells {
                        hem(&|q| last * w + q);
                    }
                }
            }
        }
    }
}

/// Cells' heights, read between them.
struct Lift {
    n: usize,
    /// At the corners between cells, `(n + 1)` a side.
    corners: Vec<f64>,
}

impl Lift {
    fn of(heights: &[f32], n: usize) -> Lift {
        if n == 0 || heights.len() != n * n {
            return Lift { n: 0, corners: Vec::new() };
        }
        let mut corners = vec![0.0; (n + 1) * (n + 1)];
        for j in 0..=n {
            for i in 0..=n {
                let (mut sum, mut count) = (0.0, 0.0);
                for (x, y) in [(i.wrapping_sub(1), j.wrapping_sub(1)), (i, j.wrapping_sub(1)), (i.wrapping_sub(1), j), (i, j)] {
                    if x < n && y < n {
                        sum += heights[y * n + x] as f64;
                        count += 1.0;
                    }
                }
                corners[j * (n + 1) + i] = sum / count;
            }
        }
        Lift { n, corners }
    }

    /// The height at a point of a cell, and how much it rises across a cell each
    /// way.
    fn at(&self, i: usize, j: usize, s: f64, t: f64) -> (f64, f64, f64) {
        if self.n == 0 {
            return (0.0, 0.0, 0.0);
        }
        let w = self.n + 1;
        let h = |x: usize, y: usize| self.corners[y.min(self.n) * w + x.min(self.n)];
        // The slope at a corner is what the cells either side of it do, so that
        // the light on the ground is smooth across them.
        let gx = |x: usize, y: usize| (h(x + 1, y) - h(x.saturating_sub(1), y)) / if x == 0 || x == self.n { 1.0 } else { 2.0 };
        let gy = |x: usize, y: usize| (h(x, y + 1) - h(x, y.saturating_sub(1))) / if y == 0 || y == self.n { 1.0 } else { 2.0 };
        let mix = |f: &dyn Fn(usize, usize) -> f64| {
            (1.0 - t) * ((1.0 - s) * f(i, j) + s * f(i + 1, j)) + t * ((1.0 - s) * f(i, j + 1) + s * f(i + 1, j + 1))
        };
        (mix(&h), mix(&gx), mix(&gy))
    }
}

/// The surface of a sheet, up its own field from each column's bed: the level
/// the water stands at, and never the ball that stands in for it.
pub struct Level<'a> {
    pub sheet: &'a SheetView,
    /// Height of the surface up `up`, m: at a wet column the water's, at a dry
    /// one beside it the same level carried on into the ground; NaN elsewhere.
    pub height: Vec<f64>,
    pub wet: Vec<bool>,
}

impl<'a> Level<'a> {
    /// What there is of a sheet to see: none where the ground under it is drawn
    /// at the bottom of a sea, whose water that is; and none of the columns over
    /// a cell that finer ground with a sheet of its own stands in place of.
    ///
    /// Every piece of a shore has a sheet, the coarse ones too, and a coarse one
    /// is flat where the world is round: 235 km across and 1.9 km deep at its
    /// corners, over a face of an Earth.
    pub fn shown(known: &Known, under: PathKey, s: &'a SheetView) -> Option<Level<'a>> {
        let mut level = Level::of(s);
        let Some(g) = known.get(under).and_then(|h| h.ground()) else { return Some(level) };
        if bed_under(known, under) > 0.0 {
            return None;
        }
        let has_water = |k: PathKey| known.iter().any(|(_, h)| h.facts.parent == k && matches!(h.described, Some(Described::Sheet(_))));
        let finer: std::collections::HashSet<usize> = (0..g.cells as usize * g.cells as usize)
            .filter(|c| known.child_in(under, *c as u32).and_then(|k| known.get(k)).is_some_and(|h| h.ground().is_some() && has_water(h.facts.key)))
            .collect();
        if !finer.is_empty() {
            let (rule, frame) = (rule_of(g), rule_of(g).frame());
            for k in 0..level.wet.len() {
                if !level.height[k].is_finite() {
                    continue;
                }
                let at = level.point(k % s.nx as usize, k / s.nx as usize);
                if rule.cell_of_direction(g.centre + frame.rotate(at)).is_some_and(|c| finer.contains(&c)) {
                    level.wet[k] = false;
                    level.height[k] = f64::NAN;
                }
            }
        }
        Some(level)
    }

    pub fn of(s: &'a SheetView) -> Level<'a> {
        let (nx, ny) = (s.nx as usize, s.ny as usize);
        let wet: Vec<bool> = (0..nx * ny).map(|k| s.bed[k].is_finite() && s.depth[k] as f64 > phys::shallow::DRY).collect();
        let mut height: Vec<f64> = (0..nx * ny).map(|k| if wet[k] { s.bed[k] as f64 + s.depth[k] as f64 } else { f64::NAN }).collect();
        for j in 0..ny {
            for i in 0..nx {
                let k = j * nx + i;
                if wet[k] {
                    continue;
                }
                let (mut sum, mut count) = (0.0, 0.0);
                for y in j.saturating_sub(1)..=(j + 1).min(ny - 1) {
                    for x in i.saturating_sub(1)..=(i + 1).min(nx - 1) {
                        let m = y * nx + x;
                        if wet[m] {
                            sum += s.bed[m] as f64 + s.depth[m] as f64;
                            count += 1.0;
                        }
                    }
                }
                if count > 0.0 {
                    height[k] = sum / count;
                }
            }
        }
        Level { sheet: s, height, wet }
    }

    /// Where a column's surface is, in the axes of the ground it is on.
    pub fn point(&self, i: usize, j: usize) -> Vec3 {
        let s = self.sheet;
        s.corner + s.u.scale(i as f64 * s.dx) + s.v.scale(j as f64 * s.dx) + s.up.scale(self.height[j * s.nx as usize + i])
    }
}

/// The water the camera is in: under a sheet, or in a sea.
fn under(known: &Known, eye: &Eye, optics: &dyn Optics) -> Option<Under> {
    let of = |h: &Held, density: f64, up: Vec3, over: f64, deep: f64, ground: Option<&Held>| {
        let m = optics.medium(&Stuff { density, ..stuff_of(known, h, h.facts.temperature) });
        Under {
            up: f3(eye.dir(up)),
            over,
            deep,
            bed: ground.map(|g| rgb(optics.surface(&stuff_of(known, g, g.facts.temperature)).albedo)).unwrap_or([0.0; 3]),
            absorbs: rgb(m.absorbs),
            scatters: rgb(m.scatters),
            index: m.index as f32,
            slope: 0.0,
            phase: 0.0,
            wave: [0.0; 3],
            left: [1.0; 3],
            slant: 1.0,
        }
    };
    for (_, h) in known.iter() {
        let Some(ground) = known.get(h.facts.parent) else { continue };
        match &h.described {
            Some(Described::Sheet(s)) => {
                let at = ground.place.turn.conjugate().rotate(eye.at - ground.place.at) - s.corner;
                let (i, j) = ((at.dot(s.u) / s.dx).round(), (at.dot(s.v) / s.dx).round());
                if !(i >= 0.0 && j >= 0.0 && i < s.nx as f64 && j < s.ny as f64) {
                    continue;
                }
                let k = j as usize * s.nx as usize + i as usize;
                let z = at.dot(s.up);
                let Some(level) = Level::shown(known, h.facts.parent, s) else { continue };
                if level.wet[k] && z < level.height[k] && z > s.bed[k] as f64 {
                    let water = stuff_of(known, h, 0.0).pools.iter().find(|p| p.1 == Phase::Liquid).map(|p| p.0.density).unwrap_or(1000.0);
                    return Some(of(h, water, ground.place.turn.rotate(s.up), level.height[k] - z, s.depth[k] as f64, Some(ground)));
                }
            }
            Some(Described::Sea(s)) => {
                let from = eye.at - ground.place.at;
                let (d, up) = (from.norm(), from.unit());
                let here = ground.place.turn.conjugate().rotate(up);
                let cell = s.cells.iter().max_by(|a, b| dot(a.up, here).total_cmp(&dot(b.up, here)));
                let radius = s.radius + cell.map(|c| c.eta as f64).unwrap_or(0.0);
                if d >= radius || d < radius - s.depth || sheets_of(known, h.facts.parent).iter().any(|g| sides_of(g).iter().all(|n| n.dot(here) > 0.0)) {
                    continue;
                }
                let mut out = of(h, s.density, up, radius - d, s.depth, Some(ground));
                if let Some((wave, slope, phase)) = cell.and_then(|c| waves_of(s, c, ground, here, radius, known.instant)) {
                    (out.wave, out.slope, out.phase) = (f3(eye.dir(wave)), slope as f32, phase as f32);
                }
                return Some(out);
            }
            _ => {}
        }
    }
    None
}

/// The waves on a sea under or over a place: the way they go by how many there are,
/// their slope, and their phase there. Where a wave is, is a fact about the sea and
/// not about the camera: its phase straight under the eye, from the planet's own
/// axes.
fn waves_of(s: &phys::view::SeaView, c: &phys::view::SeaCell, planet: &Held, here: Vec3, radius: f64, now: f64) -> Option<(Vec3, f64, f64)> {
    let heading = v3(c.heading[0] as f64, c.heading[1] as f64, c.heading[2] as f64);
    let t = phys::ocean::Train::of(c.waves as f64, heading, s.depth, s.g, s.tension, s.density)?;
    let phase = t.phase(here.scale(radius), planet.when.unwrap_or(now)).rem_euclid(std::f64::consts::TAU);
    Some((planet.place.turn.rotate(t.heading).scale(t.k), t.amplitude * t.k, phase))
}

fn sheet(out: &mut Picture, stuff: &Stuff, under: Place, level: &Level, eye: &Eye, optics: &dyn Optics) {
    let s = level.sheet;
    let (nx, ny) = (s.nx as usize, s.ny as usize);
    let water = stuff.pools.iter().find(|p| p.1 == Phase::Liquid).map(|p| p.0.density).unwrap_or(1000.0);
    let m = optics.medium(&Stuff { density: water, ..stuff.clone() });
    let (absorbs, scatters, index) = (rgb(m.absorbs), rgb(m.scatters), m.index as f32);
    let mut number = vec![u32::MAX; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let k = j * nx + i;
            if !level.height[k].is_finite() {
                continue;
            }
            let h = |x: usize, y: usize| {
                let v = level.height[y * nx + x];
                if v.is_finite() { v } else { level.height[k] }
            };
            let (l, r) = (i.saturating_sub(1), (i + 1).min(nx - 1));
            let (d, u) = (j.saturating_sub(1), (j + 1).min(ny - 1));
            let gx = (h(r, j) - h(l, j)) / ((r - l).max(1) as f64 * s.dx);
            let gy = (h(i, u) - h(i, d)) / ((u - d).max(1) as f64 * s.dx);
            let n = (s.up - s.u.scale(gx) - s.v.scale(gy)).unit();
            number[k] = out.water.len() as u32;
            let at = eye.see(under.at + under.turn.rotate(level.point(i, j)));
            out.nearest = out.nearest.min(at.norm());
            out.water.push(WetCorner { at: f3(at), normal: f3(eye.dir(under.turn.rotate(n))), absorbs, index, scatters, deep: s.depth[k] });
        }
    }
    for j in 0..ny.saturating_sub(1) {
        for i in 0..nx.saturating_sub(1) {
            let k = [j * nx + i, j * nx + i + 1, (j + 1) * nx + i, (j + 1) * nx + i + 1];
            if !k.iter().any(|&k| level.wet[k]) {
                continue;
            }
            // A dry column no wet one touches has no level: leave that corner out.
            for t in [[k[0], k[1], k[2]], [k[1], k[3], k[2]]] {
                if t.iter().all(|&k| number[k] != u32::MAX) {
                    out.water_faces.extend(t.map(|k| number[k]));
                }
            }
        }
    }
}

/// How high the ground of a world stands over its sphere in a direction from
/// its centre, and the finest piece of it that says so.
fn ground_at(known: &Known, ball: PathKey, dir: Vec3) -> (f64, PathKey) {
    let (mut key, mut height) = (ball, 0.0);
    loop {
        let Some(g) = known.get(key).and_then(|h| h.ground()) else { break };
        height = -bed_under(known, key);
        let Some(c) = rule_of(g).cell_of_direction(dir) else { break };
        if let Some(x) = g.heights.get(c) {
            height += *x as f64;
        }
        match known.child_in(key, c as u32) {
            Some(k) if known.get(k).is_some_and(|x| x.ground().is_some()) => key = k,
            _ => break,
        }
    }
    (height, key)
}

/// How far under where the world has it the ground straight below a place is drawn.
pub fn bed_below(known: &Known, at: Vec3) -> f64 {
    let world = known.iter().filter(|(_, h)| h.ground().is_some_and(|g| g.face == WHOLE_BALL)).find(|(_, h)| (at - h.place.at).norm() < 1.5 * h.facts.radius);
    world.map_or(0.0, |(k, h)| bed_under(known, ground_at(known, *k, h.place.turn.conjugate().rotate(at - h.place.at).unit()).1))
}

/// How far up a ray from outside meets a ball, if it does. `to` is the ball's
/// centre from the ray's start.
fn meets(to: Vec3, r: f64, ray: Vec3) -> Option<f64> {
    let d = to.norm();
    let b = to.dot(ray);
    let c = (d - r) * (d + r);
    // `b^2 - c`, by the distance the ray passes at, which does not cancel.
    let miss = (to - ray.scale(b)).norm();
    let disc = (r - miss) * (r + miss);
    if disc < 0.0 {
        return None;
    }
    let s = disc.sqrt();
    if c > 0.0 {
        (b > 0.0).then(|| c / (b + s))
    } else {
        Some(b + s)
    }
}

/// What a ray may meet.
#[derive(Clone, Copy, PartialEq)]
enum Sort {
    Solid,
    Water,
    Haze,
}

/// What a ray from the camera meets first. `ray` is in the camera's own axes.
pub fn pick(known: &Known, pose: &Place, ray: Vec3) -> Option<Hit> {
    pick_past(known, pose, ray, None)
}

/// The same, and what is solid behind it: a drop is not, if `optics` sees through it.
fn pick_past(known: &Known, pose: &Place, ray: Vec3, optics: Option<&dyn Optics>) -> Option<Hit> {
    let ray = pose.turn.rotate(ray.unit());
    let mut best: Option<Hit> = None;
    let mut solid = f64::INFINITY;
    let mut offer = |thing: Thing, t: f64, is: Sort| {
        if t > 0.0 && t.is_finite() {
            if is == Sort::Solid {
                solid = solid.min(t);
            }
            if best.is_none_or(|b| t < b.distance) {
                best = Some(Hit { thing, distance: t, at: pose.at + ray.scale(t), water: is == Sort::Water, solid: t });
            }
        }
    };
    for (&key, h) in known.iter() {
        let me = Thing { node: key, slot: None };
        let to = h.place.at - pose.at;
        let r = h.facts.radius;
        match &h.described {
            Some(Described::Ground(g)) if g.face == WHOLE_BALL => {
                // Down onto the sphere, and again onto the ground as high as it
                // is there.
                let into = h.place.turn.conjugate();
                let mut top = 0.0;
                let mut found = None;
                for _ in 0..6 {
                    // Lower than was thought, and gone over.
                    let Some(t) = meets(to, g.sphere + top, ray) else {
                        found = None;
                        break;
                    };
                    let (height, piece) = ground_at(known, key, into.rotate(ray.scale(t) - to));
                    found = Some((t, piece));
                    if (height - top).abs() < 1e-6 * t {
                        break;
                    }
                    top = height;
                }
                if let Some((t, piece)) = found {
                    offer(Thing { node: piece, slot: None }, t, Sort::Solid);
                }
            }
            Some(Described::Ground(_)) | Some(Described::Air(_)) => {}
            Some(Described::Disc(_)) => continue,
            Some(Described::Sea(s)) => {
                if let Some((t, p)) = known.get(h.facts.parent).and_then(|p| Some((meets(p.place.at - pose.at, s.radius, ray)?, p))) {
                    let at = p.place.turn.conjugate().rotate(pose.at + ray.scale(t) - p.place.at);
                    if !sheets_of(known, h.facts.parent).iter().any(|g| sides_of(g).iter().all(|n| n.dot(at) > 0.0)) {
                        offer(me, t, Sort::Water);
                    }
                }
                continue;
            }
            Some(Described::Sheet(s)) => {
                let Some(p) = known.get(h.facts.parent) else { continue };
                let into = p.place.turn.conjugate();
                let (o, d) = (into.rotate(pose.at - p.place.at), into.rotate(ray));
                let Some(level) = Level::shown(known, h.facts.parent, s) else { continue };
                let fall = d.dot(s.up);
                if fall.abs() < 1e-12 {
                    continue;
                }
                let mut z = level.height.iter().copied().filter(|z| z.is_finite()).fold(f64::NEG_INFINITY, f64::max);
                for _ in 0..6 {
                    let t = (z - o.dot(s.up)) / fall;
                    let at = o + d.scale(t) - s.corner;
                    let (i, j) = ((at.dot(s.u) / s.dx).round(), (at.dot(s.v) / s.dx).round());
                    if !(i >= 0.0 && j >= 0.0 && i < s.nx as f64 && j < s.ny as f64) {
                        break;
                    }
                    let k = j as usize * s.nx as usize + i as usize;
                    if !level.wet[k] {
                        break;
                    }
                    if (level.height[k] - z).abs() < 1e-4 * s.dx {
                        offer(me, t, Sort::Water);
                        break;
                    }
                    z = level.height[k];
                }
                continue;
            }
            None if h.specks.is_empty() => {
                if to.norm() > r {
                    if let Some(t) = meets(to, r, ray) {
                        let stuff = stuff_of(known, h, if is_warmth(h) { h.facts.temperature } else { 0.0 });
                        let through = optics.is_some_and(|o| if is_gas(&stuff) { !is_opaque(h, &stuff, r, o) } else { Look::clear(r, &stuff, o).is_some() });
                        offer(me, t, if through { Sort::Haze } else { Sort::Solid });
                    }
                }
                continue;
            }
            None => {}
        }
        // What is in it. Things too small to hit are hit a little to the side.
        let into = h.place.turn.conjugate();
        let (o, d) = (into.rotate(Vec3::ZERO - to), into.rotate(ray));
        let dt = h.carry(known.instant);
        let crowd = h.crowd();
        let passed = crowd.looks.borrow().clone();
        let out = |p: Vec3, v: Vec3| if h.sight.is_some() { into.rotate(h.out(p, v) - pose.at) } else { p - o };
        crowd.walk(|met| {
            let (at, k) = match met {
                Met::Group(c) => {
                    let p = (c.at + c.vel.scale(dt as f64)).scale(r);
                    let to = out(p, c.vel.scale(r));
                    let reach = h.reach(p, c.reach * r, c.stray * r, dt as f64);
                    // The grace of the furthest of them, and a box's three ways.
                    let along = to.dot(d);
                    return along > -reach && (to - d.scale(along)).norm() <= 2.0 * reach + 0.004 * (along.abs() + reach);
                }
                Met::One(i) => (i, crowd.order[i] as usize),
            };
            let s = &h.specks[k];
            // What is seen through can be gone through.
            let is = if passed.as_ref().is_some_and(|l| l.each.get(at).is_some_and(|l| *l != Look::Solid)) { Sort::Haze } else { Sort::Solid };
            let slot = h.slot_of(k);
            if known.child_in(key, slot).is_some() {
                return false;
            }
            let p = s.at(dt);
            let to = out(v3(p[0] as f64, p[1] as f64, p[2] as f64).scale(r), v3(s.vel[0] as f64, s.vel[1] as f64, s.vel[2] as f64).scale(r));
            let along = to.dot(d);
            let grace = 0.004 * along.abs();
            let size = s.radius as f64 * r;
            let it = Thing { node: key, slot: Some(slot) };
            if s.is_ball() {
                let miss = (to - d.scale(along)).norm();
                if along > 0.0 && miss < size + grace && to.norm() > size {
                    offer(it, meets(to, size, d).unwrap_or(along), is);
                }
                return false;
            }
            let half = s.half.map(|x| x as f64 * r);
            if (to - d.scale(along)).norm() > (half[0] + half[1] + half[2]) + grace {
                return false;
            }
            let q = Quat { w: s.turn[3] as f64, v: v3(s.turn[0] as f64, s.turn[1] as f64, s.turn[2] as f64) }.conjugate();
            let (from, way) = (q.rotate(Vec3::ZERO - to), q.rotate(d));
            let (mut near, mut far) = (f64::NEG_INFINITY, f64::INFINITY);
            for (f, w, h) in [(from.x, way.x, half[0]), (from.y, way.y, half[1]), (from.z, way.z, half[2])] {
                let h = h + grace;
                let (a, b) = ((-h - f) / w, (h - f) / w);
                near = near.max(a.min(b));
                far = far.min(a.max(b));
            }
            if near <= far && near > 0.0 {
                offer(it, near, is);
            }
            false
        });
    }
    best.map(|b| Hit { solid, ..b })
}

/// How hard a thing pulls at a distance, m/s^2, for the words on the screen.
pub fn pull(mass: f64, distance: f64) -> f64 {
    G * mass / (distance * distance)
}
