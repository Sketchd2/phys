//! What a client is allowed to see.
//!
//! # The seam
//!
//! Until now the viewer *was* the engine: it held a `World`, called `refine` to
//! make detail, read `tree.nodes[i].bodies` directly, and reached into
//! `stats` for its readouts. That works exactly as long as everything lives in
//! one process, and stops working the moment the authoritative loop is
//! somewhere else — which is the whole direction of the architecture.
//!
//! So this module defines the boundary. A client sends a [`ViewRequest`] and
//! receives a [`Scene`], and a `Scene` is the *only* thing it gets. It carries
//! no solver and no clock: a renderer holding one can draw a picture and cannot
//! advance physics, which is the property worth having. Note what that
//! guarantee is *not*. A [`Recipe`] does hand the client a node's matter, because
//! the client needs one to generate its own scenery — the invariant is
//! "cannot step time", not "cannot see state", and it survives intact, since
//! [`crate::sampler`] samples an instant and has no time argument to give it.
//!
//! # Everything is node-relative
//!
//! Positions come back in units of the node's own radius. This is not a
//! convenience: it is what lets one renderer draw a galaxy and a nucleus with
//! the same code, and it means the numbers crossing the boundary are of order
//! one whether the node is fifteen kiloparsecs across or four femtometres. The
//! scale itself travels once, as `node.radius`, in full precision.
//!
//! When a scene holds several nodes, each one's `offset` and `scale` are in
//! radii of `nodes[0]` — the *frame* node the request was rooted at — so a
//! renderer places them all in one space and then scales each node's specks by
//! its own `scale`.
//!
//! # Already interpolated
//!
//! A node the last frame could not bring all the way to the instant is behind
//! by its lateness, and `render` carries its bodies forward at their own
//! velocities before handing them over — the same closed-form step
//! `World::render_lag` describes. The client is told the instant it is looking
//! at and does not have to know that some of the world was solved earlier.
//!
//! # Three things that stop bandwidth tracking scene complexity
//!
//! A city is the hard case: ten thousand things on screen, almost none of them
//! doing anything. Sending every body every frame is quadratic nonsense, so
//! three mechanisms between them make traffic track *events* and *screen*
//! rather than *entities* and *world*.
//!
//! 1. **Recipes.** Detail the server does not itself hold is not sent as
//!    bodies; the ~300 bytes that would *generate* those bodies is sent
//!    instead, and the client runs the same deterministic sampler. See
//!    [`Recipe`].
//! 2. **Volume queries with distance LOD.** [`Volume`] asks for everything
//!    near an eye and gives each node detail in proportion to the angle it
//!    subtends. A building a pixel wide comes back as matter alone. Cost is
//!    bounded by the screen, not by the world.
//! 3. **Per-client deltas.** A [`Client`] remembers what it sent and sends only
//!    what changed, plus the keys that left the query. See [`Detail::Unchanged`]
//!    and [`Scene::dropped`].
//!
//! # It crosses a process boundary
//!
//! `Scene` encodes with the same wire format a world file uses, so the split is
//! real rather than notional: `phys-headless` writes scenes from one process and
//! reads them in another with no engine involved. That is also how the cost of
//! a client gets measured, which is the number Phase 3 needs.

use std::collections::HashMap;

use crate::ids::{NodeIdx, PathKey};
use crate::math::{Quat, Vec3};
use crate::solvers::SolverKind;
use crate::units::Tier;
use crate::wire::{Reader, Result, Writer};

/// A sphere to look inside, and how finely.
///
/// Coordinates are in radii of the request's frame node, the same units
/// everything else in a [`Scene`] uses.
#[derive(Debug, Clone, Copy)]
pub struct Volume {
    /// Where the client is looking from.
    pub eye: [f64; 3],
    /// How far out to gather nodes.
    pub reach: f64,
    /// Half-angle, radians, below which a node is described but not detailed.
    ///
    /// This is the whole LOD rule. A node's half-angle is `radius / distance`,
    /// so the threshold is a statement about pixels: at a 60° field of view
    /// across 1080 pixels, one pixel is about 1e-3 radians, and anything under
    /// that cannot be drawn as more than a dot however many bodies it has.
    pub detail_angle: f64,
    /// Most nodes to return. The query stops here, largest angle first, so the
    /// cap costs the things furthest away.
    pub max_nodes: usize,
}

impl Default for Volume {
    fn default() -> Volume {
        Volume { eye: [0.0; 3], reach: f64::INFINITY, detail_angle: 1e-3, max_nodes: 256 }
    }
}

/// What a client is asking to look at.
#[derive(Debug, Clone)]
pub struct ViewRequest {
    /// The node to draw, and the frame everything else is expressed in.
    pub node: NodeIdx,
    /// Largest number of bodies to send. The *client's* budget — a phone and a
    /// workstation ask the same world for different amounts. Zero means all.
    ///
    /// In a volume query this is the budget for the whole scene, shared out by
    /// angular size, so a client's cost per frame is a number it chooses rather
    /// than a number the world hands it.
    pub max_bodies: usize,
    /// How many ancestors of `node` to describe, for navigation context.
    pub trail: usize,
    /// Send bodies only if the node has been re-solved since this instant.
    ///
    /// This is what stops bandwidth scaling with how much world is on screen.
    /// A node that was coasted has bodies the client can carry forward itself —
    /// they each travel with their own velocity — so there is nothing new to
    /// send, and the answer is a few hundred bytes of facts instead of a body
    /// list. A client asks with the instant of its last update; a client that
    /// wants everything asks with negative infinity.
    ///
    /// It is the same idea as `WorldStore::save_since`, pointed the other way:
    /// traffic proportional to *events* rather than to *entities*. A [`Client`]
    /// tracks this per node instead, which is strictly better; this field is
    /// the floor under it for a client that keeps no state.
    pub since: f64,
    /// Look inside a sphere rather than at one node.
    pub volume: Option<Volume>,
    /// Whether the client can run [`Recipe::build`].
    ///
    /// A client that cannot — a thin renderer with no sampler linked — sets
    /// this false and gets bodies or nothing. Nothing is the honest answer for
    /// an unmaterialised node: the server does not have its bodies either, and
    /// making them to answer a *view* would be the view mutating the world.
    pub allow_recipes: bool,
    /// Place every node in metres and in `f64` ([`NodeView::place`]), and say
    /// what each describes rather than holds ([`Described`]) and what the
    /// substances it names are ([`Scene::substances`]).
    ///
    /// Asked for rather than always sent: a client drawing one node in its own
    /// units needs none of it, and a place is 56 bytes a node a frame.
    pub placed: bool,
    /// Gather outward from `node` through the whole tree — what it is inside
    /// and everything beside it, as well as what is in it.
    ///
    /// Without it a volume query descends from `node` alone, so a camera
    /// linked to a pebble could never see the ground it lies on.
    pub outward: bool,
}

impl Default for ViewRequest {
    fn default() -> ViewRequest {
        ViewRequest {
            node: NodeIdx::NONE,
            max_bodies: 0,
            trail: 16,
            since: f64::NEG_INFINITY,
            volume: None,
            allow_recipes: true,
            placed: false,
            outward: false,
        }
    }
}

impl ViewRequest {
    pub fn of(node: NodeIdx) -> ViewRequest {
        ViewRequest { node, ..Default::default() }
    }

    /// Look inside a sphere around `eye`, in frame-node radii.
    pub fn within(node: NodeIdx, eye: [f64; 3], reach: f64) -> ViewRequest {
        ViewRequest {
            node,
            volume: Some(Volume { eye, reach, ..Default::default() }),
            ..Default::default()
        }
    }
}

/// One drawable thing.
///
/// `f32` throughout, deliberately. Position and radius are in units of the
/// node's radius so they are of order one; the three channel scalars are for
/// colouring and their true ranges travel separately in [`NodeFacts`]. The one
/// bound worth stating: a single body's mass must stay under `f32::MAX`
/// (3.4×10^38 kg). The largest the engine produces is a galaxy's super-particle
/// at around 10^35 kg, three orders of magnitude clear.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Speck {
    /// In units of the node's radius.
    pub pos: [f32; 3],
    /// Node radii per second. Carried so the client can advance a coasting
    /// node itself, which is what makes [`ViewRequest::since`] worth having.
    pub vel: [f32; 3],
    pub radius: f32,
    pub mass: f32,
    pub temperature: f32,
    pub kind: u8,
    /// Half-extents along its own axes, in units of the node's radius. Zero for
    /// a ball of `radius`, which is `Body::half`'s own convention.
    pub half: [f32; 3],
    /// The turn from its own axes into the node's, as `(x, y, z, w)`.
    pub turn: [f32; 4],
    /// A round bar along its own `z` rather than a box: a structure's member,
    /// `half[0]` thick and `half[2]` either way from its middle, with round ends
    /// beyond that.
    pub rod: bool,
    /// Which of the node's substances it is one of, or `u32::MAX` where the
    /// node's own mixture is the answer.
    pub substance: u32,
}

/// A body that is not turned.
const UNTURNED: [f32; 4] = [0.0, 0.0, 0.0, 1.0];

impl Default for Speck {
    fn default() -> Speck {
        Speck {
            pos: [0.0; 3],
            vel: [0.0; 3],
            radius: 0.0,
            mass: 0.0,
            temperature: 0.0,
            kind: 0,
            half: [0.0; 3],
            turn: UNTURNED,
            rod: false,
            substance: u32::MAX,
        }
    }
}

impl Speck {
    /// Whether it is a ball, which is what everything sampled is.
    pub fn is_ball(&self) -> bool {
        self.half == [0.0; 3]
    }

    /// Whether it carries nothing a plain ball of its node's own matter does
    /// not, which is what the wire sends nothing extra for.
    fn is_plain(&self) -> bool {
        self.is_ball() && self.substance == u32::MAX
    }

    /// Node radii per second. The channel a renderer usually colours by.
    pub fn speed(&self) -> f32 {
        (self.vel[0] * self.vel[0] + self.vel[1] * self.vel[1] + self.vel[2] * self.vel[2]).sqrt()
    }

    /// Where this body will be `dt` seconds after the scene's instant.
    ///
    /// The same closed-form carry the engine performs internally, available to
    /// a client that is holding a scene older than the frame it is drawing.
    pub fn at(&self, dt: f32) -> [f32; 3] {
        [
            self.pos[0] + self.vel[0] * dt,
            self.pos[1] + self.vel[1] * dt,
            self.pos[2] + self.vel[2] * dt,
        ]
    }
}

/// Turn engine bodies into specks, in node-relative units, carried by `lag`.
///
/// `topo` is what the bodies are joined into, where they are a structure: a
/// member's body is the bead at its middle, and the bar it is — from its base to
/// its tip, as thick as its joint — is only in the topology.
fn specks_of(
    bodies: &[crate::state::Body],
    topo: Option<&crate::topology::Topology>,
    radius: f64,
    lag: f64,
    first: usize,
    stride: usize,
) -> Vec<Speck> {
    let inv = 1.0 / radius.max(1e-300);
    let stride = stride.max(1);
    let f = |v: Vec3| [(v.x * inv) as f32, (v.y * inv) as f32, (v.z * inv) as f32];
    let turn = |q: Quat| [q.v.x as f32, q.v.y as f32, q.v.z as f32, q.w as f32];
    let mut out = Vec::with_capacity(bodies.len().saturating_sub(first).div_ceil(stride));
    for (i, b) in bodies.iter().enumerate().skip(first).step_by(stride) {
        let p = b.pos + b.vel.scale(lag);
        let mut s = Speck {
            pos: f(p),
            vel: f(b.vel),
            radius: (b.radius * inv) as f32,
            mass: b.mass as f32,
            temperature: b.temperature as f32,
            kind: b.kind as u8,
            substance: b.substance.0,
            ..Default::default()
        };
        if b.is_boxed() {
            s.half = f(b.half);
            s.turn = turn(b.orientation);
        } else if let Some((base, tip, thick)) = topo.and_then(|t| member_of(t, i)) {
            let along = tip - base;
            let thick = thick * inv;
            s.half = [thick as f32, thick as f32, (0.5 * along.norm() * inv) as f32];
            s.turn = turn(onto(along.unit()));
            s.pos = f((base + tip).scale(0.5) + b.vel.scale(lag));
            s.rod = true;
        }
        out.push(s);
    }
    out
}

/// The bar a structure's part is, if it is one: its ends and how thick it is.
fn member_of(t: &crate::topology::Topology, i: usize) -> Option<(Vec3, Vec3, f64)> {
    let (base, tip) = (*t.base.get(i)?, *t.tip.get(i)?);
    let radius = t.joints.get(i)?.radius;
    ((tip - base).norm2() > 0.0 && radius > 0.0).then_some((base, tip, radius))
}

/// A turn that takes `z` onto a direction.
fn onto(d: Vec3) -> Quat {
    let z = Vec3 { x: 0.0, y: 0.0, z: 1.0 };
    let axis = z.cross(d);
    let s = axis.norm();
    if s < 1e-12 {
        return if d.z >= 0.0 {
            Quat::IDENTITY
        } else {
            Quat::from_axis_angle(Vec3 { x: 1.0, y: 0.0, z: 0.0 }, std::f64::consts::PI)
        };
    }
    Quat::from_axis_angle(axis, s.atan2(d.z))
}

/// Take every `stride`-th of `want` from `have`.
fn stride_for(have: usize, want: usize) -> usize {
    if want == 0 || have == 0 {
        1
    } else {
        have.div_ceil(want.max(1)).max(1)
    }
}

// ---------------------------------------------------------------------------
// recipes — detail as instructions rather than as bodies
// ---------------------------------------------------------------------------

/// How to build a node's detail, instead of the detail itself.
///
/// # Why this is a large win and not a cheat
///
/// A node the server has not materialised has no bodies *on the server either*.
/// Today such a node renders as an empty scene: the client is told a building
/// exists and given nothing to draw, because the only way to get bodies would
/// be for `render` to call `refine` — a view mutating the world, which the
/// `&self` on [`crate::engine::World::render`] exists to forbid.
///
/// A recipe is the way out. [`crate::sampler`] is deterministic in
/// `(matter, spec, world_seed, path_key, epoch)` and nothing else, so those
/// ~300 bytes *are* the bodies, losslessly, whatever the count. Ten thousand
/// procedural buildings cost three megabytes of recipes once instead of a
/// hundred and twenty megabytes of bodies every time one comes into view, and
/// the server pays nothing at all: it never built them.
///
/// # What it is never used for
///
/// Only for detail the server does not hold. A node that is materialised has
/// bodies that have since been *stepped*, and stepped bodies are not what the
/// sampler would draw from the current matter — so those are sent
/// explicitly. A node that is pinned or has stored detail was altered by an
/// interaction and by definition cannot be regenerated; those are explicit too.
///
/// That rule is also the answer to the obvious worry about float determinism
/// across machines. A recipe is used exactly where there is no server-side
/// truth for the client's version to disagree with, so two clients drawing the
/// same untouched scenery a few ulps apart is a difference nobody can observe.
/// The moment anything *happens* there, the node materialises and explicit
/// bodies take over.
///
/// # What is checked
///
/// [`Recipe::build`] verifies that the mass it generated sums to the matter
/// mass it was given. That catches the failure that matters — a blob from a
/// different build of the engine, decoded into plausible-looking nonsense —
/// and costs no extra bytes on the wire. `checksum` catches the cruder case of
/// a mangled blob before it is decoded at all.
#[derive(Debug, Clone, PartialEq)]
pub struct Recipe {
    pub key: PathKey,
    pub epoch: u32,
    pub seed: u64,
    /// Bodies this will produce, before `stride`.
    pub count: u32,
    /// Take every `stride`-th, to honour the client's body budget.
    pub stride: u32,
    /// Seconds to carry the generated bodies forward by, so a recipe lands at
    /// the scene's instant like everything else.
    pub lag: f64,
    /// FNV-1a over `blob`.
    pub checksum: u64,
    /// Matter, spec and morphology, in the crate's own encoding. Opaque
    /// here on purpose: the client opens it through [`Recipe::build`] and the
    /// wire never has to know what is in it.
    blob: Vec<u8>,
}

/// Largest recipe blob accepted from the wire. A node's matter and a spec are
/// about 290 bytes; a morphology adds its event log. Well clear of both, and
/// far under anything that could be used to make a client allocate.
const MAX_RECIPE_BYTES: usize = 1 << 16;

fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in bytes {
        h ^= *b as u64;
        h = h.wrapping_mul(0x1000_0000_01b3);
    }
    h
}

impl Recipe {
    /// Bytes this recipe occupies, excluding its fixed header.
    pub fn bytes(&self) -> usize {
        self.blob.len()
    }

    /// Run the sampler and produce the specks the server would have sent.
    ///
    /// Node-relative, carried to the scene's instant, strided to the client's
    /// budget — indistinguishable from [`Detail::Explicit`] once built.
    pub fn build(&self) -> Result<Vec<Speck>> {
        if fnv1a(&self.blob) != self.checksum {
            return Err(crate::wire::WireError::BadRecipe { what: "checksum" });
        }
        let mut r = Reader::new(&self.blob);
        let matter = crate::persist::get_matter(&mut r)?;
        let spec = crate::persist::get_spec(&mut r)?;
        let gravity = r.vec3()?;
        let rest_density = r.f64()?;
        let morph = if r.bool()? { Some(crate::persist::get_morphology(&mut r)?) } else { None };
        r.finish()?;
        // Drawn in the node's own axes and at the turning its matter implies:
        // what is shown is where the parts are, which the turning does not
        // move, and the recipe carries no parent to take it from.
        let setting = crate::sampler::Setting { gravity, rest_density, turning: None };

        let (bodies, topo) = match &morph {
            Some(m) => {
                // The field the server proportioned it in, not one worked out
                // here: a client holds part of a tree and would derive a
                // different number, and the member radii depend on it.
                let (bodies, topo, _) = crate::sampler::sample_structured_in(
                    &matter, m, spec.count, self.seed, self.key.0, self.epoch, setting,
                );
                (bodies, Some(topo))
            }
            None => {
                (crate::sampler::sample_in(&matter, spec, self.seed, self.key.0, self.epoch, setting).0, None)
            }
        };

        // The check that is worth making. If this build of the engine samples
        // differently from the one that wrote the recipe, the conserved
        // quantity it was built against is the first thing to disagree.
        let got: f64 = bodies.iter().map(|b| b.mass).sum();
        if matter.mass > 0.0 && ((got - matter.mass) / matter.mass).abs() > 1e-9 {
            return Err(crate::wire::WireError::BadRecipe { what: "mass" });
        }

        Ok(specks_of(&bodies, topo.as_ref(), matter.radius, self.lag, 0, self.stride as usize))
    }
}

/// What a node's detail arrived as.
#[derive(Debug, Clone, PartialEq)]
pub enum Detail {
    /// Nothing new. Either the node has not been re-solved since the client
    /// last heard about it, or it is too small on screen to be worth detailing.
    /// A client holding bodies for it should carry them forward; a client
    /// holding none should draw it as matter alone.
    Unchanged,
    /// Bodies, quantised.
    Explicit(Vec<Speck>),
    /// Instructions to make them. See [`Recipe`].
    Recipe(Recipe),
}

impl Detail {
    pub fn is_unchanged(&self) -> bool {
        matches!(self, Detail::Unchanged)
    }
    /// Specks, if they are already here. A recipe returns nothing until built.
    pub fn specks(&self) -> &[Speck] {
        match self {
            Detail::Explicit(b) => b,
            _ => &[],
        }
    }
}

// ---------------------------------------------------------------------------
// facts
// ---------------------------------------------------------------------------

/// A node, in full precision.
///
/// Full precision because these span the ladder: a galaxy weighs 10^39 kg and a
/// nucleon 10^-27, and an `f32` reports the first as infinity.
#[derive(Debug, Clone, Copy)]
pub struct NodeFacts {
    pub key: PathKey,
    /// Bumped whenever a recorded interaction changed what is inside this
    /// node. Detail generated at an older epoch is *gone*, not merely stale,
    /// which is why a client tracks it separately from the instant.
    pub epoch: u32,
    pub tier: u8,
    pub solver: u8,
    pub depth: u32,
    pub mass: f64,
    pub radius: f64,
    pub temperature: f64,
    pub internal_energy: f64,
    /// How bound the node is, *in total* — gravitational and cohesive together.
    ///
    /// `Matter` splits the two, because expansion releases the first and not
    /// the second, and `sampler::sample`'s relaxation loop has to know which
    /// is which. An observer does not: "how hard is this to take apart" is one
    /// question, and a client that wanted the split would be asking about the
    /// sampler rather than about the node.
    pub binding_energy: f64,
    pub luminosity: f64,
    pub charge: f64,
    /// How often this node is re-solved, seconds.
    pub cadence: f64,
    /// The sub-step its physics needs when it is solved, seconds.
    pub timestep: f64,
    /// How long before its detail stops meaning anything. Infinite for
    /// structured matter, which never forgets.
    pub mixing_time: f64,
    /// How far behind the instant its last solve left it, seconds.
    pub lag: f64,
    /// Bodies the node actually holds, which may exceed the number sent.
    pub body_count: u32,
    /// How many of those belong to a structure rather than to loose matter.
    pub structural_parts: u32,
    pub materialised: bool,
    pub pinned: bool,
    /// From here down, only where the request asked for places
    /// ([`ViewRequest::placed`]); at their defaults otherwise.
    ///
    /// The node this one is in and the slot of the body it stands for there:
    /// what lets a client draw the node instead of its stand-in, and not both.
    /// Its own key for the root, which is in nothing.
    pub parent: PathKey,
    pub slot: u32,
    /// The field the node sits in, m/s^2, in its own axes. Which way is down,
    /// where anything is.
    pub field: [f32; 3],
    /// What it is made of, by element: mass fractions, `units::CoarseElement`'s
    /// order. The answer for matter nobody has speciated.
    pub elements: [f32; crate::units::COARSE_ELEMENTS],
    /// What it is made of, by substance and phase. See [`Scene::substances`].
    pub mixture: crate::chem::Mixture,
}

impl NodeFacts {
    /// Whether it says where it is held or what it is made of.
    fn is_made_of(&self) -> bool {
        let none = NodeFacts::default();
        self.parent != none.parent
            || self.slot != none.slot
            || self.field != none.field
            || self.elements != none.elements
            || self.mixture != none.mixture
    }

    /// Without where it is held and what it is made of.
    fn without_made_of(self) -> NodeFacts {
        let none = NodeFacts::default();
        NodeFacts { parent: none.parent, slot: none.slot, field: none.field, elements: none.elements, mixture: none.mixture, ..self }
    }
}

/// Where a node is and which way it faces, exactly enough to stand beside.
///
/// Metres, `f64`, in the frame node's own axes. [`NodeView::offset`] is the same
/// thing in `f32` and in radii of the frame node, which for a planet is steps of
/// 0.4 m — right for a map and useless a metre over the ground.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Place {
    /// Centre, metres from the frame node's.
    pub at: Vec3,
    /// The turn from the node's own axes into the frame node's.
    pub turn: Quat,
}

/// How a node goes, through space rather than through what holds it: against the
/// root, which stands still, in the frame node's axes as they are at the instant.
///
/// What a viewer needs to say where a thing was when the light it is seen by left
/// it. Not to be had from two scenes: a place in a galaxy is good to 16 km, which
/// over a frame is as fast as light.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Going {
    /// m/s, of its centre.
    pub vel: Vec3,
    /// rad/s.
    pub turning: Vec3,
}

impl Going {
    /// How a point `from` its centre goes, if it is fixed to it.
    pub fn at(&self, from: Vec3) -> Vec3 {
        self.vel + self.turning.cross(from)
    }
}

/// What a node *describes* rather than holds as bodies.
///
/// "Everything is a node or a body", and some nodes carry the description their
/// matter needs: a sea's grid, an atmosphere's profile, a sheet's columns, and —
/// the same thing said of rock — the rule a piece of a planet's ground is
/// generated by. Each of these *has* a stand-in ball and is nothing like it.
///
/// Encoded by position: append, never reorder.
#[derive(Debug, Clone, PartialEq)]
pub enum Described {
    Ground(GroundView),
    Sheet(SheetView),
    Sea(SeaView),
    Air(AirView),
    Disc(DiscView),
}

/// A piece of a planet's surface: its address on the sphere and how far each of
/// its cells stands off it.
#[derive(Debug, Clone, PartialEq)]
pub struct GroundView {
    /// Radius of the sphere, m.
    pub sphere: f64,
    /// `recipe::Tiled`'s address: a face of the cube, or `recipe::WHOLE_BALL`,
    /// and the square of it at a level of division.
    pub face: u8,
    pub level: u8,
    pub u: u64,
    pub v: u64,
    /// Cells a side.
    pub cells: u16,
    /// Mean width and depth of the piece, m.
    pub side: f64,
    pub depth: f64,
    /// Where the piece's centre of mass is from the planet's centre, m, in the
    /// planet's axes — which is where its node's origin is.
    pub centre: Vec3,
    /// How far each cell's top is above the sphere, m, `j * cells + i`; empty
    /// where every one is on it.
    pub heights: Vec<f32>,
}

/// A sheet of water over a patch of ground, `shallow::Sheet` as it is drawn: in
/// the axes of the patch it is on, from the patch's centre.
#[derive(Debug, Clone, PartialEq)]
pub struct SheetView {
    pub nx: u32,
    pub ny: u32,
    pub dx: f64,
    pub u: Vec3,
    pub v: Vec3,
    pub up: Vec3,
    pub corner: Vec3,
    /// Bed height up `up`, m; NaN where the floor has none.
    pub bed: Vec<f32>,
    /// Depth, m.
    pub depth: Vec<f32>,
    /// Velocity along `u` and `v`, m/s.
    pub velocity: Vec<[f32; 2]>,
}

/// A planet's sea, `ocean::Ocean` as it is drawn.
#[derive(Debug, Clone, PartialEq)]
pub struct SeaView {
    /// Cells a side of each face of the cube.
    pub n: u32,
    /// Radius of the level sea and its depth, m.
    pub radius: f64,
    pub depth: f64,
    pub g: f64,
    pub density: f64,
    pub tension: f64,
    pub cells: Vec<SeaCell>,
}

/// One cell of a sea.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeaCell {
    /// Direction from the planet's centre, in the planet's axes.
    pub up: [f32; 3],
    /// Surface over the level, m.
    pub eta: f32,
    /// Significant height of the wind's sea on it, m, and which way it goes.
    pub waves: f32,
    pub heading: [f32; 3],
}

/// An atmosphere: `density` at `base` m from the centre, falling by `e` every
/// `height` m.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AirView {
    pub base: f64,
    pub density: f64,
    pub height: f64,
}

/// A piece of the disc of gas and grains round a young star: a ring of it, or a
/// sector of a ring. Every vector is in the node's own axes.
#[derive(Debug, Clone, PartialEq)]
pub struct DiscView {
    /// Where the middle the disc goes round is, from the node's centre, m.
    pub middle: Vec3,
    /// Up out of the disc, and the way angles in it are counted from.
    pub up: Vec3,
    pub start: Vec3,
    /// How far the piece reaches from the middle, m, and round it, rad: from
    /// `from`, over `span`, which is the whole of a turn for a ring not cut.
    pub inner: f64,
    pub outer: f64,
    pub from: f64,
    pub span: f64,
    /// Gas, kg/m^2 seen from above, and the height it falls to `exp(-1/2)` at, m:
    /// `exp(-z^2 / 2 h^2)`.
    pub gas: f64,
    pub thickness: f64,
    pub grains: Vec<GrainsView>,
}

/// The grains of one size in a piece of a disc.
#[derive(Debug, Clone, PartialEq)]
pub struct GrainsView {
    /// Radius, m.
    pub size: f64,
    /// kg/m^2 seen from above, and the height they lie to, as the gas's, m.
    pub mass: f64,
    pub settled: f64,
    /// Of what: substances by number, and their shares. Empty where nobody has
    /// said, and they are then of what the node is of.
    pub of: Vec<(u32, f32)>,
}

/// What a client needs to know about a substance: what it is made of and what
/// was derived of it.
#[derive(Debug, Clone, PartialEq)]
pub struct SubstanceView {
    pub id: u32,
    /// Atomic number and count, per formula unit.
    pub formula: Vec<(u8, u32)>,
    pub density: f64,
    pub electronegativity: f64,
    pub ionicity: f64,
    pub polarity: f64,
    pub crystalline: bool,
    pub molar_mass: f64,
    /// A name somebody attached, or nothing.
    pub label: String,
}

impl SubstanceView {
    /// Its formula, written the way one is.
    pub fn hill(&self) -> String {
        crate::chem::Formula(self.formula.iter().map(|&(z, n)| (crate::chem::Element(z), n)).collect()).hill()
    }
}

/// The world the node is in.
#[derive(Debug, Clone, Copy, Default)]
pub struct WorldFacts {
    pub time: f64,
    /// Simulated seconds the last frame covered.
    pub frame_span: f64,
    /// Fraction of the asked-for pace actually being sustained.
    pub time_throttle: f64,
    /// Worst lateness anywhere, in units of that node's own characteristic
    /// time. Under one means every node was re-solved before it had changed.
    pub worst_lateness: f64,
    pub live_nodes: u32,
    /// Nodes carried to the instant in closed form rather than solved.
    pub coasted: u32,
    pub materialised_bodies: u64,
    pub detail_bytes: u64,
    pub thermalised: u64,
    /// Nodes whose own physics needs a finer step than the frame can afford,
    /// and which cannot be crossed by ensemble because something is watching
    /// them. Distinct from lateness, which recovers: this does not. Non-zero
    /// means the world is running at a pace something in it cannot be
    /// integrated at, and it will still be non-zero next frame.
    pub unreachable: u64,
    pub detail_debt: f64,
    pub frames: u64,
}

impl Default for NodeFacts {
    fn default() -> NodeFacts {
        NodeFacts {
            key: PathKey::ROOT,
            epoch: 0,
            tier: 0,
            solver: 0,
            depth: 0,
            mass: 0.0,
            radius: 0.0,
            temperature: 0.0,
            internal_energy: 0.0,
            binding_energy: 0.0,
            luminosity: 0.0,
            charge: 0.0,
            cadence: f64::INFINITY,
            timestep: 0.0,
            mixing_time: f64::INFINITY,
            lag: 0.0,
            body_count: 0,
            structural_parts: 0,
            materialised: false,
            pinned: false,
            parent: PathKey::ROOT,
            slot: 0,
            field: [0.0; 3],
            elements: [0.0; crate::units::COARSE_ELEMENTS],
            mixture: crate::chem::Mixture::new(),
        }
    }
}

/// One rung of the ladder above the node being watched.
#[derive(Debug, Clone, Copy, Default)]
pub struct TrailStep {
    pub tier: u8,
    pub radius: f64,
}

/// One node in a scene, placed in the frame node's coordinates.
#[derive(Debug, Clone)]
pub struct NodeView {
    pub facts: NodeFacts,
    /// False when the server knew the client already had these facts and sent
    /// only the key. Everything but `facts.key` is then default-valued, and a
    /// client that keeps state should merge in the copy it holds.
    ///
    /// This matters more than it sounds. A node's facts are 141 bytes and its
    /// placement is 21; for a neighbourhood of two hundred things that nobody
    /// is touching, re-sending the facts every frame *is* the steady-state
    /// bill, and [`Detail::Unchanged`] alone does nothing about it.
    ///
    /// One field is excluded from the comparison: `facts.lag` is a per-frame
    /// derivative rather than a property, so a held copy's `lag` is as of the
    /// last frame that carried facts.
    pub facts_included: bool,
    /// Centre, in radii of the frame node. Zero for the frame node itself.
    pub offset: [f32; 3],
    /// This node's radius, in radii of the frame node. One for the frame node.
    /// Multiply a speck's `pos` and `radius` by this to place it in the frame.
    pub scale: f32,
    /// Half-angle subtended at the eye, radians. Zero when the request named
    /// no volume, because then there is no eye to subtend at.
    pub angular_size: f32,
    pub detail: Detail,
    /// The slot of the detail's first body in the node, and how many slots
    /// apart they are, so that a body can be told from the node promoted out
    /// of it.
    pub first: u32,
    pub stride: u32,
    /// Only where the request asked ([`ViewRequest::placed`]).
    pub place: Option<Place>,
    /// With a place, and `None` for what is fixed to a parent that is in the
    /// scene too: it goes as that does (`Going::at`), as all of a planet's ground
    /// does.
    pub going: Option<Going>,
    /// Only where the request asked, the node describes something, and what it
    /// describes is news. `None` otherwise: a client keeps what it was told.
    pub described: Option<Described>,
}

impl Default for NodeView {
    fn default() -> NodeView {
        NodeView {
            facts: NodeFacts::default(),
            facts_included: true,
            offset: [0.0; 3],
            scale: 1.0,
            angular_size: 0.0,
            detail: Detail::Unchanged,
            first: 0,
            stride: 1,
            place: None,
            going: None,
            described: None,
        }
    }
}

/// Everything a client gets.
#[derive(Debug, Clone, Default)]
pub struct Scene {
    /// The instant every position in here has been carried to.
    pub instant: f64,
    pub world: WorldFacts,
    /// Nearest ancestor of the frame node first.
    pub trail: Vec<TrailStep>,
    /// The frame node first, then whatever else the volume query gathered,
    /// largest on screen first.
    pub nodes: Vec<NodeView>,
    /// Nodes the client was holding that are no longer in the query — it has
    /// walked away from them, or they were culled. The client should forget
    /// them. Empty unless the request came through a [`Client`].
    pub dropped: Vec<PathKey>,
    /// The substances the nodes' mixtures and bodies name, each once for a
    /// client that keeps state. Empty unless the request asked for places.
    pub substances: Vec<SubstanceView>,
}

impl Scene {
    /// The node the request was rooted at, and the frame everything is in.
    pub fn frame(&self) -> Option<&NodeView> {
        self.nodes.first()
    }

    /// Facts about the frame node. A default-valued `NodeFacts` when the
    /// request named nothing that exists, which is what an empty scene is.
    pub fn node(&self) -> NodeFacts {
        self.nodes.first().map(|n| n.facts).unwrap_or_default()
    }

    /// The frame node's specks. Empty until [`Scene::materialise`] has run, if
    /// they arrived as a recipe.
    pub fn bodies(&self) -> &[Speck] {
        self.nodes.first().map(|n| n.detail.specks()).unwrap_or(&[])
    }

    /// False when the frame node had nothing new to say and the client should
    /// carry forward what it already holds.
    pub fn bodies_included(&self) -> bool {
        self.nodes.first().is_some_and(|n| !n.detail.is_unchanged())
    }

    pub fn tier(&self) -> Tier {
        Tier::ALL[(self.node().tier as usize).min(Tier::ALL.len() - 1)]
    }

    /// Turn every recipe in the scene into the specks it describes.
    ///
    /// The client's half of the first bandwidth mechanism, and the only place
    /// that runs the sampler outside the engine. Returns how many specks were
    /// built. On failure the scene is left exactly as it was — a partially
    /// expanded scene would be worse than an unexpanded one — and the caller
    /// should re-ask with `allow_recipes: false`.
    pub fn materialise(&mut self) -> Result<usize> {
        let mut built = Vec::with_capacity(self.nodes.len());
        for (i, n) in self.nodes.iter().enumerate() {
            if let Detail::Recipe(r) = &n.detail {
                built.push((i, r.build()?));
            }
        }
        let total = built.iter().map(|(_, b)| b.len()).sum();
        for (i, b) in built {
            self.nodes[i].detail = Detail::Explicit(b);
        }
        Ok(total)
    }

    /// Fill in facts the server left out, and remember the ones it sent.
    ///
    /// The client's half of the facts elision, and the mirror of
    /// [`Scene::materialise`]. A client that keeps state between frames must
    /// call this before reading `facts` on anything, because a node the server
    /// judged unchanged arrives as a bare key. Returns how many were filled in.
    ///
    /// `known` is the client's own table and is updated in place; a client that
    /// drops a node should drop it from here too — [`Scene::dropped`] says
    /// which, and `forget_dropped` does it.
    pub fn merge_facts(&mut self, known: &mut HashMap<PathKey, NodeFacts>) -> usize {
        let mut filled = 0;
        for n in self.nodes.iter_mut() {
            if n.facts_included {
                known.insert(n.facts.key, n.facts);
            } else if let Some(f) = known.get(&n.facts.key) {
                // `lag` was never in the comparison, so the held copy's is as
                // of the last frame that carried facts. Say so by zeroing it
                // rather than reporting a stale number as current.
                n.facts = NodeFacts { lag: 0.0, ..*f };
                filled += 1;
            }
        }
        filled
    }

    /// Drop from a client-side table everything this scene says to forget.
    pub fn forget_dropped<T>(&self, known: &mut HashMap<PathKey, T>) {
        for k in &self.dropped {
            known.remove(k);
        }
    }

    /// Specks in the scene, whichever node they belong to.
    pub fn speck_count(&self) -> usize {
        self.nodes.iter().map(|n| n.detail.specks().len()).sum()
    }

    /// Range of a channel across the frame node's bodies, for labelling a ramp.
    /// Returns `(lo, hi)`; equal when there is nothing to range over.
    pub fn channel_range(&self, pick: fn(&Speck) -> f32) -> (f32, f32) {
        let mut lo = f32::INFINITY;
        let mut hi = f32::NEG_INFINITY;
        for b in self.bodies() {
            let v = pick(b);
            if v.is_finite() {
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
        if lo > hi {
            (0.0, 0.0)
        } else {
            (lo, hi)
        }
    }
}

// ---------------------------------------------------------------------------
// the wire
// ---------------------------------------------------------------------------

/// A body on the wire: two bytes per position and velocity component, two for
/// the radius, one each for mass, temperature and kind.
const SPECK_BYTES: usize = 2 * 3 + 2 * 3 + 2 + 1 + 1 + 1;
/// What a body that is not a plain ball adds: which one, whether it is a rod,
/// its substance, its half-extents and its turn.
const SHAPE_BYTES: usize = 4 + 1 + 4 + 4 * 3 + 2 * 4;
const TRAIL_BYTES: usize = 1 + 8;
/// A node view with `Detail::Unchanged` and nothing else: facts, placement,
/// and a one-byte tag. Everything else only makes it larger.
const NODEVIEW_MIN_BYTES: usize = 1 + 16 + 12 + 4 + 4 + 1;
const KEY_BYTES: usize = 16;
/// A substance with an empty formula and no name.
const SUBSTANCE_MIN_BYTES: usize = 4 + 4 + 8 * 5 + 1 + 4;

/// Smallest half-width the position range is allowed to collapse to, in node
/// radii. Guards against a divide-by-zero on a node whose bodies are all at the
/// origin.
const MIN_SPAN: f32 = 1e-6;

/// # Why quantising is safe here, and how far it goes
///
/// Positions are stored as `i16` across a span the scene *measures* rather than
/// assumes. A fixed range looked safe and was not: bodies do not sit inside
/// their node's nominal radius, because `sample` samples profiles with tails —
/// a Plummer sphere puts outliers many radii out — and every one of them
/// clamped to the edge, collapsing the outer half of a galaxy onto a cube.
///
/// With the span measured, the step is `2 * span / 65536`. The question is
/// whether that is small against *the node's own resolution*: the engine never
/// claims to know where anything is more precisely than one resolution element,
/// which for `n` bodies is `radius / n^(1/3)`. The step is under one percent of
/// an element while
///
/// ```text
///     2 * span * n^(1/3) / 65536 <= 0.01
/// ```
///
/// which for a span of ten radii holds to `n` of about 35,000 — comfortably
/// past anything `sample` builds. So the wire is two orders of magnitude finer
/// than the physics it describes, and quantisation is provably not the limiting
/// error. `quantisation_is_finer_than_the_physics` measures it rather than
/// trusting this arithmetic.
///
/// Past that count the honest response is to send fewer bodies rather than more
/// precision: a client that cannot resolve 35,000 specks is not helped by
/// knowing exactly where they are.
#[inline]
fn q_pos(v: f32, span: f32) -> i16 {
    let c = (v / span).clamp(-1.0, 1.0);
    (c * i16::MAX as f32) as i16
}
#[inline]
fn dq_pos(v: i16, span: f32) -> f32 {
    v as f32 / i16::MAX as f32 * span
}

/// Quantise into a range as an unsigned integer of `bits` bits.
#[inline]
fn q_range(v: f32, lo: f32, hi: f32, max: f32) -> u16 {
    if !(hi > lo) || !v.is_finite() {
        return 0;
    }
    let t = ((v - lo) / (hi - lo)).clamp(0.0, 1.0);
    (t * max) as u16
}
#[inline]
fn dq_range(q: u16, lo: f32, hi: f32, max: f32) -> f32 {
    if !(hi > lo) {
        return lo;
    }
    lo + (q as f32 / max) * (hi - lo)
}

/// Channel ranges travel once per node so the per-body bytes can be small.
/// Logs where the quantity spans orders of magnitude, because a linear ramp
/// over a mass range of 10^6 puts every body in the first bucket.
struct Ranges {
    pos: f32,
    vel: f32,
    radius: (f32, f32),
    mass: (f32, f32),
    temperature: (f32, f32),
}

fn log1p_safe(v: f32) -> f32 {
    if v > 0.0 {
        v.ln()
    } else {
        0.0
    }
}

impl Ranges {
    fn of(bodies: &[Speck]) -> Ranges {
        let mut pos: f32 = 0.0;
        let mut vel: f32 = 0.0;
        let mut r = (f32::INFINITY, f32::NEG_INFINITY);
        let mut m = (f32::INFINITY, f32::NEG_INFINITY);
        let mut t = (f32::INFINITY, f32::NEG_INFINITY);
        for b in bodies {
            for c in b.pos {
                if c.is_finite() {
                    pos = pos.max(c.abs());
                }
            }
            for c in b.vel {
                if c.is_finite() {
                    vel = vel.max(c.abs());
                }
            }
            if b.radius.is_finite() {
                let lr = log1p_safe(b.radius);
                r = (r.0.min(lr), r.1.max(lr));
            }
            if b.mass.is_finite() {
                let lm = log1p_safe(b.mass);
                m = (m.0.min(lm), m.1.max(lm));
            }
            if b.temperature.is_finite() {
                t = (t.0.min(b.temperature), t.1.max(b.temperature));
            }
        }
        let fix = |p: (f32, f32)| if p.0 > p.1 { (0.0, 0.0) } else { p };
        Ranges {
            pos: pos.max(MIN_SPAN),
            vel: if vel > 0.0 { vel } else { 1.0 },
            radius: fix(r),
            mass: fix(m),
            temperature: fix(t),
        }
    }
}

/// Identity of a node's facts, for deciding whether to send them again.
///
/// `lag` is left out on purpose: it moves every frame on a node that is
/// otherwise doing nothing, and hashing it would mean the facts were never
/// once judged unchanged.
fn facts_hash(n: &NodeFacts) -> u64 {
    let mut w = Writer::new();
    put_facts(&mut w, &NodeFacts { lag: 0.0, ..*n });
    fnv1a(&w.finish())
}

/// Identity of what a node describes, never zero.
fn described_hash(d: &Described) -> u64 {
    let mut w = Writer::new();
    put_described(&mut w, d);
    fnv1a(&w.finish()).max(1)
}

fn put_facts(w: &mut Writer, n: &NodeFacts) {
    w.u128(n.key.0);
    w.u32(n.epoch);
    w.u8(n.tier);
    w.u8(n.solver);
    w.u32(n.depth);
    for v in [
        n.mass,
        n.radius,
        n.temperature,
        n.internal_energy,
        n.binding_energy,
        n.luminosity,
        n.charge,
        n.cadence,
        n.timestep,
        n.mixing_time,
        n.lag,
    ] {
        w.f64(v);
    }
    w.u32(n.body_count);
    w.u32(n.structural_parts);
    w.bool(n.materialised);
    w.bool(n.pinned);
    // Where it is held and what it is made of is as much again as the rest, and
    // goes only to whoever asked for places (`ViewRequest::placed`).
    let made_of = n.is_made_of();
    w.bool(made_of);
    if made_of {
        w.u128(n.parent.0);
        w.u32(n.slot);
        for v in n.field.iter().chain(&n.elements) {
            w.u32(v.to_bits());
        }
        crate::persist::put_mixture(w, &n.mixture);
    }
}

fn get_facts(r: &mut Reader) -> Result<NodeFacts> {
    let mut n = NodeFacts { key: PathKey(r.u128()?), ..Default::default() };
    n.epoch = r.u32()?;
    n.tier = r.tag("tier", Tier::ALL.len() as u8)?;
    n.solver = r.u8()?;
    n.depth = r.u32()?;
    n.mass = r.f64()?;
    n.radius = r.f64()?;
    n.temperature = r.f64()?;
    n.internal_energy = r.f64()?;
    n.binding_energy = r.f64()?;
    n.luminosity = r.f64()?;
    n.charge = r.f64()?;
    n.cadence = r.f64()?;
    n.timestep = r.f64()?;
    n.mixing_time = r.f64()?;
    n.lag = r.f64()?;
    n.body_count = r.u32()?;
    n.structural_parts = r.u32()?;
    n.materialised = r.bool()?;
    n.pinned = r.bool()?;
    if r.bool()? {
        n.parent = PathKey(r.u128()?);
        n.slot = r.u32()?;
        for v in n.field.iter_mut().chain(n.elements.iter_mut()) {
            *v = f32::from_bits(r.u32()?);
        }
        n.mixture = crate::persist::get_mixture(r)?;
    }
    Ok(n)
}

fn put_f32s(w: &mut Writer, v: &[f32]) {
    for c in v {
        w.u32(c.to_bits());
    }
}

fn get_f32s<const N: usize>(r: &mut Reader) -> Result<[f32; N]> {
    let mut out = [0.0; N];
    for c in out.iter_mut() {
        *c = f32::from_bits(r.u32()?);
    }
    Ok(out)
}

fn get_f32_seq(r: &mut Reader, what: &'static str) -> Result<Vec<f32>> {
    let n = r.seq(what, 4)?;
    (0..n).map(|_| Ok(f32::from_bits(r.u32()?))).collect()
}

fn put_described(w: &mut Writer, d: &Described) {
    match d {
        Described::Ground(g) => {
            w.u8(0);
            w.f64(g.sphere);
            w.u8(g.face);
            w.u8(g.level);
            w.u64(g.u);
            w.u64(g.v);
            w.u16(g.cells);
            w.f64(g.side);
            w.f64(g.depth);
            w.vec3(g.centre);
            w.seq(g.heights.len());
            put_f32s(w, &g.heights);
        }
        Described::Sheet(s) => {
            w.u8(1);
            w.u32(s.nx);
            w.u32(s.ny);
            w.f64(s.dx);
            for v in [s.u, s.v, s.up, s.corner] {
                w.vec3(v);
            }
            w.seq(s.bed.len());
            for k in 0..s.bed.len() {
                put_f32s(w, &[s.bed[k], s.depth[k], s.velocity[k][0], s.velocity[k][1]]);
            }
        }
        Described::Sea(s) => {
            w.u8(2);
            w.u32(s.n);
            for v in [s.radius, s.depth, s.g, s.density, s.tension] {
                w.f64(v);
            }
            w.seq(s.cells.len());
            for c in &s.cells {
                put_f32s(w, &c.up);
                put_f32s(w, &[c.eta, c.waves]);
                put_f32s(w, &c.heading);
            }
        }
        Described::Air(a) => {
            w.u8(3);
            w.f64(a.base);
            w.f64(a.density);
            w.f64(a.height);
        }
        Described::Disc(d) => {
            w.u8(4);
            for v in [d.middle, d.up, d.start] {
                w.vec3(v);
            }
            for x in [d.inner, d.outer, d.from, d.span, d.gas, d.thickness] {
                w.f64(x);
            }
            w.seq(d.grains.len());
            for g in &d.grains {
                for x in [g.size, g.mass, g.settled] {
                    w.f64(x);
                }
                w.seq(g.of.len());
                for (id, share) in &g.of {
                    w.u32(*id);
                    w.u32(share.to_bits());
                }
            }
        }
    }
}

fn get_described(r: &mut Reader) -> Result<Described> {
    Ok(match r.tag("described", 5)? {
        0 => Described::Ground(GroundView {
            sphere: r.f64()?,
            face: r.u8()?,
            level: r.u8()?,
            u: r.u64()?,
            v: r.u64()?,
            cells: r.u16()?,
            side: r.f64()?,
            depth: r.f64()?,
            centre: r.vec3()?,
            heights: get_f32_seq(r, "heights")?,
        }),
        1 => {
            let (nx, ny, dx) = (r.u32()?, r.u32()?, r.f64()?);
            let (u, v, up, corner) = (r.vec3()?, r.vec3()?, r.vec3()?, r.vec3()?);
            let n = r.seq("columns", 16)?;
            if n as u64 != nx as u64 * ny as u64 {
                return Err(crate::wire::WireError::BadTag { what: "sheet columns", tag: n as u64 });
            }
            let (mut bed, mut depth, mut velocity) = (Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n));
            for _ in 0..n {
                let [b, d, a, c] = get_f32s::<4>(r)?;
                bed.push(b);
                depth.push(d);
                velocity.push([a, c]);
            }
            Described::Sheet(SheetView { nx, ny, dx, u, v, up, corner, bed, depth, velocity })
        }
        2 => {
            let n = r.u32()?;
            let (radius, depth, g, density, tension) = (r.f64()?, r.f64()?, r.f64()?, r.f64()?, r.f64()?);
            let count = r.seq("sea cells", 32)?;
            let mut cells = Vec::with_capacity(count);
            for _ in 0..count {
                let up = get_f32s(r)?;
                let [eta, waves] = get_f32s(r)?;
                cells.push(SeaCell { up, eta, waves, heading: get_f32s(r)? });
            }
            Described::Sea(SeaView { n, radius, depth, g, density, tension, cells })
        }
        3 => Described::Air(AirView { base: r.f64()?, density: r.f64()?, height: r.f64()? }),
        _ => {
            let (middle, up, start) = (r.vec3()?, r.vec3()?, r.vec3()?);
            let (inner, outer, from, span, gas, thickness) = (r.f64()?, r.f64()?, r.f64()?, r.f64()?, r.f64()?, r.f64()?);
            let count = r.seq("grains", 28)?;
            let mut grains = Vec::with_capacity(count);
            for _ in 0..count {
                let (size, mass, settled) = (r.f64()?, r.f64()?, r.f64()?);
                let n = r.seq("what grains are of", 8)?;
                let of = (0..n).map(|_| Ok((r.u32()?, f32::from_bits(r.u32()?)))).collect::<Result<_>>()?;
                grains.push(GrainsView { size, mass, settled, of });
            }
            Described::Disc(DiscView { middle, up, start, inner, outer, from, span, gas, thickness, grains })
        }
    })
}

fn put_specks(w: &mut Writer, bodies: &[Speck]) {
    let r = Ranges::of(bodies);
    w.u32(r.pos.to_bits());
    w.u32(r.vel.to_bits());
    for (lo, hi) in [r.radius, r.mass, r.temperature] {
        w.u32(lo.to_bits());
        w.u32(hi.to_bits());
    }
    w.seq(bodies.len());
    for b in bodies {
        for c in b.pos {
            w.u16(q_pos(c, r.pos) as u16);
        }
        for c in b.vel {
            w.u16(q_pos(c, r.vel) as u16);
        }
        w.u16(q_range(log1p_safe(b.radius), r.radius.0, r.radius.1, u16::MAX as f32));
        w.u8(q_range(log1p_safe(b.mass), r.mass.0, r.mass.1, 255.0) as u8);
        w.u8(q_range(b.temperature, r.temperature.0, r.temperature.1, 255.0) as u8);
        w.u8(b.kind);
    }
    // What a ball of its node's own matter has nothing to say about, for the
    // bodies that are something else: one seventeen-byte body in a galaxy pays
    // nothing for a plank having three sides.
    w.seq(bodies.iter().filter(|b| !b.is_plain()).count());
    for (i, b) in bodies.iter().enumerate().filter(|(_, b)| !b.is_plain()) {
        w.u32(i as u32);
        w.bool(b.rod);
        w.u32(b.substance);
        put_f32s(w, &b.half);
        for c in b.turn {
            w.u16(q_pos(c, 1.0) as u16);
        }
    }
}

fn get_specks(r: &mut Reader) -> Result<Vec<Speck>> {
    let pos_span = f32::from_bits(r.u32()?);
    let vel_scale = f32::from_bits(r.u32()?);
    let mut ranges = [(0.0f32, 0.0f32); 3];
    for slot in ranges.iter_mut() {
        *slot = (f32::from_bits(r.u32()?), f32::from_bits(r.u32()?));
    }
    let n = r.seq("specks", SPECK_BYTES)?;
    let mut bodies = Vec::with_capacity(n);
    for _ in 0..n {
        let pos = [
            dq_pos(r.u16()? as i16, pos_span),
            dq_pos(r.u16()? as i16, pos_span),
            dq_pos(r.u16()? as i16, pos_span),
        ];
        let vel = [
            dq_pos(r.u16()? as i16, vel_scale),
            dq_pos(r.u16()? as i16, vel_scale),
            dq_pos(r.u16()? as i16, vel_scale),
        ];
        let radius = dq_range(r.u16()?, ranges[0].0, ranges[0].1, u16::MAX as f32).exp();
        let mass = dq_range(r.u8()? as u16, ranges[1].0, ranges[1].1, 255.0).exp();
        let temperature = dq_range(r.u8()? as u16, ranges[2].0, ranges[2].1, 255.0);
        bodies.push(Speck { pos, vel, radius, mass, temperature, kind: r.u8()?, ..Default::default() });
    }
    for _ in 0..r.seq("shapes", SHAPE_BYTES)? {
        let i = r.u32()? as usize;
        let (rod, substance, half) = (r.bool()?, r.u32()?, get_f32s(r)?);
        let mut turn = [0.0; 4];
        for c in turn.iter_mut() {
            *c = dq_pos(r.u16()? as i16, 1.0);
        }
        let Some(b) = bodies.get_mut(i) else {
            return Err(crate::wire::WireError::BadTag { what: "shape's body", tag: i as u64 });
        };
        (b.rod, b.substance, b.half, b.turn) = (rod, substance, half, turn);
    }
    Ok(bodies)
}

pub fn encode(s: &Scene) -> Vec<u8> {
    let mut w = Writer::new();
    w.header();
    w.f64(s.instant);

    let d = &s.world;
    for v in [d.time, d.frame_span, d.time_throttle, d.worst_lateness, d.detail_debt] {
        w.f64(v);
    }
    w.u32(d.live_nodes);
    w.u32(d.coasted);
    w.u64(d.materialised_bodies);
    w.u64(d.detail_bytes);
    w.u64(d.thermalised);
    w.u64(d.unreachable);
    w.u64(d.frames);

    w.seq(s.trail.len());
    for t in &s.trail {
        w.u8(t.tier);
        w.f64(t.radius);
    }

    w.seq(s.nodes.len());
    for v in &s.nodes {
        w.bool(v.facts_included);
        if v.facts_included {
            put_facts(&mut w, &v.facts);
        } else {
            w.u128(v.facts.key.0);
        }
        for c in v.offset {
            w.u32(c.to_bits());
        }
        w.u32(v.scale.to_bits());
        w.u32(v.angular_size.to_bits());
        // One byte says what follows, because a node a client already knows is
        // nothing but its key, where it is and this.
        let kind = match &v.detail {
            Detail::Unchanged => 0u8,
            Detail::Explicit(_) => 1,
            Detail::Recipe(_) => 2,
        };
        w.u8(kind | (v.place.is_some() as u8) << 2 | (v.described.is_some() as u8) << 3 | (v.going.is_some() as u8) << 4);
        match &v.detail {
            Detail::Unchanged => {}
            Detail::Explicit(b) => {
                put_specks(&mut w, b);
            }
            Detail::Recipe(r) => {
                w.u128(r.key.0);
                w.u32(r.epoch);
                w.u64(r.seed);
                w.u32(r.count);
                w.u32(r.stride);
                w.f64(r.lag);
                w.u64(r.checksum);
                w.bytes(&r.blob);
            }
        }
        if kind != 0 {
            w.u32(v.first);
            w.u32(v.stride);
        }
        if let Some(p) = &v.place {
            w.vec3(p.at);
            w.quat(p.turn);
        }
        if let Some(g) = &v.going {
            put_f32s(&mut w, &[g.vel, g.turning].map(|v| [v.x as f32, v.y as f32, v.z as f32]).concat());
        }
        if let Some(d) = &v.described {
            put_described(&mut w, d);
        }
    }

    w.seq(s.dropped.len());
    for k in &s.dropped {
        w.u128(k.0);
    }

    w.seq(s.substances.len());
    for x in &s.substances {
        w.u32(x.id);
        w.seq(x.formula.len());
        for &(z, n) in &x.formula {
            w.u8(z);
            w.u32(n);
        }
        for v in [x.density, x.electronegativity, x.ionicity, x.polarity, x.molar_mass] {
            w.f64(v);
        }
        w.bool(x.crystalline);
        w.str(&x.label);
    }
    w.finish()
}

pub fn decode(bytes: &[u8]) -> Result<Scene> {
    let mut r = Reader::new(bytes);
    r.header()?;
    let instant = r.f64()?;

    let world = WorldFacts {
        time: r.f64()?,
        frame_span: r.f64()?,
        time_throttle: r.f64()?,
        worst_lateness: r.f64()?,
        detail_debt: r.f64()?,
        live_nodes: r.u32()?,
        coasted: r.u32()?,
        materialised_bodies: r.u64()?,
        detail_bytes: r.u64()?,
        thermalised: r.u64()?,
        unreachable: r.u64()?,
        frames: r.u64()?,
    };

    let n = r.seq("trail", TRAIL_BYTES)?;
    let mut trail = Vec::with_capacity(n);
    for _ in 0..n {
        trail.push(TrailStep {
            tier: r.tag("trail tier", Tier::ALL.len() as u8)?,
            radius: r.f64()?,
        });
    }

    let n = r.seq("nodes", NODEVIEW_MIN_BYTES)?;
    let mut nodes = Vec::with_capacity(n);
    for _ in 0..n {
        let facts_included = r.bool()?;
        let facts = if facts_included {
            get_facts(&mut r)?
        } else {
            NodeFacts { key: PathKey(r.u128()?), ..Default::default() }
        };
        let offset = [
            f32::from_bits(r.u32()?),
            f32::from_bits(r.u32()?),
            f32::from_bits(r.u32()?),
        ];
        let scale = f32::from_bits(r.u32()?);
        let angular_size = f32::from_bits(r.u32()?);
        let follows = r.tag("detail", 1 << 5)?;
        let detail = match follows & 3 {
            0 => Detail::Unchanged,
            3 => return Err(crate::wire::WireError::BadTag { what: "detail", tag: 3 }),
            1 => Detail::Explicit(get_specks(&mut r)?),
            _ => {
                let key = PathKey(r.u128()?);
                let epoch = r.u32()?;
                let seed = r.u64()?;
                let count = r.u32()?;
                let stride = r.u32()?;
                let lag = r.f64()?;
                let checksum = r.u64()?;
                let blob = r.bytes()?;
                if blob.len() > MAX_RECIPE_BYTES {
                    return Err(crate::wire::WireError::TooLong {
                        what: "recipe",
                        len: blob.len() as u64,
                        remaining: MAX_RECIPE_BYTES,
                    });
                }
                Detail::Recipe(Recipe { key, epoch, seed, count, stride, lag, checksum, blob })
            }
        };
        let (first, stride) = if follows & 3 != 0 { (r.u32()?, r.u32()?) } else { (0, 1) };
        let place = if follows & 4 != 0 { Some(Place { at: r.vec3()?, turn: r.quat()? }) } else { None };
        let going = if follows & 16 != 0 {
            let [a, b, c, d, e, f] = get_f32s::<6>(&mut r)?.map(|x| x as f64);
            Some(Going { vel: Vec3 { x: a, y: b, z: c }, turning: Vec3 { x: d, y: e, z: f } })
        } else {
            None
        };
        let described = if follows & 8 != 0 { Some(get_described(&mut r)?) } else { None };
        nodes.push(NodeView { facts, facts_included, offset, scale, angular_size, detail, first, stride, place, going, described });
    }

    let n = r.seq("dropped", KEY_BYTES)?;
    let mut dropped = Vec::with_capacity(n);
    for _ in 0..n {
        dropped.push(PathKey(r.u128()?));
    }

    let n = r.seq("substances", SUBSTANCE_MIN_BYTES)?;
    let mut substances = Vec::with_capacity(n);
    for _ in 0..n {
        let id = r.u32()?;
        let atoms = r.seq("formula", 5)?;
        let mut formula = Vec::with_capacity(atoms);
        for _ in 0..atoms {
            formula.push((r.u8()?, r.u32()?));
        }
        substances.push(SubstanceView {
            id,
            formula,
            density: r.f64()?,
            electronegativity: r.f64()?,
            ionicity: r.f64()?,
            polarity: r.f64()?,
            molar_mass: r.f64()?,
            crystalline: r.bool()?,
            label: r.str()?,
        });
    }

    r.finish()?;
    Ok(Scene { instant, world, trail, nodes, dropped, substances })
}

// ---------------------------------------------------------------------------
// per-client state
// ---------------------------------------------------------------------------

/// What one client is known to be holding for one node.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Held {
    pub epoch: u32,
    /// Instant the detail it holds was solved at.
    pub at: f64,
    /// Hash of the facts it was last sent, so unchanged facts are not resent.
    pub facts: u64,
    /// The same of what the node describes, or zero where it was told nothing.
    pub described: u64,
    /// How many times it had been solved when that detail was sent. A node that
    /// is advanced by hand moves its bodies and not the world's instant.
    pub steps: u64,
    /// Every how-many-th body was sent.
    pub stride: u32,
}

/// One connection's memory of what it has already been told.
///
/// # Why the server keeps this and not the client
///
/// [`ViewRequest::since`] is one instant for the whole request, so a client
/// watching a hundred nodes must ask with the oldest of them and re-receive the
/// ninety-nine that had not changed. Tracking per node fixes that, and it has
/// to live on the server because the *decision* — send or not — is made there.
///
/// It is a few dozen bytes per node the client can see, which is the price of
/// making traffic proportional to what happened rather than to what is
/// on screen. A client that disconnects takes its `Client` with it.
#[derive(Debug, Default)]
pub struct Client {
    held: HashMap<PathKey, Held>,
    /// Substances it has been told of.
    told: std::collections::HashSet<u32>,
    /// Bytes this client has been sent, encoded.
    pub sent_bytes: u64,
    pub frames: u64,
    /// Nodes described but not detailed, because nothing had changed or they
    /// were too small on screen.
    pub unchanged: u64,
    pub explicit: u64,
    pub recipes: u64,
    pub dropped: u64,
}

impl Client {
    pub fn new() -> Client {
        Client::default()
    }

    /// Nodes this client is believed to hold detail for.
    pub fn holding(&self) -> usize {
        self.held.len()
    }

    pub fn holds(&self, key: PathKey) -> Option<Held> {
        self.held.get(&key).copied()
    }

    /// Throw away everything. The client reconnected, or fell far enough
    /// behind that starting again is cheaper than catching up.
    pub fn reset(&mut self) {
        self.held.clear();
        self.told.clear();
    }

    /// Render one frame for this client, sending only what it does not have.
    ///
    /// The returned scene's [`Scene::dropped`] names the keys that left the
    /// query since the last frame, so the client can release them.
    pub fn frame(&mut self, world: &crate::engine::World, req: &ViewRequest) -> Scene {
        self.frame_encoded(world, req).0
    }

    /// As [`Client::frame`], with the bytes it goes out as, which it has to
    /// make anyway to count them.
    pub fn frame_encoded(&mut self, world: &crate::engine::World, req: &ViewRequest) -> (Scene, Vec<u8>) {
        let mut scene = world.render_tracked(req, Some(&self.held));
        scene.substances.retain(|x| self.told.insert(x.id));

        // Anything we believed it held that is not in this scene has gone out
        // of the query — walked away from, or culled by the node cap.
        let mut present: Vec<PathKey> = Vec::with_capacity(scene.nodes.len());
        for n in &scene.nodes {
            present.push(n.facts.key);
        }
        scene.dropped = self
            .held
            .keys()
            .copied()
            .filter(|k| !present.contains(k))
            .collect();
        scene.dropped.sort_by_key(|k| k.0);
        for k in &scene.dropped {
            self.held.remove(k);
        }
        self.dropped += scene.dropped.len() as u64;

        let steps: HashMap<PathKey, u64> = if scene.nodes.iter().all(|n| n.detail.is_unchanged()) {
            HashMap::new()
        } else {
            world.tree.nodes.iter().filter(|n| n.alive).map(|n| (n.key, n.steps_taken)).collect()
        };
        for n in &scene.nodes {
            let described = match &n.described {
                Some(d) => described_hash(d),
                None => self.held.get(&n.facts.key).map(|h| h.described).unwrap_or(0),
            };
            match &n.detail {
                Detail::Unchanged => {
                    self.unchanged += 1;
                    match self.held.get_mut(&n.facts.key) {
                        // Keep holding what it holds; only the instant moves
                        // on, and only for a node it has detail for.
                        Some(h) => {
                            h.described = described;
                            h.at = h.at.max(scene.instant - n.facts.lag);
                            if n.facts_included {
                                h.facts = facts_hash(&n.facts);
                                h.epoch = n.facts.epoch;
                            }
                        }
                        // A node too small on screen to detail is still a node
                        // the client now knows about, and remembering that it
                        // has the facts is what stops them being re-sent every
                        // frame for the rest of the neighbourhood's life.
                        None => {
                            self.held.insert(
                                n.facts.key,
                                Held {
                                    epoch: n.facts.epoch,
                                    at: f64::NEG_INFINITY,
                                    facts: facts_hash(&n.facts),
                                    described,
                                    steps: 0,
                                    stride: u32::MAX,
                                },
                            );
                        }
                    }
                }
                Detail::Explicit(_) | Detail::Recipe(_) => {
                    if matches!(n.detail, Detail::Recipe(_)) {
                        self.recipes += 1;
                    } else {
                        self.explicit += 1;
                    }
                    // A node whose detail is being sent always has its facts
                    // sent with it, so the stored hash is the one just written.
                    self.held.insert(
                        n.facts.key,
                        Held {
                            epoch: n.facts.epoch,
                            at: scene.instant,
                            facts: facts_hash(&n.facts),
                            described,
                            steps: steps.get(&n.facts.key).copied().unwrap_or(0),
                            stride: n.stride,
                        },
                    );
                }
            }
        }

        self.frames += 1;
        let bytes = encode(&scene);
        self.sent_bytes += bytes.len() as u64;
        (scene, bytes)
    }
}

// ---------------------------------------------------------------------------
// producing a scene
// ---------------------------------------------------------------------------

/// A node the gather step found, before it was decided what to send about it.
struct Candidate {
    idx: NodeIdx,
    /// Centre relative to the frame node's centre, metres, in the frame node's
    /// orientation.
    offset: Vec3,
    /// Half-angle at the eye, radians. Infinite when there is no volume, which
    /// is how "always detail this one" falls out without a special case.
    angle: f64,
    /// The turn from its own axes into the frame node's.
    turn: Quat,
}

impl crate::engine::World {
    /// Draw a scene.
    ///
    /// Takes `&self`. That is the whole point: rendering cannot materialise,
    /// cannot step, and cannot change the world in any way. A client that wants
    /// finer detail asks for it as a *command* — which is the other direction
    /// across this boundary, and stays explicit.
    pub fn render(&self, req: &ViewRequest) -> Scene {
        self.render_tracked(req, None)
    }

    /// As [`World::render`], but told what the client already holds.
    ///
    /// `held` is `None` for a stateless client, which falls back to the single
    /// [`ViewRequest::since`] instant for every node. Use [`Client`] rather
    /// than calling this directly; it is public so a transport can keep its own
    /// table if it wants to.
    pub fn render_tracked(
        &self,
        req: &ViewRequest,
        held: Option<&HashMap<PathKey, Held>>,
    ) -> Scene {
        let mut scene = Scene {
            instant: self.time,
            world: WorldFacts {
                time: self.time,
                frame_span: self.frame_dt(),
                time_throttle: self.time_throttle,
                worst_lateness: self.stats.worst_lateness,
                detail_debt: self.stats.detail_debt,
                live_nodes: self.tree.live_count() as u32,
                coasted: self.stats.coasted as u32,
                materialised_bodies: self.tree.materialised_bodies() as u64,
                detail_bytes: self.tree.detail_bytes() as u64,
                thermalised: self.stats.thermalised,
                unreachable: self.stats.unreachable,
                frames: self.stats.frames,
            },
            ..Default::default()
        };

        let idx = req.node;
        if idx.is_none() || idx.get() >= self.tree.nodes.len() || !self.tree.nodes[idx.get()].alive
        {
            return scene;
        }
        let frame = &self.tree.nodes[idx.get()];
        let frame_radius = frame.matter.radius.max(1e-300);

        // The ladder above, nearest first.
        let mut cur = frame.parent;
        while !cur.is_none() && scene.trail.len() < req.trail {
            let a = &self.tree.nodes[cur.get()];
            scene.trail.push(TrailStep { tier: a.tier.index() as u8, radius: a.matter.radius });
            cur = a.parent;
        }

        let found = self.gather(idx, frame_radius, req.volume.as_ref(), req.outward);
        let budgets = share_bodies(self, &found, req.max_bodies);

        scene.nodes.reserve(found.len());
        let into = self.tree.facing(idx).conjugate();
        let here: std::collections::HashSet<NodeIdx> = if req.placed { found.iter().map(|c| c.idx).collect() } else { Default::default() };
        for (c, want) in found.iter().zip(budgets) {
            let n = &self.tree.nodes[c.idx.get()];
            let facts = self.facts_of(c.idx);
            let facts = if req.placed { facts } else { facts.without_made_of() };
            let described = if req.placed { self.described_by(c.idx) } else { None };
            // A piece of ground is said by its rule and its heights; what is
            // left to send is what else is on it.
            let first = match &described {
                Some(Described::Ground(_)) => self.pieces_of_ground(c.idx).min(n.bodies.len()),
                _ => 0,
            };
            let detail = match &described {
                // Nothing drawn, and what would be drawn is the ground itself.
                Some(Described::Ground(_)) if !n.is_materialised() => Detail::Unchanged,
                Some(Described::Sheet(_) | Described::Sea(_) | Described::Air(_) | Described::Disc(_)) => Detail::Unchanged,
                _ => self.detail_of(c.idx, req, held, want, c.angle, first),
            };
            let (first, stride) = match &detail {
                Detail::Unchanged => (0, 1),
                Detail::Recipe(r) => (first, r.stride),
                Detail::Explicit(_) => (first, stride_for(n.bodies.len() - first, want) as u32),
            };
            let described = described.filter(|d| match held {
                Some(h) => h.get(&n.key).is_none_or(|h| h.described != described_hash(d)),
                None => true,
            });
            // Facts travel only when they are news. For a neighbourhood of
            // things nobody is touching this is the difference between a few
            // hundred bytes a frame and thirty kilobytes.
            let facts_included = match held {
                // Detail always travels with its facts. A client that is being
                // handed bodies is being handed the frame they belong in, and
                // the bytes are lost in the noise of the bodies themselves.
                _ if !detail.is_unchanged() => true,
                Some(h) => h.get(&n.key).is_none_or(|h| h.facts != facts_hash(&facts)),
                None => true,
            };
            scene.nodes.push(NodeView {
                facts,
                facts_included,
                offset: [
                    (c.offset.x / frame_radius) as f32,
                    (c.offset.y / frame_radius) as f32,
                    (c.offset.z / frame_radius) as f32,
                ],
                scale: (n.matter.radius / frame_radius) as f32,
                angular_size: if c.angle.is_finite() { c.angle as f32 } else { 0.0 },
                detail,
                first: first as u32,
                stride,
                place: req.placed.then_some(Place { at: c.offset, turn: c.turn }),
                going: (req.placed && !(n.motion.velocity == Vec3::ZERO && n.motion.spin_rate == Vec3::ZERO && here.contains(&n.parent))).then(|| Going {
                    vel: into.rotate(self.tree.velocity_from(self.tree.root, c.idx)),
                    turning: into.rotate(self.tree.angular_velocity(c.idx)),
                }),
                described,
            });
        }
        if req.placed {
            scene.substances = self.substances_in(&scene, &found);
        }
        scene
    }

    /// The substances a scene's nodes and bodies name.
    fn substances_in(&self, scene: &Scene, found: &[Candidate]) -> Vec<SubstanceView> {
        let mut ids = std::collections::BTreeSet::new();
        for c in found {
            ids.extend(self.tree.nodes[c.idx.get()].matter.mixture.entries().iter().map(|p| p.substance.0));
        }
        for n in &scene.nodes {
            ids.extend(n.detail.specks().iter().map(|b| b.substance));
        }
        ids.into_iter()
            .filter_map(|id| self.substances.get(crate::chem::SubstanceId(id)))
            .map(|s| SubstanceView {
                id: s.id.0,
                formula: s.formula.0.iter().map(|(e, n)| (e.0, *n)).collect(),
                density: s.props.density,
                electronegativity: s.props.electronegativity,
                ionicity: s.props.ionicity,
                polarity: s.props.polarity,
                crystalline: s.props.crystalline,
                molar_mass: s.props.molar_mass,
                label: s.label.clone().unwrap_or_default(),
            })
            .collect()
    }

    /// The rule a node's ground is generated by, where it is a piece of a
    /// planet's.
    fn ground_rule(&self, idx: NodeIdx) -> Option<&crate::recipe::Tiled> {
        match self.tree.nodes[idx.get()].morphology.as_ref().and_then(|m| m.recipe.as_ref()) {
            Some(crate::recipe::Recipe::Tiled(t)) if t.on_sphere() => Some(t),
            _ => None,
        }
    }

    /// How many of a node's bodies, from the first, are its ground: a ball's
    /// six faces and its inside, a patch's cells and the columns under them.
    fn pieces_of_ground(&self, idx: NodeIdx) -> usize {
        match self.ground_rule(idx) {
            Some(t) if t.is_ball() => 7,
            Some(t) => 2 * t.cells() * t.cells(),
            None => 0,
        }
    }

    /// What a node describes rather than holds, if it describes anything.
    fn described_by(&self, idx: NodeIdx) -> Option<Described> {
        let n = &self.tree.nodes[idx.get()];
        if let Some(s) = n.sheet.as_ref() {
            return Some(Described::Sheet(SheetView {
                nx: s.nx as u32,
                ny: s.ny as u32,
                dx: s.dx,
                u: s.u,
                v: s.v,
                up: s.up,
                corner: s.corner,
                bed: s.bed.iter().map(|b| *b as f32).collect(),
                depth: s.depth.iter().map(|d| *d as f32).collect(),
                velocity: (0..s.depth.len())
                    .map(|k| {
                        let v = s.velocity(k);
                        [v.dot(s.u) as f32, v.dot(s.v) as f32]
                    })
                    .collect(),
            }));
        }
        if let Some(o) = n.ocean.as_ref() {
            let f = |v: Vec3| [v.x as f32, v.y as f32, v.z as f32];
            return Some(Described::Sea(SeaView {
                n: o.n as u32,
                radius: o.radius,
                depth: o.depth,
                g: o.g,
                density: o.density,
                tension: o.tension,
                cells: o
                    .cells
                    .iter()
                    .enumerate()
                    .map(|(k, c)| SeaCell { up: f(c.up), eta: c.eta as f32, waves: o.wave_height(k) as f32, heading: f(c.heading) })
                    .collect(),
            }));
        }
        if n.atmosphere.is_some() {
            let (base, density, height) = self.atmosphere_of(n.parent)?;
            return Some(Described::Air(AirView { base, density, height }));
        }
        if let Some(d) = n.disc.as_ref() {
            return Some(Described::Disc(self.disc_view(idx, d)));
        }
        let t = self.ground_rule(idx)?;
        Some(Described::Ground(GroundView {
            sphere: t.sphere,
            face: t.face,
            level: t.level,
            u: t.u,
            v: t.v,
            cells: t.cells() as u16,
            side: t.side,
            depth: t.depth,
            centre: t.centre_of_mass_from_planet(),
            heights: self.heights_of(idx, t),
        }))
    }

    /// How far each cell of a piece of ground stands off its sphere, m: read
    /// off the cells where the node holds them, and off the marks on it where
    /// it does not. Empty where every one is within a micrometre, or within a
    /// millionth of a cell, which is what a planet's face is held to: its
    /// cells stand 3e-5 m off where the rule puts them, on 171 km.
    ///
    /// Ground nothing has been done to is where its cells rest. A column does
    /// come up through its cell there too — by 246 m under a planet's face,
    /// where a flat-topped box 171 km wide stands for a piece of a ball — and
    /// that is the box and not the ground.
    fn heights_of(&self, idx: NodeIdx, t: &crate::recipe::Tiled) -> Vec<f32> {
        let n = &self.tree.nodes[idx.get()];
        if t.is_ball() {
            return Vec::new();
        }
        let cells = t.cells();
        let heights: Vec<f32> = if n.bodies.len() >= cells * cells {
            let (centre, frame) = (t.centre_of_mass_from_planet(), t.frame());
            // **The highest thing in each cell**, which is what water stands
            // on (`shallow::Floor`): the cell, or the column under it where
            // that comes up through it. It does on a patch something was cut
            // from, by 4 mm in a 3 cm bowl a metre across, because the patch
            // keeps its mass and its columns are drawn deeper to hold it.
            let count = cells * cells;
            let cut = n.morphology.as_ref().is_some_and(|m| !m.field.is_empty());
            (0..count)
                .map(|c| match t.resting(c) {
                    Some(rest) => {
                        let cell = &n.bodies[c];
                        let at = centre + frame.rotate(cell.pos);
                        let up = cell.orientation.rotate(crate::math::v3(0.0, 0.0, 1.0));
                        let through = match n.bodies.get(count + c) {
                            Some(under) if cut && n.bodies.len() >= 2 * count => (under.pos - cell.pos).dot(up) + under.half.z - cell.half.z,
                            _ => 0.0,
                        };
                        ((at - rest).dot(rest.unit()) + through.max(0.0)) as f32
                    }
                    None => 0.0,
                })
                .collect()
        } else {
            let field = n.morphology.as_ref().map(|m| m.field.as_slice()).unwrap_or(&[]);
            if field.is_empty() {
                return Vec::new();
            }
            let half = t.field_half();
            let at = |i: usize| -1.0 + 2.0 * (i as f64 + 0.5) / cells as f64;
            (0..cells * cells)
                .map(|c| field.iter().map(|d| d.height_at(at(c % cells), at(c / cells), half)).sum::<f64>() as f32)
                .collect()
        };
        let flat = (1e-6 * 2.0 * n.matter.radius / cells.max(1) as f64).max(1e-6) as f32;
        if heights.iter().all(|h| h.abs() < flat) {
            return Vec::new();
        }
        heights
    }

    fn facts_of(&self, idx: NodeIdx) -> NodeFacts {
        let n = &self.tree.nodes[idx.get()];
        NodeFacts {
            key: n.key,
            epoch: n.epoch,
            tier: n.tier.index() as u8,
            solver: crate::solvers::for_tier(n.tier) as u8,
            depth: n.depth,
            mass: n.matter.mass,
            radius: n.matter.radius,
            temperature: n.matter.temperature,
            internal_energy: n.matter.internal_energy,
            binding_energy: n.matter.gravitational_binding + n.matter.cohesive_binding,
            luminosity: n.matter.luminosity,
            charge: n.matter.charge,
            cadence: self.node_cadence(idx),
            timestep: self.node_dt(idx),
            mixing_time: self.mixing_time(idx),
            lag: self.render_lag(idx),
            body_count: n.bodies.len() as u32,
            structural_parts: n.last_report.structural_parts as u32,
            materialised: n.is_materialised(),
            pinned: n.pinned,
            parent: if n.parent.is_none() { n.key } else { self.tree.nodes[n.parent.get()].key },
            slot: n.slot,
            field: [n.gravity.x as f32, n.gravity.y as f32, n.gravity.z as f32],
            elements: std::array::from_fn(|i| n.matter.composition.0[i] as f32),
            mixture: n.matter.mixture,
        }
    }

    /// Everything within the volume, largest on screen first, capped.
    ///
    /// Without a volume this is just the node asked for, which is the whole of
    /// the old behaviour and costs one push.
    fn gather(&self, root: NodeIdx, frame_radius: f64, vol: Option<&Volume>, outward: bool) -> Vec<Candidate> {
        let mut out = vec![Candidate { idx: root, offset: Vec3::ZERO, angle: f64::INFINITY, turn: Quat::IDENTITY }];
        let Some(vol) = vol else {
            return out;
        };
        let eye = Vec3 { x: vol.eye[0], y: vol.eye[1], z: vol.eye[2] }.scale(frame_radius);
        let reach = vol.reach * frame_radius;

        self.gather_within(root, Vec3::ZERO, Quat::IDENTITY, NodeIdx::NONE, eye, reach, vol.detail_angle, &mut out);
        if outward {
            // **Outward from the frame node and not down from the root.** Each
            // step up adds one offset, so what is beside the camera is placed by
            // the few numbers that separate the two and never by the difference
            // of two positions in a galaxy.
            let (mut below, mut at, mut turn) = (root, Vec3::ZERO, Quat::IDENTITY);
            loop {
                let n = &self.tree.nodes[below.get()];
                if n.parent.is_none() {
                    break;
                }
                // An offset is in its parent's own axes, and this node's
                // orientation is the turn from its axes into those.
                turn = turn.then(n.motion.orientation.conjugate()).unit();
                at = at - turn.rotate(n.motion.offset);
                let up = n.parent;
                let angle = self.tree.nodes[up.get()].matter.radius / (at - eye).norm().max(1e-300);
                out.push(Candidate { idx: up, offset: at, angle, turn });
                self.gather_within(up, at, turn, below, eye, reach, vol.detail_angle, &mut out);
                below = up;
            }
        }

        // Largest first, so the cap costs the things furthest away. The frame
        // node keeps its place at the head: it is what was asked for.
        out[1..].sort_by(|a, b| b.angle.total_cmp(&a.angle));
        out.truncate(vol.max_nodes.max(1));
        out
    }

    /// Everything promoted below `root`, which stands at `at` turned by `turn`
    /// in the frame, but for what is below `except`.
    #[allow(clippy::too_many_arguments)]
    fn gather_within(
        &self,
        root: NodeIdx,
        at: Vec3,
        turn: Quat,
        except: NodeIdx,
        eye: Vec3,
        reach: f64,
        detail_angle: f64,
        out: &mut Vec<Candidate>,
    ) {
        // Descend through *promoted* children only. An unmaterialised node's
        // contents are a recipe, not a subtree — which is exactly why a city
        // of untouched buildings costs nothing to walk.
        let mut stack = vec![(root, at, turn)];
        while let Some((i, pos, rot)) = stack.pop() {
            let n = &self.tree.nodes[i.get()];
            for &c in &n.children {
                if c.is_none() || c == except || c.get() >= self.tree.nodes.len() {
                    continue;
                }
                let child = &self.tree.nodes[c.get()];
                if !child.alive {
                    continue;
                }
                let cpos = pos + rot.rotate(child.motion.offset);
                let crot = rot.then(child.motion.orientation);
                let d = (cpos - eye).norm();
                // Children are contained in their parent, so a node whose own
                // sphere misses the reach takes its whole subtree with it.
                if d - child.matter.radius > reach {
                    continue;
                }
                let angle = child.matter.radius / d.max(1e-300);
                out.push(Candidate { idx: c, offset: cpos, angle, turn: crot });
                // Below the detail angle there is nothing to draw and nothing
                // inside it can be bigger, so the walk stops. This is what
                // bounds the cost of a query by the screen rather than by the
                // world.
                if angle >= detail_angle {
                    stack.push((c, cpos, crot));
                }
            }
        }
    }

    /// What to say about one node.
    fn detail_of(
        &self,
        idx: NodeIdx,
        req: &ViewRequest,
        held: Option<&HashMap<PathKey, Held>>,
        want: usize,
        angle: f64,
        first: usize,
    ) -> Detail {
        let n = &self.tree.nodes[idx.get()];

        // Too small on screen to draw as anything but a dot. The facts still
        // travel; the bodies do not.
        if let Some(v) = &req.volume {
            if angle < v.detail_angle {
                return Detail::Unchanged;
            }
        }

        // Does the client already have this, at this epoch, solved no earlier
        // than it was told? Then it can carry its own bodies forward — unless it
        // was sent one in so many and may now have twice as many, which a node
        // that never changes would otherwise be left with for good.
        let have = if n.is_materialised() { n.bodies.len().saturating_sub(first) } else { n.spec.count };
        let stride = stride_for(have, want) as u32;
        let fresh = match held {
            Some(h) => h
                .get(&n.key)
                .is_some_and(|h| h.epoch == n.epoch && n.last_solved <= h.at && n.steps_taken == h.steps && stride > h.stride / 2),
            None => n.last_solved <= req.since,
        };
        if fresh {
            return Detail::Unchanged;
        }

        let lag = self.render_lag(idx);
        if n.is_materialised() {
            let stride = stride_for(n.bodies.len() - first, want);
            return Detail::Explicit(specks_of(&n.bodies, n.topology.as_ref(), n.matter.radius, lag, first, stride));
        }

        // Nothing materialised. The server has no bodies to send — but it has
        // the ~300 bytes that make them, and the client has the same sampler.
        if !req.allow_recipes || n.pinned || self.tree.persisted.contains_key(&n.key) {
            return Detail::Unchanged;
        }
        match Recipe::of(n, self.tree.world_seed, lag, want) {
            Some(r) => Detail::Recipe(r),
            None => Detail::Unchanged,
        }
    }
}

impl Recipe {
    /// The instructions that would produce this node's detail, if there are
    /// any. `None` when the node's detail is not derivable — which is checked
    /// by the caller, but is cheap to state twice for something this easy to
    /// get wrong.
    fn of(n: &crate::tree::Node, seed: u64, lag: f64, want: usize) -> Option<Recipe> {
        if n.pinned || n.spec.count == 0 {
            return None;
        }
        let mut w = Writer::new();
        crate::persist::put_matter(&mut w, &n.matter);
        crate::persist::put_spec(&mut w, &n.spec);
        // The field the node was drawn in and the density its condensed
        // matter rests at. A recipe is everything the client needs to
        // reproduce what the server produced, and since `PLAY.md` D6 made
        // gravity derived, this is one of those things: a structure carries
        // its own weight, so its members' radii depend on it, and a liquid
        // lies at the bottom of it at the spacing its own density gives it. A
        // client working either out from the part of the tree it holds would
        // draw something different.
        w.vec3(n.gravity);
        w.f64(n.rest_density);
        match &n.morphology {
            Some(m) => {
                w.bool(true);
                crate::persist::put_morphology(&mut w, m);
            }
            None => w.bool(false),
        }
        let blob = w.finish();
        if blob.len() > MAX_RECIPE_BYTES {
            return None;
        }
        Some(Recipe {
            key: n.key,
            epoch: n.epoch,
            seed,
            count: n.spec.count as u32,
            stride: stride_for(n.spec.count, want) as u32,
            lag,
            checksum: fnv1a(&blob),
            blob,
        })
    }
}

/// Share one body budget across the nodes a query found.
///
/// Weighted by solid angle — the square of the half-angle — because that is
/// what a body is competing for: screen area. A node twice as wide gets four
/// times the specks, which is the right answer if the goal is even density on
/// the display rather than even density in the world.
///
/// A budget of zero means unlimited, and every node gets everything it has.
fn share_bodies(w: &crate::engine::World, found: &[Candidate], budget: usize) -> Vec<usize> {
    if budget == 0 {
        return vec![0; found.len()];
    }
    if found.len() == 1 {
        return vec![budget];
    }
    let weight = |c: &Candidate| {
        // Nothing covers more than all of the view, which is what a thing seen
        // from inside covers: from its very centre the ratio is not a number
        // that can be shared out by.
        let angle = c.angle.min(1.0);
        angle * angle
    };
    // The frame node was asked for by name, so it is never squeezed out by a
    // crowd of small things around it: it takes a fixed half before the rest
    // compete for what is left.
    let head = (budget / 2).max(1);
    let total: f64 = found[1..].iter().map(weight).sum();
    let mut out = Vec::with_capacity(found.len());
    out.push(head.min(node_bodies(w, found[0].idx).max(1)));
    let rest = budget.saturating_sub(out[0]);
    for c in &found[1..] {
        let share = if total > 0.0 { rest as f64 * weight(c) / total } else { 0.0 };
        // A node worth drawing at all is worth more than one speck; below a
        // handful the shape is gone and the bytes were wasted either way.
        out.push((share as usize).max(8));
    }
    out
}

fn node_bodies(w: &crate::engine::World, idx: NodeIdx) -> usize {
    let n = &w.tree.nodes[idx.get()];
    if n.is_materialised() {
        n.bodies.len()
    } else {
        n.spec.count
    }
}

/// Solver names, for a client that has no engine to ask.
pub const SOLVER_NAMES: [&str; 5] =
    ["Barnes-Hut", "gravity + SPH", "SPH", "molecular dynamics", "statistical"];

pub fn solver_name(tag: u8) -> &'static str {
    SOLVER_NAMES.get(tag as usize).copied().unwrap_or("?")
}

/// So a client can name a tier without linking the engine's units.
pub const TIER_NAMES: [&str; 7] = [
    "galactic",
    "stellar",
    "planetary",
    "continuum",
    "molecular",
    "atomic",
    "nuclear",
];

pub fn tier_name(tag: u8) -> &'static str {
    TIER_NAMES.get(tag as usize).copied().unwrap_or("?")
}

/// Body-kind names, likewise.
pub const KIND_NAMES: [&str; 12] = [
    "super-particle",
    "star",
    "compact object",
    "planet",
    "gas parcel",
    "grain",
    "molecule",
    "atom",
    "nucleus",
    "nucleon",
    "electron",
    "photon",
];

pub fn kind_name(tag: u8) -> &'static str {
    KIND_NAMES.get(tag as usize).copied().unwrap_or("?")
}

impl SolverKind {
    pub fn tag(self) -> u8 {
        self as u8
    }
}
