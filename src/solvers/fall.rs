//! A piece that has come away from a structure, on its way down and where it lies.
//!
//! It goes as one stiff thing: a place, a way it faces, a speed and a turning. What it touches pushes it at the point where it
//! touches, and a push that does not go through the middle of it turns it: that is what topples a trunk whose foot
//! has nothing to hold it.
//!
//! It used to be the swaying frame of `solvers::dynamics` with its roots let go. That frame is exact for deflections small
//! against a member's length, so it could fall and could not turn over; what it hit changed the speed of the
//! whole of it alike, wherever it was hit; and a tree that snapped at the foot was held to have landed in the step it broke.
//!
//! **No branch carries more than it can.** The first twig of a crown to touch the ground does not hold up the
//! trunk behind it: what any contact can push with is what the weakest joint between it and the bulk of the piece
//! bears before it breaks ([`Fragment::bears`]). Past that it gives, and the crown is crushed under the trunk. What gave
//! way stays with the piece, as a branch that has snapped under a trunk does, and lies on the ground
//! ([`Fragment::members`]).

use crate::math::{Mat3, Quat, Vec3};
use crate::morph::NO_SUPPORT;
use crate::neighbourhood::{friction, restitution, Resilience};
use crate::solvers::structure::{drag_on, extract, DynamicStructure, Mechanism};
use crate::state::Body;
use crate::topology::Topology;
use std::collections::HashSet;

/// Speed below which a piece that something holds up is lying still, m/s: a twentieth of a walk.
pub const REST_SPEED: f64 = 0.05;
/// How long it has to have been, seconds. A trunk just beginning to go over is slow too, and gathers speed
/// some e-fold a second.
pub const REST_SECONDS: f64 = 1.0;
/// A log rolls, and nothing here stops it: what the ground takes from a thing rolling over it is not worked out. One that
/// has gone no faster than this, m/s, for this long is taken to lie still. Nothing on its way over goes so slowly for so long.
pub const CREEP_SPEED: f64 = 0.7;
pub const CREEP_SECONDS: f64 = 5.0;
/// The most a piece turns, and the longest it goes, in one step of its own.
const MOST_TURN: f64 = 0.05;
const LONGEST: f64 = 1.0 / 60.0;
/// And the shortest: between touches a turning is exact however long the step.
const SHORTEST: f64 = LONGEST / 8.0;
/// Rounds of the contacts' solving, each by what the others have come to.
const ROUNDS: usize = 24;

const UP: Vec3 = Vec3 { x: 0.0, y: 0.0, z: 1.0 };

/// The face a piece broke from, which it stands on till it slides off.
#[derive(Debug, Clone, Copy)]
struct Face {
    /// The piece's own member whose foot was on it.
    member: u32,
    /// The site of the member it is the end of, in the structure that stands.
    site: u32,
    at: Vec3,
    axis: Vec3,
    radius: f64,
}

/// A structure a piece can come down on, placed where it is in the piece's frame.
pub struct Standing<'a> {
    pub topo: &'a Topology,
    /// Its foot from the foot of the structure the piece came off: nothing for that one itself.
    pub apart: Vec3,
    pub resilience: Resilience,
    /// How warm it is, which is some of how strong it is, K.
    kelvin: f64,
    /// Its members there, with nothing for those that hold nothing.
    placed: Vec<Option<(Vec3, Vec3, f64)>>,
    sites: HashSet<u32>,
}

impl<'a> Standing<'a> {
    pub fn new(topo: &'a Topology, apart: Vec3, kelvin: f64) -> Standing<'a> {
        let shift = apart - foot_of(topo);
        let placed = (0..topo.support.len())
            .map(|j| (topo.joints[j].radius > 0.0 && topo.joints[j].integrity > 0.0).then(|| (topo.base[j] + shift, topo.tip[j] + shift, topo.joints[j].radius)))
            .collect();
        Standing { topo, apart, resilience: Resilience::of(&topo.material), kelvin, placed, sites: topo.site.iter().copied().collect() }
    }
}

/// Where a structure stands, in the frame it is drawn in: the foot of the lowest of what nothing in it holds up.
///
/// Not the frame's own middle: a structure is drawn about its centre of mass, so when a limb is gone, or the whole of it above a
/// stump, everything in that frame has moved. The foot has not.
pub fn foot_of(topo: &Topology) -> Vec3 {
    foot_if_any(topo).unwrap_or(Vec3::ZERO)
}

/// [`foot_of`], where anything stands.
pub fn foot_if_any(topo: &Topology) -> Option<Vec3> {
    let foot = |i: usize| if topo.base[i].z <= topo.tip[i].z { topo.base[i] } else { topo.tip[i] };
    (0..topo.support.len())
        .filter(|&i| topo.support[i] == NO_SUPPORT && topo.joints[i].radius > 0.0)
        .map(foot)
        .min_by(|a, b| a.z.total_cmp(&b.z))
}

/// One piece that has come away.
///
/// Its geometry is kept in its own axes about its centre of mass; `at` and `turn` put it in the frame of the structure
/// it fell from, whose foot ([`foot_of`]) is the middle and whose ground is level through it.
pub struct Fragment {
    pub bodies: Vec<Body>,
    pub topo: Topology,
    pub at: Vec3,
    pub turn: Quat,
    pub vel: Vec3,
    /// Its angular momentum about its centre of mass, kg m^2/s.
    pub spin: Vec3,
    /// Seconds since it came away.
    pub age: f64,
    /// Whether something holds it up.
    pub grounded: bool,
    /// The members it was, in the structure it fell from.
    pub came_from: Vec<u32>,
    mass: f64,
    kelvin: f64,
    /// How high the structure stood that it came off, m.
    stood: f64,
    /// The inverse of its inertia, in its own axes; nothing where it has no width to turn by.
    ease: Mat3,
    /// How easily it turns across its length.
    across: f64,
    radius: f64,
    /// Its place furthest from its middle, in its own axes.
    furthest: Vec3,
    still: f64,
    creeping: f64,
    faces: Vec<Face>,
    /// Its members that were inside others of the structure it came off when it did, by the other's site: a crown's branches cross.
    /// They do not touch till they have been apart.
    within: Option<HashSet<(u32, u32)>>,
    /// The member with the middle of the mass, those that hold it up, and it.
    core: usize,
    stem: Vec<bool>,
}

/// Something a piece touches, or will within the step.
struct Touch {
    arm: Vec3,
    normal: Vec3,
    /// The structure and member it touches, or none for the ground and the face it broke from.
    on: Option<(u32, u32)>,
    ground: bool,
    /// The most it can be pushed with there, N.
    most: f64,
    /// The speed the pair is to part at, at the least.
    part: f64,
    push: f64,
    rub: Vec3,
}

/// What a piece gave to a member it hit.
#[derive(Debug, Clone, Copy)]
pub struct Given {
    pub target: u32,
    pub member: u32,
    pub impulse: Vec3,
    pub force: Vec3,
}

/// What a piece did in a step.
#[derive(Debug, Default)]
pub struct Fell {
    pub contacts: usize,
    /// What it gave to what it hit: which structure, which member, how much in all, N s, and the hardest it pushed, N.
    pub gave: Vec<Given>,
}

type Gave = std::collections::BTreeMap<(u32, u32), (Vec3, Vec3)>;

impl Fragment {
    /// Make a falling piece out of a set of members.
    ///
    /// With the structure as it was swaying, where that is known: it goes from where the sway had it, with
    /// the speed and turning it had.
    pub fn new(bodies: &[Body], topo: &Topology, members: &[u32], swaying: Option<&DynamicStructure>, kelvin: f64) -> Option<Fragment> {
        let foot = foot_of(topo);
        let (mut bodies_, mut piece) = extract(bodies, topo, members)?;
        let n = bodies_.len();
        for b in bodies_.iter_mut() {
            b.vel = Vec3::ZERO;
        }
        if let Some(ds) = swaying {
            let leant = ds.deformed_members();
            let vel = &ds.dynamics.velocity;
            for (k, &old) in members.iter().enumerate() {
                let o = old as usize;
                let (Some(&(t, b)), Some(&(p, q))) = (ds.tip_node.get(o).zip(ds.base_node.get(o)).map(|(t, b)| (*t, *b)).as_ref(), leant.get(o)) else { continue };
                if t == u32::MAX || b == u32::MAX {
                    continue;
                }
                piece.joints[k].at += p - piece.base[k];
                (piece.base[k], piece.tip[k]) = (p, q);
                bodies_[k].pos = (p + q).scale(0.5);
                bodies_[k].vel = (vel[t as usize].t + vel[b as usize].t).scale(0.5);
            }
        }
        let mass: f64 = bodies_.iter().map(|b| b.mass).sum();
        if !(mass > 0.0) {
            return None;
        }
        let mean = |f: &dyn Fn(&Body) -> Vec3| bodies_.iter().fold(Vec3::ZERO, |s, b| s + f(b).scale(b.mass / mass));
        let (com, vel) = (mean(&|b| b.pos), mean(&|b| b.vel));

        // What it broke from: the end of the member that held it, if that one did not come away too.
        let mine: HashSet<u32> = members.iter().copied().collect();
        let mut faces = Vec::new();
        for (k, &old) in members.iter().enumerate() {
            let held = topo.joints[old as usize].parent;
            if piece.support[k] != NO_SUPPORT || held == NO_SUPPORT || mine.contains(&held) || held as usize >= topo.support.len() {
                continue;
            }
            let h = held as usize;
            let axis = (topo.tip[h] - topo.base[h]).unit();
            if topo.joints[h].radius > 0.0 && axis.norm2() > 0.0 {
                faces.push(Face { member: k as u32, site: topo.site[h], at: topo.tip[h] - foot, axis, radius: topo.joints[h].radius });
            }
        }

        let mut spin = Vec3::ZERO;
        let mut inertia = Mat3::zero();
        for (k, b) in bodies_.iter_mut().enumerate() {
            b.pos = b.pos - com;
            spin += b.pos.cross(b.vel - vel).scale(b.mass);
            b.vel = Vec3::ZERO;
            // A point's, and a rod's about its own middle.
            let along = piece.tip[k] - piece.base[k];
            let across = piece.joints[k].radius;
            let r2 = b.pos.norm2() + along.norm2() / 12.0 + 0.25 * across * across;
            let own = |m: Mat3, v: Vec3, w: f64| m.add(v.outer(v).scaled(-w));
            let mut i = Mat3::identity().scaled(r2);
            i = own(i, b.pos, 1.0);
            i = own(i, along, 1.0 / 12.0);
            i = own(i, along.unit(), -0.25 * across * across);
            inertia = inertia.add(i.scaled(b.mass));
        }
        let column = |v: Vec3| inertia.solve(v);
        let ease = match (column(Vec3 { x: 1.0, y: 0.0, z: 0.0 }), column(Vec3 { x: 0.0, y: 1.0, z: 0.0 }), column(UP)) {
            (Some(x), Some(y), Some(z)) => Mat3([[x.x, y.x, z.x], [x.y, y.y, z.y], [x.z, y.z, z.z]]),
            _ => Mat3::zero(),
        };
        let mut radius = 0.0f64;
        for k in 0..n {
            piece.base[k] = piece.base[k] - com;
            piece.tip[k] = piece.tip[k] - com;
            piece.joints[k].at = piece.joints[k].at - com;
            radius = radius.max(piece.base[k].norm().max(piece.tip[k].norm()) + piece.joints[k].radius);
        }

        let furthest = piece.base.iter().chain(&piece.tip).copied().fold(Vec3::ZERO, |m, p| if p.norm2() > m.norm2() { p } else { m });

        // Down from the root, always to what holds up the most, while that is half of it: parts come before what they hold up.
        let mut above: Vec<f64> = bodies_.iter().map(|b| b.mass).collect();
        for k in (0..n).rev() {
            let s = piece.support[k];
            if s != NO_SUPPORT {
                above[s as usize] += above[k];
            }
        }
        let core = (0..n).filter(|&k| above[k] >= 0.5 * mass).min_by(|&a, &b| above[a].total_cmp(&above[b]).then(b.cmp(&a))).unwrap_or(0);
        let mut stem = vec![false; n];
        let mut k = core as u32;
        while k != NO_SUPPORT && !stem[k as usize] {
            stem[k as usize] = true;
            k = piece.support[k as usize];
        }
        Some(Fragment {
            bodies: bodies_,
            topo: piece,
            at: com - foot,
            turn: Quat::IDENTITY,
            vel,
            spin,
            age: 0.0,
            grounded: false,
            came_from: members.to_vec(),
            mass,
            kelvin,
            stood: (0..topo.support.len()).filter(|&i| topo.joints[i].radius > 0.0).map(|i| topo.base[i].z.max(topo.tip[i].z)).fold(foot.z, f64::max) - foot.z,
            ease,
            across: 0.5 * (ease.trace() - furthest.unit().dot(ease.mul_vec(furthest.unit()))),
            radius,
            furthest,
            still: 0.0,
            creeping: 0.0,
            faces,
            within: None,
            core,
            stem,
        })
    }

    pub fn mass(&self) -> f64 {
        self.mass
    }

    /// How fast it turns, rad/s, for the angular momentum it has.
    pub fn turning(&self, spin: Vec3) -> Vec3 {
        self.turn.rotate(self.ease.mul_vec(self.turn.conjugate().rotate(spin)))
    }

    /// How fast it is seen to turn: a twig caught by its rim spins about its own length hundreds of times a second, which
    /// moves nothing of it.
    fn seen_turning(&self) -> f64 {
        let far = self.turn.rotate(self.furthest);
        self.turning(self.spin).cross(far).norm() / far.norm().max(1e-9)
    }

    /// [`Self::turning`] as a matrix, the way it faces now.
    fn eases(&self) -> Mat3 {
        let of = |v: Vec3| self.turning(v);
        let (x, y, z) = (of(Vec3 { x: 1.0, y: 0.0, z: 0.0 }), of(Vec3 { x: 0.0, y: 1.0, z: 0.0 }), of(UP));
        Mat3([[x.x, y.x, z.x], [x.y, y.y, z.y], [x.z, y.z, z.z]])
    }

    pub fn kinetic_energy(&self) -> f64 {
        0.5 * self.mass * self.vel.norm2() + 0.5 * self.spin.dot(self.turning(self.spin))
    }

    /// Whether it lies still, and has for long enough that it is not on the point of going over.
    pub fn at_rest(&self) -> bool {
        self.still >= REST_SECONDS || self.creeping >= CREEP_SECONDS
    }

    /// Where a place in it is, from the foot of what it came off.
    fn place(&self, p: Vec3) -> Vec3 {
        self.at + self.turn.rotate(p)
    }

    /// Where its members are, from the foot of what it came off: each one's two ends, and the same place twice for a part
    /// that is not a member. What was crushed lies on the ground and not in it.
    pub fn members(&self) -> Vec<(Vec3, Vec3)> {
        let lie = |p: Vec3| Vec3 { z: p.z.max(0.0), ..p };
        (0..self.topo.support.len())
            .map(|k| if self.topo.joints[k].radius > 0.0 { (lie(self.place(self.topo.base[k])), lie(self.place(self.topo.tip[k]))) } else { (Vec3::ZERO, Vec3::ZERO) })
            .collect()
    }

    /// Its leaves where they are, no more than a whole plant's `most`.
    pub fn leaves(&self, foliage: &crate::dna::Foliage, most: usize) -> Vec<crate::dna::Leaf> {
        let wood = (0..self.topo.support.len()).filter(|&k| self.topo.joints[k].radius > 0.0);
        let lie = |p: Vec3| {
            let p = self.place(p);
            Vec3 { z: p.z.max(0.0), ..p }
        };
        let mut out = foliage.on(wood.map(|k| (self.topo.site[k], self.topo.base[k], self.topo.tip[k])), most);
        for l in &mut out {
            (l.base, l.tip) = (lie(l.base), lie(l.tip));
        }
        out
    }

    /// The piece as it lies, for a node to be made of: its parts about where it is, the way they lie, each joined to what held it.
    ///
    /// A member is a bar as long as it and with as much wood across it. What is not one, the leaves a twig carries, goes with
    /// what carries it.
    pub fn parts(&self) -> crate::assembly::Assembly {
        use crate::assembly::{Assembly, Join, UNJOINED};
        let n = self.bodies.len();
        let mut mass: Vec<f64> = self.bodies.iter().map(|b| b.mass).collect();
        let wood = |k: usize| self.topo.joints[k].radius > 0.0 && self.topo.base[k] != self.topo.tip[k];
        for k in (0..n).rev().filter(|&k| !wood(k)) {
            let to = match self.topo.support[k] {
                NO_SUPPORT => (0..n).find(|&j| wood(j)),
                s => Some(s as usize),
            };
            if let Some(to) = to {
                mass[to] += mass[k];
            }
        }
        let mut index = vec![UNJOINED; n];
        let (mut parts, mut joins) = (Vec::new(), Vec::new());
        for (k, (a, b)) in self.members().into_iter().enumerate().filter(|(k, _)| wood(*k)) {
            let (along, j) = (b - a, &self.topo.joints[k]);
            let half = 0.5 * j.area().sqrt();
            let mut part = Body::solid((a + b).scale(0.5) - self.at, Vec3 { x: half, y: half, z: 0.5 * along.norm() }, mass[k], self.bodies[k].substance, self.topo.site[k]);
            part.orientation = Quat::between(UP, along);
            index[k] = parts.len() as u16;
            joins.push(match self.topo.support[k] {
                NO_SUPPORT => Join::NONE,
                s => Join::new(index[s as usize], j.bond, j.area()),
            });
            parts.push(part);
        }
        Assembly::new(parts, joins)
    }

    /// The lowest point of it, above the ground of what it came off.
    pub fn lowest(&self) -> f64 {
        self.members().iter().filter(|(a, b)| a != b).map(|(a, b)| a.z.min(b.z)).fold(f64::INFINITY, f64::min)
    }

    /// Go on for `dt` under a pull `g`, in the wind there is, onto what stands there.
    ///
    /// Of `weather` only what flows is felt. Air that goes with the piece does not push it, so the push is by how the two go
    /// against one another at each member.
    pub fn step(&mut self, g: Vec3, weather: &[Mechanism], standing: &[Standing], dt: f64) -> Fell {
        let mut out = Fell::default();
        let mut left = dt;
        let mut gave: Gave = Default::default();
        while left > 1e-12 {
            let rate = self.seen_turning();
            let h = left.min(if rate > 0.0 { (MOST_TURN / rate).clamp(SHORTEST, LONGEST) } else { LONGEST });
            self.go(g, weather, standing, h, &mut gave, &mut out.contacts);
            left -= h;
        }
        out.gave = gave.into_iter().map(|((target, member), (impulse, force))| Given { target, member, impulse, force }).collect();
        out
    }

    fn go(&mut self, g: Vec3, weather: &[Mechanism], standing: &[Standing], h: f64, gave: &mut Gave, contacts: &mut usize) {
        self.age += h;
        self.vel += g.scale(h);
        self.blown(weather, h);
        let mut touches = self.touching(standing, g.norm() * h, h);
        *contacts += touches.len();

        // By turns: each contact is brought to part no slower than it must, by what the others have come to.
        let mine = Resilience::of(&self.topo.material);
        // On the ground a tree grows in, which is loose, what slides drags the grains out from among each other, and
        // those are held by their pockets and not by rubbing.
        let on_wood = friction(&mine, &mine);
        let on_ground = crate::erode::pocket_friction(crate::sampler::RANDOM_LOOSE_PACKING).max(on_wood);
        let ease = self.eases();
        let gives = |arm: Vec3, d: Vec3| {
            let turn = ease.mul_vec(arm.cross(d));
            (turn, 1.0 / (1.0 / self.mass + turn.cross(arm).dot(d)))
        };
        let along: Vec<(Vec3, f64)> = touches.iter().map(|t| gives(t.arm, t.normal)).collect();
        let (mut vel, mut rate) = (self.vel, ease.mul_vec(self.spin));
        let mut couple = Vec3::ZERO;
        for _ in 0..ROUNDS {
            let mut most = 0.0f64;
            for (t, &(turn, bears)) in touches.iter_mut().zip(&along) {
                let was = t.push;
                t.push = (was + (t.part - (vel + rate.cross(t.arm)).dot(t.normal)) * bears).clamp(0.0, t.most * h);
                let j = t.push - was;
                vel += t.normal.scale(j / self.mass);
                rate += turn.scale(j);
                couple += t.arm.cross(t.normal).scale(j);
                most = most.max(j.abs());

                let going = vel + rate.cross(t.arm);
                let slide = going - t.normal.scale(going.dot(t.normal));
                let speed = slide.norm();
                if speed > 1e-9 {
                    let d = slide.scale(1.0 / speed);
                    let mut rub = t.rub - d.scale(speed * gives(t.arm, d).1);
                    let limit = if t.ground { on_ground } else { on_wood } * t.push;
                    if rub.norm() > limit {
                        rub = rub.unit().scale(limit);
                    }
                    let j = rub - t.rub;
                    t.rub = rub;
                    vel += j.scale(1.0 / self.mass);
                    rate += ease.mul_vec(t.arm.cross(j));
                    couple += t.arm.cross(j);
                }
            }
            if most <= 1e-6 * self.mass {
                break;
            }
        }
        self.vel = vel;
        self.spin += couple;
        self.grounded = touches.iter().any(|t| t.push > 0.0);
        let mut now: std::collections::BTreeMap<(u32, u32), Vec3> = Default::default();
        for t in touches.iter().filter(|t| t.push > 0.0) {
            if let Some(on) = t.on {
                *now.entry(on).or_insert(Vec3::ZERO) += (t.normal.scale(t.push) + t.rub).scale(-1.0);
            }
        }
        for (on, j) in now {
            let had = gave.entry(on).or_insert((Vec3::ZERO, Vec3::ZERO));
            had.0 += j;
            if j.norm() > had.1.norm() * h {
                had.1 = j.scale(1.0 / h);
            }
        }

        self.at += self.vel.scale(h);
        self.turn_on(h);
        let speed = (2.0 * self.kinetic_energy() / self.mass).sqrt();
        self.still = if self.grounded && speed < REST_SPEED { self.still + h } else { 0.0 };
        self.creeping = if self.grounded && speed < CREEP_SPEED { self.creeping + h } else { 0.0 };
    }

    /// Turn by itself for `h`.
    ///
    /// In two parts, each of which is exact for a rod: the whole of it goes round the way its angular momentum points at the
    /// rate it would if it were as hard to turn every way as across its length, and what it has over that is about its
    /// length. A twig turns a thousand times more easily about its own length than across, and by the turning
    /// at the step's beginning the one ran over into the other, to a billion turns a second.
    fn turn_on(&mut self, h: f64) {
        let over = |f: &Fragment| f.turning(f.spin) - f.spin.scale(f.across);
        let had = self.spin.dot(self.turning(self.spin));
        self.turn = Quat::from_rate(over(self), 0.5 * h).then(self.turn);
        self.turn = Quat::from_rate(self.spin.scale(self.across), h).then(self.turn);
        self.turn = Quat::from_rate(over(self), 0.5 * h).then(self.turn).unit();
        // Turning by itself changes nothing of how fast it goes, and what is not a rod is not to gain by the parts' error.
        let has = self.spin.dot(self.turning(self.spin));
        if has > had {
            self.spin = self.spin.scale((had / has).sqrt());
        }
    }

    /// The wind on each member, by how the two go against one another, to the end of the step: a twig is carried along within
    /// a fraction of one, and pushed by the speeds at its beginning it would be thrown back and forth.
    ///
    /// The wind is what it is at the top of what stood there, and less below by the log-law ([`crate::ocean`]) over a ground
    /// whose roughness is what stands on it. Blowing as hard along the ground, it pushed a tree that lay there
    /// before it for as long as it blew, at 30 m/s.
    fn blown(&mut self, weather: &[Mechanism], h: f64) {
        for m in weather {
            let Mechanism::FlowDrag { velocity, fluid_density, drag_coefficient } = *m else { continue };
            let rate = self.turning(self.spin);
            let (mut f, mut couple, mut hold) = (Vec3::ZERO, Vec3::ZERO, 0.0);
            for k in 0..self.bodies.len() {
                let along = self.turn.rotate(self.topo.tip[k] - self.topo.base[k]);
                let arm = self.turn.rotate(self.bodies[k].pos);
                let past = velocity.scale(self.slowed(self.at.z + arm.z)) - self.vel - rate.cross(arm);
                let push = drag_on(along, self.topo.joints[k].radius, past, fluid_density, drag_coefficient);
                f += push;
                couple += arm.cross(push);
                hold += 2.0 * push.norm() / past.norm().max(1e-9);
            }
            let eased = h / (1.0 + h * hold / self.mass);
            self.vel += f.scale(eased / self.mass);
            self.spin += couple.scale(eased);
        }
    }

    /// How much of the wind there is at a height above the ground.
    fn slowed(&self, z: f64) -> f64 {
        let rough = self.stood * crate::ocean::ROUGHNESS_PER_HEIGHT;
        if z <= 0.0 || rough <= 0.0 {
            return 0.0;
        }
        ((1.0 + z / rough).ln() / (1.0 + 1.0 / crate::ocean::ROUGHNESS_PER_HEIGHT).ln()).min(1.0)
    }

    /// Everything it touches, or would before the step is out.
    fn touching(&mut self, standing: &[Standing], falls: f64, h: f64) -> Vec<Touch> {
        let n = self.topo.support.len();
        let rate = self.turning(self.spin);
        let placed: Vec<Option<(Vec3, Vec3, f64)>> = (0..n)
            .map(|k| (self.topo.joints[k].radius > 0.0).then(|| (self.place(self.topo.base[k]), self.place(self.topo.tip[k]), self.topo.joints[k].radius)))
            .collect();
        let mine = Resilience::of(&self.topo.material);
        let first = self.within.is_none();
        let mut within = self.within.take().unwrap_or_default();
        let mut out: Vec<Touch> = Vec::new();
        let add = |out: &mut Vec<Touch>, member: usize, p: Vec3, normal: Vec3, gap: f64, theirs: &Resilience, on: Option<(u32, u32)>, ground: bool, bears: f64| {
            let arm = p - self.at;
            let closing = -(self.vel + rate.cross(arm)).dot(normal);
            let reach = gap.max(0.0) / h;
            if closing <= reach {
                return;
            }
            // Resting on something is not hitting it: what a step's fall brings is not sent back.
            let part = if closing > 2.0 * falls { (restitution(&mine, theirs, closing) * closing).max(-reach) } else { -reach };
            let most = bears.min(self.bears(member, p, normal));
            out.push(Touch { arm, normal, on, ground, most, part, push: 0.0, rub: Vec3::ZERO });
        };

        // The ground, under the ends of its members. An end is flat, so it is the lowest of its rim that touches; one that stands
        // on the whole of its end stands on four places round it.
        for (k, m) in placed.iter().enumerate() {
            let Some((a, b, r)) = *m else { continue };
            let along = (b - a).unit();
            let rim = |centre: Vec3| {
                let down = along.scale(along.z) - UP;
                centre + if down.norm() > 1e-6 { down.unit().scale(r) } else { Vec3::ZERO }
            };
            let free = self.topo.support[k] == NO_SUPPORT;
            let mut under = vec![rim(b)];
            if free {
                under.push(rim(a));
                under.extend(self.round(k).map(|p| self.place(p)));
            }
            for p in under {
                add(&mut out, k, p, UP, p.z, &mine, None, true, f64::INFINITY);
            }
        }

        // The face it broke from, while what that is the end of still stands.
        for f in &self.faces {
            if !standing.first().is_some_and(|s| s.sites.contains(&f.site)) {
                continue;
            }
            for p in self.round(f.member as usize).map(|p| self.place(p)) {
                let up = (p - f.at).dot(f.axis);
                let aside = (p - f.at - f.axis.scale(up)).norm();
                if aside <= f.radius * 1.01 && up > -f.radius {
                    add(&mut out, f.member as usize, p, f.axis, up, &mine, None, false, f64::INFINITY);
                }
            }
        }

        // What stands round it.
        let goes = (self.vel.norm() + self.seen_turning() * self.radius) * h;
        for (t, s) in standing.iter().enumerate() {
            let near: Vec<(usize, Vec3, Vec3, f64)> = s
                .placed
                .iter()
                .enumerate()
                .filter_map(|(j, m)| m.map(|(a, b, r)| (j, a, b, r)))
                .filter(|(_, a, b, r)| ((*a + *b).scale(0.5) - self.at).norm() <= self.radius + goes + r + 0.5 * (*b - *a).norm())
                .collect();
            for (k, m) in placed.iter().enumerate() {
                let Some((a0, a1, ra)) = *m else { continue };
                let (mid, half) = ((a0 + a1).scale(0.5), 0.5 * (a1 - a0).norm());
                for &(j, b0, b1, rb) in &near {
                    let reach = ra + rb + half + 0.5 * (b1 - b0).norm() + goes;
                    if (mid - (b0 + b1).scale(0.5)).norm2() > reach * reach {
                        continue;
                    }
                    let (u, v) = closest(a0, a1, b0, b1);
                    let (pa, pb) = (a0 + (a1 - a0).scale(u), b0 + (b1 - b0).scale(v));
                    let d = (pa - pb).norm();
                    let gap = d - ra - rb;
                    if t == 0 {
                        let pair = (k as u32, s.topo.site[j]);
                        if gap >= 0.0 {
                            within.remove(&pair);
                        } else if first {
                            within.insert(pair);
                        }
                        if within.contains(&pair) {
                            continue;
                        }
                    }
                    if gap > goes || d <= 0.0 {
                        continue;
                    }
                    let normal = (pa - pb).scale(1.0 / d);
                    // As its analysis will have it, which takes what acts on a member at the middle of it.
                    let bears = weakest(s.topo, held_by(s.topo, j), s.kelvin, (s.topo.base[j] + s.topo.tip[j]).scale(0.5), normal);
                    add(&mut out, k, pb + normal.scale(rb), normal, gap, &s.resilience, Some((t as u32, j as u32)), false, bears);
                }
            }
        }
        self.within = Some(within);
        out
    }

    /// Four places round the foot of a member, in its own axes.
    fn round(&self, k: usize) -> impl Iterator<Item = Vec3> {
        let along = (self.topo.tip[k] - self.topo.base[k]).unit();
        let aside = if along.x.abs() < 0.8 { Vec3 { x: 1.0, y: 0.0, z: 0.0 } } else { Vec3 { x: 0.0, y: 1.0, z: 0.0 } };
        let u = along.cross(aside).unit();
        let v = along.cross(u);
        let (at, r) = (self.topo.base[k], self.topo.joints[k].radius);
        [u, v, -u, -v].into_iter().map(move |d| at + d.scale(r))
    }

    /// The most a push along `normal` at `p` on a member can be before a joint between there and the bulk of the piece
    /// goes, N.
    fn bears(&self, member: usize, p: Vec3, normal: Vec3) -> f64 {
        let back = self.turn.conjugate();
        let (p, normal) = (back.rotate(p - self.at), back.rotate(normal));
        // From the member to the stem that carries the middle, and along that to the middle.
        let mut path = Vec::new();
        let mut k = member;
        while !self.stem[k] {
            path.push(k);
            match self.topo.support[k] {
                NO_SUPPORT => break,
                s => k = s as usize,
            }
        }
        let mut c = self.core;
        while self.stem[k] && c != k {
            path.push(c);
            match self.topo.support[c] {
                NO_SUPPORT => break,
                s => c = s as usize,
            }
        }
        weakest(&self.topo, path.into_iter(), self.kelvin, p, normal)
    }
}

/// A member, what holds it, and so on to the ground.
fn held_by(topo: &Topology, j: usize) -> impl Iterator<Item = usize> + '_ {
    std::iter::successors(Some(j), move |&k| match topo.support[k] {
        NO_SUPPORT => None,
        s if (s as usize) < k => Some(s as usize),
        _ => None,
    })
}

/// The push along `normal` at `p` that the weakest of these joints bears: by what bending, pressing and buckling do to it, as
/// the analysis of a structure that stands has them.
fn weakest(topo: &Topology, joints: impl Iterator<Item = usize>, kelvin: f64, p: Vec3, normal: Vec3) -> f64 {
    let mut most = f64::INFINITY;
    for k in joints {
        let j = &topo.joints[k];
        if j.radius <= 0.0 {
            continue;
        }
        let along = topo.tip[k] - topo.base[k];
        let long = along.norm();
        let axial = if long > 0.0 { normal.dot(along).abs() / long } else { 0.0 };
        let strength = topo.joint_material(k).strength_of(j.radius, kelvin) * j.integrity;
        most = most.min(strength / ((p - j.at).cross(normal).norm() / j.section_modulus() + axial / j.area()));
        if axial > 0.0 && long > 0.0 {
            let inertia = std::f64::consts::PI * j.radius.powi(4) / 4.0;
            most = most.min(std::f64::consts::PI.powi(2) * topo.material.stiffness * inertia / (0.85 * long).powi(2) / axial);
        }
    }
    most
}

/// How far along each of two segments they come nearest.
fn closest(a0: Vec3, a1: Vec3, b0: Vec3, b1: Vec3) -> (f64, f64) {
    let (u, v, w) = (a1 - a0, b1 - b0, a0 - b0);
    let (a, b, c) = (u.dot(u), u.dot(v), v.dot(v));
    let (d, e) = (u.dot(w), v.dot(w));
    let along_b = |s: f64| if c > 0.0 { ((b * s + e) / c).clamp(0.0, 1.0) } else { 0.0 };
    let along_a = |t: f64| if a > 0.0 { ((b * t - d) / a).clamp(0.0, 1.0) } else { 0.0 };
    let denom = a * c - b * b;
    let s = if denom > 1e-12 * a * c { ((b * e - c * d) / denom).clamp(0.0, 1.0) } else { 0.0 };
    let t = along_b(s);
    (along_a(t), t)
}
