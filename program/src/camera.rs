//! Where a world is looked at from.
//!
//! The camera is linked to a node, the owner's decision in Phase 5: its place
//! and facing are kept in that node's own axes in `f64`, so it goes round with
//! the ground it is over, and it is handed from node to node as it moves, so
//! that a millimetre over a pebble and a light year over a galaxy are both
//! numbers of the size of the thing being looked at.
//!
//! Its own axes are `x` to the right, `y` up and `-z` the way it looks.

use phys::ids::PathKey;
use phys::math::{v3, Quat, Vec3};
use phys::view::{Described, Place};

use crate::client::Known;

/// Handed to a node when closer to its middle than this many of its radii, and
/// kept by it until further than [`LEAVES`].
const ENTERS: f64 = 2.0;
pub(crate) const LEAVES: f64 = 4.0;

/// Seconds a flight to a thing takes.
const FLIGHT: f64 = 0.9;

/// A thing that can be gone to: a node, or a body in one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Thing {
    pub node: PathKey,
    /// The slot of the body, or `None` for the node itself.
    pub slot: Option<u32>,
}

impl Thing {
    /// Where it is and how big, in the last scene's frame, now.
    pub fn place(&self, known: &Known) -> Option<(Vec3, f64)> {
        if !known.has(self.node) {
            return None;
        }
        let h = known.get(self.node)?;
        let Some(slot) = self.slot else { return Some((h.place.at, h.facts.radius)) };
        // It may have become a node since.
        if let Some(c) = known.child_in(self.node, slot).and_then(|c| known.get(c)) {
            return Some((c.place.at, c.facts.radius));
        }
        let s = &h.specks[h.speck_in(slot)?];
        let p = s.at(h.carry(known.instant));
        let r = h.facts.radius;
        let at = v3(p[0] as f64, p[1] as f64, p[2] as f64).scale(r);
        Some((h.place.at + h.place.turn.rotate(at), s.radius as f64 * r))
    }
}

#[derive(Debug, Clone, Copy)]
struct Flight {
    /// How far along, 0 to 1.
    t: f64,
    from: f64,
    to: f64,
}

#[derive(Debug, Clone)]
pub struct Camera {
    pub anchor: PathKey,
    /// Metres from the anchor's centre, in its own axes.
    pub at: Vec3,
    /// From the camera's axes into the anchor's.
    pub turn: Quat,
    /// Field of view top to bottom, radians.
    pub fov: f64,
    /// What it is going along with, and where that was in the anchor's axes
    /// when last looked at.
    pub with: Option<Thing>,
    was: Option<Vec3>,
    flight: Option<Flight>,
    /// Where it stands from its anchor and from everything that is in, for when
    /// the anchor is folded away.
    from: Vec<(PathKey, Vec3, Quat)>,
}

/// A turn whose `-z` is `look` and whose `y` is as near `up` as it can be.
pub fn facing(look: Vec3, up: Vec3) -> Quat {
    let back = Vec3::ZERO - look.unit();
    let mut right = up.cross(back);
    if right.norm() < 1e-9 {
        // Straight up or down: any right will do, and this one is always there.
        right = if back.x.abs() < 0.9 { v3(1.0, 0.0, 0.0).cross(back) } else { v3(0.0, 1.0, 0.0).cross(back) };
    }
    let right = right.unit();
    let up = back.cross(right);
    // The matrix with those columns, as a quaternion.
    let (m00, m11, m22) = (right.x, up.y, back.z);
    let t = m00 + m11 + m22;
    let q = if t > 0.0 {
        let s = (t + 1.0).sqrt() * 2.0;
        Quat { w: 0.25 * s, v: v3((up.z - back.y) / s, (back.x - right.z) / s, (right.y - up.x) / s) }
    } else if m00 > m11 && m00 > m22 {
        let s = (1.0 + m00 - m11 - m22).sqrt() * 2.0;
        Quat { w: (up.z - back.y) / s, v: v3(0.25 * s, (up.x + right.y) / s, (back.x + right.z) / s) }
    } else if m11 > m22 {
        let s = (1.0 + m11 - m00 - m22).sqrt() * 2.0;
        Quat { w: (back.x - right.z) / s, v: v3((up.x + right.y) / s, 0.25 * s, (back.y + up.z) / s) }
    } else {
        let s = (1.0 + m22 - m00 - m11).sqrt() * 2.0;
        Quat { w: (right.y - up.x) / s, v: v3((back.x + right.z) / s, (back.y + up.z) / s, 0.25 * s) }
    };
    q.unit()
}

impl Camera {
    pub fn new(anchor: PathKey, at: Vec3, look: Vec3, up: Vec3) -> Camera {
        Camera { anchor, at, turn: facing(look, up), fov: 1.0, with: None, was: None, flight: None, from: Vec::new() }
    }

    pub fn forward(&self) -> Vec3 {
        self.turn.rotate(v3(0.0, 0.0, -1.0))
    }

    /// Where it is and how it faces in the last scene's frame.
    pub fn pose(&self, known: &Known) -> Option<Place> {
        if let Some((_, stand)) = known.stand {
            return Some(stand);
        }
        if known.frame() == Some(self.anchor) {
            return Some(Place { at: self.at, turn: self.turn });
        }
        if !known.has(self.anchor) {
            return None;
        }
        let p = known.get(self.anchor)?.place;
        Some(Place { at: p.at + p.turn.rotate(self.at), turn: p.turn.then(self.turn).unit() })
    }

    /// Stand in the same place, said from another node of the scene.
    pub fn link(&mut self, known: &Known, to: PathKey) {
        if to == self.anchor {
            return;
        }
        let (Some(pose), Some(h)) = (self.pose(known), known.get(to)) else { return };
        let into = h.place.turn.conjugate();
        self.at = into.rotate(pose.at - h.place.at);
        self.turn = into.then(pose.turn).unit();
        self.anchor = to;
        self.was = None;
    }

    /// Before a scene is taken in: write down where the camera stands from
    /// everything it is in.
    pub fn before(&mut self, known: &Known) {
        let Some(pose) = self.pose(known) else { return };
        self.from.clear();
        let mut key = self.anchor;
        while let Some(h) = known.get(key) {
            if known.has(key) {
                let into = h.place.turn.conjugate();
                self.from.push((key, into.rotate(pose.at - h.place.at), into.then(pose.turn).unit()));
            }
            if h.facts.parent == key {
                break;
            }
            key = h.facts.parent;
        }
    }

    /// After a scene: hold on to something that is still there, and to the
    /// smallest thing that is close.
    pub fn after(&mut self, known: &Known) {
        if !known.has(self.anchor) {
            let stand = self.from.iter().find(|(k, ..)| known.has(*k)).copied();
            match (stand, known.frame()) {
                (Some((k, at, turn)), _) => (self.anchor, self.at, self.turn) = (k, at, turn),
                // Nothing it knew is left. Whatever is there is stood back from.
                (None, Some(f)) => {
                    let r = known.get(f).map(|h| h.facts.radius).unwrap_or(1.0);
                    *self = Camera { fov: self.fov, ..Camera::new(f, v3(0.0, -3.0 * r, 0.0), v3(0.0, 1.0, 0.0), v3(0.0, 0.0, 1.0)) };
                }
                (None, None) => return,
            }
            self.was = None;
        }
        let Some(pose) = self.pose(known) else { return };
        let holds = |h: &crate::client::Held| {
            // A thing described by a shell round something else is not a place.
            !matches!(h.described, Some(Described::Sheet(_) | Described::Sea(_) | Described::Air(_) | Described::Disc(_))) && h.facts.radius > 0.0
        };
        let near = |h: &crate::client::Held| (pose.at - h.place.at).norm() / h.facts.radius;
        let here = known.get(self.anchor).filter(|h| holds(h) && near(h) < LEAVES);
        let smallest = known
            .iter()
            .filter(|(_, h)| holds(h) && near(h) < ENTERS)
            .min_by(|a, b| a.1.facts.radius.total_cmp(&b.1.facts.radius));
        let to = match (here, smallest) {
            (Some(h), Some((k, s))) if s.facts.radius < h.facts.radius => Some(*k),
            (Some(_), _) => None,
            (None, Some((k, _))) => Some(*k),
            // Far from everything: whatever holds the rest.
            (None, None) => known.iter().filter(|(_, h)| holds(h)).max_by(|a, b| a.1.facts.radius.total_cmp(&b.1.facts.radius)).map(|(k, _)| *k),
        };
        if let Some(k) = to {
            self.link(known, k);
        }
    }

    /// Which way is up here, in the anchor's axes, where anything says: against
    /// the field the anchor sits in, or away from the ground of a world nearby.
    pub fn up(&self, known: &Known) -> Option<Vec3> {
        let pose = self.pose(known)?;
        let into = known.get(self.anchor)?.place.turn.conjugate();
        let world = known
            .iter()
            .filter(|(_, h)| h.ground().is_some_and(|g| g.face == phys::recipe::WHOLE_BALL))
            .map(|(_, h)| (pose.at - h.place.at, h.facts.radius))
            .find(|(d, r)| d.norm() < 1.5 * r);
        if let Some((d, _)) = world {
            return Some(into.rotate(d.unit()));
        }
        let f = known.get(self.anchor)?.facts.field;
        let f = v3(f[0] as f64, f[1] as f64, f[2] as f64);
        (f.norm() > 0.0).then(|| Vec3::ZERO - f.unit())
    }

    /// Turn the head by so many radians right and up.
    pub fn look(&mut self, right: f64, up: f64, sky: Option<Vec3>) {
        self.flight = None;
        let axis = sky.unwrap_or_else(|| self.turn.rotate(v3(0.0, 1.0, 0.0)));
        self.turn = Quat::from_axis_angle(axis, -right).then(self.turn);
        let mut pitch = up;
        if let Some(sky) = sky {
            // Never over the top: past straight up the ground is overhead.
            let now = self.forward().dot(sky).clamp(-1.0, 1.0).asin();
            pitch = (now + up).clamp(-1.55, 1.55) - now;
        }
        self.turn = self.turn.then(Quat::from_axis_angle(v3(1.0, 0.0, 0.0), pitch)).unit();
    }

    /// Go round `pivot` (in the anchor's axes) by so many radians.
    pub fn orbit(&mut self, pivot: Vec3, right: f64, up: f64, sky: Option<Vec3>) {
        self.flight = None;
        let axis = sky.unwrap_or_else(|| self.turn.rotate(v3(0.0, 1.0, 0.0)));
        let mut tilt = -up;
        if let Some(sky) = sky {
            let now = (self.at - pivot).unit().dot(sky).clamp(-1.0, 1.0).asin();
            tilt = -((now + up).clamp(-1.5, 1.5) - now);
        }
        let q = Quat::from_axis_angle(axis, -right).then(Quat::from_axis_angle(self.turn.rotate(v3(1.0, 0.0, 0.0)), tilt));
        self.at = pivot + q.rotate(self.at - pivot);
        self.turn = q.then(self.turn).unit();
    }

    /// Move along its own axes: right, up, forward, in metres.
    pub fn fly(&mut self, by: Vec3) {
        if by != Vec3::ZERO {
            self.flight = None;
            self.at += self.turn.rotate(v3(by.x, by.y, -by.z));
        }
    }

    /// Bring the horizon level again, a little at a time.
    pub fn level(&mut self, sky: Option<Vec3>, dt: f64) {
        let Some(sky) = sky else { return };
        let f = self.forward();
        if f.dot(sky).abs() > 0.995 {
            return;
        }
        let right = self.turn.rotate(v3(1.0, 0.0, 0.0));
        let up = self.turn.rotate(v3(0.0, 1.0, 0.0));
        let roll = right.dot(sky).atan2(up.dot(sky));
        let by = roll * (1.0 - (-6.0 * dt).exp());
        self.turn = Quat::from_axis_angle(f, by).then(self.turn).unit();
    }

    /// Go to a thing, stop `radii` of it away, and go along with it from there.
    pub fn go_to(&mut self, known: &Known, thing: Thing, radii: f64) {
        let (Some((at, r)), Some(pose)) = (thing.place(known), self.pose(known)) else { return };
        self.with = Some(thing);
        self.was = None;
        let d = (pose.at - at).norm().max(1e-300);
        self.flight = Some(Flight { t: 0.0, from: d, to: (radii * r).max(1e-300) });
    }

    pub fn is_flying(&self) -> bool {
        self.flight.is_some()
    }

    /// Follow what it is with, and get on with a flight to it.
    pub fn step(&mut self, known: &Known, dt: f64) {
        let Some(thing) = self.with else { return };
        let (Some((at, _)), Some(anchor)) = (thing.place(known), known.get(self.anchor)) else {
            // It has gone, or is not in this scene.
            self.was = None;
            return;
        };
        let into = anchor.place.turn.conjugate();
        let at = into.rotate(at - anchor.place.at);
        if let Some(was) = self.was {
            self.at += at - was;
        }
        self.was = Some(at);
        if let Some(mut f) = self.flight.take() {
            f.t = (f.t + dt / FLIGHT).min(1.0);
            let s = f.t * f.t * (3.0 - 2.0 * f.t);
            let d = (f.from.ln() + (f.to.ln() - f.from.ln()) * s).exp();
            let away = (self.at - at).unit();
            let away = if away.norm() > 0.5 { away } else { Vec3::ZERO - self.forward() };
            self.at = at + away.scale(d);
            // Bring it to the middle: a share of the turn that is left.
            let f0 = self.forward();
            let f1 = Vec3::ZERO - away;
            let axis = f0.cross(f1);
            if axis.norm() > 1e-12 {
                let angle = axis.norm().atan2(f0.dot(f1));
                let share = if f.t >= 1.0 { 1.0 } else { (6.0 * dt / FLIGHT).min(1.0) };
                self.turn = Quat::from_axis_angle(axis.unit(), angle * share).then(self.turn).unit();
            }
            if f.t < 1.0 {
                self.flight = Some(f);
            }
        }
    }
}
