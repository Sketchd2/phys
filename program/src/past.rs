//! How things were, and which of it a camera sees by the light that has reached it.
//!
//! What a viewer holds is how a world is ([`Known`]). Nobody in it could see that:
//! the light of a thing takes its distance over `c` to arrive, and shows it where
//! it was and as it was when the light left. [`Known::by_light`] is that, worked
//! out from what the viewer has been told so far, as another [`Known`], so that
//! there is one way to draw and both are drawn by it.
//!
//! # What is kept
//!
//! Each node has moments written down: where it was in what held it, how it went,
//! what it was like and what was in it. One is written when the thing has left
//! where the last says it would be, or become something else, and not otherwise, so
//! a planet on its orbit costs a few an hour. As they get old they are thinned, to
//! no closer together than a thirtieth of their age. Between two, what a thing was
//! like is what the earlier says, so **a change is never seen before its light could
//! have come, and at most a thirtieth of the delay after**.
//!
//! # Before the first
//!
//! A viewer has nothing from before it came, and light from a galaxy left before
//! its world was begun. A thing is then taken back along its own line at its own
//! speed. For whatever goes round something that is a good answer: the bend it
//! leaves out is of the order of its speed over `c`, squared.
//!
//! # The camera moves
//!
//! It goes with what it is linked to. In the frame of the root an Earth's own
//! ground is seen 30 km/s behind itself, and that is made up for by the camera
//! going at 30 km/s through the light (aberration), to nothing. So where the light
//! left is taken from the root's frame into the camera's, by special relativity.
//! How fast it is *flown* does not count: that is not a speed anything could have.
//!
//! # What it is not
//!
//! Space is flat in it. Light goes straight past a mass, at `c`, and arrives with
//! the colour and strength it left with (`docs/PLAY.md`, Phase 7).

use std::collections::HashMap;
use std::rc::Rc;

use phys::ids::PathKey;
use phys::math::{v3, Quat, Vec3};
use phys::units::C;
use phys::view::{Going, NodeFacts, Place};

use crate::client::{Contents, Held, Known};

/// Moments are kept no closer than their age over this.
const FINE: f64 = 32.0;

/// A thing has left where it was said to be going when it is this much of its own
/// radius away from there, or has turned this far from it, radians.
const ASTRAY: f64 = 0.01;

/// A node at an instant, in the axes of what held it.
#[derive(Debug, Clone)]
pub struct Moment {
    pub t: f64,
    /// Itself, where it was in nothing the viewer knew.
    pub parent: PathKey,
    pub at: Vec3,
    pub turn: Quat,
    pub vel: Vec3,
    pub turning: Vec3,
    pub facts: Rc<NodeFacts>,
    pub contents: Rc<Contents>,
}

/// A node so far.
#[derive(Debug, Clone, Default)]
pub struct Past {
    kept: Vec<Moment>,
    /// As it is.
    last: Option<Moment>,
}

/// A node as it was.
struct Was<'a> {
    parent: PathKey,
    /// From where it was in its parent's axes then to where it is in them now.
    /// Between two moments this is worked out as a difference, so that what has not
    /// moved is not said to have by the last digit of a planet's orbit.
    moved: Vec3,
    turn: Quat,
    vel: Vec3,
    turning: Vec3,
    facts: &'a Rc<NodeFacts>,
    contents: &'a Rc<Contents>,
}

fn empty(c: &Contents) -> bool {
    c.specks.is_empty() && c.described.is_none()
}

/// Whether two numbers are more than a hundredth apart.
fn differ(a: f64, b: f64) -> bool {
    (a - b).abs() > 0.01 * a.abs().max(b.abs())
}

impl Past {
    pub fn moments(&self) -> &[Moment] {
        &self.kept
    }

    /// Take in how it is now, and keep no more than about `most` bytes.
    pub fn push(&mut self, m: Moment, most: usize) {
        let Some(last) = &mut self.last else {
            self.kept.push(m.clone());
            self.last = Some(m);
            return;
        };
        if !Rc::ptr_eq(&last.contents, &m.contents) {
            // Told more finely what was there already is not a change in it, and is
            // what was there all along.
            let same = |c: &Contents, f: &NodeFacts| f.epoch == m.facts.epoch && f.body_count == m.facts.body_count && f.radius == m.facts.radius && (c.first, c.stride) != (m.contents.first, m.contents.stride);
            for k in self.kept.iter_mut().rev().chain([&mut *last]) {
                if empty(&k.contents) || same(&k.contents, &k.facts) {
                    k.facts = Rc::new(NodeFacts { radius: m.facts.radius, body_count: m.facts.body_count, epoch: m.facts.epoch, ..*k.facts });
                    k.contents = m.contents.clone();
                }
            }
        }
        let k = &self.kept[self.kept.len() - 1];
        let dt = m.t - k.t;
        let r = m.facts.radius.max(1e-300);
        let astray = (m.at - k.at - k.vel.scale(dt)).norm().max(0.5 * (m.vel - k.vel).norm() * dt) > ASTRAY * r;
        let turned = k.turning != m.turning || m.turn.v != k.turn.v || m.turn.w != k.turn.w;
        let turned = turned && {
            let q = Quat::from_rate(k.turning, dt).then(k.turn).conjugate().then(m.turn);
            2.0 * q.v.norm().atan2(q.w.abs()) > ASTRAY || (m.turning - k.turning).norm() * dt > ASTRAY
        };
        let (f, g) = (&k.facts, &m.facts);
        let other = !Rc::ptr_eq(&k.contents, &m.contents) || k.parent != m.parent || f.epoch != g.epoch || [(f.luminosity, g.luminosity), (f.temperature, g.temperature), (f.radius, g.radius), (f.mass, g.mass)].iter().any(|(a, b)| differ(*a, *b));
        if astray || turned || other {
            if last.t > k.t {
                self.kept.push(last.clone());
            }
            self.kept.push(m.clone());
            self.thin(m.t, most);
        }
        self.last = Some(m);
    }

    fn thin(&mut self, now: f64, most: usize) {
        let mut fine = FINE;
        loop {
            let mut out: Vec<Moment> = Vec::with_capacity(self.kept.len());
            let n = self.kept.len();
            let next: Vec<f64> = (1..n).map(|i| self.kept[i].t).chain([now]).collect();
            for (i, m) in self.kept.drain(..).enumerate() {
                let close = out.last().is_some_and(|b| next[i] - b.t < (now - next[i]) / fine);
                if !close || i + 1 == n {
                    out.push(m);
                }
            }
            self.kept = out;
            let size: usize = self.kept.iter().enumerate().filter(|(i, m)| *i == 0 || !Rc::ptr_eq(&m.contents, &self.kept[i - 1].contents)).map(|(_, m)| m.contents.size()).sum();
            if size <= most || fine < 1e-3 {
                return;
            }
            fine *= 0.5;
        }
    }

    /// How it was at `t`, and whether that is from before anything is known.
    fn at(&self, t: f64) -> Option<(Was<'_>, bool)> {
        let last = self.last.as_ref()?;
        fn was(m: &Moment, moved: Vec3, turn: Quat, vel: Vec3, turning: Vec3) -> Was<'_> {
            Was { parent: m.parent, moved, turn, vel, turning, facts: &m.facts, contents: &m.contents }
        }
        let along = |m: &Moment, dt: f64| (m.at + m.vel.scale(dt), Quat::from_rate(m.turning, dt).then(m.turn));
        if t >= last.t {
            return Some((was(last, Vec3::ZERO, last.turn, last.vel, last.turning), false));
        }
        let i = self.kept.partition_point(|k| k.t <= t);
        if i == 0 {
            let f = &self.kept[0];
            let (at, turn) = along(f, t - f.t);
            return Some((was(f, at - last.at, turn, f.vel, f.turning), true));
        }
        let a = &self.kept[i - 1];
        let b = self.kept.get(i).unwrap_or(last);
        if a.parent != b.parent || b.t <= a.t {
            let (at, turn) = along(a, t - a.t);
            return Some((was(a, at - last.at, turn, a.vel, a.turning), false));
        }
        // Through both at both their speeds, and said from the later one.
        let (dt, u) = (b.t - a.t, (t - a.t) / (b.t - a.t));
        let (u2, u3) = (u * u, u * u * u);
        let moved = (a.at - b.at).scale(2.0 * u3 - 3.0 * u2 + 1.0) + a.vel.scale((u3 - 2.0 * u2 + u) * dt) + b.vel.scale((u3 - u2) * dt);
        let (_, turn) = along(b, t - b.t);
        Some((was(a, moved + (b.at - last.at), turn, a.vel + (b.vel - a.vel).scale(u), b.turning), false))
    }
}

/// How the light of a node's bodies got to the camera.
#[derive(Debug, Clone, Copy)]
pub struct Sight {
    /// The camera, in the scene's frame.
    camera: Vec3,
    /// From it to where the node's middle was, `ago` seconds ago, which is when the
    /// light of its nearest edge left.
    to: Vec3,
    going: Going,
    ago: f64,
    by: Moving,
}

/// A camera going through space.
#[derive(Debug, Clone, Copy)]
struct Moving {
    vel: Vec3,
    gamma: f64,
}

/// No faster than this, against `c`: what a world says of a speed may be past it.
const FASTEST: f64 = 0.999;

fn slower(v: Vec3) -> Vec3 {
    let b = v.norm() / C;
    if b > FASTEST { v.scale(FASTEST / b) } else { v }
}

impl Moving {
    fn at(vel: Vec3) -> Moving {
        let vel = slower(vel);
        let b2 = (vel.norm() / C).powi(2);
        Moving { vel, gamma: 1.0 / (1.0 - b2).sqrt() }
    }

    /// How much further off, in the camera's own frame, light left that left
    /// `ago` seconds ago from `from` the camera.
    fn shift(&self, from: Vec3, ago: f64) -> Vec3 {
        let v = self.vel.norm();
        if v == 0.0 {
            return Vec3::ZERO;
        }
        let n = self.vel.scale(1.0 / v);
        // `gamma - 1` without the difference, which at a planet's speed is lost.
        let b2 = (v / C).powi(2);
        let more = b2 * self.gamma * self.gamma / (self.gamma + 1.0);
        n.scale(more * n.dot(from)) + self.vel.scale(self.gamma * ago)
    }
}

impl Sight {
    /// Where a body is seen that was `p` from the node's middle when the light of
    /// the nearest edge left, and goes at `v` through it: both in the scene's axes.
    pub fn of(&self, p: Vec3, v: Vec3) -> Vec3 {
        let e = self.to + p;
        let u = slower(self.going.at(p) + v);
        // Its own light left `more` seconds before that: |e - u more| = c (ago + more).
        let far = C * self.ago;
        let k = (e.norm() - far) * (e.norm() + far);
        let a = C * C - u.dot(u);
        let b = e.dot(u) + C * far;
        let more = k / (b + (b * b + a * k).max(0.0).sqrt()).max(1e-300);
        let e = e - u.scale(more);
        self.camera + e + self.by.shift(e, self.ago + more)
    }

    /// How much longer ago the light of what is at `p` left than the nearest
    /// edge's, about.
    pub fn more(&self, p: Vec3) -> f64 {
        (self.to + p).norm() / C - self.ago
    }

    /// As far as a group of them reaches, seen: `reach` from `p`, none of them
    /// going faster than `v` past it, `dt` seconds after they were said to be there.
    pub fn reach(&self, p: Vec3, reach: f64, v: f64, dt: f64) -> f64 {
        let b = ((self.going.at(p).norm() + self.going.turning.norm() * reach + v) / C).min(FASTEST);
        let o = self.by.vel.norm() / C;
        let far = ((self.to + p).norm() + reach) / C / (1.0 - b);
        (reach + v * (dt.abs() + far)) * (1.0 + b) / (1.0 - b) * self.by.gamma * (1.0 + o)
    }
}

/// Where a node was and how it went, in the scene's frame and in its axes as they
/// are now.
#[derive(Clone, Copy)]
struct Then {
    at: Vec3,
    turn: Quat,
    going: Going,
}

/// When the light of one thing left, and what is made of its place by the camera
/// going.
#[derive(Clone, Copy)]
struct Left {
    when: f64,
    shift: Vec3,
}

impl Known {
    fn then(&self, h: &Held, t: f64) -> Then {
        let key = h.facts.key;
        let dt = t - self.instant;
        let line = |h: &Held| Then { at: h.place.at + h.going.vel.scale(dt), turn: Quat::from_rate(h.going.turning, dt).then(h.place.turn), going: h.going };
        let Some((was, before)) = h.past.at(t) else { return line(h) };
        let Some(p) = self.get(was.parent).filter(|_| was.parent != key && self.has(was.parent)) else { return line(h) };
        let up = self.then(p, t);
        let now = |v: Vec3| p.place.turn.conjugate().rotate(v);
        let (at, turn) = if p.facts.key == h.facts.parent {
            let from = h.place.at - p.place.at;
            let rest = now(from);
            // What it did in its parent, and what its parent did with it.
            let at = h.place.at + (up.at - p.place.at) + up.turn.rotate(was.moved) + (up.turn.rotate(rest) - from);
            // Before it was a node it was a body in its parent, and that may be
            // known to have been elsewhere: a wall was in its box.
            let body = before.then(|| self.body(p, h, t)).flatten().filter(|(b, _, r)| (*b - rest - was.moved).norm() > ASTRAY * r);
            match body {
                Some((b, turn, _)) => (up.at + up.turn.rotate(b), turn.unwrap_or(was.turn)),
                None => (at, was.turn),
            }
        } else {
            (up.at + up.turn.rotate(self.place_in(h, &was)), was.turn)
        };
        let going = Going { vel: up.going.at(at - up.at) + up.turn.rotate(was.vel), turning: up.going.turning + up.turn.rotate(was.turning) };
        Then { at, turn: up.turn.then(turn).unit(), going }
    }

    /// Where it was in what it was in, that being something else than now.
    fn place_in(&self, h: &Held, was: &Was) -> Vec3 {
        // `moved` is from where the last moment says it is in its parent now.
        h.past.last.as_ref().map_or(Vec3::ZERO, |l| l.at) + was.moved
    }

    /// The body of `p` that `h` came of, at `t`, where it is known to have been:
    /// its place, its facing if it has one, and the radius of `p`.
    fn body(&self, p: &Held, h: &Held, t: f64) -> Option<(Vec3, Option<Quat>, f64)> {
        let body = |t: f64| {
            let (was, before) = p.past.at(t)?;
            let b = &was.contents.specks[was.contents.speck_in(h.facts.slot)?];
            let (r, c) = (was.facts.radius, was.facts.cadence);
            let dt = if c.is_finite() && c > 0.0 { (t - was.contents.specks_at).clamp(-c, c) } else { 0.0 };
            let at = b.at(dt as f32).map(|x| x as f64 * r);
            let q = Quat { w: b.turn[3] as f64, v: v3(b.turn[0] as f64, b.turn[1] as f64, b.turn[2] as f64) };
            (!before).then_some((v3(at[0], at[1], at[2]), (!b.is_ball()).then_some(q), r))
        };
        // Only if that is where the node then began: what stands in a slot for a
        // node may be left as it was.
        let first = h.past.kept.first()?;
        body(first.t).filter(|(at, _, r)| (*at - first.at).norm() < ASTRAY * r)?;
        body(t)
    }

    /// Whether there was such a node yet: its parent, known at the time and known
    /// whole, had no body it could have been.
    fn was_there(&self, h: &Held, t: f64) -> bool {
        let mut on = h;
        while let Some(p) = self.parent_of(on) {
            if let (Some((_, true)), Some((was, false))) = (on.past.at(t), p.past.at(t)) {
                let c = was.contents;
                if !c.specks.is_empty() && c.first == 0 && c.stride == 1 && on.facts.slot as usize >= c.specks.len() {
                    return false;
                }
            }
            on = p;
        }
        true
    }

    /// When the light left a thing that reaches `camera` now, of its nearest side.
    fn left(&self, h: &Held, camera: Vec3, by: &Moving) -> Left {
        let r = h.facts.radius;
        let gap = |ago: f64| {
            let to = self.then(h, self.instant - ago).at - camera;
            ((to.norm() - r).max(0.0) - C * ago, to)
        };
        // Nothing goes faster than light, so it falls all the way and crosses once.
        let (mut ago, mut fa) = (0.0, gap(0.0).0);
        if fa > 0.0 {
            let (mut a, mut b) = (0.0, fa / C);
            let mut fb = gap(b).0;
            while fb > 0.0 && b < 1e6 * fa / C {
                (a, fa) = (b, fb);
                b += 1.5 * fb / C;
                fb = gap(b).0;
            }
            ago = b;
            for _ in 0..60 {
                if fb == 0.0 || b - a <= 1e-13 * b {
                    break;
                }
                ago = (b - fb * (b - a) / (fb - fa)).clamp(a, b);
                let f = gap(ago).0;
                if f.abs() <= 1e-13 * C * b {
                    break;
                }
                if f > 0.0 {
                    (a, fa, fb) = (ago, f, 0.5 * fb);
                } else {
                    (b, fb, fa) = (ago, f, 0.5 * fa);
                }
            }
        }
        let to = gap(ago).1;
        let d = to.norm();
        Left { when: self.instant - ago, shift: by.shift(to.scale((1.0 - r / d.max(1e-300)).max(0.0)), ago) }
    }

    /// What is seen from `camera`, which goes with the node `anchor`: everything
    /// where it was and as it was when the light left it that is there now.
    pub fn by_light(&self, anchor: PathKey, camera: Place) -> Known {
        let by = Moving::at(match self.get(anchor).filter(|_| self.has(anchor)) {
            // Beside a thing the camera goes round with it. Far out it does not:
            // nothing is out there to go round with.
            Some(h) => {
                let from = camera.at - h.place.at;
                if from.norm() < crate::camera::LEAVES * h.facts.radius { h.going.at(from) } else { h.going.vel }
            }
            None => Vec3::ZERO,
        });
        let mut out = Known {
            nodes: HashMap::with_capacity(self.shown.len()),
            shown: Vec::with_capacity(self.shown.len()),
            promoted: self.promoted.clone(),
            substances: self.substances.clone(),
            instant: self.instant,
            world: self.world,
            number: self.number,
            frame_seconds: self.frame_seconds,
            stand: Some((anchor, camera)),
            beds: Default::default(),
        };
        let mut left: HashMap<PathKey, Left> = HashMap::new();
        for (&key, h) in self.iter() {
            // Ground and what is fixed to it are seen as of when the world they are
            // of is: a planet and all of its surface are one, though its pieces
            // creep by a millimetre a second and are said to.
            let mut on = h;
            while let Some(p) = self.parent_of(on).filter(|p| p.ground().is_some() && (on.fixed || on.described.is_some())) {
                on = p;
            }
            let l = *left.entry(on.facts.key).or_insert_with(|| self.left(on, camera.at, &by));
            if !self.was_there(h, l.when) {
                out.promoted.remove(&(h.facts.parent, h.facts.slot));
                continue;
            }
            let then = self.then(h, l.when);
            let mut seen = h.clone();
            if let Some((was, _)) = h.past.at(l.when) {
                seen.facts = NodeFacts { parent: h.facts.parent, slot: h.facts.slot, ..**was.facts };
                seen.contents = was.contents.clone();
            }
            seen.place = Place { at: then.at + l.shift, turn: then.turn };
            seen.going = then.going;
            seen.when = Some(l.when);
            if seen.ground().is_none() && !seen.specks.is_empty() {
                seen.sight = Some(Sight { camera: camera.at, to: then.at - camera.at, going: then.going, ago: self.instant - l.when, by });
            }
            out.shown.push(key);
            out.nodes.insert(key, seen);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use phys::view::Speck;

    /// However much there is in it, and however often it is told anew, no more is
    /// kept of a node than was allowed it.
    #[test]
    fn no_more_is_kept_than_there_is_room_for() {
        let facts = Rc::new(NodeFacts { radius: 1.0, body_count: 1000, ..Default::default() });
        let of = |t: f64| Moment {
            t,
            parent: PathKey::ROOT,
            at: Vec3::ZERO,
            turn: Quat::IDENTITY,
            vel: Vec3::ZERO,
            turning: Vec3::ZERO,
            facts: facts.clone(),
            contents: Rc::new(Contents { specks: vec![Speck::default(); 1000], specks_at: t, stride: 1, ..Default::default() }),
        };
        let one = of(0.0).contents.size();
        for room in [40, 8] {
            let mut p = Past::default();
            (0..3000).for_each(|k| p.push(of(k as f64), room * one));
            let mut kept: Vec<_> = p.kept.iter().map(|m| Rc::as_ptr(&m.contents)).collect();
            kept.dedup();
            println!("  {} kept, with room for {room}", kept.len());
            assert!(kept.len() <= room && kept.len() > room / 5, "{} kept, with room for {room}", kept.len());
        }
    }
}
