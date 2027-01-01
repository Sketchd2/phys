//! What goes round what: which of a gravity node's contents go round one thing
//! that outweighs them, and carrying them along their orbits.
//!
//! **The fault this mends.** A child node was carried to the frame's instant
//! along a straight line, and pulled only as far as its parent's contents had
//! been solved. A star of eight pieces is stepped by its own insides; a frame of a
//! day held a fifth of that, and its planet went straight on for the rest of
//! every day and out of its orbit. A star with more to do than a frame
//! holds may be late itself. What goes round it must not be.
//!
//! **Measured, each frame, from where things are.** No node is told that it is a
//! system. The middle is one body that outweighs the rest ([`orbits::heavy`]),
//! or else all that the node holds that is not a loose child: a knot. A child
//! goes round it if it never comes as near as the furthest of the knot.
//!
//! Two cases follow, and nothing else changes:
//!
//! * **All the contents go round one body.** The node is solved whole by
//!   `solvers::orbits`, on one clock, in the steps the shortest orbit asks.
//! * **Loose children go round a knot.** They go by the same solver, to the frame's
//!   instant every frame, however far the knot's insides have got. The
//!   push they give the knot is given to it whole, here; its insides' own
//!   solve keeps only what is uneven in their pull, which is the tide.
//!
//! **Left out:** where a frame holds more than `MAX_SUBSTEPS` of the long steps (six
//! years a frame for an Earth, a year and a half for a Mercury), children go
//! by their own ellipses alone and do not pull on each other or on the middle for that
//! frame. `Stats::ensembled` counts it.
//!
//! Between those, wherever something asks where such a child was at another
//! instant, it is found along its orbit ([`Round`]) and not along a line.

use crate::engine::World;
use crate::ids::NodeIdx;
use crate::math::{Quat, Vec3};
use crate::solvers::orbits::{self, Orbits};
use crate::solvers::{for_tier, SolverKind};
use crate::state::Body;
use crate::tree::carry_in;
use crate::units::G;

/// What a node goes round, as it is at the instant the node's motion has been
/// carried to, in the parent's own axes and against the parent's turning, as
/// the node's own motion is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Round {
    pub gm: f64,
    pub centre: Vec3,
    pub drift: Vec3,
    /// Whether it has given the middle its push up to where it is itself, so that
    /// the two belong together there and not where the middle's insides have got.
    pub ahead: bool,
}

impl Round {
    /// The same, `dt` later (or earlier).
    pub fn after(&self, w: Vec3, dt: f64) -> Round {
        let (centre, drift) = carry_in(self.centre, self.drift, w, dt, false);
        Round { centre, drift, ..*self }
    }

    /// Carry a place and a velocity round it, in a frame that turns at `w`:
    /// [`carry_in`] for a thing that is held by nothing but a pull.
    pub fn carry(&self, x: Vec3, v: Vec3, w: Vec3, dt: f64) -> (Vec3, Vec3) {
        let still = |x: Vec3, v: Vec3| v + w.cross(x);
        let drift = still(self.centre, self.drift);
        let (mut p, mut u) = (x - self.centre, still(x, v) - drift);
        orbits::along(self.gm, &mut p, &mut u, dt);
        let (at, v) = (self.centre + drift.scale(dt) + p, drift + u);
        if w == Vec3::ZERO {
            return (at, v);
        }
        let back = Quat::from_rate(w, dt).conjugate();
        let at = back.rotate(at);
        (at, back.rotate(v) - w.cross(at))
    }
}

/// The middle of a node's contents and what goes round it, root-aligned.
struct Middle {
    mass: f64,
    /// Its centre of mass and how that goes, at the contents' own instant.
    at: Vec3,
    vel: Vec3,
    /// How far out it reaches.
    extent: f64,
    /// Which of the node's bodies it is.
    members: Vec<usize>,
    /// Which of the node's bodies go round it and have nodes of their own.
    goers: Vec<(usize, NodeIdx)>,
    /// Every body, from the middle's centre: place, mass, and whether one of `members`.
    pieces: Vec<(Vec3, f64, bool)>,
    /// Which of the bodies are gas lying round the middle, from how near it to how far.
    gas: Vec<Option<(f64, f64)>>,
    /// The long step, where all that is not the middle goes round it.
    whole: Option<f64>,
}

impl World {
    fn middle_of(&self, idx: NodeIdx) -> Option<Middle> {
        let n = &self.tree.nodes[idx.get()];
        if n.bodies.len() < 2 || matches!(for_tier(n.tier), SolverKind::MolecularDynamics | SolverKind::Statistical) || n.ground.is_some() {
            return None;
        }
        let child = |k: usize| n.children.get(k).copied().filter(|c| !c.is_none() && self.tree.nodes[c.get()].alive);
        let loose = |k: usize| child(k).filter(|c| {
            let c = &self.tree.nodes[c.get()];
            c.turning == Vec3::ZERO && !c.carries_fluid()
        });
        let mut b: Vec<Body> = n.bodies.clone();
        for (k, b) in b.iter_mut().enumerate() {
            if let Some(c) = child(k) {
                b.pos = self.tree.position_at(c, n.time);
                b.vel = self.tree.velocity_at(c, n.time);
                b.mass = self.tree.nodes[c.get()].matter.mass;
                b.radius = self.tree.nodes[c.get()].matter.radius;
            }
        }
        // Gas that lies round a star goes where the star goes and is of the middle.
        let gas: Vec<Option<(f64, f64)>> = (0..b.len()).map(|k| child(k).and_then(|c| self.tree.nodes[c.get()].disc.as_ref()).map(|d| (d.ring.place.inner, d.ring.place.outer))).collect();
        let any = gas.iter().any(Option::is_some);
        let one = if any {
            let without: Vec<Body> = b.iter().zip(&gas).map(|(b, g)| Body { mass: if g.is_some() { 0.0 } else { b.mass }, ..*b }).collect();
            Some(orbits::heavy(&without)?)
        } else {
            orbits::heavy(&b)
        };
        let members: Vec<usize> = match one {
            Some(j) => (0..b.len()).filter(|&k| k == j || gas[k].is_some()).collect(),
            None => (0..b.len()).filter(|&k| loose(k).is_none()).collect(),
        };
        if one.is_none() && members.len() == b.len() {
            return None;
        }
        self.tree.out_of_own(idx, n.time, &mut b);
        let all: f64 = b.iter().map(|b| b.mass).sum();
        let mass: f64 = members.iter().map(|&k| b[k].mass).sum();
        if !(mass > 0.0) || !(all - mass <= 0.01 * mass) {
            return None;
        }
        let sum = |f: &dyn Fn(&Body) -> Vec3| members.iter().fold(Vec3::ZERO, |s, &k| s + f(&b[k]).scale(b[k].mass / mass));
        let (at, vel) = (sum(&|b| b.pos), sum(&|b| b.vel));
        let extent = members.iter().filter(|&&k| gas[k].is_none()).map(|&k| (b[k].pos - at).norm() + b[k].radius).fold(0.0, f64::max);
        let mut is = vec![false; b.len()];
        members.iter().for_each(|&k| is[k] = true);
        let clear = |k: usize| {
            let (a, e) = orbits::ellipse(G * (mass + b[k].mass), b[k].pos - at, b[k].vel - vel);
            if !(b[k].mass > 0.0 && a * (1.0 - e) > extent + b[k].radius) {
                return false;
            }
            // And held by it: what all this lies in must not pull the two apart harder than it pulls
            // them together (Hill). So a small rock in the open keeps a thing the size of a hand
            // going round it, and a boulder on the ground keeps nothing. No size decides.
            let apart = self.tree.pull_from_outside(idx, b[k].pos) - self.tree.pull_from_outside(idx, at);
            apart.norm() * (b[k].pos - at).norm2() < G * (mass + b[k].mass)
        };
        let goes: Vec<bool> = (0..b.len()).map(|k| !is[k] && clear(k)).collect();
        let goers: Vec<(usize, NodeIdx)> = (0..b.len()).filter(|&k| goes[k]).filter_map(|k| loose(k).map(|c| (k, c))).collect();
        let whole = (one.is_some() && !any && (0..b.len()).all(|k| is[k] || goes[k])).then(|| Orbits::of(&b, None).map(|o| o.dt)).flatten();
        if goers.is_empty() && whole.is_none() {
            return None;
        }
        let pieces = b.iter().enumerate().map(|(k, b)| (b.pos - at, b.mass, is[k])).collect();
        Some(Middle { mass, at, vel, extent, members, goers, pieces, gas, whole })
    }

    /// Say of each child what it goes round, and of each node whether it is
    /// solved whole that way.
    pub(crate) fn look_round(&mut self) {
        self.whole.clear();
        for i in 0..self.tree.nodes.len() {
            if self.tree.nodes[i].alive {
                self.look_round_in(NodeIdx(i as u32));
            }
        }
    }

    pub(crate) fn look_round_in(&mut self, idx: NodeIdx) {
        let found = self.middle_of(idx);
        for c in self.tree.nodes[idx.get()].children.clone() {
            if !c.is_none() {
                self.tree.nodes[c.get()].round = None;
            }
        }
        self.whole.remove(&idx);
        let Some(m) = found else { return };
        if let Some(dt) = m.whole {
            self.whole.insert(idx, dt);
        }
        let from = self.tree.nodes[idx.get()].time;
        let w = self.tree.own_turning(idx);
        for &(_, c) in &m.goers {
            let when = self.tree.nodes[c.get()].carried;
            let back = self.tree.facing_at(idx, when).conjugate();
            let centre = back.rotate(m.at + m.vel.scale(when - from));
            let drift = back.rotate(m.vel) - w.cross(centre);
            let gm = G * (m.mass + self.tree.nodes[c.get()].matter.mass);
            self.tree.nodes[c.get()].round = Some(Round { gm, centre, drift, ahead: m.whole.is_none() });
        }
    }

    /// Children that go round a knot, to the frame's instant.
    pub(crate) fn go_round(&mut self, horizon: f64) {
        for i in 0..self.tree.nodes.len() {
            let idx = NodeIdx(i as u32);
            let some = |c: &NodeIdx| !c.is_none() && self.tree.nodes[c.get()].round.is_some();
            if self.tree.nodes[i].alive && !self.whole.contains_key(&idx) && self.tree.nodes[i].children.iter().any(some) {
                self.go_round_in(idx, horizon);
            }
        }
    }

    fn go_round_in(&mut self, idx: NodeIdx, horizon: f64) {
        let Some(m) = self.middle_of(idx).filter(|m| m.whole.is_none()) else { return };
        let begin = m.goers.iter().map(|(_, c)| self.tree.nodes[c.get()].carried).fold(f64::NEG_INFINITY, f64::max);
        let span = horizon - begin;
        if m.goers.is_empty() || !(span > 0.0) || !span.is_finite() {
            return;
        }
        let from = self.tree.nodes[idx.get()].time;
        let centre = |t: f64| m.at + m.vel.scale(t - from);
        let mut b: Vec<Body> = m.goers.iter().map(|&(_, c)| {
            let n = &self.tree.nodes[c.get()];
            Body { pos: self.tree.position_at(c, begin), vel: self.tree.velocity_at(c, begin), mass: n.matter.mass, radius: n.matter.radius, ..Default::default() }
        }).collect();
        self.tree.out_of_own(idx, begin, &mut b);
        // From the middle and going with it: what it is given is a millionth of a
        // millionth of how it goes, and would be lost in it.
        for b in b.iter_mut() {
            b.pos -= centre(begin);
            b.vel -= m.vel;
        }
        b.push(Body { mass: m.mass, radius: m.extent, ..Default::default() });
        let Some(mut o) = Orbits::of(&b, None) else { return };
        // More turns than can be followed: along the orbit alone, which is exact
        // but for what the others and the middle's unevenness do meanwhile.
        let steps = (span / o.dt).ceil().max(1.0);
        if steps > crate::engine::MAX_SUBSTEPS as f64 {
            self.stats.ensembled += 1;
            return;
        }
        o.stride(span / steps);
        // What the middle is beyond a point, and what else there is.
        let mut wind = self.wind_in(idx);
        let mut uneven = |o: &mut Orbits, h: f64, first: bool| for x in o.bodies.iter_mut() {
            let slot = m.goers[x.id as usize].0;
            // The wind is told how it goes before the first half push and after the last: between
            // them its speed is not one it has.
            if let (true, Some(w)) = (first, wind.as_mut()) {
                x.vel += w.blow(x.pos, x.vel, x.mass, x.radius, h);
            }
            let mut a = x.pos.scale(G * m.mass / x.pos.norm().powi(3));
            for (k, (p, mass, member)) in m.pieces.iter().enumerate() {
                if k == slot || !(*member || m.goers.iter().all(|g| g.0 != k)) {
                    continue;
                }
                if let Some((inner, outer)) = m.gas[k] {
                    // Only what lies nearer the star pulls, as if at it: so it is exactly
                    // for gas that thins as the distance (Mestel), and nearly for the rest.
                    let r = x.pos.norm();
                    a -= x.pos.scale(G * mass * crate::disc::share_within(inner, outer, r) / (r * r * r));
                    continue;
                }
                let d = *p - x.pos;
                let r2 = d.norm2();
                if r2 > 0.0 {
                    a += d.scale(G * mass / (r2 * r2.sqrt()));
                }
            }
            x.vel += a.scale(h);
            if let (false, Some(w)) = (first, wind.as_mut()) {
                x.vel += w.blow(x.pos, x.vel, x.mass, x.radius, h);
            }
        };
        let (h, plain) = (0.5 * o.dt, m.pieces.len() == m.goers.len() + 1);
        for _ in 0..steps as u64 {
            if !plain { uneven(&mut o, h, true); }
            o.step(&mut orbits::Through);
            if !plain { uneven(&mut o, h, false); }
        }
        if !o.give(&mut b) {
            return;
        }
        let heart = b.pop().unwrap();
        for b in b.iter_mut() {
            b.pos += centre(horizon);
            b.vel += m.vel;
        }
        self.tree.into_own(idx, horizon, &mut b);
        for (&(_, c), b) in m.goers.iter().zip(&b) {
            if !b.pos.is_finite() || !b.vel.is_finite() {
                continue;
            }
            // Its own turning, and what a clock on it reads, as ever.
            self.tree.carry(c, horizon);
            let n = &mut self.tree.nodes[c.get()];
            n.motion.offset = b.pos;
            n.motion.velocity = b.vel;
        }
        // And what they did to the middle: a push on all of it alike. Its
        // contents may be behind, so they are moved to where, going on as they then
        // go, they are in the right place at the frame's instant.
        let (dv, by) = (heart.vel, heart.pos);
        let late = horizon - from;
        let (then, now) = (self.tree.facing_at(idx, from).conjugate(), self.tree.facing_at(idx, horizon).conjugate());
        // A place moved in turning axes changes the speed read in them.
        let w = self.tree.own_turning(idx);
        let own = then.rotate(by - dv.scale(late));
        let own_v = then.rotate(dv) - w.cross(own);
        let there = now.rotate(by);
        for &k in &m.members {
            let c = self.tree.nodes[idx.get()].children.get(k).copied().unwrap_or(NodeIdx::NONE);
            if !c.is_none() && self.tree.nodes[c.get()].alive {
                self.tree.carry(c, horizon);
                let n = &mut self.tree.nodes[c.get()];
                n.motion.offset += there;
                n.motion.velocity += now.rotate(dv) - w.cross(there);
            }
            let b = &mut self.tree.nodes[idx.get()].bodies[k];
            b.pos += own;
            b.vel += own_v;
        }
        if let Some(w) = wind {
            self.blown(idx, w);
        }
        self.look_round_in(idx);
    }

    /// Of a node's bodies, those whose going round is not its solve's business.
    pub(crate) fn goers_in(&self, idx: NodeIdx) -> Vec<usize> {
        if self.whole.contains_key(&idx) {
            return Vec::new();
        }
        let n = &self.tree.nodes[idx.get()];
        (0..n.children.len()).filter(|&k| { let c = n.children[k]; !c.is_none() && self.tree.nodes[c.get()].alive && self.tree.nodes[c.get()].round.is_some() }).collect()
    }
}


/// The contents that are not `goers`: their mass, momentum over it, and centre.
pub(crate) fn rest(bodies: &[Body], goers: &[usize]) -> (f64, Vec3, Vec3) {
    let it = || bodies.iter().enumerate().filter(|(k, _)| !goers.contains(k)).map(|(_, b)| b);
    let mass: f64 = it().map(|b| b.mass).sum();
    if !(mass > 0.0) {
        return (0.0, Vec3::ZERO, Vec3::ZERO);
    }
    (mass, it().fold(Vec3::ZERO, |s, b| s + b.vel.scale(b.mass / mass)), it().fold(Vec3::ZERO, |s, b| s + b.pos.scale(b.mass / mass)))
}

/// All of the contents round one body, over `dt` or as much of it as may be.
pub(crate) fn whole(bodies: &mut [Body], dt: f64) -> crate::solvers::SolveReport {
    let Some(mut o) = Orbits::of(bodies, None) else { return Default::default() };
    let wants = (dt / o.dt).ceil().max(1.0);
    let steps = wants.min(crate::engine::MAX_SUBSTEPS as f64);
    let step = dt / wants;
    o.stride(step);
    for _ in 0..steps as u64 {
        o.step(&mut orbits::Through);
    }
    o.give(bodies);
    crate::solvers::SolveReport { dt_used: if steps == wants { dt } else { steps * step }, ..Default::default() }
}
