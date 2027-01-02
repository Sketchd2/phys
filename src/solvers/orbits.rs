//! Bodies going round one that outweighs them, for a very long time.
//!
//! Leapfrog ([`super::gravity::step_leapfrog`]) must take a small part of the
//! shortest orbit at every step, and all of it is error. Here each body coasts
//! round the heavy one along its *exact* orbit, and only what the others do to
//! it is given in steps, so the error is smaller by how much the others are
//! outweighed: planets round a star, moons round a planet, rubble round a rock.
//! What outweighs the rest is measured ([`heavy`]), not said.
//!
//! **Close pairs.** Two bodies that come near change each other faster than the
//! long step. Their pull is handed over, smoothly, from the long step to
//! shorter ones taken by those near alone; nothing is dropped. It goes down by
//! halves (Duncan, Levison & Lee 1998): each halving of the step halves the zone
//! that is handed on, and what is in the last (`Moving::core`) takes small steps
//! at its own pace (Chambers 1999). It is halved until few are in each other's
//! zones (`CROWD`, measured from the bodies), or it is no wider than the pair's own
//! hold on each other asks. So a zone is the pair's own, whoever else is by, and
//! bodies that are only within a long step's zone of each other, as most of a full
//! disc is, are not dragged along at the quickest pair's pace. Two things make a
//! hand-over sound:
//!
//! - it is as wide as the *fastest* crossing needs (`CROSSING`), not only as
//!   wide as the pair's own hold on each other; a pair that is through it in one
//!   long step meets half a pull, and pays in energy every time;
//! - the small steps come out the same run backwards ([`pace`]), or a stretched
//!   orbit is rounded off within decades, and the energy climbs.
//!
//! **Meetings** are not decided here. Two bodies that touch, or pass within the
//! distance the caller asks about, are handed to it ([`Meetings`]), and what
//! comes back carries on. The energy that goes is booked.
//!
//! **Relativity**, to its first order in (v/c)^2, for the heavy body's pull:
//! what turns Mercury's orbit by 43 arc seconds a century. It is exact in
//! pieces like the rest (Saha & Tremaine 1994), so nothing leaks through it:
//! for a body of no weight, with `H` its energy on the plain orbit and `m` = GM,
//!
//! ```text
//!     (1.5 H^2  -  m^2/r^2  -  p^4/2) / c^2
//! ```
//!
//! is time running a little otherwise along the orbit ([`runs`]), a pull that
//! goes as 1/r^3 ([`bent`]), and a drift that goes as the speed cubed
//! ([`Orbits::recoil`]). That a pull is *late* is in it: in general relativity
//! what lateness does at order v/c cancels whole, and what is left at (v/c)^2 is
//! this. A pull merely looked up late feeds a stretched orbit energy at every
//! turn. Left out: the same for the light ones' pulls, smaller by their share
//! of the mass (at most a hundredth, [`heavy`]); the second order, smaller by
//! (v/c)^2 again; and what gravity waves carry off, (v/c)^5, which brings a
//! light body `m` in from `a` in 5 c^5 a^4 / (256 G^3 M^2 m).
//!
//! Units SI. Places are measured from the heavy body and velocities from the
//! centre of mass of all, which is what the splitting asks for.

use crate::math::{v3, Vec3};
use crate::solvers::direct::{self, LANES};
use crate::state::Body;
use crate::units::{C2, G};

/// One body on its way.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Moving {
    /// From the heavy body, metres.
    pub pos: Vec3,
    /// From the centre of mass of all, m/s: momentum over mass, which relativity
    /// makes more than the speed by a part in c^2 ([`push_of`], [`speed_of`]).
    pub vel: Vec3,
    pub mass: f64,
    pub radius: f64,
    /// Its own, for as long as nothing happens to it.
    pub id: u64,
    /// Within this of another, shorter steps begin to take over.
    reach: f64,
    /// Within this, small ones.
    core: f64,
    /// Its own step is the long one halved so often ([`Orbits::clocks`]).
    rank: u32,
}

impl Moving {
    /// Its zone once the long step has been halved so often.
    fn zone(&self, halved: u32) -> f64 {
        self.core.max(self.reach * 0.5f64.powi(halved as i32))
    }
}

/// How near two bodies must be for steps halved so often to hand over.
fn zone(p: &Moving, q: &Moving, halved: u32) -> f64 {
    p.zone(halved).max(q.zone(halved))
}

/// What a meeting leaves: a piece, from the pair's own middle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Piece {
    pub mass: f64,
    pub radius: f64,
    pub pos: Vec3,
    pub vel: Vec3,
}

/// Two bodies that touch, or are at their closest within `Meetings::within`.
#[derive(Debug, Clone, Copy)]
pub struct Meeting {
    /// Seconds since the bodies were taken up.
    pub time: f64,
    pub a: Moving,
    pub b: Moving,
    pub touching: bool,
}

/// What is to happen where two bodies meet.
pub trait Meetings {
    /// How near these two must pass to be asked about. Touching always is.
    /// Farther than four times their hold on each other is not looked for.
    fn within(&self, a: &Moving, b: &Moving) -> f64 {
        a.radius + b.radius
    }
    /// The pieces, or `None` for "they go on as they were". The same two are
    /// not asked about again for passing, unless they pull harder across each
    /// other than they did then: nearer, or as near and for longer.
    ///
    /// Two that touch and go on as they were pull each other as two balls
    /// overlapping, so there is no infinite pull at the middle.
    fn meet(&mut self, m: &Meeting) -> Option<Vec<Piece>>;
    /// Told after each that was asked about what goes on from it, by name: the
    /// two themselves where nothing came of it. For a record ([`Meeting::line`]).
    fn after(&mut self, _m: &Meeting, _left: &[Moving]) {}
}

impl Meeting {
    /// What [`Meeting::line`] writes. Then nine more for each body that goes on
    /// (`left_...`), as for the two, the largest first.
    pub const HEAD: &'static str = "seconds,touching,apart_m,\
        a,a_mass_kg,a_radius_m,a_x,a_y,a_z,a_vx,a_vy,a_vz,\
        b,b_mass_kg,b_radius_m,b_x,b_y,b_z,b_vx,b_vy,b_vz,left";

    /// The whole of a meeting on a line, parted by commas: when, whether they
    /// touched, how far apart their middles were; of each body its name, mass,
    /// radius, place (from the heavy body) and velocity (from the middle of
    /// all); how many go on, and the same of each. At the instant of touching or
    /// of being closest. All else, the orbits and the side of the blow, follows.
    pub fn line(&self, left: &[Moving]) -> String {
        use std::fmt::Write;
        let mut s = format!("{:.3},{},{:.3}", self.time, self.touching as u8, (self.b.pos - self.a.pos).norm());
        let one = |s: &mut String, b: &Moving| {
            let (p, v) = (b.pos, b.vel);
            write!(s, ",{},{:.9e},{:.3},{:.3},{:.3},{:.3},{:.6},{:.6},{:.6}", b.id, b.mass, b.radius, p.x, p.y, p.z, v.x, v.y, v.z).unwrap();
        };
        one(&mut s, &self.a);
        one(&mut s, &self.b);
        write!(s, ",{}", left.len()).unwrap();
        left.iter().for_each(|b| one(&mut s, b));
        s
    }
}

/// Bodies that go through each other. For points, and for a caller that looks
/// for contact itself.
pub struct Through;
impl Meetings for Through {
    fn meet(&mut self, _: &Meeting) -> Option<Vec<Piece>> {
        None
    }
}

/// Bodies that touch are one body after.
pub struct Join;
impl Meetings for Join {
    fn meet(&mut self, m: &Meeting) -> Option<Vec<Piece>> {
        m.touching.then(|| {
            let radius = (m.a.radius.powi(3) + m.b.radius.powi(3)).cbrt();
            vec![Piece { mass: m.a.mass + m.b.mass, radius, pos: Vec3::ZERO, vel: Vec3::ZERO }]
        })
    }
}

/// The hand-over is at least this many of the pair's own Hill radii wide.
const HILLS: f64 = 4.0;
/// And this many of the larger body's radii, so that two that overlap are wholly
/// in the small steps' hands (the zone's inner tenth).
const BODIES: f64 = 20.0;
/// And at least this much of what a body on its orbit covers in a long step.
/// Chambers asks 0.4 of the whole. Measured (`examples/orbits_drift.rs`) on 60
/// bodies of 0.04 Earths stirred by a tenth of their speed, as the energy that
/// does not come back in a thousand steps of four days: none asked 1.6e-6, 0.8
/// 7e-8, 1.2 1.9e-8, 1.6 7e-9, 2.0 7e-9.
const CROSSING: f64 = 1.2;
/// Zones are halved until a body has no more than this many others in its own,
/// taken over all: at about four and a half, circles thrown down at random hang
/// together from end to end, and then everybody goes at the quickest pair's pace.
/// Measured (`examples/foretell.rs`), years a second with a step of four days: 300
/// rocks 2.9 not halved, 22.6 once, 18.4 twice; 1,000 under 0.05, 0.5, 1.4, and
/// 1.6 four times.
const CROWD: f64 = 2.0;
/// Long steps a shortest orbit is cut into, when the caller names none.
const CUTS: f64 = 40.0;
/// A body goes over to a step twice as long when its orbit could do with one this
/// much longer still, so that none goes to and fro. **Chosen.**
const SLOWER: f64 = 1.3;
/// A small step's part of the time the quickest pair takes to change, and how
/// much of that is passing by, against falling: two that go by too fast to be
/// turned much ask less. Coarser than these and the energy does not wander but
/// climbs: 0.1 and 0.1 lose 1.6e-6 in 2,000 years of the same bodies, these
/// nothing seen beyond the wandering.
const FINE: f64 = 0.05;
const PASSING: f64 = 0.25;
/// Two that passed with nothing to show for it are asked about again when they
/// pull across each other this much harder. A caller that asks no nearer than
/// it must loses nothing by a tenth; at a hundredth a moon rocked in and out by
/// the star was asked about sixty times on its way in, a minute each.
const HARDER: f64 = 1.1;

/// The bodies, and all that has to be remembered to go on with them.
#[derive(Debug, Clone)]
pub struct Orbits {
    /// The heavy one's mass.
    pub centre: f64,
    /// Where the centre of mass of all was when taken up, and how it goes.
    middle: (Vec3, Vec3),
    pub bodies: Vec<Moving>,
    /// Which of the caller's bodies is the heavy one.
    pub heavy: usize,
    /// Long steps taken, and how long one is. Time is their product, so it does
    /// not wear off over 10^9 of them.
    pub steps: u64,
    pub dt: f64,
    /// How often zones are halved, at most.
    halvings: u32,
    /// Time already gone when the present step length was taken up.
    before: f64,
    ids: u64,
    /// Energy the meetings took out (or put in).
    pub booked: f64,
    /// Meetings that changed something, and small steps taken.
    pub met: u64,
    pub fine: u64,
    /// Passes that came to nothing: the two, how near, how fast.
    quiet: std::collections::BTreeMap<(u64, u64), (f64, f64)>,
    /// The pull of each rank's step, kept from its end to the next one's start.
    /// Rebuilt to the same bits, so it is not part of what is saved.
    pull: Vec<Option<Pull>>,
    /// The step the quickest orbits are to have, where each goes at its own.
    base: Option<f64>,
    /// How often a body has been given another step.
    pub moves: u64,
}

/// The body that outweighs the rest together, if one does: by a hundred times,
/// so that what is left to steps is at most a hundredth of what moves them.
pub fn heavy(bodies: &[Body]) -> Option<usize> {
    let all: f64 = bodies.iter().map(|b| b.mass).sum();
    let i = (0..bodies.len()).max_by(|&i, &j| bodies[i].mass.total_cmp(&bodies[j].mass))?;
    (bodies.len() > 1 && all - bodies[i].mass <= 0.01 * bodies[i].mass).then_some(i)
}

impl Orbits {
    /// Take up these bodies, if one outweighs the rest. `dt`: the long step,
    /// or `None` for what the shortest orbit among them asks.
    pub fn of(bodies: &[Body], dt: Option<f64>) -> Option<Orbits> {
        let k = heavy(bodies)?;
        let all: f64 = bodies.iter().map(|b| b.mass).sum();
        let sum = |f: &dyn Fn(&Body) -> Vec3| bodies.iter().fold(Vec3::ZERO, |s, b| s + f(b).scale(b.mass / all));
        let middle = (sum(&|b| b.pos), sum(&|b| b.vel));
        let mut o = Orbits {
            centre: bodies[k].mass,
            middle,
            bodies: Vec::with_capacity(bodies.len() - 1),
            heavy: k,
            steps: 0,
            dt: 0.0,
            halvings: 0,
            before: 0.0,
            ids: bodies.len() as u64,
            booked: 0.0,
            met: 0,
            fine: 0,
            quiet: Default::default(),
            pull: Vec::new(),
            base: None,
            moves: 0,
        };
        for (i, b) in bodies.iter().enumerate().filter(|(i, _)| *i != k) {
            let pos = b.pos - bodies[k].pos;
            o.bodies.push(Moving { pos, vel: push_of(G * o.centre, pos, b.vel - middle.1), mass: b.mass, radius: b.radius, id: i as u64, reach: 0.0, core: 0.0, rank: 0 });
        }
        let dt = dt.unwrap_or_else(|| o.shortest() / CUTS);
        o.stride(dt);
        Some(o)
    }

    /// The shortest time any body takes to go round, as fast as it goes where
    /// it is nearest the heavy one.
    pub fn shortest(&self) -> f64 {
        let gm = G * self.centre;
        self.bodies.iter().map(|b| turn(gm, b)).fold(f64::INFINITY, f64::min)
    }

    /// **Each at its own pace.** The quickest orbits get steps of `base` (or
    /// what they ask), slower ones that doubled as often as theirs allow. Two
    /// bodies give each other their pull at the quicker one's step, both at one
    /// instant, so momentum is kept as it was and nothing leaks; what is saved is
    /// the slow ones' pulls on each other. The long step is then the slowest's.
    ///
    /// A body whose orbit changes is given another step where all steps meet, at once
    /// if it needs a shorter and with a margin ([`SLOWER`]) if it could do with a longer.
    pub fn clocks(&mut self, base: Option<f64>) {
        let gm = G * self.centre;
        let base = base.unwrap_or_else(|| self.shortest() / CUTS);
        let longest = self.bodies.iter().map(|b| turn(gm, b)).fold(0.0, f64::max) / CUTS;
        let doubled = (longest / base).log2().floor().clamp(0.0, 30.0);
        self.base = Some(base);
        for b in self.bodies.iter_mut() {
            b.rank = 0;
        }
        self.stride(base * doubled.exp2());
        self.rank();
        self.moves = 0;
    }

    fn rank(&mut self) {
        let Some(base) = self.base else { return };
        let (gm, dt) = (G * self.centre, self.dt);
        let deepest = (dt / base).log2().round() as u32;
        let mut moved = 0;
        for b in self.bodies.iter_mut() {
            let own = turn(gm, b) / CUTS;
            let asks = |own: f64| ((dt / own).log2().ceil().max(0.0) as u32).min(deepest);
            let to = if asks(own) > b.rank { asks(own) } else { asks(own / SLOWER).min(b.rank) };
            if to != b.rank {
                b.rank = to;
                moved += 1;
            }
        }
        if moved > 0 {
            self.moves += moved;
            self.pull.clear();
        }
    }

    /// Go on with another long step. The hand-overs are remade to suit.
    pub fn stride(&mut self, dt: f64) {
        self.before = self.time();
        self.steps = 0;
        self.dt = dt;
        // To where nothing would be left to halve, and then back to as little as
        // the crowd asks.
        self.halvings = 30;
        let zones = |o: &mut Orbits| for i in 0..o.bodies.len() {
            let b = o.bodies[i];
            (o.bodies[i].reach, o.bodies[i].core) = o.reach(b.mass, b.radius, b.pos, b.vel);
        };
        zones(self);
        let (b, n) = (&self.bodies, self.bodies.len());
        // No less than there are steps to halve it to.
        let deep = self.base.map_or(0, |b| (dt / b).log2().round() as u32);
        self.halvings = (deep..30).find(|&k| {
            let near = |i: usize| (i + 1..n).filter(|&j| (b[i].pos - b[j].pos).norm2() < zone(&b[i], &b[j], k).powi(2)).count();
            let all = |k: u32| b.iter().all(|x| x.zone(k) <= x.core);
            all(k) || 2.0 * (0..n).map(near).sum::<usize>() as f64 <= CROWD * n as f64
        }).unwrap_or(30);
        zones(self);
        self.pull.clear();
    }

    /// Seconds since the bodies were taken up.
    pub fn time(&self) -> f64 {
        self.before + self.steps as f64 * self.dt
    }

    /// Fixed for as long as a body lasts: a reach that moved with the body would
    /// be a pull that moves with it, and energy would leak through that.
    fn reach(&self, m: f64, radius: f64, pos: Vec3, vel: Vec3) -> (f64, f64) {
        let gm = G * self.centre;
        let (a, _) = ellipse(gm, pos, vel);
        let a = if a > 0.0 { a.min(4.0 * pos.norm()) } else { pos.norm() };
        let core = (HILLS * a * (m / (3.0 * self.centre)).cbrt()).max(BODIES * radius);
        let reach = core.max(CROSSING * self.dt * (gm / a).sqrt());
        (reach, core.max(reach * 0.5f64.powi(self.halvings as i32)))
    }

    /// Mechanical energy about the centre of mass, meetings left in.
    pub fn energy(&self) -> f64 {
        let b = &self.bodies;
        let p = b.iter().fold(Vec3::ZERO, |s, x| s + x.vel.scale(x.mass));
        let mut e = 0.5 * p.norm2() / self.centre;
        for i in 0..b.len() {
            let (h, gr) = (0.5 * b[i].vel.norm2() - G * self.centre / b[i].pos.norm(), G * self.centre / b[i].pos.norm());
            e += b[i].mass * (h + (1.5 * h * h - gr * gr - 0.5 * b[i].vel.norm2().powi(2)) / C2);
            for j in i + 1..b.len() {
                e -= G * b[i].mass * b[j].mass * well((b[i].pos - b[j].pos).norm(), b[i].radius + b[j].radius);
            }
        }
        e
    }

    /// Angular momentum about the centre of mass.
    pub fn spin(&self) -> Vec3 {
        self.bodies.iter().fold(Vec3::ZERO, |s, x| s + x.pos.cross(x.vel).scale(x.mass))
    }

    /// Where the heavy body is and how it goes, in the caller's own frame.
    pub fn centre_at(&self) -> (Vec3, Vec3) {
        let all: f64 = self.centre + self.bodies.iter().map(|b| b.mass).sum::<f64>();
        let off = self.bodies.iter().fold(Vec3::ZERO, |s, b| s + b.pos.scale(b.mass / all));
        let p = self.bodies.iter().fold(Vec3::ZERO, |s, b| s + b.vel.scale(b.mass / self.centre));
        (self.middle.0 + self.middle.1.scale(self.time()) - off, self.middle.1 - p)
    }

    /// Put the bodies back where the caller had them. Only while each is still
    /// one of the caller's own: false if a meeting changed any.
    pub fn give(&self, bodies: &mut [Body]) -> bool {
        if self.met > 0 || bodies.len() != self.bodies.len() + 1 {
            return false;
        }
        let (q, _) = self.centre_at();
        // The caller's books are of mass times speed, so the heavy one's balances
        // the others' speeds and not their pushes: taken up and put back every
        // frame, the difference (3e-8 at the Earth) would be a kick a frame.
        let mut v = self.middle.1;
        for x in &self.bodies {
            let own = speed_of(G * self.centre, x.pos, x.vel);
            let b = &mut bodies[x.id as usize];
            b.pos = q + x.pos;
            b.vel = self.middle.1 + own;
            v -= own.scale(x.mass / self.centre);
        }
        bodies[self.heavy].pos = q;
        bodies[self.heavy].vel = v;
        true
    }

    /// Bodies out of what is being followed (into the heavy one, or away for
    /// good), by the caller's own rule. Their energy is booked.
    pub fn drop_where(&mut self, gone: impl Fn(&Moving) -> bool) -> usize {
        let n = self.bodies.len();
        if self.bodies.iter().any(&gone) {
            let was = self.energy();
            self.bodies.retain(|b| !gone(b));
            self.booked += self.energy() - was;
            self.pull.clear();
        }
        n - self.bodies.len()
    }

    /// One long step.
    pub fn step(&mut self, meetings: &mut impl Meetings) {
        self.rank();
        let deep = self.bodies.iter().map(|b| b.rank).max().unwrap_or(0);
        self.pull.resize_with(deep as usize + 1, || None);
        let met = self.met;
        self.at_rank(0, deep, (self.time(), self.dt), meetings);
        if self.met > met {
            self.bodies.retain(|b| b.mass > 0.0);
            let here: std::collections::BTreeSet<u64> = self.bodies.iter().map(|b| b.id).collect();
            self.quiet.retain(|k, _| here.contains(&k.0) && here.contains(&k.1));
            self.pull.clear();
        }
        self.steps += 1;
    }

    /// One step of rank `k`: what those of it give and are given, and within
    /// it two steps of the next. The quickest hold the coasting, of all.
    fn at_rank(&mut self, k: u32, deep: u32, span: (f64, f64), meetings: &mut impl Meetings) {
        let half = 0.5 * span.1;
        for end in [false, true] {
            if end {
                if k == deep {
                    self.coast(deep, span, meetings);
                } else {
                    self.at_rank(k + 1, deep, (span.0, half), meetings);
                    self.at_rank(k + 1, deep, (span.0 + half, half), meetings);
                }
                self.pull[k as usize] = None;
            }
            if self.pull[k as usize].is_none() {
                let mut p = far_pull(&self.bodies, G * self.centre, span.1, k);
                // Slower pairs that are near give at this step what is between
                // their zone at the last and at this.
                if k > 0 {
                    let g: Vec<usize> = (0..self.bodies.len()).collect();
                    let slower = self.pull[k as usize - 1].as_ref().unwrap();
                    self.between_on(&g, &slower.near, k - 1, 1.0, &mut p.on);
                }
                self.pull[k as usize] = Some(p);
            }
            if !end {
                self.gather(k);
            }
            for (b, a) in self.bodies.iter_mut().zip(&self.pull[k as usize].as_ref().unwrap().on) {
                b.vel += a.scale(half);
            }
        }
    }

    /// Who may be near whom in the step of rank `k` now begun: its own pairs, and of
    /// those the slower step under way named, such as may come so near in this one.
    fn gather(&mut self, k: u32) {
        let (before, here) = self.pull.split_at_mut(k as usize);
        let p = here[0].as_mut().unwrap();
        p.near.clone_from(&p.own);
        if let Some(Some(slower)) = before.last() {
            p.near.extend(slower.near.iter().filter(|&&(i, j)| {
                let (i, j) = (i as usize, j as usize);
                let far = p.look[i] + p.look[j];
                (self.bodies[i].pos - self.bodies[j].pos).norm2() < far * far
            }));
        }
    }

    /// Everybody along their orbits, and those near one another in smaller steps.
    fn coast(&mut self, deep: u32, span: (f64, f64), meetings: &mut impl Meetings) {
        let half = 0.5 * span.1;
        self.recoil(half);
        let start = self.bodies.clone();
        coast_all(G * self.centre, &mut self.bodies, span.1);
        let look = std::mem::take(&mut self.pull[deep as usize].as_mut().unwrap().near);
        #[cfg(debug_assertions)]
        nobody_missed(&start, &self.bodies, &look, deep);
        let mut changed = false;
        for (mut g, near) in groups(&start, &self.bodies, &look, deep) {
            for &i in &g {
                self.bodies[i] = start[i];
            }
            changed |= self.shorter(&mut g, near, deep, span, meetings);
        }
        self.recoil(half);
        if changed {
            // Others now, and of other sizes: who may be near whom is asked anew
            // for every step still under way. What is gone weighs nothing until all steps meet.
            let gm = G * self.centre;
            for k in 0..deep {
                let anew = far_pull(&self.bodies, gm, span.1 * 2f64.powi((deep - k) as i32), k);
                let p = self.pull[k as usize].as_mut().unwrap();
                (p.own, p.look) = (anew.own, anew.look);
                self.gather(k);
            }
        }
    }

    /// The heavy body's own motion, which its orbiters see as theirs, and
    /// relativity's drift.
    fn recoil(&mut self, h: f64) {
        let p = self.bodies.iter().fold(Vec3::ZERO, |s, b| s + b.vel.scale(b.mass / self.centre)).scale(h);
        for b in self.bodies.iter_mut() {
            b.pos += p - b.vel.scale(2.0 * h * b.vel.norm2() / C2);
        }
    }

    /// A group of bodies near one another, over `span` (from when, how long),
    /// which is the long step `halved` so often: in two halves, each handing on
    /// to its own closer groups what is within half the zone. `near`: which of
    /// them, by place in `g`, may be within the zone of which. True if a meeting changed any; what
    /// it added is in `g` after.
    fn shorter(&mut self, g: &mut Vec<usize>, mut near: Vec<(u32, u32)>, halved: u32, span: (f64, f64), meetings: &mut impl Meetings) -> bool {
        if self.pair(g, span.1, meetings) {
            return false;
        }
        if near.iter().all(|&(i, j)| { let (p, q) = (&self.bodies[g[i as usize]], &self.bodies[g[j as usize]]); zone(p, q, halved) <= p.core.max(q.core) }) {
            return self.group(g, span, meetings);
        }
        let (gm, h) = (G * self.centre, 0.5 * span.1);
        let before = self.bodies.len();
        let mut changed = false;
        self.between(g, &near, halved, 0.5 * h);
        for part in 0..2 {
            let start: Vec<Moving> = g.iter().map(|&i| self.bodies[i]).collect();
            let mut end = start.clone();
            coast_all(gm, &mut end, h);
            let closer = groups(&start, &end, &near, halved + 1);
            for (k, &i) in g.iter().enumerate() {
                self.bodies[i] = end[k];
            }
            let mut any = false;
            for (of, look) in closer {
                let mut c: Vec<usize> = of.iter().map(|&k| g[k]).collect();
                for (&i, &k) in c.iter().zip(&of) {
                    self.bodies[i] = start[k];
                }
                if self.shorter(&mut c, look, halved + 1, (span.0 + part as f64 * h, h), meetings) {
                    any = true;
                    g.extend(c.iter().filter(|&&i| i >= before));
                }
            }
            if any {
                // Others now, and of other sizes: anyone may be near anyone.
                changed = true;
                g.sort_unstable();
                g.dedup();
                g.retain(|&i| self.bodies[i].mass > 0.0);
                let n = g.len() as u32;
                near = (0..n).flat_map(|x| (x + 1..n).map(move |y| (x, y))).collect();
            }
            // The end of one half and the start of the next are one kick.
            self.between(g, &near, halved, if part == 0 { h } else { 0.5 * h });
        }
        changed
    }

    /// What pairs of `g` give each other between a zone and its half, over `h`.
    fn between(&mut self, g: &[usize], near: &[(u32, u32)], halved: u32, h: f64) {
        let mut on = vec![Vec3::ZERO; g.len()];
        self.between_on(g, near, halved, h, &mut on);
        for (&i, v) in g.iter().zip(on) {
            self.bodies[i].vel += v;
        }
    }

    fn between_on(&self, g: &[usize], near: &[(u32, u32)], halved: u32, h: f64, on: &mut [Vec3]) {
        for &(i, j) in near {
            let (p, q) = (&self.bodies[g[i as usize]], &self.bodies[g[j as usize]]);
            let (wide, narrow) = (zone(p, q, halved), zone(p, q, halved + 1));
            let r2 = (p.pos - q.pos).norm2();
            // All of what is in the inner tenth is the narrow zone's too.
            if wide <= narrow || r2 >= wide * wide || r2 <= 0.01 * narrow * narrow {
                continue;
            }
            let (d, w) = held_back(p, q, wide);
            let w = (w - held_back(p, q, narrow).1) * h;
            on[i as usize] += d.scale(w * q.mass);
            on[j as usize] -= d.scale(w * p.mass);
        }
    }

    /// A group of bodies in each other's small steps, over `span`. True if a
    /// meeting changed any of them.
    fn group(&mut self, g: &mut Vec<usize>, span: (f64, f64), meetings: &mut impl Meetings) -> bool {
        let gm = G * self.centre;
        let (began, dt) = span;
        let mut changed = false;
        let mut done = 0.0;
        let mut a = Vec::new();
        near_pull(&self.bodies, g, &mut a);
        let mut closing: Vec<bool> = Vec::new();
        while done < dt {
            // What is left of the long step shared out evenly at this pace: a
            // stub at its end, and none at its start, is not the same backwards.
            let left = dt - done;
            let cuts = (left / pace(&self.bodies, g).max(1e-12 * dt)).ceil().max(1.0);
            let h = left / cuts;
            let n = g.len();
            closing.clear();
            for x in 0..n {
                for y in x + 1..n {
                    let (p, q) = (&self.bodies[g[x]], &self.bodies[g[y]]);
                    closing.push((q.pos - p.pos).dot(q.vel - p.vel) < 0.0);
                }
            }
            for (k, &i) in g.iter().enumerate() {
                let b = &mut self.bodies[i];
                if b.mass > 0.0 {
                    b.vel += a[k].scale(0.5 * h);
                    let h = h * runs(gm, b.pos, b.vel);
                    along(gm, &mut b.pos, &mut b.vel, h);
                }
            }
            self.fine += 1;
            done = if cuts <= 1.0 { dt } else { done + h };
            near_pull(&self.bodies, g, &mut a);
            for (k, &i) in g.iter().enumerate() {
                self.bodies[i].vel += a[k].scale(0.5 * h);
            }
            let (mut any, mut at) = (false, 0);
            for x in 0..n {
                for y in x + 1..n {
                    let was_closing = closing[at];
                    at += 1;
                    let (p, q) = (self.bodies[g[x]], self.bodies[g[y]]);
                    if p.mass <= 0.0 || q.mass <= 0.0 {
                        continue;
                    }
                    let (d, u) = (q.pos - p.pos, q.vel - p.vel);
                    let (r, fast) = (d.norm(), u.norm());
                    let touching = r < p.radius + q.radius;
                    let turned = was_closing && d.dot(u) >= 0.0;
                    if !(touching || turned && r < meetings.within(&p, &q)) || self.is_quiet(&p, &q, r, fast) {
                        continue;
                    }
                    let met = Meeting { time: began + done, a: p, b: q, touching };
                    let Some(pieces) = meetings.meet(&met) else {
                        meetings.after(&met, &[p, q]);
                        self.quiet.insert((p.id.min(q.id), p.id.max(q.id)), (r, fast));
                        continue;
                    };
                    let was = self.energy_of_whole();
                    let m = p.mass + q.mass;
                    let (mq, mv) = (
                        (p.pos.scale(p.mass) + q.pos.scale(q.mass)).scale(1.0 / m),
                        (p.vel.scale(p.mass) + q.vel.scale(q.mass)).scale(1.0 / m),
                    );
                    self.bodies[g[x]].mass = 0.0;
                    self.bodies[g[y]].mass = 0.0;
                    let mut left = Vec::with_capacity(pieces.len());
                    for (k, s) in pieces.iter().enumerate() {
                        let id = self.ids;
                        self.ids += 1;
                        let (pos, vel) = (mq + s.pos, mv + s.vel);
                        let (reach, core) = self.reach(s.mass, s.radius, mq, mv);
                        let new = Moving { pos, vel, mass: s.mass, radius: s.radius, id, reach, core, rank: p.rank.max(q.rank) };
                        left.push(new);
                        match k {
                            0 => self.bodies[g[x]] = new,
                            1 => self.bodies[g[y]] = new,
                            _ => {
                                self.bodies.push(new);
                                g.push(self.bodies.len() - 1);
                            }
                        }
                    }
                    meetings.after(&met, &left);
                    self.booked += self.energy_of_whole() - was;
                    self.met += 1;
                    any = true;
                }
            }
            if any {
                near_pull(&self.bodies, g, &mut a);
                changed = true;
            }
        }
        changed
    }

    /// Whether these two have passed before with nothing to show for it, and
    /// this pass is no harder on either. The pull across a body goes as
    /// 1/near^3, and the kick it adds up to as that by how long they are near,
    /// 1/(near^2 fast). Not `fast` alone: a moon whose lowest point the star
    /// lifts is slower there, and pulled less.
    fn is_quiet(&self, p: &Moving, q: &Moving, near: f64, fast: f64) -> bool {
        self.quiet.get(&(p.id.min(q.id), p.id.max(q.id))).is_some_and(|x| HARDER * near.powi(3) > x.0.powi(3) && HARDER * near * near * fast > x.0 * x.0 * x.1)
    }

    /// Two bound close together with no other near: along their exact orbit
    /// about each other, and their middle round the heavy one. The pull across
    /// so small an orbit is left out (under 1e-3 of their own). False if they
    /// will meet, or are not such a pair.
    fn pair(&mut self, g: &[usize], dt: f64, meetings: &impl Meetings) -> bool {
        let &[i, j] = g else { return false };
        let (p, q) = (self.bodies[i], self.bodies[j]);
        let (m, d, u) = (p.mass + q.mass, q.pos - p.pos, q.vel - p.vel);
        let gm = G * m;
        let (a, e) = ellipse(gm, d, u);
        // The hold of a pair on each other, not how wide its hand-over is.
        let own = p.pos.norm() * (m / (3.0 * self.centre)).cbrt();
        let near = a * (1.0 - e);
        if a <= 0.0 || a * (1.0 + e) > 0.1 * own || a * (1.0 + e) > 0.1 * p.core.max(q.core) || near <= p.radius + q.radius {
            return false;
        }
        let fast = (gm / a * (1.0 + e) / (1.0 - e)).sqrt();
        if near < meetings.within(&p, &q) && !self.is_quiet(&p, &q, near, fast) {
            return false;
        }
        let (mut mq, mut mv) = (p.pos + d.scale(q.mass / m), p.vel + u.scale(q.mass / m));
        let own = dt * runs(G * self.centre, mq, mv);
        along(G * self.centre, &mut mq, &mut mv, own);
        let (mut d, mut u) = (d, u);
        along(gm, &mut d, &mut u, dt % (std::f64::consts::TAU * (a.powi(3) / gm).sqrt()));
        self.bodies[i].pos = mq - d.scale(q.mass / m);
        self.bodies[i].vel = mv - u.scale(q.mass / m);
        self.bodies[j].pos = mq + d.scale(p.mass / m);
        self.bodies[j].vel = mv + u.scale(p.mass / m);
        true
    }

    fn energy_of_whole(&self) -> f64 {
        if self.bodies.iter().all(|b| b.mass > 0.0) {
            return self.energy();
        }
        let mut o = self.clone();
        o.bodies.retain(|b| b.mass > 0.0);
        o.energy()
    }

    /// Everything needed to go on to the same bit.
    pub fn put(&self, w: &mut crate::wire::Writer) {
        w.f64(self.centre);
        w.vec3(self.middle.0);
        w.vec3(self.middle.1);
        w.u64(self.heavy as u64);
        w.u64(self.steps);
        w.f64(self.dt);
        w.u32(self.halvings);
        w.f64(self.before);
        w.u64(self.ids);
        w.f64(self.booked);
        w.u64(self.met);
        w.u64(self.fine);
        w.f64(self.base.unwrap_or(0.0));
        w.u64(self.moves);
        w.seq(self.bodies.len());
        for b in &self.bodies {
            w.vec3(b.pos);
            w.vec3(b.vel);
            w.f64(b.mass);
            w.f64(b.radius);
            w.u64(b.id);
            w.f64(b.reach);
            w.f64(b.core);
            w.u32(b.rank);
        }
        w.seq(self.quiet.len());
        for (k, x) in &self.quiet {
            w.u64(k.0);
            w.u64(k.1);
            w.f64(x.0);
            w.f64(x.1);
        }
    }

    pub fn get(r: &mut crate::wire::Reader) -> crate::wire::Result<Orbits> {
        let mut o = Orbits {
            centre: r.f64()?,
            middle: (r.vec3()?, r.vec3()?),
            heavy: r.u64()? as usize,
            steps: r.u64()?,
            dt: r.f64()?,
            halvings: r.u32()?,
            before: r.f64()?,
            ids: r.u64()?,
            booked: r.f64()?,
            met: r.u64()?,
            fine: r.u64()?,
            base: Some(r.f64()?).filter(|b| *b > 0.0),
            moves: r.u64()?,
            bodies: Vec::new(),
            quiet: Default::default(),
            pull: Vec::new(),
        };
        for _ in 0..r.seq("orbiting bodies", 92)? {
            o.bodies.push(Moving { pos: r.vec3()?, vel: r.vec3()?, mass: r.f64()?, radius: r.f64()?, id: r.u64()?, reach: r.f64()?, core: r.f64()?, rank: r.u32()? });
        }
        for _ in 0..r.seq("quiet passes", 32)? {
            let k = (r.u64()?, r.u64()?);
            o.quiet.insert(k, (r.f64()?, r.f64()?));
        }
        Ok(o)
    }
}

/// The time a body takes to go round, as fast as it goes where it is nearest.
fn turn(gm: f64, b: &Moving) -> f64 {
    let (a, e) = ellipse(gm, b.pos, b.vel);
    let q = if a > 0.0 { a * (1.0 - e) } else { b.pos.norm() };
    std::f64::consts::TAU * (q.max(b.radius).powi(3) / gm).sqrt()
}

/// How fast time runs along an orbit in the first piece of relativity: a
/// second there is this many.
fn runs(gm: f64, pos: Vec3, vel: Vec3) -> f64 {
    1.0 + 3.0 * (0.5 * vel.norm2() - gm / pos.norm()) / C2
}

/// The second piece: a pull that goes as 1/r^3, m/s^2.
fn bent(gm: f64, pos: Vec3) -> Vec3 {
    let r2 = pos.norm2();
    pos.scale(-2.0 * gm * gm / (C2 * r2 * r2))
}

/// Speed, from momentum over mass.
pub fn speed_of(gm: f64, pos: Vec3, push: Vec3) -> Vec3 {
    push.scale(1.0 - (0.5 * push.norm2() + 3.0 * gm / pos.norm()) / C2)
}

/// Momentum over mass, from speed: [`speed_of`] the other way, to rounding.
pub fn push_of(gm: f64, pos: Vec3, vel: Vec3) -> Vec3 {
    let mut p = vel;
    for _ in 0..50 {
        let next = vel.scale(1.0 / (1.0 - (0.5 * p.norm2() + 3.0 * gm / pos.norm()) / C2));
        let done = next == p;
        p = next;
        if done {
            break;
        }
    }
    p
}

/// Half the long axis (negative if it is on its way out for good) and how
/// stretched it is, of an orbit about something that pulls by `gm`.
pub fn ellipse(gm: f64, pos: Vec3, vel: Vec3) -> (f64, f64) {
    let a = 1.0 / (2.0 / pos.norm() - vel.norm2() / gm);
    (a, (1.0 - pos.cross(vel).norm2() / (gm * a)).max(0.0).sqrt())
}

/// One over the distance, and inside touching that of two balls overlapped: the
/// pull falls off evenly to nothing at the middle.
fn well(r: f64, touch: f64) -> f64 {
    if r >= touch { 1.0 / r } else { (1.5 - 0.5 * (r / touch).powi(2)) / touch }
}

/// Along an orbit about something that pulls by `gm`, exactly, however long.
/// Universal variables, so round, stretched and open orbits are one case.
pub fn along(gm: f64, pos: &mut Vec3, vel: &mut Vec3, dt: f64) {
    if dt < 0.0 {
        *vel = vel.scale(-1.0);
        along(gm, pos, vel, -dt);
        *vel = vel.scale(-1.0);
        return;
    }
    let (r0, v2, u) = (pos.norm(), vel.norm2(), pos.dot(*vel));
    let b = 2.0 * gm / r0 - v2;
    let mut dt = dt;
    let mut s = dt / r0;
    s -= 0.5 * u * s * s / r0;
    let (mut lo, mut hi) = (0.0, f64::INFINITY);
    if !(b * s * s < 0.5 && (u * s / r0).abs() < 0.5) {
        // Far enough round that a guess may be wild. Whole turns are nothing,
        // and `s` cannot outrun a body that stayed where it is nearest.
        if b > 0.0 {
            dt %= std::f64::consts::TAU * gm / (b * b.sqrt());
        }
        let (h2, e) = (pos.cross(*vel).norm2(), ellipse(gm, *pos, *vel).1);
        hi = dt * gm * (1.0 + e) / h2;
        s = (dt / r0).min(0.5 * hi);
    }
    let (mut g1, mut g2, mut g3, mut r) = (0.0, 0.0, 0.0, r0);
    for _ in 0..200 {
        let x = b * s * s;
        let (c2, c3) = stumpff(x);
        g2 = s * s * c2;
        g3 = s * s * s * c3;
        g1 = s - b * g3;
        let f = r0 * g1 + u * g2 + gm * g3 - dt;
        r = r0 + u * g1 + (gm - r0 * b) * g2;
        // Time only grows with `s`, so what is too far stays too far.
        if f > 0.0 { hi = s } else { lo = s }
        let ds = -f / r;
        if ds.abs() <= 1e-9 * s.abs() {
            // The next would change it by under a part in 10^17: carried by
            // the slopes in hand.
            g3 += g2 * ds;
            g2 += g1 * ds;
            g1 += (1.0 - b * g2) * ds;
            r = r0 + u * g1 + (gm - r0 * b) * g2;
            break;
        }
        s += ds;
        if !(s > lo && s < hi) {
            s = 0.5 * (lo + hi);
        }
    }
    // Written as changes, so a short step does not round what it hardly moves.
    let (f, g) = (-gm * g2 / r0, dt - gm * g3);
    let (df, dg) = (-gm * g1 / (r0 * r), -gm * g2 / r);
    let (q, v) = (*pos, *vel);
    *pos += q.scale(f) + v.scale(g);
    *vel += q.scale(df) + v.scale(dg);
}

/// (1 - cos sqrt x)/x and (sqrt x - sin sqrt x)/sqrt(x)^3, through zero.
fn stumpff(x: f64) -> (f64, f64) {
    if x.abs() < 0.5 {
        return series(x);
    }
    if x > 0.0 {
        let k = x.sqrt();
        ((1.0 - k.cos()) / x, (k - k.sin()) / (x * k))
    } else {
        let k = (-x).sqrt();
        ((1.0 - k.cosh()) / x, (k.sinh() - k) / (-x * k))
    }
}

/// Good to the last bit for |x| < 0.5.
#[inline(always)]
fn series(x: f64) -> (f64, f64) {
    let c2 = 0.5 * (1.0 - x / 12.0 * (1.0 - x / 30.0 * (1.0 - x / 56.0 * (1.0 - x / 90.0 * (1.0 - x / 132.0 * (1.0 - x / 182.0))))));
    let c3 = (1.0 - x / 20.0 * (1.0 - x / 42.0 * (1.0 - x / 72.0 * (1.0 - x / 110.0 * (1.0 - x / 156.0 * (1.0 - x / 210.0)))))) / 6.0;
    (c2, c3)
}

/// Every body along its orbit, four at a time where a short series is enough.
fn coast_all(gm: f64, b: &mut [Moving], dt: f64) {
    let mut left = 0;
    for c in b.chunks_exact_mut(LANES) {
        left += LANES;
        if !four(gm, c, dt) {
            for x in c.iter_mut() {
                let dt = dt * runs(gm, x.pos, x.vel);
                along(gm, &mut x.pos, &mut x.vel, dt);
            }
        }
    }
    for x in &mut b[left..] {
        let dt = dt * runs(gm, x.pos, x.vel);
        along(gm, &mut x.pos, &mut x.vel, dt);
    }
}

direct::wide! {
/// False, and nothing done, if any of the four has too far to go.
fn four(gm: f64, c: &mut [Moving], dt: f64) -> bool {
    type L = [f64; LANES];
    let c: &mut [Moving; LANES] = c.try_into().unwrap();
    let f = |g: &dyn Fn(&Moving) -> f64| -> L { [g(&c[0]), g(&c[1]), g(&c[2]), g(&c[3])] };
    let q = [f(&|x| x.pos.x), f(&|x| x.pos.y), f(&|x| x.pos.z)];
    let v = [f(&|x| x.vel.x), f(&|x| x.vel.y), f(&|x| x.vel.z)];
    let (mut r0, mut b, mut t, mut u, mut s) = ([0.0; LANES], [0.0; LANES], [0.0; LANES], [0.0; LANES], [0.0; LANES]);
    let mut far = 0.0f64;
    for k in 0..LANES {
        r0[k] = (q[0][k] * q[0][k] + q[1][k] * q[1][k] + q[2][k] * q[2][k]).sqrt();
        b[k] = 2.0 * gm / r0[k] - (v[0][k] * v[0][k] + v[1][k] * v[1][k] + v[2][k] * v[2][k]);
        u[k] = q[0][k] * v[0][k] + q[1][k] * v[1][k] + q[2][k] * v[2][k];
        t[k] = dt * (1.0 - 1.5 * b[k] / C2);
        s[k] = t[k] / r0[k];
        let w = u[k] / r0[k];
        s[k] -= 0.5 * w * s[k] * s[k];
        far = far.max((b[k] * s[k] * s[k]).abs()).max((w * s[k]).abs());
    }
    if !(far < 0.2) {
        return false;
    }
    let (mut g1, mut g2, mut g3, mut r, mut ds) = ([0.0; LANES], [0.0; LANES], [0.0; LANES], r0, [0.0; LANES]);
    for _ in 0..4 {
        for k in 0..LANES {
            let (c2, c3) = series(b[k] * s[k] * s[k]);
            g2[k] = s[k] * s[k] * c2;
            g3[k] = s[k] * s[k] * s[k] * c3;
            g1[k] = s[k] - b[k] * g3[k];
            let f = r0[k] * g1[k] + u[k] * g2[k] + gm * g3[k] - t[k];
            r[k] = r0[k] + u[k] * g1[k] + (gm - r0[k] * b[k]) * g2[k];
            ds[k] = -f / r[k];
            s[k] += ds[k];
        }
    }
    let mut good = true;
    for k in 0..LANES {
        good &= ds[k].abs() < 1e-9 * s[k].abs();
    }
    if !good {
        return false;
    }
    for k in 0..LANES {
        g3[k] += g2[k] * ds[k];
        g2[k] += g1[k] * ds[k];
        g1[k] += (1.0 - b[k] * g2[k]) * ds[k];
        r[k] = r0[k] + u[k] * g1[k] + (gm - r0[k] * b[k]) * g2[k];
        let (f, g) = (-gm * g2[k] / r0[k], t[k] - gm * g3[k]);
        let (df, dg) = (-gm * g1[k] / (r0[k] * r[k]), -gm * g2[k] / r[k]);
        let (p, w) = (v3(q[0][k], q[1][k], q[2][k]), v3(v[0][k], v[1][k], v[2][k]));
        c[k].pos = p + (p.scale(f) + w.scale(g));
        c[k].vel = w + (p.scale(df) + w.scale(dg));
    }
    true
}
}

/// How much of a pair's pull the long step carries, and its slope.
fn share(d: f64, reach: f64) -> (f64, f64) {
    let y = (d / reach - 0.1) / 0.9;
    if y >= 1.0 {
        return (1.0, 0.0);
    }
    if y <= 0.0 {
        return (0.0, 0.0);
    }
    let z = 2.0 * y * y - 2.0 * y + 1.0;
    (y * y / z, (2.0 * y * z - y * y * (4.0 * y - 2.0)) / (z * z) / (0.9 * reach))
}

/// What a step of one rank gives: every pull of a pair whose quicker is of it, but
/// the close pairs' own part. And which of those may come within reach before the next.
#[derive(Debug, Clone)]
struct Pull {
    on: Vec<Vec3>,
    /// Who may be near whom in the step under way.
    near: Vec<(u32, u32)>,
    /// Of those, the pairs whose quicker is of this rank.
    own: Vec<(u32, u32)>,
    /// How far each looks for others over this step.
    look: Vec<f64>,
}

fn far_pull(b: &[Moving], gm: f64, dt: f64, rank: u32) -> Pull {
    // The quickest first, so that each has only its like and slower ones after it.
    let mut order: Vec<u32> = (0..b.len() as u32).filter(|&i| b[i as usize].rank <= rank).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(b[i as usize].rank));
    let own = order.iter().take_while(|&&i| b[i as usize].rank == rank).count();
    let axis = b.iter().fold(Vec3::ZERO, |s, x| s + x.pos.cross(x.vel).scale(x.mass));
    let axis = axis.scale(1.0 / axis.norm().max(f64::MIN_POSITIVE));
    let reach: Vec<f64> = b.iter().map(|b| {
        // Two close by go past each other by how each goes past what is on a
        // round orbit there, and by those round orbits' own turn and slip: under
        // twice the angle they turn through, of how far apart the two are.
        let r = b.pos.norm();
        let turns = (gm / (r * r * r)).sqrt();
        let own = (b.vel - axis.cross(b.pos).scale(turns)).norm();
        let left = 1.0 - 2.0 * turns * dt;
        if left > 0.3 { 1.1 * (b.zone(rank) + dt * own) / left } else { f64::INFINITY }
    }).collect();
    let (got, look) = direct::pulls_of(order.len(), 0..own, 0.0, |i| {
        let i = order[i] as usize;
        (b[i].pos, b[i].mass, reach[i])
    });
    // The few close ones were given in full: take back the part that is not
    // this step's.
    let mut on = vec![Vec3::ZERO; b.len()];
    for (&i, a) in order.iter().zip(got) {
        on[i as usize] = a;
    }
    let look: Vec<(u32, u32)> = look.iter().map(|&(i, j)| {
        let (i, j) = (order[i as usize], order[j as usize]);
        (i.min(j), i.max(j))
    }).collect();
    for &(i, j) in &look {
        let (i, j) = (i as usize, j as usize);
        let zone = zone(&b[i], &b[j], rank);
        if (b[i].pos - b[j].pos).norm() < zone {
            let (d, k) = held_back(&b[i], &b[j], zone);
            on[i] -= d.scale(k * b[j].mass);
            on[j] += d.scale(k * b[i].mass);
        }
    }
    for (a, x) in on.iter_mut().zip(b) {
        if x.rank == rank {
            *a += bent(gm, x.pos);
        }
    }
    Pull { on, near: Vec::new(), own: look, look: reach }
}

/// The part of a close pair's full pull (over distance, times G) that the
/// steps inside a zone give, from `p` towards `q`.
fn held_back(p: &Moving, q: &Moving, zone: f64) -> (Vec3, f64) {
    let d = q.pos - p.pos;
    let r = d.norm();
    let (k, s) = share(r, zone);
    if k >= 1.0 {
        return (d, 0.0);
    }
    (d, G * ((1.0 - k) / (r * r) + s / r) / r)
}

/// The pulls inside a group that the small steps give.
fn near_pull(b: &[Moving], g: &[usize], a: &mut Vec<Vec3>) {
    a.clear();
    a.resize(g.len(), Vec3::ZERO);
    for x in 0..g.len() {
        for y in x + 1..g.len() {
            let (p, q) = (&b[g[x]], &b[g[y]]);
            if p.mass <= 0.0 || q.mass <= 0.0 {
                continue;
            }
            let (d, touch) = (q.pos - p.pos, p.radius + q.radius);
            let r = d.norm();
            let core = p.core.max(q.core);
            if r >= core {
                continue;
            }
            let w = if r < touch { G / (touch * touch * touch) } else { held_back(p, q, core).1 };
            a[x] += d.scale(w * q.mass);
            a[y] -= d.scale(w * p.mass);
        }
    }
}

/// The next small step: a part of the time the quickest pair takes to change,
/// as it will be at the step's middle, from places and speeds at one moment.
/// Nothing in it switches: the times to pass and to fall are blended, and so
/// are the pairs, since each switch is a small kick always the same way.
fn pace(b: &[Moving], g: &[usize]) -> f64 {
    let (mut sum, mut slope) = (0.0, 0.0);
    for x in 0..g.len() {
        for y in x + 1..g.len() {
            let (p, q) = (&b[g[x]], &b[g[y]]);
            if p.mass <= 0.0 || q.mass <= 0.0 {
                continue;
            }
            let (d, u, gm) = (q.pos - p.pos, q.vel - p.vel, G * (p.mass + q.mass));
            let touch = p.radius + q.radius;
            let r2 = d.norm2().max(touch * touch);
            let (pass, fall) = (PASSING * u.norm2() / r2, gm / (r2 * r2.sqrt()));
            // One over the pair's time squared, and how that changes.
            let w = pass + fall;
            let turn = -d.dot(u) / r2 * (2.0 * pass + (3.0 + 2.0 * PASSING) * fall);
            sum += w * w;
            slope += 2.0 * w * turn;
        }
    }
    if sum <= 0.0 {
        // One body left of a pair that joined: nothing hurries it.
        return f64::INFINITY;
    }
    let time = 1.0 / sum.sqrt().sqrt();
    let grows = -0.25 * time * slope / sum;
    FINE * time / (1.0 - 0.5 * FINE * grows).max(0.5)
}

/// Bodies near one another, and which pairs of them.
type Group = (Vec<usize>, Vec<(u32, u32)>);

/// Who comes within reach of whom in this step, gathered: of the pairs worth
/// looking at, those whose straight paths over it come within a tenth more than
/// their zone. The bend of the two paths apart, over a step, is far less. With
/// each group, which of its pairs those are, by their places in it.
fn groups(start: &[Moving], end: &[Moving], look: &[(u32, u32)], halved: u32) -> Vec<Group> {
    fn top(g: &mut [usize], mut i: usize) -> usize {
        while g[i] != i {
            g[i] = g[g[i]];
            i = g[i];
        }
        i
    }
    let mut of: Vec<usize> = Vec::new();
    let mut met = Vec::new();
    for &(i, j) in look {
        let (i, j) = (i as usize, j as usize);
        if meet_in(start, end, i, j, halved) {
            met.push((i as u32, j as u32));
            if of.is_empty() {
                of = (0..start.len()).collect();
            }
            let (x, y) = (top(&mut of, i), top(&mut of, j));
            of[x.max(y)] = x.min(y);
        }
    }
    if of.is_empty() {
        return Vec::new();
    }
    // In the order of each group's first, and each group's own in order.
    let mut size = vec![0u32; of.len()];
    for i in 0..of.len() {
        size[top(&mut of, i)] += 1;
    }
    let mut sets: Vec<Group> = Vec::new();
    let (mut which, mut place) = (vec![0u32; of.len()], vec![0u32; of.len()]);
    for i in 0..of.len() {
        let g = top(&mut of, i);
        if size[g] < 2 {
            continue;
        }
        if g == i {
            which[i] = sets.len() as u32;
            sets.push((Vec::with_capacity(size[g] as usize), Vec::new()));
        }
        which[i] = which[g];
        let set = &mut sets[which[g] as usize].0;
        place[i] = set.len() as u32;
        set.push(i);
    }
    for (i, j) in met {
        sets[which[i as usize] as usize].1.push((place[i as usize], place[j as usize]));
    }
    sets
}

fn meet_in(start: &[Moving], end: &[Moving], i: usize, j: usize, halved: u32) -> bool {
    let (d, e) = (start[j].pos - start[i].pos, end[j].pos - end[i].pos);
    let along = e - d;
    let l2 = along.norm2();
    let at = if l2 > 0.0 { (-d.dot(along) / l2).clamp(0.0, 1.0) } else { 0.0 };
    let far = 1.1 * zone(&start[i], &start[j], halved);
    (d + along.scale(at)).norm2() < far * far
}

/// That the pairs worth looking at are all there are.
#[cfg(debug_assertions)]
fn nobody_missed(start: &[Moving], end: &[Moving], look: &[(u32, u32)], halved: u32) {
    let look: std::collections::BTreeSet<_> = look.iter().collect();
    for i in 0..start.len() {
        for j in i + 1..start.len() {
            assert!(start[i].mass <= 0.0 || start[j].mass <= 0.0 || !meet_in(start, end, i, j, halved) || look.contains(&(i as u32, j as u32)), "a pair came near unlooked for");
        }
    }
}
