//! One world being looked at: what is known of it, where from, and what has been
//! asked of it.
//!
//! The window and the off-screen tests both go through this, so what a test
//! looks at is what a person sees.

use std::collections::HashSet;

use phys::ids::PathKey;
use phys::math::{v3, Vec3};
use phys::state::BodyKind;
use phys::units::Tier;
use phys::view::Described;
use phys::watch::{Ask, Eye, Hello};

use crate::camera::{Camera, Thing};
use crate::client::{Arrival, Known};
use crate::crowd::Met;
use crate::hud::{Line as Say, Said, Tone};
use crate::net::Line;
use crate::optics::Optics;
use crate::picture::{compose, pick, Choices, Hit, Lamp, Picture};

/// Half-angle past which a body is asked to be made a node, so that what is in
/// it can be seen, radians.
const CLOSE: f64 = 0.12;

/// What the hands are doing this frame.
#[derive(Debug, Clone, Copy, Default)]
pub struct Hands {
    /// Right, up and forward, each -1 to 1.
    pub fly: [f64; 3],
    /// Mouse, in radians: turning the head, and going round what is in the
    /// middle.
    pub look: [f64; 2],
    pub orbit: [f64; 2],
    /// Notches of the wheel, in.
    pub wheel: f64,
    /// Roll, for where there is no up.
    pub roll: f64,
    /// 1 as it comes; more is faster.
    pub hurry: f64,
}

pub struct Session {
    pub id: u64,
    pub hello: Hello,
    line: Option<Line>,
    /// Why there will be no more of it, once there will not.
    pub over: Option<String>,
    pub known: Known,
    pub camera: Option<Camera>,
    ask: Ask,
    said: Option<Ask>,
    pub paused: bool,
    pub rate: f64,
    pub lamp: Lamp,
    /// See everything where it was and as it was when the light that is here now
    /// left it, and not as it is (`past`).
    pub by_light: bool,
    /// Have pictures with nothing drawn together, or nothing left out
    /// (`Choices`).
    pub single: bool,
    pub whole: bool,
    /// What a drag started going round, in the frame of the node it is by.
    pivot: Option<(Thing, Vec3)>,
    resolved: HashSet<(PathKey, u32)>,
    /// What was in the middle of the last picture.
    middle: Option<Hit>,
    nearest: f64,
    room: f64,
    /// How far under water the camera is, if it is, m.
    under: Option<f64>,
    pub speed: f64,
    /// Bytes of the last scene.
    pub bytes: usize,
}

impl Session {
    pub fn new(id: u64, hello: Hello, line: Option<Line>) -> Session {
        Session {
            id,
            hello,
            line,
            over: None,
            known: Known::default(),
            camera: None,
            ask: Ask { shown: false, ..Ask::default() },
            said: None,
            paused: false,
            rate: 1.0,
            lamp: Lamp::IfDark,
            by_light: false,
            single: false,
            whole: false,
            pivot: None,
            resolved: HashSet::new(),
            middle: None,
            nearest: 1.0,
            room: 1.0,
            under: None,
            speed: 0.0,
            bytes: 0,
        }
    }

    pub fn take(&mut self, a: Arrival) {
        self.bytes = a.bytes;
        if let Some(c) = &mut self.camera {
            c.before(&self.known);
        }
        self.known.take(a);
        match &mut self.camera {
            Some(c) => {
                c.after(&self.known);
                c.step(&self.known, 0.0);
                // What it stood by is not here any more.
                if c.pose(&self.known).is_none() {
                    self.camera = self.first_look();
                }
            }
            None => self.camera = self.first_look(),
        }
    }

    /// Go on looking from where `was` did, at the same world come back.
    pub fn resume(&mut self, was: &Session) -> bool {
        // A test is begun again, and is not the same one.
        let same = was.over.is_some() && was.hello.steerable && self.hello.steerable && was.hello.name == self.hello.name;
        if same {
            self.camera = was.camera.clone();
            (self.rate, self.lamp) = (was.rate, was.lamp);
        }
        if self.hello.name == was.hello.name {
            self.by_light = was.by_light;
        }
        same
    }

    pub fn finish(&mut self, why: String) {
        self.line = None;
        self.over = Some(why);
    }

    /// Where to start: where the world was already being looked at from, if
    /// anywhere, or else back from all of it.
    fn first_look(&self) -> Option<Camera> {
        let frame = self.known.frame()?;
        let eye = self.hello.observers.iter().find(|e| self.known.has(e.anchor));
        let Some(e) = eye else {
            // The whole of what it is about, from a little above.
            let whole = self.known.get(self.hello.root).or_else(|| self.known.nodes.values().filter(|h| self.known.has(h.facts.key)).max_by(|a, b| a.facts.radius.total_cmp(&b.facts.radius)));
            let (key, r) = whole.map(|h| (h.facts.key, h.facts.radius)).unwrap_or((frame, 1.0));
            let from = v3(0.35, -0.85, 0.45).unit();
            let mut c = Camera::new(key, from.scale(2.6 * r), Vec3::ZERO - from, v3(0.0, 0.0, 1.0));
            c.after(&self.known);
            return Some(c);
        };
        // An eye inside what it is linked to, or that looks no way at all, has
        // only said what it is about: stand back from that.
        let r = self.known.get(e.anchor).map(|h| h.facts.radius).unwrap_or(1.0);
        if !(e.look.norm() > 0.5) || e.at.norm() < 0.5 * r {
            let mut c = Camera::new(e.anchor, Vec3::ZERO, v3(0.0, 0.0, 1.0), v3(0.0, 1.0, 0.0));
            let sky = c.up(&self.known).unwrap_or(v3(0.0, 0.0, 1.0));
            c = Camera::new(e.anchor, Vec3::ZERO, sky, v3(0.0, 1.0, 0.0));
            let side = c.turn.rotate(v3(0.0, -1.0, 0.0));
            let back = (sky.scale(0.62) + side.scale(0.78)).unit();
            c = Camera::new(e.anchor, back.scale(2.1 * r), Vec3::ZERO - back, sky);
            c.after(&self.known);
            return Some(c);
        }
        // Something loose in space is gone along with, or it is out of sight in
        // a frame; ground carries whoever is over it.
        let loose = self.known.get(e.anchor).is_some_and(|h| h.ground().is_none());
        let up = Camera::new(e.anchor, e.at, e.look, v3(0.0, 0.0, 1.0)).up(&self.known);
        let sky = up.unwrap_or(v3(0.0, 0.0, 1.0));
        let mut c = Camera::new(e.anchor, e.at, e.look, sky);
        // An eye straight over what it looks at sees a map. Stand it to one side.
        if up.is_some() && e.look.unit().dot(sky) < -0.98 {
            let pose = c.pose(&self.known)?;
            if let Some(hit) = pick(&self.known, &pose, v3(0.0, 0.0, -1.0)) {
                let pivot = e.at + e.look.unit().scale(hit.distance);
                let side = c.turn.rotate(v3(0.0, -1.0, 0.0));
                let back = sky.scale(0.62) + (side - sky.scale(side.dot(sky))).unit().scale(0.78);
                c = Camera::new(e.anchor, pivot + back.unit().scale(1.35 * hit.distance), Vec3::ZERO - back, sky);
            }
        }
        if loose {
            c.with = Some(Thing { node: e.anchor, slot: None });
            c.step(&self.known, 0.0);
        } else {
            c.after(&self.known);
        }
        Some(c)
    }

    /// Move, and say to the world what has changed.
    pub fn step(&mut self, dt: f64, hands: &Hands, shown: bool) {
        // Before the first scene there is nothing to say how fast to go, and a
        // camera brought from before waits where it is.
        if let Some(c) = self.camera.as_mut().filter(|_| self.known.frame().is_some()) {
            let sky = c.up(&self.known);
            let unit = self.room.max(1e-7);
            let hurry = if hands.hurry > 0.0 { hands.hurry } else { 1.0 };
            self.speed = unit * 0.9 * hurry;
            let way = v3(hands.fly[0], hands.fly[1], hands.fly[2]);
            c.fly(way.scale(self.speed * dt));
            if hands.roll != 0.0 && sky.is_none() {
                c.turn = c.turn.then(phys::math::Quat::from_axis_angle(v3(0.0, 0.0, 1.0), hands.roll * dt)).unit();
            }
            if hands.look != [0.0; 2] {
                c.look(hands.look[0], hands.look[1], sky);
            }
            if hands.orbit != [0.0; 2] {
                if self.pivot.is_none() {
                    self.pivot = c.pose(&self.known).map(|pose| {
                        let hit = pick(&self.known, &pose, v3(0.0, 0.0, -1.0));
                        // Where nothing is in the middle, a place as far off as
                        // the nearest thing.
                        let at = hit.map(|h| h.distance).unwrap_or(unit);
                        let round = hit.and_then(|h| middle_of(&self.known, h.thing, pose.at));
                        let at = round.unwrap_or(pose.at + pose.turn.rotate(v3(0.0, 0.0, -at)));
                        let here = self.known.get(c.anchor).map(|h| h.place).unwrap_or(phys::view::Place { at: Vec3::ZERO, turn: phys::math::Quat::IDENTITY });
                        (Thing { node: c.anchor, slot: None }, here.turn.conjugate().rotate(at - here.at))
                    });
                }
                if let Some((t, p)) = self.pivot {
                    if t.node == c.anchor {
                        c.orbit(p, hands.orbit[0], hands.orbit[1], sky);
                    } else {
                        self.pivot = None;
                    }
                }
            } else {
                self.pivot = None;
            }
            if hands.wheel != 0.0 {
                // Never less than there is room for: water is gone into.
                let to = self.middle.map(|h| h.distance).unwrap_or(unit).clamp(unit, 60.0 * unit);
                c.fly(v3(0.0, 0.0, to * (1.0 - 0.82f64.powf(hands.wheel))));
            }
            c.step(&self.known, dt);
            c.level(sky, dt);
        }
        self.say(shown);
    }

    fn say(&mut self, shown: bool) {
        let Some(line) = &self.line else { return };
        self.ask.shown = shown;
        self.ask.paused = self.paused;
        self.ask.rate = self.rate;
        self.ask.taken = self.known.number;
        if let Some(c) = &self.camera {
            // The world has its ground where the sea stands, and it is drawn at the
            // bottom of that: to be told as much of it as is seen from here, say how
            // high over what is drawn this is.
            let up = c.up(&self.known).unwrap_or(Vec3::ZERO);
            let bed = c.pose(&self.known).map_or(0.0, |pose| crate::picture::bed_below(&self.known, pose.at));
            self.ask.eye = Eye { anchor: c.anchor, at: c.at + up.scale(bed), look: c.forward() };
        } else if let Some(e) = self.hello.observers.first() {
            self.ask.eye = *e;
        } else {
            self.ask.eye = Eye { anchor: self.hello.root, at: Vec3::ZERO, look: v3(0.0, 0.0, 1.0) };
        }
        if self.said != Some(self.ask) {
            line.ask(self.ask);
            self.said = Some(self.ask);
        }
    }

    /// One frame of the world, and stop.
    pub fn step_once(&mut self) {
        self.paused = true;
        self.ask.steps += 1;
    }

    /// As many frames a second of the world as it can, or a stated most.
    pub fn limit(&mut self, frames_a_second: f64) {
        self.ask.limit = frames_a_second;
    }

    /// Go to what is in the middle and go along with it; or, already with
    /// something, let it go.
    pub fn follow(&mut self) {
        let Some(c) = &mut self.camera else { return };
        if c.with.is_some() && self.middle.is_none_or(|m| c.with == Some(m.thing)) {
            c.with = None;
            return;
        }
        let Some(m) = self.middle else { return };
        let Some((_, r)) = m.thing.place(&self.known) else { return };
        // The ground is not gone to the middle of. Near something that wide, go
        // most of the way to the point that was looked at.
        let wide = self.known.get(m.thing.node).is_some_and(|h| h.described.is_some()) && m.thing.slot.is_none();
        if wide || m.distance < r {
            c.fly(v3(0.0, 0.0, 0.8 * m.distance));
            c.with = None;
            return;
        }
        c.go_to(&self.known, m.thing, 3.5);
        if self.hello.steerable {
            if let (Some(slot), Some(line)) = (m.thing.slot, &self.line) {
                if self.resolved.insert((m.thing.node, slot)) {
                    line.resolve(m.thing.node, slot);
                }
            }
        }
    }

    /// Back to where it began.
    pub fn reset(&mut self) {
        self.camera = self.first_look();
    }

    /// What there is to see, on a screen `wide` by `high`.
    pub fn picture(&mut self, optics: &dyn Optics, wide: u32, high: u32) -> Picture {
        let Some(c) = &self.camera else { return Picture { fov: 1.0, nearest: 1.0, exposure: 1.0, ..Default::default() } };
        let seen = c.pose(&self.known).filter(|_| self.by_light).map(|pose| self.known.by_light(c.anchor, pose));
        let p = compose(seen.as_ref().unwrap_or(&self.known), c, optics, &Choices { lamp: self.lamp, fov: c.fov, pixel: 1.0 / high.max(1) as f64, wide: wide as f64 / high.max(1) as f64, single: self.single, whole: self.whole });
        self.middle = p.middle;
        // With nothing in it there is nothing to be near, and it stays as it was:
        // an endless speed is no speed.
        if p.nearest.is_finite() {
            self.nearest = p.nearest;
            self.room = p.room;
        }
        self.under = p.under.map(|u| u.over);
        self.bring_out();
        p
    }

    /// Ask a world that may be steered for what is in whatever has come close.
    ///
    /// The ground comes up by itself, under the camera as the engine's observer
    /// (`World::approach`); a body among bodies becomes a node only when asked.
    fn bring_out(&mut self) {
        let (Some(line), Some(c)) = (&self.line, &self.camera) else { return };
        if !self.hello.steerable {
            return;
        }
        let Some(pose) = c.pose(&self.known) else { return };
        for (&key, h) in self.known.iter() {
            // Below what is a thing to look at, the ladder goes on and this
            // viewer does not: it is for the continuum and up.
            if h.specks.is_empty() || h.facts.tier >= Tier::Continuum.index() as u8 || h.ground().is_some() {
                continue;
            }
            let r = h.facts.radius;
            let dt = h.carry(self.known.instant);
            let crowd = h.crowd();
            let mut found = None;
            crowd.walk(|met| {
                let k = match met {
                    _ if found.is_some() => return false,
                    Met::Group(c) => {
                        let at = h.place.at + h.place.turn.rotate((c.at + c.vel.scale(dt as f64)).scale(r));
                        return c.most * r > CLOSE * ((at - pose.at).norm() - (c.reach + c.stray * (dt as f64).abs()) * r);
                    }
                    Met::One(i) => crowd.order[i] as usize,
                };
                let s = &h.specks[k];
                let slot = h.slot_of(k);
                if s.kind >= BodyKind::Molecule as u8 || self.known.child_in(key, slot).is_some() || self.resolved.contains(&(key, slot)) {
                    return false;
                }
                let p = s.at(dt);
                let at = h.place.at + h.place.turn.rotate(v3(p[0] as f64, p[1] as f64, p[2] as f64).scale(r));
                if s.radius as f64 * r > CLOSE * (at - pose.at).norm() {
                    found = Some(slot);
                }
                false
            });
            if let Some(slot) = found {
                self.resolved.insert((key, slot));
                line.resolve(key, slot);
                return;
            }
        }
    }

    /// The words for it.
    pub fn words(&self, optics: &dyn Optics, light: Option<bool>, help: bool, more: &[Say]) -> Said {
        let mut top: Vec<Say> = Vec::new();
        let plain = |t: String| (Tone::Plain, t);
        let quiet = |t: String| (Tone::Quiet, t);
        let state = match (&self.over, self.paused) {
            (Some(w), _) if w.is_empty() => "  finished: this is the last of it".into(),
            (Some(w), _) => format!("  stopped: {w}"),
            (None, true) => "  paused".into(),
            (None, false) => String::new(),
        };
        top.push((Tone::Bright, format!("{}{state}", self.hello.name)));
        let w = &self.known.world;
        let pace = match self.known.frame_seconds {
            s if s > 0.0 && w.frame_span > 0.0 => format!("   {} a frame, worked out in {}", duration(w.frame_span), duration(s)),
            _ => String::new(),
        };
        top.push(plain(format!("{}{pace}", duration(self.known.instant))));
        if self.hello.steerable && self.rate != 1.0 {
            top.push(plain(format!("time x {}", number(self.rate))));
        }
        if let Some(t) = self.camera.as_ref().and_then(|c| c.with).map(|t| self.describe(t, false)) {
            top.push(plain(format!("with {t}")));
        }
        if self.by_light {
            top.push(plain("seen by the light that has arrived".into()));
        }
        top.push(quiet(format!("{}{}", optics.says(), match light {
            Some(true) => ", lit by the viewer's lamp",
            Some(false) => "",
            None => ", lit by nothing",
        })));
        top.extend(more.iter().cloned());

        let mut bottom: Vec<Say> = Vec::new();
        if let Some(m) = &self.middle {
            let ago = if self.by_light { format!(", as it was {} ago", duration(m.distance / phys::units::C)) } else { String::new() };
            bottom.push((Tone::Bright, format!("{}, {} away{ago}", self.describe(m.thing, m.water), length(m.distance))));
        }
        if let Some(d) = self.under {
            bottom.push(plain(format!("{} under the surface", length(d))));
        }
        bottom.push(quiet(format!("nearest thing {}   speed {}/s", length(self.nearest), length(self.speed))));
        if help {
            for l in KEYS {
                bottom.push(plain((*l).into()));
            }
        } else {
            bottom.push(quiet("H for the keys".into()));
        }
        Said { top, bottom, mark: true }
    }

    /// A thing, by what it is made of and how much of it there is.
    fn describe(&self, t: Thing, water: bool) -> String {
        let Some(h) = self.known.get(t.node) else { return "something gone".into() };
        let node = |h: &crate::client::Held| -> String {
            let mut pools: Vec<_> = h.facts.mixture.entries().iter().collect();
            pools.sort_by(|a, b| b.fraction.total_cmp(&a.fraction));
            let what: Vec<String> = pools
                .iter()
                .filter(|p| p.fraction > 1e-3)
                .take(3)
                .filter_map(|p| {
                    let s = self.known.substances.get(&p.substance.0)?;
                    let name = if s.label.is_empty() { s.hill() } else { s.label.clone() };
                    let phase = format!("{:?}", p.phase).to_lowercase();
                    Some(if p.fraction > 0.999 { format!("{name}, {phase}") } else { format!("{:.0}% {name}, {phase}", 100.0 * p.fraction) })
                })
                .collect();
            if what.is_empty() { elements(&h.facts.elements) } else { what.join(" and ") }
        };
        let warmth = |k: f64, tier: u8| if tier >= Tier::Planetary.index() as u8 { format!(", {k:.0} K") } else { String::new() };
        match t.slot.and_then(|s| h.speck_in(s)).map(|k| &h.specks[k]) {
            Some(s) => {
                let what = match self.known.substances.get(&s.substance) {
                    Some(x) => {
                        if x.label.is_empty() { x.hill() } else { x.label.clone() }
                    }
                    None => node(h),
                };
                let size = if s.is_ball() { 2.0 * s.radius } else { 2.0 * s.half.iter().cloned().fold(0.0, f32::max) } as f64 * h.facts.radius;
                format!("{what}{}, {} across, {}", warmth(s.temperature as f64, h.facts.tier), length(size), mass(s.mass as f64))
            }
            None if water => {
                let depth = match &h.described {
                    Some(Described::Sheet(s)) => {
                        let most = s.depth.iter().zip(&s.bed).filter(|(_, b)| b.is_finite()).map(|(d, _)| *d).fold(0.0f32, f32::max);
                        format!(", {} at the deepest", length(most as f64))
                    }
                    Some(Described::Sea(s)) => format!(", {} deep", length(s.depth)),
                    _ => String::new(),
                };
                format!("{}{}{depth}, {}", node(h), warmth(h.facts.temperature, h.facts.tier), mass(h.facts.mass))
            }
            None => format!("{}{}, {} across, {}", node(h), warmth(h.facts.temperature, h.facts.tier), length(2.0 * h.facts.radius), mass(h.facts.mass)),
        }
    }
}

/// What going round a thing goes round: its middle, seen from further off than
/// its own size, and `None` from closer, where it is a place on it that is
/// being looked at. A piece of ground or a sea is of the world it is on.
fn middle_of(known: &Known, thing: Thing, from: Vec3) -> Option<Vec3> {
    let mut t = thing;
    while let Some(h) = known.get(t.node).filter(|h| h.described.is_some() && t.slot.is_none()) {
        if h.ground().is_some_and(|g| g.face == phys::recipe::WHOLE_BALL) || h.facts.parent == t.node {
            break;
        }
        t.node = h.facts.parent;
    }
    let (at, r) = t.place(known)?;
    ((from - at).norm() > 1.5 * r).then_some(at)
}

/// The keys, as they are shown.
pub const KEYS: &[&str] = &[
    "drag left    go round what is in the middle",
    "drag right   look about            wheel   nearer, further",
    "W A S D      fly                   E Q     up, down",
    "Shift Ctrl   faster, slower        Z C     roll, where there is no up",
    "F            go to what is in the middle and stay with it; again to let go",
    "Home         back to the start     Tab     the next world",
    "Space        pause                 .       one frame",
    "[ ]          time slower, faster (this program's own worlds)",
    "- =          frames a second, fewer, more",
    "T            things where they are, or where the light arriving shows them",
    "L            the viewer's lamp     G       the ground's cells",
    "P            keep a picture        H       these words        Esc   quit",
];

fn elements(e: &[f32; phys::units::COARSE_ELEMENTS]) -> String {
    let names = ["hydrogen", "helium", "carbon", "nitrogen", "oxygen", "silicon", "iron", "heavier or dark matter"];
    let mut all: Vec<(f32, &str)> = e.iter().copied().zip(names).filter(|(f, _)| *f > 0.02).collect();
    all.sort_by(|a, b| b.0.total_cmp(&a.0));
    if all.is_empty() {
        return "matter nobody has named".into();
    }
    all.iter().take(4).map(|(f, n)| format!("{:.0}% {n}", 100.0 * f)).collect::<Vec<_>>().join(", ")
}

fn number(x: f64) -> String {
    if x == 0.0 {
        "0".into()
    } else if (1e-3..1e5).contains(&x.abs()) {
        let digits = (2 - x.abs().log10().floor() as i32).clamp(0, 5) as usize;
        let s = format!("{x:.digits$}");
        if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').into() } else { s }
    } else {
        format!("{x:.2e}")
    }
}

pub fn length(m: f64) -> String {
    let (x, u) = match m.abs() {
        a if a < 1e-6 => (m * 1e9, "nm"),
        a if a < 1e-3 => (m * 1e6, "um"),
        a if a < 1.0 => (m * 1e3, "mm"),
        a if a < 1e4 => (m, "m"),
        a if a < 1e9 => (m * 1e-3, "km"),
        a if a < 3e14 => (m / 1.495_978_707e11, "au"),
        _ => (m / 9.460_730_47e15, "light years"),
    };
    format!("{} {u}", number(x))
}

pub fn duration(s: f64) -> String {
    let (x, u) = match s.abs() {
        0.0 => (0.0, "s"),
        a if a < 1e-6 => (s * 1e9, "ns"),
        a if a < 1e-3 => (s * 1e6, "us"),
        a if a < 1.0 => (s * 1e3, "ms"),
        a if a < 600.0 => (s, "s"),
        a if a < 7200.0 => (s / 60.0, "min"),
        a if a < 172_800.0 => (s / 3600.0, "hours"),
        a if a < 3.2e7 => (s / 86_400.0, "days"),
        _ => (s / 3.155_76e7, "years"),
    };
    format!("{} {u}", number(x))
}

fn mass(kg: f64) -> String {
    match kg.abs() {
        a if a < 1e-3 => format!("{} mg", number(kg * 1e6)),
        a if a < 1.0 => format!("{} g", number(kg * 1e3)),
        a if a < 1e29 => format!("{} kg", number(kg)),
        _ => format!("{} Suns", number(kg / phys::units::M_SUN)),
    }
}

/// Watch a line of worlds with nobody at the keys, until `until` says enough or
/// it is over: what the off-screen tests and pictures use.
pub fn attend(
    events: &std::sync::mpsc::Receiver<crate::net::Event>,
    mut of: Option<&mut crate::launch::Running>,
    patience: std::time::Duration,
    mut until: impl FnMut(&mut Session) -> bool,
) -> Option<Session> {
    use crate::net::Event;
    let mut session: Option<Session> = None;
    let mut heard = std::time::Instant::now();
    loop {
        let next = events.recv_timeout(std::time::Duration::from_millis(500).min(patience));
        if matches!(next, Ok(ref e) if !matches!(e, Event::Words(_))) {
            heard = std::time::Instant::now();
        }
        match next {
            Ok(Event::Came { id, hello, line }) => {
                if session.is_none() {
                    let mut s = Session::new(id, hello, Some(line));
                    s.limit(0.0);
                    s.step(0.0, &Hands::default(), true);
                    session = Some(s);
                }
            }
            Ok(Event::Shown { id, arrival }) => {
                if let Some(s) = session.as_mut().filter(|s| s.id == id) {
                    s.take(*arrival);
                    if until(s) {
                        return session;
                    }
                    s.step(0.0, &Hands::default(), true);
                }
            }
            Ok(Event::Words(w)) => {
                if !w.is_empty() {
                    eprintln!("{w}");
                }
            }
            Ok(Event::Gone { id, why }) => {
                if let Some(s) = session.as_mut().filter(|s| s.id == id) {
                    s.finish(why);
                    return session;
                }
            }
            Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => return session,
            // Quiet, and nobody left to speak: a program that is over.
            Err(_) if of.as_mut().is_some_and(|r| matches!(r.0.try_wait(), Ok(Some(_)))) => return session,
            Err(_) if heard.elapsed() >= patience => return session,
            Err(_) => {}
        }
    }
}
