//! What a viewer knows of a world, put together from the scenes it was sent.
//!
//! A scene says only what is news (`phys::view::Client`), so something has to
//! remember the rest: a node's facts, its bodies and when they were as they
//! were said, the ground or water it described. This is that memory and nothing
//! more. It is never asked what a thing *is* by name.

use std::cell::OnceCell;
use std::collections::HashMap;
use std::ops::Deref;
use std::rc::Rc;

use crate::crowd::Crowd;
use crate::past::{Moment, Past, Sight};

use phys::ids::PathKey;
use phys::math::{Quat, Vec3};
use phys::view::{self, Described, Detail, Going, GroundView, NodeFacts, Place, Scene, Speck, SubstanceView, WorldFacts};
use phys::watch::Shown;
use phys::wire::Result;

/// What there is in a node, as it was told at one time.
#[derive(Debug, Clone, Default)]
pub struct Contents {
    pub specks: Vec<Speck>,
    /// The instant `specks` are as of.
    pub specks_at: f64,
    /// The slot of the first of them, and how many slots apart they are.
    pub first: u32,
    pub stride: u32,
    pub described: Option<Described>,
    /// Its bodies by where they are: made when first asked for, and again when
    /// it is said to hold others.
    pub(crate) crowd: OnceCell<Crowd>,
}

/// One node, as last heard of; or, in what a camera sees by the light that has
/// reached it, as it was then (`Known::by_light`).
#[derive(Debug, Clone)]
pub struct Held {
    pub facts: NodeFacts,
    /// Where it is in the last scene's frame.
    pub place: Place,
    /// How it goes through space, in that frame's axes; as what it is fixed to
    /// does, where it is.
    pub going: Going,
    /// Whether it is fixed to its parent.
    pub fixed: bool,
    /// Half the angle it covers, radians, as the world worked it out.
    pub angle: f32,
    pub contents: Rc<Contents>,
    /// The scene it was last in.
    seen: u64,
    pub past: Rc<Past>,
    /// The instant it is seen as it was at, if that is not now, and how the light
    /// of each of its bodies got here.
    pub when: Option<f64>,
    pub sight: Option<Sight>,
}

impl Deref for Held {
    type Target = Contents;
    fn deref(&self) -> &Contents {
        &self.contents
    }
}

impl Contents {
    /// The slot a speck came from.
    pub fn slot_of(&self, speck: usize) -> u32 {
        self.first + self.stride.max(1) * speck as u32
    }

    /// The speck of a slot, if it was sent.
    pub fn speck_in(&self, slot: u32) -> Option<usize> {
        let k = slot.checked_sub(self.first)?;
        let stride = self.stride.max(1);
        (k % stride == 0 && ((k / stride) as usize) < self.specks.len()).then_some((k / stride) as usize)
    }

    /// Its bodies by where they are, but for those that are the ground itself.
    pub fn crowd(&self) -> &Crowd {
        self.crowd.get_or_init(|| {
            let from = self.of_the_ground().saturating_sub(self.first).div_ceil(self.stride.max(1));
            Crowd::of(&self.specks, from as usize)
        })
    }

    /// How many of the first slots are the ground itself — its cells and what
    /// is under them — and so are drawn as its surface and not each alone. What
    /// lies on it comes after them.
    pub fn of_the_ground(&self) -> u32 {
        match self.ground() {
            Some(g) if g.face == phys::recipe::WHOLE_BALL => 7,
            Some(g) => 2 * g.cells as u32 * g.cells as u32,
            None => 0,
        }
    }

    pub fn ground(&self) -> Option<&GroundView> {
        match &self.described {
            Some(Described::Ground(g)) => Some(g),
            _ => None,
        }
    }

    /// Bytes, about.
    pub fn size(&self) -> usize {
        let described = match &self.described {
            Some(Described::Ground(g)) => 4 * g.heights.len(),
            Some(Described::Sheet(s)) => 16 * s.bed.len(),
            Some(Described::Sea(s)) => 32 * s.cells.len(),
            Some(Described::Disc(d)) => 40 * d.grains.len(),
            _ => 0,
        };
        // Its specks, and the crowd that may be made of them.
        256 + 2 * std::mem::size_of::<Speck>() * self.specks.len() + described
    }
}

impl Held {
    /// How long its bodies are to be carried at their own speeds from where they
    /// were said to be: to now, and never past one of its own characteristic
    /// times, which is as far as the engine carries them itself
    /// (`World::render_lag`). What is not moving is not sent again.
    pub fn carry(&self, instant: f64) -> f32 {
        let dt = self.when.unwrap_or(instant) - self.specks_at;
        let most = self.facts.cadence;
        (if most.is_finite() && most > 0.0 { dt.clamp(-most, most) } else { 0.0 }) as f32
    }

    /// Where a point of it is in the last scene's frame, or is seen: `p` metres
    /// from its middle in its own axes, going through those at `v`.
    pub fn out(&self, p: Vec3, v: Vec3) -> Vec3 {
        let p = self.place.turn.rotate(p);
        match &self.sight {
            None => self.place.at + p,
            Some(s) => s.of(p, self.place.turn.rotate(v)),
        }
    }

    /// How long the bodies at `p` have gone their own ways, from being told to
    /// being seen, `dt` being how long the node's have.
    pub fn apart(&self, p: Vec3, dt: f64) -> f64 {
        dt.abs() + self.sight.as_ref().map_or(0.0, |s| s.more(self.place.turn.rotate(p)).abs())
    }

    /// As far as a group of its bodies reaches, seen: `reach` from its middle,
    /// which is at `p`, with none of them going faster than `v` past it, `dt`
    /// seconds after they were said to be where they are.
    pub fn reach(&self, p: Vec3, reach: f64, v: f64, dt: f64) -> f64 {
        match &self.sight {
            None => reach + v * dt.abs(),
            Some(s) => s.reach(self.place.turn.rotate(p), reach, v, dt),
        }
    }
}

/// The most that is kept of how things were, bytes.
const PAST: usize = 256 << 20;

/// A world, as last heard of.
#[derive(Debug, Default)]
pub struct Known {
    pub nodes: HashMap<PathKey, Held>,
    /// What the last scene had in it, its frame node first and then largest
    /// first.
    pub shown: Vec<PathKey>,
    /// Which node stands for which slot of which other, in the last scene.
    pub promoted: HashMap<(PathKey, u32), PathKey>,
    pub substances: Rc<HashMap<u32, SubstanceView>>,
    pub instant: f64,
    pub world: WorldFacts,
    /// Which scene this is as of; zero before the first.
    pub number: u64,
    /// Seconds the world took over its last frame.
    pub frame_seconds: f64,
    /// Where the camera is, where this is what one sees and not what there is.
    pub(crate) stand: Option<(PathKey, Place)>,
    /// How far under its sphere each piece of ground is drawn, once asked for
    /// (`picture::bed_under`).
    pub(crate) beds: OnceCell<HashMap<PathKey, f64>>,
}

/// A decoded scene and what came with it, ready to be taken in.
pub struct Arrival {
    pub number: u64,
    pub frame_seconds: f64,
    pub bytes: usize,
    pub scene: Scene,
}

impl Arrival {
    /// Decode one, running the sampler for anything that came as a recipe.
    pub fn of(shown: &Shown) -> Result<Arrival> {
        let mut scene = view::decode(&shown.scene)?;
        scene.materialise()?;
        Ok(Arrival { number: shown.number, frame_seconds: shown.frame_seconds, bytes: shown.scene.len(), scene })
    }
}

impl Known {
    /// The node the last scene's places are measured from.
    pub fn frame(&self) -> Option<PathKey> {
        self.shown.first().copied()
    }

    pub fn get(&self, key: PathKey) -> Option<&Held> {
        self.nodes.get(&key)
    }

    /// Whether the last scene had this node in it.
    pub fn has(&self, key: PathKey) -> bool {
        self.nodes.get(&key).is_some_and(|h| h.seen == self.number)
    }

    /// The nodes of the last scene.
    pub fn iter(&self) -> impl Iterator<Item = (&PathKey, &Held)> {
        self.shown.iter().filter_map(|k| Some((k, self.nodes.get(k)?)))
    }

    /// The node promoted out of a slot of another, if the last scene had it.
    pub fn child_in(&self, node: PathKey, slot: u32) -> Option<PathKey> {
        self.promoted.get(&(node, slot)).copied()
    }

    /// Take a scene in.
    pub fn take(&mut self, a: Arrival) {
        let Arrival { number, frame_seconds, scene, .. } = a;
        self.beds.take();
        for k in &scene.dropped {
            self.nodes.remove(k);
        }
        if !scene.substances.is_empty() {
            Rc::make_mut(&mut self.substances).extend(scene.substances.into_iter().map(|s| (s.id, s)));
        }
        self.shown.clear();
        self.promoted.clear();
        let mut goings: Vec<Option<Going>> = Vec::with_capacity(scene.nodes.len());
        for n in scene.nodes {
            let key = n.facts.key;
            let place = n.place.unwrap_or(Place { at: Vec3::ZERO, turn: Quat::IDENTITY });
            let held = match self.nodes.entry(key) {
                std::collections::hash_map::Entry::Occupied(e) => {
                    let h = e.into_mut();
                    if n.facts_included {
                        h.facts = n.facts;
                    }
                    h.place = place;
                    h.angle = n.angular_size;
                    h.seen = number;
                    h
                }
                std::collections::hash_map::Entry::Vacant(e) => e.insert(Held {
                    facts: n.facts,
                    place,
                    angle: n.angular_size,
                    going: Going::default(),
                    fixed: false,
                    contents: Rc::new(Contents { specks_at: scene.instant, stride: 1, ..Default::default() }),
                    seen: number,
                    past: Rc::default(),
                    when: None,
                    sight: None,
                }),
            };
            goings.push(n.going);
            let told = matches!(n.detail, Detail::Explicit(_));
            if told || n.described.is_some() {
                let was = &held.contents;
                let described = n.described.or_else(|| was.described.clone());
                held.contents = Rc::new(match n.detail {
                    Detail::Explicit(specks) => Contents { specks, specks_at: scene.instant, first: n.first, stride: n.stride, described, crowd: OnceCell::new() },
                    _ => Contents { specks: was.specks.clone(), described, crowd: OnceCell::new(), ..**was },
                });
            }
            let (parent, slot) = (held.facts.parent, held.facts.slot);
            self.shown.push(key);
            if parent != key {
                self.promoted.insert((parent, slot), key);
            }
        }
        self.instant = scene.instant;
        self.world = scene.world;
        self.number = number;
        self.frame_seconds = frame_seconds;
        self.remember(&goings);
    }

    /// Work out how everything goes, and write down where it was and what it was
    /// like.
    fn remember(&mut self, goings: &[Option<Going>]) {
        let goings: HashMap<PathKey, Going> = self.shown.iter().zip(goings).filter_map(|(k, g)| Some((*k, (*g)?))).collect();
        let most = PAST / self.shown.len().max(1);
        for i in 0..self.shown.len() {
            let key = self.shown[i];
            let (going, fixed) = match goings.get(&key) {
                Some(g) => (*g, false),
                None => (self.fixed_going(key, &goings), true),
            };
            let h = &self.nodes[&key];
            let up = self.parent_of(h).map(|p| {
                let into = p.place.turn.conjugate();
                let from = h.place.at - p.place.at;
                let holder = goings.get(&h.facts.parent).copied().unwrap_or_else(|| self.fixed_going(h.facts.parent, &goings));
                let (vel, turning) = if fixed { (Vec3::ZERO, Vec3::ZERO) } else { (into.rotate(going.vel - holder.at(from)), into.rotate(going.turning - holder.turning)) };
                (h.facts.parent, into.rotate(from), into.then(h.place.turn).unit(), vel, turning)
            });
            let (parent, at, turn, vel, turning) = up.unwrap_or((key, Vec3::ZERO, Quat::IDENTITY, Vec3::ZERO, going.turning));
            let m = Moment { t: self.instant, parent, at, turn, vel, turning, facts: Rc::new(h.facts), contents: h.contents.clone() };
            let h = self.nodes.get_mut(&key).unwrap();
            (h.going, h.fixed) = (going, fixed);
            Rc::make_mut(&mut h.past).push(m, most);
        }
    }

    /// What a node is in, if the last scene had it.
    pub fn parent_of(&self, h: &Held) -> Option<&Held> {
        self.nodes.get(&h.facts.parent).filter(|p| p.seen == h.seen && p.facts.key != h.facts.key)
    }

    /// How a node goes that nothing was said of: as the first above it that
    /// something was said of does, where it is.
    fn fixed_going(&self, key: PathKey, goings: &HashMap<PathKey, Going>) -> Going {
        let Some(h) = self.nodes.get(&key) else { return Going::default() };
        let mut on = h;
        while let Some(p) = self.parent_of(on) {
            on = p;
            if let Some(g) = goings.get(&p.facts.key) {
                return Going { vel: g.at(h.place.at - p.place.at), turning: g.turning };
            }
        }
        Going::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::crowd::Met;
    use phys::engine::{galaxy, World};
    use phys::view::ViewRequest;

    /// Told of other bodies, a node's crowd is of those.
    #[test]
    fn a_crowd_goes_when_its_bodies_do() {
        let mut w = World::new(galaxy(3, 1e9), 20.0);
        let root = w.tree.root;
        w.tree.nodes[root.get()].spec.count = 200;
        w.tree.refine(root);
        let mut known = Known::default();
        let mut number = 0;
        let mut hear = |w: &mut World, known: &mut Known| {
            number += 1;
            let mut scene = view::decode(&view::encode(&w.render(&ViewRequest::of(root)))).unwrap();
            scene.materialise().unwrap();
            known.take(Arrival { number, frame_seconds: 0.0, bytes: 0, scene });
            let h = &known.nodes[&w.tree.nodes[root.get()].key];
            let mut middle = Vec3::ZERO;
            h.crowd().walk(|m| match m {
                Met::Group(c) => {
                    middle = c.at;
                    false
                }
                Met::One(_) => false,
            });
            (h.crowd().order.len(), middle)
        };
        let before = hear(&mut w, &mut known);
        assert_eq!((before, before.0), (hear(&mut w, &mut known), 200));
        let r = w.tree.nodes[root.get()].matter.radius;
        w.tree.nodes[root.get()].pinned = true;
        w.tree.nodes[root.get()].bodies.iter_mut().for_each(|b| b.pos.x += 3.0 * r);
        let after = hear(&mut w, &mut known);
        assert!((after.1.x - before.1.x - 3.0).abs() < 1e-3, "they went 3 radii, and their crowd from {} to {}", before.1.x, after.1.x);
    }
}
