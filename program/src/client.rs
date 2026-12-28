//! What a viewer knows of a world, put together from the scenes it was sent.
//!
//! A scene says only what is news (`phys::view::Client`), so something has to
//! remember the rest: a node's facts, its bodies and when they were as they
//! were said, the ground or water it described. This is that memory and nothing
//! more. It is never asked what a thing *is* by name.

use std::cell::OnceCell;
use std::collections::HashMap;

use crate::crowd::Crowd;

use phys::ids::PathKey;
use phys::math::{Quat, Vec3};
use phys::view::{self, Described, Detail, GroundView, NodeFacts, Place, Scene, Speck, SubstanceView, WorldFacts};
use phys::watch::Shown;
use phys::wire::Result;

/// One node, as last heard of.
#[derive(Debug, Clone)]
pub struct Held {
    pub facts: NodeFacts,
    /// Where it is in the last scene's frame.
    pub place: Place,
    /// Half the angle it covers, radians, as the world worked it out.
    pub angle: f32,
    pub specks: Vec<Speck>,
    /// The instant `specks` are as of.
    pub specks_at: f64,
    /// The slot of the first of them, and how many slots apart they are.
    pub first: u32,
    pub stride: u32,
    pub described: Option<Described>,
    /// The scene it was last in.
    seen: u64,
    /// Its bodies by where they are: made when first asked for, and again when
    /// it is said to hold others.
    crowd: OnceCell<Crowd>,
}

impl Held {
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

    /// How long its bodies are to be carried at their own speeds from where they
    /// were said to be: to now, and never past one of its own characteristic
    /// times, which is as far as the engine carries them itself
    /// (`World::render_lag`). What is not moving is not sent again.
    pub fn carry(&self, instant: f64) -> f32 {
        let dt = instant - self.specks_at;
        let most = self.facts.cadence;
        (if most.is_finite() && most > 0.0 { dt.clamp(-most, most) } else { 0.0 }) as f32
    }

    pub fn ground(&self) -> Option<&GroundView> {
        match &self.described {
            Some(Described::Ground(g)) => Some(g),
            _ => None,
        }
    }
}

/// A world, as last heard of.
#[derive(Debug, Default)]
pub struct Known {
    pub nodes: HashMap<PathKey, Held>,
    /// What the last scene had in it, its frame node first and then largest
    /// first.
    pub shown: Vec<PathKey>,
    /// Which node stands for which slot of which other, in the last scene.
    pub promoted: HashMap<(PathKey, u32), PathKey>,
    pub substances: HashMap<u32, SubstanceView>,
    pub instant: f64,
    pub world: WorldFacts,
    /// Which scene this is as of; zero before the first.
    pub number: u64,
    /// Seconds the world took over its last frame.
    pub frame_seconds: f64,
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
        for k in &scene.dropped {
            self.nodes.remove(k);
        }
        for s in scene.substances {
            self.substances.insert(s.id, s);
        }
        self.shown.clear();
        self.promoted.clear();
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
                    specks: Vec::new(),
                    specks_at: scene.instant,
                    first: 0,
                    stride: 1,
                    described: None,
                    seen: number,
                    crowd: OnceCell::new(),
                }),
            };
            if matches!(n.detail, Detail::Explicit(_)) || n.described.is_some() {
                held.crowd = OnceCell::new();
            }
            if let Detail::Explicit(b) = n.detail {
                held.specks = b;
                held.specks_at = scene.instant;
                held.first = n.first;
                held.stride = n.stride;
            }
            if n.described.is_some() {
                held.described = n.described;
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
