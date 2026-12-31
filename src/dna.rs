//! What makes a kind of plant.
//!
//! *The owner, 2026-12-31:* "Essentially we need something like dna that controls how a plant behaves. Obviously we cannot simulate the dna
//! of every plant and animal in a galaxy, but a simplified instruction set should suffice, with a random seed stored within each
//! promoted tree to give it distinctiveness." And: "lean, twist etc, should be values that are output by the dna from the single
//! random value."
//!
//! So a plant is three things: the [`Dna`] of its kind, said once for the kind; one random value of its own
//! (`Morphology::seed`); and what it stands in and has been through. The same three give the same plant.
//!
//! **Written by hand for now**, at the owner's word ("write the DNA by hand for now"): it is the one place where a kind's
//! numbers are stated and not worked out (`docs/PLAY.md`, Phase 6, item 22). A kind is what is here, and is not
//! a variant of `Program`.

use crate::math::Vec3;
use crate::rng::{Purpose, Stream};

/// Between which bounds an individual's own value lies, and which of its draws says where.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Drawn {
    pub from: f64,
    pub to: f64,
    /// Which draw from the individual's random value.
    pub draw: usize,
}

impl Drawn {
    pub fn of(&self, draws: &Draws) -> f64 {
        self.from + (self.to - self.from) * draws[self.draw % DRAWS] as f64
    }
}

/// How many things about an individual its random value says.
pub const DRAWS: usize = 8;
pub type Draws = [f32; DRAWS];

/// What an individual's one random value says, in order: evenly between nothing and one.
pub fn draws(seed: u64) -> Draws {
    let mut st = Stream::at(seed, 0, 0, Purpose::Structure);
    std::array::from_fn(|_| st.uniform() as f32)
}

/// How a kind of plant grows.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dna {
    /// Shoots that come of a shoot's end.
    pub forks: u8,
    /// How thick each of them is, of what it comes from, where a plant carries its own weight.
    pub taper: f64,
    /// How long each is, of what it comes from; and how much longer in one that spreads.
    pub shorter: f64,
    pub longer_spread: f64,
    /// How far each fork is turned from the one before it, radians.
    pub turn: f64,
    pub lean: Drawn,
    pub twist: Drawn,
    pub spread: Drawn,
    /// How tall for its mass, against the middle of the kind.
    pub slenderness: Drawn,
    pub leaves: Option<Leaves>,
}

/// Where leaves stand, and what they are like.
///
/// On the outermost shoots, at every age: as a plant grows, what were its outermost shoots carry others, and are bare.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Leaves {
    /// To a shoot.
    pub each: u32,
    /// How far each is turned about the shoot from the one before it, radians.
    pub turn: f64,
    /// How far it stands out from the shoot, radians.
    pub rise: f64,
    /// The part of the shoot that is bare, from its foot.
    pub bare: f64,
    /// A grown one, m; and none is longer than the shoot it stands on.
    pub long: f64,
    /// How wide, of how long.
    pub wide: f64,
}

/// A broad-leaved tree.
pub const TREE: Dna = Dna {
    forks: 3,
    taper: 0.62,
    shorter: 0.62,
    longer_spread: 0.12,
    turn: 0.7,
    lean: Drawn { from: -0.12, to: 0.12, draw: 2 },
    twist: Drawn { from: 0.0, to: std::f64::consts::TAU, draw: 3 },
    spread: Drawn { from: 0.45, to: 0.85, draw: 4 },
    slenderness: Drawn { from: 0.8, to: 1.25, draw: 0 },
    leaves: Some(Leaves {
        each: 4,
        // The angle that never lets one stand over another: the full turn cut in the golden ratio.
        turn: 2.399_963_229_728_653,
        rise: 0.9,
        bare: 0.3,
        long: 0.15,
        wide: 0.5,
    }),
};

/// What branches in water: the same, and no leaves.
pub const CORAL: Dna = Dna { leaves: None, ..TREE };

/// One leaf, from where it is held to its point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Leaf {
    pub base: Vec3,
    pub tip: Vec3,
    /// Half as wide as it is, m.
    pub half: f64,
}

/// Everything about one plant that says what leaves its shoots carry.
///
/// Leaves are not kept, and are not bodies: they come of the shoots there are, each time they are asked for. So they go
/// with a limb that goes, are on it as it falls, and cost nothing to save.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Foliage {
    pub leaves: Leaves,
    pub seed: u64,
    pub forks: u32,
    /// How many times it has forked, at most, whether so much of it is drawn or not.
    pub orders: u32,
    /// How many of its shoots are drawn when none is gone: they are named in the order they are drawn in.
    pub drawn: u32,
}

impl Foliage {
    /// Whether a shoot is one of the outermost there are: none that come of it are drawn when all are there. One whose
    /// own shoots have broken off is not.
    fn outermost(&self, site: u32) -> bool {
        site < self.drawn && site as u64 * self.forks as u64 + 1 >= self.drawn as u64
    }

    /// How many forks up a shoot is.
    fn order(&self, site: u32) -> u32 {
        let (mut first, mut many, mut order) = (0u64, 1u64, 0);
        while site as u64 >= first + many {
            first += many;
            many *= self.forks.max(2) as u64;
            order += 1;
        }
        order
    }

    /// The leaves on some of its shoots, of which `shoots` gives the name and two ends: no more than some `most` of them.
    ///
    /// Where the outermost twigs are too many to draw, or their leaves are, fewer and larger ones stand for them: the
    /// area of them all is the same.
    pub fn on(&self, shoots: impl Iterator<Item = (u32, Vec3, Vec3)>, most: usize) -> Vec<Leaf> {
        // By how many outermost shoots the whole plant has, so that a limb's leaves do not change when it comes off.
        let ends = (self.drawn as f64 * (1.0 - 1.0 / self.forks.max(2) as f64)).max(1.0);
        let l = &self.leaves;
        let mut out = Vec::new();
        for (site, base, tip) in shoots.filter(|s| self.outermost(s.0)) {
            let along = tip - base;
            let long = along.norm();
            if long <= 0.0 {
                continue;
            }
            let along = along.scale(1.0 / long);
            let stands_for = (self.forks as f64).powi(self.orders.saturating_sub(self.order(site)) as i32) * l.each as f64;
            let many = (most as f64 / ends).floor().clamp(1.0, stands_for);
            let larger = (stands_for / many).sqrt();
            let aside = if along.x.abs() < 0.8 { Vec3 { x: 1.0, y: 0.0, z: 0.0 } } else { Vec3 { x: 0.0, y: 1.0, z: 0.0 } };
            let u = along.cross(aside).unit();
            let v = along.cross(u);
            let mut st = Stream::at(self.seed, site as u128, 0, Purpose::Structure);
            let first = st.uniform() * std::f64::consts::TAU;
            for k in 0..many as usize {
                let round = first + k as f64 * l.turn;
                let out_of = u.scale(round.cos()) + v.scale(round.sin());
                let at = base + along.scale(long * (l.bare + (1.0 - l.bare) * (k as f64 + 0.5) / many));
                // No two alike, by a fifth.
                let size = l.long.min(long) * larger * (0.8 + 0.4 * st.uniform());
                let way = along.scale(l.rise.cos()) + out_of.scale(l.rise.sin());
                out.push(Leaf { base: at, tip: at + way.scale(size), half: 0.5 * l.wide * size });
            }
        }
        out
    }
}
