//! The short potentials of every atom and image at a grid's points, by an
//! engine that may work in single precision (`docs/PLAY.md` Phase 6, the
//! liquid's solves).
//!
//! In a box each atom's share of the electrons, less its Gaussian multipoles, has
//! a potential that ends some 15 bohr out ([`super::box_coulomb`]). Eight waters'
//! matrix grid has half a million points and each is reached by some two hundred
//! images, every one of them 169 harmonics times an interpolation in the radius:
//! no two points share any of it and nothing but a small table is read, which is
//! what a graphics card is for. The forces add the potential's gradient, and the
//! transpose, which puts each point's weight back on the nodes it read.
//!
//! **What stays in double.** A point is near one nucleus at most, its own atom's,
//! and there the potential is tens of hartree where every other image's is one or
//! less. That single pair of the two hundred is therefore not the engine's: the
//! caller adds it in double. What the engine sums is then small and smooth, and
//! an error in it is an error in a *potential*, which the solve is not sensitive
//! to (only an error in a matrix's elements that no potential could make is
//! magnified: [`super::follow`]).
//!
//! The core crate carries no GPU code: `phys-gpu` implements [`ImageEngine`] and a
//! program that wants it installs it. Without one, or where it answers `None`,
//! everything is in double on the processor as it always was.

use std::sync::{Arc, Mutex};

/// One atom's short potential, `U_lm` at its radial nodes.
#[derive(Clone, Copy)]
pub struct AtomTable<'a> {
    /// In the cell.
    pub centre: [f64; 3],
    /// The radial grid's scale `R`: node `j` of `0..=nodes + 1` is at `t_j = j pi /
    /// (nodes + 1)`, `r_j = R (1 + cos t_j) / (1 - cos t_j)`, so node 0 is at
    /// infinity and the last at the centre.
    pub scale: f64,
    pub nodes: usize,
    /// `u[j * harmonics + lm]`, `lm = l^2 + l + m`, as
    /// [`super::poisson::real_harmonics`] orders them.
    pub u: &'a [f64],
    /// Beyond this it is zero; zero for an atom with none.
    pub reach: f64,
}

/// The points and the atoms whose images reach them.
#[derive(Clone, Copy)]
pub struct Reached<'a> {
    /// The cell's edges.
    pub lengths: [f64; 3],
    pub lmax: usize,
    /// Neighbours in the list are neighbours in space.
    pub points: &'a [[f64; 3]],
    /// For each point, the image it has nothing from here: its own atom, and that
    /// atom's lattice vector nearest the point.
    pub without: &'a [(usize, [i32; 3])],
    pub atoms: &'a [AtomTable<'a>],
}

/// What the points' weights `a_p` give through the potentials.
pub struct Pulled {
    /// The potential at each point.
    pub potential: Vec<f64>,
    /// `sum_p a_p v(p)`'s gradient, one vector an atom: a point moves with its own
    /// atom and each image with its, so an atom's own images do nothing to its
    /// own points.
    pub gradient: Vec<[f64; 3]>,
    /// `sources[atom][j * harmonics + lm]`: `sum_p a_p dv(p) / du`.
    pub sources: Vec<Vec<f64>>,
}

/// Sums potentials over atoms' images. `None` from either is a grid or a table it
/// cannot take, and the processor then does it.
pub trait ImageEngine: Send + Sync {
    /// The potential at each point.
    fn potential(&self, at: &Reached) -> Option<Vec<f64>>;
    /// The potential, and what `weights` give through it.
    fn pulled(&self, at: &Reached, weights: &[f64]) -> Option<Pulled>;
    fn name(&self) -> &str;
}

static ENGINE: Mutex<Option<Arc<dyn ImageEngine>>> = Mutex::new(None);

/// Install an engine for this process (`None` removes it).
pub fn set_image_engine(engine: Option<Arc<dyn ImageEngine>>) {
    *ENGINE.lock().expect("the image engine") = engine;
}

/// The installed engine, if there is one.
pub(super) fn engine() -> Option<Arc<dyn ImageEngine>> {
    ENGINE.lock().expect("the image engine").clone()
}
