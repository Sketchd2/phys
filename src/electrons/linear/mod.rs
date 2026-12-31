//! A second Kohn-Sham solver, built to scale linearly with the system: Hogg
//! Method 1's inner loop (`runs/e8f/hogg-method-1.html`, owner's request of
//! 2026-12-04). It is a new method beside `scf::solve`, which it does not
//! change and which stays the engine's solver for molecules and pairs.
//!
//! The dense solver diagonalises the Fock matrix every iteration, at a cost of
//! the cube of the basis. A box of liquid water at 64 molecules is 13,696 of
//! the engine's functions, and that cube is the wall. This solver reaches the
//! same density matrix by sparse matrix products alone (`purify`), on matrices
//! stored by atom blocks with the measurably-zero blocks dropped (`sparse`),
//! and saves its whole state at breakpoints so a cut-off run resumes exactly
//! (`checkpoint`).
//!
//! Built in stages, each measured before the next:
//!
//! 1. **This stage**: no eigensolver. The overlap's inverse square root by
//!    Newton-Schulz and the density by SP2 purification, block-sparse, with
//!    the Coulomb and exchange-correlation builds taken unchanged from the
//!    dense solver. Must reproduce `scf::solve` to its convergence tolerance.
//! 2. The Coulomb and exchange-correlation builds made local (screened
//!    fitting, grid batches that see only nearby blocks), so no step is
//!    worse than linear.
//! 3. A periodic box, with exact long-range sums, for the liquid.
//!
//! Which basis the liquid uses is the owner's decision and is not taken here.

pub mod checkpoint;
pub mod follow;
pub mod fragments;
pub mod images;
pub mod coulomb;
pub mod poisson;
pub mod inverse;
pub mod aside;
pub mod purify;
pub mod box_coulomb;
pub mod box_vdw;
pub mod occupied;
pub mod vdw_far;
pub mod periodic;
mod primitives;
mod beside;
pub mod sampled;
pub mod shares;
pub mod sparse;
pub mod xc;

use super::grid::molecular_pruned;
use super::integrals::one_electron;
use super::linalg::Matrix;
use super::scf::{Batches, Fitted, Problem, Repulsion, Solution, COMMUTATOR_CONVERGED};
use aside::Aside;
use sparse::{Layout, Sparse};
use std::path::PathBuf;

/// How the linear-scaling solve runs.
#[derive(Debug, Clone)]
pub struct Settings {
    /// Blocks whose largest element is at or below this are dropped from every
    /// product. Zero keeps every non-zero block, which is exact and not sparse.
    pub filter: f64,
    /// Where to keep the breakpoint, or `None` for none.
    pub breakpoint: Option<PathBuf>,
    /// Save at most this often, seconds; zero saves after every iteration.
    pub save_every: f64,
    /// Steps allowed to each purification and to the inverse factor.
    pub max_steps: usize,
    /// Which purification finds the density.
    pub purifier: purify::Purifier,
    /// How the overlap's inverse factor is found.
    pub inverse: Inverse,
    /// `Some(tau)`: every product in the purification and the inverse factor
    /// is error-controlled to `tau` in Frobenius norm (`Sparse::mul_bounded`)
    /// instead of filtered block by block.
    pub bound: Option<f64>,
    /// `Some((overlap, domain))`: the Coulomb matrix by local fitting, each
    /// atom pair's products fitted with the auxiliary functions within
    /// `domain` bohr of either atom, and multipoles between atoms whose most
    /// diffuse auxiliary functions overlap by less than `overlap`
    /// (`coulomb::LocalCoulomb`), instead of the dense solver's fit over the
    /// whole system. Needs an auxiliary basis.
    pub local_coulomb: Option<(f64, f64)>,
    /// `Some(spec)`: the Coulomb matrix by the multicentre Poisson solve on
    /// atom-centred grids (`poisson::GridCoulomb`), with no auxiliary
    /// functions and nothing fitted. Takes precedence over `local_coulomb`.
    pub grid_coulomb: Option<poisson::PoissonSpec>,
    /// The screening tolerance of the exchange-correlation build's density
    /// sums (its matrix sum is never screened; see `xc`) (`xc::exchange_correlation_screened`). Zero is the dense
    /// solver's build unchanged, which is the default until the error and the
    /// saving have been measured on 1, 2 and 4 waters.
    pub xc_skip: f64,
    /// The density matrix's factor cutoff, for the density on every grid (the
    /// exchange-correlation's, and the grid or box Coulomb's, whose
    /// `PoissonSpec::density_cutoff` this replaces in a solve). The density is
    /// computed through a pivoted-Cholesky factor of `D` that reproduces every
    /// element to within this times `D`'s largest diagonal element
    /// (`linalg::DensityFactor`). Zero computes it from `D` directly. Default
    /// `linalg::DENSITY_CUTOFF` (1e-10, used only where the factor verifies), where the measurements are.
    pub density_cutoff: f64,
    /// Rebuild each purified density from its projector's factor. The
    /// projector `X` is clean in the orthonormal basis; `Z X Z^T` amplifies its
    /// round-off where the basis is nearly dependent. With this set `X ~ U U^T`
    /// is factored first, at exactly the electron count's rank, and the density
    /// everywhere after is `D = (Z U)(Z U)^T`: positive semidefinite and of
    /// that rank to rounding, which is what `density_cutoff`'s factor needs.
    /// `L = Z U` is also made orthonormal in the overlap (`clean_density`).
    /// On by default, by the owner's decision of 2026-12-22: on two waters at
    /// cut 0.05 the direct product's forces were 3.9e-5 off these, and these
    /// were the ones that matched the energy's slope
    /// (`runs/e8f/perf/options/clean-factor.md`).
    pub clean_density: bool,
    /// Whether the iterations run on a coarser grid, corrected to the full one,
    /// which is then visited only to measure the correction and to check
    /// (`CoarseGrid`). The answer is the full grid's to the solve's tolerance.
    /// Only with `grid_coulomb`; without it nothing is coarsened. On by default,
    /// by the owner's decision of 2026-12-25.
    pub coarse: Coarse,
    /// `Some(periodic)`: the problem is one cell of a periodic box, solved at
    /// the Gamma point (`periodic`, `box_coulomb`). Needs `grid_coulomb`, whose
    /// Poisson settings the box's electrostatics use.
    pub periodic: Option<Periodic>,
    /// Where the solve starts.
    pub start: Start,
    /// How many of the first steps from the molecules have each one's own field
    /// follow its own electrons (`fragments`). In seconds of the owner's PC
    /// (2026-12-26: a plain step 1.0, the fields 2.1 more), up to the second visit,
    /// eight waters liquid, squeezed, thin and ice, and four CO2:
    ///
    /// ```text
    /// none        14   13   13   16   15
    /// the first   15   15   14   16   13
    /// every one   31   28   28   28   25
    /// ```
    ///
    /// Default none. It is for where the grids are dear and the molecules are not.
    pub answering: usize,
    /// Where the solve ends.
    pub finish: Finish,
    /// The ways the box's functions turn along its sides besides repeating
    /// (`periodic::Cell::turned`), the density being the mean over them all
    /// ([`sampled`]). None is the Gamma point.
    pub turns: Vec<[bool; 3]>,
    /// A box at the Gamma point by the solver for turning functions ([`sampled`]), with none that turn. It is for
    /// closed shells, holds each matrix once, puts aside in files what it will not
    /// want soon ([`aside`]), and keeps no breakpoint: for a box too large for the other solver's memory.
    pub once: bool,
    /// Other exchanges and kernels' constants to be asked of the finished density, each in place of the
    /// problem's own (`Report::others`): a molecule alone, or a box with ways to turn, and
    /// a problem with a non-local correlation. The energy is least at its own functional's density, so what
    /// is missed by not solving anew is of the second order in how the density would have moved.
    pub others: Vec<(super::functional::Functional, f64)>,
    /// How wide, in energy, the levels' filling falls from full to empty (`kT` of Fermi and Dirac's law, hartree):
    /// for a box without a gap ([`sampled::smeared`]). Zero, the default, fills whole orbitals. With it the
    /// solution's energy is the free energy, whose slope the forces are, and `Report::smeared` has the cold one.
    pub smearing: f64,
    /// With `smearing`, the functions as waves of any length over the crystal in place of those of the cell and of
    /// `turns`: how much of a turn each is further on a cell away along each side
    /// ([`sampled::smeared::waves`]). None is none.
    pub waves: Vec<[f64; 3]>,
    /// With `waves`, a finer grid of them, each with its weight, whose levels are asked for once, in the finished density's
    /// potential ([`sampled::smeared::Denser`]). None is none.
    pub denser: Vec<([f64; 3], f64)>,
    /// With `waves`, every wave's density and matrix made together and from the orbitals (`sampled::smeared::together`): the same sums in another order, some
    /// times faster in a small cell. Off by default.
    pub together: bool,
}

/// Where a solve on coarse grids ends (`Settings::finish`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Finish {
    /// At a visit to the full grids: the energy and the density are the visit's,
    /// and what the coarse iterations say is left to change is below the
    /// tolerance.
    Visited,
    /// At the coarse iterations' own answer after a visit: the energy is the
    /// visit's and what they say is left to change, the density theirs, which
    /// is the one the next visit would be to. The energy then lacks what the
    /// grids' difference changes by on the way there: with `c_1` and `c_2` what the
    /// last two visits left to change, each visit shortens the way by about
    /// `(c_2 / c_1)^(1/2)`, and that share of `c_2` is what is lacking. It has to
    /// be below the tolerance. One visit fewer than `Visited` takes to the same
    /// density, whose forces are then the same.
    ///
    /// That share is an estimate and not a bound. Asked for 1e-6
    /// (`runs/e8f/hogg/children/fewer-steps.md`) it said 4.5e-7 hartree where
    /// 7.0e-7 was lacking, for eight waters, and 6.7e-8 where 2.2e-7 was, for
    /// four carbon dioxides. Nor is it worth asking for 1e-7: at the third visit
    /// what was said to be left was 3e-8 to 7e-8 from what the fourth then found.
    /// Off by default here: an accuracy trade, which the owner agreed to for the
    /// surface's boxes on 2026-12-26 (`examples/surface_box.rs`).
    Settled,
}

/// Where a solve starts (`Settings::start`). The answer does not depend on it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Start {
    /// From `Problem::guess`, or the bare nuclei's density without one.
    Given,
    /// From the molecules the arrangement is made of, each solved by itself
    /// first (`fragments`); from what is given where it is not made of any.
    Molecules,
}

/// A periodic box: the cell and the width of the Gaussians that split its
/// electrostatics between real and reciprocal space (`box_coulomb::BoxSpec`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Periodic {
    pub cell: periodic::Cell,
    pub width: f64,
    /// The nuclei's Gaussians' width (`box_coulomb::BoxSpec::nuclear_width`);
    /// the plan's is `width`.
    pub nuclear_width: f64,
    /// The hybrid attraction's exponent (`box_coulomb::BoxSpec::grid_below`);
    /// 0, the plan's, is analytic throughout.
    pub grid_below: f64,
}

impl Periodic {
    /// The plan's split: the nuclei's Gaussians as wide as the compensating
    /// ones, every short-range attraction analytic.
    pub fn new(cell: periodic::Cell, width: f64) -> Periodic {
        Periodic { cell, width, nuclear_width: width, grid_below: 0.0 }
    }
}

/// The grids of the cheap iterations: radial points, angular order, and the
/// potential's highest multipole, for the exchange-correlation and the Coulomb
/// alike.
///
/// A step on the full grid gives the Fock matrix `F[D]`; the same step on the
/// coarse one `F_c[D]`. Their difference is the grids' and hardly depends on
/// `D`, so the coarse iterations are run with `F_c[D'] + (F[D] - F_c[D])` until
/// they settle, and only then is the full grid asked again. At the fixed point
/// `D' = D` the correction is exact, so nothing of the coarse grid is left in
/// the answer. The one-electron matrix is the full grid's at both levels, and a
/// non-local functional is part of the correction. Measured in
/// `runs/e8f/hogg/faster.md`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoarseGrid {
    pub radial: usize,
    pub angular: usize,
    pub lmax: usize,
}

/// Which coarse grid the iterations run on, if any (`Settings::coarse`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Coarse {
    /// The full grid throughout.
    Never,
    /// From the full grid's own size (`CoarseGrid::of`).
    Derived,
    /// This one.
    At(CoarseGrid),
}

impl CoarseGrid {
    /// The coarsest that has been measured (`tests/linear.rs`).
    const LEAST: CoarseGrid = CoarseGrid { radial: 40, angular: 8, lmax: 6 };

    /// The coarse grid of a full Coulomb grid: half its radial points, five eighths of
    /// its angular order and two thirds of its multipoles. Of the usual
    /// (100, 16, 12) that is (50, 10, 8): 1.3 kcal/mol a pair of waters off it
    /// uncorrected, scattering by 0.22 over eight arrangements, where
    /// (35, 8, 6) scatters by 0.69. `None` where that would be coarser than
    /// anything measured: such a grid is coarse already.
    pub fn of(radial: usize, angular: usize, lmax: usize) -> Option<CoarseGrid> {
        let c = CoarseGrid { radial: radial / 2, angular: (5 * angular).div_ceil(8), lmax: (2 * lmax).div_ceil(3) };
        let least = CoarseGrid::LEAST;
        (c.radial >= least.radial && c.angular >= least.angular && c.lmax >= least.lmax).then_some(c)
    }
}

/// How the overlap's inverse factor is found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Inverse {
    /// `S^(-1/2)` by coupled Newton-Schulz (`purify::inverse_sqrt`).
    NewtonSchulz,
    /// `Z^T S Z = I` by recursive inverse factorisation (`inverse::factor`).
    Recursive,
    /// `S^(-1/2)` over the overlap's eigenvectors with eigenvalue at least this,
    /// the rest left out: combinations of functions that the others already
    /// make, to that accuracy. Every function stays, and nothing about it names
    /// a substance or a function. The dense solver's rule (`scf::solve`, 1e-8),
    /// for a basis too nearly dependent for the other two: a periodic box's
    /// diffuse functions, repeated in every cell, add up to nearly constant
    /// ones. Diagonalises the overlap, once a solve, which costs the cube of
    /// the basis. Measured in `runs/e8f/perf/options/redundant.md`.
    WithoutRedundant(f64),
}

/// The orthonormal basis the purification works in.
struct Orthonormal {
    z: Sparse,
    zt: Sparse,
    /// `Some((kept, left out))` when directions were left out: the projector
    /// onto what is kept of the space `z` maps from, and onto the rest.
    spaces: Option<(Sparse, Sparse)>,
    /// The directions left out themselves, a row of `dropped` for each function.
    out: Option<Vec<f64>>,
    dropped: usize,
    /// The overlap's smallest eigenvalue, where it was diagonalised.
    smallest: f64,
}

impl Settings {
    /// The grid Coulomb's settings with the solve's density cutoff.
    fn coulomb_spec(&self) -> Option<poisson::PoissonSpec> {
        self.grid_coulomb.map(|s| poisson::PoissonSpec { density_cutoff: self.density_cutoff, ..s })
    }

    /// The coarse grid this solve iterates on, if it does.
    pub fn coarse_grid(&self, problem: &Problem) -> Option<CoarseGrid> {
        let spec = self.grid_coulomb?;
        match self.coarse {
            Coarse::Never => None,
            // Of no use where it is not coarser than the exchange-correlation's.
            Coarse::Derived => CoarseGrid::of(spec.radial, spec.theta, spec.lmax).filter(|c| c.radial < problem.radial && c.angular < problem.theta),
            Coarse::At(c) => Some(c),
        }
    }

    fn product(&self) -> purify::Product {
        match self.bound {
            Some(t) => purify::Product::Bound(t),
            None => purify::Product::Filter(self.filter),
        }
    }
}

impl Default for Settings {
    fn default() -> Settings {
        Settings { filter: 1e-12, breakpoint: None, save_every: 300.0, max_steps: 200, purifier: purify::Purifier::Sp2, inverse: Inverse::NewtonSchulz, bound: None, local_coulomb: None, grid_coulomb: None, xc_skip: 0.0, density_cutoff: super::linalg::DENSITY_CUTOFF, clean_density: true, coarse: Coarse::Derived, periodic: None, answering: 0, start: Start::Given, finish: Finish::Visited, turns: Vec::new(), once: false, others: Vec::new(), smearing: 0.0, waves: Vec::new(), denser: Vec::new(), together: false }
    }
}

/// What the linear solve reports beyond a `Solution`.
#[derive(Debug, Clone)]
pub struct Report {
    /// How the overlap's inverse factor converged (`steps` is recursion
    /// levels for the recursive factor).
    pub inverse_sqrt: purify::Iterated,
    /// The last purification of each spin.
    pub purified: [purify::Iterated; 2],
    /// Fraction of blocks stored, for the inverse square root and the last
    /// alpha density.
    pub fill: (f64, f64),
    /// The iteration this run resumed from, if it resumed.
    pub resumed_from: Option<usize>,
    /// `max |Z^T S Z - I|`: how orthonormal the basis the purification works
    /// in is, measured the same way for either inverse factor.
    pub whitening: f64,
    /// Seconds the forces took, where the solve took them
    /// ([`solve_with_gradient`]).
    pub gradient_seconds: f64,
    /// Coarse matrices made (`CoarseGrid`), the ones at the visits' own
    /// densities included.
    pub coarse_steps: usize,
    /// How much higher each of `Settings::others` has the energy, hartree.
    pub others: Vec<f64>,
    /// Of a solve with `Settings::smearing`.
    pub smeared: Option<sampled::smeared::Smeared>,
}

enum Coulomb {
    Exact(Repulsion),
    Fitted(Fitted),
    Local(coulomb::LocalCoulomb),
    Grid(poisson::GridCoulomb, super::basis::Basis),
    Box(box_coulomb::BoxCoulomb),
}

impl Coulomb {
    fn build(&self, d: &Matrix) -> (Matrix, f64) {
        match self {
            Coulomb::Exact(r) => {
                let j = r.coulomb(d);
                let e = 0.5 * j.dot(d);
                (j, e)
            }
            Coulomb::Fitted(f) => f.coulomb_and_energy(d),
            Coulomb::Local(l) => l.build(d),
            Coulomb::Grid(g, b) => g.build(b, d),
            Coulomb::Box(c) => c.build(d),
        }
    }
}

/// The density (and energy-weighted density) for `count` electrons of one
/// spin, from an atomic-basis Fock matrix: `P = Z X Z^T`, `X` the projector of
/// `Z^T F Z`, and `W = P F P`.
///
/// Where the matrix has nothing to skip the projector is not formed: its orbitals
/// are followed from the last step's (`occupied`), for the spin `following`
/// says. A new [`occupied::Following`] makes the answer this matrix's alone.
#[allow(clippy::too_many_arguments)]
fn density_of(f: &Matrix, overlap: &Matrix, o: &Orthonormal, layout: &Layout, count: f64, s: &Settings, following: (&mut occupied::Following, usize)) -> (Matrix, Matrix, purify::Iterated) {
    let pr = s.product();
    let (z, zt) = (&o.z, &o.zt);
    let fs = Sparse::from_dense(f, layout, s.filter);
    let r = count.round() as usize;
    if s.clean_density && fs.is_full() && z.is_full() && (count - r as f64).abs() < 1e-9 && r > 0 && r + o.dropped < f.n {
        let clock = std::time::Instant::now();
        let found = following.0.lowest(f, &occupied::Metric { overlap, factor: z, out: o.out.as_deref() }, r, following.1);
        if std::env::var_os("PHYS_PROFILE").is_some() {
            let whole = found.gap.map_or(String::new(), |g| format!(", the whole matrix's levels once, gap {g:.3}"));
            // Not a number that went wrong: the whole matrix's levels are taken as they are.
            let to = if found.left.is_nan() { "and not corrected".to_string() } else { format!("to {:.1e}", found.left) };
            eprintln!("  occupied space: {} steps of {r} orbitals {to}{whole}; {:.2} s", found.steps, clock.elapsed().as_secs_f64());
        }
        let (d, w) = found.densities();
        return (d, w, purify::Iterated { steps: found.steps, products: 4 * found.steps, residual: found.left });
    }
    let mut fo = pr.mul(&pr.mul(zt, &fs), z);
    if let Some((_, out)) = &o.spaces {
        // What was left out has no level of its own (zero, among the occupied
        // ones for all this knows): put it above every level there is.
        let top = fo.gershgorin().1;
        fo = fo.combine(1.0, out, top, 0.0);
    }
    let (x, it) = purify::project(&fo, count, s.purifier, pr, s.max_steps);
    if s.clean_density {
        if let Some((p, w)) = clean_density(&x, z, overlap, f, count) {
            return (p, w, it);
        }
    }
    let p = pr.mul(&pr.mul(z, &x), zt);
    let w = pr.mul(&pr.mul(&p, &fs), &p);
    (p.to_dense(), w.to_dense(), it)
}

/// The density and energy-weighted density from the projector's factor.
///
/// `X ~ U U^T` by pivoted Cholesky at rank `count`, `L = Z U`, and `L` made
/// orthonormal in the overlap: `Z` leaves `L^T S L` off the identity by its
/// whitening error (1e-7 at cut 0.05), and `count` by `count` Newton-Schulz
/// steps take that to rounding. Then `D = L L^T` and `W = L (L^T F L) L^T`,
/// where the direct route's `W = D F D` carries the density's noise twice.
///
/// `None` where `X` is not a projector of that rank to `ORTHONORMAL` (the
/// purification did not finish, or there is nothing to factor). What is
/// dropped is the projector's own noise, which the direct product would carry
/// into the density amplified. Measured on two waters: 1e-12 to 2.5e-11 at cut
/// 0.1, 2e-10 to 1e-9 at cut 0.05.
fn clean_density(x: &Sparse, z: &Sparse, s: &Matrix, f: &Matrix, count: f64) -> Option<(Matrix, Matrix)> {
    use super::linalg::{pivoted_factor, product_nt, transpose};
    let r = count.round() as usize;
    let (xd, zd) = (x.to_dense(), z.to_dense());
    let n = xd.n;
    let u = pivoted_factor(&xd, r)?;
    let mut back = vec![0.0; n * n];
    product_nt(&u, &u, n, n, r, &mut back);
    let left = xd.a.iter().zip(&back).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
    // a (rows by k) times b (k by cols), and a^T.
    let times = |a: &[f64], b: &[f64], rows: usize, k: usize, cols: usize| {
        let mut bt = vec![0.0; k * cols];
        transpose(b, k, cols, &mut bt);
        let mut out = vec![0.0; rows * cols];
        product_nt(a, &bt, rows, cols, k, &mut out);
        out
    };
    let turned = |a: &[f64], rows: usize, cols: usize| {
        let mut out = vec![0.0; rows * cols];
        transpose(a, rows, cols, &mut out);
        out
    };
    let mut l = times(&zd.a, &u, n, n, r);
    let mut off = [0.0f64; 3];
    for step in &mut off {
        // M = L^T S L, then L (3 I - M) / 2.
        let sl = times(&s.a, &l, n, n, r);
        let mut m = times(&turned(&l, n, r), &sl, r, n, r);
        for i in 0..r {
            for j in 0..r {
                let e = m[i * r + j] - if i == j { 1.0 } else { 0.0 };
                *step = step.max(e.abs());
                m[i * r + j] = if i == j { 1.0 } else { 0.0 } - 0.5 * e;
            }
        }
        l = times(&l, &m, n, r, r);
    }
    if std::env::var_os("PHYS_PROFILE").is_some() {
        eprintln!("  clean density: projector less its rank-{r} factor {left:.1e}; L^T S L off the identity {:.1e}, {:.1e}, {:.1e}", off[0], off[1], off[2]);
    }
    if left > ORTHONORMAL || !(off[2] < ORTHONORMAL) {
        return None;
    }
    let mut d = Matrix::zeros(n);
    product_nt(&l, &l, n, n, r, &mut d.a);
    let fl = times(&f.a, &l, n, n, r);
    let e = times(&turned(&l, n, r), &fl, r, n, r);
    // The energies in the occupied space are symmetric; keep W so to the bit.
    let e: Vec<f64> = (0..r * r).map(|k| 0.5 * (e[k] + e[(k % r) * r + k / r])).collect();
    let le = times(&l, &e, n, r, r);
    let mut w = Matrix::zeros(n);
    product_nt(&le, &l, n, n, r, &mut w.a);
    Some((d, w))
}

/// The key a breakpoint of `problem` solved with `settings` carries: the
/// problem and every setting that changes the arithmetic.
pub fn breakpoint_key(problem: &Problem, settings: &Settings) -> String {
    // A screened exchange-correlation is appended only when set, so the keys of
    // breakpoints saved before it existed still match.
    let mut xc = if settings.xc_skip > 0.0 { format!(" xc_skip {:?}", settings.xc_skip.to_bits()) } else { String::new() };
    if settings.density_cutoff != super::linalg::DENSITY_CUTOFF {
        xc += &format!(" density_cutoff {:?}", settings.density_cutoff.to_bits());
    }
    // Appended when set, though it is the default: a breakpoint saved before
    // it existed holds densities from the direct product.
    if settings.clean_density {
        xc += " clean_density";
    }
    if settings.finish == Finish::Settled {
        xc += " settled";
    }
    if !settings.turns.is_empty() {
        xc += &format!(" turning {:?}", settings.turns);
    }
    if settings.start == Start::Molecules {
        xc += " from molecules";
        if settings.answering > 0 {
            xc += &format!(" answering {}", settings.answering);
        }
    }
    if let Some(c) = settings.coarse_grid(problem) {
        xc += &format!(" coarse {} {} {}", c.radial, c.angular, c.lmax);
    }
    // Likewise a box.
    let xc = match settings.periodic {
        Some(p) => {
            let leaning = if p.cell.is_square() { String::new() } else { format!(" leaning {:?}", p.cell.lean.map(f64::to_bits)) };
            xc + &format!(" box {:?} {:?}{leaning}", p.cell.lengths.map(f64::to_bits), p.width.to_bits())
        }
        None => xc,
    };
    format!("{} {:?} {:?} {:?} {:?} {:?}", checkpoint::key(problem, settings.filter), settings.purifier, settings.inverse, settings.bound.map(f64::to_bits), settings.local_coulomb.map(|(o, d)| (o.to_bits(), d.to_bits())), PoissonKey(settings.grid_coulomb)) + &xc
}

/// Each spin's exchange-correlation matrix on one grid, followed by its changes.
struct Spins(Vec<follow::Followed>);

impl Spins {
    /// One for each of `spins`, if an engine is installed that can take the grid.
    /// The energy that counts is taken of the full grid's densities (`exact`).
    fn new(basis: &super::basis::Basis, batches: &Batches, n: usize, spins: usize, exact: bool) -> Option<Spins> {
        (0..spins).map(|_| follow::Followed::new(basis, batches, n, exact)).collect::<Option<Vec<_>>>().map(Spins)
    }

    /// [`xc::exchange_correlation_and`], the densities at the points and the matrices
    /// through the engine.
    #[allow(clippy::too_many_arguments)]
    fn exchange_correlation(&mut self, basis: &super::basis::Basis, batches: &Batches, points: usize, f: super::functional::Functional, da: &Matrix, db: &Matrix, cutoff: f64, also: Option<&[f64]>) -> (f64, Matrix, Matrix) {
        if self.0.len() == 1 && da.a != db.a {
            // Set up for equal spins, and they are not.
            return xc::exchange_correlation_and(basis, batches, f, da, db, cutoff, also);
        }
        let dens: Vec<xc::AtPoints> = self.0.iter_mut().zip([da, db]).map(|(spin, d)| spin.density(basis, batches, points, d, cutoff, f.needs_gradient())).collect();
        let (exc, slopes) = xc::slopes_of_densities(batches, points, f, &dens, also);
        let mut made: Vec<Matrix> = slopes.into_iter().zip(&mut self.0).map(|(s, spin)| spin.matrix(basis, batches, da.n, s, f.needs_gradient())).collect();
        let vb = if made.len() == 2 { made.pop().expect("two") } else { made[0].clone() };
        (exc, made.pop().expect("one"), vb)
    }
}

/// How many spins have a density of their own.
fn spins(problem: &Problem) -> usize {
    if problem.alpha == problem.beta { 1 } else { 2 }
}

/// The full grids' matrices, followed.
struct FullGrids {
    coulomb: follow::Followed,
    /// What makes the density at the Poisson grid's points.
    density: follow::Whole,
    xc: Spins,
}

/// The Coulomb and exchange-correlation matrices of a density on one level's
/// grids: `J`, its energy, `E_xc` and each spin's `V_xc`.
#[allow(clippy::too_many_arguments)]
fn fields(eri: &Coulomb, xc_basis: &super::basis::Basis, batches: &Batches, points: usize, functional: super::functional::Functional, da: &Matrix, db: &Matrix, settings: &Settings, followed: &mut Option<FullGrids>, timing: &mut [f64; 5]) -> (Matrix, f64, f64, Matrix, Matrix) {
    let mut dt = da.clone();
    for (x, y) in dt.a.iter_mut().zip(&db.a) {
        *x += y;
    }
    let clock = std::time::Instant::now();
    let (j, ej) = match (eri, &mut *followed) {
        (Coulomb::Box(c), Some(f)) => c.build_followed(&dt, &mut f.coulomb, &mut f.density),
        _ => eri.build(&dt),
    };
    timing[2] += clock.elapsed().as_secs_f64();
    let clock = std::time::Instant::now();
    let (exc, vxa, vxb) = if settings.xc_skip > 0.0 || settings.density_cutoff <= 0.0 {
        let (exc, vxa, vxb, xd) = xc::exchange_correlation_factored(xc_basis, batches, functional, da, db, settings.xc_skip, settings.density_cutoff);
        if settings.xc_skip > 0.0 && std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("  exchange-correlation: {:.3} of the density work kept", xd.fraction());
        }
        (exc, vxa, vxb)
    } else if let Some(f) = followed {
        let (exc, va, vb) = f.xc.exchange_correlation(xc_basis, batches, points, functional, da, db, settings.density_cutoff, None);
        (exc, va, vb)
    } else {
        xc::exchange_correlation_and(xc_basis, batches, functional, da, db, settings.density_cutoff, None)
    };
    timing[3] += clock.elapsed().as_secs_f64();
    (j, ej, exc, vxa, vxb)
}

/// The commutator `FDS - SDF`, by sparse products.
///
/// Where the matrices have nothing to skip and the density is few orbitals' (every
/// one a step makes is, and the free atoms'), through its factor `D = L L^T`:
/// `(F L)(S L)^T` less its own transpose, three products of the whole order by
/// that few, where the four, or six with directions left out, are of the whole
/// order.
#[allow(clippy::too_many_arguments)]
fn commutator(f: &Matrix, d: &Matrix, s: &Matrix, ss: &Sparse, ortho: &Orthonormal, layout: &Layout, filter: f64) -> Vec<f64> {
    if ss.is_full() {
        if let Some(e) = commutator_of_orbitals(f, d, s, ortho) {
            return e;
        }
    }
    let fs = Sparse::from_dense(f, layout, filter);
    let ds = Sparse::from_dense(d, layout, filter);
    let fds = fs.mul(&ds, filter).mul(ss, filter);
    let sdf = ss.mul(&ds, filter).mul(&fs, filter);
    let e = fds.combine(1.0, &sdf, -1.0, 0.0);
    // A direction left out is not solved for, so what the commutator has along
    // it is not an error.
    match &ortho.spaces {
        Some((kept, _)) => kept.mul(&e, 0.0).mul(kept, 0.0).to_dense().a,
        None => e.to_dense().a,
    }
}

/// [`commutator`] through the density's factor; `None` where it has none to rounding.
fn commutator_of_orbitals(f: &Matrix, d: &Matrix, s: &Matrix, ortho: &Orthonormal) -> Option<Vec<f64>> {
    use super::linalg::{product_nt_shared, transpose, DensityFactor};
    let n = f.n;
    let l = DensityFactor::of(d, TO_ROUNDING)?;
    let r = l.r;
    let mut on_side = vec![0.0; r * n];
    transpose(&l.rows(&(0..n).collect::<Vec<_>>()), n, r, &mut on_side);
    let applied = |m: &Matrix| {
        let mut x = vec![0.0; n * r];
        product_nt_shared(&m.a, &on_side, n, r, n, &mut x);
        // A direction left out is not solved for, so what the commutator has along
        // it is not an error.
        if let Some(out) = &ortho.out {
            let k = ortho.dropped;
            let (mut xt, mut ot, mut in_it) = (vec![0.0; r * n], vec![0.0; k * n], vec![0.0; r * k]);
            transpose(&x, n, r, &mut xt);
            transpose(out, n, k, &mut ot);
            product_nt_shared(&xt, &ot, r, k, n, &mut in_it);
            let mut along = vec![0.0; n * r];
            product_nt_shared(out, &in_it, n, r, k, &mut along);
            x.iter_mut().zip(&along).for_each(|(x, a)| *x -= a);
        }
        x
    };
    let (fl, sl) = (applied(f), applied(s));
    let mut e = vec![0.0; n * n];
    product_nt_shared(&fl, &sl, n, n, r, &mut e);
    // A block at a time, so that the reads down the columns stay in the cache.
    const SIDE: usize = 32;
    for i in (0..n).step_by(SIDE) {
        for j in (0..=i).step_by(SIDE) {
            for a in i..(i + SIDE).min(n) {
                for b in j..(j + SIDE).min(a + 1) {
                    let x = e[a * n + b] - e[b * n + a];
                    (e[a * n + b], e[b * n + a]) = (x, -x);
                }
            }
        }
    }
    Some(e)
}

/// How far from the product of its factor, of its largest diagonal element, a
/// density may be for its commutator to be the factor's: what rounding leaves is
/// 1e-15.
const TO_ROUNDING: f64 = 1e-13;

/// Both spins' commutators, one after the other; computed once where the spins
/// are the same.
#[allow(clippy::too_many_arguments)]
fn commutators(f: [&Matrix; 2], d: [&Matrix; 2], s: &Matrix, ss: &Sparse, ortho: &Orthonormal, layout: &Layout, filter: f64) -> Vec<f64> {
    let mut e = commutator(f[0], d[0], s, ss, ortho, layout, filter);
    if f[0] == f[1] && d[0] == d[1] {
        e.extend_from_within(..);
    } else {
        e.extend(commutator(f[1], d[1], s, ss, ortho, layout, filter));
    }
    e
}

/// The coarse level's grids and Coulomb operator (`CoarseGrid`).
struct CoarseLevel {
    batches: Batches,
    images: Option<super::basis::Basis>,
    eri: Coulomb,
    points: usize,
    followed: std::cell::RefCell<Option<Spins>>,
    /// The density on the Poisson grid of a box.
    density: std::cell::RefCell<Option<follow::Followed>>,
    /// The occupied space, from one settling to the next too.
    occupied: std::cell::RefCell<occupied::Following>,
}

/// A step's densities, their energy-weighted ones and how each was purified.
type Densities = (Matrix, Matrix, Matrix, Matrix, [purify::Iterated; 2]);

impl CoarseLevel {
    /// With `engine` false the processor makes everything, whatever is installed.
    fn new(problem: &Problem, settings: &Settings, c: CoarseGrid, engine: bool) -> CoarseLevel {
        let basis = &problem.basis;
        let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
        let spec = settings.coulomb_spec().expect("coarse iterations need the grid Coulomb");
        let spec = poisson::PoissonSpec { radial: c.radial, theta: c.angular, lmax: c.lmax, matrix_radial: c.radial, ..spec };
        match settings.periodic {
            Some(p) => {
                let grid = periodic::grid(&p.cell, &atoms, c.radial, c.angular, problem.prune);
                let (lo, hi) = periodic::extent(&grid);
                let images = periodic::box_basis(basis, &p.cell, lo, hi);
                let batches = periodic::box_batches(&images, &grid);
                let points = grid.points.len();
                let charges: Vec<f64> = problem.nuclei.iter().map(|(z, _)| *z).collect();
                let eri = box_coulomb::BoxCoulomb::new(basis, p.cell, &atoms, &charges, grid, box_coulomb::BoxSpec { poisson: spec, width: p.width, nuclear_width: p.nuclear_width, grid_below: 0.0 });
                let density = engine.then(|| eri.followed_density()).flatten();
                let eri = Coulomb::Box(eri);
                let followed = std::cell::RefCell::new(engine.then(|| Spins::new(&images.basis, &batches, basis.size, spins(problem), false)).flatten());
                CoarseLevel { batches, images: Some(images.basis), eri, points, followed, density: std::cell::RefCell::new(density), occupied: Default::default() }
            }
            None => {
                let grid = molecular_pruned(&atoms, c.radial, c.angular, problem.prune);
                let batches = Batches::new(basis, &grid);
                let points = grid.points.len();
                let followed = std::cell::RefCell::new(engine.then(|| Spins::new(basis, &batches, basis.size, spins(problem), false)).flatten());
                CoarseLevel { batches, images: None, eri: Coulomb::Grid(poisson::GridCoulomb::new(basis, &atoms, grid, spec), basis.clone()), points, followed, density: Default::default(), occupied: Default::default() }
            }
        }
    }

    /// `h + J + V_xc` of each spin on the coarse grids. Both potentials are on
    /// one grid here, so they are added there and one matrix is made.
    ///
    /// In a box the nuclei's smooth potential goes with them, and `h` is what is not on
    /// a grid (`BoxCoulomb::nuclear_short`). It and the electrons' are nearly each
    /// other's opposite, and so are the errors a grid makes in their matrices: taken from
    /// the full grid, with the electrons' from this one, up to 1.2 hartree was left over
    /// for 27 waters, on combinations of diffuse functions. Before the first visit to the
    /// full grids nothing takes that off. Of 19 such boxes it put a level that is
    /// nobody's among the occupied ones of one, `t20`, whose solve never came back
    /// (`runs/e8f/hogg/children/t20.md`).
    fn fock(&self, h: &Matrix, problem: &Problem, da: &Matrix, db: &Matrix, settings: &Settings, timing: &mut [f64; 5]) -> (Matrix, Matrix) {
        let dt = Matrix { n: da.n, a: da.a.iter().zip(&db.a).map(|(a, b)| a + b).collect() };
        let clock = std::time::Instant::now();
        let (v, constant) = match &self.eri {
            Coulomb::Box(c) => {
                let (mut v, constant) = c.potential_followed(&dt, self.density.borrow_mut().as_mut());
                v.iter_mut().zip(c.nuclear_smooth()).for_each(|(v, n)| *v -= n);
                (v, constant)
            }
            Coulomb::Grid(g, basis) => (g.potential_of(basis, &dt), 0.0),
            _ => unreachable!("a coarse level's Coulomb is on a grid"),
        };
        timing[2] += clock.elapsed().as_secs_f64();
        let clock = std::time::Instant::now();
        let basis = self.images.as_ref().unwrap_or(&problem.basis);
        let (_, mut fa, mut fb) = match &mut *self.followed.borrow_mut() {
            Some(f) => f.exchange_correlation(basis, &self.batches, self.points, problem.functional, da, db, settings.density_cutoff, Some(&v)),
            None => xc::exchange_correlation_and(basis, &self.batches, problem.functional, da, db, settings.density_cutoff, Some(&v)),
        };
        for f in [&mut fa, &mut fb] {
            for (x, h) in f.a.iter_mut().zip(&h.a) {
                *x += h;
            }
            if let Coulomb::Box(c) = &self.eri {
                for (x, s) in f.a.iter_mut().zip(&c.overlap().a) {
                    *x += constant * s;
                }
            }
        }
        timing[3] += clock.elapsed().as_secs_f64();
        (fa, fb)
    }

    /// Iterates on the coarse grids, with `shift` added to each spin's matrix,
    /// from the densities given until the commutator is below `enough`, or, if a
    /// `tolerance` is given, until the predicted change is steady to a tenth of
    /// it. `past` is what earlier settlings visited, matrices without a shift:
    /// they hold for any shift, so the extrapolation starts from them.
    ///
    /// Returns the last densities made (`None` if the predicted change is
    /// within the tolerance: the caller is done with the ones it has), how many
    /// steps it took, and what the full grid's energy at the first density has
    /// still to change by: the shifted matrix integrated from the first density
    /// to the settled one, by the trapezoid. Infinite if it did not settle. Not
    /// the difference of the coarse energies, which was nine times too large at
    /// the last visit: the coarse Coulomb matrix is not quite the derivative of
    /// the coarse Coulomb energy, and that error is of the first order in the
    /// change.
    #[allow(clippy::too_many_arguments)]
    fn settle(&self, h: &Matrix, shift: Option<&(Matrix, Matrix)>, problem: &Problem, mut da: Matrix, mut db: Matrix, first: Option<(Matrix, Matrix)>, past: &mut Vec<Visited>, enough: f64, tolerance: Option<f64>, molecules: Option<&fragments::Molecules>, s: &Matrix, ss: &Sparse, ortho: &Orthonormal, layout: &Layout, settings: &Settings, timing: &mut [f64; 5]) -> (Option<Densities>, usize, f64) {
        // The trace of both ends' matrices with the change of the density.
        let along = |(f0, d0): &(Matrix, Matrix), f: &Matrix, d: &Matrix| -> f64 { (0..f.a.len()).map(|k| (f0.a[k] + f.a[k]) * (d.a[k] - d0.a[k])).sum() };
        let shifted = |mut f: Matrix, spin: usize| {
            if let Some(sh) = shift {
                f.a.iter_mut().zip(&[&sh.0, &sh.1][spin].a).for_each(|(x, y)| *x += y);
            }
            f
        };
        let clock = std::time::Instant::now();
        // The commutators of what `past` holds, with this settling's shift.
        let mut errors: Vec<Vec<f64>> = Vec::new();
        // Where the spins are the same and always have been, what is kept is
        // kept once: at 27 waters a matrix is 109 MB and the history six deep.
        let alike = problem.alpha == problem.beta && da == db && past.iter().all(|p| p.other.is_none()) && shift.is_none_or(|s| s.0 == s.1);
        let nothing = || Matrix::zeros(0);
        for p in past.iter() {
            let ((fa, da), other) = ((shifted(p.one.0.whole(), 0), p.one.1.whole()), p.other.as_ref());
            errors.push(below(&if alike {
                commutator(&fa, &da, s, ss, ortho, layout, settings.filter)
            } else {
                let (f, d) = other.unwrap_or(&p.one);
                commutators([&fa, &shifted(f.whole(), 1)], [&da, &d.whole()], s, ss, ortho, layout, settings.filter)
            }, fa.n));
        }
        timing[4] += clock.elapsed().as_secs_f64();
        let mut known = first;
        let mut began: Option<[(Matrix, Matrix); 2]> = None;
        let mut change = f64::INFINITY;
        for step in 1.. {
            let before = *timing;
            let (fa, fb) = known.take().unwrap_or_else(|| self.fock(h, problem, &da, &db, settings, timing));
            let clock = std::time::Instant::now();
            past.push(Visited { one: (Half::of(&fa), Half::of(&da)), other: (fa != fb || da != db).then(|| (Half::of(&fb), Half::of(&db))) });
            let fa = shifted(fa, 0);
            let fb = if alike { nothing() } else { shifted(fb, 1) };
            let e = if alike { commutator(&fa, &da, s, ss, ortho, layout, settings.filter) } else { commutators([&fa, &fb], [&da, &db], s, ss, ortho, layout, settings.filter) };
            let began = began.get_or_insert_with(|| [(fa.clone(), da.clone()), if alike { (nothing(), nothing()) } else { (fb.clone(), db.clone()) }]);
            let emax = e.iter().fold(0.0f64, |a, b| a.max(b.abs()));
            errors.push(below(&e, fa.n));
            if errors.len() > REMEMBERED {
                errors.remove(0);
                past.remove(0);
            }
            let was = change;
            change = if alike { along(&began[0], &fa, &da) } else { 0.5 * (along(&began[0], &fa, &da) + along(&began[1], &fb, &db)) };
            let steady = step > 1 && tolerance.is_some_and(|t| (change - was).abs() < 0.1 * t);
            let settled = emax < enough || steady;
            if settings.finish == Finish::Visited && steady && change.abs() < tolerance.unwrap_or(0.0) {
                timing[4] += clock.elapsed().as_secs_f64();
                return (None, step, change);
            }
            let done = settled || step >= COARSE_STEPS;
            // The weights add up to one, so the shift goes in once, after them.
            let molecules = molecules.filter(|_| alike);
            let weights = if errors.len() >= 2 {
                molecules.and_then(|m| m.weights(&errors, fa.n, &self.occupied.borrow())).or_else(|| super::scf::diis_weights(&errors.iter().map(|e| &e[..]).collect::<Vec<_>>()))
            } else {
                None
            };
            // Where the molecules answer for themselves, what they answer from.
            let mean = molecules.filter(|m| m.answer()).map(|_| match &weights {
                Some(c) => Half::mixed(c, &past.iter().map(|p| &p.one.1).collect::<Vec<_>>()),
                None => da.clone(),
            });
            let (fa, fb) = match weights {
                Some(c) => {
                    let spin = |i: usize| shifted(Half::mixed(&c, &past.iter().map(|p| if i == 0 { &p.one.0 } else { &p.other.as_ref().unwrap_or(&p.one).0 }).collect::<Vec<_>>()), i);
                    drop((fa, fb));
                    (spin(0), if alike { nothing() } else { spin(1) })
                }
                None => (fa, fb),
            };
            let following = &mut *self.occupied.borrow_mut();
            let (pa, wa, ia) = match molecules {
                Some(m) => m.step(&fa, mean.as_ref(), &occupied::Metric { overlap: s, factor: &ortho.z, out: ortho.out.as_deref() }, following).map(|(p, w)| (p, w, purify::Iterated { steps: 1, products: 1, residual: 0.0 })),
                None => None,
            }.unwrap_or_else(|| density_of(&fa, s, ortho, layout, problem.alpha, settings, (&mut *following, 0)));
            let (pb, wb, ib) = if alike || (problem.alpha == problem.beta && fa == fb) { (pa.clone(), wa.clone(), ia) } else { density_of(&fb, s, ortho, layout, problem.beta, settings, (following, 1)) };
            timing[4] += clock.elapsed().as_secs_f64();
            if std::env::var_os("PHYS_PROFILE").is_some() {
                eprintln!("    coarse step {step}: commutator {emax:.1e}, change {change:.2e}; Coulomb {:.1} s, exchange-correlation {:.1} s, purification {:.1} s", timing[2] - before[2], timing[3] - before[3], timing[4] - before[4]);
            }
            if done {
                return (Some((pa, pb, wa, wb, [ia, ib])), step, if settled { change } else { f64::INFINITY });
            }
            (da, db) = (pa, pb);
        }
        unreachable!("the loop returns")
    }
}

/// A symmetric matrix by its lower half, row by row: what is remembered is kept so,
/// for at 27 waters a matrix is 109 MB and twelve are.
struct Half {
    n: usize,
    a: Aside,
}

impl Half {
    fn of(m: &Matrix) -> Half {
        let mut a = Vec::with_capacity(m.n * (m.n + 1) / 2);
        (0..m.n).for_each(|i| a.extend_from_slice(&m.a[i * m.n..i * m.n + i + 1]));
        Half { n: m.n, a: Aside::of(a) }
    }

    fn whole(&self) -> Matrix {
        Half::both(self.n, &self.a.get())
    }

    fn both(n: usize, a: &[f64]) -> Matrix {
        let mut m = Matrix::zeros(n);
        let mut from = 0;
        for i in 0..n {
            for (j, x) in a[from..from + i + 1].iter().enumerate() {
                (m.a[i * n + j], m.a[j * n + i]) = (*x, *x);
            }
            from += i + 1;
        }
        m
    }

    /// The combination of `of` with the weights `c`.
    fn mixed(c: &[f64], of: &[&Half]) -> Matrix {
        let n = of[0].n;
        let mut sum = vec![0.0; n * (n + 1) / 2];
        for (c, h) in c.iter().zip(of) {
            sum.iter_mut().zip(h.a.get().iter()).for_each(|(x, y)| *x += c * y);
        }
        Half::both(n, &sum)
    }
}

/// What lies below the diagonal in each of the `n x n` commutators end to end in
/// `e`: they are antisymmetric, so it is all of them, and a sum of products over it
/// is half the whole's.
fn below(e: &[f64], n: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(e.len() / (n * n).max(1) * (n * n.saturating_sub(1) / 2));
    e.chunks_exact((n * n).max(1)).for_each(|e| (1..n).for_each(|i| out.extend_from_slice(&e[i * n..i * n + i])));
    out
}

/// A density a settling has been at, and the matrix it gave, without a shift; the
/// second spin's where it differs.
struct Visited {
    one: (Half, Half),
    other: Option<(Half, Half)>,
}

/// How many of the coarse iterations' matrices are extrapolated from, and
/// carried from one settling to the next.
const REMEMBERED: usize = 6;

/// The commutator the coarse iterations are carried to before the first visit to
/// the full grids. What the grids differ by, dispersion included, is 4e-3 to
/// 5e-3 there on eight waters whatever this is, so 1e-3 was a step for nothing.
const BEGUN: f64 = 4e-3;

/// How far below the full grid's commutator a settling goes. The next visit's is
/// about a twenty-fifth of this one's however far it goes (eight waters: 4.3e-3
/// then 1.7e-4 from here, 4.8e-3 then 1.9e-4 from 0.03).
const SETTLED: f64 = 0.1;

/// The same where the coarse steps' density is the answer (`Finish::Settled`): below
/// the twenty-fifth that the grids leave in it. Four CO2's worst force,
/// hartree/bohr, from a solve to 1e-9: 1.9e-4 ended where the energy stood still to a
/// tenth of 1e-6, 3.4e-5 at a tenth of the commutator, 1.4e-5 here.
const ANSWER: f64 = 0.03;

/// Coarse steps between two visits to the full grid, at most: a coarse
/// problem that will not settle is not waited for, and the solve goes on without
/// the coarse grid.
const COARSE_STEPS: usize = 30;

/// Solves `problem` without an eigensolver; the same answer as
/// `scf::solve(problem, max_iterations, tolerance)` to its tolerance.
///
/// `levels_alpha` and `levels_beta` come back empty (no orbitals are formed)
/// and `smallest_overlap` as zero (the overlap is not diagonalised); `timing[4]`
/// is the purification's time where the dense solver's is diagonalisation's.
pub fn solve(problem: &Problem, max_iterations: usize, tolerance: f64, settings: &Settings) -> (Solution, Report) {
    assert!(settings.waves.is_empty() || settings.smearing > 0.0, "waves are for levels filled in part");
    assert!(settings.denser.is_empty() || !settings.waves.is_empty(), "a finer grid is of waves");
    if settings.smearing > 0.0 {
        let (solution, report, _) = sampled::smeared::solve(problem, max_iterations, tolerance, settings, false);
        return (solution, report);
    }
    if !settings.turns.is_empty() || settings.once {
        let (solution, report, _) = sampled::solve(problem, max_iterations, tolerance, settings, false);
        return (solution, report);
    }
    let (solution, report, _) = solve_keeping(problem, max_iterations, tolerance, settings);
    (solution, report)
}

/// [`solve`], and the energy's gradient at its answer (`gradient`, with
/// [`CoulombGradient::Exact`]). In a box this takes the forces on the grids and
/// the electrostatics the solve already has, where `gradient` by itself has to
/// make them again.
pub fn solve_with_gradient(problem: &Problem, max_iterations: usize, tolerance: f64, settings: &Settings) -> (Solution, Report, Vec<[f64; 3]>) {
    assert!(settings.waves.is_empty() || settings.smearing > 0.0, "waves are for levels filled in part");
    assert!(settings.denser.is_empty() || !settings.waves.is_empty(), "a finer grid is of waves");
    if settings.smearing > 0.0 {
        let (solution, report, g) = sampled::smeared::solve(problem, max_iterations, tolerance, settings, true);
        return (solution, report, g.expect("asked for"));
    }
    if !settings.turns.is_empty() || settings.once {
        let (solution, report, g) = sampled::solve(problem, max_iterations, tolerance, settings, true);
        return (solution, report, g.expect("asked for"));
    }
    let (solution, mut report, kept) = solve_keeping(problem, max_iterations, tolerance, settings);
    let clock = std::time::Instant::now();
    let g = match (settings.periodic, kept) {
        (Some(p), Some(kept)) => box_gradient(problem, &solution, settings, p, Some(kept)),
        _ => gradient(problem, &solution, settings, CoulombGradient::Exact),
    };
    report.gradient_seconds = clock.elapsed().as_secs_f64();
    (solution, report, g)
}

/// What a solve in a box made that its forces need too.
struct Kept {
    grid: super::grid::Grid,
    batches: Batches,
    images: super::basis::Basis,
    coulomb: box_coulomb::BoxCoulomb,
}

fn solve_keeping(problem: &Problem, max_iterations: usize, tolerance: f64, settings: &Settings) -> (Solution, Report, Option<Kept>) {
    let basis = &problem.basis;
    let n = basis.size;
    let layout = Layout::of_basis(basis);
    let mut timing = [0.0f64; 5];
    let start = std::time::Instant::now();
    let profile = std::env::var_os("PHYS_PROFILE").is_some();
    let lap = |name: &str| {
        if profile {
            eprintln!("  set-up: {name} by {:.1} s", start.elapsed().as_secs_f64());
        }
    };
    let clock = std::time::Instant::now();
    let (s, t, v) = match settings.periodic {
        // In a box the attraction comes with the electrostatics, below.
        Some(p) => {
            let (s, t) = periodic::overlap_kinetic(basis, &p.cell);
            (s, t, Matrix::zeros(n))
        }
        None => one_electron(basis, &problem.nuclei),
    };
    let mut h = t.clone();
    for k in 0..n * n {
        h.a[k] += v.a[k];
    }
    if problem.relativistic {
        let cell = settings.periodic.map(|p| p.cell);
        super::dressed::add(&mut h, &super::dressed::Relativity::new(basis, &problem.nuclei, cell.as_ref()).blocks().matrix(cell.as_ref()));
    }
    // In a box, `h` without what of the attraction is on the full grid: each level of
    // grids has that on its own (`CoarseLevel::fock`).
    let mut off_grid = None;
    // The grid Coulomb needs the exchange-correlation grid, built below.
    let eri = match (&problem.auxiliary, settings.local_coulomb) {
        _ if settings.grid_coulomb.is_some() => None,
        (Some(aux), Some((overlap, domain))) => {
            let atoms: Vec<[f64; 3]> = problem.nuclei.iter().map(|(_, p)| *p).collect();
            Some(Coulomb::Local(coulomb::LocalCoulomb::new(basis, aux, &atoms, overlap, domain)))
        }
        (None, Some(_)) => panic!("a local Coulomb fit needs an auxiliary basis"),
        (None, None) => Some(Coulomb::Exact(Repulsion::new(basis))),
        (Some(aux), None) => Some(Coulomb::Fitted(Fitted::new(basis, aux, &s))),
    };
    timing[0] = clock.elapsed().as_secs_f64();
    lap("overlap and kinetic energy");
    let clock = std::time::Instant::now();
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let (grid, batches, images) = match settings.periodic {
        Some(p) => {
            let grid = periodic::grid(&p.cell, &atoms, problem.radial, problem.theta, problem.prune);
            let (lo, hi) = periodic::extent(&grid);
            let images = periodic::box_basis(basis, &p.cell, lo, hi);
            let batches = periodic::box_batches(&images, &grid);
            (grid, batches, Some(images.basis))
        }
        None => {
            let grid = molecular_pruned(&atoms, problem.radial, problem.theta, problem.prune);
            let batches = Batches::new(basis, &grid);
            (grid, batches, None)
        }
    };
    lap("exchange-correlation grid");
    // The functions the exchange-correlation's batches name: the cell's and
    // their images in a box.
    let xc_basis = images.as_ref().unwrap_or(basis);
    let eri = match eri {
        Some(e) => e,
        None if settings.periodic.is_some() => {
            let p = settings.periodic.expect("set");
            let spec = settings.coulomb_spec().expect("a box needs the grid Coulomb's settings");
            let egrid = if spec.matrix_radial == problem.radial { grid.clone() } else { periodic::grid(&p.cell, &atoms, spec.matrix_radial, problem.theta, problem.prune) };
            let charges: Vec<f64> = problem.nuclei.iter().map(|(z, _)| *z).collect();
            let c = box_coulomb::BoxCoulomb::new(basis, p.cell, &atoms, &charges, egrid, box_coulomb::BoxSpec { poisson: spec, width: p.width, nuclear_width: p.nuclear_width, grid_below: p.grid_below });
            lap("electrostatics");
            for (x, y) in h.a.iter_mut().zip(&c.nuclear_short(basis, 0).a) {
                *x += y;
            }
            off_grid = Some(h.clone());
            for (x, y) in h.a.iter_mut().zip(&c.nuclear_smooth_matrix(n, 0).a) {
                *x -= y;
            }
            lap("nuclear attraction");
            Coulomb::Box(c)
        }
        None => {
            let spec = settings.coulomb_spec().expect("set");
            let egrid = if spec.matrix_radial == problem.radial { grid.clone() } else { molecular_pruned(&atoms, spec.matrix_radial, problem.theta, problem.prune) };
            Coulomb::Grid(poisson::GridCoulomb::new(basis, &atoms, egrid, spec), basis.clone())
        }
    };
    let nonlocal = problem.nonlocal.filter(|_| settings.periodic.is_none()).map(|spec| {
        let g = molecular_pruned(&atoms, spec.radial, spec.theta, false);
        let b = Batches::new(basis, &g);
        (spec, g, b)
    });
    // In a box, its own grid with images (`box_vdw`).
    let box_nonlocal = match (problem.nonlocal, settings.periodic) {
        (Some(spec), Some(p)) => Some((spec, p.cell, box_vdw::BoxNonlocalGrid::new(basis, &p.cell, &atoms, &spec))),
        _ => None,
    };
    timing[1] = clock.elapsed().as_secs_f64();
    let mut e_nn = 0.0;
    if let Coulomb::Box(c) = &eri {
        e_nn = c.nuclear_repulsion();
    }
    for (i, (zi, pi)) in problem.nuclei.iter().enumerate().filter(|_| settings.periodic.is_none()) {
        for (zj, pj) in problem.nuclei.iter().take(i) {
            let r = ((pi[0] - pj[0]).powi(2) + (pi[1] - pj[1]).powi(2) + (pi[2] - pj[2]).powi(2)).sqrt();
            e_nn += zi * zj / r;
        }
    }
    let clock = std::time::Instant::now();
    let ss = Sparse::from_dense(&s, &layout, settings.filter);
    let (ortho, inv, whitening) = inverse_factor_checked(&s, &ss, settings);
    lap("the overlap's inverse factor");
    let key = breakpoint_key(problem, settings);
    let saved = settings.breakpoint.as_deref().and_then(|p| checkpoint::load(p, &key));
    let resumed_from = saved.as_ref().map(|st| st.iterations);
    let molecules = match settings.start {
        Start::Molecules => fragments::Molecules::new(problem, &s, settings),
        Start::Given => None,
    };
    if let Some(m) = &molecules {
        lap(&format!("{} molecules by themselves", m.count()));
    }
    let given = molecules.as_ref().and_then(|m| m.density()).map(|d| (d.clone(), d)).or_else(|| problem.guess.clone());
    // The electrons alone with the nuclei, where nothing better is given to start
    // from. The energy-weighted densities are `None` until a step makes them.
    let bare = saved.is_none() && given.is_none();
    let first = bare.then(|| {
        let of = |count: f64| density_of(&h, &s, &ortho, &layout, count, settings, (&mut Default::default(), 0));
        let a = of(problem.alpha);
        let b = if problem.alpha == problem.beta { a.clone() } else { of(problem.beta) };
        (a, b)
    });
    let mut purified = [purify::Iterated { steps: 0, products: 0, residual: 0.0 }; 2];
    let mut weighted = None;
    let (mut da, mut db, mut hist, mut last, start) = match (saved, first) {
        (Some(st), _) => (st.da, st.db, st.history, st.last, st.iterations),
        (None, Some(((ga, wa, pa), (gb, wb, pb)))) => {
            purified = [pa, pb];
            weighted = Some((wa, wb));
            (ga, gb, Vec::new(), f64::INFINITY, 0)
        }
        (None, None) => {
            let (a, b) = given.expect("not bare");
            (a, b, Vec::new(), f64::INFINITY, 0)
        }
    };
    timing[4] += clock.elapsed().as_secs_f64();
    let mut coarse = settings.coarse_grid(problem).map(|c| {
        let clock = std::time::Instant::now();
        let level = CoarseLevel::new(problem, settings, c, true);
        timing[1] += clock.elapsed().as_secs_f64();
        level
    });
    lap("first density and coarse grids");
    // Not needed where nothing is coarse.
    let off_grid = off_grid.filter(|_| coarse.is_some());
    let coarse_h = |h| off_grid.as_ref().unwrap_or(h);
    let mut past = Vec::new();
    let mut coarse_steps = 0;
    if let (Some(c), None) = (&coarse, resumed_from) {
        // To where the grids' difference is what is left, and no further.
        let (made, steps, _) = c.settle(coarse_h(&h), None, problem, da, db, None, &mut past, BEGUN, None, molecules.as_ref(), &s, &ss, &ortho, &layout, settings, &mut timing);
        let (a, b, wa, wb, how) = made.expect("without a tolerance the densities are made");
        (da, db, weighted, purified) = (a, b, Some((wa, wb)), how);
        coarse_steps += steps;
    }
    let mut energy = 0.0;
    let mut converged = false;
    let mut iterations = start;
    let mut parts = (0.0, 0.0, 0.0);
    let mut last_nonlocal = 0.0;
    let mut history = Vec::new();
    let mut since_save = std::time::Instant::now();
    let mut visited = f64::INFINITY;
    let mut changed: f64 = 0.0;
    let mut followed = match &eri {
        Coulomb::Box(c) => c.followed().zip(Spins::new(xc_basis, &batches, n, spins(problem), true)).map(|(coulomb, xc)| FullGrids { coulomb, density: Default::default(), xc }),
        _ => None,
    };
    let mut followed_nonlocal = box_nonlocal.as_ref().and_then(|(_, _, g)| g.followed(n));
    for it in start..max_iterations {
        iterations = it + 1;
        let mut dt = da.clone();
        for k in 0..n * n {
            dt.a[k] += db.a[k];
        }
        let clock = std::time::Instant::now();
        let spent = timing[2] + timing[3];
        let mut others = || fields(&eri, xc_basis, &batches, grid.points.len(), problem.functional, &da, &db, settings, &mut followed, &mut timing);
        let mut dispersion = || box_nonlocal.as_ref().map(|(spec, cell, g)| g.energy_and_matrix_followed(cell, spec, &dt, followed_nonlocal.as_mut()));
        // Where an engine makes dispersion's double sum the processor would wait for it,
        // and it has the full grids' densities to make meanwhile. Neither needs the other.
        let ((j, ej, exc, mut vxa, mut vxb), boxed) = if box_nonlocal.is_some() && super::vdw::has_row_engine() {
            std::thread::scope(|s| {
                let beside = s.spawn(dispersion);
                (others(), beside.join().expect("dispersion beside the others"))
            })
        } else {
            (others(), dispersion())
        };
        if profile {
            eprintln!("  the full grids' matrices, with dispersion's: {:.1} s", clock.elapsed().as_secs_f64());
        }
        // What the others did not count is dispersion's.
        timing[3] += clock.elapsed().as_secs_f64() - (timing[2] + timing[3] - spent);
        let clock = std::time::Instant::now();
        let mut enl = 0.0;
        if let Some((spec, g, b)) = &nonlocal {
            let dens = super::vdw::density_and_gradient_on(basis, b, &dt, g.points.len());
            let nl = super::vdw::nonlocal_of(g, &dens, spec, false).nl;
            let v = super::vdw::nonlocal_matrix(basis, b, &dens, &nl);
            for k in 0..n * n {
                vxa.a[k] += v.a[k];
                vxb.a[k] += v.a[k];
            }
            enl = nl.energy;
        }
        if let Some((e, v)) = boxed {
            for k in 0..n * n {
                vxa.a[k] += v.a[k];
                vxb.a[k] += v.a[k];
            }
            enl = e;
        }
        timing[3] += clock.elapsed().as_secs_f64();
        if profile && enl != 0.0 {
            eprintln!("  non-local correlation: {enl:.10}");
        }
        let clock = std::time::Instant::now();
        let mut fa = h.clone();
        let mut fb = h.clone();
        for k in 0..n * n {
            fa.a[k] += j.a[k] + vxa.a[k];
            fb.a[k] += j.a[k] + vxb.a[k];
        }
        if weighted.is_none() {
            // A resumed solve may be done at its first visit: the density it was
            // saved with at this matrix's levels.
            let at_levels = |f: &Matrix, d: &Matrix| {
                let mut half = vec![0.0; n * n];
                super::linalg::product_nt_shared(&d.a, &f.a, n, n, n, &mut half);
                let mut w = Matrix::zeros(n);
                super::linalg::symmetric_product(&half, &d.a, n, n, &mut w.a);
                w
            };
            weighted = Some((at_levels(&fa, &da), at_levels(&fb, &db)));
        }
        let e1 = h.dot(&dt);
        energy = e1 + ej + exc + enl + e_nn;
        last_nonlocal = enl;
        parts = (e1, ej, exc);
        let e = commutators([&fa, &fb], [&da, &db], &s, &ss, &ortho, &layout, settings.filter);
        let emax = e.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        history.push((energy, emax));
        if ((energy - last).abs() < tolerance && emax < tolerance.sqrt()) || emax < COMMUTATOR_CONVERGED {
            converged = true;
            timing[4] += clock.elapsed().as_secs_f64();
            break;
        }
        last = energy;
        // A visit that did not halve the commutator says that the coarse
        // iterations are not helping, and one that did not settle that they
        // cannot: the solve goes on from here as if there were none.
        if emax > 0.5 * visited {
            coarse = None;
        }
        visited = emax;
        if let Some(c) = &coarse {
            timing[4] += clock.elapsed().as_secs_f64();
            // What the full grid's matrix has that the coarse one's lacks, at
            // this density; then the coarse iterations with that added.
            let (ca, cb) = c.fock(coarse_h(&h), problem, &da, &db, settings, &mut timing);
            let less = |f: &Matrix, c: &Matrix| Matrix { n, a: f.a.iter().zip(&c.a).map(|(x, y)| x - y).collect() };
            let shift = (less(&fa, &ca), less(&fb, &cb));
            // Where this settling may be the last, its density is the answer, and the
            // energy standing still says little of that.
            let answer = settings.finish == Finish::Settled && emax < tolerance.sqrt();
            let enough = (if answer { ANSWER } else { SETTLED } * emax).max(COMMUTATOR_CONVERGED);
            let near = (settings.finish == Finish::Visited && emax < tolerance.sqrt()).then_some(tolerance);
            let (made, steps, change) = c.settle(coarse_h(&h), Some(&shift), problem, da.clone(), db.clone(), Some((ca, cb)), &mut past, enough, near, molecules.as_ref(), &s, &ss, &ortho, &layout, settings, &mut timing);
            coarse_steps += steps;
            if std::env::var_os("PHYS_PROFILE").is_some() {
                eprintln!("  full step {}: energy {energy:.12}, commutator {emax:.1e}, then {steps} coarse steps to {change:.4e} from here; so far Coulomb {:.1} s, exchange-correlation {:.1} s, purification {:.1} s", it + 1, timing[2], timing[3], timing[4]);
            }
            // The same test as two visits agreeing, without the second: what is
            // left to change is measured on the coarse grids: right to a tenth of
            // itself at the first visit and to 1e-8 hartree at the last, over
            // three pairs (`runs/e8f/hogg/faster.md`).
            let left = match settings.finish {
                Finish::Visited => change,
                Finish::Settled => change * (change / changed).abs().sqrt().min(1.0),
            };
            changed = change;
            if emax < tolerance.sqrt() && left.abs() < tolerance {
                if let (Finish::Settled, Some(made)) = (settings.finish, made) {
                    let (a, b, wa, wb, how) = made;
                    (da, db, weighted, purified) = (a, b, Some((wa, wb)), how);
                    energy += change;
                }
                converged = true;
                break;
            }
            if change.is_finite() {
                let (a, b, wa, wb, how) = made.expect("a change above the tolerance comes with densities");
                (da, db, weighted, purified) = (a, b, Some((wa, wb)), how);
            } else {
                coarse = None;
            }
            if coarse.is_some() {
                if let Some(path) = &settings.breakpoint {
                    let st = checkpoint::State { iterations: it + 1, last, da: da.clone(), db: db.clone(), history: Vec::new() };
                    checkpoint::save(path, &key, &st).expect("the breakpoint can be written");
                }
                continue;
            }
        }
        hist.push((fa.clone(), fb.clone(), e));
        if hist.len() > 10 {
            hist.remove(0);
        }
        let (fa_x, fb_x) = if hist.len() >= 2 { super::scf::diis(&hist).unwrap_or((fa, fb)) } else { (fa, fb) };
        let (pa, wa_new, ia) = density_of(&fa_x, &s, &ortho, &layout, problem.alpha, settings, (&mut Default::default(), 0));
        let (pb, wb_new, ib) = if problem.alpha == problem.beta && fa_x == fb_x { (pa.clone(), wa_new.clone(), ia) } else { density_of(&fb_x, &s, &ortho, &layout, problem.beta, settings, (&mut Default::default(), 0)) };
        da = pa;
        db = pb;
        weighted = Some((wa_new, wb_new));
        purified = [ia, ib];
        timing[4] += clock.elapsed().as_secs_f64();
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!(
                "  linear step {}: energy {energy:.10}, commutator {emax:.1e}; so far Coulomb {:.1} s, exchange-correlation {:.1} s, purification {:.1} s",
                it + 1,
                timing[2],
                timing[3],
                timing[4]
            );
        }
        if let Some(path) = &settings.breakpoint {
            if since_save.elapsed().as_secs_f64() >= settings.save_every {
                let st = checkpoint::State { iterations: it + 1, last, da: da.clone(), db: db.clone(), history: hist.clone() };
                checkpoint::save(path, &key, &st).expect("the breakpoint can be written");
                since_save = std::time::Instant::now();
            }
        }
    }
    let fitted = match &eri {
        Coulomb::Fitted(f) => {
            let mut dt = da.clone();
            for k in 0..n * n {
                dt.a[k] += db.a[k];
            }
            f.coefficients(&dt)
        }
        Coulomb::Exact(_) | Coulomb::Local(_) | Coulomb::Grid(..) | Coulomb::Box(_) => Vec::new(),
    };
    let others = if settings.others.is_empty() {
        Vec::new()
    } else {
        let (spec, g, b) = nonlocal.as_ref().expect("other functionals are asked of a molecule alone with a non-local correlation, or of a box whose functions turn");
        let mut dt = da.clone();
        dt.a.iter_mut().zip(&db.a).for_each(|(x, y)| *x += y);
        let dens = super::vdw::density_and_gradient_on(basis, b, &dt, g.points.len());
        others_than(
            (problem.functional, spec.z_ab),
            &settings.others,
            &|f| xc::exchange_correlation_and(basis, &batches, f, &da, &db, settings.density_cutoff, None).0,
            &|z_ab| super::vdw::nonlocal_of(g, &dens, &super::vdw::NonlocalSpec { z_ab, ..*spec }, false).nl.energy,
        )
    };
    let (wa, wb) = weighted.unwrap_or_else(|| (Matrix::zeros(n), Matrix::zeros(n)));
    let fill = (ortho.z.fill(), Sparse::from_dense(&da, &layout, settings.filter).fill());
    let solution = Solution {
        energy,
        converged,
        iterations,
        levels_alpha: Vec::new(),
        levels_beta: Vec::new(),
        weighted_alpha: wa,
        weighted_beta: wb,
        density_alpha: da,
        density_beta: db,
        kinetic_and_nuclear: parts.0,
        coulomb: parts.1,
        exchange_correlation: parts.2,
        nuclear_repulsion: e_nn,
        nonlocal: last_nonlocal,
        timing,
        history,
        kept: n - ortho.dropped,
        smallest_overlap: ortho.smallest,
        fitted,
    };
    let kept = match (eri, images) {
        (Coulomb::Box(coulomb), Some(images)) => Some(Kept { grid, batches, images, coulomb }),
        _ => None,
    };
    (solution, Report { inverse_sqrt: inv, purified, fill, resumed_from, whitening, gradient_seconds: 0.0, coarse_steps, others, smeared: None }, kept)
}

/// How much higher `others` have the energy of one density than `own` has: each a functional and
/// its kernel's constant, their semilocal and non-local parts by the two given. No constant is asked about twice.
fn others_than(own: (super::functional::Functional, f64), others: &[(super::functional::Functional, f64)], semilocal: &dyn Fn(super::functional::Functional) -> f64, nonlocal: &dyn Fn(f64) -> f64) -> Vec<f64> {
    let mut known: Vec<(f64, f64)> = Vec::new();
    let mut all = |(f, z): (super::functional::Functional, f64)| {
        let far = known.iter().find(|k| k.0 == z).map(|k| k.1).unwrap_or_else(|| {
            known.push((z, nonlocal(z)));
            known.last().expect("just put").1
        });
        semilocal(f) + far
    };
    let own = all(own);
    others.iter().map(|o| all(*o) - own).collect()
}

/// How the grid Coulomb's term of the gradient is taken.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CoulombGradient {
    /// Central differences of the grid Coulomb energy `D . J(D) / 2` at the
    /// solve's density, each atom moved by `step` bohr with its basis functions
    /// and both grids: no solve is repeated, two Coulomb builds per coordinate.
    /// The derivative of the energy the solve computed, to the differences'
    /// error (the net force came out zero to 5e-8 on one water at step 1e-3,
    /// `runs/e8f/hogg/forces/coulomb-fd-w1.txt`). Slow: `6 N` builds for `N` atoms.
    Differences { step: f64 },
    /// `GridCoulomb::gradient_exact`: the analytic derivative of the same
    /// energy, the grids' and the expansion centres' motion included. The one
    /// to use: on one water it agrees with differences of the grid Coulomb
    /// energy alone to the differences' own error (2e-7 at step 2.5e-4), in
    /// 1.9 s where `Differences` took 16 s
    /// (`runs/e8f/hogg/forces/coulomb-fd-exact-w1.txt`).
    Exact,
    /// `GridCoulomb::gradient`: the exact-integral form on the matrix grid,
    /// without the grids' own response. Measured 7.9e-5 hartree/bohr off on
    /// one water's oxygen at radial 200, not shrinking with the grid (a large
    /// core term almost cancelled by the nuclear attraction), so not for use;
    /// kept as the measured counter-example in `tests/linear.rs`.
    Continuous,
}

/// The energy's gradient with respect to the nuclei, hartree per bohr (the
/// forces are its negative), for a `solution` this solver returned for
/// `problem` under `settings`. With the grid Coulomb it is
/// [`gradient::gradient_with_coulomb`] (every term of the dense gradient but
/// the Coulomb one) plus the Coulomb term taken as `coulomb` says; with the
/// density-fitted Coulomb it is the dense solver's [`gradient::gradient`],
/// whose Coulomb term reads the fit the solve returns (`coulomb` is then not
/// read). The local fit and the exact four-index Coulomb have no gradient yet.
pub fn gradient(problem: &Problem, solution: &Solution, settings: &Settings, coulomb: CoulombGradient) -> Vec<[f64; 3]> {
    use super::gradient::{function_owners, gradient as dense_gradient, gradient_with_coulomb};
    assert!(settings.turns.is_empty() && !settings.once, "the ways' own densities are the solve's alone: `solve_with_gradient`");
    if let Some(p) = settings.periodic {
        return box_gradient(problem, solution, settings, p, None);
    }
    match settings.coulomb_spec() {
        Some(spec) => {
            let mut d = solution.density_alpha.clone();
            for (x, y) in d.a.iter_mut().zip(&solution.density_beta.a) {
                *x += y;
            }
            let term = match coulomb {
                CoulombGradient::Differences { step } => coulomb_differences(problem, &d, spec, step),
                CoulombGradient::Exact => {
                    let (atoms, egrid) = coulomb_grids(problem, spec);
                    let g = poisson::GridCoulomb::new(&problem.basis, &atoms, egrid, spec);
                    g.gradient_exact(&problem.basis, &d, &function_owners(&problem.basis, &problem.nuclei))
                }
                CoulombGradient::Continuous => {
                    let (atoms, egrid) = coulomb_grids(problem, spec);
                    let g = poisson::GridCoulomb::new(&problem.basis, &atoms, egrid, spec);
                    g.gradient(&problem.basis, &d, &function_owners(&problem.basis, &problem.nuclei), problem.nuclei.len())
                }
            };
            gradient_with_coulomb(problem, solution, &term)
        }
        None => {
            assert!(settings.local_coulomb.is_none(), "the local Coulomb fit has no gradient");
            assert!(problem.auxiliary.is_some(), "the exact four-index Coulomb has no gradient here");
            dense_gradient(problem, solution)
        }
    }
}

/// The atoms with their grid scales, and the matrix grid, as `solve` builds them.
fn coulomb_grids(problem: &Problem, spec: poisson::PoissonSpec) -> (Vec<([f64; 3], f64)>, super::grid::Grid) {
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, p), r)| (*p, *r)).collect();
    let egrid = molecular_pruned(&atoms, spec.matrix_radial, problem.theta, problem.prune);
    (atoms, egrid)
}

/// The gradient in a box (`Settings::periodic`): every term of the box's
/// energy differentiated in the box, the Coulomb by
/// `box_coulomb::BoxCoulomb::gradient` (the exact form; `CoulombGradient` is
/// not read). The one-electron terms with the energy-weighted density's
/// overlap term (`BoxCoulomb::one_electron_gradient`), the grid
/// electrostatics, exchange-correlation (`periodic::xc_gradient`) and the
/// nuclei's Ewald repulsion, each checked against differences of its own
/// energy in `tests/box_coulomb.rs`.
fn box_gradient(problem: &Problem, solution: &Solution, settings: &Settings, p: Periodic, kept: Option<Kept>) -> Vec<[f64; 3]> {
    let spec = settings.coulomb_spec().expect("a box needs the grid Coulomb's settings");
    let basis = &problem.basis;
    let n = basis.size;
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let charges: Vec<f64> = problem.nuclei.iter().map(|(z, _)| *z).collect();
    let owner: Vec<usize> = basis
        .shells
        .iter()
        .map(|sh| problem.nuclei.iter().position(|(_, x)| *x == sh.centre).expect("every shell on a nucleus"))
        .collect();
    let mut d = solution.density_alpha.clone();
    let mut w = solution.weighted_alpha.clone();
    for k in 0..n * n {
        d.a[k] += solution.density_beta.a[k];
        w.a[k] += solution.weighted_beta.a[k];
    }
    let profile = std::env::var_os("PHYS_PROFILE").is_some();
    let mut clock = std::time::Instant::now();
    let mut lap = |name: &str| {
        if profile {
            eprintln!("  forces, {name}: {:.1} s", clock.elapsed().as_secs_f64());
        }
        clock = std::time::Instant::now();
    };
    let Kept { grid, batches, images, coulomb: c } = kept.unwrap_or_else(|| {
        let grid = periodic::grid(&p.cell, &atoms, problem.radial, problem.theta, problem.prune);
        let (lo, hi) = periodic::extent(&grid);
        let images = periodic::box_basis(basis, &p.cell, lo, hi);
        let batches = periodic::box_batches(&images, &grid);
        let egrid = if spec.matrix_radial == problem.radial { grid.clone() } else { periodic::grid(&p.cell, &atoms, spec.matrix_radial, problem.theta, problem.prune) };
        let coulomb = box_coulomb::BoxCoulomb::new(basis, p.cell, &atoms, &charges, egrid, box_coulomb::BoxSpec { poisson: spec, width: p.width, nuclear_width: p.nuclear_width, grid_below: p.grid_below });
        Kept { grid, batches, images: images.basis, coulomb }
    });
    lap("set-up");
    let positions: Vec<[f64; 3]> = problem.nuclei.iter().map(|(_, x)| *x).collect();
    let nonlocal = || problem.nonlocal.map_or_else(|| vec![[0.0; 3]; atoms.len()], |spec| {
        let clock = std::time::Instant::now();
        let nl = box_vdw::BoxNonlocalGrid::new(basis, &p.cell, &atoms, &spec).gradient(basis, &p.cell, &positions, &owner, &spec, &d);
        if profile {
            eprintln!("  forces, non-local correlation: {:.1} s", clock.elapsed().as_secs_f64());
        }
        nl
    });
    let mut of_the_rest = || {
        // The electrostatics' own overlap term goes with the energy-weighted
        // density's.
        let (coulomb, constant) = c.gradient_but_overlap(basis, &d, &owner);
        lap("grid electrostatics");
        for (w, d) in w.a.iter_mut().zip(&d.a) {
            *w -= 0.5 * constant * d;
        }
        let mut g = c.one_electron_gradient(basis, &owner, &d, &w);
        if problem.relativistic {
            let more = super::dressed::Relativity::new(basis, &problem.nuclei, Some(&p.cell)).gradient(&[(Some(p.cell), &d)]);
            g.iter_mut().zip(&more).for_each(|(g, m)| (0..3).for_each(|k| g[k] += m[k]));
        }
        lap("one-electron");
        let xc = periodic::xc_gradient_on_grid(basis, &p.cell, &atoms, &owner, &grid, &images, &batches, problem.functional, &solution.density_alpha, &solution.density_beta, settings.density_cutoff);
        lap("exchange-correlation");
        (g, coulomb, xc)
    };
    // As in the solve: dispersion's double sum waits for its engine, if it has one, and the
    // processor has the electrostatics to do.
    let ((mut g, coulomb, xc), nl) = if problem.nonlocal.is_some() && super::vdw::has_row_engine() {
        std::thread::scope(|s| {
            let beside = s.spawn(nonlocal);
            (of_the_rest(), beside.join().expect("dispersion beside the others"))
        })
    } else {
        (of_the_rest(), nonlocal())
    };
    for part in [coulomb, xc, c.nuclear_repulsion_gradient(), nl] {
        for (a, b) in g.iter_mut().zip(&part) {
            for k in 0..3 {
                a[k] += b[k];
            }
        }
    }
    g
}

/// [`CoulombGradient::Differences`].
fn coulomb_differences(problem: &Problem, d: &Matrix, spec: poisson::PoissonSpec, step: f64) -> Vec<[f64; 3]> {
    let na = problem.nuclei.len();
    let owner: Vec<usize> = problem
        .basis
        .shells
        .iter()
        .map(|s| problem.nuclei.iter().position(|(_, p)| (0..3).all(|k| (p[k] - s.centre[k]).abs() < 1e-10)).expect("every shell sits on a nucleus"))
        .collect();
    let energy = |a: usize, e: usize, by: f64| {
        let mut p = problem.clone();
        p.nuclei[a].1[e] += by;
        for (sh, &o) in p.basis.shells.iter_mut().zip(&owner) {
            if o == a {
                sh.centre[e] += by;
            }
        }
        let (atoms, egrid) = coulomb_grids(&p, spec);
        poisson::GridCoulomb::new(&p.basis, &atoms, egrid, spec).build(&p.basis, d).1
    };
    (0..na).map(|a| {
        let mut g = [0.0; 3];
        for e in 0..3 {
            g[e] = (energy(a, e, step) - energy(a, e, -step)) / (2.0 * step);
        }
        g
    }).collect()
}

/// How far from orthonormal the basis the purification works in may be, and
/// how far from a projector what it finds there.
const ORTHONORMAL: f64 = 1e-6;

/// The inverse factor and `max |Z^T S Z - I|`. Each method's own residual is
/// not comparable with the other's (Newton-Schulz checks `Z Y` with `Y` near
/// `S^(1/2)`, which amplifies round-off once; `Z^T S Z` amplifies it twice, so
/// a nearly dependent basis shows a floor near `eps / mu`), so the gate is on
/// this one measure, at 1e-6: below it the purified density's electron count
/// and energy are unaffected at the solver's tolerance, which
/// `tests/linear.rs` and `examples/linear_compare.rs` check against the dense
/// solver.
///
/// Where redundant directions are left out, `Z^T S Z` is held to the projector
/// onto the rest instead of to the identity.
fn inverse_factor_checked(dense: &Matrix, s: &Sparse, settings: &Settings) -> (Orthonormal, purify::Iterated, f64) {
    let eye = Sparse::identity(&s.layout);
    let (mut spaces, mut left_out) = (None, None);
    let (mut dropped, mut smallest) = (0, 0.0);
    let (z, it) = match settings.inverse {
        Inverse::NewtonSchulz => purify::inverse_sqrt_with(s, settings.product(), settings.max_steps),
        Inverse::Recursive => inverse::factor(s, settings.product(), settings.max_steps),
        Inverse::WithoutRedundant(least) => {
            let (z, kept, out, values) = without_redundant(dense, least);
            dropped = values.iter().filter(|v| **v < least).count();
            smallest = values.first().copied().unwrap_or(0.0);
            if std::env::var_os("PHYS_PROFILE").is_some() {
                let near = |lo: f64, hi: f64| values.iter().filter(|v| **v >= lo && **v < hi).count();
                eprintln!("  overlap: {dropped} of {} directions left out below {least:.0e}; eigenvalues {smallest:.2e} to {:.2e}, {} within a factor of 2 of the threshold", values.len(), values.last().copied().unwrap_or(0.0), near(0.5 * least, 2.0 * least));
            }
            let kept = Sparse::from_dense(&kept, &s.layout, 0.0);
            if dropped > 0 {
                left_out = Some(out);
                let out = eye.combine(1.0, &kept, -1.0, 0.0);
                spaces = Some((kept, out));
            }
            (Sparse::from_dense(&z, &s.layout, 0.0), purify::Iterated { steps: 1, products: 0, residual: 0.0 })
        }
    };
    let zt = z.transpose();
    let target = spaces.as_ref().map_or(&eye, |(kept, _)| kept);
    let whitening = target.combine(1.0, &zt.mul(s, 0.0).mul(&z, 0.0), -1.0, 0.0).largest();
    assert!(whitening < ORTHONORMAL, "the overlap's inverse factor ({:?}) leaves Z^T S Z off the identity by {whitening:.1e}: the basis is too nearly dependent for this solver", settings.inverse);
    (Orthonormal { z, zt, spaces, out: left_out, dropped, smallest }, it, whitening)
}

/// [`inverse_factor_checked`] of an overlap with nothing to skip, by [`Inverse::WithoutRedundant`], holding no
/// more matrices at once than it must: neither the factor's transpose, which is itself, nor the projectors.
fn inverse_factor_held_once(s: &Matrix, layout: &Layout, least: f64) -> (Orthonormal, purify::Iterated, f64) {
    use super::linalg::{product_nt_shared, symmetric_product};
    let n = s.n;
    let (z, out, values) = {
        let (values, vectors) = super::linalg::eigh(s);
        let first = values.iter().take_while(|v| **v < least).count();
        let mut w = vec![0.0; n * (n - first)];
        for (to, from) in w.chunks_exact_mut(n - first).zip(vectors.a.chunks_exact(n)) {
            to.iter_mut().zip(from[first..].iter().zip(&values[first..])).for_each(|(w, (x, v))| *w = x / v.sqrt().sqrt());
        }
        let out: Vec<f64> = vectors.a.chunks_exact(n).flat_map(|row| &row[..first]).copied().collect();
        drop(vectors);
        let mut z = Matrix::zeros(n);
        symmetric_product(&w, &w, n, n - first, &mut z.a);
        (z, out, values)
    };
    let dropped = out.len() / n;
    if std::env::var_os("PHYS_PROFILE").is_some() {
        eprintln!("  overlap: {dropped} of {n} directions left out below {least:.0e}; eigenvalues {:.2e} to {:.2e}", values[0], values[n - 1]);
    }
    // Z^T S Z less the projector onto what is kept.
    let whitening = {
        let (mut half, mut e) = (vec![0.0; n * n], vec![0.0; n * n]);
        product_nt_shared(&z.a, &s.a, n, n, n, &mut half);
        product_nt_shared(&half, &z.a, n, n, n, &mut e);
        drop(half);
        (0..n).for_each(|i| e[i * n + i] -= 1.0);
        if dropped > 0 {
            e.iter_mut().zip(&occupied::between(&out, &out, dropped)).for_each(|(e, o)| *e += o);
        }
        e.iter().fold(0.0f64, |a, x| a.max(x.abs()))
    };
    assert!(whitening < ORTHONORMAL, "the overlap's inverse factor leaves Z^T S Z off the identity by {whitening:.1e}: the basis is too nearly dependent for this solver");
    let z = Sparse::from_dense(&z, layout, 0.0);
    (Orthonormal { z, zt: Sparse::none(layout), spaces: None, out: (dropped > 0).then_some(out), dropped, smallest: values[0] }, purify::Iterated { steps: 1, products: 0, residual: 0.0 }, whitening)
}

/// `V v^(-1/2) V^T` and `V V^T` over the eigenvectors of `s` with eigenvalue at
/// least `least`, the others' vectors, and all the eigenvalues, ascending.
fn without_redundant(s: &Matrix, least: f64) -> (Matrix, Matrix, Vec<f64>, Vec<f64>) {
    use super::linalg::{eigh, symmetric_product};
    let n = s.n;
    let (values, vectors) = eigh(s);
    let first = values.iter().take_while(|v| **v < least).count();
    let m = n - first;
    // The kept vectors as n rows of m, and scaled by v^(-1/4) so that the
    // product with its own transpose is symmetric to the bit.
    let mut v = vec![0.0; n * m];
    let mut w = vec![0.0; n * m];
    for i in 0..n {
        for k in 0..m {
            let x = vectors.a[i * n + first + k];
            v[i * m + k] = x;
            w[i * m + k] = x / values[first + k].sqrt().sqrt();
        }
    }
    let (mut z, mut kept) = (Matrix::zeros(n), Matrix::zeros(n));
    symmetric_product(&w, &w, n, m, &mut z.a);
    symmetric_product(&v, &v, n, m, &mut kept.a);
    let out = vectors.a.chunks_exact(n).flat_map(|row| &row[..first]).copied().collect();
    (z, kept, out, values)
}

/// The grid Coulomb's settings in a checkpoint key, written as they were
/// before `density_cutoff` existed, so that saved checkpoints still match.
/// The solve's cutoff is keyed on its own, and only when it is not the
/// default.
struct PoissonKey(Option<poisson::PoissonSpec>);

impl std::fmt::Debug for PoissonKey {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.0 {
            None => write!(f, "None"),
            Some(s) => write!(f, "Some(PoissonSpec {{ radial: {:?}, theta: {:?}, lmax: {:?}, matrix_radial: {:?}, skip: {:?} }})", s.radial, s.theta, s.lmax, s.matrix_radial, s.skip),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// In a box a coarse level's matrix is that level's throughout, the nuclei's smooth
    /// potential on its own grid with the electrons': the one its own electrostatics
    /// make by themselves. (With the smooth part from a grid of another size, as it was,
    /// the two differ by a thousand times what is allowed here.)
    #[test]
    fn a_coarse_boxs_matrix_has_the_nuclei_on_its_own_grid() {
        use super::super::functional::Functional;
        use super::super::molecule::Molecule;
        let at = vec![[4.0; 3], [5.43, 5.11, 4.0], [2.57, 5.11, 4.0]];
        let mut p = Molecule { z: vec![8, 1, 1], positions: at, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        p.without_primitives_below(0.3);
        let box_ = Periodic::new(periodic::Cell::cubic(9.0), 1.5);
        let settings = Settings { grid_coulomb: Some(poisson::PoissonSpec::default()), periodic: Some(box_), ..Settings::default() };
        let level = |radial, angular| CoarseLevel::new(&p, &settings, CoarseGrid { radial, angular, lmax: 6 }, false);
        let coarse = level(40, 8);
        let of = |l: &CoarseLevel| match &l.eri {
            Coulomb::Box(c) => (c.nuclear_short(&p.basis, 0), c.nuclear_smooth_matrix(p.basis.size, 0)),
            _ => unreachable!("a box"),
        };
        let (s, t) = periodic::overlap_kinetic(&p.basis, &box_.cell);
        let less = |a: &Matrix, b: &Matrix| a.a.iter().zip(&b.a).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        let sum = |of: &[(&Matrix, f64)]| {
            let mut m = Matrix::zeros(s.n);
            of.iter().for_each(|(x, by)| m.a.iter_mut().zip(&x.a).for_each(|(m, x)| *m += by * x));
            m
        };
        let (short, smooth) = of(&coarse);
        let h = sum(&[(&t, 1.0), (&short, 1.0)]);
        // Any density will do: the free atoms'.
        let d = p.guess.clone().expect("the free atoms").0;
        let got = coarse.fock(&h, &p, &d, &d, &settings, &mut [0.0; 5]).0;
        let (j, _) = coarse.eri.build(&sum(&[(&d, 2.0)]));
        let images = coarse.images.as_ref().expect("a box");
        let (_, xc, _) = xc::exchange_correlation_and(images, &coarse.batches, p.functional, &d, &d, settings.density_cutoff, None);
        let off = less(&got, &sum(&[(&h, 1.0), (&smooth, -1.0), (&j, 1.0), (&xc, 1.0)]));
        let grids = less(&smooth, &of(&level(80, 14)).1);
        println!("off its own by {off:.1e}, where a finer grid's smooth part is another by {grids:.1e}");
        assert!(off < 1e-9 && grids > 1e3 * 1e-9, "{off:.1e}, {grids:.1e}");
    }

    /// Halves stand for their wholes: a symmetric matrix comes back as it was, a
    /// combination of halves is the wholes', and the errors' halves choose the
    /// weights the whole errors do.
    #[test]
    fn what_is_remembered_by_halves_is_the_whole() {
        let n = 7;
        let m = |by: f64| Matrix { n, a: (0..n * n).map(|k| ((k / n + k % n) as f64 * by).sin() + ((k / n) * (k % n)) as f64 * by).collect() };
        let e = |by: f64| -> Vec<f64> { (0..n * n).map(|k| ((k / n) as f64 - (k % n) as f64) * (1.0 + by * ((k / n) * (k % n)) as f64).cos()).collect() };
        let ms = [m(0.3), m(0.7), m(1.9)];
        let halves: Vec<Half> = ms.iter().map(Half::of).collect();
        assert!(ms.iter().zip(&halves).all(|(m, h)| h.whole() == *m && h.a.get().len() == n * (n + 1) / 2));
        let es = [e(0.1), e(0.2), e(0.5)];
        let two: Vec<Vec<f64>> = es.iter().map(|e| [&e[..], &e[..]].concat()).collect();
        let whole = super::super::scf::diis_weights(&es.iter().map(|e| &e[..]).collect::<Vec<_>>()).expect("weights");
        for errors in [es.iter().map(|e| below(e, n)).collect::<Vec<_>>(), two.iter().map(|e| below(e, n)).collect()] {
            assert_eq!(errors[0].len() % (n * (n - 1) / 2), 0);
            let c = super::super::scf::diis_weights(&errors.iter().map(|e| &e[..]).collect::<Vec<_>>()).expect("weights");
            assert!(c.iter().zip(&whole).all(|(a, b)| (a - b).abs() < 1e-12), "{c:?} against {whole:?}");
        }
        let mixed = Half::mixed(&whole, &halves.iter().collect::<Vec<_>>());
        let want = super::super::scf::mixed(&whole, &ms.iter().collect::<Vec<_>>());
        assert!(mixed.a.iter().zip(&want.a).all(|(a, b)| (a - b).abs() < 1e-13));
    }

    /// The commutator through the density's factor is the one from the matrices, with
    /// and without directions left out, and stands aside for a density of high rank.
    #[test]
    fn the_commutator_of_orbitals_is_the_commutator() {
        let n = 70;
        let wave = |i: usize, j: usize| ((i.max(j) * 7919 + i.min(j) * 104_729) as f64 * 0.37).sin();
        let s = Matrix { n, a: (0..n * n).map(|k| if k / n == k % n { 1.0 } else { 0.01 * wave(k / n, k % n) }).collect() };
        let f = Matrix { n, a: (0..n * n).map(|k| wave(k / n + 3, k % n + 3)).collect() };
        let few = |r: usize| -> Matrix {
            let l: Vec<f64> = (0..n * r).map(|k| (k / r, k % r)).map(|(i, j)| ((i * i * 37 + i * j * 13 + j * 101) as f64 * 0.11).sin()).collect();
            let mut d = Matrix::zeros(n);
            super::super::linalg::product_nt(&l, &l, n, n, r, &mut d.a);
            d
        };
        let layout = Layout::uniform(n, 10);
        let ss = Sparse::from_dense(&s, &layout, 0.0);
        let levels = super::super::linalg::eigh(&s).0;
        for least in [0.0, 0.5 * (levels[2] + levels[3])] {
            let (z, kept, out, _) = without_redundant(&s, least);
            let dropped = levels.iter().filter(|v| **v < least).count();
            assert_eq!(dropped, if least > 0.0 { 3 } else { 0 });
            let (z, kept) = (Sparse::from_dense(&z, &layout, 0.0), Sparse::from_dense(&kept, &layout, 0.0));
            let mut o = Orthonormal { zt: z.transpose(), z, spaces: (dropped > 0).then(|| (kept.clone(), kept)), out: (dropped > 0).then_some(out), dropped, smallest: levels[0] };
            let d = few(5);
            let quick = commutator_of_orbitals(&f, &d, &s, &o).expect("a density of five");
            assert!(commutator_of_orbitals(&f, &few(40), &s, &o).is_none());
            let (fs, ds) = (Sparse::from_dense(&f, &layout, 0.0), Sparse::from_dense(&d, &layout, 0.0));
            let e = fs.mul(&ds, 0.0).mul(&ss, 0.0).combine(1.0, &ss.mul(&ds, 0.0).mul(&fs, 0.0), -1.0, 0.0);
            let whole = o.spaces.take().map_or(e.clone(), |(kept, _)| kept.mul(&e, 0.0).mul(&kept, 0.0)).to_dense();
            let off = quick.iter().zip(&whole.a).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
            let top = whole.a.iter().fold(0.0f64, |m, x| m.max(x.abs()));
            assert!(top > 1.0 && off < 1e-13 * top, "{off:.1e} of {top:.1e}");
        }
    }
}
