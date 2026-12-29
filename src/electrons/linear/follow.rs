//! A potential's matrix kept up to date by its *changes*, which an engine may
//! make in single precision (`docs/PLAY.md` Phase 6, the liquid's solves).
//!
//! Every matrix of a potential on a grid is `V = M + M^T`, `M_ij = sum_p phi_i(p)
//! (s_0(p) phi_j(p) + s(p) . grad phi_j(p))`, linear in the four numbers `s` at
//! each point. Between two iterations of a solve they change by little, so the
//! new matrix is the old one, in double precision, plus the matrix of the change.
//!
//! **Only changes may be in single precision.** The basis is nearly dependent,
//! so an error in the matrix's elements that no potential could make is
//! magnified by up to the inverse of the overlap's smallest eigenvalue kept,
//! 1e8. Rounded to 1e-7 of themselves, the matrices of two waters never settled;
//! with 1e-7, or 1e-6, of their *change* the solve is the double one to 1e-10
//! hartree in as many steps (`runs/e8f/hogg/faster.md`, 6). An error in the
//! functions' own values, being the same wherever they are used, is another
//! potential's matrix and is not magnified.
//!
//! **The density at the points is followed the same way** ([`PointMatrix::density`]).
//! It is quadratic in the density matrix's factor `L`, `n(p) = |phi(p) L|^2`, and a
//! factor is only determined up to a rotation of its columns; with the last one's
//! turned onto the new one's as nearly as they go, `L' Q`, the change is
//! `(phi (L - L' Q)) . (phi (L + L' Q))` exactly, a small number times a large one
//! and not a difference of two large ones. So its rounding is of the change too.
//!
//! The core crate carries no GPU code: `phys-gpu` implements [`MatrixEngine`] and
//! a program that wants it installs it. Without one, everything is in double on
//! the processor as it always was.

use super::super::basis::Basis;
use super::super::gradient::PointForces;
use super::super::linalg::{product_nt, transpose, DensityFactor, Matrix};
use super::super::scf::Batches;
use super::super::values;
use super::aside::Aside;
use super::xc::{self, AtPoints};
use std::sync::{Arc, Mutex};

/// The four numbers at each point of a grid, in the grid's order.
pub type Slopes = [Vec<f64>; 4];

/// Makes matrices of changes on a grid, in single precision.
pub trait MatrixEngine: Send + Sync {
    /// Ready for one grid: its batches, the functions they name (`basis`, a box's
    /// images among them) and the order of the matrix. `None` if it cannot take
    /// them, and the processor then does.
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointMatrix>>;
    fn name(&self) -> &str;

    /// [`MatrixEngine::prepare`] for each of `ways`, which differ in the signs of their
    /// shells' coefficients and nothing else (`linear::sampled`): an engine that keeps
    /// lists of a grid can keep one for them all.
    fn prepare_ways(&self, ways: &[&Basis], batches: &Batches, n: usize) -> Option<Vec<Box<dyn PointMatrix>>> {
        ways.iter().map(|basis| self.prepare(basis, batches, n)).collect()
    }

    /// Whether the densities' changes are worth making here ([`PointMatrix::density`]).
    fn makes_densities(&self) -> bool {
        true
    }
}

/// One grid's matrices, made by an engine.
pub trait PointMatrix: Send {
    /// `V` of the module's comment for the slopes `s`; `gradient` false where
    /// the last three are zero.
    fn matrix(&mut self, s: &Slopes, gradient: bool) -> Matrix;

    /// `sum_e u_e v_e` and its gradient at each of the grid's `points`, in the grid's
    /// order, for `u = phi a` and `v = phi b`, `a` and `b` a row of `r` for each of
    /// the matrix's functions. `None` if the engine does not make densities, and the
    /// processor then does.
    fn density(&mut self, _a: &[f64], _b: &[f64], _r: usize, _points: usize) -> Option<AtPoints> {
        None
    }
}

static ENGINE: Mutex<Option<Arc<dyn MatrixEngine>>> = Mutex::new(None);

/// Install an engine for this process (`None` removes it).
pub fn set_matrix_engine(engine: Option<Arc<dyn MatrixEngine>>) {
    *ENGINE.lock().expect("the matrix engine") = engine;
}

/// The installed engine, if there is one.
pub(super) fn engine() -> Option<Arc<dyn MatrixEngine>> {
    ENGINE.lock().expect("the matrix engine").clone()
}

/// One potential's matrix on one grid, followed from iteration to iteration.
pub(super) struct Followed {
    engine: Box<dyn PointMatrix>,
    last: Option<(Slopes, Last)>,
    density: Option<(Columns, AtPoints)>,
    /// Whether every density is made whole.
    exact: bool,
    /// Whether the first matrix is made in double.
    first_in_double: bool,
    double: Whole,
}

/// What makes a grid's densities and matrices whole, in double: the engine for the forces,
/// if one is installed that takes the grid, and otherwise the processor.
///
/// There is no accuracy to trade in that, so a full grid's densities, which may not be
/// followed ([`Followed::density`]), are asked of it at every visit.
#[derive(Default)]
pub(super) struct Whole {
    on: Option<Box<dyn PointForces>>,
    /// Whether `on` was asked for, and if so with the functions' gradients or without.
    asked: Option<bool>,
}

impl Whole {
    /// Ready for each of `ways` ([`super::super::gradient::ForceEngine::prepare_ways`]).
    pub(super) fn of_ways(ways: &[&Basis], batches: &Batches, n: usize, gradient: bool) -> Vec<Whole> {
        match forces().and_then(|e| e.prepare_ways(ways, batches, n, gradient)) {
            Some(on) => on.into_iter().map(|on| Whole { on: Some(on as Box<dyn PointForces>), asked: Some(gradient) }).collect(),
            None => ways.iter().map(|_| Whole { on: None, asked: Some(gradient) }).collect(),
        }
    }

    fn ready(&mut self, basis: &Basis, batches: &Batches, n: usize, gradient: bool) -> Option<&mut Box<dyn PointForces>> {
        if self.asked != Some(gradient) {
            self.asked = Some(gradient);
            self.on = forces().and_then(|e| if gradient { e.prepare(basis, batches, n) } else { e.prepare_alone(basis, batches, n).map(|on| on as Box<dyn PointForces>) });
        }
        self.on.as_mut()
    }

    /// The density of `factor` and its gradient at each of the grid's `points`, or the
    /// density by itself; `None` where the processor is to make it.
    fn of_factor(&mut self, basis: &Basis, batches: &Batches, points: usize, factor: &Columns, gradient: bool) -> Option<AtPoints> {
        let n = factor.l.len() / factor.r.max(1);
        let on = self.ready(basis, batches, n, gradient)?;
        let made = if gradient {
            on.density(&factor.l, factor.r, points)
        } else {
            on.density_alone(&factor.l, factor.r, points).map(without_gradient)
        };
        on.rest();
        made
    }

    /// The density the matrix `d` gives, as [`Whole::of_factor`].
    pub(super) fn density(&mut self, basis: &Basis, batches: &Batches, points: usize, d: &Matrix, cutoff: f64, gradient: bool) -> Option<AtPoints> {
        self.of_factor(basis, batches, points, &Columns::of(&DensityFactor::of(d, cutoff)?, d.n), gradient)
    }

    /// The matrix of the slopes `s`; `None` where the processor is to make it, which is
    /// also where the engine says that products are not worth its while
    /// ([`super::super::gradient::ForceEngine::serves_solves`]).
    pub(super) fn matrix(&mut self, basis: &Basis, batches: &Batches, n: usize, s: &Slopes, gradient: bool) -> Option<Matrix> {
        forces().filter(|e| e.serves_solves())?;
        self.ready(basis, batches, n, gradient)?.matrix(s, gradient)
    }
}

fn forces() -> Option<Arc<dyn super::super::gradient::ForceEngine>> {
    super::super::gradient::engine()
}

/// A density by itself as [`AtPoints`] has it.
fn without_gradient(n: Vec<f64>) -> AtPoints {
    let none = vec![0.0; n.len()];
    [n, none.clone(), none.clone(), none]
}

/// A density matrix's factor: `r` numbers for each function.
struct Columns {
    r: usize,
    l: Vec<f64>,
}

impl Columns {
    fn of(f: &DensityFactor, n: usize) -> Columns {
        Columns { r: f.r, l: f.rows(&(0..n).collect::<Vec<_>>()) }
    }

    /// With columns of nothing up to `r`.
    fn widened(self, r: usize) -> Columns {
        let l = self.l.chunks_exact(self.r.max(1)).flat_map(|row| row.iter().copied().chain(std::iter::repeat_n(0.0, r - self.r))).collect();
        Columns { r, l }
    }

    /// `self Q`, `Q` the rotation that brings it nearest to `to`, which is as wide.
    fn turned_onto(&self, to: &Columns) -> Vec<f64> {
        let (r, n) = (self.r, self.l.len() / self.r.max(1));
        let by_column = |l: &[f64]| {
            let mut t = vec![0.0; n * r];
            transpose(l, n, r, &mut t);
            t
        };
        let mut m = vec![0.0; r * r];
        product_nt(&by_column(&self.l), &by_column(&to.l), r, r, n, &mut m);
        let q = nearest_rotation(&m, r);
        let (mut qt, mut out) = (vec![0.0; r * r], vec![0.0; n * r]);
        transpose(&q, r, r, &mut qt);
        product_nt(&self.l, &qt, n, r, r, &mut out);
        out
    }
}

/// The orthogonal `Q` with the largest `trace(Q^T M)`, `r` square, by rows: `U V^T`
/// of `M = U s V^T`, by one-sided Jacobi rotations. Where `M` says nothing of a
/// direction (a column of nothing), any that keeps `Q` orthogonal.
fn nearest_rotation(m: &[f64], r: usize) -> Vec<f64> {
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    // Columns of `M V` and of `V`, each a vector of its own.
    let mut a: Vec<Vec<f64>> = (0..r).map(|j| (0..r).map(|i| m[i * r + j]).collect()).collect();
    let mut v: Vec<Vec<f64>> = (0..r).map(|j| (0..r).map(|i| (i == j) as u8 as f64).collect()).collect();
    for _ in 0..60 {
        let mut turned = false;
        for i in 1..r {
            for j in 0..i {
                let (aa, bb, ab) = (dot(&a[i], &a[i]), dot(&a[j], &a[j]), dot(&a[i], &a[j]));
                if ab.abs() <= 1e-15 * (aa * bb).sqrt() {
                    continue;
                }
                turned = true;
                let tau = (bb - aa) / (2.0 * ab);
                let t = tau.signum() / (tau.abs() + (1.0 + tau * tau).sqrt());
                let c = 1.0 / (1.0 + t * t).sqrt();
                for x in [&mut a, &mut v] {
                    let (below, above) = x.split_at_mut(i);
                    for (p, q) in above[0].iter_mut().zip(&mut below[j]) {
                        (*p, *q) = (c * *p - c * t * *q, c * t * *p + c * *q);
                    }
                }
            }
        }
        if !turned {
            break;
        }
    }
    // `U`, the largest first, each made orthogonal to those before it twice.
    let mut order: Vec<usize> = (0..r).collect();
    order.sort_by(|&i, &j| dot(&a[j], &a[j]).total_cmp(&dot(&a[i], &a[i])));
    let least = 1e-13 * order.first().map_or(0.0, |&i| dot(&a[i], &a[i]).sqrt());
    let mut u: Vec<Vec<f64>> = Vec::new();
    for &i in &order {
        let mut x = a[i].clone();
        let mut axis = 0;
        loop {
            let size = dot(&x, &x).sqrt();
            if size > least {
                x.iter_mut().for_each(|x| *x /= size);
                for _ in 0..2 {
                    for w in &u {
                        let along = dot(&x, w);
                        x.iter_mut().zip(w).for_each(|(x, w)| *x -= along * w);
                    }
                }
                let left = dot(&x, &x).sqrt();
                if left > 0.5 / (r as f64).sqrt() {
                    x.iter_mut().for_each(|x| *x /= left);
                    break;
                }
            }
            // Nothing of its own: the next axis with something outside the others.
            x = (0..r).map(|k| (k == axis) as u8 as f64).collect();
            axis += 1;
        }
        u.push(x);
    }
    let mut q = vec![0.0; r * r];
    for (u, &i) in u.iter().zip(&order) {
        for (row, u) in q.chunks_exact_mut(r).zip(u) {
            row.iter_mut().zip(&v[i]).for_each(|(q, v)| *q += u * v);
        }
    }
    q
}

/// The last matrix: put aside, with its order, where another is long in coming, which is on a full grid.
enum Last {
    Here(Matrix),
    Aside(usize, Aside),
}

impl Followed {
    /// `exact` where an energy is taken of the densities: see [`Followed::density`]. The
    /// first matrix is then in double too, and otherwise the engine's own: it is the
    /// coarse grids', and what it is out by is in every one after and in what the next
    /// visit to the full grids takes off. In double it was 38 s of the owner's RTX 2060
    /// for 27 waters, where the engine's own is 7.
    pub(super) fn new(basis: &Basis, batches: &Batches, n: usize, exact: bool) -> Option<Followed> {
        Followed::by(&*engine()?, basis, batches, n, exact)
    }

    /// [`Followed::new`] by the engine given.
    pub(super) fn by(engine: &dyn MatrixEngine, basis: &Basis, batches: &Batches, n: usize, exact: bool) -> Option<Followed> {
        Some(Followed::with(engine.prepare(basis, batches, n)?, exact || !engine.makes_densities(), Whole::default()))
    }

    /// Followed by nobody, a density is made whole every time: `exact`.
    fn with(engine: Box<dyn PointMatrix>, exact: bool, double: Whole) -> Followed {
        Followed { engine, last: None, density: None, exact, first_in_double: exact, double }
    }

    /// [`Followed::new`] for each of `ways` ([`MatrixEngine::prepare_ways`]), the densities
    /// asked with their gradient or without: none where no engine is installed that can.
    ///
    /// The first matrix is the engine's own even on a full grid (`super::sampled` takes no
    /// energy of a matrix, so what it is out by moves the density a solve ends at, and the
    /// energy by the square of that): on eight waters in a small basis it moved the energy
    /// by 2e-10 hartree and the forces by 7e-8, and a visit's four in double were 20 s.
    pub(super) fn of_ways(ways: &[&Basis], batches: &Batches, n: usize, exact: bool, gradient: bool) -> Vec<Option<Followed>> {
        let made = engine().and_then(|e| Some((e.prepare_ways(ways, batches, n)?, exact || !e.makes_densities())));
        match made {
            Some((on, exact)) => on.into_iter().zip(Whole::of_ways(ways, batches, n, gradient)).map(|(on, double)| Some(Followed { first_in_double: false, ..Followed::with(on, exact, double) })).collect(),
            None => ways.iter().map(|_| None).collect(),
        }
    }

    /// With the first matrix in double all the same: a full grid's, whose densities are
    /// not asked of this.
    pub(super) fn whole_first(self) -> Followed {
        Followed { first_in_double: true, ..self }
    }

    /// The density `d` gives and its gradient at each of the grid's `points`: made
    /// whole, in double, the first time, and from the last one after. Without a
    /// `gradient` its three are zero.
    ///
    /// Whole every time for `exact`. A matrix's rounding moves the density a solve
    /// ends at, and the energy by the square of that; a density's rounding is in the
    /// energy itself. Followed on the full grid it put two waters 9.0e-9 hartree out,
    /// all of it in one change, and with the Poisson grid's followed too 4.1e-8; on a coarse grid, whose energy is never reported and
    /// whose error the next full visit takes off, it costs nothing.
    pub(super) fn density(&mut self, basis: &Basis, batches: &Batches, points: usize, d: &Matrix, cutoff: f64, gradient: bool) -> AtPoints {
        let factor = DensityFactor::of(d, cutoff);
        // A change can only be told from a factor to a factor.
        let columns = factor.as_ref().map(|f| Columns::of(f, d.n));
        let made = match (self.density.take(), columns) {
            (Some((last, mut at)), Some(now)) => {
                let r = last.r.max(now.r);
                let (last, now) = (last.widened(r), now.widened(r));
                let was = last.turned_onto(&now);
                let by = |f: fn(f64, f64) -> f64| now.l.iter().zip(&was).map(|(x, y)| f(*x, *y)).collect::<Vec<f64>>();
                match self.engine.density(&by(|x, y| x - y), &by(|x, y| x + y), r, points) {
                    Some(change) => {
                        for (at, by) in at.iter_mut().zip(&change).take(if gradient { 4 } else { 1 }) {
                            at.iter_mut().zip(by).for_each(|(x, d)| *x += d);
                        }
                        Some((now, at))
                    }
                    None => Some((now, xc::density_at(basis, batches, d, factor, points, gradient))),
                }
            }
            (None, Some(now)) => {
                let at = self.double.of_factor(basis, batches, points, &now, gradient);
                if !self.exact && (self.last.is_some() || !gradient) {
                    // No first matrix is to come (the Coulomb's is another grid's): the engine
                    // has its room back.
                    self.double = Whole::default();
                }
                let at = at.unwrap_or_else(|| xc::density_at(basis, batches, d, factor, points, gradient));
                Some((now, at))
            }
            (_, None) => None,
        };
        match made {
            Some((l, at)) => {
                if !self.exact {
                    self.density = Some((l, at.clone()));
                }
                at
            }
            None => xc::density_at(basis, batches, d, None, points, gradient),
        }
    }

    /// The matrix of the slopes `s`: made whole, in double, the first time, and
    /// from the last one after.
    pub(super) fn matrix(&mut self, basis: &Basis, batches: &Batches, n: usize, s: Slopes, gradient: bool) -> Matrix {
        let m = match self.last.take() {
            None if !self.first_in_double => self.engine.matrix(&s, gradient),
            None => {
                let made = self.double.matrix(basis, batches, n, &s, gradient);
                if !self.exact {
                    self.double = Whole::default();
                }
                made.unwrap_or_else(|| xc::matrix_of_slopes(basis, batches, &s, n, gradient))
            }
            Some((before, last)) => {
                let mut m = match last {
                    Last::Here(m) => m,
                    Last::Aside(n, a) => Matrix { n, a: a.take() },
                };
                let change: Slopes = std::array::from_fn(|k| s[k].iter().zip(&before[k]).map(|(a, b)| a - b).collect());
                for (x, d) in m.a.iter_mut().zip(&self.engine.matrix(&change, gradient).a) {
                    *x += d;
                }
                m
            }
        };
        self.last = Some((s, if self.exact { Last::Aside(m.n, Aside::of(m.a.clone())) } else { Last::Here(m.clone()) }));
        m
    }
}

/// The engine's arithmetic on the processor: every number single, the batches'
/// blocks added up in double. No faster than double there; it is what the
/// precision is measured with, and what a card's results are held to.
pub struct SinglePrecision;

struct SingleOnGrid {
    basis: Basis,
    batches: Batches,
    n: usize,
}

impl MatrixEngine for SinglePrecision {
    fn prepare(&self, basis: &Basis, batches: &Batches, n: usize) -> Option<Box<dyn PointMatrix>> {
        Some(Box::new(SingleOnGrid { basis: basis.clone(), batches: batches.clone(), n }))
    }

    fn name(&self) -> &str {
        "single precision on the processor"
    }
}

impl PointMatrix for SingleOnGrid {
    fn matrix(&mut self, s: &Slopes, gradient: bool) -> Matrix {
        let single = |v: &[f64]| v.iter().map(|x| *x as f32).collect::<Vec<f32>>();
        xc::summed_over_batches(self.n, self.batches.batches.len(), &|it, m| {
            for bi in it {
                let (pts, _, funcs, shells) = &self.batches.batches[bi];
                let shells = &shells.all();
                let (k, np) = (funcs.len(), pts.len());
                if k == 0 {
                    continue;
                }
                let mut phi = vec![0.0; k * np];
                let mut gr = [vec![0.0; k * np], vec![0.0; k * np], vec![0.0; k * np]];
                let [gx, gy, gz] = &mut gr;
                values::over_points(&self.basis, shells, self.batches.folds.as_ref().map(|f| &f[bi][..]), pts, &mut phi, gradient.then_some([gx, gy, gz]));
                let (phi, gr) = (single(&phi), gr.map(|g| single(&g)));
                let s: [Vec<f32>; 4] = std::array::from_fn(|c| if c == 0 || gradient { self.batches.indices[bi].iter().map(|&i| s[c][i] as f32).collect() } else { Vec::new() });
                // By point: a[p][j] = s_0 phi_j + s . grad phi_j.
                let mut a = vec![0.0f32; k * np];
                for j in 0..k {
                    for p in 0..np {
                        let q = j * np + p;
                        let mut x = s[0][p] * phi[q];
                        if gradient {
                            x += s[1][p] * gr[0][q] + s[2][p] * gr[1][q] + s[3][p] * gr[2][q];
                        }
                        a[p * k + j] = x;
                    }
                }
                let mut block = vec![0.0f32; k * k];
                for i in 0..k {
                    let row = &mut block[i * k..(i + 1) * k];
                    for p in 0..np {
                        let f = phi[i * np + p];
                        for (x, a) in row.iter_mut().zip(&a[p * k..(p + 1) * k]) {
                            *x += f * a;
                        }
                    }
                }
                let block: Vec<f64> = block.iter().map(|x| *x as f64).collect();
                xc::add_block(m, funcs, &block, false);
            }
        }).0
    }

    fn density(&mut self, a: &[f64], b: &[f64], r: usize, points: usize) -> Option<AtPoints> {
        let done = super::super::scf::parallel_interleaved(self.batches.batches.len(), &|it: &mut dyn Iterator<Item = usize>| {
            it.map(|bi| {
                let (pts, _, funcs, shells) = &self.batches.batches[bi];
                let shells = &shells.all();
                let (k, np) = (funcs.len(), pts.len());
                let mut f: [Vec<f64>; 4] = std::array::from_fn(|_| vec![0.0; k * np]);
                let [phi, gx, gy, gz] = &mut f;
                values::over_points(&self.basis, shells, self.batches.slots_of(bi), pts, phi, Some([gx, gy, gz]));
                let mut out = vec![[0.0f32; 4]; np];
                for (p, out) in out.iter_mut().enumerate() {
                    for e in 0..r {
                        let (mut u, mut v) = ([0.0f32; 4], [0.0f32; 4]);
                        for (i, &fi) in funcs.iter().enumerate() {
                            for c in 0..4 {
                                let x = f[c][i * np + p] as f32;
                                u[c] += x * a[fi * r + e] as f32;
                                v[c] += x * b[fi * r + e] as f32;
                            }
                        }
                        out[0] += u[0] * v[0];
                        for c in 1..4 {
                            out[c] += u[c] * v[0] + u[0] * v[c];
                        }
                    }
                }
                (bi, out)
            }).collect::<Vec<_>>()
        });
        let mut all: AtPoints = std::array::from_fn(|_| vec![0.0; points]);
        for (bi, of) in done.into_iter().flatten() {
            for (&i, x) in self.batches.points_of(bi).iter().zip(&of) {
                (0..4).for_each(|c| all[c][i] = x[c] as f64);
            }
        }
        Some(all)
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::functional::Functional;
    use super::super::super::molecule::Molecule;
    use super::super::super::grid::molecular;
    use super::*;

    /// Three potentials in turn: each followed matrix is the one made whole, to
    /// single precision of the *change* and not of the matrix.
    #[test]
    fn a_followed_matrix_is_the_whole_one_to_the_precision_of_its_change() {
        let mut p = Molecule { z: vec![8, 1, 1], positions: vec![[0.0; 3], [1.43, 1.11, 0.0], [-1.43, 1.11, 0.0]], charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        p.without_primitives_below(0.1);
        let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
        let g = molecular(&atoms, 24, 8);
        let batches = Batches::new(&p.basis, &g);
        let n = p.basis.size;
        let slopes = |by: f64| -> Slopes {
            let at = |f: &dyn Fn([f64; 3]) -> f64| g.points.iter().zip(&g.weights).map(|(x, w)| w * f(*x)).collect::<Vec<f64>>();
            [
                at(&|x: [f64; 3]| -1.0 / (1.0 + x[0] * x[0]) + by * (0.7 * x[1]).sin()),
                at(&|x: [f64; 3]| 0.3 * (0.5 * x[2]).cos() + by * x[0].sin()),
                at(&|x: [f64; 3]| 0.2 * x[0].sin() + by * 0.5),
                at(&|x: [f64; 3]| 0.1 * x[1].cos() - by * x[2].cos()),
            ]
        };
        let mut f = Followed { engine: SinglePrecision.prepare(&p.basis, &batches, n).expect("an engine"), last: None, density: None, first_in_double: true, exact: false, double: Whole::default() };
        let largest = |m: &Matrix| m.a.iter().fold(0.0f64, |a, x| a.max(x.abs()));
        let whole = xc::matrix_of_slopes(&p.basis, &batches, &slopes(0.0), n, true);
        for (step, by) in [0.0, 1e-3, 3e-3, 2e-3].into_iter().enumerate() {
            let got = f.matrix(&p.basis, &batches, n, slopes(by), true);
            let want = xc::matrix_of_slopes(&p.basis, &batches, &slopes(by), n, true);
            let off = got.a.iter().zip(&want.a).fold(0.0f64, |a, (x, y)| a.max((x - y).abs()));
            println!("  step {step}: off by {off:.1e} where the matrix is {:.1e}", largest(&whole));
            // 2e-3 is the largest change here.
            assert!(off < 1e-6 * 2e-3 * largest(&whole).max(1.0) + 1e-13, "step {step}: {off:.1e}");
        }
    }

    /// The rotation nearest to a matrix: one made from a rotation and a stretch comes
    /// back, and where the matrix has nothing to say of some directions what comes
    /// back is still a rotation.
    #[test]
    fn the_nearest_rotation_is_found() {
        let r = 9;
        let dot = |a: &[f64], b: &[f64]| (0..r * r).map(|k| {
            let (i, j) = (k / r, k % r);
            (0..r).map(|e| a[i * r + e] * b[j * r + e]).sum::<f64>()
        }).collect::<Vec<f64>>();
        let made: Vec<f64> = (0..r * r).map(|k| ((k * k + 3 * k) as f64 * 0.71).sin()).collect();
        let q = nearest_rotation(&made, r);
        let eye: Vec<f64> = (0..r * r).map(|k| (k / r == k % r) as u8 as f64).collect();
        let off = |a: &[f64], b: &[f64]| a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        assert!(off(&dot(&q, &q), &eye) < 1e-14);
        // `S Q` with `S = B B^T + 1`: its nearest rotation is `Q`.
        let b: Vec<f64> = (0..r * r).map(|k| (k as f64 * 1.3).cos()).collect();
        let s: Vec<f64> = dot(&b, &b).iter().zip(&eye).map(|(x, e)| x + e).collect();
        let qt: Vec<f64> = (0..r * r).map(|k| q[(k % r) * r + k / r]).collect();
        assert!(off(&nearest_rotation(&dot(&s, &qt), r), &q) < 1e-13);
        // Three columns of nothing, and nothing at all.
        let thin: Vec<f64> = made.iter().enumerate().map(|(k, x)| if k % r < 6 { *x } else { 0.0 }).collect();
        for m in [thin, vec![0.0; r * r]] {
            let q = nearest_rotation(&m, r);
            assert!(off(&dot(&q, &q), &eye) < 1e-13);
        }
    }

    /// Four densities in turn, of different ranks and their factors' columns turned
    /// about: each followed density is the one made whole, to single precision of
    /// the *change*.
    #[test]
    fn a_followed_density_is_the_whole_one_to_the_precision_of_its_change() {
        let mut p = Molecule { z: vec![8, 1, 1], positions: vec![[0.0; 3], [1.43, 1.11, 0.0], [-1.43, 1.11, 0.0]], charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        p.without_primitives_below(0.1);
        let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
        let g = molecular(&atoms, 24, 8);
        let batches = Batches::new(&p.basis, &g);
        let (n, points) = (p.basis.size, g.points.len());
        // `|phi C|^2` for `r` columns that move by `by`, each step's in another order. The
        // two largest of its diagonal are `by` apart, the one or the other the larger by
        // `by`'s sign: the factor starts from the largest, so that a step that changes
        // which it is has another factor altogether for nearly the same density.
        let density = |r: usize, by: f64, step: usize| -> Matrix {
            let c = |i: usize, e: usize| {
                let e = (e + step) % r;
                0.3 * (((i + 1) * (e + 2)) as f64 * 0.37).sin() + by * (((i + 3) * (e + 1)) as f64 * 0.53).cos()
            };
            let mut d = Matrix { n, a: (0..n * n).map(|k| (0..r).map(|e| c(k / n, e) * c(k % n, e)).sum()).collect() };
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|i, j| d.a[j * n + j].total_cmp(&d.a[i * n + i]));
            let (first, second) = (order[0], order[1]);
            let scale = (d.a[first * n + first] * (1.0 + by) / d.a[second * n + second]).sqrt();
            for k in 0..n {
                d.a[second * n + k] *= scale;
                d.a[k * n + second] *= scale;
            }
            d
        };
        let mut f = Followed { engine: SinglePrecision.prepare(&p.basis, &batches, n).expect("an engine"), last: None, density: None, first_in_double: true, exact: false, double: Whole::default() };
        for (step, (r, by)) in [(7, -1e-5), (5, -1e-5), (5, 1e-5), (5, -1e-5)].into_iter().enumerate() {
            let d = density(r, by, step);
            let got = f.density(&p.basis, &batches, points, &d, 1e-10, true);
            let want = xc::density_and_gradient(&p.basis, &batches, &d, points);
            // Weighted, as everything made of them is.
            let (mut off, mut largest) = (0.0f64, 0.0f64);
            for (i, (n, g3)) in want.iter().enumerate() {
                for (c, x) in [*n, g3[0], g3[1], g3[2]].into_iter().enumerate() {
                    off = off.max((got[c][i] - x).abs() * g.weights[i].abs());
                    largest = largest.max(x.abs() * g.weights[i].abs());
                }
            }
            println!("  step {step}, rank {r}: off by {off:.1e} where the density is {largest:.1e}");
            // The second is a change of the whole size; the last two of 1e-4 of it, each
            // with its factor's columns another set.
            // What the second left stays.
            assert!(off < if step == 0 { 1e-14 } else { 1e-6 } * largest, "step {step}: {off:.1e} of {largest:.1e}");
            if step == 1 {
                // From here on, from a density made whole.
                f.density = None;
                f.density(&p.basis, &batches, points, &d, 1e-10, true);
            } else if step > 1 {
                assert!(off < 1e-10 * largest, "step {step}: {off:.1e} of {largest:.1e}");
            }
        }
        // Where an energy is taken of them nothing single comes in, whatever went before.
        f.exact = true;
        f.density = None;
        for (step, r) in [7, 5].into_iter().enumerate() {
            let d = density(r, 1e-5, step);
            let got = f.density(&p.basis, &batches, points, &d, 1e-10, true);
            let want = xc::density_and_gradient(&p.basis, &batches, &d, points);
            assert!(want.iter().enumerate().all(|(i, (n, g))| [*n, g[0], g[1], g[2]] == std::array::from_fn(|c| got[c][i])), "step {step}");
        }
    }

    /// A box's Coulomb potential and dispersion's matrix through their own grids' densities
    /// and matrices followed: what they are without, to single precision of the change.
    #[test]
    fn a_boxs_potential_and_dispersion_are_followed() {
        use super::super::box_coulomb::{BoxCoulomb, BoxSpec};
        use super::super::box_vdw::BoxNonlocalGrid;
        use super::super::periodic::{grid, Cell};
        use super::super::poisson::PoissonSpec;
        use super::super::super::vdw::NonlocalSpec;
        let mut p = Molecule { z: vec![8, 1, 1], positions: vec![[4.0; 3], [5.43, 5.11, 4.0], [2.57, 5.11, 4.0]], charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        p.without_primitives_below(0.3);
        let cell = Cell::cubic(9.0);
        let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
        let charges: Vec<f64> = p.nuclei.iter().map(|x| x.0).collect();
        let spec = PoissonSpec { radial: 20, theta: 6, lmax: 6, matrix_radial: 16, ..PoissonSpec::default() };
        let coulomb = BoxCoulomb::new(&p.basis, cell, &atoms, &charges, grid(&cell, &atoms, 16, 6, true), BoxSpec::new(spec, 1.5));
        let n = p.basis.size;
        // Four orbitals, and what each step moves them by.
        let density = |by: f64| -> Matrix {
            let l: Vec<f64> = (0..4 * n).map(|k| 0.1 * (k as f64 * 1.7).sin() + by * (k as f64 * 0.9).cos()).collect();
            Matrix { n, a: (0..n * n).map(|k| (0..4).map(|e| l[k / n * 4 + e] * l[k % n * 4 + e]).sum()).collect() }
        };
        let steps = [0.0, 1e-3, 1.5e-3];
        let apart = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt();
        // How far off, of how much it has changed since the first.
        let judge = |what: &str, got: &[f64], want: &[f64], first: &[f64]| {
            let (off, moved) = (apart(got, want), apart(want, first));
            println!("  {what}: off by {off:.1e}, moved by {moved:.1e}, size {:.1e}", apart(want, &vec![0.0; want.len()]));
            assert!(moved > 0.0 && off < 2e-6 * moved, "{what}: {off:.1e} of {moved:.1e}");
        };
        let mut f = coulomb.followed_density_by(&SinglePrecision).expect("an engine");
        let first = coulomb.potential_of(&density(0.0)).0;
        // The first is made whole too, by another road.
        let made = coulomb.potential_followed(&density(0.0), Some(&mut f)).0;
        println!("  the first potential: off by {:.1e}", apart(&made, &first));
        assert!(apart(&made, &first) < 1e-12 * apart(&first, &vec![0.0; first.len()]));
        for by in &steps[1..] {
            let d = density(*by);
            judge("potential", &coulomb.potential_followed(&d, Some(&mut f)).0, &coulomb.potential_of(&d).0, &first);
        }
        let spec = NonlocalSpec { radial: 12, theta: 4, ..NonlocalSpec::smooth(-0.8491) };
        let g = BoxNonlocalGrid::new(&p.basis, &cell, &atoms, &spec);
        let mut f = Followed::by(&SinglePrecision, &g.images.basis, &g.batches, n, true).expect("an engine");
        let first = g.energy_and_matrix(&cell, &spec, &density(0.0)).1;
        for by in steps {
            let d = density(by);
            let ((e, v), (e0, v0)) = (g.energy_and_matrix_followed(&cell, &spec, &d, Some(&mut f)), g.energy_and_matrix(&cell, &spec, &d));
            assert!((e - e0).abs() < 1e-13 * e0.abs(), "{e} for {e0}");
            if by > 0.0 {
                judge("dispersion", &v.a, &v0.a, &first.a);
            }
        }
    }
}
