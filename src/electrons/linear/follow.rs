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
//! The core crate carries no GPU code: `phys-gpu` implements [`MatrixEngine`] and
//! a program that wants it installs it. Without one, everything is in double on
//! the processor as it always was.

use super::super::basis::Basis;
use super::super::linalg::Matrix;
use super::super::scf::Batches;
use super::super::values;
use super::xc;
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
}

/// One grid's matrices, made by an engine.
pub trait PointMatrix {
    /// `V` of the module's comment for the slopes `s`; `gradient` false where
    /// the last three are zero.
    fn matrix(&mut self, s: &Slopes, gradient: bool) -> Matrix;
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
    last: Option<(Slopes, Matrix)>,
}

impl Followed {
    pub(super) fn new(basis: &Basis, batches: &Batches, n: usize) -> Option<Followed> {
        Some(Followed { engine: engine()?.prepare(basis, batches, n)?, last: None })
    }

    /// The matrix of the slopes `s`: made whole, in double, the first time, and
    /// from the last one after.
    pub(super) fn matrix(&mut self, basis: &Basis, batches: &Batches, n: usize, s: Slopes, gradient: bool) -> Matrix {
        let m = match self.last.take() {
            None => xc::matrix_of_slopes(basis, batches, &s, n, gradient),
            Some((before, mut m)) => {
                let change: Slopes = std::array::from_fn(|k| s[k].iter().zip(&before[k]).map(|(a, b)| a - b).collect());
                for (x, d) in m.a.iter_mut().zip(&self.engine.matrix(&change, gradient).a) {
                    *x += d;
                }
                m
            }
        };
        self.last = Some((s, m.clone()));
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
}
