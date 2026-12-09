//! The periodic box: stage 3 of the linear solver (`runs/e8f/hogg/periodic.md`).
//!
//! An orthorhombic cell repeated in every direction, sampled at the Gamma
//! point: each basis function in the cell stands for itself and all its
//! periodic images, so a matrix element is a sum over images,
//! `M_mn = sum_T <m| M |n(T)>`, the matrices stay real and the size of the
//! cell's basis, and the linear solver's algebra is unchanged.
//!
//! Built so far: the cell, the images in reach of a shell pair, and the
//! overlap and kinetic matrices. Exchange-correlation and the electrostatics
//! (whose method is the owner's choice, `periodic.md`) are not yet.

use super::super::basis::Basis;
use super::super::integrals::overlap_kinetic_block;
use super::super::linalg::Matrix;
use super::super::scf::parallel_interleaved;

/// An orthorhombic cell, edges in bohr along x, y and z.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cell {
    pub lengths: [f64; 3],
}

/// Beyond this a primitive pair's overlap `exp(-mu R^2)` is below about
/// 2e-16 even with the angular factors a d and an f bring.
const NEGLIGIBLE_EXPONENT: f64 = 36.0;

impl Cell {
    pub fn cubic(edge: f64) -> Cell {
        Cell { lengths: [edge; 3] }
    }

    /// The lattice vectors `T` with `|d + T| <= reach`, `d` the separation of
    /// two centres in the cell.
    pub fn images_within(&self, d: [f64; 3], reach: f64) -> Vec<[f64; 3]> {
        let n: Vec<i64> = (0..3).map(|k| ((reach + d[k].abs()) / self.lengths[k]).ceil() as i64).collect();
        let mut out = Vec::new();
        for i in -n[0]..=n[0] {
            for j in -n[1]..=n[1] {
                for k in -n[2]..=n[2] {
                    let t = [i as f64 * self.lengths[0], j as f64 * self.lengths[1], k as f64 * self.lengths[2]];
                    let r2: f64 = (0..3).map(|e| (d[e] + t[e]).powi(2)).sum();
                    if r2 <= reach * reach {
                        out.push(t);
                    }
                }
            }
        }
        out
    }
}

/// How far apart two shells' centres can be before every primitive pair's
/// overlap is negligible: `sqrt(36 / mu)` with `mu = a b / (a + b)` for the two
/// most diffuse primitives.
fn reach(a: &super::super::basis::Shell, b: &super::super::basis::Shell) -> f64 {
    let ea = a.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
    let eb = b.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
    (NEGLIGIBLE_EXPONENT * (ea + eb) / (ea * eb)).sqrt()
}

/// The Gamma-point overlap and kinetic matrices of `basis` in `cell`:
/// `S_mn = sum_T <m|n(T)>`, likewise the kinetic energy, over every image `T`
/// within reach of each shell pair. Symmetric, since `<a|b(T)> = <b|a(-T)>`.
/// In a cell so large that no image is in reach this is the cluster's
/// `one_electron` overlap and kinetic, to the last bit (`tests/linear.rs`).
pub fn overlap_kinetic(basis: &Basis, cell: &Cell) -> (Matrix, Matrix) {
    let n = basis.size;
    let shells = &basis.shells;
    let pairs: Vec<(usize, usize)> = (0..shells.len()).flat_map(|a| (0..=a).map(move |b| (a, b))).collect();
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        for (ia, ib) in idx.map(|i| pairs[i]) {
            let (a, b) = (&shells[ia], &shells[ib]);
            let d = [b.centre[0] - a.centre[0], b.centre[1] - a.centre[1], b.centre[2] - a.centre[2]];
            let mut sum: Option<Vec<[f64; 2]>> = None;
            for t in cell.images_within(d, reach(a, b)) {
                let mut moved = b.clone();
                for e in 0..3 {
                    moved.centre[e] += t[e];
                }
                let block = overlap_kinetic_block(a, &moved);
                sum = Some(match sum {
                    None => block,
                    Some(mut s) => {
                        for (x, y) in s.iter_mut().zip(&block) {
                            x[0] += y[0];
                            x[1] += y[1];
                        }
                        s
                    }
                });
            }
            if let Some(block) = sum {
                out.push((ia, ib, block));
            }
        }
        out
    };
    let mut s = Matrix::zeros(n);
    let mut t = Matrix::zeros(n);
    for part in parallel_interleaved(pairs.len(), &job) {
        for (ia, ib, block) in part {
            let nb = shells[ib].size();
            for ka in 0..shells[ia].size() {
                for kb in 0..nb {
                    let (row, col) = (basis.offsets[ia] + ka, basis.offsets[ib] + kb);
                    let [x, y] = block[ka * nb + kb];
                    s.set(row, col, x);
                    s.set(col, row, x);
                    t.set(row, col, y);
                    t.set(col, row, y);
                }
            }
        }
    }
    (s, t)
}
