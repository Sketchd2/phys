//! Every wave's density and matrix made together, from the orbitals and in large pieces of the grid.
//!
//! What a metal's small cell costs is not its arithmetic. Four atoms of tin have 800 functions a wave (cosines and sines) and all of them reach every
//! point, so a piece of the grid of 40 points had an 800 by 800 matrix laid out for it, which took longer than the
//! product; the density went through that matrix because its factor could not be had (a level filled by 1e-12 is no noise);
//! and each wave worked every function's images out for itself, though they differ by a cosine alone. Here
//!
//! - an image's values are worked out once at a piece's points and added into every wave with its own two numbers,
//!   `cos(k.T)` and `sin(k.T)`;
//! - the density is the filled orbitals' own squares, `n = sum |psi|^2`, a third of the functions in number;
//! - of a matrix only what a wave's levels see of it is made ([`super::quarters`]): `CC + SS` and `CS - SC`;
//! - a piece has some hundreds of points ([`PIECE`]).
//!
//! `Settings::together`, off by default: the sums are in another order, so the last digits are others.

use super::super::super::super::basis::Basis;
use super::super::super::super::grid::Grid;
use super::super::super::super::linalg::{product_nt, transpose};
use super::super::super::super::scf::{parallel_in_turn, Batches};
use super::super::super::super::values;
use super::super::super::xc::AtPoints;
use super::*;

/// The most points in a piece of the grid; a halving leaves half as many at the least.
const PIECE: usize = 384;

/// A piece of the grid: its place among the batches, which of the cell's functions reach it, and for each of
/// the cell's shells there its images, which place its first function has among those and how many it has.
struct Piece {
    funcs: Vec<usize>,
    shells: Vec<(Vec<usize>, usize, usize)>,
}

struct On {
    batches: Batches,
    pieces: Vec<Piece>,
    points: usize,
}

pub(super) struct Together {
    images: Basis,
    /// How many cells away each image is.
    away: Vec<[f64; 3]>,
    /// The cell's functions, half of a wave's.
    n: usize,
    on: Vec<On>,
}

/// The functions of a piece in one wave: a row for each, its cosines at every point and then its sines; and their slopes.
struct Here {
    phi: Vec<f64>,
    slopes: [Vec<f64>; 3],
}

impl Together {
    /// Of the cell's own functions `basis`, each once, on `grids`.
    pub fn new(basis: &Basis, cell: &Cell, grids: &[&Grid]) -> Together {
        let still = Cell::of(cell.lengths);
        let extents: Vec<_> = grids.iter().map(|g| periodic::extent(g)).collect();
        let edge = |far: fn(f64, f64) -> f64, of: fn(&([f64; 3], [f64; 3])) -> [f64; 3]| -> [f64; 3] { std::array::from_fn(|k| extents.iter().map(|e| of(e)[k]).reduce(far).expect("a grid")) };
        let images = periodic::box_basis(basis, &still, edge(f64::min, |e| e.0), edge(f64::max, |e| e.1));
        // Which of the cell's shells each is an image of, by its first function.
        let first: std::collections::HashMap<usize, usize> = basis.offsets.iter().take(basis.shells.len()).enumerate().map(|(s, o)| (*o, s)).collect();
        let of: Vec<usize> = (0..images.basis.shells.len()).map(|i| first[&images.cell_function[images.basis.offsets[i]]]).collect();
        let away = images.basis.shells.iter().zip(&of).map(|(s, of)| std::array::from_fn(|k| ((s.centre[k] - basis.shells[*of].centre[k]) / cell.lengths[k]).round())).collect();
        let on = grids.iter().map(|grid| {
            let batches = Batches::of_at_most(PIECE, &images.basis, grid);
            let pieces = batches.batches.iter().map(|b| {
                let mut by: Vec<Vec<usize>> = vec![Vec::new(); basis.shells.len()];
                b.3.all().into_iter().for_each(|i| by[of[i]].push(i));
                let mut funcs = Vec::new();
                let mut shells = Vec::new();
                for (s, images) in by.into_iter().enumerate().filter(|x| !x.1.is_empty()) {
                    let size = basis.shells[s].size();
                    shells.push((images, funcs.len(), size));
                    funcs.extend(basis.offsets[s]..basis.offsets[s] + size);
                }
                Piece { funcs, shells }
            }).collect();
            On { batches, pieces, points: grid.points.len() }
        }).collect();
        Together { images: images.basis, away, n: basis.size, on }
    }

    /// The functions of piece `b` of a grid in each of `waves`.
    fn functions(&self, on: &On, b: usize, waves: &[[f64; 3]], gradient: bool) -> Vec<Here> {
        let (piece, pts) = (&on.pieces[b], &on.batches.batches[b].0);
        let (k, np, w) = (piece.funcs.len(), pts.len(), waves.len());
        let mut out: Vec<Here> = waves.iter().map(|_| Here { phi: vec![0.0; k * 2 * np], slopes: std::array::from_fn(|_| if gradient { vec![0.0; k * 2 * np] } else { Vec::new() }) }).collect();
        let mut v: [Vec<f64>; 4] = Default::default();
        let (mut by_point, mut made) = (Vec::new(), vec![0.0; 2 * w * np]);
        for (images, at, size) in &piece.shells {
            let many = images.len();
            v.iter_mut().take(if gradient { 4 } else { 1 }).for_each(|v| v.resize(many * size * np, 0.0));
            let [value, x, y, z] = &mut v;
            values::over_points(&self.images, images, None, pts, value, gradient.then_some([x, y, z]));
            // Every wave's two numbers for each image: a wave's two parts share its charge.
            let mut turn = vec![0.0; 2 * w * many];
            for (i, image) in images.iter().enumerate() {
                for (q, by) in waves.iter().enumerate() {
                    let (s, c) = (2.0 * std::f64::consts::PI * (0..3).map(|e| by[e] * self.away[*image][e]).sum::<f64>()).sin_cos();
                    (turn[2 * q * many + i], turn[(2 * q + 1) * many + i]) = (2f64.sqrt() * c, 2f64.sqrt() * s);
                }
            }
            by_point.resize(np * many, 0.0);
            for (e, v) in v.iter().enumerate().take(if gradient { 4 } else { 1 }) {
                for c in 0..*size {
                    for i in 0..many {
                        let row = &v[(i * size + c) * np..][..np];
                        row.iter().enumerate().for_each(|(p, x)| by_point[p * many + i] = *x);
                    }
                    product_nt(&turn, &by_point, 2 * w, np, many, &mut made);
                    for (q, here) in out.iter_mut().enumerate() {
                        let to = if e == 0 { &mut here.phi } else { &mut here.slopes[e - 1] };
                        to[(at + c) * 2 * np..][..2 * np].copy_from_slice(&made[2 * q * np..][..2 * np]);
                    }
                }
            }
        }
        out
    }

    /// The density of the waves' orbitals, each a row over cosines and then sines whose square counts in full, and its
    /// slope, at the points of grid `g`; the waves count `share` each.
    pub fn density(&self, g: usize, waves: &[[f64; 3]], orbitals: &[Vec<f64>], share: f64, gradient: bool) -> AtPoints {
        let on = &self.on[g];
        let done = parallel_in_turn(on.pieces.len(), &|it: &mut dyn Iterator<Item = usize>| it.map(|b| {
            let (funcs, np) = (&on.pieces[b].funcs, on.batches.batches[b].0.len());
            let k = funcs.len();
            let mut sum: [Vec<f64>; 4] = std::array::from_fn(|_| vec![0.0; np]);
            let mut turned = vec![0.0; np * 2 * k];
            for (here, all) in self.functions(on, b, waves, gradient).iter().zip(orbitals) {
                let r = all.len() / (2 * self.n);
                // Cosines and sines of a function side by side at each point.
                for (i, row) in here.phi.chunks_exact(2 * np).enumerate() {
                    let (c, s) = row.split_at(np);
                    (0..np).for_each(|p| (turned[p * 2 * k + 2 * i], turned[p * 2 * k + 2 * i + 1]) = (c[p], s[p]));
                }
                let some: Vec<f64> = all.chunks_exact(2 * self.n).flat_map(|o| funcs.iter().flat_map(move |f| [o[*f], o[self.n + *f]])).collect();
                let mut psi = vec![0.0; r * np];
                product_nt(&some, &turned, r, np, 2 * k, &mut psi);
                psi.chunks_exact(np).for_each(|row| sum[0].iter_mut().zip(row).for_each(|(s, x)| *s += x * x));
                if gradient {
                    let (mut back, mut by_point, mut x) = (vec![0.0; 2 * k * r], vec![0.0; np * r], vec![0.0; 2 * k * np]);
                    transpose(&some, r, 2 * k, &mut back);
                    transpose(&psi, r, np, &mut by_point);
                    product_nt(&back, &by_point, 2 * k, np, r, &mut x);
                    for (e, slopes) in here.slopes.iter().enumerate() {
                        for (x, d) in x.chunks_exact(np).zip(slopes.chunks_exact(np)) {
                            sum[e + 1].iter_mut().zip(x.iter().zip(d)).for_each(|(s, (x, d))| *s += 2.0 * x * d);
                        }
                    }
                }
            }
            (b, sum)
        }).collect::<Vec<_>>());
        let mut out: AtPoints = std::array::from_fn(|_| vec![0.0; on.points]);
        for (b, sum) in done.into_iter().flatten() {
            for (out, sum) in out.iter_mut().zip(&sum) {
                on.batches.indices[b].iter().zip(sum).for_each(|(i, s)| out[*i] = share * s);
            }
        }
        out
    }

    /// Each wave's matrix of the potential with these slopes on grid `g` (`xc::matrix_of_slopes`), what its levels see of it.
    pub fn matrices(&self, g: usize, waves: &[[f64; 3]], slopes: &[Vec<f64>; 4]) -> Vec<Matrix> {
        let (on, n) = (&self.on[g], self.n);
        let parts = parallel_in_turn(on.pieces.len(), &|it: &mut dyn Iterator<Item = usize>| {
            let mut all: Vec<[Vec<f64>; 2]> = waves.iter().map(|_| [vec![0.0; n * n], vec![0.0; n * n]]).collect();
            let (mut a, mut other, mut swapped, mut block) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for b in it {
                let (funcs, np) = (&on.pieces[b].funcs, on.batches.batches[b].0.len());
                let k = funcs.len();
                // Twice over, for cosines and sines.
                let s: [Vec<f64>; 4] = std::array::from_fn(|c| on.batches.indices[b].iter().chain(&on.batches.indices[b]).map(|&i| slopes[c][i]).collect());
                for v in [&mut a, &mut other, &mut swapped] {
                    v.resize(k * 2 * np, 0.0);
                }
                block.resize(k * k, 0.0);
                for (here, sums) in self.functions(on, b, waves, true).iter().zip(&mut all) {
                    for i in 0..k {
                        let row = i * 2 * np..(i + 1) * 2 * np;
                        let of = |v: &[f64], s: &[f64], to: &mut [f64], add: bool| to.iter_mut().zip(v.iter().zip(s)).for_each(|(t, (v, s))| *t = if add { *t } else { 0.0 } + v * s);
                        of(&here.phi[row.clone()], &s[0], &mut a[row.clone()], false);
                        (0..3).for_each(|e| of(&here.slopes[e][row.clone()], &s[e + 1], &mut a[row.clone()], true));
                        let ((ac, a_s), (c, s)) = (a[row.clone()].split_at(np), here.phi[row.clone()].split_at(np));
                        let (first, second) = swapped[row.clone()].split_at_mut(np);
                        (first.copy_from_slice(a_s), second.copy_from_slice(ac));
                        let (first, second) = other[row].split_at_mut(np);
                        first.copy_from_slice(c);
                        second.iter_mut().zip(s).for_each(|(t, s)| *t = -s);
                    }
                    for (sum, (left, right)) in sums.iter_mut().zip([(&here.phi, &a), (&other, &swapped)]) {
                        product_nt(left, right, k, k, 2 * np, &mut block);
                        for (row, i) in block.chunks_exact(k).zip(funcs) {
                            row.iter().zip(funcs).for_each(|(x, j)| sum[i * n + j] += x);
                        }
                    }
                }
            }
            all
        });
        let whole = parts.into_iter().reduce(|mut a, b| {
            a.iter_mut().flatten().zip(b.iter().flatten()).for_each(|(a, b)| add(a, b, 1.0));
            a
        }).expect("a thread");
        whole.into_iter().map(|[y, x]| {
            let mut m = Matrix::zeros(2 * n);
            for i in 0..n {
                for j in 0..n {
                    let (r, s) = (0.5 * (y[i * n + j] + y[j * n + i]), 0.5 * (x[i * n + j] - x[j * n + i]));
                    m.a[i * 2 * n + j] = r;
                    m.a[(n + i) * 2 * n + n + j] = r;
                    m.a[i * 2 * n + n + j] = s;
                    m.a[(n + i) * 2 * n + j] = -s;
                }
            }
            m
        }).collect()
    }
}
