//! The periodic box: stage 3 of the linear solver (`runs/e8f/hogg/periodic.md`).
//!
//! A cell repeated in every direction, sampled at the Gamma
//! point: each basis function in the cell stands for itself and all its
//! periodic images, so a matrix element is a sum over images,
//! `M_mn = sum_T <m| M |n(T)>`, the matrices stay real and the size of the
//! cell's basis, and the linear solver's algebra is unchanged.
//!
//! **Turned cells.** Functions that repeat from cell to cell are not all a crystal
//! of such cells has: there are those that change sign from one to the next along one
//! side, or two, or three ([`Cell::turned`]). They are as real, and each of the eight
//! ways has the same matrices with a sign on every image. The density, a product of
//! two functions, repeats whichever it is made of. What leaving them out costs, and how
//! few make it good: `runs/e8f/hogg/cheaper.md`, the evening of 2026-12-27, and [`super::sampled`].
//!
//! **Leaning cells.** A crystal's own cell has square corners only sometimes ([`Cell::leaning`]): copper's holds one
//! atom where its cube holds four. What differs there: the nearest image is looked for and not rounded to
//! ([`Cell::shortest`]), a wave's length is not its turns' along each side added up ([`Cell::wave_of`]), and what is made of
//! products along three axes, the one-electron sum over waves, is summed nucleus by nucleus instead, which is right and
//! slower. The engines for a graphics card take square corners only. One crystal in two cells is the same to 1e-9 hartree
//! (`tests/leaning_box.rs`), if both lie the same way about the axes: turned, copper's atom differs by 3e-5 with 50 radial points
//! and 14 angles and by 3e-6 with 100 and 28, for the grid about an atom does not turn with it. So energies to be set against each other to better than
//! that want cells that lie alike, or a finer grid.
//!
//! Built so far: the cell, the images in reach of a shell pair, the overlap
//! and kinetic matrices, and the box's integration grid (Stratmann's
//! partition over atoms and their images). Exchange-correlation and the
//! electrostatics (option 1 of `periodic.md`, the owner's choice) are not yet.

use super::shares::{Partition, Working};
use super::super::basis::Basis;
use super::super::grid::{pruned_theta, radial, sphere, Grid, STRATMANN_A, STRATMANN_RATIO};
use super::super::linalg::Matrix;
use super::super::scf::{parallel_interleaved, shell_bound, Batches, NEGLIGIBLE};

/// A cell, bohr: its first side along x, its second in the plane of x and y. How far it goes along y and z with the second
/// and the third is all that `lengths` says of them; where they go besides is `lean`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cell {
    /// The sides of a cell with square corners. Of any, what it holds is their product.
    pub lengths: [f64; 3],
    /// How far the second side goes along x, and the third along x and along y.
    pub lean: [f64; 3],
    /// Along which sides the functions change sign from a cell to the next. It is
    /// theirs alone: atoms, potentials and densities repeat.
    pub turned: [bool; 3],
    /// The functions as waves over the crystal ([`super::sampled::smeared::waves`]): how much of a turn
    /// they are further on a cell away along each side, and which part of the wave.
    pub(in crate::electrons) wave: Option<([f64; 3], Part)>,
}

/// The real parts a function that turns by any angle from cell to cell has, `cos(k.T)` and `sin(k.T)`
/// of its image at `T`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(in crate::electrons) enum Part {
    /// The cosines in the first half of a basis's shells and the sines in the second, which are the same shells.
    Both,
    Cosine,
    Sine,
}

/// Beyond this a primitive pair's overlap `exp(-mu R^2)` is below about
/// 2e-16 even with the angular factors a d and an f bring.
const NEGLIGIBLE_EXPONENT: f64 = 36.0;

/// The lean of a cell whose corners are square.
const SQUARE: [f64; 3] = [0.0; 3];

impl Cell {
    pub fn cubic(edge: f64) -> Cell {
        Cell::of([edge; 3])
    }

    /// The cell of these edges, its functions repeating.
    pub fn of(lengths: [f64; 3]) -> Cell {
        Cell::leaning(lengths, SQUARE)
    }

    /// The cell whose sides are `(a, 0, 0)`, `(xy, b, 0)` and `(xz, yz, c)`.
    pub fn leaning(lengths: [f64; 3], lean: [f64; 3]) -> Cell {
        Cell { lengths, lean, turned: [false; 3], wave: None }
    }

    /// This cell with its functions repeating.
    pub fn still(&self) -> Cell {
        Cell::leaning(self.lengths, self.lean)
    }

    pub fn is_square(&self) -> bool {
        self.lean == SQUARE
    }

    pub fn volume(&self) -> f64 {
        self.lengths.iter().product()
    }

    /// How long each side is.
    pub fn sides(&self) -> [f64; 3] {
        let ([a, b, c], [xy, xz, yz]) = (self.lengths, self.lean);
        if self.is_square() { self.lengths } else { [a, (b * b + xy * xy).sqrt(), (c * c + xz * xz + yz * yz).sqrt()] }
    }

    /// How far apart the planes are that each side goes between: those the other two lie in.
    pub fn apart(&self) -> [f64; 3] {
        if self.is_square() {
            return self.lengths;
        }
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map(|n| 2.0 * std::f64::consts::PI / self.wave_of(n).iter().map(|g| g * g).sum::<f64>().sqrt())
    }

    /// The lattice vector of so many of each side.
    pub fn vector(&self, n: [i64; 3]) -> [f64; 3] {
        let [i, j, k] = n.map(|n| n as f64);
        let straight = [i * self.lengths[0], j * self.lengths[1], k * self.lengths[2]];
        if self.is_square() {
            return straight;
        }
        [straight[0] + j * self.lean[0] + k * self.lean[1], straight[1] + k * self.lean[2], straight[2]]
    }

    /// The wave that turns so many times along each side.
    pub fn wave_of(&self, n: [i64; 3]) -> [f64; 3] {
        let two_pi = 2.0 * std::f64::consts::PI;
        let straight = [two_pi * n[0] as f64 / self.lengths[0], two_pi * n[1] as f64 / self.lengths[1], two_pi * n[2] as f64 / self.lengths[2]];
        if self.is_square() {
            return straight;
        }
        let x = straight[0];
        let y = straight[1] - self.lean[0] * x / self.lengths[1];
        [x, y, straight[2] - (self.lean[1] * x + self.lean[2] * y) / self.lengths[2]]
    }

    /// Where `p` would be were the cell pushed upright, everything in it going with it: over `lengths`, how far along each
    /// side it is.
    pub fn upright(&self, p: [f64; 3]) -> [f64; 3] {
        if self.is_square() {
            return p;
        }
        let y = p[1] - p[2] / self.lengths[2] * self.lean[2];
        [p[0] - y / self.lengths[1] * self.lean[0] - p[2] / self.lengths[2] * self.lean[1], y, p[2]]
    }

    /// The slope at a place, of what changes by `g` with where that is upright ([`Cell::upright`]).
    pub fn leaned(&self, g: [f64; 3]) -> [f64; 3] {
        if self.is_square() {
            return g;
        }
        let y = g[1] - g[0] * self.lean[0] / self.lengths[1];
        [g[0], y, g[2] - (g[0] * self.lean[1] + y * self.lean[2]) / self.lengths[2]]
    }

    /// How many of each side the lattice vector `t` is.
    pub fn index(&self, t: [f64; 3]) -> [f64; 3] {
        let t = self.upright(t);
        std::array::from_fn(|k| (t[k] / self.lengths[k]).round())
    }

    /// `d` less the lattice vector that leaves it shortest. Rounding along the sides finds that vector only where the corners
    /// are square: elsewhere everything that could be shorter still is looked at.
    pub fn shortest(&self, d: [f64; 3]) -> [f64; 3] {
        if self.is_square() {
            return std::array::from_fn(|k| d[k] - self.lengths[k] * (d[k] / self.lengths[k]).round());
        }
        let less = |d: [f64; 3], t: [f64; 3]| -> [f64; 3] { std::array::from_fn(|k| d[k] - t[k]) };
        let square = |d: [f64; 3]| d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        // To within half of each side, the third first: the others then take off what it brought.
        let mut d = d;
        for k in [2, 1, 0] {
            let mut n = [0; 3];
            n[k] = (d[k] / self.lengths[k]).round() as i64;
            d = less(d, self.vector(n));
        }
        // No lattice vector is shorter than the planes are apart, so within half of that there is nothing nearer.
        let mut best = (square(d), d);
        if 4.0 * best.0 <= self.apart().iter().fold(f64::INFINITY, |a, b| a.min(*b)).powi(2) {
            return d;
        }
        self.each_within(d, best.0.sqrt(), |t| {
            let e = [d[0] + t[0], d[1] + t[1], d[2] + t[2]];
            if square(e) < best.0 {
                best = (square(e), e);
            }
        });
        best.1
    }

    /// Every lattice vector `T` between `lo` and `hi` along x, y and z, and perhaps a few beside.
    pub fn between(&self, lo: [f64; 3], hi: [f64; 3]) -> Vec<[f64; 3]> {
        let [a, b, c] = self.lengths;
        let along = |lo: f64, hi: f64, l: f64| (lo / l).floor() as i64..=(hi / l).ceil() as i64;
        let mut out = Vec::new();
        if self.is_square() {
            for i in along(lo[0], hi[0], a) {
                for j in along(lo[1], hi[1], b) {
                    out.extend(along(lo[2], hi[2], c).map(|k| self.vector([i, j, k])));
                }
            }
            return out;
        }
        for k in along(lo[2], hi[2], c) {
            let y = self.vector([0, 0, k])[1];
            for j in along(lo[1] - y, hi[1] - y, b) {
                let x = self.vector([0, j, k])[0];
                out.extend(along(lo[0] - x, hi[0] - x, a).map(|i| self.vector([i, j, k])));
            }
        }
        out
    }

    /// `with` every lattice vector `T` with `|d + T| <= reach`.
    fn each_within(&self, d: [f64; 3], reach: f64, mut with: impl FnMut([f64; 3])) {
        let r2max = reach * reach;
        // Along one side, given how much of the reach the ones after it leave: a little wide, for the distance decides.
        let along = |d: f64, left: f64, l: f64| {
            let half = left.max(0.0).sqrt() + 1e-9 * (reach + l);
            ((-half - d) / l).ceil() as i64..=((half - d) / l).floor() as i64
        };
        for k in along(d[2], r2max, self.lengths[2]) {
            let t = self.vector([0, 0, k]);
            let left = r2max - (d[2] + t[2]).powi(2);
            for j in along(d[1] + t[1], left, self.lengths[1]) {
                let t = self.vector([0, j, k]);
                let left = left - (d[1] + t[1]).powi(2);
                for i in along(d[0] + t[0], left, self.lengths[0]) {
                    let t = self.vector([i, j, k]);
                    if (d[0] + t[0]).powi(2) + (d[1] + t[1]).powi(2) + (d[2] + t[2]).powi(2) <= r2max {
                        with(t);
                    }
                }
            }
        }
    }

    /// This cell with its functions changing sign along the sides that are `true`.
    pub fn turning(&self, turned: [bool; 3]) -> Cell {
        Cell { turned, ..*self }
    }

    /// What a function's image is times in the cell `t` away, `t` a lattice vector.
    pub fn sign(&self, t: [f64; 3]) -> f64 {
        let n = self.index(t);
        if let Some((by, part)) = self.wave {
            let angle = 2.0 * std::f64::consts::PI * (0..3).map(|k| by[k] * n[k]).sum::<f64>();
            return match part {
                Part::Cosine => angle.cos(),
                Part::Sine => angle.sin(),
                Part::Both => panic!("which part of the wave"),
            };
        }
        let odd = (0..3).filter(|&k| self.turned[k] && n[k] as i64 % 2 != 0).count();
        if odd % 2 == 0 { 1.0 } else { -1.0 }
    }

    /// The lattice vectors `T` with `|d + T| <= reach`, `d` the separation of
    /// two centres in the cell.
    ///
    /// The search runs only over the lattice indices whose image can be in
    /// reach along each axis (`floor((-reach - d)/L)` to `ceil((reach - d)/L)`,
    /// one wider either side for rounding), not over `+-ceil((reach + |d|)/L)`,
    /// and it skips a row whose partial sum of squares is already past
    /// `reach^2`: the full sum adds non-negative terms in the same order, so it
    /// cannot come back. The images kept, their order and the arithmetic that
    /// decides them are unchanged, so the result is the same to the bit
    /// (`the_image_search_is_the_full_search` in `tests/periodic.rs`). It runs
    /// for every shell pair image against every atom in the box's nuclear
    /// attraction and its gradient, where it was 12% of the nuclear stage at
    /// cut 0.05 (perf, 8 waters).
    pub fn images_within(&self, d: [f64; 3], reach: f64) -> Vec<[f64; 3]> {
        if !self.is_square() {
            let mut out = Vec::new();
            self.each_within(d, reach, |t| out.push(t));
            return out;
        }
        let n: [i64; 3] = std::array::from_fn(|k| ((reach + d[k].abs()) / self.lengths[k]).ceil() as i64);
        let lo: [i64; 3] = std::array::from_fn(|k| (((-reach - d[k]) / self.lengths[k]).floor() as i64 - 1).max(-n[k]));
        let hi: [i64; 3] = std::array::from_fn(|k| (((reach - d[k]) / self.lengths[k]).ceil() as i64 + 1).min(n[k]));
        let r2max = reach * reach;
        let mut out = Vec::new();
        for i in lo[0]..=hi[0] {
            let tx = i as f64 * self.lengths[0];
            let sx = 0.0 + (d[0] + tx).powi(2);
            if sx > r2max {
                continue;
            }
            for j in lo[1]..=hi[1] {
                let ty = j as f64 * self.lengths[1];
                let sxy = sx + (d[1] + ty).powi(2);
                if sxy > r2max {
                    continue;
                }
                for k in lo[2]..=hi[2] {
                    let tz = k as f64 * self.lengths[2];
                    if sxy + (d[2] + tz).powi(2) <= r2max {
                        out.push([tx, ty, tz]);
                    }
                }
            }
        }
        out
    }

    /// [`Cell::images_within`] as a plain search of the whole cube, kept as
    /// the reference the faster search is checked against.
    pub fn images_within_reference(&self, d: [f64; 3], reach: f64) -> Vec<[f64; 3]> {
        // A lattice vector goes along each side as many times as it crosses its planes.
        let apart = self.apart();
        let far = |k: usize| if self.is_square() { d[k].abs() } else { (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() };
        let n: Vec<i64> = (0..3).map(|k| ((reach + far(k)) / apart[k]).ceil() as i64).collect();
        let mut out = Vec::new();
        for i in -n[0]..=n[0] {
            for j in -n[1]..=n[1] {
                for k in -n[2]..=n[2] {
                    let t = self.vector([i, j, k]);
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

/// The matrix between a wave's cosines and sines, `[[C, S], [-S, C]]`, of the sums over the images
/// with each, `C` symmetric and `S` not at all.
pub(super) fn of_parts(c: &Matrix, s: &Matrix) -> Matrix {
    let n = c.n;
    let mut m = Matrix::zeros(2 * n);
    for i in 0..n {
        for j in 0..n {
            (m.a[i * 2 * n + j], m.a[(n + i) * 2 * n + n + j]) = (c.a[i * n + j], c.a[i * n + j]);
            (m.a[i * 2 * n + n + j], m.a[(n + i) * 2 * n + j]) = (s.a[i * n + j], -s.a[i * n + j]);
        }
    }
    m
}

/// How far apart two shells' centres can be before every primitive pair's
/// overlap is negligible: `sqrt(36 / mu)` with `mu = a b / (a + b)` for the two
/// most diffuse primitives.
pub(super) fn reach(a: &super::super::basis::Shell, b: &super::super::basis::Shell) -> f64 {
    let ea = a.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
    let eb = b.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
    (NEGLIGIBLE_EXPONENT * (ea + eb) / (ea * eb)).sqrt()
}

/// The Gamma-point overlap and kinetic matrices of `basis` in `cell`:
/// `S_mn = sum_T <m|n(T)>`, likewise the kinetic energy, over every image `T`
/// within reach of each shell pair. Symmetric, since `<a|b(T)> = <b|a(-T)>`.
/// In a cell so large that no image is in reach this is the cluster's
/// `one_electron` overlap and kinetic, to rounding (`tests/periodic.rs`): it was
/// to the last bit while both went shell pair by shell pair, but a box makes
/// these three times over, and between its distinct primitives ([`super::primitives`])
/// the same terms are added in another order.
pub fn overlap_kinetic(basis: &Basis, cell: &Cell) -> (Matrix, Matrix) {
    super::primitives::overlap_kinetic(basis, cell)
}

impl Cell {
    /// `p` brought into the cell, `[0, L)` along each edge.
    pub fn wrap(&self, p: [f64; 3]) -> [f64; 3] {
        if !self.is_square() {
            return self.brought_in(p).0;
        }
        let mut out = p;
        for k in 0..3 {
            out[k] = p[k].rem_euclid(self.lengths[k]);
        }
        out
    }

    /// `p` moved into the cell by a lattice vector, and that vector.
    pub(in crate::electrons) fn brought_in(&self, p: [f64; 3]) -> ([f64; 3], [f64; 3]) {
        let up = self.upright(p);
        let by = self.vector(std::array::from_fn(|k| (up[k] / self.lengths[k]).floor() as i64));
        (std::array::from_fn(|k| p[k] - by[k]), by)
    }
}

/// Every atom or image of an atom within `reach` of `p`, as `(atom, position,
/// distance)`, the atoms in order and each atom's images in order of their
/// lattice vector: `atoms` are positions in the cell. A row of images is taken
/// only where the sphere cuts it, a little wider than it does; the distance
/// itself then decides.
pub(in crate::electrons) fn atoms_near(cell: &Cell, atoms: &[[f64; 3]], p: [f64; 3], reach: f64) -> Vec<(usize, [f64; 3], f64)> {
    let mut out = Vec::new();
    let r2max = reach * reach * (1.0 + 1e-9);
    if !cell.is_square() {
        for (a, x) in atoms.iter().enumerate() {
            cell.each_within([x[0] - p[0], x[1] - p[1], x[2] - p[2]], reach * (1.0 + 1e-9), |t| {
                let y = [x[0] + t[0], x[1] + t[1], x[2] + t[2]];
                let d = ((p[0] - y[0]).powi(2) + (p[1] - y[1]).powi(2) + (p[2] - y[2]).powi(2)).sqrt();
                if d <= reach {
                    out.push((a, y, d));
                }
            });
        }
        return out;
    }
    let l = cell.lengths;
    for (a, x) in atoms.iter().enumerate() {
        let lo: [i64; 2] = std::array::from_fn(|k| ((p[k] - reach - x[k]) / l[k]).floor() as i64);
        let hi: [i64; 2] = std::array::from_fn(|k| ((p[k] + reach - x[k]) / l[k]).ceil() as i64);
        for i in lo[0]..=hi[0] {
            let yx = x[0] + i as f64 * l[0];
            let sx = (p[0] - yx) * (p[0] - yx);
            if sx > r2max {
                continue;
            }
            for j in lo[1]..=hi[1] {
                let yy = x[1] + j as f64 * l[1];
                let sxy = sx + (p[1] - yy) * (p[1] - yy);
                if sxy > r2max {
                    continue;
                }
                let half = (r2max - sxy).sqrt() + 1e-9 * reach;
                for k in ((p[2] - half - x[2]) / l[2]).ceil() as i64..=((p[2] + half - x[2]) / l[2]).floor() as i64 {
                    let yz = x[2] + k as f64 * l[2];
                    let d = (sxy + (p[2] - yz) * (p[2] - yz)).sqrt();
                    if d <= reach {
                        out.push((a, [yx, yy, yz], d));
                    }
                }
            }
        }
    }
    out
}

/// How many atoms round a point are taken together.
const LANES: usize = 8;

/// The atoms round a point, laid out to be compared many at a time.
struct Around {
    atoms: Vec<(usize, [f64; 3], f64)>,
    x: [Vec<f64>; 3],
    r: Vec<f64>,
}

/// The factors of one atom's cell function that are not one, in the atoms'
/// order: whose each is, its value, and for the gradient `d ln s / d mu` over
/// the distance `R` between the two, `mu` times that, and the unit vectors from
/// the other atom to the point and to the first.
#[derive(Default)]
struct Factors {
    which: Vec<u32>,
    s: Vec<f64>,
    along: Vec<f64>,
    turn: Vec<f64>,
    to_point: [Vec<f64>; 3],
    to_atom: [Vec<f64>; 3],
}

impl Around {
    fn new(atoms: Vec<(usize, [f64; 3], f64)>) -> Around {
        let x = std::array::from_fn(|e| atoms.iter().map(|a| a.1[e]).collect());
        let r = atoms.iter().map(|a| a.2).collect();
        Around { atoms, x, r }
    }

    /// The cell function at the point `p` of the atom at `xk`, `rk` from it: the
    /// product of its factors `s(mu_kj)`, left in `f`, with what `GRADIENT`
    /// needs of each.
    fn product<const GRADIENT: bool>(&self, p: [f64; 3], xk: [f64; 3], rk: f64, f: &mut Factors) -> f64 {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the processor has the feature the function is compiled for.
            return unsafe { self.product_avx2::<GRADIENT>(p, xk, rk, f) };
        }
        self.product_body::<GRADIENT>(p, xk, rk, f)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn product_avx2<const GRADIENT: bool>(&self, p: [f64; 3], xk: [f64; 3], rk: f64, f: &mut Factors) -> f64 {
        self.product_body::<GRADIENT>(p, xk, rk, f)
    }

    #[inline(always)]
    fn product_body<const GRADIENT: bool>(&self, p: [f64; 3], xk: [f64; 3], rk: f64, f: &mut Factors) -> f64 {
        const A: f64 = STRATMANN_A;
        // Which factors may be anything but one: `mu > -a`, that is `r_j - r_k <
        // a R_kj`, asked of the squares, so without a root or a division, and a
        // hair generously.
        let a2 = A * A * (1.0 + 1e-9);
        let n = self.r.len();
        f.which.clear();
        let whole = n / LANES * LANES;
        for start in (0..whole).step_by(LANES) {
            let at = start..start + LANES;
            let (x, y, z, r) = (&self.x[0][at.clone()], &self.x[1][at.clone()], &self.x[2][at.clone()], &self.r[at]);
            let mut over = [0.0f64; LANES];
            for l in 0..LANES {
                let (dx, dy, dz) = (x[l] - xk[0], y[l] - xk[1], z[l] - xk[2]);
                let t = r[l] - rk;
                let t = if t > 0.0 { t } else { 0.0 };
                over[l] = t * t - a2 * (dx * dx + dy * dy + dz * dz);
            }
            let mut any = false;
            for l in 0..LANES {
                any |= over[l] <= 0.0;
            }
            if any {
                for (l, o) in over.iter().enumerate() {
                    if *o <= 0.0 {
                        f.which.push((start + l) as u32);
                    }
                }
            }
        }
        f.which.extend((whole..n).map(|j| j as u32));
        let m = f.which.len().next_multiple_of(LANES);
        for v in [&mut f.s, &mut f.along, &mut f.turn].into_iter().chain(&mut f.to_point).chain(&mut f.to_atom) {
            v.resize(m, 0.0);
        }
        // The factors themselves, with stratmann_s's and stratmann_slope's own
        // arithmetic. A lane left over is an atom far away, whose factor is one.
        let mut out = 1.0;
        for (c, which) in f.which.chunks(LANES).enumerate() {
            let mut x = [[xk[0] + 1.0; LANES], [xk[1]; LANES], [xk[2]; LANES]];
            let mut r = [rk + 2.0; LANES];
            for (l, &j) in which.iter().enumerate() {
                let j = j as usize;
                // The atom against itself is no factor.
                if self.atoms[j].1 != xk {
                    (x[0][l], x[1][l], x[2][l], r[l]) = (self.x[0][j], self.x[1][j], self.x[2][j], self.r[j]);
                }
            }
            let at = c * LANES..(c + 1) * LANES;
            let (mut s, mut slope, mut mu, mut over) = ([0.0; LANES], [0.0; LANES], [0.0; LANES], [0.0; LANES]);
            let mut e = [[0.0; LANES]; 3];
            for l in 0..LANES {
                (e[0][l], e[1][l], e[2][l]) = (xk[0] - x[0][l], xk[1] - x[1][l], xk[2] - x[2][l]);
                let d = (e[0][l] * e[0][l] + e[1][l] * e[1][l] + e[2][l] * e[2][l]).sqrt();
                over[l] = 1.0 / d;
                mu[l] = (rk - r[l]) / d;
                let u = mu[l] / A;
                let (u2, u3) = (u * u, u * u * u);
                let g = (35.0 * u - 35.0 * u3 + 21.0 * u3 * u2 - 5.0 * u3 * u2 * u2) / 16.0;
                let between = 0.5 * (1.0 - g);
                let one = if mu[l] <= -A { 1.0 } else { between };
                s[l] = if mu[l] >= A { 0.0 } else { one };
                if GRADIENT {
                    let w = 1.0 - u2;
                    let between = -35.0 / 32.0 * w * w * w / A;
                    let zero = if mu[l] <= -A { 0.0 } else { between };
                    slope[l] = if mu[l] >= A { 0.0 } else { zero };
                }
            }
            f.s[at.clone()].copy_from_slice(&s);
            for s in &s {
                out *= s;
            }
            if out == 0.0 {
                return 0.0;
            }
            if GRADIENT {
                let (along, turn) = (&mut f.along[at.clone()], &mut f.turn[at.clone()]);
                for l in 0..LANES {
                    along[l] = slope[l] / s[l] * over[l];
                    turn[l] = along[l] * mu[l];
                }
                for k in 0..3 {
                    let (point, atom) = (&mut f.to_point[k][at.clone()], &mut f.to_atom[k][at.clone()]);
                    for l in 0..LANES {
                        point[l] = (p[k] - x[k][l]) / r[l];
                        atom[l] = e[k][l] * over[l];
                    }
                }
            }
        }
        out
    }
}

/// Stratmann's screening: whether the point's own atom's cell function is
/// exactly one there, every competitor `j` within `q` times the point's own
/// distance having `s(mu_own,j) = 1`. Then every other competing atom `k` has a
/// factor of exactly zero, its own against the owner (`mu_k,own >= a`, or `k` is
/// so far that `mu_k,own >= (q-1)/(q+1) = a` anyway), so the share is exactly
/// one and its gradient exactly zero, and neither needs the products over all
/// pairs of competitors. The test is the function's own branch, `mu <= -a`
/// ([`STRATMANN_A`]), and not `s(mu) == 1`: the polynomial also rounds to one
/// a hair inside `-a`, where the mirror factor `s(-mu)` is then about -1e-16
/// rather than zero, and the shares came out at 1 + 2e-16 there (measured; the
/// first version of this screen tested `s == 1` and was not bit-identical).
/// Most of a grid's points lie
/// close to their own atom, where this holds (Stratmann, Scuseria and Frisch
/// 1996 use it for the same reason): measured on eight waters, the share was
/// all of the grid stage and of `BoxCoulomb::new`.
fn own_cell_is_whole(all: &[(usize, [f64; 3], f64)], owner: [f64; 3], r_own: f64) -> bool {
    let q = STRATMANN_RATIO;
    let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    for (_, xj, rj) in all {
        if *xj == owner || *rj >= q * r_own {
            continue;
        }
        if (r_own - rj) / dist(owner, *xj) > -STRATMANN_A {
            return false;
        }
    }
    true
}

/// The distance from `p` to the nearest atom or image: each atom's nearest
/// image, by the minimum-image separation, with no images enumerated (the
/// grid's outer shells reach thousands of bohr, where enumerating them all is
/// hopeless). `r_own` is the owner's own distance, an upper bound.
fn nearest(cell: &Cell, atoms: &[[f64; 3]], p: [f64; 3], r_own: f64) -> f64 {
    atoms.iter().map(|x| {
        if !cell.is_square() {
            return cell.shortest([p[0] - x[0], p[1] - x[1], p[2] - x[2]]).iter().map(|d| d * d).sum::<f64>().sqrt();
        }
        let mut d2 = 0.0;
        for k in 0..3 {
            let l = cell.lengths[k];
            let mut u = (p[k] - x[k]).rem_euclid(l);
            if u > 0.5 * l {
                u -= l;
            }
            d2 += u * u;
        }
        d2.sqrt()
    }).fold(r_own, f64::min)
}

/// A cell function this much of the nearest atom's is taken as nothing. Its
/// share is far below rounding, and its gradient, which falls as the three
/// quarters power near a cell's edge, below 1e-15.
pub(super) const LOST: f64 = 1e-20;

/// What decides a point's share.
enum Contest {
    /// The owner's cell function is zero there, or nothing ([`LOST`]).
    Lost,
    /// It is exactly one and everybody else's zero.
    Whole,
    /// The atoms whose cell functions are not zero for a reason found cheaply,
    /// and every atom that can enter their products.
    Between(Vec<(usize, [f64; 3], f64)>, Around),
}

/// The atoms and images that decide `p`'s share, as [`share`] and
/// [`share_gradient`] both need them. Only the atoms within `q` times the
/// nearest distance compete; most of those are zero by a factor of one of the
/// others ([`cell_is_zero`]); and a competitor's product needs the atoms within
/// `q` times its own distance. So the images are enumerated out to the furthest
/// *surviving* competitor's reach, not to `q^2` times the nearest distance,
/// and of those a product only computes the factors that are not one
/// ([`Around::product`]). Before, that search was most of the grids' and the
/// forces' time (`runs/e8f/hogg/forces-time.md`). The products meet the same
/// factors in the same order, so the shares keep their bits, but for those
/// below [`LOST`], which are zero.
fn contest(cell: &Cell, atoms: &[[f64; 3]], owner: [f64; 3], p: [f64; 3]) -> Contest {
    let q = STRATMANN_RATIO;
    let r_own = ((p[0] - owner[0]).powi(2) + (p[1] - owner[1]).powi(2) + (p[2] - owner[2]).powi(2)).sqrt();
    let r_min = nearest(cell, atoms, p, r_own);
    if r_own >= q * r_min {
        return Contest::Lost;
    }
    // The owner's cell is whole only if nobody is nearer, and then everybody
    // within q times its distance is here.
    let mut near = atoms_near(cell, atoms, p, q * r_min);
    near.retain(|x| x.2 < q * r_min);
    if r_own == r_min && own_cell_is_whole(&near, owner, r_own) {
        return Contest::Whole;
    }
    if cell_is_zero(&near, owner, r_own) {
        return Contest::Lost;
    }
    // Whoever zeroes a cell is most often the nearest: asked in that order.
    let mut sorted = near.clone();
    sorted.sort_unstable_by(|a, b| a.2.total_cmp(&b.2));
    let mut left: Vec<_> = near.iter().filter(|x| !cell_is_zero(&sorted, x.1, x.2)).copied().collect();
    // The factors of the near atoms bound each product from above, and are all
    // of the nearest atom's: so a competitor that cannot reach `LOST` of the
    // nearest's is nothing against the total. A third to a half of them, and
    // the furthest, which are what the next search would be as wide as.
    let near = Around::new(near);
    let mut f = Factors::default();
    let nearest = near.product::<false>(p, sorted[0].1, sorted[0].2, &mut f);
    if near.product::<false>(p, owner, r_own, &mut f) < LOST * nearest {
        return Contest::Lost;
    }
    left.retain(|x| near.product::<false>(p, x.1, x.2, &mut f) >= LOST * nearest);
    let furthest = left.iter().map(|x| x.2).fold(r_own, f64::max);
    let all = atoms_near(cell, atoms, p, q * furthest);
    Contest::Between(left, Around::new(all))
}

/// Whether a competing atom `k`'s cell function is exactly zero because one of
/// the atoms nearer the point than `q` times the nearest distance (`near`)
/// gives it a factor of exactly zero (`mu_kj >= a`). Only an atom nearer the
/// point than `k` can (`mu > 0` needs `r_j < r_k`), and every such atom is in
/// `near`, so a handful of tests stand in for the product over every image in
/// `q^2` times the nearest distance, which runs in list order and reaches its
/// zero, if it has one, late. `mu` is computed as the products compute it, so
/// this says zero only where they end at zero.
fn cell_is_zero(near: &[(usize, [f64; 3], f64)], xk: [f64; 3], rk: f64) -> bool {
    let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    near.iter().any(|(_, xj, rj)| *xj != xk && *rj < rk && (rk - rj) / dist(xk, *xj) >= STRATMANN_A)
}

/// The share of `p` that the atom at `owner` (its own position, in the cell)
/// takes under Stratmann's partition over every atom and image, exactly: an
/// atom `q = STRATMANN_RATIO` times further away than the nearest has a cell
/// function of exactly zero and gives a nearer atom's a factor of exactly one,
/// so only the atoms within `q` times the nearest distance compete, and their
/// cell functions need only the atoms within `q` times their own distance.
pub fn share(cell: &Cell, atoms: &[[f64; 3]], owner: [f64; 3], p: [f64; 3]) -> f64 {
    let (left, all) = match contest(cell, atoms, owner, p) {
        Contest::Lost => return 0.0,
        Contest::Whole => return 1.0,
        Contest::Between(left, all) => (left, all),
    };
    let (mut mine, mut total) = (0.0, 0.0);
    let mut factors = Factors::default();
    for (_, xk, rk) in &left {
        let pk = all.product::<false>(p, *xk, *rk, &mut factors);
        total += pk;
        if *xk == owner {
            mine = pk;
        }
    }
    if total > 0.0 { mine / total } else { 0.0 }
}

/// The box's integration grid: each atom's radial shells times its sphere
/// (pruned as `grid::molecular_pruned` prunes), centred on the atom in the
/// cell, weighted by Stratmann's share over every atom and image. A periodic
/// function integrates over the cell: the cell's atoms' shares and their
/// images' cover space once. In a box no image reaches it is the cluster's
/// `molecular_pruned_with(.., stratmann_share)` grid, its points to the last bit
/// and its weights to rounding (`tests/periodic.rs`).
pub fn grid(cell: &Cell, atoms: &[([f64; 3], f64)], n_radial: usize, n_theta: usize, prune: bool) -> Grid {
    let positions: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(a.0)).collect();
    let mut spheres: std::collections::HashMap<usize, (Vec<[f64; 3]>, Vec<f64>)> = std::collections::HashMap::new();
    let mut jobs = Vec::new();
    for (ia, (_, size)) in atoms.iter().enumerate() {
        let (rr, rw) = radial(n_radial, *size);
        for (r, wr) in rr.iter().zip(&rw) {
            let nt = if prune { pruned_theta(n_theta, *r, *size) } else { n_theta };
            spheres.entry(nt).or_insert_with(|| sphere(nt));
            jobs.push((ia, *r, *wr, nt));
        }
    }
    let shares = Partition::new(cell, &positions);
    let parts = parallel_interleaved(jobs.len(), &|idx: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        let mut working = Working::default();
        for i in idx {
            let (ia, r, wr, nt) = jobs[i];
            let (sph, sw) = &spheres[&nt];
            let c = positions[ia];
            for (d, wa) in sph.iter().zip(sw.iter()) {
                let p = [c[0] + r * d[0], c[1] + r * d[1], c[2] + r * d[2]];
                let w = shares.share(ia, p, &mut working);
                let weight = wr * wa * w;
                if weight > 1e-20 {
                    out.push((i, p, weight, ia, wr * wa));
                }
            }
        }
        out
    });
    let mut all: Vec<_> = parts.into_iter().flatten().collect();
    // In the order the shells were laid down, as the cluster builds it.
    all.sort_by_key(|x| x.0);
    let mut g = Grid::default();
    for (_, p, w, ia, raw) in all {
        g.points.push(p);
        g.weights.push(w);
        g.owner.push(ia);
        g.raw.push(raw);
    }
    g
}

/// The functions a point in the box sees: every cell function and each of its
/// images that can reach the region the grid covers, as one basis (`basis`),
/// with the cell function each stands for (`cell_function`). At the Gamma
/// point a cell function is the sum of itself and its images, so the density
/// at a point is `sum_ij D[c(i)][c(j)] phi_i phi_j` over this basis and a
/// local potential's matrix accumulates onto `[c(i)][c(j)]`: the box's batches
/// ([`box_batches`]) give the existing exchange-correlation code exactly that.
/// The cell's own functions come first, in order, so in a box no image
/// reaches this basis is the cell's. In a turned cell an image's coefficients
/// carry its sign ([`Cell::sign`]), so whatever reads this basis need not know.
pub struct BoxBasis {
    pub basis: Basis,
    pub cell_function: Vec<usize>,
}

/// How far from its centre a shell can still exceed the batches' screen
/// (`scf::shell_bound` at `NEGLIGIBLE`, value and gradient), to a quarter bohr.
fn shell_reach(sh: &super::super::basis::Shell) -> f64 {
    let mut d = 0.0;
    while sh.exponents.iter().zip(&sh.coefficients).map(|(a, c)| shell_bound(sh.l, *a, *c, d)).sum::<f64>() > NEGLIGIBLE {
        d += 0.25;
    }
    d + 0.25
}

/// [`BoxBasis`] for the region `lo..hi` (the grid's points' bounding box).
pub fn box_basis(basis: &Basis, cell: &Cell, lo: [f64; 3], hi: [f64; 3]) -> BoxBasis {
    let to_box = |c: [f64; 3]| -> f64 {
        (0..3).map(|k| if c[k] < lo[k] { lo[k] - c[k] } else if c[k] > hi[k] { c[k] - hi[k] } else { 0.0 }).map(|x| x * x).sum::<f64>().sqrt()
    };
    let reach: Vec<f64> = basis.shells.iter().map(shell_reach).collect();
    // Lattice vectors in a fixed order, the zero vector first.
    let span = |k: usize| -> i64 {
        let r = reach.iter().cloned().fold(0.0, f64::max);
        ((hi[k] - lo[k] + r + cell.lengths[k]) / cell.lengths[k]).ceil() as i64 + 1
    };
    let mut lattice = vec![[0.0; 3]];
    if !cell.is_square() {
        let r = reach.iter().cloned().fold(0.0, f64::max);
        let of = |far: fn(f64, f64) -> f64, k: usize| basis.shells.iter().map(|s| s.centre[k]).reduce(far).unwrap_or(0.0);
        let (from, to) = (std::array::from_fn(|k| lo[k] - r - of(f64::max, k)), std::array::from_fn(|k| hi[k] + r - of(f64::min, k)));
        lattice.extend(cell.between(from, to).into_iter().filter(|t| *t != [0.0; 3]));
    } else {
        for i in -span(0)..=span(0) {
            for j in -span(1)..=span(1) {
                for k in -span(2)..=span(2) {
                    if (i, j, k) != (0, 0, 0) {
                        lattice.push(cell.vector([i, j, k]));
                    }
                }
            }
        }
    }
    let mut shells = Vec::new();
    let mut cell_function = Vec::new();
    for tv in lattice {
        // A wave's two parts share its charge: each is 2^(1/2) of what `sign` says.
        let waves = cell.wave.map(|(by, _)| [Part::Cosine, Part::Sine].map(|part| 2f64.sqrt() * Cell { wave: Some((by, part)), ..*cell }.sign(tv)));
        let sign = if waves.is_some() { 1.0 } else { cell.sign(tv) };
        for (is, sh) in basis.shells.iter().enumerate() {
            let c = [sh.centre[0] + tv[0], sh.centre[1] + tv[1], sh.centre[2] + tv[2]];
            if to_box(c) > reach[is] {
                continue;
            }
            let mut moved = sh.clone();
            moved.centre = c;
            if sign < 0.0 {
                moved.coefficients.iter_mut().for_each(|c| *c = -*c);
            }
            if let Some(parts) = waves {
                let part = parts[2 * is / basis.shells.len()];
                moved.coefficients.iter_mut().for_each(|c| *c *= part);
            }
            shells.push(moved);
            for k in 0..sh.size() {
                cell_function.push(basis.offsets[is] + k);
            }
        }
    }
    BoxBasis { basis: Basis::new(shells), cell_function }
}

/// The box's batches: `scf::Batches` over the grid and the box basis, each
/// batch's functions given as the cell functions they stand for (repeats and
/// all), its shells as the box basis's, which is what the exchange-correlation
/// and density code read (`linear::xc`).
pub fn box_batches(bb: &BoxBasis, grid: &Grid) -> Batches {
    let cell_functions = bb.cell_function.iter().max().map_or(0, |m| m + 1);
    let mut b = Batches::of_at_most(Batches::most_points(cell_functions), &bb.basis, grid);
    let mut folds = Vec::with_capacity(b.batches.len());
    for batch in b.batches.iter_mut() {
        // Each image shell's cell functions are consecutive (a cell shell's
        // components), so a slot per cell shell, in order of first sight.
        let mut slot_of: std::collections::HashMap<usize, u32> = std::collections::HashMap::new();
        let mut funcs = Vec::new();
        let mut fold = Vec::with_capacity(batch.3.len());
        for is in batch.3.all() {
            let first = bb.cell_function[bb.basis.offsets[is]];
            let size = bb.basis.shells[is].size();
            let slot = *slot_of.entry(first).or_insert_with(|| {
                let s = funcs.len() as u32;
                funcs.extend(first..first + size);
                s
            });
            fold.push(slot);
        }
        funcs.shrink_to_fit();
        batch.2 = funcs;
        folds.push(fold);
    }
    b.folds = Some(folds);
    b
}

/// The bounding box of a grid's points.
pub fn extent(grid: &Grid) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in &grid.points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    (lo, hi)
}

/// How [`share`] at a point of atom `owner` (the point moving with it) changes
/// as each atom moves, every image with it, analytically: the same competing
/// atoms and images as [`share`] ([`contest`], so the cost does not grow with
/// the box), each cell function's product differentiated factor by
/// factor. `atoms` are positions in the cell; an atom the point's share does
/// not depend on is left out.
///
/// With `mu = (r_k - r_j) / R_kj`, `r_k = |p - x_k|` and the point moving with
/// its owner, atom `c` moving moves `r_k` by `u_k . ([owner = c] - [k = c])`
/// and `R_kj` by `e_kj . ([k = c] - [j = c])`, where `[k = c]` says the image
/// `k` is one of `c`'s. A factor of exactly zero is beyond `mu = a`, where its
/// slope is zero too, so a cell function with one has no gradient either.
///
/// This replaced [`share_gradient_by_differences`], six [`share`]s per
/// competing atom per point, which made the box's partition gradient cost
/// tens of grid builds: measured on eight waters at cut 0.1, more than an
/// hour against the grid's 250 s.
pub fn share_gradient(cell: &Cell, atoms: &[[f64; 3]], owner: usize, p: [f64; 3]) -> Vec<(usize, [f64; 3])> {
    let o = atoms[owner];
    let (left, all) = match contest(cell, atoms, o, p) {
        Contest::Lost | Contest::Whole => return Vec::new(),
        Contest::Between(left, all) => (left, all),
    };
    let (mut mine, mut total) = (0.0, 0.0);
    // The owner's cell function's gradient and the total's, and `d ln P_k`, per
    // atom moved.
    let na = atoms.len();
    let (mut d_mine, mut d_total, mut dlog) = (vec![[0.0; 3]; na], vec![[0.0; 3]; na], vec![[0.0; 3]; na]);
    let mut f = Factors::default();
    for (ak, xk, rk) in &left {
        let pk = all.product::<true>(p, *xk, *rk, &mut f);
        if pk == 0.0 {
            continue;
        }
        dlog.fill([0.0; 3]);
        // d mu = (d r_k - d r_j - mu d R) / R, term by term over who moves: `j`
        // in the loop, the owner and `k` by what the loop adds up.
        let (mut sum, mut points, mut turns) = (0.0, [0.0; 3], [0.0; 3]);
        for (i, &j) in f.which.iter().enumerate() {
            let along = f.along[i];
            if along == 0.0 {
                continue;
            }
            sum += along;
            let to = &mut dlog[all.atoms[j as usize].0];
            for e in 0..3 {
                let (point, turn) = (along * f.to_point[e][i], f.turn[i] * f.to_atom[e][i]);
                points[e] += point;
                turns[e] += turn;
                to[e] += point + turn;
            }
        }
        for e in 0..3 {
            let k = sum * (p[e] - xk[e]) / rk;
            dlog[owner][e] += k - points[e];
            dlog[*ak][e] -= k + turns[e];
        }
        total += pk;
        let own = *xk == o;
        if own {
            mine = pk;
        }
        for ((d, t), m) in dlog.iter().zip(&mut d_total).zip(&mut d_mine) {
            for e in 0..3 {
                t[e] += pk * d[e];
                if own {
                    m[e] = pk * d[e];
                }
            }
        }
    }
    if total == 0.0 {
        return Vec::new();
    }
    // d (P / T) = dP / T - P dT / T^2.
    d_mine.iter().zip(&d_total).enumerate().filter_map(|(c, (m, t))| {
        let g: [f64; 3] = std::array::from_fn(|e| m[e] / total - mine / (total * total) * t[e]);
        (g != [0.0; 3]).then_some((c, g))
    }).collect()
}

/// [`share_gradient`] by central differences of [`share`], as the cluster's
/// `grid::becke_share_gradient`: six shares per competing atom. The reference
/// the analytic gradient is checked against (`tests/periodic.rs`).
pub fn share_gradient_by_differences(cell: &Cell, atoms: &[[f64; 3]], owner: usize, p: [f64; 3]) -> Vec<(usize, [f64; 3])> {
    let q = STRATMANN_RATIO;
    let r_min = nearest(cell, atoms, p, f64::INFINITY);
    let mut near: Vec<usize> = atoms_near(cell, atoms, p, q * q * r_min * 1.01 + 1e-3).iter().map(|x| x.0).collect();
    near.push(owner);
    near.sort_unstable();
    near.dedup();
    let h = 1e-5;
    let u = [p[0] - atoms[owner][0], p[1] - atoms[owner][1], p[2] - atoms[owner][2]];
    near.into_iter()
        .map(|c| {
            let mut g = [0.0; 3];
            for k in 0..3 {
                let at = |s: f64| {
                    let mut moved = atoms.to_vec();
                    moved[c][k] += s;
                    let o = moved[owner];
                    share(cell, &moved, o, [o[0] + u[0], o[1] + u[1], o[2] + u[2]])
                };
                g[k] = (at(h) - at(-h)) / (2.0 * h);
            }
            (c, g)
        })
        .collect()
}

/// The exchange-correlation gradient in the box, hartree per bohr per atom:
/// `gradient::xc_gradient_on` over the box's grid and batches (every image of
/// every function moving with its atom) with [`share_gradient`]. `atoms` with
/// their grid scales, `owner[shell]` the atom each shell sits on.
#[allow(clippy::too_many_arguments)]
pub fn xc_gradient(basis: &Basis, cell: &Cell, atoms: &[([f64; 3], f64)], owner: &[usize], radial: usize, theta: usize, prune: bool, f: super::super::functional::Functional, da: &Matrix, db: &Matrix, cutoff: f64) -> Vec<[f64; 3]> {
    let g = grid(cell, atoms, radial, theta, prune);
    let (lo, hi) = extent(&g);
    let bb = box_basis(basis, cell, lo, hi);
    let batches = box_batches(&bb, &g);
    xc_gradient_on_grid(basis, cell, atoms, owner, &g, &bb.basis, &batches, f, da, db, cutoff)
}

/// [`xc_gradient`] on a grid already made, with its batches and the basis of
/// images they name.
#[allow(clippy::too_many_arguments)]
pub fn xc_gradient_on_grid(basis: &Basis, cell: &Cell, atoms: &[([f64; 3], f64)], owner: &[usize], g: &Grid, images: &Basis, batches: &Batches, f: super::super::functional::Functional, da: &Matrix, db: &Matrix, cutoff: f64) -> Vec<[f64; 3]> {
    xc_gradient_of_ways(basis, cell, atoms, owner, g, &[(images, [da, db])], batches, f, cutoff)
}

/// [`xc_gradient_on_grid`] of a density with functions turning in more `ways` than one:
/// each way's images and both spins' matrices, its weight in them.
#[allow(clippy::too_many_arguments)]
pub fn xc_gradient_of_ways(basis: &Basis, cell: &Cell, atoms: &[([f64; 3], f64)], owner: &[usize], g: &Grid, ways: &[(&Basis, [&Matrix; 2])], batches: &Batches, f: super::super::functional::Functional, cutoff: f64) -> Vec<[f64; 3]> {
    let mut fowner = vec![0usize; basis.size];
    for (is, sh) in basis.shells.iter().enumerate() {
        for k in 0..sh.size() {
            fowner[basis.offsets[is] + k] = owner[is];
        }
    }
    let positions: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(a.0)).collect();
    let shares = Partition::new(cell, &positions);
    super::super::gradient::xc_gradient_of_ways(ways, batches, g, atoms.len(), &fowner, f, cutoff, &shares)
}
