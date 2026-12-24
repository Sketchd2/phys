//! The periodic box: stage 3 of the linear solver (`runs/e8f/hogg/periodic.md`).
//!
//! An orthorhombic cell repeated in every direction, sampled at the Gamma
//! point: each basis function in the cell stands for itself and all its
//! periodic images, so a matrix element is a sum over images,
//! `M_mn = sum_T <m| M |n(T)>`, the matrices stay real and the size of the
//! cell's basis, and the linear solver's algebra is unchanged.
//!
//! Built so far: the cell, the images in reach of a shell pair, the overlap
//! and kinetic matrices, and the box's integration grid (Stratmann's
//! partition over atoms and their images). Exchange-correlation and the
//! electrostatics (option 1 of `periodic.md`, the owner's choice) are not yet.

use super::super::basis::Basis;
use super::super::grid::{pruned_theta, radial, sphere, stratmann_s, stratmann_slope, Grid, STRATMANN_A, STRATMANN_RATIO};
use super::super::integrals::overlap_kinetic_block;
use super::super::linalg::Matrix;
use super::super::scf::{parallel_interleaved, shell_bound, Batches, NEGLIGIBLE};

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
pub(super) fn reach(a: &super::super::basis::Shell, b: &super::super::basis::Shell) -> f64 {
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

impl Cell {
    /// `p` brought into the cell, `[0, L)` along each edge.
    pub fn wrap(&self, p: [f64; 3]) -> [f64; 3] {
        let mut out = p;
        for k in 0..3 {
            out[k] = p[k].rem_euclid(self.lengths[k]);
        }
        out
    }
}

/// Every atom or image of an atom within `reach` of `p`, as `(atom, position,
/// distance)`, the atoms in order and each atom's images in order of their
/// lattice vector: `atoms` are positions in the cell. A row of images is taken
/// only where the sphere cuts it, a little wider than it does; the distance
/// itself then decides.
fn atoms_near(cell: &Cell, atoms: &[[f64; 3]], p: [f64; 3], reach: f64) -> Vec<(usize, [f64; 3], f64)> {
    let mut out = Vec::new();
    let r2max = reach * reach * (1.0 + 1e-9);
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

/// The atoms round a point, laid out to be compared many at a time.
struct Around {
    atoms: Vec<(usize, [f64; 3], f64)>,
    x: [Vec<f64>; 3],
    r: Vec<f64>,
}

impl Around {
    fn new(atoms: Vec<(usize, [f64; 3], f64)>) -> Around {
        let x = std::array::from_fn(|e| atoms.iter().map(|a| a.1[e]).collect());
        let r = atoms.iter().map(|a| a.2).collect();
        Around { atoms, x, r }
    }

    /// The atoms, in order, whose factor in the cell function of the atom at
    /// `xk`, `rk` from the point, may be anything but one: `mu > -a`, that is
    /// `r_j - r_k < a R_kj`, asked of the squares, so without a root or a
    /// division, and a hair generously. The factor itself is computed after.
    fn factors(&self, xk: [f64; 3], rk: f64, out: &mut Vec<u32>) {
        out.clear();
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the processor has the feature the function is compiled for.
            unsafe { self.factors_avx2(xk, rk, out) };
            return;
        }
        self.factors_body(xk, rk, out);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn factors_avx2(&self, xk: [f64; 3], rk: f64, out: &mut Vec<u32>) {
        self.factors_body(xk, rk, out);
    }

    #[inline(always)]
    fn factors_body(&self, xk: [f64; 3], rk: f64, out: &mut Vec<u32>) {
        const LANES: usize = 8;
        let a2 = STRATMANN_A * STRATMANN_A * (1.0 + 1e-9);
        let n = self.r.len();
        let test = |j: usize| {
            let (dx, dy, dz) = (self.x[0][j] - xk[0], self.x[1][j] - xk[1], self.x[2][j] - xk[2]);
            let t = (self.r[j] - rk).max(0.0);
            // <= so that the atom itself and anything as near pass.
            t * t <= a2 * (dx * dx + dy * dy + dz * dz)
        };
        let whole = n / LANES * LANES;
        let (x, y, z, r) = (&self.x[0][..n], &self.x[1][..n], &self.x[2][..n], &self.r[..n]);
        for start in (0..whole).step_by(LANES) {
            let (x, y, z, r) = (&x[start..start + LANES], &y[start..start + LANES], &z[start..start + LANES], &r[start..start + LANES]);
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
                        out.push((start + l) as u32);
                    }
                }
            }
        }
        for j in whole..n {
            if test(j) {
                out.push(j as u32);
            }
        }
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

/// What decides a point's share.
enum Contest {
    /// The owner's cell function is exactly zero there.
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
/// ([`Around::factors`]). Before, that search was most of the grids' and the
/// forces' time (`runs/e8f/hogg/forces-time.md`). The products meet the same
/// factors in the same order, so the shares keep their bits.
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
    let left: Vec<_> = near.iter().filter(|x| !cell_is_zero(&sorted, x.1, x.2)).copied().collect();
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
    let q = STRATMANN_RATIO;
    let (left, all) = match contest(cell, atoms, owner, p) {
        Contest::Lost => return 0.0,
        Contest::Whole => return 1.0,
        Contest::Between(left, all) => (left, all),
    };
    let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    let (mut mine, mut total) = (0.0, 0.0);
    let mut which = Vec::new();
    for (_, xk, rk) in &left {
        let mut pk = 1.0;
        all.factors(*xk, *rk, &mut which);
        for (_, xj, rj) in which.iter().map(|j| &all.atoms[*j as usize]) {
            if xj == xk || *rj >= q * rk {
                continue;
            }
            pk *= stratmann_s((rk - rj) / dist(*xk, *xj));
            // A factor of zero ends the product: the rest cannot change it.
            if pk == 0.0 {
                break;
            }
        }
        total += pk;
        if dist(*xk, owner) == 0.0 {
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
/// `molecular_pruned_with(.., stratmann_share)` grid, to the last bit
/// (`tests/periodic.rs`).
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
    let parts = parallel_interleaved(jobs.len(), &|idx: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        for i in idx {
            let (ia, r, wr, nt) = jobs[i];
            let (sph, sw) = &spheres[&nt];
            let c = positions[ia];
            for (d, wa) in sph.iter().zip(sw.iter()) {
                let p = [c[0] + r * d[0], c[1] + r * d[1], c[2] + r * d[2]];
                let w = share(cell, &positions, c, p);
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
/// reaches this basis is the cell's.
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
    let mut lattice = vec![[0i64; 3]];
    for i in -span(0)..=span(0) {
        for j in -span(1)..=span(1) {
            for k in -span(2)..=span(2) {
                if (i, j, k) != (0, 0, 0) {
                    lattice.push([i, j, k]);
                }
            }
        }
    }
    let mut shells = Vec::new();
    let mut cell_function = Vec::new();
    for t in lattice {
        let tv = [t[0] as f64 * cell.lengths[0], t[1] as f64 * cell.lengths[1], t[2] as f64 * cell.lengths[2]];
        for (is, sh) in basis.shells.iter().enumerate() {
            let c = [sh.centre[0] + tv[0], sh.centre[1] + tv[1], sh.centre[2] + tv[2]];
            if to_box(c) > reach[is] {
                continue;
            }
            let mut moved = sh.clone();
            moved.centre = c;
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
    let mut b = Batches::new(&bb.basis, grid);
    let mut folds = Vec::with_capacity(b.batches.len());
    for batch in b.batches.iter_mut() {
        // Each image shell's cell functions are consecutive (a cell shell's
        // components), so a slot per cell shell, in order of first sight.
        let mut slot_of: std::collections::HashMap<usize, u32> = std::collections::HashMap::new();
        let mut funcs = Vec::new();
        let mut fold = Vec::with_capacity(batch.3.len());
        for &is in &batch.3 {
            let first = bb.cell_function[bb.basis.offsets[is]];
            let size = bb.basis.shells[is].size();
            let slot = *slot_of.entry(first).or_insert_with(|| {
                let s = funcs.len() as u32;
                funcs.extend(first..first + size);
                s
            });
            fold.push(slot);
        }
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
    let q = STRATMANN_RATIO;
    let o = atoms[owner];
    let (left, all) = match contest(cell, atoms, o, p) {
        Contest::Lost | Contest::Whole => return Vec::new(),
        Contest::Between(left, all) => (left, all),
    };
    let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    // Each competing cell function and its gradient, per atom moved.
    let add = |acc: &mut Vec<(usize, [f64; 3])>, c: usize, v: [f64; 3], f: f64| {
        let slot = match acc.iter().position(|x| x.0 == c) {
            Some(i) => i,
            None => {
                acc.push((c, [0.0; 3]));
                acc.len() - 1
            }
        };
        for e in 0..3 {
            acc[slot].1[e] += f * v[e];
        }
    };
    let (mut mine, mut total) = (0.0, 0.0);
    let mut d_mine: Vec<(usize, [f64; 3])> = Vec::new();
    let mut d_total: Vec<(usize, [f64; 3])> = Vec::new();
    let mut which = Vec::new();
    for (ak, xk, rk) in &left {
        let mut pk = 1.0;
        // d ln P_k, per atom moved.
        let mut dlog: Vec<(usize, [f64; 3])> = Vec::new();
        let uk = [(p[0] - xk[0]) / rk, (p[1] - xk[1]) / rk, (p[2] - xk[2]) / rk];
        all.factors(*xk, *rk, &mut which);
        for (aj, xj, rj) in which.iter().map(|j| &all.atoms[*j as usize]) {
            if xj == xk || *rj >= q * rk {
                continue;
            }
            let rkj = dist(*xk, *xj);
            let mu = (rk - rj) / rkj;
            let s = stratmann_s(mu);
            pk *= s;
            if s == 0.0 {
                break;
            }
            let ds = stratmann_slope(mu) / s;
            if ds == 0.0 {
                continue;
            }
            let uj = [(p[0] - xj[0]) / rj, (p[1] - xj[1]) / rj, (p[2] - xj[2]) / rj];
            let e = [(xk[0] - xj[0]) / rkj, (xk[1] - xj[1]) / rkj, (xk[2] - xj[2]) / rkj];
            // d mu = (d r_k - d r_j - mu d R) / R, term by term over who moves.
            let f = ds / rkj;
            let neg = |v: [f64; 3]| [-v[0], -v[1], -v[2]];
            add(&mut dlog, owner, uk, f);
            add(&mut dlog, *ak, neg(uk), f);
            add(&mut dlog, owner, neg(uj), f);
            add(&mut dlog, *aj, uj, f);
            add(&mut dlog, *ak, neg(e), f * mu);
            add(&mut dlog, *aj, e, f * mu);
        }
        if pk == 0.0 {
            continue;
        }
        total += pk;
        for (c, v) in &dlog {
            add(&mut d_total, *c, *v, pk);
        }
        if dist(*xk, o) == 0.0 {
            mine = pk;
            for (c, v) in &dlog {
                add(&mut d_mine, *c, *v, pk);
            }
        }
    }
    if total == 0.0 {
        return Vec::new();
    }
    // d (P / T) = dP / T - P dT / T^2.
    let mut out: Vec<(usize, [f64; 3])> = Vec::new();
    for (c, v) in &d_mine {
        add(&mut out, *c, *v, 1.0 / total);
    }
    for (c, v) in &d_total {
        add(&mut out, *c, *v, -mine / (total * total));
    }
    out
}

/// [`share_gradient`] by central differences of [`share`], as the cluster's
/// `grid::becke_share_gradient`: six shares per competing atom. The reference
/// the analytic gradient is checked against (`tests/periodic.rs`).
pub fn share_gradient_by_differences(cell: &Cell, atoms: &[[f64; 3]], owner: usize, p: [f64; 3]) -> Vec<(usize, [f64; 3])> {
    let q = STRATMANN_RATIO;
    let r_min = atoms
        .iter()
        .map(|x| {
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
        })
        .fold(f64::INFINITY, f64::min);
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
    let mut fowner = vec![0usize; basis.size];
    for (is, sh) in basis.shells.iter().enumerate() {
        for k in 0..sh.size() {
            fowner[basis.offsets[is] + k] = owner[is];
        }
    }
    let positions: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(a.0)).collect();
    let sg = |own: usize, pt: [f64; 3]| share_gradient(cell, &positions, own, pt);
    super::super::gradient::xc_gradient_on(images, batches, g, atoms.len(), &fowner, f, da, db, cutoff, &sg)
}
