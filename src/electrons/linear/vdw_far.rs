//! The far part of the box's non-local double sum, through the reciprocal lattice
//! (`runs/e8f/hogg/children/dispersion.md`).
//!
//! Summed pair by pair to 30 bohr, eight waters are 80,000 rows of six million
//! columns, and all but a thirtieth of the pairs are further apart than the kernel
//! needs a grid as fine as theirs to be seen on. So the kernel is cut in two by a
//! smooth step in the distance ([`super::super::vdw::Fade`]): `phi = F phi + (1 - F) phi`.
//! The first ends a few bohr out and is summed as before. The second is smooth
//! everywhere, and that is what a few waves can carry:
//!
//! - **by `q`**: `(1 - F) phi(q r, q' r)` is a smooth function of `ln q` and `ln q'`, so it
//!   is its values at a few nodes of each, interpolated (Chebyshev's, over the `q`
//!   the density has). A point is then a charge on each node's own lattice;
//! - **by place**: for a pair of nodes the kernel is a function of the distance
//!   alone, and its sum over a periodic set of charges is a product at each wave of the
//!   reciprocal lattice, up to the `k` the step's width asks for.
//!
//! The charges are put on a regular mesh by a Kaiser-Bessel window whose own
//! transform is divided out again, and the potentials read off it the same way.
//! Roman-Perez and Soler's (2009) is the same factoring of the whole kernel on a
//! plane-wave grid; here the near part, which that has to soften, stays exact, and
//! the points are the atoms' own.
//!
//! The sum is the one it replaces, the end at the cutoff included, to what the
//! nodes, the waves and the window leave: [`FarSpec`] says how many of each.

use super::super::scf::parallel_interleaved;
use super::super::linalg::{eigh, Matrix};
use super::super::vdw::{own, Fade, KernelTable, OwnPoint, OwnRow, RowPoint, RowSums, OWN_REACH};
use super::periodic::Cell;
use std::f64::consts::PI;

/// How finely the far part is made.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FarSpec {
    /// Where the step begins and ends, bohr: pairs nearer than the first are all
    /// summed directly, further than the second none.
    pub from: f64,
    pub to: f64,
    /// Nodes in `ln q`, for the kernel and for [`Own`]'s `psi`, which costs one number a
    /// node where the kernel costs a row of them. Only as many combinations of them as
    /// say anything are carried through the waves.
    pub nodes: usize,
    pub own_nodes: usize,
    /// The largest wave number, per bohr.
    pub k_max: f64,
    /// Mesh points under the window along an axis, and the mesh's fineness against
    /// the coarsest that holds the waves.
    pub window: usize,
    pub finer: f64,
    /// Where the sum ends and the asymptote's spread takes over, bohr.
    pub cutoff: f64,
}

impl Default for FarSpec {
    fn default() -> FarSpec {
        FarSpec { from: 1.0, to: 8.0, nodes: 60, own_nodes: 40, k_max: 6.0, window: 10, finer: 1.5, cutoff: 60.0 }
    }
}

impl FarSpec {
    /// The step between the parts, its waves ended where the mesh's are.
    pub fn fade(&self) -> Fade {
        Fade::new(self.from, self.to, 0.5 * self.k_max * (self.to - self.from))
    }
}

/// `I0(x)`, and `I1(x) / x`, by their series.
fn bessel(x: f64) -> (f64, f64) {
    let y = 0.25 * x * x;
    let (mut a, mut b, mut term, mut k) = (1.0, 0.5, 1.0, 1.0);
    loop {
        term *= y / (k * k);
        a += term;
        b += 0.5 * term / (k + 1.0);
        if term < 1e-17 * a {
            return (a, b);
        }
        k += 1.0;
    }
}

/// The mesh along one side: its points, its waves, and what the window does to each.
struct Axis {
    edge: f64,
    mesh: usize,
    /// Waves `-most ..= most`.
    most: usize,
    /// One over the window's transform at wave `0 ..= most`.
    undo: Vec<f64>,
    /// `cos` and `sin` of `2 pi j / mesh`.
    turn: Vec<(f64, f64)>,
}

impl Axis {
    /// `edge` is what a place along the side is measured against ([`Cell::upright`]) and `side` how long it is.
    fn new(edge: f64, side: f64, spec: &FarSpec) -> Axis {
        let most = (spec.k_max * side / (2.0 * PI)) as usize;
        let mesh = ((2.0 * spec.finer * (most + 1) as f64).ceil() as usize).max(spec.window);
        let beta = steepness(spec);
        let top = bessel(beta).0;
        let undo = (0..=most).map(|k| {
            // The window over z = x / (half its width), against the wave's turn there.
            let turn = PI * spec.window as f64 * k as f64 / mesh as f64;
            let s = (beta * beta - turn * turn).max(1e-300).sqrt();
            1.0 / (spec.window as f64 * s.sinh() / (s * top))
        }).collect();
        Axis { edge, mesh, most, undo, turn: (0..mesh).map(|j| { let a = 2.0 * PI * j as f64 / mesh as f64; (a.cos(), a.sin()) }).collect() }
    }

    /// The first mesh point under the window about `x`, the window at each, and
    /// its slope there.
    fn under(&self, x: f64, spec: &FarSpec, value: &mut [f64], slope: &mut [f64]) -> usize {
        let (beta, half) = (steepness(spec), 0.5 * spec.window as f64);
        let top = bessel(beta).0;
        let at = x / self.edge * self.mesh as f64;
        let first = (at - half).ceil();
        for (i, (v, s)) in value.iter_mut().zip(slope).enumerate() {
            let z = (at - first - i as f64) / half;
            let (a, b) = bessel(beta * (1.0 - z * z).max(0.0).sqrt());
            *v = a / top;
            *s = -beta * beta * z * b / top * self.mesh as f64 / (self.edge * half);
        }
        (first as i64).rem_euclid(self.mesh as i64) as usize
    }
}

/// The window's own parameter: as steep as leaves the mesh's first image of the
/// largest wave outside its main lobe.
fn steepness(spec: &FarSpec) -> f64 {
    PI * spec.window as f64 * (1.0 - 0.5 / spec.finer) * 0.98
}

/// Chebyshev's nodes over `ln q`, and what each is worth at a point.
struct Nodes {
    from: f64,
    to: f64,
    x: Vec<f64>,
}

impl Nodes {
    fn new(q: impl Iterator<Item = f64>, n: usize) -> Nodes {
        let (from, to) = q.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), q| (a.min(q.ln()), b.max(q.ln())));
        Nodes { from, to: to.max(from + 1e-6), x: (0..n).map(|i| ((i as f64 + 0.5) * PI / n as f64).cos()).collect() }
    }

    fn q(&self, i: usize) -> f64 {
        (0.5 * (self.from + self.to) + 0.5 * (self.to - self.from) * self.x[i]).exp()
    }

    /// Combinations of nodes, `turn`, as sums of Chebyshev's polynomials: what
    /// [`Nodes::along`] reads.
    fn as_polynomials(&self, turn: &[f64]) -> Vec<f64> {
        let n = self.x.len();
        let mut each = vec![0.0; n * n];
        for (i, x) in self.x.iter().enumerate() {
            for (k, t) in polynomials(*x, n).0.into_iter().enumerate() {
                each[k * n + i] = t * if k == 0 { 1.0 } else { 2.0 } / n as f64;
            }
        }
        turn.chunks(n).flat_map(|row| times(&each, row)).collect()
    }

    /// What `q` is to each of the combinations `by` ([`Nodes::as_polynomials`]), and
    /// its slope in `q`.
    fn along(&self, q: f64, by: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let y = (2.0 * q.ln() - self.from - self.to) / (self.to - self.from);
        let (t, mut d) = polynomials(y, self.x.len());
        let scale = 2.0 / ((self.to - self.from) * q);
        d.iter_mut().for_each(|d| *d *= scale);
        (times(by, &t), times(by, &d))
    }
}

/// Chebyshev's first `n` polynomials at `y`, and their slopes.
fn polynomials(y: f64, n: usize) -> (Vec<f64>, Vec<f64>) {
    let (mut t, mut d) = (vec![1.0; n], vec![0.0; n]);
    for k in 1..n {
        let before = if k > 1 { (t[k - 2], d[k - 2]) } else { (y, 1.0) };
        t[k] = 2.0 * y * t[k - 1] - before.0;
        d[k] = 2.0 * t[k - 1] + 2.0 * y * d[k - 1] - before.1;
    }
    (t, d)
}

/// Where a point is under the windows: along x, y and z the first mesh point, the
/// window at each and its slope.
struct Placed {
    first: [usize; 3],
    window: Vec<f64>,
}

/// A cell's mesh and its waves.
struct Mesh<'a> {
    spec: &'a FarSpec,
    axes: [Axis; 3],
    /// Every `k^2` there is, in order.
    lengths: Vec<f64>,
    cell: Cell,
}

impl<'a> Mesh<'a> {
    fn new(cell: &Cell, spec: &'a FarSpec) -> Mesh<'a> {
        let sides = cell.sides();
        let mut mesh = Mesh { spec, axes: std::array::from_fn(|k| Axis::new(cell.lengths[k], sides[k], spec)), lengths: Vec::new(), cell: *cell };
        let [kx, ky, kz] = [0, 1, 2].map(|e| mesh.axes[e].most as i64);
        let mut lengths = Vec::new();
        // Waves that differ by signs alone are as long only where the corners are square.
        let least = |k: i64| if cell.is_square() { 0 } else { -k };
        for a in least(kx)..=kx {
            for b in least(ky)..=ky {
                lengths.extend((0..=kz).map(|c| mesh.length(a, b, c)).filter(|k| *k <= spec.k_max * spec.k_max));
            }
        }
        lengths.sort_by(f64::total_cmp);
        lengths.dedup_by(|a, b| (*a - *b).abs() <= 1e-10 * a.abs());
        mesh.lengths = lengths;
        mesh
    }

    /// `k^2` of a wave.
    fn length(&self, a: i64, b: i64, c: i64) -> f64 {
        if !self.cell.is_square() {
            return self.cell.wave_of([a, b, c]).iter().map(|k| k * k).sum();
        }
        [a, b, c].iter().zip(&self.axes).map(|(m, x)| (*m as f64 * 2.0 * PI / x.edge).powi(2)).sum()
    }

    fn place(&self, r: [f64; 3]) -> Placed {
        let (w, r) = (self.spec.window, self.cell.upright(r));
        let mut p = Placed { first: [0; 3], window: vec![0.0; 6 * w] };
        for (k, axis) in self.axes.iter().enumerate() {
            let (v, s) = p.window[2 * k * w..2 * (k + 1) * w].split_at_mut(w);
            p.first[k] = axis.under(r[k], self.spec, v, s);
        }
        p
    }

    /// The potentials, `n` to a mesh point, of `charges`, `m` to a point of `placed`:
    /// at each wave `kernel`, a matrix `n x m` for each of [`Mesh::lengths`], times theirs.
    fn potentials(&self, placed: &[Placed], charges: &[f64], m: usize, kernel: &[f64], n: usize) -> Vec<f64> {
        let (axes, w) = (&self.axes, self.spec.window);
        let [mx, my, mz] = [0, 1, 2].map(|e| axes[e].mesh);
        let [kx, ky, kz] = [0, 1, 2].map(|e| axes[e].most);
        // The points whose window begins on each plane of the mesh.
        let mut begin: Vec<Vec<u32>> = vec![Vec::new(); mx];
        for (i, p) in placed.iter().enumerate() {
            begin[p.first[0]].push(i as u32);
        }
        // Plane by plane: the charges put on it, and its waves along z (the half that are
        // enough of a real mesh) and y.
        let (tall, wide) = (kz + 1, 2 * ky + 1);
        let planes = in_runs(mx, &|x| {
            let mut plane = vec![0.0; my * mz * m];
            let mut charge = vec![0.0; m];
            for back in 0..w {
                for &i in &begin[(x + mx - back) % mx] {
                    let p = &placed[i as usize];
                    for (c, v) in charge.iter_mut().zip(&charges[i as usize * m..]) {
                        *c = v * p.window[back];
                    }
                    put(&mut plane, (my, mz), (p.first[1], p.first[2]), &p.window[2 * w..3 * w], &p.window[4 * w..5 * w], &charge);
                }
            }
            let mut half = vec![0.0; my * tall * 2 * m];
            for y in 0..my {
                for k in 0..tall {
                    let (re, im) = half[(y * tall + k) * 2 * m..][..2 * m].split_at_mut(m);
                    for z in 0..mz {
                        let (c, s) = axes[2].turn[k * z % mz];
                        add(re, &plane[(y * mz + z) * m..][..m], c);
                        add(im, &plane[(y * mz + z) * m..][..m], -s);
                    }
                }
            }
            let mut out = vec![0.0; wide * tall * 2 * m];
            for (at, k) in wave(ky).enumerate() {
                for y in 0..my {
                    let (c, s) = turned(&axes[1], k, y);
                    for kz in 0..tall {
                        rotate(&mut out[(at * tall + kz) * 2 * m..][..2 * m], &half[(y * tall + kz) * 2 * m..][..2 * m], c, -s);
                    }
                }
            }
            out
        });
        // Each column of waves: along x, times the kernel, and back.
        let most = self.spec.k_max * self.spec.k_max;
        let columns = in_runs(wide * tall, &|at| {
            let (b, c) = ((at / tall) as i64 - ky as i64, at % tall);
            let mut back = vec![0.0; mx * 2 * n];
            let undo = axes[1].undo[b.unsigned_abs() as usize] * axes[2].undo[c];
            // The waves of z below nothing are the others' conjugates.
            let twice = if c == 0 { 1.0 } else { 2.0 };
            for a in wave(kx) {
                let k2 = self.length(a, b, c as i64);
                if k2 > most {
                    continue;
                }
                let mut there = vec![0.0; 2 * m];
                for (x, plane) in planes.iter().enumerate() {
                    let (co, si) = turned(&axes[0], a, x);
                    rotate(&mut there, &plane[at * 2 * m..][..2 * m], co, -si);
                }
                let which = self.lengths.partition_point(|l| *l < k2 * (1.0 - 1e-9));
                let g = &kernel[which * n * m..][..n * m];
                let scale = twice * (undo * axes[0].undo[a.unsigned_abs() as usize]).powi(2);
                let mut felt = vec![0.0; 2 * n];
                for i in 0..n {
                    for j in 0..m {
                        felt[i] += g[i * m + j] * there[j] * scale;
                        felt[n + i] += g[i * m + j] * there[m + j] * scale;
                    }
                }
                for x in 0..mx {
                    let (co, si) = turned(&axes[0], a, x);
                    rotate(&mut back[x * 2 * n..][..2 * n], &felt, co, si);
                }
            }
            back
        });
        in_runs(mx, &|x| {
            let mut half = vec![0.0; my * tall * 2 * n];
            for (at, k) in wave(ky).enumerate() {
                for y in 0..my {
                    let (c, s) = turned(&axes[1], k, y);
                    for kz in 0..tall {
                        rotate(&mut half[(y * tall + kz) * 2 * n..][..2 * n], &columns[at * tall + kz][x * 2 * n..][..2 * n], c, s);
                    }
                }
            }
            let mut plane = vec![0.0; my * mz * n];
            for y in 0..my {
                for z in 0..mz {
                    let to = &mut plane[(y * mz + z) * n..][..n];
                    for k in 0..tall {
                        let (c, s) = axes[2].turn[k * z % mz];
                        let from = &half[(y * tall + k) * 2 * n..][..2 * n];
                        add(to, &from[..n], c);
                        add(to, &from[n..], -s);
                    }
                }
            }
            plane
        }).concat()
    }

    /// The potentials at a point, and where `with_c` their slopes along x, y and z after
    /// them.
    fn at(&self, p: &Placed, mesh: &[f64], n: usize, with_c: bool) -> Vec<f64> {
        let w = self.spec.window;
        let [mx, my, mz] = [0, 1, 2].map(|e| self.axes[e].mesh);
        let win = |k: usize| &p.window[k * w..(k + 1) * w];
        let mut sums = vec![0.0; 4 * n];
        for a in 0..w {
            let plane = &mesh[(p.first[0] + a) % mx * my * mz * n..][..my * mz * n];
            take(&mut sums, plane, (my, mz), (p.first[1], p.first[2]), [win(0)[a], win(1)[a]], [win(2), win(3), win(4), win(5)], with_c);
        }
        if with_c && !self.cell.is_square() {
            for i in 0..n {
                let slope = self.cell.leaned([1, 2, 3].map(|e| sums[e * n + i]));
                (0..3).for_each(|e| sums[(e + 1) * n + i] = slope[e]);
            }
        }
        sums
    }

    /// The radii the kernels' waves are made from, the step's beginning to `end`, and
    /// at each `4 pi / volume (1 - F) r^2` with its weight.
    fn radii(&self, fade: &Fade, end: f64) -> Vec<(f64, f64)> {
        let (x, wx) = super::super::grid::gauss_legendre(24);
        let stretches = (end - fade.from).max(1.0).ceil() as usize;
        let long = (end - fade.from) / stretches as f64;
        (0..stretches).flat_map(|s| x.iter().zip(&wx).map(move |(x, w)| (fade.from + long * (s as f64 + 0.5 * (1.0 + x)), 0.5 * long * w)).collect::<Vec<_>>()).map(|(r, w)| (r, w * r * r * (1.0 - fade.at(r).0) * 4.0 * PI / self.cell.volume())).collect()
    }

    /// The waves of functions of the distance, `m` of them given at each of `radii`, one
    /// after another: `m` at each of [`Mesh::lengths`].
    fn waves_of(&self, radii: &[(f64, f64)], given: &[f64], m: usize) -> Vec<f64> {
        in_runs(self.lengths.len(), &|k| {
            let k = self.lengths[k].sqrt();
            let mut out = vec![0.0; m];
            for ((r, w), of) in radii.iter().zip(given.chunks(m)) {
                add(&mut out, of, w * if k > 0.0 { (k * r).sin() / (k * r) } else { 1.0 });
            }
            out
        }).concat()
    }
}

/// The combinations of nodes that `rows`, each `n` long and with its weight, have
/// anything along: an orthonormal set of them, one after another, and how many.
fn combinations<'a>(rows: impl Iterator<Item = (&'a [f64], f64)>, n: usize) -> (Vec<f64>, usize) {
    let mut square = Matrix::zeros(n);
    for (row, w) in rows {
        for i in 0..n {
            add(&mut square.a[i * n..][..n], row, w * w * row[i]);
        }
    }
    let (values, vectors) = eigh(&square);
    let most = values.iter().fold(0.0f64, |a, b| a.max(*b));
    // Squares, so round-off is at 1e-8 of the largest row and what is below adds nothing.
    let kept: Vec<usize> = (0..n).rev().filter(|&i| values[i] > 1e-17 * most).collect();
    let out = kept.iter().flat_map(|&k| (0..n).map(|i| vectors.a[i * n + k]).collect::<Vec<_>>()).collect();
    (out, kept.len())
}

/// `by`, `m` rows of `n`, times `v`.
fn times(by: &[f64], v: &[f64]) -> Vec<f64> {
    by.chunks(v.len()).map(|row| dot(row, v)).collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The far part of every row: over `points`, kept points of `cell`, and
/// their images to the spec's cutoff. As [`RowSums`]; `c` only when `with_c`.
pub fn far_rows(points: &[RowPoint], cell: &Cell, fade: &Fade, table: &KernelTable, spec: &FarSpec, with_c: bool) -> Vec<RowSums> {
    let n = spec.nodes;
    let mesh = Mesh::new(cell, spec);
    let nodes = Nodes::new(points.iter().map(|p| p.q), n);
    // The kernel between nodes at each distance, and the few combinations of nodes it
    // is of.
    let radii = mesh.radii(fade, spec.cutoff);
    let full = in_runs(radii.len(), &|at| {
        let r = radii[at].0;
        let mut of = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..=i {
                let v = table.phi_continued(nodes.q(i) * r, nodes.q(j) * r);
                (of[i * n + j], of[j * n + i]) = (v, v);
            }
        }
        of
    });
    let (turn, few) = combinations(full.iter().zip(&radii).flat_map(|(of, (_, w))| of.chunks(n).map(move |row| (row, *w))), n);
    let given = in_runs(radii.len(), &|at| {
        let half: Vec<f64> = full[at].chunks(n).flat_map(|row| times(&turn, row)).collect();
        // `half` is `n x few`; its columns against each combination.
        (0..few * few).map(|at| (0..n).map(|i| turn[at / few * n + i] * half[i * few + at % few]).sum()).collect::<Vec<f64>>()
    }).concat();
    let kernel = mesh.waves_of(&radii, &given, few * few);
    let turn = nodes.as_polynomials(&turn);
    let placed = in_runs(points.len(), &|i| mesh.place(points[i].r));
    let worth = in_runs(points.len(), &|i| nodes.along(points[i].q, &turn));
    let charges: Vec<f64> = points.iter().zip(&worth).flat_map(|(p, (v, _))| v.iter().map(move |v| v * p.wn)).collect();
    let felt = mesh.potentials(&placed, &charges, few, &kernel, few);
    in_runs(points.len(), &|i| {
        let sums = mesh.at(&placed[i], &felt, few, with_c);
        let (value, slope) = &worth[i];
        let along = |e: usize| if with_c { dot(&sums[(e + 1) * few..(e + 2) * few], value) } else { 0.0 };
        RowSums { a: dot(&sums[..few], value), b: dot(&sums[..few], slope), c: [along(0), along(1), along(2)] }
    })
}

/// The far part of every row of [`Own`]'s sums, `points` of `cell` with
/// their weights `w`, over them and their images as far as each term goes: `psi` ends
/// of itself, so there is no cutoff in it. `psi(q r)` is a function of one point's `q` and
/// the distance, so one side of each sum is a single charge: the weights, felt at every
/// node, for `s`; every node's `w n^2`, felt as one, for `t`. What is interpolated is
/// `q^6 psi`: a term is `n^2` times `psi`, `n^2` is a hundred thousand in a core, and at most
/// some `q^6`, so that an error is as large in one point's term as in another's.
pub fn far_own_rows(points: &[OwnPoint], w: &[f64], cell: &Cell, fade: &Fade, spec: &FarSpec, with_c: bool) -> Vec<OwnRow> {
    // Where `psi` has ended before the step begins there is no far part.
    let has = |p: &OwnPoint| p.n2 > 0.0 && p.q * fade.from < OWN_REACH;
    if !points.iter().any(has) {
        return vec![OwnRow::default(); points.len()];
    }
    let n = spec.own_nodes;
    let mesh = Mesh::new(cell, spec);
    let nodes = Nodes::new(points.iter().filter(|p| has(p)).map(|p| p.q), n);
    let radii = mesh.radii(fade, (OWN_REACH / nodes.from.exp()).max(fade.to));
    let full: Vec<Vec<f64>> = radii.iter().map(|(r, _)| (0..n).map(|i| nodes.q(i)).map(|q| if q * r < OWN_REACH { q.powi(6) * own().at(q * r).0 } else { 0.0 }).collect()).collect();
    let (turn, few) = combinations(full.iter().zip(&radii).map(|(of, (_, w))| (&of[..], *w)), n);
    let given: Vec<f64> = full.iter().flat_map(|row| times(&turn, row)).collect();
    let kernel = mesh.waves_of(&radii, &given, few);
    let turn = nodes.as_polynomials(&turn);
    let placed = in_runs(points.len(), &|i| mesh.place(points[i].r));
    let worth = in_runs(points.len(), &|i| {
        if !has(&points[i]) {
            return (vec![0.0; few], vec![0.0; few]);
        }
        let q = points[i].q;
        let (mut value, mut slope) = nodes.along(q, &turn);
        for (v, d) in value.iter_mut().zip(&mut slope) {
            *v /= q.powi(6);
            *d = *d / q.powi(6) - 6.0 * *v / q;
        }
        (value, slope)
    });
    let felt = mesh.potentials(&placed, w, 1, &kernel, few);
    let seen = with_c.then(|| {
        let charges: Vec<f64> = points.iter().zip(w).zip(&worth).flat_map(|((p, w), (v, _))| v.iter().map(move |v| v * w * p.n2)).collect();
        mesh.potentials(&placed, &charges, few, &kernel, 1)
    });
    in_runs(points.len(), &|i| {
        let (value, slope) = &worth[i];
        let mut row = OwnRow::default();
        if has(&points[i]) {
            let sums = mesh.at(&placed[i], &felt, few, with_c);
            (row.s, row.s1) = (dot(&sums[..few], value), dot(&sums[..few], slope));
            if with_c {
                row.c = std::array::from_fn(|e| points[i].n2 * dot(&sums[(e + 1) * few..(e + 2) * few], value));
            }
        }
        if let Some(seen) = &seen {
            let sums = mesh.at(&placed[i], seen, 1, true);
            row.t = sums[0];
            row.c.iter_mut().zip(&sums[1..]).for_each(|(c, s)| *c += s);
        }
        row
    })
}

/// The waves `-most ..= most`.
fn wave(most: usize) -> impl Iterator<Item = i64> + Clone {
    -(most as i64)..=most as i64
}

fn turned(axis: &Axis, k: i64, x: usize) -> (f64, f64) {
    axis.turn[(k * x as i64).rem_euclid(axis.mesh as i64) as usize]
}

#[inline(always)]
fn add(to: &mut [f64], from: &[f64], by: f64) {
    for (t, f) in to.iter_mut().zip(from) {
        *t += f * by;
    }
}

/// `to += from (c + i s)`, each the real parts and then the imaginary.
#[inline(always)]
fn rotate(to: &mut [f64], from: &[f64], c: f64, s: f64) {
    let n = to.len() / 2;
    let (tr, ti) = to.split_at_mut(n);
    let (fr, fi) = from.split_at(n);
    for i in 0..n {
        tr[i] += fr[i] * c - fi[i] * s;
        ti[i] += fr[i] * s + fi[i] * c;
    }
}

/// `charge` on a plane, under the windows `wy` and `wz` from `first` on.
fn put(plane: &mut [f64], (my, mz): (usize, usize), first: (usize, usize), wy: &[f64], wz: &[f64], charge: &[f64]) {
    let n = charge.len();
    for (b, vy) in wy.iter().enumerate() {
        let row = &mut plane[(first.0 + b) % my * mz * n..][..mz * n];
        for (c, vz) in wz.iter().enumerate() {
            add(&mut row[(first.1 + c) % mz * n..][..n], charge, vy * vz);
        }
    }
}

/// What a plane is under the windows, into `sums`: the value, and the slopes along
/// x, y and z where `with_c`.
fn take(sums: &mut [f64], plane: &[f64], (my, mz): (usize, usize), first: (usize, usize), [vx, sx]: [f64; 2], [wy, sy, wz, sz]: [&[f64]; 4], with_c: bool) {
    let n = sums.len() / 4;
    let (value, slopes) = sums.split_at_mut(n);
    let (along_x, rest) = slopes.split_at_mut(n);
    let (along_y, along_z) = rest.split_at_mut(n);
    for b in 0..wy.len() {
        let row = &plane[(first.0 + b) % my * mz * n..][..mz * n];
        for c in 0..wz.len() {
            let from = &row[(first.1 + c) % mz * n..][..n];
            let v = wy[b] * wz[c];
            add(value, from, vx * v);
            if with_c {
                add(along_x, from, sx * v);
                add(along_y, from, vx * sy[b] * wz[c]);
                add(along_z, from, vx * wy[b] * sz[c]);
            }
        }
    }
}

/// `job` of every one of `0..len`, in order.
fn in_runs<T: Send>(len: usize, job: &(dyn Fn(usize) -> T + Sync)) -> Vec<T> {
    let mut out: Vec<Option<T>> = (0..len).map(|_| None).collect();
    for (i, x) in parallel_interleaved(len, &|it: &mut dyn Iterator<Item = usize>| it.map(|i| (i, job(i))).collect::<Vec<_>>()).into_iter().flatten() {
        out[i] = Some(x);
    }
    out.into_iter().map(|x| x.expect("every one was done")).collect()
}
