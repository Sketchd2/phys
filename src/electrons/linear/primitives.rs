//! The one-electron integrals of a periodic box, over the *distinct* primitive
//! Gaussians of its basis: overlap, kinetic energy, the screened attraction to
//! every image of every nucleus, and their gradient.
//!
//! The engine's basis uses each primitive several times. An atom's orbitals
//! and their responses are contractions of one set of exponents, and the
//! outer ones stand by themselves besides: the outermost `s` of an oxygen is
//! in three shells. Taken shell pair by shell pair, a product of two of those
//! had its nuclei summed nine times over. Here a matrix is made between
//! primitives and contracted once, and a gradient's density is taken to the
//! primitives once (`C D C^T`), so each product of two Gaussians is met once
//! (`runs/e8f/hogg/children/one-electron.md` has what that was worth).
//!
//! **Two ways to the same sum.** What a product of exponent `p` about `P` needs of
//! the nuclei is one table, `sum_C Z_C (R_tuv(p, P - C) - f R_tuv(p', P - C))` over
//! every image `C` in reach (`integrals::nuclear_screened_block`). The sum is
//! periodic in `P`, so it is as exactly a sum over reciprocal vectors,
//!
//! `(p / 2 pi) (pi / p)^(3/2) / Omega  sum_G 4 pi / G^2 (1 - exp(-G^2 / 4 w^2)) exp(-G^2 / 4 p) sum_C Z_C e^{iG.(P - C)}`
//!
//! with `pi / w^2` for the factor at `G = 0`, and derivatives by `P`. The nuclei
//! in reach of a diffuse product are hundreds and grow as the density of
//! the liquid; the vectors `exp(-G^2 / 4 p)` leaves are as few as the product is
//! diffuse. Which is shorter is counted for each `p` ([`Lattice::shorter`]) in
//! multiplications, from the box and the exponents alone. Both are carried to
//! where what is left out is below a stated bound, so the choice moves no
//! digit that counts (tested).
use super::super::basis::{component_scale, components, Basis};
use super::super::boys::{boys_lanes, LANES};
use super::super::integrals::{screened_reach_to, PULL_TAIL};
use super::super::linalg::Matrix;
use super::super::scf::parallel_interleaved;
use super::periodic::{of_parts, Cell, Part};
use std::sync::OnceLock;

/// A product of two primitives whose overlap has fallen by `exp(-36)` is no
/// product (`periodic::reach`'s rule). High orders bring back powers of the
/// distance: with f functions of exponent 1.1 it loses 1.3e-11 of a kinetic
/// element and 2.4e-11 Ha/bohr of a gradient (`tests`), as the shell-by-shell
/// sums it replaced did.
const NO_OVERLAP: f64 = 36.0;

/// What of a product's attraction to all the nuclei the reciprocal sum may
/// leave out, hartree (a bohr). A box of eight waters has some hundred thousand
/// products, so all of them together stay below 1e-10.
const WAVES_TAIL: f64 = 1e-15;

/// The highest order of table the reciprocal sum is compiled for; above it the
/// nuclei are summed.
const MOST_ORDER: usize = 12;

type Lane = [f64; LANES];

/// The `(t, u, v)` with `t + u + v <= order`, by their sum: a table of lower
/// order is the beginning of a higher one.
struct Orders {
    cells: Vec<[usize; 3]>,
    /// For each, where its neighbour one up along each axis is.
    up: Vec<[usize; 3]>,
    /// For a table of each order, the recursion's steps in place:
    /// `r[to] = d[axis] r[one] + lower r[two]`, and before each level its seed.
    steps: Vec<Vec<Step>>,
}

struct Step {
    to: usize,
    axis: usize,
    one: usize,
    /// Zero where there is no such term.
    lower: f64,
    two: usize,
}

/// Where `(t, u, v)` is in [`Orders`].
#[inline(always)]
fn place(t: usize, u: usize, v: usize) -> usize {
    let (r, n) = (u + v, t + u + v);
    n * (n + 1) * (n + 2) / 6 + r * (r + 1) / 2 + v
}

/// How many entries a table of this order has.
#[inline(always)]
fn entries(order: usize) -> usize {
    (order + 1) * (order + 2) * (order + 3) / 6
}

/// No shell pair in the engine asks for a table of higher order (two `l = 6`
/// and a gradient would).
const TABLED_ORDERS: usize = 14;

fn orders() -> &'static Orders {
    static ORDERS: OnceLock<Orders> = OnceLock::new();
    ORDERS.get_or_init(|| {
        let mut cells = Vec::new();
        for n in 0..=TABLED_ORDERS {
            for t in (0..=n).rev() {
                for u in (0..=n - t).rev() {
                    debug_assert_eq!(place(t, u, n - t - u), cells.len());
                    cells.push([t, u, n - t - u]);
                }
            }
        }
        let up = cells.iter().map(|c| std::array::from_fn(|e| { let mut c = *c; c[e] += 1; place(c[0], c[1], c[2]) })).collect();
        // Level n's entries of sum N from level n + 1's of N - 1 and N - 2, the
        // highest first, so that one array serves every level.
        let steps = (0..=TABLED_ORDERS).map(|order| {
            let mut out = Vec::new();
            for level in (0..order).rev() {
                for to in (1..entries(order - level)).rev() {
                    let c = cells[to];
                    // Down along the axis with the least to go, whose second
                    // term is most often nothing.
                    let axis = (0..3).filter(|&e| c[e] > 0).min_by_key(|&e| c[e]).expect("not the first entry");
                    let (mut one, mut two) = (c, c);
                    one[axis] -= 1;
                    let lower = one[axis] as f64;
                    two[axis] = two[axis].saturating_sub(2);
                    out.push(Step { to, axis, one: place(one[0], one[1], one[2]), lower, two: if lower > 0.0 { place(two[0], two[1], two[2]) } else { 0 } });
                }
            }
            out
        }).collect();
        Orders { cells, up, steps }
    })
}

/// One primitive shell of a site.
struct Primitive {
    l: usize,
    exponent: f64,
    /// Its first function among the site's primitives'.
    at: usize,
    /// The largest coefficient any contraction gives it.
    most: f64,
}

/// Everything on one centre: the distinct primitives, and the shells made of
/// them.
struct Site {
    centre: [f64; 3],
    primitives: Vec<Primitive>,
    /// How many functions its primitives have.
    size: usize,
    /// `(shell, its first function here, [(primitive, coefficient)])`.
    shells: Vec<(usize, usize, Vec<(usize, f64)>)>,
    /// How many functions its shells have.
    contracted: usize,
}

fn sites(basis: &Basis) -> Vec<Site> {
    let mut out: Vec<Site> = Vec::new();
    for (is, s) in basis.shells.iter().enumerate() {
        let site = match out.iter_mut().position(|x| x.centre.map(f64::to_bits) == s.centre.map(f64::to_bits)) {
            Some(i) => &mut out[i],
            None => {
                out.push(Site { centre: s.centre, primitives: Vec::new(), size: 0, shells: Vec::new(), contracted: 0 });
                out.last_mut().expect("just added")
            }
        };
        let mut of = Vec::new();
        for (a, c) in s.exponents.iter().zip(&s.coefficients) {
            let k = site.primitives.iter().position(|p| p.l == s.l && p.exponent.to_bits() == a.to_bits()).unwrap_or_else(|| {
                site.primitives.push(Primitive { l: s.l, exponent: *a, at: site.size, most: 0.0 });
                site.size += s.size();
                site.primitives.len() - 1
            });
            site.primitives[k].most = site.primitives[k].most.max(c.abs());
            of.push((k, *c));
        }
        site.shells.push((is, site.contracted, of));
        site.contracted += s.size();
    }
    out
}

impl Site {
    /// `C^T M` for `m` of `cols` columns whose rows are this site's contracted
    /// functions (`forward`), or `C M` with its primitives' for rows.
    fn contract(&self, basis: &Basis, m: &[f64], cols: usize, forward: bool) -> Vec<f64> {
        let mut out = vec![0.0; cols * if forward { self.size } else { self.contracted }];
        for (is, first, of) in &self.shells {
            let l = basis.shells[*is].l;
            for (k, c3) in components(l).into_iter().enumerate() {
                let scale = component_scale(l, c3);
                for (ip, c) in of {
                    let (f, p) = (first + k, self.primitives[*ip].at + k);
                    let (from, to) = if forward { (f, p) } else { (p, f) };
                    let c = c * scale;
                    for (y, x) in out[to * cols..(to + 1) * cols].iter_mut().zip(&m[from * cols..(from + 1) * cols]) {
                        *y += c * x;
                    }
                }
            }
        }
        out
    }
}

fn transposed(m: &[f64], cols: usize) -> Vec<f64> {
    let rows = m.len() / cols.max(1);
    let mut out = vec![0.0; m.len()];
    for i in 0..rows {
        for j in 0..cols {
            out[j * rows + i] = m[i * cols + j];
        }
    }
    out
}

/// `C_a^T D C_b`, the primitives of `a` by those of `b`, for the matrix `d`
/// between the basis's functions.
fn between_primitives(basis: &Basis, a: &Site, b: &Site, d: &Matrix) -> Vec<f64> {
    let mut block = vec![0.0; a.contracted * b.contracted];
    for (ia, fa, _) in &a.shells {
        for (ib, fb, _) in &b.shells {
            for ka in 0..basis.shells[*ia].size() {
                for kb in 0..basis.shells[*ib].size() {
                    block[(fa + ka) * b.contracted + fb + kb] = d.a[(basis.offsets[*ia] + ka) * d.n + basis.offsets[*ib] + kb];
                }
            }
        }
    }
    let half = a.contract(basis, &block, b.contracted, true);
    transposed(&b.contract(basis, &transposed(&half, b.contracted), a.size, true), a.size)
}

/// The Hermite expansion of a product along each axis, `E^{ij}_t` for `i <= la
/// + 1` and `j <= lb + 2` (`integrals::Hermite`), and what is made of it.
#[derive(Default)]
struct Expansion {
    i: usize,
    j: usize,
    e: [Vec<f64>; 3],
    /// The derivative of each by the first centre, `2 a E^{i+1,j} - i E^{i-1,j}`,
    /// `i <= la`, `j <= lb`, laid out as `e`.
    de: [Vec<f64>; 3],
    /// The overlap and kinetic factors along each axis and their derivatives by
    /// the first centre, `i (lb + 1) + j`: `[s, k, ds, dk]`.
    one: [Vec<[f64; 4]>; 3],
}

impl Expansion {
    /// For primitives of angular momenta `la`, `lb` and exponents `a`, `b`, `ab`
    /// from the second to the first. `slopes` with the derivatives.
    fn fill(&mut self, la: usize, lb: usize, a: f64, b: f64, ab: [f64; 3], slopes: bool) {
        let (im, jm) = (la + usize::from(slopes), lb + 2);
        (self.i, self.j) = (im, jm);
        let w = im + jm + 1;
        let p = a + b;
        let (mu, half) = (a * b / p, 0.5 / p);
        for axis in 0..3 {
            let (xpa, xpb) = (-b / p * ab[axis], a / p * ab[axis]);
            let e = &mut self.e[axis];
            e.clear();
            e.resize((im + 1) * (jm + 1) * w, 0.0);
            let row = |i: usize, j: usize| (i * (jm + 1) + j) * w;
            e[0] = (-mu * ab[axis] * ab[axis]).exp();
            for i in 0..=im {
                for j in 0..=jm {
                    if i + j == 0 {
                        continue;
                    }
                    let (from, x) = if i > 0 { (row(i - 1, j), xpa) } else { (row(i, j - 1), xpb) };
                    let to = row(i, j);
                    for t in 0..=i + j {
                        let low = if t > 0 { e[from + t - 1] } else { 0.0 };
                        let high = if t + 1 < w { e[from + t + 1] } else { 0.0 };
                        e[to + t] = half * low + x * e[from + t] + (t + 1) as f64 * high;
                    }
                }
            }
            let e = &self.e[axis];
            let s = |i: usize, j: usize| e[row(i, j)];
            let k = |i: usize, j: usize| {
                let mut r = b * (2 * j + 1) as f64 * s(i, j) - 2.0 * b * b * s(i, j + 2);
                if j >= 2 {
                    r -= 0.5 * (j * (j - 1)) as f64 * s(i, j - 2);
                }
                r
            };
            let one = &mut self.one[axis];
            one.clear();
            for i in 0..=la {
                for j in 0..=lb {
                    let mut x = [s(i, j), k(i, j), 0.0, 0.0];
                    if slopes {
                        (x[2], x[3]) = (2.0 * a * s(i + 1, j), 2.0 * a * k(i + 1, j));
                        if i > 0 {
                            x[2] -= i as f64 * s(i - 1, j);
                            x[3] -= i as f64 * k(i - 1, j);
                        }
                    }
                    one.push(x);
                }
            }
            if slopes {
                let de = &mut self.de[axis];
                de.clear();
                de.resize((im + 1) * (jm + 1) * w, 0.0);
                for i in 0..=la {
                    for j in 0..=lb {
                        for t in 0..=i + j + 1 {
                            let down = if i > 0 { i as f64 * e[row(i - 1, j) + t] } else { 0.0 };
                            de[row(i, j) + t] = 2.0 * a * e[row(i + 1, j) + t] - down;
                        }
                    }
                }
            }
        }
    }

    /// The row of `t` for `(i, j)` in `e` or `de`.
    #[inline(always)]
    fn row(&self, i: usize, j: usize) -> usize {
        (i * (self.j + 1) + j) * (self.i + self.j + 1)
    }
}

/// The potential of every image of every nucleus, screened, as sums over the
/// images or over reciprocal vectors.
struct Lattice<'a> {
    cell: &'a Cell,
    atoms: &'a [[f64; 3]],
    charges: &'a [f64],
    omega: f64,
    /// The screened potential's own reach (`box_coulomb::ERFC_REACH / omega`).
    reach: f64,
    volume: f64,
    /// `2 pi / L` along each edge.
    step: [f64; 3],
    /// The vectors with no negative index, in runs along `z` of one `(n_x, n_y)`:
    /// the others' signs are in the products of cosines and sines.
    runs: Vec<Run>,
    /// How far each vector of the runs counts: `4 pi / G^2 (1 - exp(-G^2 / 4 w^2))
    /// / Omega`, for all the vectors that differ from it by signs.
    weight: Vec<f64>,
    /// `weight` times the nuclei's `sum_C Z_C f_x(g_x C_x) f_y(g_y C_y) f_z(g_z
    /// C_z)`, each `f` cosine or sine: `[z's][2 x's + y's]`.
    nuclei: Vec<[[f64; 4]; 2]>,
    /// `|G|^2` past which no vector is held.
    held: f64,
    /// `(-1)^(k / 2) g^k`, by axis, order and index: what the `k`th derivative
    /// brings beside turning a cosine to a sine and back.
    powers: [Vec<Vec<f64>>; 3],
}

struct Run {
    n: [usize; 2],
    g2: f64,
    from: usize,
    len: usize,
}

/// What a product's sums over the vectors are made in: its damped cosines and
/// sines along each axis, `[cos, sin]`.
#[derive(Default)]
struct Waving {
    along: [Vec<[f64; 2]>; 3],
}

impl<'a> Lattice<'a> {
    /// `products` are the `(p, order, carried)` of every pair of primitives that
    /// may be asked for.
    fn new(cell: &'a Cell, atoms: &'a [[f64; 3]], charges: &'a [f64], omega: f64, reach: f64, products: &[(f64, usize, f64)]) -> Lattice<'a> {
        let step = cell.lengths.map(|l| 2.0 * std::f64::consts::PI / l);
        let mut out = Lattice { cell, atoms, charges, omega, reach, volume: cell.volume(), step, runs: Vec::new(), weight: Vec::new(), nuclei: Vec::new(), held: 0.0, powers: Default::default() };
        for (p, order, carried) in products {
            if out.shorter(*p, *order) {
                out.held = out.held.max(out.cut(*p, *order, *carried));
            }
        }
        if out.held == 0.0 || atoms.is_empty() {
            out.held = 0.0;
            return out;
        }
        let n = step.map(|s| (out.held.sqrt() / s).floor() as usize);
        out.powers = std::array::from_fn(|e| (0..=MOST_ORDER + 1).map(|k| (0..=n[e]).map(|i| if k / 2 % 2 == 0 { 1.0 } else { -1.0 } * (i as f64 * step[e]).powi(k as i32)).collect()).collect());
        let pi = std::f64::consts::PI;
        for i in 0..=n[0] {
            for j in 0..=n[1] {
                let g2 = (i as f64 * step[0]).powi(2) + (j as f64 * step[1]).powi(2);
                if g2 > out.held {
                    break;
                }
                let len = ((out.held - g2).sqrt() / step[2]).floor() as usize + 1;
                out.runs.push(Run { n: [i, j], g2, from: out.weight.len(), len });
                for k in 0..len {
                    let g2 = g2 + (k as f64 * step[2]).powi(2);
                    let signs = [i, j, k].iter().map(|&n| if n > 0 { 2.0 } else { 1.0 }).product::<f64>();
                    let x = 0.25 * g2 / (omega * omega);
                    out.weight.push(signs / out.volume * if g2 == 0.0 { pi / (omega * omega) } else { -4.0 * pi / g2 * (-x).exp_m1() });
                }
            }
        }
        out.nuclei = vec![[[0.0; 4]; 2]; out.weight.len()];
        let mut at = Waving::default();
        let none: [Vec<f64>; 3] = n.map(|n| vec![1.0; n + 1]);
        for (z, c) in charges.iter().zip(atoms) {
            at.stand(&out, *c, &none);
            for r in &out.runs {
                let (x, y) = (at.along[0][r.n[0]], at.along[1][r.n[1]]);
                for k in 0..r.len {
                    let (w, zz) = (out.weight[r.from + k] * z, at.along[2][k]);
                    for (s, to) in out.nuclei[r.from + k].iter_mut().enumerate() {
                        for q in 0..4 {
                            to[q] += w * zz[s] * x[q / 2] * y[q % 2];
                        }
                    }
                }
            }
        }
        out
    }

    /// Whether the reciprocal sum takes fewer multiplications than the nuclei
    /// one by one, for a table of this order.
    fn shorter(&self, p: f64, order: usize) -> bool {
        // The products along the axes are of waves that run along them.
        if order > MOST_ORDER || !self.reach.is_finite() || !self.cell.is_square() {
            return false;
        }
        #[cfg(test)]
        if let Some(waves) = tests::forced() {
            return waves;
        }
        let pi = std::f64::consts::PI;
        // A nucleus: two Boys functions (an exponential, a Taylor series and the
        // recursion down), the table's recursion, and the table added up.
        let r = screened_reach_to(p, self.omega, order, self.reach, NO_OVERLAP);
        let met = self.charges.len() as f64 / self.volume * 4.0 / 3.0 * pi * r.powi(3);
        let each = 2.0 * (40.0 + 3.0 * order as f64) + 2.0 * orders().steps[order].len() as f64 + entries(order) as f64;
        // A vector: its eight coefficients with a cosine and a sine two ways, and
        // four sums an order; then each run along the next axis.
        let g = self.cut(p, order, 1.0).sqrt();
        let vectors = self.volume * g.powi(3) / (48.0 * pi * pi) + 1.0;
        let runs = pi / 4.0 * g * g / (self.step[0] * self.step[1]) + 1.0;
        let sum = vectors * (16.0 + 4.0 * (order + 1) as f64) + runs * (6.0 * (order + 1) as f64 + (order + 1) as f64 * (order + 2) as f64);
        sum < met * each
    }

    /// `|G|^2` past which what is left out of the sums of a product that carries
    /// `carried` (its Hermite coefficients times `2 pi / p`, an order counted
    /// `sqrt(p)`) is below [`WAVES_TAIL`]. With every nucleus's wave in step the
    /// rest is at most the integral `(2 Z / pi) int G^n exp(-G^2 / 4 p) dG`
    /// beyond, which with `x = G^2 / 4 p` is `carried Z / sqrt(pi) (4 x)^(n/2)
    /// exp(-x) / sqrt(x)`.
    fn cut(&self, p: f64, order: usize, carried: f64) -> f64 {
        let z: f64 = self.charges.iter().map(|z| z.abs()).sum();
        let tail = (carried * z / std::f64::consts::PI.sqrt() / WAVES_TAIL).ln();
        if tail <= 0.0 {
            return 0.0;
        }
        let half = 0.5 * order as f64;
        // The integrand must be falling where it is cut.
        let least = half + 1.0;
        let mut x = tail + 4.0 * order as f64;
        for _ in 0..30 {
            x = (tail + half * (4.0 * x).ln() - 0.5 * x.ln()).max(least);
        }
        4.0 * p * x
    }

    /// The images of the nuclei within `reach` of `centre`: where, whose and
    /// how charged.
    fn images_round(&self, centre: [f64; 3], reach: f64) -> Vec<([f64; 3], f64, usize)> {
        let mut out = Vec::new();
        for (c, (z, x)) in self.charges.iter().zip(self.atoms).enumerate() {
            for s in self.cell.images_within([x[0] - centre[0], x[1] - centre[1], x[2] - centre[2]], reach) {
                out.push(([x[0] + s[0], x[1] + s[1], x[2] + s[2]], *z, c));
            }
        }
        out
    }
}

impl Waving {
    /// The cosines and sines at `p`, each times `damp`.
    fn stand(&mut self, l: &Lattice, p: [f64; 3], damp: &[Vec<f64>; 3]) {
        for e in 0..3 {
            let (s, c) = (l.step[e] * p[e]).sin_cos();
            let (mut x, mut y) = (1.0, 0.0);
            self.along[e].clear();
            for d in &damp[e] {
                self.along[e].push([d * x, d * y]);
                (x, y) = (x * c - y * s, x * s + y * c);
            }
        }
    }
}

/// `[f, g]` of `[cosine's, sine's]` coefficients with the wave `[c, s]`: the
/// sum itself, and its derivative but for the factor `g`.
#[inline(always)]
fn turn<const N: usize>(of: &[[f64; N]; 2], w: [f64; 2]) -> [[f64; N]; 2] {
    let mut out = [[0.0; N]; 2];
    for q in 0..N {
        out[0][q] = of[0][q].mul_add(w[0], of[1][q] * w[1]);
        out[1][q] = of[1][q].mul_add(w[0], -of[0][q] * w[1]);
    }
    out
}

macro_rules! by_order {
    ($order:expr, $f:ident($($a:expr),*)) => {
        match $order {
            0 => $f::<1>($($a),*), 1 => $f::<2>($($a),*), 2 => $f::<3>($($a),*), 3 => $f::<4>($($a),*),
            4 => $f::<5>($($a),*), 5 => $f::<6>($($a),*), 6 => $f::<7>($($a),*), 7 => $f::<8>($($a),*),
            8 => $f::<9>($($a),*), 9 => $f::<10>($($a),*), 10 => $f::<11>($($a),*), 11 => $f::<12>($($a),*),
            12 => $f::<13>($($a),*),
            _ => unreachable!("Lattice::shorter keeps to MOST_ORDER"),
        }
    };
}

/// The potential's derivatives `out[place(t, u, v)]` of order below `N` at the
/// place `at` stands: `sum_G nuclei(G) d^t f_x d^u f_y d^v f_z` over `|G|^2 <= cut`.
#[inline(always)]
fn from_waves_body<const N: usize>(l: &Lattice, at: &Waving, cut: f64, out: &mut [f64]) {
    out.fill(0.0);
    let gz: [&[f64]; N] = std::array::from_fn(|k| &l.powers[2][k][..]);
    // Along y: by order of y and z, the x cosine's and the x sine's.
    let mut plane = [[[0.0; 2]; N]; N];
    let mut x_now = usize::MAX;
    let mut close = |plane: &mut [[[f64; 2]; N]; N], nx: usize| {
        for u in 0..N {
            for v in 0..N - u {
                let [c, s] = plane[u][v];
                let [f, g] = turn(&[[c], [s]], at.along[0][nx]);
                for t in 0..N - u - v {
                    out[place(t, u, v)] += l.powers[0][t][nx] * if t % 2 == 0 { f[0] } else { g[0] };
                }
            }
        }
        *plane = [[[0.0; 2]; N]; N];
    };
    for r in &l.runs {
        if r.g2 > cut {
            continue;
        }
        if r.n[0] != x_now {
            if x_now != usize::MAX {
                close(&mut plane, x_now);
            }
            x_now = r.n[0];
        }
        let len = (((cut - r.g2).sqrt() / l.step[2]).floor() as usize + 1).min(r.len);
        let mut m = [[0.0; 4]; N];
        for (k, (c, w)) in l.nuclei[r.from..r.from + len].iter().zip(&at.along[2][..len]).enumerate() {
            let fg = turn(c, *w);
            for v in 0..N {
                let (p, f) = (gz[v][k], &fg[v % 2]);
                for q in 0..4 {
                    m[v][q] = p.mul_add(f[q], m[v][q]);
                }
            }
        }
        let w = at.along[1][r.n[1]];
        let gy: [f64; N] = std::array::from_fn(|u| l.powers[1][u][r.n[1]]);
        for v in 0..N {
            let fg = turn(&[[m[v][0], m[v][2]], [m[v][1], m[v][3]]], w);
            for u in 0..N - v {
                for q in 0..2 {
                    plane[u][v][q] = gy[u].mul_add(fg[u % 2][q], plane[u][v][q]);
                }
            }
        }
    }
    if x_now != usize::MAX {
        close(&mut plane, x_now);
    }
}

/// The transpose of [`from_waves_body`]: `h[place(t, u, v)]` of order below `N`
/// spread over the vectors, `to[G] += h d^t f_x d^u f_y d^v f_z`.
#[inline(always)]
fn onto_waves_body<const N: usize>(l: &Lattice, at: &Waving, cut: f64, h: &[f64], to: &mut [[[f64; 4]; 2]]) {
    let gz: [&[f64]; N] = std::array::from_fn(|k| &l.powers[2][k][..]);
    let mut plane = [[[0.0; 2]; N]; N];
    let mut x_now = usize::MAX;
    for r in &l.runs {
        if r.g2 > cut {
            continue;
        }
        if r.n[0] != x_now {
            x_now = r.n[0];
            let [c, s] = at.along[0][x_now];
            for u in 0..N {
                for v in 0..N - u {
                    // The even orders' sum, and the odd ones'.
                    let mut f = [0.0; 2];
                    for t in 0..N - u - v {
                        f[t % 2] += l.powers[0][t][x_now] * h[place(t, u, v)];
                    }
                    plane[u][v] = [f[0] * c - f[1] * s, f[0] * s + f[1] * c];
                }
            }
        }
        let [c, s] = at.along[1][r.n[1]];
        let gy: [f64; N] = std::array::from_fn(|u| l.powers[1][u][r.n[1]]);
        let mut m = [[0.0; 4]; N];
        for v in 0..N {
            let mut f = [[0.0; 2]; 2];
            for u in 0..N - v {
                for q in 0..2 {
                    f[u % 2][q] = gy[u].mul_add(plane[u][v][q], f[u % 2][q]);
                }
            }
            for q in 0..2 {
                m[v][2 * q] = f[0][q] * c - f[1][q] * s;
                m[v][2 * q + 1] = f[0][q] * s + f[1][q] * c;
            }
        }
        let len = (((cut - r.g2).sqrt() / l.step[2]).floor() as usize + 1).min(r.len);
        for (k, (to, [c, s])) in to[r.from..r.from + len].iter_mut().zip(&at.along[2][..len]).enumerate() {
            let mut f = [[0.0; 4]; 2];
            for v in 0..N {
                let p = gz[v][k];
                for q in 0..4 {
                    f[v % 2][q] = p.mul_add(m[v][q], f[v % 2][q]);
                }
            }
            for q in 0..4 {
                to[0][q] += f[0][q].mul_add(*c, -f[1][q] * s);
                to[1][q] += f[0][q].mul_add(*s, f[1][q] * c);
            }
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn from_waves_avx2<const N: usize>(l: &Lattice, at: &Waving, cut: f64, out: &mut [f64]) {
    from_waves_body::<N>(l, at, cut, out);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn onto_waves_avx2<const N: usize>(l: &Lattice, at: &Waving, cut: f64, h: &[f64], to: &mut [[[f64; 4]; 2]]) {
    onto_waves_body::<N>(l, at, cut, h, to);
}

/// Whether the processor has what the vector versions are compiled for. The
/// arithmetic is the same without: a fused operation is exactly specified.
#[cfg(target_arch = "x86_64")]
fn vectors() -> bool {
    #[cfg(target_arch = "x86_64")]
    return std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma");
    #[cfg(not(target_arch = "x86_64"))]
    false
}

fn from_waves(l: &Lattice, at: &Waving, cut: f64, order: usize, out: &mut [f64]) {
    #[cfg(target_arch = "x86_64")]
    if vectors() {
        // SAFETY: the processor has the features the function is compiled for.
        return unsafe { by_order!(order, from_waves_avx2(l, at, cut, out)) };
    }
    by_order!(order, from_waves_body(l, at, cut, out))
}

fn onto_waves(l: &Lattice, at: &Waving, cut: f64, order: usize, h: &[f64], to: &mut [[[f64; 4]; 2]]) {
    #[cfg(target_arch = "x86_64")]
    if vectors() {
        // SAFETY: the processor has the features the function is compiled for.
        return unsafe { by_order!(order, onto_waves_avx2(l, at, cut, h, to)) };
    }
    by_order!(order, onto_waves_body(l, at, cut, h, to))
}

/// Up to [`LANES`] images of nuclei round a product.
struct Images {
    n: usize,
    which: [usize; LANES],
    z: Lane,
    /// The product's centre from each.
    d: [Lane; 3],
}

/// The tables of a block of nuclei, added by charge to `sum`; and, with `pull`,
/// what each is pulled by, `sum_h h table[one up]`.
#[inline(always)]
fn from_images_body(order: usize, p: f64, ps: f64, f: f64, b: &Images, table: &mut [Lane], sum: &mut [f64], pull: Option<(&[f64], &mut [Lane; 3])>) {
    let zero = [0.0; LANES];
    let (mut full, mut long) = ([zero; 32], [zero; 32]);
    let (mut t, mut ts) = (zero, zero);
    for q in 0..LANES {
        let r2 = b.d[0][q] * b.d[0][q] + b.d[1][q] * b.d[1][q] + b.d[2][q] * b.d[2][q];
        (t[q], ts[q]) = (p * r2, ps * r2);
    }
    boys_lanes(order, &t, &mut full);
    boys_lanes(order, &ts, &mut long);
    // The two tables' seeds, differenced before the recursion can amplify the
    // rounding of either (`integrals::hermite_coulomb_screened_into`).
    let (mut a, mut c) = (1.0, f);
    for (full, long) in full[..=order].iter_mut().zip(&long) {
        for q in 0..LANES {
            full[q] = a * full[q] - c * long[q];
        }
        a *= -2.0 * p;
        c *= -2.0 * ps;
    }
    table[0] = full[order];
    let mut level = order;
    for s in &orders().steps[order] {
        let (one, two, d) = (table[s.one], table[s.two], &b.d[s.axis]);
        let to = &mut table[s.to];
        if s.lower > 0.0 {
            for q in 0..LANES {
                to[q] = d[q].mul_add(one[q], s.lower * two[q]);
            }
        } else {
            for q in 0..LANES {
                to[q] = d[q] * one[q];
            }
        }
        // The first of the table is the last each level writes.
        if s.to == 1 {
            level -= 1;
            table[0] = full[level];
        }
    }
    for (s, x) in sum.iter_mut().zip(table.iter()) {
        let mut half = [0.0; LANES / 2];
        for q in 0..LANES / 2 {
            half[q] = x[q].mul_add(b.z[q], x[q + LANES / 2] * b.z[q + LANES / 2]);
        }
        *s += (half[0] + half[1]) + (half[2] + half[3]);
    }
    if let Some((h, own)) = pull {
        *own = [zero; 3];
        for (h, up) in h.iter().zip(&orders().up) {
            for (own, i) in own.iter_mut().zip(up) {
                let x = &table[*i];
                for q in 0..LANES {
                    own[q] = h.mul_add(x[q], own[q]);
                }
            }
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn from_images_avx2(order: usize, p: f64, ps: f64, f: f64, b: &Images, table: &mut [Lane], sum: &mut [f64], pull: Option<(&[f64], &mut [Lane; 3])>) {
    from_images_body(order, p, ps, f, b, table, sum, pull);
}

#[allow(clippy::too_many_arguments)]
fn from_images(order: usize, p: f64, ps: f64, f: f64, b: &Images, table: &mut [Lane], sum: &mut [f64], pull: Option<(&[f64], &mut [Lane; 3])>) {
    #[cfg(target_arch = "x86_64")]
    if vectors() {
        // SAFETY: the processor has the features the function is compiled for.
        return unsafe { from_images_avx2(order, p, ps, f, b, table, sum, pull) };
    }
    from_images_body(order, p, ps, f, b, table, sum, pull);
}

/// A pair of primitives, of the sites' `i`th and `j`th, and what is the same
/// for every image of it.
struct Couple {
    i: usize,
    j: usize,
    p: f64,
    /// Past this the product is nothing.
    apart2: f64,
    /// Whether the attraction leaves it out (`BoxSpec::grid_below`).
    left_out: bool,
    /// Whether its nuclei are summed over the vectors, and then `exp(-g^2 / 4 p)`
    /// along each axis.
    waves: bool,
    damp: [Vec<f64>; 3],
}

/// The pairs of the primitives of two sites (once each, if the two are one).
fn couples(a: &Site, b: &Site, same: bool, l: &Lattice, more: usize, skip_below: f64) -> Vec<Couple> {
    let mut out = Vec::new();
    for (i, x) in a.primitives.iter().enumerate() {
        for (j, y) in b.primitives.iter().enumerate() {
            if same && j < i {
                continue;
            }
            let p = x.exponent + y.exponent;
            let left_out = x.exponent < skip_below && y.exponent < skip_below;
            let waves = !left_out && l.held > 0.0 && l.shorter(p, x.l + y.l + more);
            let damp = if waves {
                std::array::from_fn(|e| (0..l.powers[e][0].len()).map(|n| (-0.25 * (n as f64 * l.step[e]).powi(2) / p).exp()).collect())
            } else {
                Default::default()
            };
            out.push(Couple { i, j, p, apart2: NO_OVERLAP * p / (x.exponent * y.exponent), left_out, waves, damp });
        }
    }
    out
}

/// The largest any function of the pair makes `sum_h |h| sqrt(p)^order`, times
/// `2 pi / p`: how much of a unit charge's attraction it can carry.
fn most_carried(e: &Expansion, x: &Primitive, y: &Primitive, p: f64) -> f64 {
    let root = p.sqrt();
    let axis = |k: usize| {
        let mut most = 0.0f64;
        for i in 0..=x.l {
            for j in 0..=y.l {
                let at = e.row(i, j);
                let mut sum = 0.0;
                for t in (0..=i + j).rev() {
                    sum = sum * root + e.e[k][at + t].abs();
                }
                most = most.max(sum);
            }
        }
        most
    };
    let scale = |l: usize| components(l).into_iter().map(|c| component_scale(l, c)).fold(0.0, f64::max);
    2.0 * std::f64::consts::PI / p * x.most * y.most * scale(x.l) * scale(y.l) * axis(0) * axis(1) * axis(2)
}

/// The products a [`Lattice`] is asked for, and how much each may carry at
/// most.
fn asked(sites: &[Site], more: usize, carried: impl Fn(&Primitive, &Primitive) -> f64) -> Vec<(f64, usize, f64)> {
    let mut out: Vec<(f64, usize, f64)> = Vec::new();
    let mut seen = std::collections::HashSet::new();
    let mut all: Vec<&Primitive> = Vec::new();
    for x in sites.iter().flat_map(|s| &s.primitives) {
        if seen.insert((x.l, x.exponent.to_bits(), x.most.to_bits())) {
            all.push(x);
        }
    }
    for (k, x) in all.iter().enumerate() {
        for y in &all[k..] {
            out.push((x.exponent + y.exponent, x.l + y.l + more, carried(x, y)));
        }
    }
    out
}

/// The sums a product asks of the nuclei, and the working space for them.
struct Asking {
    waving: Waving,
    lanes: Vec<Lane>,
    table: Vec<f64>,
}

impl Asking {
    fn new() -> Asking {
        Asking { waving: Waving::default(), lanes: vec![[0.0; LANES]; entries(TABLED_ORDERS)], table: vec![0.0; entries(TABLED_ORDERS)] }
    }

    /// Leaves in `table` the sum over the nuclei of a product of `c` about
    /// `centre` carrying `carried`, times `2 pi / p`; false if
    /// none counts. With `pulled = (h, on the images, on the vectors)`, `h` the
    /// product's Hermite coefficients, what each nucleus is pulled by is added:
    /// to its own image, or spread over the vectors for all at once.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn of(&mut self, l: &Lattice, c: &Couple, order: usize, centre: [f64; 3], carried: f64, near: &[([f64; 3], f64, usize)], pulled: Option<(&[f64], &mut [[f64; 3]], &mut [[[f64; 4]; 2]])>) -> bool {
        let pi = std::f64::consts::PI;
        let n = entries(order);
        if c.waves {
            let cut = l.cut(c.p, order, carried);
            debug_assert!(cut <= l.held * (1.0 + 1e-12), "a product carries more than was allowed for: {cut} of {}", l.held);
            if cut == 0.0 {
                return false;
            }
            self.waving.stand(l, centre, &c.damp);
            from_waves(l, &self.waving, cut, order, &mut self.table[..n]);
            let scale = (pi / c.p).powf(1.5);
            for x in &mut self.table[..n] {
                *x *= scale;
            }
            if let Some((h, _, to)) = pulled {
                let h: Vec<f64> = h.iter().map(|h| scale * h).collect();
                onto_waves(l, &self.waving, cut, order - 1, &h, to);
            }
            return true;
        }
        let tail = (carried / PULL_TAIL).ln().min(NO_OVERLAP);
        if tail <= 0.0 {
            return false;
        }
        let limit = screened_reach_to(c.p, l.omega, order, l.reach, tail);
        let w2 = l.omega * l.omega;
        let (ps, f) = (c.p * w2 / (c.p + w2), (w2 / (c.p + w2)).sqrt());
        let scale = 2.0 * pi / c.p;
        self.table[..n].fill(0.0);
        let mut any = false;
        let empty = || Images { n: 0, which: [0; LANES], z: [0.0; LANES], d: [[0.0; LANES]; 3] };
        let mut b = empty();
        let (lanes, table) = (&mut self.lanes, &mut self.table[..n]);
        let mut own = [[0.0; LANES]; 3];
        let (h, mut on) = match pulled {
            Some((h, on, _)) => (Some(h), Some(on)),
            None => (None, None),
        };
        let mut flush = |b: &Images| {
            from_images(order, c.p, ps, f, b, lanes, table, h.map(|h| (h, &mut own)));
            if let Some(on) = &mut on {
                for q in 0..b.n {
                    for e in 0..3 {
                        on[b.which[q]][e] += b.z[q] * scale * own[e][q];
                    }
                }
            }
        };
        for (x, z, which) in near {
            let d = [centre[0] - x[0], centre[1] - x[1], centre[2] - x[2]];
            if d[0] * d[0] + d[1] * d[1] + d[2] * d[2] > limit * limit {
                continue;
            }
            any = true;
            (b.which[b.n], b.z[b.n]) = (*which, *z);
            for e in 0..3 {
                b.d[e][b.n] = d[e];
            }
            b.n += 1;
            if b.n == LANES {
                flush(&b);
                b = empty();
            }
        }
        if b.n > 0 {
            flush(&b);
        }
        for x in table {
            *x *= scale;
        }
        any
    }
}

/// How many images of a pair of sites one piece of work takes.
const PIECE: usize = 8;

/// The work: pairs of sites, each with some of the images of its second that
/// overlap its first.
fn pieces(sites: &[Site], cell: &Cell) -> Vec<(usize, usize, Vec<[f64; 3]>)> {
    let least = |s: &Site| s.primitives.iter().map(|p| p.exponent).fold(f64::INFINITY, f64::min);
    let mut out = Vec::new();
    for (i, a) in sites.iter().enumerate() {
        for (j, b) in sites.iter().enumerate().skip(i) {
            let (x, y) = (least(a), least(b));
            let d = std::array::from_fn(|e| b.centre[e] - a.centre[e]);
            let images = cell.images_within(d, (NO_OVERLAP * (x + y) / (x * y)).sqrt());
            out.extend(images.chunks(PIECE).map(|c| (i, j, c.to_vec())));
        }
    }
    out
}

/// Each component pair of `(x, y)`: where its functions are, and what they are.
fn component_pairs(x: &Primitive, y: &Primitive) -> Vec<(usize, usize, [usize; 3], [usize; 3])> {
    let (ca, cb) = (components(x.l), components(y.l));
    ca.iter().enumerate().flat_map(|(ka, a)| cb.iter().enumerate().map(move |(kb, b)| (x.at + ka, y.at + kb, *a, *b))).collect()
}

/// `N` matrices between the basis's functions from what `fill` adds to the
/// blocks between two sites' primitives for one image.
fn matrices<const N: usize>(basis: &Basis, sites: &[Site], cell: &Cell, fill: &(dyn Fn(usize, usize, [f64; 3], &mut [Vec<f64>; N]) + Sync)) -> [Matrix; N] {
    let work = pieces(sites, cell);
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        // The last pair of sites is added to for as long as it goes on.
        let mut out: Vec<(usize, usize, [Vec<f64>; N])> = Vec::new();
        for (i, j, images) in idx.map(|k| &work[k]) {
            if out.last().is_none_or(|o| (o.0, o.1) != (*i, *j)) {
                close(basis, sites, out.last_mut());
                out.push((*i, *j, std::array::from_fn(|_| vec![0.0; sites[*i].size * sites[*j].size])));
            }
            let to = &mut out.last_mut().expect("just added").2;
            for t in images {
                fill(*i, *j, *t, to);
            }
        }
        close(basis, sites, out.last_mut());
        out
    };
    fn close<const N: usize>(basis: &Basis, sites: &[Site], last: Option<&mut (usize, usize, [Vec<f64>; N])>) {
        if let Some((i, j, blocks)) = last {
            let (a, b) = (&sites[*i], &sites[*j]);
            for m in blocks {
                let half = a.contract(basis, m, b.size, false);
                *m = transposed(&b.contract(basis, &transposed(&half, b.size), a.contracted, false), a.contracted);
            }
        }
    }
    // The other order of a pair is the image the other way, whose sine is the opposite.
    let odd = matches!(cell.wave, Some((_, Part::Sine)));
    let mut out: [Matrix; N] = std::array::from_fn(|_| Matrix::zeros(basis.size));
    for (i, j, blocks) in parallel_interleaved(work.len(), &job).into_iter().flatten() {
        let (a, b) = (&sites[i], &sites[j]);
        for (ia, fa, _) in &a.shells {
            for (ib, fb, _) in &b.shells {
                // On one site only the pairs of primitives in order are made.
                for ka in 0..basis.shells[*ia].size() {
                    for kb in 0..basis.shells[*ib].size() {
                        let (row, col) = (basis.offsets[*ia] + ka, basis.offsets[*ib] + kb);
                        for (to, m) in out.iter_mut().zip(&blocks) {
                            let x = m[(fa + ka) * b.contracted + fb + kb];
                            to.a[row * basis.size + col] += x;
                            to.a[col * basis.size + row] += if odd { -x } else { x };
                        }
                    }
                }
            }
        }
    }
    out
}

/// What `of` makes of a wave's cosines and of its sines, where the cell's functions are both.
fn parts_of_wave<T>(cell: &Cell, of: impl Fn(&Cell) -> T) -> Option<[T; 2]> {
    let (by, _) = cell.wave.filter(|w| w.1 == Part::Both)?;
    Some([Part::Cosine, Part::Sine].map(|part| of(&Cell { wave: Some((by, part)), ..*cell })))
}

/// The functions a wave's basis has twice.
fn half_of(basis: &Basis) -> Basis {
    Basis::new(basis.shells[..basis.shells.len() / 2].to_vec())
}

/// The overlap and kinetic matrices ([`super::periodic::overlap_kinetic`]).
pub(super) fn overlap_kinetic(basis: &Basis, cell: &Cell) -> (Matrix, Matrix) {
    if let Some([(s, t), (si, ti)]) = parts_of_wave(cell, |cell| overlap_kinetic(&half_of(basis), cell)) {
        return (of_parts(&s, &si), of_parts(&t, &ti));
    }
    let sites = sites(basis);
    let [s, t] = matrices(basis, &sites, cell, &|i, j, t, to| {
        let (a, b) = (&sites[i], &sites[j]);
        let ab: [f64; 3] = std::array::from_fn(|e| a.centre[e] - b.centre[e] - t[e]);
        let ab2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
        let sign = cell.sign(t);
        let mut e = Expansion::default();
        for (ki, x) in a.primitives.iter().enumerate() {
            for y in b.primitives.iter().skip(if i == j { ki } else { 0 }) {
                let p = x.exponent + y.exponent;
                if x.exponent * y.exponent / p * ab2 > NO_OVERLAP {
                    continue;
                }
                // A block on one site is added to its transpose at the end, so
                // what stands for itself goes in by halves.
                let half = if i == j && std::ptr::eq(x, y) { 0.5 } else { 1.0 };
                let norm = sign * half * (std::f64::consts::PI / p).powf(1.5);
                e.fill(x.l, y.l, x.exponent, y.exponent, ab, false);
                for (row, col, ca, cb) in component_pairs(x, y) {
                    let [ex, ey, ez]: [&[f64; 4]; 3] = std::array::from_fn(|k| &e.one[k][ca[k] * (y.l + 1) + cb[k]]);
                    to[0][row * b.size + col] += norm * ex[0] * ey[0] * ez[0];
                    to[1][row * b.size + col] += norm * (ex[1] * ey[0] * ez[0] + ex[0] * ey[1] * ez[0] + ex[0] * ey[0] * ez[1]);
                }
            }
        }
    });
    (s, t)
}

/// `-sum_C Z_C <m| erfc(omega |r - C|) / |r - C| |n>` over every image of the
/// nuclei and of the functions; pairs of primitives both below `skip_below` in
/// exponent left out.
pub(super) fn screened_attraction(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, reach: f64, skip_below: f64) -> Matrix {
    if let Some([v, vi]) = parts_of_wave(cell, |cell| screened_attraction(&half_of(basis), cell, atoms, charges, omega, reach, skip_below)) {
        return of_parts(&v, &vi);
    }
    let sites = sites(basis);
    let lattice = Lattice::new(cell, atoms, charges, omega, reach, &asked(&sites, 0, |x, y| {
        let mut e = Expansion::default();
        e.fill(x.l, y.l, x.exponent, y.exponent, [0.0; 3], false);
        most_carried(&e, x, y, x.exponent + y.exponent) * apart(x, y, x.l + y.l)
    }));
    let every: Vec<Vec<Couple>> = sites.iter().enumerate().flat_map(|(i, a)| sites.iter().enumerate().map(move |(j, b)| (i, j, a, b))).map(|(i, j, a, b)| if j < i { Vec::new() } else { couples(a, b, i == j, &lattice, 0, skip_below) }).collect();
    let [v] = matrices(basis, &sites, cell, &|i, j, t, to| {
        let (a, b) = (&sites[i], &sites[j]);
        let of = &every[i * sites.len() + j];
        let ab: [f64; 3] = std::array::from_fn(|e| a.centre[e] - b.centre[e] - t[e]);
        let ab2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
        let sign = cell.sign(t);
        let near = near(&lattice, a, b, of, ab, ab2, 0);
        let (mut e, mut ask) = (Expansion::default(), Asking::new());
        for c in of.iter().filter(|c| !c.left_out && ab2 <= c.apart2) {
            let (x, y) = (&a.primitives[c.i], &b.primitives[c.j]);
            e.fill(x.l, y.l, x.exponent, y.exponent, ab, false);
            let centre = std::array::from_fn(|k| a.centre[k] - y.exponent / c.p * ab[k]);
            if !ask.of(&lattice, c, x.l + y.l, centre, most_carried(&e, x, y, c.p), &near, None) {
                continue;
            }
            let half = if i == j && c.i == c.j { 0.5 * sign } else { sign };
            for (row, col, ca, cb) in component_pairs(x, y) {
                let [ex, ey, ez]: [&[f64]; 3] = std::array::from_fn(|k| { let at = e.row(ca[k], cb[k]); &e.e[k][at..at + ca[k] + cb[k] + 1] });
                let mut sum = 0.0;
                for (t, ex) in ex.iter().enumerate() {
                    for (u, ey) in ey.iter().enumerate() {
                        for (v, ez) in ez.iter().enumerate() {
                            sum += ex * ey * ez * ask.table[place(t, u, v)];
                        }
                    }
                }
                to[0][row * b.size + col] -= half * sum;
            }
        }
    });
    v
}

/// How much larger than together a product's Hermite coefficients can be with
/// its centres apart, of functions with `n` orders between them: each order can
/// bring the distance from the product's centre, `R b / (a + b)`, in units of `1 /
/// sqrt(a + b)`, and the overlap takes back `exp(-R^2 a b / (a + b))`; so at most
/// `sqrt(n b / 2 a)` an order beside the one it had.
fn apart(x: &Primitive, y: &Primitive, n: usize) -> f64 {
    let ratio = (x.exponent / y.exponent).max(y.exponent / x.exponent);
    (1.0 + (0.5 * n as f64 * ratio).sqrt()).powi(n as i32)
}

/// The images of the nuclei that any of the couples not taken by waves can meet.
fn near(l: &Lattice, a: &Site, b: &Site, of: &[Couple], ab: [f64; 3], ab2: f64, more: usize) -> Vec<([f64; 3], f64, usize)> {
    let furthest = of.iter().filter(|c| !c.waves && !c.left_out && ab2 <= c.apart2).map(|c| screened_reach_to(c.p, l.omega, a.primitives[c.i].l + b.primitives[c.j].l + more, l.reach, NO_OVERLAP)).fold(0.0, f64::max);
    if furthest == 0.0 {
        return Vec::new();
    }
    let mid = std::array::from_fn(|e| a.centre[e] - 0.5 * ab[e]);
    l.images_round(mid, 0.5 * ab2.sqrt() + furthest)
}

/// The gradient, one vector per atom, of `tr(D (T + V)) - tr(W S)` at fixed `D` and
/// `W`, `V` being [`screened_attraction`]: the functions moving and the nuclei
/// pulled. `owner[shell]` is the atom a shell sits on.
///
/// Each product of primitives is met once. Its first centre's derivative comes
/// from the derivative of its Hermite coefficients; moving everything together
/// changes nothing, so its second's is what is left, the nuclei's being
/// together less the derivative by the product's own centre. On the vectors each
/// nucleus's pull waits for the end: the products are gathered there as one
/// charge, whose pull on the nuclei is one sum.
#[allow(clippy::too_many_arguments)]
pub(super) fn gradient(basis: &Basis, cell: &Cell, atoms: &[[f64; 3]], charges: &[f64], omega: f64, reach: f64, skip_below: f64, owner: &[usize], d: &Matrix, w: &Matrix) -> Vec<[f64; 3]> {
    if let Some((by, _)) = cell.wave.filter(|w| w.1 == Part::Both) {
        // tr(D M) with M of `of_parts`: what D has against C, and against S.
        let (half, n) = (half_of(basis), basis.size / 2);
        let against = |m: &Matrix, sine: bool| {
            let mut out = Matrix::zeros(n);
            for i in 0..n {
                for j in 0..n {
                    let at = |k: usize, l: usize| m.a[(k * n + i) * 2 * n + l * n + j];
                    out.a[i * n + j] = if sine { at(0, 1) - at(1, 0) } else { at(0, 0) + at(1, 1) };
                }
            }
            out
        };
        let mut g = gradient(&half, &Cell { wave: Some((by, Part::Cosine)), ..*cell }, atoms, charges, omega, reach, skip_below, &owner[..half.shells.len()], &against(d, false), &against(w, false));
        let more = gradient(&half, &Cell { wave: Some((by, Part::Sine)), ..*cell }, atoms, charges, omega, reach, skip_below, &owner[..half.shells.len()], &against(d, true), &against(w, true));
        g.iter_mut().zip(&more).for_each(|(g, m)| (0..3).for_each(|k| g[k] += m[k]));
        return g;
    }
    let sites = sites(basis);
    let owners: Vec<usize> = sites.iter().map(|s| owner[s.shells[0].0]).collect();
    for (s, o) in sites.iter().zip(&owners) {
        assert!(s.shells.iter().all(|x| owner[x.0] == *o), "one centre, one atom");
    }
    let na = atoms.len().max(owner.iter().max().map_or(0, |m| m + 1));
    // The density between primitives can be as large as it likes, so the most a
    // product may carry is taken from it.
    let blocks: Vec<(usize, usize)> = (0..sites.len()).flat_map(|i| (i..sites.len()).map(move |j| (i, j))).collect();
    let attracts = !atoms.is_empty();
    let largest = parallel_interleaved(if attracts { blocks.len() } else { 0 }, &|idx: &mut dyn Iterator<Item = usize>| {
        idx.map(|k| between_primitives(basis, &sites[blocks[k].0], &sites[blocks[k].1], d).iter().fold(0.0f64, |m, x| m.max(x.abs()))).fold(0.0, f64::max)
    }).into_iter().fold(0.0, f64::max);
    let lattice = Lattice::new(cell, atoms, charges, omega, reach, &if attracts {
        asked(&sites, 1, |x, y| {
            let mut e = Expansion::default();
            let p = x.exponent + y.exponent;
            e.fill(x.l + 1, y.l, x.exponent, y.exponent, [0.0; 3], false);
            let unit = |s: &Primitive, l: usize| Primitive { l, exponent: s.exponent, at: 0, most: 1.0 };
            let functions = (components(x.l).len() * components(y.l).len()) as f64;
            2.0 * largest * functions * (2.0 * x.exponent.max(y.exponent) + x.l.max(y.l) as f64 + p.sqrt()) * most_carried(&e, &unit(x, x.l + 1), &unit(y, y.l), p) * apart(x, y, x.l + y.l + 1)
        })
    } else {
        Vec::new()
    });
    let every: Vec<Vec<Couple>> = sites.iter().enumerate().flat_map(|(i, a)| sites.iter().enumerate().map(move |(j, b)| (i, j, a, b))).map(|(i, j, a, b)| if j < i { Vec::new() } else { couples(a, b, i == j, &lattice, 1, skip_below) }).collect();
    let work = pieces(&sites, cell);
    let pi = std::f64::consts::PI;
    let job = |idx: &mut dyn Iterator<Item = usize>| {
        let mut g = vec![[0.0; 3]; na];
        let mut pull = vec![[0.0; 3]; atoms.len()];
        let mut waves = vec![[[0.0; 4]; 2]; lattice.weight.len()];
        let (mut e, mut ask) = (Expansion::default(), Asking::new());
        let mut held: Option<(usize, usize, Vec<f64>, Vec<f64>)> = None;
        // The product's Hermite coefficients, and their derivatives by the first
        // centre.
        let mut h: [Vec<f64>; 4] = Default::default();
        for (i, j, images) in idx.map(|k| &work[k]) {
            let (a, b) = (&sites[*i], &sites[*j]);
            if held.as_ref().is_none_or(|x| (x.0, x.1) != (*i, *j)) {
                held = Some((*i, *j, between_primitives(basis, a, b, d), between_primitives(basis, a, b, w)));
            }
            let (_, _, dp, wp) = held.as_ref().expect("just made");
            let of = &every[i * sites.len() + j];
            for t in images {
                let ab: [f64; 3] = std::array::from_fn(|k| a.centre[k] - b.centre[k] - t[k]);
                let ab2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
                let sign = cell.sign(*t);
                let near = if attracts { near(&lattice, a, b, of, ab, ab2, 1) } else { Vec::new() };
                // By the first centre, and by the products' own.
                let (mut first, mut whole) = ([0.0; 3], [0.0; 3]);
                for c in of.iter().filter(|c| ab2 <= c.apart2) {
                    let (x, y) = (&a.primitives[c.i], &b.primitives[c.j]);
                    // A pair met once stands for both orders; one with itself
                    // meets both among its own images.
                    let twice = if i == j && c.i == c.j { 1.0 } else { 2.0 };
                    e.fill(x.l, y.l, x.exponent, y.exponent, ab, true);
                    let norm = twice * (pi / c.p).powf(1.5);
                    let attraction = attracts && !c.left_out;
                    let order = x.l + y.l + 1;
                    for h in &mut h {
                        h.clear();
                        h.resize(entries(order), 0.0);
                    }
                    for (row, col, ca, cb) in component_pairs(x, y) {
                        let (dd, ww) = (sign * dp[row * b.size + col], sign * wp[row * b.size + col]);
                        if dd == 0.0 && ww == 0.0 {
                            continue;
                        }
                        let o: [&[f64; 4]; 3] = std::array::from_fn(|k| &e.one[k][ca[k] * (y.l + 1) + cb[k]]);
                        for k in 0..3 {
                            let (m, n) = ((k + 1) % 3, (k + 2) % 3);
                            let ds = o[k][2] * o[m][0] * o[n][0];
                            let dt = o[k][3] * o[m][0] * o[n][0] + o[k][2] * (o[m][1] * o[n][0] + o[m][0] * o[n][1]);
                            first[k] += norm * (dd * dt - ww * ds);
                        }
                        if attraction && dd != 0.0 {
                            let dd = twice * dd;
                            let at: [usize; 3] = std::array::from_fn(|k| e.row(ca[k], cb[k]));
                            let top: [usize; 3] = std::array::from_fn(|k| ca[k] + cb[k]);
                            let [ex, ey, ez]: [&[f64]; 3] = std::array::from_fn(|k| &e.e[k][at[k]..=at[k] + top[k] + 1]);
                            let [dx, dy, dz]: [&[f64]; 3] = std::array::from_fn(|k| &e.de[k][at[k]..=at[k] + top[k] + 1]);
                            for t in 0..=top[0] + 1 {
                                let (fx, gx) = (dd * ex[t], dd * dx[t]);
                                for u in 0..=top[1] + 1 {
                                    if t + u > order {
                                        break;
                                    }
                                    let (fxy, gxy, fgy) = (fx * ey[u], gx * ey[u], fx * dy[u]);
                                    for v in 0..=(top[2] + 1).min(order - t - u) {
                                        let k = place(t, u, v);
                                        h[0][k] += fxy * ez[v];
                                        h[1][k] += gxy * ez[v];
                                        h[2][k] += fgy * ez[v];
                                        h[3][k] += fxy * dz[v];
                                    }
                                }
                            }
                        }
                    }
                    if !attraction {
                        continue;
                    }
                    // How much of a unit charge's pull the product carries: its
                    // coefficients against the table's own size, `sqrt(p)` an
                    // order.
                    let root = c.p.sqrt();
                    let mut carried = 0.0f64;
                    for (q, h) in h.iter().enumerate() {
                        let mut sum = 0.0;
                        for (h, cell) in h.iter().zip(&orders().cells) {
                            sum += h.abs() * root.powi((cell[0] + cell[1] + cell[2]) as i32);
                        }
                        carried = carried.max(sum * if q == 0 { root } else { 1.0 });
                    }
                    if carried == 0.0 {
                        continue;
                    }
                    let centre = std::array::from_fn(|k| a.centre[k] - y.exponent / c.p * ab[k]);
                    // `h[0]` ends an order below the derivatives'.
                    let plain = &h[0][..entries(order - 1)];
                    if !ask.of(&lattice, c, order, centre, 2.0 * pi / c.p * carried, &near, Some((plain, &mut pull, &mut waves))) {
                        continue;
                    }
                    for k in 0..3 {
                        first[k] -= h[k + 1].iter().zip(&ask.table).map(|(h, t)| h * t).sum::<f64>();
                    }
                    for (h, up) in plain.iter().zip(&orders().up) {
                        for k in 0..3 {
                            whole[k] -= h * ask.table[up[k]];
                        }
                    }
                }
                for k in 0..3 {
                    g[owners[*i]][k] += first[k];
                    g[owners[*j]][k] += whole[k] - first[k];
                }
            }
        }
        (g, pull, waves)
    };
    let mut g = vec![[0.0; 3]; na];
    let mut waves = vec![[[0.0; 4]; 2]; lattice.weight.len()];
    for (part, pull, on) in parallel_interleaved(work.len(), &job) {
        for (x, y) in g.iter_mut().zip(&part) {
            for k in 0..3 {
                x[k] += y[k];
            }
        }
        for (x, y) in g.iter_mut().zip(&pull) {
            for k in 0..3 {
                x[k] += y[k];
            }
        }
        for (x, y) in waves.iter_mut().zip(&on) {
            for s in 0..2 {
                for q in 0..4 {
                    x[s][q] += y[s][q];
                }
            }
        }
    }
    // E = -sum_G weight(G) products(G) sum_C Z_C f(C): each nucleus's own term.
    let mut at = Waving::default();
    let none: [Vec<f64>; 3] = std::array::from_fn(|e| vec![1.0; lattice.powers[e].first().map_or(0, |p| p.len())]);
    for (c, (z, x)) in charges.iter().zip(atoms).enumerate() {
        at.stand(&lattice, *x, &none);
        for r in &lattice.runs {
            let gxy = [r.n[0] as f64 * lattice.step[0], r.n[1] as f64 * lattice.step[1]];
            let (fx, fy) = (at.along[0][r.n[0]], at.along[1][r.n[1]]);
            for k in 0..r.len {
                let (to, fz) = (&waves[r.from + k], at.along[2][k]);
                let gz = k as f64 * lattice.step[2];
                let mut sum = [0.0; 3];
                for s in 0..2 {
                    for q in 0..4 {
                        let (i, j) = (q / 2, q % 2);
                        // d cos = -g sin, d sin = g cos.
                        let slope = |f: [f64; 2], i: usize| if i == 0 { -f[1] } else { f[0] };
                        sum[0] += to[s][q] * gxy[0] * slope(fx, i) * fy[j] * fz[s];
                        sum[1] += to[s][q] * gxy[1] * fx[i] * slope(fy, j) * fz[s];
                        sum[2] += to[s][q] * gz * fx[i] * fy[j] * slope(fz, s);
                    }
                }
                for e in 0..3 {
                    g[c][e] -= z * lattice.weight[r.from + k] * sum[e];
                }
            }
        }
    }
    g
}

#[cfg(test)]
mod tests {
    use super::super::box_coulomb::{one_electron_gradient_by_shells, screened_attraction_by_shells};
    use super::*;
    use crate::electrons::basis::Shell;
    use crate::electrons::integrals::overlap_kinetic_block;
    use std::sync::atomic::{AtomicU8, Ordering};

    /// What [`Lattice::shorter`] is made to answer: 0 what it counts, 1 the
    /// nuclei one by one, 2 the vectors. Another test that meets it forced gets
    /// the same sums the other way.
    static FORCED: AtomicU8 = AtomicU8::new(0);

    pub(super) fn forced() -> Option<bool> {
        match FORCED.load(Ordering::Relaxed) {
            0 => None,
            way => Some(way == 2),
        }
    }

    fn worst(a: &[f64], b: &[f64]) -> f64 {
        assert_eq!(a.len(), b.len());
        a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
    }

    /// Three atoms, one outside the cell, with contracted shells that share
    /// primitives with bare ones, functions up to f, exponents from diffuse
    /// enough to meet their own images to 7, in a cell of three unlike edges.
    fn a_box() -> (Basis, Vec<usize>, Cell, Vec<[f64; 3]>, Vec<f64>) {
        let atoms = vec![[0.3, 0.1, -0.2], [0.1, 1.6, 1.0], [7.9, -1.3, 9.4]];
        let mut shells = Vec::new();
        let mut owner = Vec::new();
        let mut put = |atom: usize, shell: Shell| {
            shells.push(shell);
            owner.push(atom);
        };
        put(0, Shell::contracted(atoms[0], 0, vec![7.0, 2.1, 0.6], vec![0.4, 0.5, 0.3]));
        put(0, Shell::primitive(atoms[0], 0, 0.6));
        put(0, Shell::contracted(atoms[0], 1, vec![3.0, 0.7, 0.2], vec![0.2, 0.6, -0.4]));
        put(0, Shell::primitive(atoms[0], 1, 0.2));
        put(0, Shell::primitive(atoms[0], 2, 0.9));
        put(0, Shell::primitive(atoms[0], 3, 1.1));
        for k in 1..3 {
            put(k, Shell::contracted(atoms[k], 0, vec![4.0, 0.8, 0.15], vec![0.3, 0.5, 0.4]));
            put(k, Shell::primitive(atoms[k], 0, 0.15));
            put(k, Shell::primitive(atoms[k], 1, 0.5));
        }
        (Basis::new(shells), owner, Cell::of([7.0, 8.5, 9.5]), atoms, vec![8.0, 1.0, 1.5])
    }

    /// A symmetric matrix of numbers between -1 and 1.
    fn some_matrix(n: usize, mut seed: u64) -> Matrix {
        let mut m = Matrix::zeros(n);
        for i in 0..n {
            for j in 0..=i {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let x = (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0;
                (m.a[i * n + j], m.a[j * n + i]) = (x, x);
            }
        }
        m
    }

    /// The overlap and kinetic matrices are the shells' own, image by image, but
    /// for what [`NO_OVERLAP`] leaves out: 3.6e-13 and 1.3e-11, against 1.2e-15
    /// and 1.8e-15 with it at 60.
    #[test]
    fn overlaps_by_primitives_are_the_shells() {
        let (basis, _, cell, _, _) = a_box();
        let (s, t) = overlap_kinetic(&basis, &cell);
        let n = basis.size;
        let (mut s0, mut t0) = (vec![0.0; n * n], vec![0.0; n * n]);
        for (a, at) in basis.shells.iter().zip(&basis.offsets) {
            for (b, bt) in basis.shells.iter().zip(&basis.offsets) {
                for t in cell.images_within(std::array::from_fn(|e| b.centre[e] - a.centre[e]), 40.0) {
                    let mut moved = b.clone();
                    for e in 0..3 {
                        moved.centre[e] += t[e];
                    }
                    for (k, x) in overlap_kinetic_block(a, &moved).iter().enumerate() {
                        let at = (at + k / b.size()) * n + bt + k % b.size();
                        s0[at] += x[0];
                        t0[at] += x[1];
                    }
                }
            }
        }
        let off = [worst(&s.a, &s0), worst(&t.a, &t0)];
        println!("  overlap off by {:.1e}, kinetic by {:.1e}", off[0], off[1]);
        assert!(off[0] < 1e-12 && off[1] < 3e-11, "{off:?}");
    }

    /// The attraction and the gradient are the ones summed shell by shell and
    /// nucleus by nucleus, whether the nuclei are taken one by one, over the
    /// vectors, or as counted; with pairs left to the grid and without. The two
    /// ways leave out different things, so that each is the reference to this
    /// bounds what either leaves out.
    #[test]
    fn attraction_by_primitives_is_the_shells() {
        let (basis, owner, cell, atoms, charges) = a_box();
        let (d, w) = (some_matrix(basis.size, 7), some_matrix(basis.size, 11));
        for (omega, skip) in [(0.47, 0.0), (0.47, 0.55), (0.9, 0.0)] {
            let v0 = screened_attraction_by_shells(&basis, &cell, &atoms, &charges, omega, skip);
            let g0 = one_electron_gradient_by_shells(&basis, &cell, &atoms, &charges, omega, skip, &owner, &d, &w);
            let reach = 5.9 / omega;
            for way in [0, 1, 2] {
                FORCED.store(way, Ordering::Relaxed);
                let v = screened_attraction(&basis, &cell, &atoms, &charges, omega, reach, skip);
                let g = gradient(&basis, &cell, &atoms, &charges, omega, reach, skip, &owner, &d, &w);
                FORCED.store(0, Ordering::Relaxed);
                let off = [worst(&v.a, &v0.a), worst(g.as_flattened(), g0.as_flattened())];
                println!("  omega {omega}, below {skip}, way {way}: matrix off by {:.1e} (largest {:.0}), gradient by {:.1e} (largest {:.0})", off[0], v0.a.iter().fold(0.0f64, |m, x| m.max(x.abs())), off[1], g0.as_flattened().iter().fold(0.0f64, |m, x| m.max(x.abs())));
                assert!(off[0] < 1e-11 && off[1] < 1e-10, "omega {omega}, below {skip}, way {way}: {off:?}");
            }
        }
    }

    /// Whichever way is counted the shorter, both are used in a box like a
    /// liquid's: the test above would not see a count that always said one.
    #[test]
    fn a_box_uses_both_ways() {
        let (_, _, cell, atoms, charges) = a_box();
        let l = Lattice::new(&cell, &atoms, &charges, 0.47, 5.9 / 0.47, &[]);
        assert!(l.shorter(0.3, 2) && !l.shorter(2000.0, 2));
    }
}
