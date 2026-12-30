//! Relativity in a molecule or a box: what it adds to the electrons' one-electron operator.
//!
//! The owner's decision on E10 (30 December 2026, `docs/PLAY.md`): the exact two-component operator without spin, decoupled in
//! each free atom's own field and carried over atom by atom, for every element. **Off** unless
//! [`scf::Problem::relativistic`](super::scf::Problem::relativistic) says so. `runs/e8f/heavy/relativity.md` has what it was
//! chosen over, and by how much.
//!
//! # One matrix
//!
//! The Dirac equation without spin couples an electron's large part to a small one. A function `chi` is then two functions, its large
//! part `f` and its small one `g`, and between any two, of one atom or of many,
//!
//! ```text
//! h = <f|V|f'> + <f|T|g'> + <g|T|f'> - <g|T|g'> + <p g|V|p g'> / 4 c^2
//! ```
//!
//! What makes `f` and `g` of `chi` is found once in each free atom, over its own primitives ([`super::relativity::changes`]), in two pieces:
//!
//! ```text
//! f = chi + (motion alone, about chi's own centre) + sum_atoms E_atom <primitives of the atom|chi>
//! ```
//!
//! and `g` likewise with `G`. Motion alone changes a function wherever it is, so it is counted once. What an atom's *field* does it does to
//! every function that reaches it, a neighbour's too. Both halves were learned from two coppers: with an atom's changes on its own functions
//! only, a neighbour's tail in a nucleus's field had no renormalisation and the pair fell by hundreds of hartree; with the
//! motion in every atom's part, it was bound by a quarter too much. Against the whole molecule decoupled at once it is 0.001 kcal/mol
//! (water, HCl, Cl2, Cu2, two waters: `examples/dressed_molecules.rs`).
//!
//! What is added to the solvers' own `T - Z/r` is `h` less that and less the field that the live repulsion puts back:
//!
//! ```text
//! C = h - <c| T + U |c'>
//! ```
//!
//! `V` is the free atoms' whole potential, of a nucleus of its size and of the spin-free Dirac atom's electrons; `U` that of a point
//! nucleus, which is what the solvers have, and of the *two-component* density's electrons.
//!
//! **Both are neutral, and that is what makes this one matrix serve everywhere.** Nothing in `C` reaches further than an
//! atom does, so in a box it is a plain sum over images, whatever the box does about its electrostatics, and nothing in a
//! solver changes but the matrix it starts from. `E` and `G` do not change as atoms move, so the slope of `C` is the slope of
//! the integrals in it, the overlaps among them.
//!
//! # An atom's field as Gaussians
//!
//! The electrons' field is kept as Gaussian charges on the nucleus, `sum_k s_k erf(a_k^(1/2) r) / r`, whose integrals are the
//! nucleus's own with another exponent. **How well they fit matters little.** `E` and `G` are made in the *fitted* field, so the
//! decoupling is exact for the potential it is given; what is left of the misfit is what relativity does to it, some
//! `(Z/c)^2` of it. It is the difference between `V` and `U` that has to be right, and it is fitted by itself: fitted each for itself they
//! left a force on a water's hydrogens that changed sign with the exponents.
//!
//! The field is LDA's whatever the functional: it differs from PBE's by a potential of a few hundredths of a hartree, which again
//! only matters by what relativity does to it (measured: [`tests`]). So an element is dressed once and for every functional.

use super::atom;
use super::basis::{component_scale, components, primitive_norm, Basis};
use super::boys::boys_tabulated;
use super::functional::{evaluate, Functional};
use super::integrals::hermite_from_seeds;
use super::linalg::{eigh, product_nt_shared, Matrix};
use super::linear::periodic::{atoms_near, Cell, Part};
use super::relativity::{self, even_tempered, Nucleus, Occupation, Treatment, LIGHT};
use super::scf::{parallel_interleaved, Problem};
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

/// Whether what does not say has relativity: the elements' bases, the molecules made of them, and a basis grown on one. **The one
/// switch.** Off until the functional is changed, when everything stored is made again anyway (the owner's decision).
pub const BY_DEFAULT: bool = false;

/// Adds what relativity does to an isolated problem's one-electron matrix, where it is asked for.
pub(super) fn add_to(h: &mut Matrix, problem: &Problem) {
    if problem.relativistic {
        add(h, &Relativity::new(&problem.basis, &problem.nuclei, None).blocks().matrix(None));
    }
}

pub(super) fn add(to: &mut Matrix, what: &Matrix) {
    to.a.iter_mut().zip(&what.a).for_each(|(x, y)| *x += y);
}

/// A charge on a nucleus: its Gaussian's exponent (infinite for a point), and how much of it is in the
/// potential the electrons are decoupled in and in the one that is taken away. Repulsive is positive.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Charge {
    pub exponent: f64,
    pub decoupled: f64,
    pub taken: f64,
}

/// What an element's free atom brings to the operator. It does not depend on a basis.
#[derive(Debug, Clone, PartialEq)]
pub struct Dressing {
    pub z: u32,
    /// The nucleus's root-mean-square radius, bohr.
    pub radius: f64,
    pub charges: Vec<Charge>,
}

/// A nucleus's root-mean-square charge radius, bohr: `0.836 A^(1/3) + 0.570` femtometre, `A` the measured
/// atomic weight.
///
/// The line through the measured radii (electron scattering and muonic atoms) of Johnson and Soff, At. Data Nucl. Data Tables 33, 405
/// (1985), which the finite nuclei of relativistic chemistry are usually given (Visscher and Dyall, At. Data Nucl. Data Tables 67, 207, 1997).
/// A measured input, like the weight. Hydrogen's own is 0.84 fm and this says 1.41; hydrogen's energy does not feel either.
pub fn nuclear_radius(z: u32) -> f64 {
    let weight = crate::chem::elements::Element(z as u8).weight().expect("an element whose weight is known");
    (0.836 * weight.cbrt() + 0.570) / 52917.721_054_4
}

/// The most diffuse of an atom's charges and their ratio; the tightest is this many times `Z^2`. The levels of copper and tin and what
/// ionises them do not feel twice as many; a water's forces move by 3e-6 hartree a bohr between this and finer ones, the density of a neighbour's fitted cloud at the core
/// being what the sum of charges has least right. From 0.5 it is 2e-5 (`runs/e8f/heavy/relativity.md`, section 8).
const SOFTEST: f64 = 0.2;
const APART: f64 = 2.5;
const TIGHTEST: f64 = 20.0;

impl Dressing {
    /// An element's, made the first time it is asked for. The key is the element alone: nothing about
    /// the functional or the basis is in it.
    pub fn of(z: u32) -> Arc<Dressing> {
        static KNOWN: OnceLock<Mutex<HashMap<u32, Arc<Dressing>>>> = OnceLock::new();
        let known = KNOWN.get_or_init(|| Mutex::new(HashMap::new()));
        if let Some(d) = known.lock().expect("dressings").get(&z) {
            return d.clone();
        }
        let made = Arc::new(Dressing::derive(z));
        known.lock().expect("dressings").entry(z).or_insert(made).clone()
    }

    /// The free atom: its filling from the atom without relativity, on a generous basis; its field from the Dirac
    /// equation without spin at that filling; and the field its two-component density has.
    pub fn derive(z: u32) -> Dressing {
        let zf = z as f64;
        let mut electrons = ground(z);
        // One field for both spins, so the electrons in it are as many of either: what `own` finds in it is then the density it
        // is the field of. With copper's one s electron left on its own side that was 1 mHa out at every level.
        electrons.iter_mut().flatten().for_each(|x| *x = [0.5 * (x[0] + x[1]); 2]);
        let nucleus = Nucleus::Gaussian { rms: nuclear_radius(z) };
        let exponents: Vec<Vec<f64>> = (0..electrons.len()).map(|l| even_tempered(0.02, zf * zf * f64::min([1e6, 1e5, 1e3, 1e2, 1e2][l], 1e10 / (zf * zf)), 1.8)).collect();
        let lda = |a: f64, b: f64, x: f64, y: f64, w: f64| evaluate(Functional::Lda, a, b, x, y, w);
        const POINTS: usize = 300;
        let q = |treatment, frozen| relativity::Problem { z: zf, nucleus, light: LIGHT, treatment, exponents: &exponents, electrons: &electrons, xc: Some(&lda), frozen, replaced: None, contracted: None, points: POINTS };
        let whole = relativity::solve(&q(Treatment::SpinFree, None));
        assert!(whole.converged, "element {z}: the spin-free Dirac atom did not settle");
        let own = relativity::decoupled_field(&q(Treatment::TwoComponentInAtom, Some(&whole.field)));
        let r = relativity::radii(POINTS);
        let count = ((TIGHTEST * zf * zf / SOFTEST).ln() / APART.ln()).ceil() as i32;
        let exponents: Vec<f64> = (0..=count).map(|k| SOFTEST * APART.powi(k)).collect();
        // Its miss does harm at the nucleus, where a core function and its large part differ, as a potential; so `r V` is held harder there.
        let v = fitted(&exponents, &r, &whole.field.v, zf, |_, x| 1.0 / x.sqrt());
        // What the two differ by acts on the electrons as it is, so it is fitted by itself, and to what its miss is worth: the density
        // there, by Thomas and Fermi, and never less than a bond's.
        let by: Vec<f64> = own.v.iter().zip(&whole.field.v).map(|(u, v)| u - v).collect();
        let more = fitted(&exponents, &r, &by, 0.0, |k, x| x * x * (1.0 + (2.0 * (zf / x - whole.field.v[k]).max(0.0)).powf(1.5) / (3.0 * std::f64::consts::PI.powi(2))));
        let mut charges: Vec<Charge> = exponents.iter().zip(v.iter().zip(&more)).map(|(&exponent, (&decoupled, &more))| Charge { exponent, decoupled, taken: decoupled + more }).collect();
        let radius = nuclear_radius(z);
        charges.push(Charge { exponent: 1.5 / (radius * radius), decoupled: -zf, taken: 0.0 });
        charges.push(Charge { exponent: f64::INFINITY, decoupled: 0.0, taken: -zf });
        Dressing { z, radius, charges }
    }

    /// What is added to `T - Z/r` between the free atom's own radial functions of angular momentum `l`,
    /// each `[(exponent, c)]` over normalised primitives.
    pub fn between(&self, l: usize, functions: &[Vec<(f64, f64)>]) -> Matrix {
        self.over(l, functions, true).1
    }

    /// Their overlap, and the whole operator but the electrons' repulsion: `T - Z/r` and [`Dressing::between`]. By formula, since a
    /// relativistic atom has functions tighter than the atom solver's radial points can integrate the kinetic energy of.
    pub fn operator(&self, l: usize, functions: &[Vec<(f64, f64)>]) -> (Matrix, Matrix) {
        self.over(l, functions, false)
    }

    fn over(&self, l: usize, functions: &[Vec<(f64, f64)>], added: bool) -> (Matrix, Matrix) {
        let mut exponents: Vec<f64> = functions.iter().flatten().map(|t| t.0).collect();
        exponents.sort_by(f64::total_cmp);
        exponents.dedup();
        let (n, m) = (exponents.len(), functions.len());
        let decoupled: Vec<(f64, f64)> = self.charges.iter().filter(|c| c.decoupled != 0.0).map(|c| (c.exponent, c.decoupled)).collect();
        let taken: Vec<(f64, f64)> = self.charges.iter().filter(|c| c.taken != 0.0 && (added || c.exponent.is_finite())).map(|c| (c.exponent, c.taken)).collect();
        let [s, t, v, w] = relativity::radial_matrices(l, &exponents, &decoupled);
        let u = &relativity::radial_matrices(l, &exponents, &taken)[2];
        let mut over = vec![0.0; n * m];
        for (j, f) in functions.iter().enumerate() {
            for (a, c) in f {
                over[exponents.partition_point(|e| e < a) * m + j] += c;
            }
        }
        (super::linalg::congruence(&over, m, &s), relativity::added(&s, &t, &v, &w, u, added, LIGHT, &over))
    }
}

/// The electrons in each shell of the free atom, of the spin whose energy is least.
fn ground(z: u32) -> Occupation {
    let zf = z as f64;
    let exponents: Vec<Vec<f64>> = [(0.02, 1e4), (0.03, 1e2), (0.04, 10.0), (0.05, 2.0)].iter().map(|&(first, last)| even_tempered(first, last * zf * zf, 2.2)).collect();
    // As `element::derive` looks for it.
    let (mut best, mut u) = (None::<atom::Atom>, z % 2);
    while u <= z.min(8) {
        let a = atom::solve(zf, 0.5 * (zf + u as f64), 0.5 * (zf - u as f64), &exponents, Functional::Lda, 500, 1e-9);
        assert!(a.converged, "element {z} with {u} unpaired electrons did not settle");
        if best.as_ref().is_some_and(|b| a.energy > b.energy - 1e-7) {
            break;
        }
        best = Some(a);
        u += 2;
    }
    let mut out: Occupation = Vec::new();
    for (l, spin, _, share) in best.expect("some spin").levels.iter().filter(|x| x.3 > 0.0) {
        if out.len() <= *l {
            out.resize(l + 1, Vec::new());
        }
        let electrons = share * (2 * l + 1) as f64;
        // Levels come lowest first in each spin.
        match out[*l].iter_mut().find(|x| x[*spin] == 0.0) {
            Some(x) => x[*spin] = electrons,
            None => out[*l].push(if *spin == 0 { [electrons, 0.0] } else { [0.0, electrons] }),
        }
    }
    out
}

/// The amounts of Gaussian charges with these exponents, adding up to `z`, whose potential is nearest to `v` at the radii `r`,
/// each miss of `r v` counted `weight` times.
fn fitted(exponents: &[f64], r: &[f64], v: &[f64], z: f64, weight: impl Fn(usize, f64) -> f64) -> Vec<f64> {
    let k = exponents.len() - 1;
    let erf = |a: f64, r: f64| relativity::erf(a.sqrt() * r);
    // Each against the last, so that what they add up to stays.
    let row = |x: f64| -> Vec<f64> { (0..k).map(|i| erf(exponents[i], x) - erf(exponents[k], x)).collect() };
    let (mut a, mut b) = (Matrix::zeros(k), vec![0.0; k]);
    // Evenly in ln r, over where an atom is.
    for (at, (&x, &v)) in r.iter().zip(v).enumerate().filter(|(_, (x, _))| **x > 1e-7 && **x < 30.0) {
        let w = weight(at, x);
        let (f, target): (Vec<f64>, f64) = (row(x).iter().map(|f| w * f).collect(), w * (x * v - z * erf(exponents[k], x)));
        for i in 0..k {
            b[i] += f[i] * target;
            for j in 0..k {
                a.add(i, j, f[i] * f[j]);
            }
        }
    }
    let (e, u) = eigh(&a);
    let mut s = vec![0.0; k + 1];
    for q in (0..k).filter(|&q| e[q] > 1e-12 * e[k - 1]) {
        let along: f64 = (0..k).map(|i| u.get(i, q) * b[i]).sum::<f64>() / e[q];
        (0..k).for_each(|i| s[i] += along * u.get(i, q));
    }
    s[k] = z - s.iter().sum::<f64>();
    s
}

/// One shell of an atom's primitives.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Primitive {
    l: usize,
    exponent: f64,
    norm: f64,
    at: usize,
}

/// An atom's primitives, or those of them that matter to another.
struct Site {
    atom: usize,
    centre: [f64; 3],
    primitives: Vec<Primitive>,
    n: usize,
    /// Which of all the primitive functions each of these `n` is.
    index: Vec<usize>,
}

/// `a b^T`, rows of `k` each.
fn nt(a: &[f64], b: &[f64], k: usize) -> Vec<f64> {
    let (m, n) = (a.len() / k.max(1), b.len() / k.max(1));
    let mut out = vec![0.0; m * n];
    product_nt_shared(a, b, m, n, k, &mut out);
    out
}

/// The nuclei whose neighbourhood a sum is over: where each is, which atom, and its charges.
struct Near<'a> {
    atom: usize,
    centre: [f64; 3],
    charges: &'a [Charge],
}

/// A term of the potentials between two primitives below this, hartree, is left out. The matrix has its parts against each other and
/// would do with less; the slope has not: at 1e-10 it was 1e-8 hartree a bohr out, next to copper.
const LEAST: f64 = 1e-11;

/// A pair of primitives whose product is everywhere below this is left out.
const NO_PRODUCT: f64 = 1e-11;

/// Beyond this many times `1/2 F(T)`'s argument a Gaussian charge is a point to the last digit.
const POINT: f64 = 45.0;

/// One axis's expansions of a pair of primitives over Hermite Gaussians, `[i][j][t]`.
struct Axis {
    /// `i` to `la + 2`, `j` to `lb + 1`.
    e: Vec<f64>,
    rows: usize,
    long: usize,
    /// The product, and that of the two slopes, and with `forces` both with the first function's own slope by
    /// its centre in its place: `i` to `la`, `j` to `lb`.
    s: [Vec<f64>; 4],
}

impl Axis {
    fn new() -> Axis {
        Axis { e: Vec::new(), rows: 0, long: 0, s: Default::default() }
    }

    fn fill(&mut self, la: usize, lb: usize, a: f64, b: f64, ab: f64, forces: bool) {
        let p = a + b;
        let (imax, jmax) = (la + 1 + forces as usize, lb + 1);
        let (rows, long) = (jmax + 1, imax + jmax + 2);
        (self.rows, self.long) = (rows, long);
        self.e.clear();
        self.e.resize((imax + 1) * rows * long, 0.0);
        let e = &mut self.e;
        let at = |i: usize, j: usize| (i * rows + j) * long;
        e[0] = (-a * b / p * ab * ab).exp();
        let (pa, pb) = (-b / p * ab, a / p * ab);
        for i in 0..=imax {
            for j in 0..=jmax {
                if i + j == 0 {
                    continue;
                }
                let (from, x) = if i > 0 { (at(i - 1, j), pa) } else { (at(0, j - 1), pb) };
                for t in 0..=i + j {
                    let below = if t > 0 { e[from + t - 1] / (2.0 * p) } else { 0.0 };
                    e[at(i, j) + t] = below + x * e[from + t] + (t + 1) as f64 * e[from + t + 1];
                }
            }
        }
        let e = &self.e;
        // The first function's derivative by its coordinate, `i x^(i-1) - 2 a x^(i+1)`, the second's likewise; by the centre it is
        // the opposite.
        let slopes = |i: usize, j: usize, t: usize| {
            let (fi, fj) = (i as f64, j as f64);
            let low = |i: usize, j: usize| e[at(i, j) + t];
            let mut x = 4.0 * a * b * low(i + 1, j + 1);
            if i > 0 {
                x -= 2.0 * b * fi * low(i - 1, j + 1);
            }
            if j > 0 {
                x -= 2.0 * a * fj * low(i + 1, j - 1);
            }
            if i > 0 && j > 0 {
                x += fi * fj * low(i - 1, j - 1);
            }
            x
        };
        for (k, s) in self.s.iter_mut().enumerate().take(if forces { 4 } else { 2 }) {
            s.clear();
            s.resize((la + 1) * (lb + 1) * long, 0.0);
            for i in 0..=la {
                for j in 0..=lb {
                    for t in 0..(i + j + 4).min(long) {
                        let of = |i: usize| match k % 2 {
                            0 => e[at(i, j) + t],
                            _ => slopes(i, j, t),
                        };
                        s[(i * (lb + 1) + j) * long + t] = if k < 2 { of(i) } else { 2.0 * a * of(i + 1) - if i > 0 { i as f64 * of(i - 1) } else { 0.0 } };
                    }
                }
            }
        }
    }

    /// The numbers of kind `k` between components `i` and `j`, those that can differ from nothing.
    fn of(&self, k: usize, lb: usize, i: usize, j: usize) -> &[f64] {
        let from = (i * (lb + 1) + j) * self.long;
        &self.s[k][from..from + (i + j + 1 + 2 * (k % 2) + k / 2).min(self.long)]
    }
}

/// Working space of one worker.
struct Work {
    axes: [Axis; 3],
    seeds: [[f64; 32]; 2],
    scratch: Vec<f64>,
    one: Vec<f64>,
    tables: [Vec<f64>; 2],
}

impl Work {
    fn new() -> Work {
        Work { axes: std::array::from_fn(|_| Axis::new()), seeds: [[0.0; 32]; 2], scratch: Vec::new(), one: Vec::new(), tables: Default::default() }
    }

    /// The seeds of the two potentials' Hermite integrals for a product of exponent `p` centred `pc` from the charges, to order
    /// `most`; whether there is anything. `size` is how large the product is.
    fn seed(&mut self, most: usize, p: f64, pc: [f64; 3], charges: &[Charge], size: f64) -> bool {
        let d2 = pc[0] * pc[0] + pc[1] * pc[1] + pc[2] * pc[2];
        self.seeds = [[0.0; 32]; 2];
        let mut any = false;
        let theta = |c: &Charge| if c.exponent.is_infinite() { p } else { p * c.exponent / (p + c.exponent) };
        let mut f = [0.0f64; 32];
        // The charges seen as points, whose potential has a form of its own. All of them together are none. (Each spread one
        // was summed less a point at first, to the same end: a loose charge a hundredth of its own width away is there the
        // difference of two numbers 1e18 times it.)
        let mut points = [0.0; 2];
        for c in charges {
            let th = theta(c);
            let x = th * d2;
            let share = c.decoupled.abs().max(c.taken.abs());
            if x > POINT || x > 1.0 && size * share * (-x).exp() * (1.0 + x).powi(most as i32 / 2) < LEAST {
                points[0] += c.decoupled;
                points[1] += c.taken;
                continue;
            }
            any = true;
            boys_tabulated(most, x, &mut f);
            let mut by = (th / p).sqrt();
            for n in 0..=most {
                self.seeds[0][n] += c.decoupled * by * f[n];
                self.seeds[1][n] += c.taken * by * f[n];
                by *= -2.0 * th;
            }
        }
        if any && points != [0.0; 2] {
            // `(2n - 1)!! (-1)^n / d^(2n+1)`, over the prefactor every term has.
            let mut point = 0.5 * (std::f64::consts::PI / (p * d2)).sqrt();
            for n in 0..=most {
                self.seeds[0][n] += points[0] * point;
                self.seeds[1][n] += points[1] * point;
                point *= -((2 * n + 1) as f64) / d2;
            }
        }
        any
    }

    fn table(&mut self, k: usize, most: usize, pc: [f64; 3]) -> &[f64] {
        hermite_from_seeds(most, pc, &self.seeds[k], &mut self.scratch, &mut self.one);
        &self.one
    }
}

/// How large a product of two primitives is, for deciding what to leave out, their centres `r2` squared apart.
fn size(x: &Primitive, y: &Primitive, r2: f64) -> f64 {
    let p = x.exponent + y.exponent;
    // Of normalised functions the slopes' product is larger by the momenta, over `4 c^2`.
    let momenta = 1.0 + x.exponent.sqrt() * y.exponent.sqrt() / (LIGHT * LIGHT);
    // A loose function's angular factor at a tight one elsewhere is what it is there, not what it is over the product's width.
    let angular = |l: usize, other: f64| (1.0 / p + (other / p).powi(2) * r2).powf(0.5 * l as f64);
    x.norm * y.norm * (std::f64::consts::PI / p).powf(1.5) * angular(x.l, y.exponent) * angular(y.l, x.exponent) * momenta * (-x.exponent * y.exponent / p * r2).exp()
}

/// Whether two primitives have a product to speak of, `ab2` their centres' distance squared.
fn met(x: &Primitive, y: &Primitive, ab2: f64) -> bool {
    x.exponent * y.exponent / (x.exponent + y.exponent) * ab2 < 40.0 && size(x, y, ab2) > NO_PRODUCT
}

/// The kinetic energy, `V`, `p V p`, `U` and the overlap between the primitives of `a` and of `b` moved by `shift`.
fn between(a: &Site, b: &Site, shift: [f64; 3], near: &[Near], work: &mut Work) -> [Vec<f64>; 5] {
    let mut out: [Vec<f64>; 5] = std::array::from_fn(|_| vec![0.0; a.n * b.n]);
    let ab: [f64; 3] = std::array::from_fn(|k| a.centre[k] - b.centre[k] - shift[k]);
    let ab2 = ab.iter().map(|x| x * x).sum::<f64>();
    let parts: Vec<Vec<[usize; 3]>> = (0..=a.primitives.iter().chain(&b.primitives).map(|x| x.l).max().unwrap_or(0)).map(components).collect();
    for x in &a.primitives {
        for y in &b.primitives {
            if !met(x, y, ab2) {
                continue;
            }
            let p = x.exponent + y.exponent;
            for k in 0..3 {
                work.axes[k].fill(x.l, y.l, x.exponent, y.exponent, ab[k], false);
            }
            let centre: [f64; 3] = std::array::from_fn(|k| a.centre[k] - y.exponent / p * ab[k]);
            let most = x.l + y.l + 2;
            let w = most + 1;
            work.tables.iter_mut().for_each(|t| {
                t.clear();
                t.resize(w * w * w, 0.0);
            });
            let large = size(x, y, ab2) * p.sqrt();
            for c in near {
                let pc = std::array::from_fn(|k| centre[k] - c.centre[k]);
                if work.seed(most, p, pc, c.charges, large) {
                    for k in 0..2 {
                        work.table(k, most, pc);
                        let (one, table) = (&work.one, &mut work.tables[k]);
                        table.iter_mut().zip(one).for_each(|(t, o)| *t += o);
                    }
                }
            }
            let (volume, attraction) = ((std::f64::consts::PI / p).powf(1.5), 2.0 * std::f64::consts::PI / p);
            for (ka, ca) in parts[x.l].iter().enumerate() {
                for (kb, cb) in parts[y.l].iter().enumerate() {
                    let norm = x.norm * y.norm * component_scale(x.l, *ca) * component_scale(y.l, *cb);
                    let of: [[&[f64]; 2]; 3] = std::array::from_fn(|k| [work.axes[k].of(0, y.l, ca[k], cb[k]), work.axes[k].of(1, y.l, ca[k], cb[k])]);
                    let sum = |table: &[f64], x: &[f64], y: &[f64], z: &[f64]| -> f64 {
                        let mut s = 0.0;
                        for (t, x) in x.iter().enumerate() {
                            for (u, y) in y.iter().enumerate() {
                                let row = &table[(t * w + u) * w..];
                                s += x * y * z.iter().zip(row).map(|(z, r)| z * r).sum::<f64>();
                            }
                        }
                        s
                    };
                    let [sx, sy, sz] = of;
                    let at = (x.at + ka) * b.n + y.at + kb;
                    out[0][at] = 0.5 * norm * volume * (sx[1][0] * sy[0][0] * sz[0][0] + sx[0][0] * sy[1][0] * sz[0][0] + sx[0][0] * sy[0][0] * sz[1][0]);
                    out[4][at] = norm * volume * sx[0][0] * sy[0][0] * sz[0][0];
                    out[1][at] = norm * attraction * sum(&work.tables[0], sx[0], sy[0], sz[0]);
                    out[2][at] = norm * attraction * (sum(&work.tables[0], sx[1], sy[0], sz[0]) + sum(&work.tables[0], sx[0], sy[1], sz[0]) + sum(&work.tables[0], sx[0], sy[0], sz[1]));
                    out[3][at] = norm * attraction * sum(&work.tables[1], sx[0], sy[0], sz[0]);
                }
            }
        }
    }
    out
}

/// The slope of `sum P_T T + P_V V + P_W pVp + P_U U + P_S S` between two sites' primitives, by the first one's
/// centre and by each nucleus near; by the second's it is less all of those.
fn slope(a: &Site, b: &Site, shift: [f64; 3], near: &[Near], density: &[Vec<f64>; 5], work: &mut Work, pull: &mut [[f64; 3]]) -> [f64; 3] {
    let mut first = [0.0; 3];
    let ab: [f64; 3] = std::array::from_fn(|k| a.centre[k] - b.centre[k] - shift[k]);
    let ab2 = ab.iter().map(|x| x * x).sum::<f64>();
    let parts: Vec<Vec<[usize; 3]>> = (0..=a.primitives.iter().chain(&b.primitives).map(|x| x.l).max().unwrap_or(0)).map(components).collect();
    // Hermite densities seen by `V` and by `U`: as they are, and with the first centre moving along each axis.
    let mut seen: [[Vec<f64>; 4]; 2] = Default::default();
    for x in &a.primitives {
        for y in &b.primitives {
            if !met(x, y, ab2) {
                continue;
            }
            let p = x.exponent + y.exponent;
            for k in 0..3 {
                work.axes[k].fill(x.l, y.l, x.exponent, y.exponent, ab[k], true);
            }
            let centre: [f64; 3] = std::array::from_fn(|k| a.centre[k] - y.exponent / p * ab[k]);
            let most = x.l + y.l + 3;
            let w = most + 1;
            seen.iter_mut().flatten().for_each(|s| {
                s.clear();
                s.resize(w * w * w, 0.0);
            });
            let (volume, attraction) = ((std::f64::consts::PI / p).powf(1.5), 2.0 * std::f64::consts::PI / p);
            let mut heaviest = 0.0f64;
            for (ka, ca) in parts[x.l].iter().enumerate() {
                for (kb, cb) in parts[y.l].iter().enumerate() {
                    let norm = x.norm * y.norm * component_scale(x.l, *ca) * component_scale(y.l, *cb);
                    let at = (x.at + ka) * b.n + y.at + kb;
                    let [dt, dv, dw, du, ds] = std::array::from_fn(|k| norm * density[k][at]);
                    heaviest = heaviest.max(density[1..4].iter().map(|d| d[at].abs()).fold(0.0, f64::max));
                    let of = |axis: usize, kind: usize| work.axes[axis].of(kind, y.l, ca[axis], cb[axis]);
                    for moving in 0..4 {
                        // Which expansion each axis has, with one axis's slopes or none, and the moving one's own.
                        let kind = |axis: usize, sloped: usize| (axis == sloped) as usize + if moving == axis + 1 { 2 } else { 0 };
                        let mut put = |to: usize, by: f64, sloped: usize| {
                            let [x, y, z] = std::array::from_fn(|k| of(k, kind(k, sloped)));
                            for (t, x) in x.iter().enumerate() {
                                for (u, y) in y.iter().enumerate() {
                                    let row = &mut seen[to][moving][(t * w + u) * w..];
                                    row.iter_mut().zip(z).for_each(|(r, z)| *r += by * x * y * z);
                                }
                            }
                        };
                        put(0, dv, 3);
                        put(1, du, 3);
                        (0..3).for_each(|sloped| put(0, dw, sloped));
                        if moving > 0 {
                            let kinetic: f64 = (0..3).map(|sloped| (0..3).map(|k| of(k, kind(k, sloped))[0]).product::<f64>()).sum();
                            let product: f64 = (0..3).map(|k| of(k, kind(k, 3))[0]).product();
                            first[moving - 1] += volume * (0.5 * dt * kinetic + ds * product);
                        }
                    }
                }
            }
            // A tight function's own slope is steeper.
            let large = size(x, y, ab2) * p.sqrt() * heaviest * (1.0 + x.exponent).sqrt();
            if large < LEAST {
                continue;
            }
            for c in near {
                let pc = std::array::from_fn(|k| centre[k] - c.centre[k]);
                if !work.seed(most, p, pc, c.charges, large) {
                    continue;
                }
                for (k, seen) in seen.iter().enumerate() {
                    let table = work.table(k, most, pc);
                    for (e, moved) in seen[1..].iter().enumerate() {
                        first[e] += attraction * moved.iter().zip(table).map(|(d, r)| d * r).sum::<f64>();
                    }
                    // The nucleus moving: the product's centre moving the other way.
                    let next = [w * w, w, 1];
                    for (at, d) in seen[0].iter().enumerate().filter(|(_, d)| **d != 0.0) {
                        for e in 0..3 {
                            if at + next[e] < table.len() {
                                pull[c.atom][e] -= attraction * d * table[at + next[e]];
                            }
                        }
                    }
                }
            }
        }
    }
    first
}

/// The integrals between two atoms' primitives, one image of the second: those with a product.
struct Block {
    a: usize,
    b: usize,
    shift: [f64; 3],
    rows: Vec<usize>,
    columns: Vec<usize>,
    /// As [`between`] has them.
    values: [Vec<f64>; 5],
}

/// What an atom changes of a function by its overlaps with the atom's primitives, from the `from`-th on (`relativity::changes`).
struct Changes {
    from: usize,
    n: usize,
    of: Arc<Changed>,
}

/// An atom's `[E, G]`. A function of one centre has its `free` part, what its motion alone does to it, once and from its own centre;
/// `field` is the rest, which the atom does to every function that overlaps it. (With the free part in what each atom
/// does to its neighbours' functions, two coppers held together a quarter too hard.)
struct Changed {
    /// Times the overlaps between the site's own primitives: of a function's sum of them.
    free: [Matrix; 2],
    field: [Matrix; 2],
}

/// What relativity adds to a problem's one-electron operator ([`self`]).
pub struct Relativity {
    sites: Vec<Site>,
    changes: Vec<Changes>,
    centres: Vec<[f64; 3]>,
    dressings: Vec<Option<Arc<Dressing>>>,
    /// The box, its functions' turning set aside.
    cell: Option<Cell>,
    /// The basis's functions, a wave's once, and the primitives.
    size: usize,
    primitives: usize,
    /// A row of the primitives for each function.
    functions: Vec<f64>,
    /// Their large and small parts, free.
    free: [Vec<f64>; 2],
    work: Vec<(usize, usize, [f64; 3])>,
}

/// The functions of one way of turning, a wave's its cosines and then its sines.
struct Way {
    n: usize,
    primitives: usize,
    whole: Vec<f64>,
    large: Vec<f64>,
    small: Vec<f64>,
    /// `(V large + T small)` and `(T large + (W / 4 c^2 - T) small)`, a row each function.
    on_large: Vec<f64>,
    on_small: Vec<f64>,
}

impl Relativity {
    /// Of `basis` round `nuclei`, in a box or not. Of functions that are waves over a crystal the basis is given as the
    /// solver has it, every shell twice.
    pub fn new(basis: &Basis, nuclei: &[(f64, [f64; 3])], cell: Option<&Cell>) -> Relativity {
        let shells = if cell.is_some_and(|c| c.wave.is_some()) { basis.shells.len() / 2 } else { basis.shells.len() };
        let size = basis.offsets.get(shells).copied().unwrap_or(basis.size);
        let dressings: Vec<Option<Arc<Dressing>>> = nuclei.iter().map(|(z, _)| (*z > 0.0).then(|| Dressing::of(z.round() as u32))).collect();
        let mut on: Vec<Vec<usize>> = vec![Vec::new(); nuclei.len()];
        for (i, sh) in basis.shells[..shells].iter().enumerate() {
            on[nuclei.iter().position(|(_, x)| *x == sh.centre).expect("every shell on a nucleus")].push(i);
        }
        let (mut sites, mut changes): (Vec<Site>, Vec<Changes>) = Default::default();
        let mut all = 0;
        for (atom, of) in on.iter().enumerate().filter(|(_, of)| !of.is_empty()) {
            let mut primitives: Vec<Primitive> = Vec::new();
            let mut n = 0;
            for sh in of.iter().map(|&i| &basis.shells[i]) {
                for &exponent in &sh.exponents {
                    if !primitives.iter().any(|p| p.l == sh.l && p.exponent == exponent) {
                        primitives.push(Primitive { l: sh.l, exponent, norm: primitive_norm(exponent, sh.l), at: n });
                        n += sh.size();
                    }
                }
            }
            let site = Site { atom, centre: nuclei[atom].1, primitives, n, index: (all..all + n).collect() };
            all += n;
            // Atoms of one element with the same primitives are the same.
            let alike = changes.iter().find(|c| {
                let other = sites.iter().find(|s: &&Site| s.index[0] == c.from).expect("its site");
                nuclei[other.atom].0 == nuclei[atom].0 && other.primitives == site.primitives
            });
            let of = alike.map(|c| c.of.clone()).unwrap_or_else(|| Arc::new(site.changes(dressings[atom].as_deref())));
            changes.push(Changes { from: site.index[0], n, of });
            sites.push(site);
        }
        let mut functions = vec![0.0; size * all];
        for (site, of) in sites.iter().zip(on.iter().filter(|of| !of.is_empty())) {
            for &i in of {
                let sh = &basis.shells[i];
                for (exponent, c) in sh.exponents.iter().zip(&sh.coefficients) {
                    let p = site.primitives.iter().find(|p| p.l == sh.l && p.exponent == *exponent).expect("put there above");
                    (0..sh.size()).for_each(|k| functions[(basis.offsets[i] + k) * all + site.index[p.at] + k] += c / p.norm);
                }
            }
        }
        let free = [0, 1].map(|part| {
            let mut out = functions.clone();
            for c in &changes {
                let m = &c.of.free[part];
                for (from, to) in functions.chunks_exact(all).zip(out.chunks_exact_mut(all)) {
                    for (x, m) in from[c.from..c.from + c.n].iter().zip(m.a.chunks_exact(c.n)).filter(|(x, _)| **x != 0.0) {
                        to[c.from..c.from + c.n].iter_mut().zip(m).for_each(|(o, m)| *o += x * m);
                    }
                }
            }
            out
        });
        let cell = cell.map(|c| Cell::of(c.lengths));
        let mut work = Vec::new();
        for (i, a) in sites.iter().enumerate() {
            for (j, b) in sites.iter().enumerate().skip(i) {
                let least = |s: &Site| s.primitives.iter().map(|p| p.exponent).fold(f64::INFINITY, f64::min);
                let (x, y) = (least(a), least(b));
                let d: [f64; 3] = std::array::from_fn(|k| b.centre[k] - a.centre[k]);
                let reach = (40.0 * (x + y) / (x * y)).sqrt();
                let shifts = match &cell {
                    Some(c) => c.images_within(d, reach),
                    None => if d.iter().map(|x| x * x).sum::<f64>() <= reach * reach { vec![[0.0; 3]] } else { Vec::new() },
                };
                work.extend(shifts.into_iter().filter(|t| {
                    let ab2 = (0..3).map(|k| (d[k] + t[k]).powi(2)).sum();
                    a.primitives.iter().any(|x| b.primitives.iter().any(|y| met(x, y, ab2)))
                }).map(|t| (i, j, t)));
            }
        }
        Relativity { sites, changes, centres: nuclei.iter().map(|x| x.1).collect(), dressings, cell, size, primitives: all, functions, free, work }
    }

    /// The nuclei whose charges can be told from points by a product of two sites' functions.
    fn near(&self, a: &Site, b: &Site, shift: [f64; 3]) -> Vec<Near<'_>> {
        let least = |s: &Site| s.primitives.iter().map(|p| p.exponent).fold(f64::INFINITY, f64::min);
        let p = least(a) + least(b);
        let ab: [f64; 3] = std::array::from_fn(|k| a.centre[k] - b.centre[k] - shift[k]);
        let mid: [f64; 3] = std::array::from_fn(|k| a.centre[k] - 0.5 * ab[k]);
        // Terms fall as exp(-theta d^2) from no more than a few hundred hartree: 40 is past LEAST.
        let reach = 0.5 * ab.iter().map(|x| x * x).sum::<f64>().sqrt() + (40.0 * (p + SOFTEST) / (p * SOFTEST)).sqrt();
        let found: Vec<(usize, [f64; 3])> = match &self.cell {
            Some(c) => atoms_near(c, &self.centres, mid, reach).into_iter().map(|x| (x.0, x.1)).collect(),
            None => self.centres.iter().enumerate().filter(|(_, x)| (0..3).map(|k| (x[k] - mid[k]).powi(2)).sum::<f64>() <= reach * reach).map(|(i, x)| (i, *x)).collect(),
        };
        found.into_iter().filter_map(|(atom, centre)| self.dressings[atom].as_ref().map(|d| Near { atom, centre, charges: &d.charges })).collect()
    }

    /// The two sites of a piece of work, with what of each meets the other.
    fn pair(&self, k: usize) -> (Site, Site, [f64; 3]) {
        let (i, j, shift) = self.work[k];
        (self.sites[i].beside(&self.sites[j], shift, 1.0), self.sites[j].beside(&self.sites[i], shift, -1.0), shift)
    }

    /// Every pair's integrals. In a box these serve all its ways of turning.
    pub fn blocks(&self) -> Blocks<'_> {
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            let mut w = Work::new();
            idx.map(|k| {
                let (a, b, shift) = self.pair(k);
                let values = between(&a, &b, shift, &self.near(&a, &b, shift), &mut w);
                (k, Block { a: self.work[k].0, b: self.work[k].1, shift, rows: a.index, columns: b.index, values })
            }).collect::<Vec<_>>()
        };
        let mut all: Vec<(usize, Block)> = parallel_interleaved(self.work.len(), &job).into_iter().flatten().collect();
        all.sort_by_key(|x| x.0);
        Blocks { of: self, all: all.into_iter().map(|x| x.1).collect() }
    }

    /// The slope of `sum_ways tr(D C)` by where each atom is: `ways` are the cells the functions turn by, or none, and each
    /// way's density of both spins, already weighed.
    ///
    /// `C` is a sum of products of the integrals between primitives; what each integral is multiplied by in the energy is worked out way by way, and
    /// their slopes are then taken once.
    pub fn gradient(&self, ways: &[(Option<Cell>, &Matrix)]) -> Vec<[f64; 3]> {
        let blocks = self.blocks();
        let mut densities: Vec<[Vec<f64>; 5]> = blocks.all.iter().map(|b| std::array::from_fn(|_| vec![0.0; b.values[0].len()])).collect();
        for (cell, d) in ways {
            let way = blocks.way(cell.as_ref(), None);
            let k = way.primitives;
            // Rows of the functions times the density.
            let times = |rows: &[f64]| -> Vec<f64> {
                let mut out = vec![0.0; way.n * k];
                let by: Vec<f64> = (0..k).flat_map(|p| (0..way.n).map(move |f| (f, p))).map(|(f, p)| rows[f * k + p]).collect();
                product_nt_shared(&d.a, &by, way.n, k, way.n, &mut out);
                out
            };
            let over = |a: &[f64], b: &[f64]| -> Vec<f64> { nt(&transposed(a, k), &transposed(b, k), way.n) };
            let (large, small, whole) = (times(&way.large), times(&way.small), times(&way.whole));
            let ll = over(&way.large, &large);
            let mixed = over(&way.small, &large);
            let ss = over(&way.small, &small);
            let plain = over(&way.whole, &whole);
            // By way of the overlaps: the large and small parts have those in them.
            let changed: Vec<f64> = blocks.of.changed(&way.on_large, k, false, true).iter().zip(blocks.of.changed(&way.on_small, k, true, true)).map(|(x, y)| x + y).collect();
            let overlaps = over(&whole, &changed);
            let of = |which: usize, i: usize, j: usize| -> f64 {
                let (at, back) = (i * k + j, j * k + i);
                match which {
                    0 => mixed[at] + mixed[back] - ss[at] - plain[at],
                    1 => ll[at],
                    2 => ss[at] / (4.0 * LIGHT * LIGHT),
                    3 => -plain[at],
                    _ => overlaps[at] + overlaps[back],
                }
            };
            let n = self.primitives;
            let one = |idx: &mut dyn Iterator<Item = usize>| -> Vec<(usize, [Vec<f64>; 5])> {
                idx.map(|at| {
                    let b = &blocks.all[at];
                    let (cos, sin) = turned(cell, b.shift);
                    let twice = if b.a == b.b { 1.0 } else { 2.0 };
                    (at, std::array::from_fn(|which| b.rows.iter().flat_map(|&i| b.columns.iter().map(move |&j| (i, j))).map(|(i, j)| twice * match sin {
                        None => cos * of(which, i, j),
                        Some(sin) => cos * (of(which, i, j) + of(which, n + i, n + j)) + sin * (of(which, i, n + j) - of(which, n + i, j)),
                    }).collect()))
                }).collect()
            };
            for (at, more) in parallel_interleaved(blocks.all.len(), &one).into_iter().flatten() {
                densities[at].iter_mut().zip(&more).for_each(|(d, m)| d.iter_mut().zip(m).for_each(|(d, m)| *d += m));
            }
        }
        let atoms = self.centres.len();
        let job = |idx: &mut dyn Iterator<Item = usize>| {
            let mut w = Work::new();
            idx.map(|k| {
                let (a, b, shift) = self.pair(k);
                let mut g = vec![[0.0; 3]; atoms];
                let first = slope(&a, &b, shift, &self.near(&a, &b, shift), &densities[k], &mut w, &mut g);
                for e in 0..3 {
                    let nuclei: f64 = g.iter().map(|x| x[e]).sum();
                    g[a.atom][e] += first[e];
                    g[b.atom][e] -= first[e] + nuclei;
                }
                (k, g)
            }).collect::<Vec<_>>()
        };
        let mut all: Vec<(usize, Vec<[f64; 3]>)> = parallel_interleaved(self.work.len(), &job).into_iter().flatten().collect();
        all.sort_by_key(|x| x.0);
        let mut out = vec![[0.0; 3]; atoms];
        for (_, g) in &all {
            out.iter_mut().zip(g).for_each(|(o, g)| (0..3).for_each(|e| o[e] += g[e]));
        }
        out
    }

    /// Every atom's `E`, or its `G`, on each row `o` of `rows`: `M o`, or `M^T o` where `back` says so, which is how a slope by `o` comes
    /// (`E` is symmetric and `G` is not). `k` numbers a row, all the primitives once or twice.
    fn changed(&self, rows: &[f64], k: usize, small: bool, back: bool) -> Vec<f64> {
        let mut out = vec![0.0; rows.len()];
        for (row, to) in rows.chunks_exact(k).zip(out.chunks_exact_mut(k)) {
            for part in 0..k / self.primitives {
                for c in &self.changes {
                    let from = part * self.primitives + c.from;
                    let m = &c.of.field[small as usize];
                    let (row, to) = (&row[from..from + c.n], &mut to[from..from + c.n]);
                    for (i, m) in m.a.chunks_exact(c.n).enumerate() {
                        if back {
                            to.iter_mut().zip(m).for_each(|(o, m)| *o += row[i] * m);
                        } else {
                            to[i] += row.iter().zip(m).map(|(x, m)| x * m).sum::<f64>();
                        }
                    }
                }
            }
        }
        out
    }
}

/// `a`, rows of `k`, by columns.
fn transposed(a: &[f64], k: usize) -> Vec<f64> {
    let n = a.len() / k.max(1);
    let mut out = vec![0.0; a.len()];
    for (i, row) in a.chunks_exact(k).enumerate() {
        row.iter().enumerate().for_each(|(p, x)| out[p * n + i] = *x);
    }
    out
}

/// What a function's image `t` away is times: the cosine, and of a wave the sine as well.
fn turned(cell: &Option<Cell>, t: [f64; 3]) -> (f64, Option<f64>) {
    match cell {
        None => (1.0, None),
        Some(c) => match c.wave {
            None => (c.sign(t), None),
            Some((by, _)) => {
                let part = |part| Cell { wave: Some((by, part)), ..*c }.sign(t);
                (part(Part::Cosine), Some(part(Part::Sine)))
            }
        },
    }
}

/// The integrals between every pair of atoms' primitives.
pub struct Blocks<'a> {
    of: &'a Relativity,
    all: Vec<Block>,
}

impl Blocks<'_> {
    /// `sum by[k] values[k]` between all the primitives, for functions that turn as the cell says.
    fn sum(&self, by: [f64; 5], cell: Option<&Cell>) -> Matrix {
        let n = self.of.primitives;
        let twice = cell.is_some_and(|c| c.wave.is_some());
        let mut out = Matrix::zeros(if twice { 2 * n } else { n });
        let width = out.n;
        for block in &self.all {
            let (cos, sin) = turned(&cell.copied(), block.shift);
            for (p, &f) in block.rows.iter().enumerate() {
                for (q, &g) in block.columns.iter().enumerate() {
                    let x: f64 = by.iter().zip(&block.values).filter(|(b, _)| **b != 0.0).map(|(b, v)| b * v[p * block.columns.len() + q]).sum();
                    // An atom with its own images has each pair from either side already.
                    for (f, g, side) in [(f, g, 1.0), (g, f, -1.0)].into_iter().take(1 + (block.a != block.b) as usize) {
                        out.a[f * width + g] += cos * x;
                        if let Some(sin) = sin {
                            out.a[(n + f) * width + n + g] += cos * x;
                            out.a[f * width + n + g] += side * sin * x;
                            out.a[(n + f) * width + g] -= side * sin * x;
                        }
                    }
                }
            }
        }
        out
    }

    /// The functions' large and small parts and what the operator makes of them; into `plain`, if it is given, `T + U` between them.
    fn way(&self, cell: Option<&Cell>, plain: Option<&mut Vec<f64>>) -> Way {
        let r = self.of;
        let doubled = 1 + cell.is_some_and(|c| c.wave.is_some()) as usize;
        let (n, k) = (doubled * r.size, doubled * r.primitives);
        let laid = |rows: &[f64]| {
            let mut out = vec![0.0; n * k];
            for part in 0..doubled {
                for f in 0..r.size {
                    let from = (part * r.size + f) * k + part * r.primitives;
                    out[from..from + r.primitives].copy_from_slice(&rows[f * r.primitives..(f + 1) * r.primitives]);
                }
            }
            out
        };
        let whole = laid(&r.functions);
        let onto = |rows: &[f64], m: &Matrix| nt(rows, &m.a, k);
        let plus = |x: Vec<f64>, y: &[f64]| -> Vec<f64> { x.iter().zip(y).map(|(x, y)| x + y).collect() };
        let overlaps = onto(&whole, &self.sum([0.0, 0.0, 0.0, 0.0, 1.0], cell));
        let (large, small) = (plus(r.changed(&overlaps, k, false, false), &laid(&r.free[0])), plus(r.changed(&overlaps, k, true, false), &laid(&r.free[1])));
        let t = self.sum([1.0, 0.0, 0.0, 0.0, 0.0], cell);
        let on_large = plus(onto(&large, &self.sum([0.0, 1.0, 0.0, 0.0, 0.0], cell)), &onto(&small, &t));
        let on_small = plus(onto(&large, &t), &onto(&small, &self.sum([-1.0, 0.0, 1.0 / (4.0 * LIGHT * LIGHT), 0.0, 0.0], cell)));
        if let Some(plain) = plain {
            *plain = nt(&onto(&whole, &self.sum([1.0, 0.0, 0.0, 1.0, 0.0], cell)), &whole, k);
        }
        Way { n, primitives: k, whole, large, small, on_large, on_small }
    }

    /// What relativity adds over the basis, for functions that turn as the cell says.
    pub fn matrix(&self, cell: Option<&Cell>) -> Matrix {
        let mut plain = Vec::new();
        let w = self.way(cell, Some(&mut plain));
        let (x, y) = (nt(&w.on_large, &w.large, w.primitives), nt(&w.on_small, &w.small, w.primitives));
        let mut out = Matrix::zeros(w.n);
        for i in 0..w.n {
            for j in 0..w.n {
                // Symmetric but for rounding, which is taken out.
                let of = |at: usize| x[at] + y[at] - plain[at];
                out.a[i * w.n + j] = 0.5 * (of(i * w.n + j) + of(j * w.n + i));
            }
        }
        out
    }

    /// The same with the whole molecule decoupled at once in its atoms' fields, which is what the atoms' own changes stand in for. For isolated
    /// molecules, and for measuring: it is the cube of all the primitives, and has no slope here.
    pub fn exact(&self) -> Matrix {
        let of = |k: usize| self.sum(std::array::from_fn(|i| (i == k) as usize as f64), None);
        let over = transposed(&self.of.functions, self.of.primitives);
        relativity::added(&of(4), &of(0), &of(1), &of(2), &of(3), true, LIGHT, &over)
    }
}

impl Site {
    /// This one with only the primitives that have a product with any of `other`'s, which is `way` times `shift` from where it is stated.
    /// Most of a box's images meet by their loosest functions alone.
    fn beside(&self, other: &Site, shift: [f64; 3], way: f64) -> Site {
        let ab2 = (0..3).map(|k| (other.centre[k] + way * shift[k] - self.centre[k]).powi(2)).sum();
        let mut out = Site { atom: self.atom, centre: self.centre, primitives: Vec::new(), n: 0, index: Vec::new() };
        for p in self.primitives.iter().filter(|x| other.primitives.iter().any(|y| met(x, y, ab2))) {
            let size = (p.l + 1) * (p.l + 2) / 2;
            out.index.extend(&self.index[p.at..p.at + size]);
            out.primitives.push(Primitive { at: out.n, ..*p });
            out.n += size;
        }
        out
    }

    /// What the atom by itself changes of a function; a place without a nucleus has no field.
    fn changes(&self, dressing: Option<&Dressing>) -> Changed {
        let n = self.n;
        let near: Vec<Near> = dressing.iter().map(|d| Near { atom: self.atom, centre: self.centre, charges: &d.charges }).collect();
        let [t, v, w, _, s] = between(self, self, [0.0; 3], &near, &mut Work::new());
        // Nothing couples functions that a mirror through the atom changes differently.
        let kinds: Vec<usize> = self.primitives.iter().flat_map(|p| components(p.l)).map(|c| c[0] % 2 + 2 * (c[1] % 2) + 4 * (c[2] % 2)).collect();
        let mut out = Changed { free: [Matrix::zeros(n), Matrix::zeros(n)], field: [Matrix::zeros(n), Matrix::zeros(n)] };
        for kind in 0..8 {
            let of: Vec<usize> = (0..n).filter(|&i| kinds[i] == kind).collect();
            if of.is_empty() {
                continue;
            }
            let k = of.len();
            let cut = |x: &[f64]| Matrix { n: k, a: of.iter().flat_map(|&i| of.iter().map(move |&j| x[i * n + j])).collect() };
            let (s, t, none) = (cut(&s), cut(&t), Matrix::zeros(k));
            let whole = relativity::changes(&s, &t, &cut(&v), &cut(&w), LIGHT);
            let alone = relativity::changes(&s, &t, &none, &none, LIGHT);
            for (part, (whole, alone)) in [(whole.0, alone.0), (whole.1, alone.1)].into_iter().enumerate() {
                let once = s.mul(&alone);
                for (p, &i) in of.iter().enumerate() {
                    for (q, &j) in of.iter().enumerate() {
                        out.free[part].set(i, j, once.get(p, q));
                        out.field[part].set(i, j, whole.get(p, q) - alone.get(p, q));
                    }
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each of the five integrals' slope, by each centre, against its differences: apart, so that one's miss is not hidden among the others.
    #[test]
    fn each_integral_has_its_slope() {
        let d = Dressing::of(8);
        let site = |centre: [f64; 3], atom: usize| {
            let mut n = 0;
            let mut primitives = Vec::new();
            for (l, exponent) in [(0, 900.0), (0, 0.7), (1, 40.0), (1, 0.5), (2, 1.1)] {
                primitives.push(Primitive { l, exponent, norm: primitive_norm(exponent, l), at: n });
                n += components(l).len();
            }
            Site { atom, centre, primitives, n, index: (0..n).collect() }
        };
        let centres = [[0.1, 0.2, 0.3], [0.5, 1.4, -0.2], [-0.4, 0.9, 0.8]];
        let all = |x: &[[f64; 3]; 3]| {
            let near: Vec<Near> = x.iter().enumerate().map(|(atom, &centre)| Near { atom, centre, charges: &d.charges }).collect();
            between(&site(x[0], 0), &site(x[1], 1), [0.0; 3], &near, &mut Work::new())
        };
        let n = site(centres[0], 0).n;
        let weight: Vec<f64> = (0..n * n).map(|k| (k as f64 * 1.7).sin()).collect();
        for (which, name) in ["kinetic", "V", "p V p", "U", "overlap"].iter().enumerate() {
            let mut density: [Vec<f64>; 5] = std::array::from_fn(|_| vec![0.0; n * n]);
            density[which] = weight.clone();
            let near: Vec<Near> = centres.iter().enumerate().map(|(atom, &centre)| Near { atom, centre, charges: &d.charges }).collect();
            let mut g = vec![[0.0; 3]; 3];
            let first = slope(&site(centres[0], 0), &site(centres[1], 1), [0.0; 3], &near, &density, &mut Work::new(), &mut g);
            for e in 0..3 {
                let nuclei: f64 = g.iter().map(|x| x[e]).sum();
                g[0][e] += first[e];
                g[1][e] -= first[e] + nuclei;
            }
            for (a, e) in [(0, 0), (1, 1), (2, 2)] {
                let of = |by: f64| {
                    let mut x = centres;
                    x[a][e] += by;
                    all(&x)[which].iter().zip(&weight).map(|(m, w)| m * w).sum::<f64>()
                };
                const H: f64 = 1e-3;
                let slope = (8.0 * (of(H) - of(-H)) - (of(2.0 * H) - of(-2.0 * H))) / (12.0 * H);
                println!("  {name}, atom {a}: {:.8} and {slope:.8}", g[a][e]);
                assert!((g[a][e] - slope).abs() < 1e-6 * (1.0 + slope.abs()), "{name}, atom {a}: {} against {slope}", g[a][e]);
            }
        }
    }

    /// Of functions that are waves over a crystal, whose sines join one atom to another's images: the slope, and that the cell an atom is stated in only
    /// turns its functions' phase, which leaves the sum of squares.
    #[test]
    fn a_wave_has_its_slope_and_no_cell_of_its_own() {
        use crate::electrons::basis::Shell;
        let cell = Cell { wave: Some(([0.3, 0.0, 0.2], Part::Both)), ..Cell::of([5.0, 6.0, 5.5]) };
        let at = |x: f64, back: f64| vec![(8.0, [0.4, 0.3, 0.9]), (1.0, [1.9 + x - back, 0.9, 0.2])];
        let of = |at: &[(f64, [f64; 3])]| {
            let shells: Vec<Shell> = at.iter().flat_map(|&(z, x)| [Shell::primitive(x, 0, 0.3), Shell::primitive(x, 0, 20.0 * z), Shell::primitive(x, 1, 0.5)]).collect();
            Relativity::new(&Basis::new([shells.clone(), shells].concat()), at, Some(&cell))
        };
        let h = |at: &[(f64, [f64; 3])]| of(at).blocks().matrix(Some(&cell));
        let here = h(&at(0.0, 0.0));
        let half = here.n / 2;
        let (squares, there) = (here.dot(&here), h(&at(0.0, 5.0)));
        assert!((squares - there.dot(&there)).abs() < 1e-9 * squares, "{squares:e} and {:e}", there.dot(&there));
        let mut d = Matrix::zeros(2 * half);
        for i in 0..half {
            for j in 0..half {
                let (even, odd) = (((i * j + i + j) as f64).sin(), (i as f64 - j as f64).sin());
                d.set(i, j, even);
                d.set(half + i, half + j, even);
                d.set(i, half + j, odd);
                d.set(half + i, j, -odd);
            }
        }
        const H: f64 = 2e-3;
        let e = |x: f64| h(&at(x, 0.0)).dot(&d);
        let slope = (8.0 * (e(H) - e(-H)) - (e(2.0 * H) - e(-2.0 * H))) / (12.0 * H);
        let g = of(&at(0.0, 0.0)).gradient(&[(Some(cell), &d)])[1][0];
        assert!((g - slope).abs() < 1e-7 && slope.abs() > 1e-4, "{g} against {slope}");
    }
}
