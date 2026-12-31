//! The large network: what the electrons teach, and what teaches the small one.
//!
//! Every atom sees its neighbours as a density in harmonics to `l = 3`, as the small
//! network's does ([`super::network`]), here in `channels` channels whose dependence on
//! the distance is learned whole (two dense layers from the radial functions). Two things
//! the small one has not are why it learns from forty arrangements what that one cannot
//! from hundreds (`runs/e8f/hogg/cheaper.md`, 28 December):
//!
//! - **Three densities multiplied.** The products of two that turn as a harmonic turns
//!   are mixed, and multiplied by the density again. What does not turn, and what turns
//!   as an arrow, are kept.
//! - **A second look.** Each neighbour then counts by those numbers and arrows of its own,
//!   and so with what stands round it.
//!
//! ```text
//! A_lm = 1/avg sum_j R_l(r) Y_lm h_j        the first look: h is the element's own numbers
//! P_lm = sum_(l1 l2) p (A_l1 x A_l2)_lm
//! M_lm = a A + b P + sum c (P_l1 x (A V)_l2)_lm,  l = 0, 1
//! h'   = M U + h S                          and once more with these
//! E    = sum_i e + h' . o + f(h'')
//! ```
//!
//! `x` couples two harmonics to a third by the sphere's own mean of the three
//! ([`couplings`]), worked out by quadrature and not looked up. Elements are numbered as
//! they come: nothing here knows water.
//!
//! The slopes, of the places and of every learned number, are the same sums gone through
//! backwards by hand. What teaching by forces asks, how the slopes by the places change
//! with the numbers, is had from the slopes by the numbers at places a little either way
//! along the forces' misses ([`Large::lesson`]).

use super::network::{harmonics, pairs};
use super::{Answer, Arrangement, CUBE, SQUARE};
use std::fmt::Write;
use std::ops::{Add, AddAssign, Mul, Range, Sub};
use std::sync::OnceLock;

/// Harmonics to `l = 3`, and of them the ones a neighbour's own number and arrow are.
const LM: usize = 16;
const OUT: usize = 4;
const FROM: [usize; 5] = [0, 1, 4, 9, 16];
/// Looks round.
const LOOKS: usize = 2;
/// The atoms' slopes are summed in this many pieces, whatever the machine has of processors: the order of a sum decides
/// its last digits, and what is taught has to be the same wherever it is taught again. As many as the machines had that taught the first.
const PIECES: usize = 4;

/// The precision the sums are made in.
pub trait Real: Copy + Send + Sync + Default + PartialOrd + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + AddAssign + 'static {
    fn of(x: f64) -> Self;
    fn whole(self) -> f64;
}

impl Real for f64 {
    #[inline(always)]
    fn of(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn whole(self) -> f64 {
        self
    }
}

impl Real for f32 {
    #[inline(always)]
    fn of(x: f64) -> f32 {
        x as f32
    }
    #[inline(always)]
    fn whole(self) -> f64 {
        self as f64
    }
}

/// Two harmonics coupled to a third: `(first, second, third, number)`, each harmonic by
/// its place among the sixteen.
struct Coupling {
    a: usize,
    b: usize,
    l: usize,
    terms: Vec<(usize, usize, usize, f64)>,
}

/// The couplings of two densities, of their products with a third, and of a direction
/// with what a neighbour sends.
struct Couplings {
    two: Vec<Coupling>,
    three: Vec<Coupling>,
    sent: Vec<Coupling>,
    /// Where each of `sent` begins among the numbers it makes, and how many there are.
    slot: Vec<usize>,
    slots: usize,
}

/// The mean over the sphere of three harmonics, by a quadrature exact for them, scaled so
/// that what is coupled keeps its size. Where it is nothing by turning over or by the
/// triangle there is no coupling.
fn couplings() -> &'static Couplings {
    static MADE: OnceLock<Couplings> = OnceLock::new();
    MADE.get_or_init(|| {
        let (points, weights) = legendre(8);
        const ROUND: usize = 16;
        let mut mean = vec![0.0; LM * LM * LM];
        for (z, w) in points.iter().zip(&weights) {
            for k in 0..ROUND {
                let (s, c) = (k as f64 * 2.0 * std::f64::consts::PI / ROUND as f64).sin_cos();
                let r = (1.0 - z * z).sqrt();
                let y = harmonics([r * c, r * s, *z]).0;
                for a in 0..LM {
                    for b in 0..LM {
                        for m in 0..LM {
                            mean[(a * LM + b) * LM + m] += 0.5 * w / ROUND as f64 * y[a] * y[b] * y[m];
                        }
                    }
                }
            }
        }
        let table = |out: Range<usize>, second: Range<usize>, once: bool| {
            let mut all = Vec::new();
            for l in out {
                for a in 0..4 {
                    for b in second.clone().filter(|b| !once || *b >= a) {
                        let mut terms = Vec::new();
                        for i in FROM[a]..FROM[a + 1] {
                            for j in FROM[b]..FROM[b + 1] {
                                for m in FROM[l]..FROM[l + 1] {
                                    let x = mean[(i * LM + j) * LM + m];
                                    if x.abs() > 1e-12 {
                                        terms.push((i, j, m, x));
                                    }
                                }
                            }
                        }
                        if !terms.is_empty() {
                            let size = (terms.iter().map(|t| t.3 * t.3).sum::<f64>() / (2 * l + 1) as f64).sqrt();
                            terms.iter_mut().for_each(|t| t.3 /= size);
                            all.push(Coupling { a, b, l, terms });
                        }
                    }
                }
            }
            all
        };
        let sent = table(0..4, 0..2, false);
        let mut slots = 0;
        let slot = sent.iter().map(|c| {
            slots += 2 * c.l + 1;
            slots - (2 * c.l + 1)
        }).collect();
        Couplings { two: table(0..4, 0..4, true), three: table(0..2, 0..4, false), sent, slot, slots }
    })
}

/// The points and weights of Gauss's rule on (-1, 1), by Newton's steps.
fn legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    (0..n).map(|i| {
        let mut x = (std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        let mut slope = 0.0;
        for _ in 0..100 {
            let (mut p, mut q) = (1.0, 0.0);
            for k in 0..n {
                (p, q) = (((2 * k + 1) as f64 * x * p - k as f64 * q) / (k + 1) as f64, p);
            }
            slope = n as f64 * (x * p - q) / (x * x - 1.0);
            x -= p / slope;
        }
        (x, 2.0 / ((1.0 - x * x) * slope * slope))
    }).unzip()
}

/// How large the network is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shape {
    pub kinds: usize,
    pub channels: usize,
    pub radials: usize,
    pub hidden: usize,
    /// The last number's own layer.
    pub last: usize,
}

/// Where each of the learned numbers is.
#[derive(Debug, Clone)]
struct Places {
    element: usize,
    look: [Look; LOOKS],
    out: usize,
    last_in: usize,
    last_out: usize,
    rest: usize,
    all: usize,
}

/// One look's: the radial layers, the mixing of what is gathered, the factor of the third
/// density, the products' weights by element, the mixing of what comes out, and what is
/// kept of what was.
#[derive(Debug, Clone, Copy, Default)]
struct Look {
    paths: usize,
    radial: [usize; 3],
    mix: usize,
    third: usize,
    two: usize,
    one: usize,
    pair: usize,
    three: usize,
    up: usize,
    keep: usize,
}

impl Places {
    fn of(s: Shape) -> Places {
        let (c, made) = (s.channels, couplings());
        let mut at = 0;
        let mut next = |n: usize| {
            at += n;
            at - n
        };
        let element = next(s.kinds * c);
        let look = [4, made.sent.len()].map(|paths| Look {
            paths,
            radial: [next(s.radials * s.hidden), next(s.hidden * s.hidden), next(s.hidden * paths * c)],
            mix: next(paths * c * c),
            third: next(4 * c * c),
            two: next(s.kinds * made.two.len() * c),
            one: next(s.kinds * 2 * c),
            pair: next(s.kinds * 2 * c),
            three: next(s.kinds * made.three.len() * c),
            up: next(2 * c * c),
            keep: next(s.kinds * 2 * c * c),
        });
        Places { element, look, out: next(c), last_in: next(c * s.last), last_out: next(s.last), rest: next(s.kinds), all: at }
    }
}

/// The network. Lengths are in its reach and energies in its `unit`, so that the learned
/// numbers are of the size of one whatever is taught.
#[derive(Debug, Clone)]
pub struct Large {
    pub shape: Shape,
    /// Bohr.
    pub reach: f64,
    /// Hartree.
    pub unit: f64,
    /// What the sum over neighbours is divided by.
    pub crowd: f64,
    pub numbers: Vec<f64>,
    places: Places,
}

/// What an arrangement was found to have, to teach by.
#[derive(Debug, Clone)]
pub struct Solved {
    pub a: Arrangement,
    pub energy: f64,
    pub forces: Vec<[f64; 3]>,
}

/// A neighbour as its atom sees it, the lengths in reaches.
struct Seen<F> {
    j: usize,
    y: [F; LM],
    /// The harmonics' slopes by the place.
    dy: [[F; 3]; LM],
    /// The direction.
    u: [F; 3],
    /// The fade at the reach and its slope by the distance.
    fade: F,
    dfade: F,
    d: [f64; 3],
}

/// What a look round one atom made, kept for the way back.
struct Kept<F> {
    /// The radial functions, their slopes by the distance, and the layers' numbers.
    radial: Vec<F>,
    dradial: Vec<F>,
    first: Vec<F>,
    dfirst: Vec<F>,
    second: Vec<F>,
    dsecond: Vec<F>,
    r: Vec<F>,
    a: Vec<F>,
    d: Vec<F>,
    p: Vec<F>,
    m: Vec<F>,
    raw: Vec<F>,
    out: Vec<F>,
}

/// `to += x * from`.
#[inline(always)]
fn add<F: Real>(to: &mut [F], from: &[F], x: F) {
    to.iter_mut().zip(from).for_each(|(t, f)| *t += *f * x);
}

/// `to += x * a * b`, each by each.
#[inline(always)]
fn add2<F: Real>(to: &mut [F], a: &[F], b: &[F], x: F) {
    to.iter_mut().zip(a.iter().zip(b)).for_each(|(t, (a, b))| *t += *a * *b * x);
}

/// `to[row] += a[row] . b`, `a` of `rows x k` and `b` of `k x c`.
#[inline(always)]
fn times<F: Real>(to: &mut [F], a: &[F], b: &[F], k: usize, c: usize) {
    for (to, a) in to.chunks_exact_mut(c).zip(a.chunks_exact(k)) {
        for (x, b) in a.iter().zip(b.chunks_exact(c)) {
            add(to, b, *x);
        }
    }
}

/// `to[row] += a[row] . b^T`, `a` of `rows x c` and `b` of `k x c`.
#[inline(always)]
fn times_turned<F: Real>(to: &mut [F], a: &[F], b: &[F], k: usize, c: usize) {
    for (to, a) in to.chunks_exact_mut(k).zip(a.chunks_exact(c)) {
        for (t, b) in to.iter_mut().zip(b.chunks_exact(c)) {
            // Eight sums side by side, for the processor to take at once.
            let mut sum = [F::default(); 8];
            let (a8, b8) = (a.chunks_exact(8), b.chunks_exact(8));
            let rest: F = a8.remainder().iter().zip(b8.remainder()).fold(F::default(), |s, (x, y)| s + *x * *y);
            for (x, y) in a8.zip(b8) {
                (0..8).for_each(|i| sum[i] += x[i] * y[i]);
            }
            *t += sum.iter().fold(rest, |s, x| s + *x);
        }
    }
}

/// `x / (1 + e^-x)` scaled to keep the size of what comes in, and its slope.
#[inline(always)]
fn smooth<F: Real>(x: F) -> (F, F) {
    const SIZE: f64 = 1.6765;
    let x = x.whole();
    let s = 1.0 / (1.0 + (-x).exp());
    (F::of(SIZE * x * s), F::of(SIZE * s * (1.0 + x * (1.0 - s))))
}

/// Sums taken to one thread's own: the slopes by the numbers, by the places, by what the
/// neighbours sent, and against the edge.
struct Sums<F> {
    numbers: Vec<F>,
    places: Vec<[f64; 3]>,
    sent: Vec<F>,
    stretch: f64,
}

/// One precision's copy of the numbers.
struct Made<'a, F> {
    of: &'a Large,
    n: Vec<F>,
}

impl Large {
    /// Untaught: every number drawn, and nothing said of any arrangement but `rest` an atom.
    /// `crowd` is how many neighbours an atom has within the reach.
    pub fn new(shape: Shape, reach: f64, unit: f64, crowd: f64, rest: f64, seed: u64) -> Large {
        let places = Places::of(shape);
        let mut stream = crate::rng::Stream::at(seed, 0, 0, crate::rng::Purpose::Teaching);
        let mut numbers = vec![0.0; places.all];
        let (c, made) = (shape.channels, couplings());
        let mut draw = |from: usize, many: usize, size: f64| numbers[from..from + many].iter_mut().for_each(|x| *x = size * stream.normal());
        let over = |n: usize| 1.0 / (n as f64).sqrt();
        draw(places.element, shape.kinds * c, 1.0);
        for l in &places.look {
            draw(l.radial[0], shape.radials * shape.hidden, 2.0 * over(shape.radials));
            draw(l.radial[1], shape.hidden * shape.hidden, over(shape.hidden));
            draw(l.radial[2], shape.hidden * l.paths * c, over(shape.hidden));
            draw(l.mix, l.paths * c * c, over(c));
            draw(l.third, 4 * c * c, over(c));
            draw(l.two, shape.kinds * made.two.len() * c, over(made.two.len()));
            draw(l.one, shape.kinds * 2 * c, over(3));
            draw(l.pair, shape.kinds * 2 * c, over(3));
            draw(l.three, shape.kinds * made.three.len() * c, over(18));
            draw(l.up, 2 * c * c, over(c));
            draw(l.keep, shape.kinds * 2 * c * c, over(c));
        }
        draw(places.last_in, c * shape.last, over(c));
        let at = places.rest;
        numbers[at..].iter_mut().for_each(|x| *x = rest / unit);
        Large { shape, reach, unit, crowd: crowd.sqrt(), numbers, places }
    }

    /// With the numbers given, in the order of [`Large::numbers`].
    pub fn with(shape: Shape, reach: f64, unit: f64, crowd: f64, numbers: Vec<f64>) -> Large {
        let places = Places::of(shape);
        assert_eq!(numbers.len(), places.all, "as many numbers as the shape has places for");
        Large { shape, reach, unit, crowd, numbers, places }
    }

    /// The network as text: its shape, its three lengths and sizes, and its numbers.
    pub fn written(&self) -> String {
        let s = self.shape;
        let mut out = format!("large 1\n{} {} {} {} {}\n{} {} {}\n", s.kinds, s.channels, s.radials, s.hidden, s.last, self.reach, self.unit, self.crowd);
        for line in self.numbers.chunks(16) {
            line.iter().for_each(|x| write!(out, "{x:.8e} ").expect("text"));
            out.push('\n');
        }
        out
    }

    /// What [`Large::written`] wrote.
    pub fn read(text: &str) -> Result<Large, String> {
        let mut words = text.split_whitespace();
        if (words.next(), words.next()) != (Some("large"), Some("1")) {
            return Err("not a large network's file".into());
        }
        let mut next = || words.next().ok_or("cut short".to_string())?.parse::<f64>().map_err(|e| e.to_string());
        let shape = Shape { kinds: next()? as usize, channels: next()? as usize, radials: next()? as usize, hidden: next()? as usize, last: next()? as usize };
        let (reach, unit, crowd) = (next()?, next()?, next()?);
        let numbers = (0..Large::size(shape)).map(|_| next()).collect::<Result<_, _>>()?;
        Ok(Large::with(shape, reach, unit, crowd, numbers))
    }

    /// How many numbers a network of `shape` has.
    pub fn size(shape: Shape) -> usize {
        Places::of(shape).all
    }

    /// Whom each atom sees.
    fn seen<F: Real>(&self, a: &Arrangement) -> Vec<Vec<Seen<F>>> {
        let mut out: Vec<Vec<Seen<F>>> = a.at.iter().map(|_| Vec::new()).collect();
        for p in pairs(a, self.reach) {
            for (i, j, sign) in [(p.i, p.j, 1.0), (p.j, p.i, -1.0)] {
                let d = p.d.map(|x| x * sign / self.reach);
                let s = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-6);
                let u = d.map(|x| x / s);
                let (y, slope) = harmonics(u);
                // The slope by the place is across the direction, over the distance.
                let dy = slope.map(|g| {
                    let along = g[0] * u[0] + g[1] * u[1] + g[2] * u[2];
                    std::array::from_fn(|x| F::of((g[x] - along * u[x]) / s))
                });
                let t = s.min(1.0);
                out[i].push(Seen {
                    j,
                    y: y.map(F::of),
                    dy,
                    u: u.map(F::of),
                    fade: F::of(1.0 - t * t * t * (10.0 - t * (15.0 - 6.0 * t))),
                    dfade: F::of(-30.0 * t * t * (1.0 - t) * (1.0 - t)),
                    d,
                });
            }
        }
        out
    }

    /// The energy, hartree, the forces and the slope against the edge's logarithm.
    pub fn answer(&self, a: &Arrangement) -> Answer {
        self.slopes::<f64>(a, false).0
    }

    /// [`Large::answer`], and with `numbers` the energy's slope by every learned number, in
    /// units.
    fn slopes<F: Real>(&self, a: &Arrangement, numbers: bool) -> (Answer, Vec<f64>) {
        Made::<F> { of: self, n: self.numbers.iter().map(|x| F::of(*x)).collect() }.slopes(a, numbers)
    }

    /// What an arrangement solved teaches: how far off the network is, as
    /// `mean of |forces' miss|^2 + weight (energy's miss an atom)^2` with the reach and the
    /// unit for lengths and energies, and that number's slope by every learned number.
    ///
    /// The forces' part of the slope is `sum_x v_x d/dx (dE/dn)`, `v` twice the misses over
    /// their count: how `dE/dn` changes along `v`, which is had from it a little either way.
    pub fn lesson<F: Real>(&self, s: &Solved, weight: f64) -> (f64, Vec<f64>) {
        let made = Made::<F> { of: self, n: self.numbers.iter().map(|x| F::of(*x)).collect() };
        let n = s.a.at.len() as f64;
        let (now, mut slope) = made.slopes(&s.a, true);
        let per = self.reach / self.unit;
        let off = (now.energy - s.energy) / self.unit / n;
        slope.iter_mut().for_each(|x| *x *= 2.0 * weight * off / n);
        let v: Vec<[f64; 3]> = now.forces.iter().zip(&s.forces).map(|(f, g)| std::array::from_fn(|x| -2.0 * (f[x] - g[x]) * per / (3.0 * n))).collect();
        let miss = v.iter().flatten().map(|x| x * x).sum::<f64>() * 3.0 * n / 4.0;
        let most = v.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
        if most > 0.0 {
            let step = STEP / most;
            let moved = |by: f64| Arrangement { at: s.a.at.iter().zip(&v).map(|(r, v)| std::array::from_fn(|x| r[x] + by * v[x] * self.reach)).collect(), ..s.a.clone() };
            let (there, back) = (made.slopes(&moved(step), true).1, made.slopes(&moved(-step), true).1);
            slope.iter_mut().zip(there.iter().zip(&back)).for_each(|(s, (a, b))| *s += (a - b) / (2.0 * step));
        }
        (miss + weight * off * off, slope)
    }

    /// What two sizes of one arrangement teach: how the energy answers the box's edge, which
    /// in a box that repeats is no movement of its atoms and so in none of their forces. The
    /// miss is the energy's difference over that of the edges' logarithms, an atom, and
    /// `weight` as [`Large::lesson`]'s.
    pub fn sizes<F: Real>(&self, small: &Solved, wide: &Solved, weight: f64) -> (f64, Vec<f64>) {
        let made = Made::<F> { of: self, n: self.numbers.iter().map(|x| F::of(*x)).collect() };
        let over = 1.0 / (self.unit * small.a.at.len() as f64 * (wide.a.edge / small.a.edge).ln());
        let ((a, mut slope), (b, there)) = (made.slopes(&small.a, true), made.slopes(&wide.a, true));
        let off = ((b.energy - a.energy) - (wide.energy - small.energy)) * over;
        slope.iter_mut().zip(&there).for_each(|(a, b)| *a = 2.0 * weight * off * over * self.unit * (b - *a));
        (weight * off * off, slope)
    }
}

/// How far, in reaches, the furthest atom is moved to see how the slopes change
/// ([`Large::lesson`]): 0.003 A of 6.5. Single precision's rounding then leaves some 1e-4 of
/// what is asked and the curve's own bending less.
const STEP: f64 = 5e-4;

/// The large network in the small one's place: slower by some hundred times, and what the small
/// one is taught by. It uses every thread itself.
impl super::Between for Large {
    fn answers(&self, a: &[Arrangement]) -> Vec<Answer> {
        a.iter().map(|a| self.answer(a)).collect()
    }
}

impl<F: Real> Made<'_, F> {
    fn part(&self, from: usize, many: usize) -> &[F] {
        &self.n[from..from + many]
    }

    fn slopes(&self, a: &Arrangement, numbers: bool) -> (Answer, Vec<f64>) {
        let (net, c) = (self.of, self.of.shape.channels);
        let (n, seen) = (a.at.len(), net.seen::<F>(a));
        // What every atom sends the first time: its element's own numbers.
        let first: Vec<F> = a.kinds.iter().flat_map(|&k| self.part(net.places.element + k * c, c)).copied().collect();
        let near = super::shared(&(0..n).collect::<Vec<_>>(), |&i| self.look(0, a.kinds[i], &seen[i], &first, &[]));
        let sent: Vec<F> = near.iter().flat_map(|k| k.out.iter().copied()).collect();
        let far = super::shared(&(0..n).collect::<Vec<_>>(), |&i| self.look(1, a.kinds[i], &seen[i], &sent, &sent[i * OUT * c..(i + 1) * OUT * c]));
        // The energy and its slopes by what came out.
        let (h, p) = (net.shape.last, &net.places);
        let mut energy = 0.0;
        let mut ends: Vec<(Vec<F>, Vec<F>)> = Vec::with_capacity(n);
        for i in 0..n {
            let mut layer = vec![F::default(); h];
            times(&mut layer, &far[i].out[..c], self.part(p.last_in, c * h), c, h);
            let (value, slope): (Vec<F>, Vec<F>) = layer.iter().map(|x| smooth(*x)).unzip();
            energy += self.n[p.rest + a.kinds[i]].whole();
            energy += near[i].out[..c].iter().zip(self.part(p.out, c)).map(|(x, o)| x.whole() * o.whole()).sum::<f64>();
            energy += value.iter().zip(self.part(p.last_out, h)).map(|(x, o)| x.whole() * o.whole()).sum::<f64>();
            let back: Vec<F> = slope.iter().zip(self.part(p.last_out, h)).map(|(s, o)| *s * *o).collect();
            ends.push((value, back));
        }
        // Back: the second look, whose neighbours' numbers are the first's, and that one.
        let blocks = |back: &(dyn Fn(usize, &mut Sums<F>) + Sync)| -> Sums<F> {
            let hands = PIECES.min(n).max(1);
            let parts = super::shared(&(0..hands).collect::<Vec<_>>(), |&hand| {
                let mut s = Sums { numbers: vec![F::default(); if numbers { p.all } else { 0 }], places: vec![[0.0; 3]; n], sent: vec![F::default(); n * OUT * c], stretch: 0.0 };
                (hand..n).step_by(hands).for_each(|i| back(i, &mut s));
                s
            });
            parts.into_iter().reduce(|mut a, b| {
                add(&mut a.numbers, &b.numbers, F::of(1.0));
                add(&mut a.sent, &b.sent, F::of(1.0));
                a.places.iter_mut().zip(&b.places).for_each(|(x, y)| (0..3).for_each(|k| x[k] += y[k]));
                a.stretch += b.stretch;
                a
            }).expect("a thread")
        };
        let second = blocks(&|i, s| {
            let mut out = vec![F::default(); OUT * c];
            times_turned(&mut out[..c], &ends[i].1, self.part(p.last_in, c * h), c, h);
            if numbers {
                add(&mut s.numbers[p.last_out..p.last_out + h], &ends[i].0, F::of(1.0));
                for (x, row) in far[i].out[..c].iter().zip(s.numbers[p.last_in..p.last_in + c * h].chunks_exact_mut(h)) {
                    add(row, &ends[i].1, *x);
                }
            }
            self.back(1, i, a.kinds[i], &seen[i], &sent, &far[i], &out, s);
        });
        let last = blocks(&|i, s| {
            let mut out = second.sent[i * OUT * c..(i + 1) * OUT * c].to_vec();
            add(&mut out[..c], self.part(p.out, c), F::of(1.0));
            if numbers {
                add(&mut s.numbers[p.out..p.out + c], &near[i].out[..c], F::of(1.0));
                s.numbers[p.rest + a.kinds[i]] += F::of(1.0);
            }
            self.back(0, i, a.kinds[i], &seen[i], &first, &near[i], &out, s);
        });
        let mut slope: Vec<f64> = second.numbers.iter().zip(&last.numbers).map(|(x, y)| x.whole() + y.whole()).collect();
        if numbers {
            // The first look's neighbours are their elements' numbers.
            for (i, k) in a.kinds.iter().enumerate() {
                for x in 0..c {
                    slope[p.element + k * c + x] += last.sent[i * c + x].whole();
                }
            }
        }
        let scale = net.unit / net.reach;
        let forces = second.places.iter().zip(&last.places).map(|(x, y)| std::array::from_fn(|k| -(x[k] + y[k]) * scale)).collect();
        (Answer { energy: energy * net.unit, forces, stretch: (second.stretch + last.stretch) * net.unit }, slope)
    }

    /// Look number `q` round an atom of `kind`, whose neighbours send `sent`; `own` is what
    /// it was itself.
    fn look(&self, q: usize, kind: usize, seen: &[Seen<F>], sent: &[F], own: &[F]) -> Kept<F> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the processor has been asked.
            return unsafe { self.look_wide(q, kind, seen, sent, own) };
        }
        self.look_body(q, kind, seen, sent, own)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn look_wide(&self, q: usize, kind: usize, seen: &[Seen<F>], sent: &[F], own: &[F]) -> Kept<F> {
        self.look_body(q, kind, seen, sent, own)
    }

    #[inline(always)]
    fn look_body(&self, q: usize, kind: usize, seen: &[Seen<F>], sent: &[F], own: &[F]) -> Kept<F> {
        let (s, l, made) = (self.of.shape, self.of.places.look[q], couplings());
        let (c, e, wide, zero) = (s.channels, seen.len(), l.paths * s.channels, F::default());
        // The radial functions and the layers over them.
        let (mut radial, mut dradial) = (vec![zero; e * s.radials], vec![zero; e * s.radials]);
        for (x, (b, db)) in seen.iter().zip(radial.chunks_exact_mut(s.radials).zip(dradial.chunks_exact_mut(s.radials))) {
            let t = (x.d[0] * x.d[0] + x.d[1] * x.d[1] + x.d[2] * x.d[2]).sqrt().max(1e-3);
            let (fade, dfade) = (x.fade.whole(), x.dfade.whole());
            const SIZE: f64 = std::f64::consts::SQRT_2 / 3.0;
            for (k, (b, db)) in b.iter_mut().zip(db).enumerate() {
                let w = std::f64::consts::PI * (k + 1) as f64;
                let (sin, cos) = (w * t).sin_cos();
                let (f, df) = (sin / t, (w * cos - sin / t) / t);
                *b = F::of(SIZE * f * fade);
                *db = F::of(SIZE * (df * fade + f * dfade));
            }
        }
        let layer = |from: &[F], at: usize, k: usize| {
            let mut x = vec![zero; e * s.hidden];
            times(&mut x, from, self.part(at, k * s.hidden), k, s.hidden);
            let mut slope = vec![zero; e * s.hidden];
            x.iter_mut().zip(&mut slope).for_each(|(x, d)| (*x, *d) = smooth(*x));
            (x, slope)
        };
        let (first, dfirst) = layer(&radial, l.radial[0], s.radials);
        let (second, dsecond) = layer(&first, l.radial[1], s.hidden);
        let mut r = vec![zero; e * wide];
        times(&mut r, &second, self.part(l.radial[2], s.hidden * wide), s.hidden, wide);
        // What the neighbours send, gathered.
        let slots = if q == 0 { LM } else { made.slots };
        let mut raw = vec![zero; slots * c];
        for (x, r) in seen.iter().zip(r.chunks_exact(wide)) {
            if q == 0 {
                let h = &sent[x.j * c..(x.j + 1) * c];
                for o in 0..4 {
                    for m in FROM[o]..FROM[o + 1] {
                        add2(&mut raw[m * c..(m + 1) * c], &r[o * c..(o + 1) * c], h, x.y[m] * x.fade);
                    }
                }
            } else {
                let h = &sent[x.j * OUT * c..(x.j + 1) * OUT * c];
                for (k, (p, slot)) in made.sent.iter().zip(&made.slot).enumerate() {
                    for ((m, b), w) in turned(p, &x.y) {
                        let to = slot + m - FROM[p.l];
                        add2(&mut raw[to * c..(to + 1) * c], &r[k * c..(k + 1) * c], &h[b * c..(b + 1) * c], w * x.fade);
                    }
                }
            }
        }
        let over = F::of(1.0 / self.of.crowd);
        raw.iter_mut().for_each(|x| *x = *x * over);
        // Mixed, and mixed again for the third density.
        let mut a = vec![zero; LM * c];
        for k in 0..l.paths {
            let (o, from) = if q == 0 { (k, FROM[k]) } else { (made.sent[k].l, made.slot[k]) };
            let many = 2 * o + 1;
            times(&mut a[FROM[o] * c..FROM[o + 1] * c], &raw[from * c..(from + many) * c], self.part(l.mix + k * c * c, c * c), c, c);
        }
        let mut d = vec![zero; LM * c];
        for o in 0..4 {
            times(&mut d[FROM[o] * c..FROM[o + 1] * c], &a[FROM[o] * c..FROM[o + 1] * c], self.part(l.third + o * c * c, c * c), c, c);
        }
        // Two densities, then three.
        let mut p = vec![zero; LM * c];
        for (k, t) in made.two.iter().enumerate() {
            let w = self.part(l.two + (kind * made.two.len() + k) * c, c);
            product(&mut p, &a, &a, w, t, c);
        }
        let mut m = vec![zero; OUT * c];
        for o in 0..2 {
            let (one, pair) = (self.part(l.one + (kind * 2 + o) * c, c), self.part(l.pair + (kind * 2 + o) * c, c));
            for x in FROM[o]..FROM[o + 1] {
                add2(&mut m[x * c..(x + 1) * c], &a[x * c..(x + 1) * c], one, F::of(1.0));
                add2(&mut m[x * c..(x + 1) * c], &p[x * c..(x + 1) * c], pair, F::of(1.0));
            }
        }
        for (k, t) in made.three.iter().enumerate() {
            let w = self.part(l.three + (kind * made.three.len() + k) * c, c);
            product(&mut m, &p, &d, w, t, c);
        }
        let mut out = vec![zero; OUT * c];
        for o in 0..2 {
            let of = FROM[o] * c..FROM[o + 1] * c;
            times(&mut out[of.clone()], &m[of.clone()], self.part(l.up + o * c * c, c * c), c, c);
            if q > 0 {
                times(&mut out[of.clone()], &own[of], self.part(l.keep + (kind * 2 + o) * c * c, c * c), c, c);
            }
        }
        Kept { radial, dradial, first, dfirst, second, dsecond, r, a, d, p, m, raw, out }
    }

    /// Look `q` round atom `i` gone through backwards: `out` is the energy's slope by what
    /// came out of it.
    #[allow(clippy::too_many_arguments)]
    fn back(&self, q: usize, i: usize, kind: usize, seen: &[Seen<F>], sent: &[F], kept: &Kept<F>, out: &[F], s: &mut Sums<F>) {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            // SAFETY: the processor has been asked.
            return unsafe { self.back_wide(q, i, kind, seen, sent, kept, out, s) };
        }
        self.back_body(q, i, kind, seen, sent, kept, out, s)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    #[allow(clippy::too_many_arguments)]
    unsafe fn back_wide(&self, q: usize, i: usize, kind: usize, seen: &[Seen<F>], sent: &[F], kept: &Kept<F>, out: &[F], s: &mut Sums<F>) {
        self.back_body(q, i, kind, seen, sent, kept, out, s)
    }

    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn back_body(&self, q: usize, i: usize, kind: usize, seen: &[Seen<F>], sent: &[F], kept: &Kept<F>, out: &[F], s: &mut Sums<F>) {
        let (sh, l, made) = (self.of.shape, self.of.places.look[q], couplings());
        let (c, e, wide, zero) = (sh.channels, seen.len(), l.paths * sh.channels, F::default());
        let numbers = !s.numbers.is_empty();
        let one = F::of(1.0);
        // `slope[from][to] += sum_rows x[row][from] y[row][to]`.
        let outer = |to: &mut [F], x: &[F], y: &[F], k: usize, w: usize| {
            for (x, y) in x.chunks_exact(k).zip(y.chunks_exact(w)) {
                for (x, to) in x.iter().zip(to.chunks_exact_mut(w)) {
                    add(to, y, *x);
                }
            }
        };
        let mut gm = vec![zero; OUT * c];
        for o in 0..2 {
            let of = FROM[o] * c..FROM[o + 1] * c;
            times_turned(&mut gm[of.clone()], &out[of.clone()], self.part(l.up + o * c * c, c * c), c, c);
            if numbers {
                outer(&mut s.numbers[l.up + o * c * c..][..c * c], &kept.m[of.clone()], &out[of.clone()], c, c);
            }
            if q > 0 {
                let keep = l.keep + (kind * 2 + o) * c * c;
                let own = i * OUT * c + of.start..i * OUT * c + of.end;
                times_turned(&mut s.sent[own.clone()], &out[of.clone()], self.part(keep, c * c), c, c);
                if numbers {
                    outer(&mut s.numbers[keep..][..c * c], &sent[own], &out[of], c, c);
                }
            }
        }
        // Three densities, then two.
        let (mut gp, mut gd, mut ga) = (vec![zero; LM * c], vec![zero; LM * c], vec![zero; LM * c]);
        for (k, t) in made.three.iter().enumerate() {
            let at = l.three + (kind * made.three.len() + k) * c;
            product_back(&gm, &kept.p, &kept.d, &mut gp, Some(&mut gd), self.part(at, c), numbers.then(|| &mut s.numbers[at..at + c]), t, c);
        }
        for o in 0..2 {
            let (a1, p1) = (l.one + (kind * 2 + o) * c, l.pair + (kind * 2 + o) * c);
            for x in FROM[o]..FROM[o + 1] {
                let of = x * c..(x + 1) * c;
                add2(&mut ga[of.clone()], &gm[of.clone()], self.part(a1, c), one);
                add2(&mut gp[of.clone()], &gm[of.clone()], self.part(p1, c), one);
                if numbers {
                    add2(&mut s.numbers[a1..a1 + c], &gm[of.clone()], &kept.a[of.clone()], one);
                    add2(&mut s.numbers[p1..p1 + c], &gm[of.clone()], &kept.p[of], one);
                }
            }
        }
        let mut other = vec![zero; LM * c];
        for (k, t) in made.two.iter().enumerate() {
            let at = l.two + (kind * made.two.len() + k) * c;
            product_back(&gp, &kept.a, &kept.a, &mut ga, Some(&mut other), self.part(at, c), numbers.then(|| &mut s.numbers[at..at + c]), t, c);
        }
        add(&mut ga, &other, one);
        for o in 0..4 {
            let of = FROM[o] * c..FROM[o + 1] * c;
            times_turned(&mut ga[of.clone()], &gd[of.clone()], self.part(l.third + o * c * c, c * c), c, c);
            if numbers {
                outer(&mut s.numbers[l.third + o * c * c..][..c * c], &kept.a[of.clone()], &gd[of], c, c);
            }
        }
        let slots = if q == 0 { LM } else { made.slots };
        let mut graw = vec![zero; slots * c];
        for k in 0..l.paths {
            let (o, from) = if q == 0 { (k, FROM[k]) } else { (made.sent[k].l, made.slot[k]) };
            let (of, here) = (FROM[o] * c..FROM[o + 1] * c, from * c..(from + 2 * o + 1) * c);
            times_turned(&mut graw[here.clone()], &ga[of.clone()], self.part(l.mix + k * c * c, c * c), c, c);
            if numbers {
                outer(&mut s.numbers[l.mix + k * c * c..][..c * c], &kept.raw[here], &ga[of], c, c);
            }
        }
        let over = F::of(1.0 / self.of.crowd);
        graw.iter_mut().for_each(|x| *x = *x * over);
        // To each neighbour: by its radial numbers, by what it sent, by where it is.
        let mut gr = vec![zero; e * wide];
        let mut by_y = vec![[zero; LM]; e];
        let mut by_fade = vec![zero; e];
        for (x, (r, (gr, (by_y, by_fade)))) in seen.iter().zip(kept.r.chunks_exact(wide).zip(gr.chunks_exact_mut(wide).zip(by_y.iter_mut().zip(&mut by_fade)))) {
            if q == 0 {
                let (h, gh) = (&sent[x.j * c..(x.j + 1) * c], x.j * c..(x.j + 1) * c);
                for o in 0..4 {
                    let of = o * c..(o + 1) * c;
                    // The sum over m first: one product for the radial numbers and the element's.
                    let mut g = vec![zero; c];
                    for m in FROM[o]..FROM[o + 1] {
                        let row = &graw[m * c..(m + 1) * c];
                        by_y[m] = dot3(row, &r[of.clone()], h) * x.fade;
                        add(&mut g, row, x.y[m]);
                    }
                    *by_fade += dot3(&g, &r[of.clone()], h);
                    add2(&mut gr[of.clone()], &g, h, x.fade);
                    add2(&mut s.sent[gh.clone()], &g, &r[of], x.fade);
                }
            } else {
                let (h, gh) = (&sent[x.j * OUT * c..(x.j + 1) * OUT * c], x.j * OUT * c);
                for (k, (p, slot)) in made.sent.iter().zip(&made.slot).enumerate() {
                    let of = k * c..(k + 1) * c;
                    // `sum_c R h_b g_m` for each b and m, which the terms then share.
                    let mut shared = [[zero; OUT]; 7];
                    for ((m, b), w) in turned(p, &x.y) {
                        let row = (slot + m - FROM[p.l]) * c;
                        let (row, hb) = (&graw[row..row + c], &h[b * c..(b + 1) * c]);
                        add2(&mut gr[of.clone()], row, hb, w * x.fade);
                        add2(&mut s.sent[gh + b * c..gh + (b + 1) * c], row, &r[of.clone()], w * x.fade);
                    }
                    for (m, shared) in shared.iter_mut().enumerate().take(2 * p.l + 1) {
                        for (b, to) in shared.iter_mut().enumerate().take(FROM[p.b + 1]).skip(FROM[p.b]) {
                            let row = (slot + m) * c;
                            *to = dot3(&graw[row..row + c], &r[of.clone()], &h[b * c..(b + 1) * c]);
                        }
                    }
                    for &(a, b, m, w) in &p.terms {
                        let g = shared[m - FROM[p.l]][b] * F::of(w);
                        by_y[a] += g * x.fade;
                        *by_fade += g * x.y[a];
                    }
                }
            }
        }
        // The radial layers.
        let mut g2 = vec![zero; e * sh.hidden];
        times_turned(&mut g2, &gr, self.part(l.radial[2], sh.hidden * wide), sh.hidden, wide);
        if numbers {
            outer(&mut s.numbers[l.radial[2]..][..sh.hidden * wide], &kept.second, &gr, sh.hidden, wide);
        }
        g2.iter_mut().zip(&kept.dsecond).for_each(|(g, d)| *g = *g * *d);
        let mut g1 = vec![zero; e * sh.hidden];
        times_turned(&mut g1, &g2, self.part(l.radial[1], sh.hidden * sh.hidden), sh.hidden, sh.hidden);
        if numbers {
            outer(&mut s.numbers[l.radial[1]..][..sh.hidden * sh.hidden], &kept.first, &g2, sh.hidden, sh.hidden);
        }
        g1.iter_mut().zip(&kept.dfirst).for_each(|(g, d)| *g = *g * *d);
        let mut gb = vec![zero; e * sh.radials];
        times_turned(&mut gb, &g1, self.part(l.radial[0], sh.radials * sh.hidden), sh.radials, sh.hidden);
        if numbers {
            outer(&mut s.numbers[l.radial[0]..][..sh.radials * sh.hidden], &kept.radial, &g1, sh.radials, sh.hidden);
        }
        // And the places.
        for (k, x) in seen.iter().enumerate() {
            let along = gb[k * sh.radials..(k + 1) * sh.radials].iter().zip(&kept.dradial[k * sh.radials..(k + 1) * sh.radials]).fold(by_fade[k] * x.dfade, |t, (g, d)| t + *g * *d);
            let g: [f64; 3] = std::array::from_fn(|w| (1..LM).fold(along * x.u[w], |t, m| t + by_y[k][m] * x.dy[m][w]).whole());
            for w in 0..3 {
                s.places[x.j][w] += g[w];
                s.places[i][w] -= g[w];
                s.stretch += g[w] * x.d[w];
            }
        }
    }
}

/// `sum_c x y z`.
#[inline(always)]
fn dot3<F: Real>(x: &[F], y: &[F], z: &[F]) -> F {
    let mut sum = [F::default(); 8];
    let (x8, y8, z8) = (x.chunks_exact(8), y.chunks_exact(8), z.chunks_exact(8));
    let rest = x8.remainder().iter().zip(y8.remainder().iter().zip(z8.remainder())).fold(F::default(), |s, (x, (y, z))| s + *x * *y * *z);
    for (x, (y, z)) in x8.zip(y8.zip(z8)) {
        (0..8).for_each(|i| sum[i] += x[i] * y[i] * z[i]);
    }
    sum.iter().fold(rest, |s, x| s + *x)
}

/// A coupling with its first harmonics put in: for each of the third's and the second's
/// harmonics that meet, their number.
#[inline(always)]
fn turned<F: Real>(p: &Coupling, y: &[F; LM]) -> impl Iterator<Item = ((usize, usize), F)> {
    let mut met = [[F::default(); OUT]; LM];
    for &(a, b, m, w) in &p.terms {
        met[m][b] += y[a] * F::of(w);
    }
    let (ms, bs) = (FROM[p.l]..FROM[p.l + 1], FROM[p.b]..FROM[p.b + 1]);
    ms.flat_map(move |m| bs.clone().map(move |b| ((m, b), met[m][b])))
}

/// `to += w (a x b)` by the coupling `t`, a channel at a time.
#[inline(always)]
fn product<F: Real>(to: &mut [F], a: &[F], b: &[F], w: &[F], t: &Coupling, c: usize) {
    for &(i, j, m, g) in &t.terms {
        let g = F::of(g);
        to[m * c..(m + 1) * c].iter_mut().zip(w).zip(a[i * c..(i + 1) * c].iter().zip(&b[j * c..(j + 1) * c])).for_each(|((t, w), (a, b))| *t += *a * *b * *w * g);
    }
}

/// [`product`] backwards: `g` the slope by what it made, `ga`, `gb` and `gw` by what it
/// was made of.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn product_back<F: Real>(g: &[F], a: &[F], b: &[F], ga: &mut [F], mut gb: Option<&mut [F]>, w: &[F], mut gw: Option<&mut [F]>, t: &Coupling, c: usize) {
    for &(i, j, m, x) in &t.terms {
        let x = F::of(x);
        let (g, a, b) = (&g[m * c..(m + 1) * c], &a[i * c..(i + 1) * c], &b[j * c..(j + 1) * c]);
        ga[i * c..(i + 1) * c].iter_mut().zip(w).zip(g.iter().zip(b)).for_each(|((t, w), (g, b))| *t += *g * *b * *w * x);
        if let Some(gb) = &mut gb {
            gb[j * c..(j + 1) * c].iter_mut().zip(w).zip(g.iter().zip(a)).for_each(|((t, w), (g, a))| *t += *g * *a * *w * x);
        }
        if let Some(gw) = &mut gw {
            gw.iter_mut().zip(g).zip(a.iter().zip(b)).for_each(|((t, g), (a, b))| *t += *g * *a * *b * x);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A small network with six atoms in a box, and what the trial of the same network in
    /// another language's own derivatives says of them (`runs/e8f/hogg/simulation/large.py`).
    fn given() -> (Large, Arrangement, Answer) {
        let text = include_str!("../../tests/data/large.network");
        let mut lines = text.lines().map(|l| l.split_whitespace().map(|x| x.parse::<f64>().expect("a number")).collect::<Vec<f64>>());
        let mut next = || lines.next().expect("a line");
        let h = next();
        let shape = Shape { kinds: 2, channels: h[0] as usize, radials: h[1] as usize, hidden: h[2] as usize, last: h[3] as usize };
        let net = Large::with(shape, h[4], 1.0, h[5], next());
        let edge = next()[0];
        let kinds: Vec<usize> = next().iter().map(|k| *k as usize).collect();
        let three = |v: Vec<f64>| [v[0], v[1], v[2]];
        let at: Vec<[f64; 3]> = (0..kinds.len()).map(|_| three(next())).collect();
        let e = next();
        let forces = at.iter().map(|_| three(next())).collect();
        (net, Arrangement { lean: SQUARE, sides: CUBE, edge, kinds: kinds.into(), at }, Answer { energy: e[0], stretch: e[1], forces })
    }

    #[test]
    fn the_network_is_the_trials() {
        let (net, a, want) = given();
        let got = net.answer(&a);
        let off = got.forces.iter().flatten().zip(want.forces.iter().flatten()).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        println!("energy {:.10} off {:.1e}, forces off {off:.1e}, stretch off {:.1e} of {:.3}", got.energy, got.energy - want.energy, got.stretch - want.stretch, want.stretch);
        assert!((got.energy - want.energy).abs() < 1e-9 && off < 1e-8 && (got.stretch - want.stretch).abs() < 1e-8);
        let single = net.slopes::<f32>(&a, false).0;
        let off = got.forces.iter().flatten().zip(single.forces.iter().flatten()).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        println!("in single precision {:.1e} and {off:.1e}", single.energy - got.energy);
        assert!((single.energy - got.energy).abs() < 1e-4 && off < 1e-4);
    }

    /// What is learned must not depend on how many processors there are to learn it.
    #[test]
    fn one_processor_says_what_many_say() {
        let (net, a, _) = given();
        let bits = |(said, slope): (Answer, Vec<f64>)| -> Vec<u64> {
            said.forces.iter().flatten().chain([&said.energy, &said.stretch]).chain(&slope).map(|x| x.to_bits()).collect()
        };
        let many = bits(net.slopes::<f32>(&a, true));
        assert!(many == bits(crate::electrons::linalg::alone(|| net.slopes::<f32>(&a, true))), "another sum on one processor");
        assert!(bits(net.slopes::<f64>(&a, true)) == bits(crate::electrons::linalg::alone(|| net.slopes::<f64>(&a, true))));
    }

    /// Every kind of learned number, by differences of the energy.
    #[test]
    fn the_slopes_by_the_numbers_are_the_energys() {
        let (net, a, _) = given();
        let slope = net.slopes::<f64>(&a, true).1;
        let h = 1e-5;
        let (mut worst, mut largest) = (0.0f64, 0.0f64);
        for k in (0..net.numbers.len()).step_by(37).chain(net.places.out..net.places.all) {
            let at = |by: f64| {
                let mut n = net.clone();
                n.numbers[k] += by;
                n.answer(&a).energy
            };
            let want = (at(h) - at(-h)) / (2.0 * h);
            worst = worst.max((slope[k] - want).abs());
            largest = largest.max(want.abs());
        }
        println!("off by {worst:.1e} of {largest:.1e}");
        assert!(largest > 1e-2 && worst < 1e-8 * largest.max(1.0));
    }

    /// The lesson's slope is the slope of what it says is missed, the forces' part and the
    /// energy's.
    #[test]
    fn a_lesson_is_the_slope_of_the_miss() {
        let (net, a, want) = given();
        let solved = Solved { a, energy: want.energy + 0.4, forces: want.forces.iter().enumerate().map(|(i, f)| std::array::from_fn(|x| f[x] + 0.1 * ((3 * i + x) as f64).sin())).collect() };
        for weight in [0.0, 30.0] {
            let (_, slope) = net.lesson::<f64>(&solved, weight);
            let single = net.lesson::<f32>(&solved, weight).1;
            let h = 1e-5;
            let (mut worst, mut largest) = (0.0f64, 0.0f64);
            for k in (0..net.numbers.len()).step_by(61) {
                let at = |by: f64| {
                    let mut n = net.clone();
                    n.numbers[k] += by;
                    n.lesson::<f64>(&solved, weight).0
                };
                let want = (at(h) - at(-h)) / (2.0 * h);
                worst = worst.max((slope[k] - want).abs());
                largest = largest.max(want.abs());
            }
            let (off, size) = slope.iter().zip(&single).fold((0.0, 0.0), |(o, s), (x, y)| (o + (x - y).powi(2), s + x * x));
            println!("weight {weight}: off by {worst:.1e} of {largest:.1e}; in single precision by {:.1e} of it", (off / size).sqrt());
            // What the step leaves of the curve's bending: 4e-4 in this crowded box.
            assert!(largest > 1e-4 && worst < 1e-3 * largest, "{worst:.1e} of {largest:.1e}");
            assert!((off / size).sqrt() < 1e-2);
        }
    }

    #[test]
    fn two_sizes_teach_by_the_slope_of_their_miss() {
        let (mut net, a, _) = given();
        net.unit = 2.0;
        let grown = |by: f64| Arrangement { edge: a.edge * by, at: a.at.iter().map(|x| x.map(|x| x * by)).collect(), ..a.clone() };
        let (small, wide) = (grown(1.0), grown(1.0 + 1e-4));
        // Told that nothing changes, what is missed is the energy's own answer to the edge.
        let told = |a: &Arrangement| Solved { a: a.clone(), energy: 0.0, forces: Vec::new() };
        let (miss, slope) = net.sizes::<f64>(&told(&small), &told(&wide), 3.0);
        let want = 3.0 * (net.answer(&grown(1.0 + 5e-5)).stretch / 2.0 / a.at.len() as f64).powi(2);
        assert!((miss / want - 1.0).abs() < 1e-3, "{miss} {want}");
        let (small, wide) = (told(&small), told(&grown(1.05)));
        let slope_ = net.sizes::<f64>(&small, &wide, 3.0).1;
        assert_eq!(slope.len(), slope_.len());
        let h = 1e-5;
        for k in (0..net.numbers.len()).step_by(97) {
            let at = |by: f64| {
                let mut n = net.clone();
                n.numbers[k] += by;
                n.sizes::<f64>(&small, &wide, 3.0).0
            };
            let want = (at(h) - at(-h)) / (2.0 * h);
            assert!((slope_[k] - want).abs() < 1e-6 * miss.max(1.0), "{} for {want}", slope_[k]);
        }
    }
}
