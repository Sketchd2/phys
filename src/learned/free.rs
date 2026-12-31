//! What the runs say, read off as properties: one free energy fitted to every state's energy
//! and pressure, and the boiling point, the densities and the heat of vaporisation taken from it.
//!
//! ```sh
//! cargo run --release --bin phys-properties -- water.surface 1.013,10 RUNS.. [-- A.large RUNS_OF_EVERY_BEAD..
//!     [-- SOLVED=BOXES.txt CONDITIONS [-- SAID SAID=MOLECULES.txt,..]]]
//! ```
//!
//! # One function
//!
//! `a`, the free energy over the ideal gas's, a molecule and in shares of `kT`, is a smooth
//! function of `1/T` and density. A run gives two of its slopes: the energy above separate
//! molecules, `T u / T`, and the pressure over the ideal gas's. It is nothing where the
//! density is, and starts from there by the second virial coefficient, which is asked of the
//! same surface. So `a = rho g`, and `g` is a Gaussian process whose two lengths and height
//! the runs' own likelihood chooses. No path is chosen: any states that join the thin gas to
//! the liquid by way of the hot fluid will do. (`runs/e8f/hogg/children/simulation.md`, 2.)
//!
//! Temperatures and densities are counted in shares of what the runs span, so nothing here
//! is of the size of any one substance.
//!
//! # What the small network misses
//!
//! After `--` come large networks and runs made with `BEADS=1`. On their arrangements `D` is the
//! large ones' energy less the small one's, meant over a ring's beads; the free energy moves
//! by `<D> - var(D) / 2kT`, and that is one more smooth function, added to the first.
//!
//! # What the large ones miss
//!
//! Last come boxes drawn from the small network's own runs and solved: `BOXES.txt` holds them, `SOLVED`
//! what the electrons said and `CONDITIONS` a line `NAME KELVIN-DENSITY` each. With `D` the large ones less the small and
//! `E` the electrons less the large, the free energy moves further by `<E> - (var E + 2 cov(D, E)) / 2kT`. A state has
//! a box or two, so neither its mean nor how its boxes scatter can be had from it alone: `<E>` is one smooth
//! function of all the boxes, and how far they lie off it, as an energy the same for every state, is
//! chosen with its height by their likelihood. (Taken from the few states with two boxes, four of
//! 32 in the first run on the electrons, the scatter came out at a fifth of what it was, and the
//! fit went through every box's own chance.)
//!
//! # Where it freezes
//!
//! `CRYSTAL=HEARD.txt`, a crystal heard by `phys-crystal hear` ([`super::freezing`]), adds at each pressure where it and the liquid are
//! in balance. A line `moved KCAL ERROR` in the file is what the electrons move the crystal by, of the step that is last here.
//!
//! # What another functional would have said
//!
//! `SAID` holds the same boxes, and the lone molecule's shapes of `MOLECULES.txt`, solved with every other
//! functional asked about the density (`OTHERS=1`, `examples/surface_box.rs`). Each moves the free energy
//! once more, and the same properties are read off for it ([`other`](super::other)).

use super::large::Large;
use super::{shared, Arrangement, Surface, CUBE, SQUARE};
use crate::rng::{Purpose, Stream};

/// kcal/mol a kelvin, and in a hartree.
pub(super) const R: f64 = 0.0019872041;
pub(super) const KCAL: f64 = 627.509474;
const CAL_BAR_CM3: f64 = 1.0 / 41.84;

/// What a row of a fit is of: `x`'s slope of `a`, `rho`'s times `rho`, `a / rho`, `a`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Of {
    Warmth,
    Push,
    Start,
    Whole,
}

#[derive(Debug, Clone, Copy)]
pub struct Row {
    pub x: f64,
    pub rho: f64,
    pub of: Of,
    pub value: f64,
    pub error: f64,
}

/// `a = rho g(x, rho)`, `g` a Gaussian process with a squared-exponential kernel.
#[derive(Debug, Clone)]
pub struct Fit {
    rows: Vec<Row>,
    /// Logarithms of the length in `x`, the length in `rho` and the height.
    pub shape: [f64; 3],
    by: Vec<f64>,
}

/// How two rows go together.
fn kernel(a: (f64, f64, Of), b: (f64, f64, Of), shape: [f64; 3]) -> f64 {
    let [lx, lr, h] = shape.map(f64::exp);
    let (dx, dr) = ((a.0 - b.0) / lx, (a.1 - b.1) / lr);
    // Each side is a factor times g and a factor times g's slope against rho.
    let side = |(_, r, of): (f64, f64, Of)| match of {
        Of::Push => (r, r * r),
        Of::Start => (1.0, 0.0),
        _ => (r, 0.0),
    };
    let ((a0, a1), (b0, b1)) = (side(a), side(b));
    let along = a0 * b0 - a1 * b0 * dr / lr + a0 * b1 * dr / lr + a1 * b1 * (1.0 - dr * dr) / (lr * lr);
    let warm = match (a.2 == Of::Warmth, b.2 == Of::Warmth) {
        (true, true) => (1.0 - dx * dx) / (lx * lx),
        (true, false) => -dx / lx,
        (false, true) => dx / lx,
        _ => 1.0,
    };
    h * h * (-0.5 * (dx * dx + dr * dr)).exp() * along * warm
}

/// The lower triangle of `rows`' own matrix, factored; nothing if it cannot be.
fn factored(rows: &[Row], shape: [f64; 3]) -> Option<Vec<f64>> {
    let n = rows.len();
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let (a, b) = (&rows[i], &rows[j]);
            let mut s = kernel((a.x, a.rho, a.of), (b.x, b.rho, b.of), shape);
            if i == j {
                s += a.error * a.error + 1e-10;
            }
            s -= (0..j).map(|k| l[i * n + k] * l[j * n + k]).sum::<f64>();
            if i == j {
                if s <= 0.0 {
                    return None;
                }
                l[i * n + i] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    Some(l)
}

/// `rows`' values through the factor and, if `whole`, back through it.
fn solved(l: &[f64], rows: &[Row], whole: bool) -> Vec<f64> {
    let n = rows.len();
    let mut y: Vec<f64> = rows.iter().map(|r| r.value).collect();
    for i in 0..n {
        y[i] = (y[i] - (0..i).map(|k| l[i * n + k] * y[k]).sum::<f64>()) / l[i * n + i];
    }
    if whole {
        for i in (0..n).rev() {
            y[i] = (y[i] - (i + 1..n).map(|k| l[k * n + i] * y[k]).sum::<f64>()) / l[i * n + i];
        }
    }
    y
}

impl Fit {
    /// How unlikely the rows are.
    fn unlikely(rows: &[Row], shape: [f64; 3]) -> f64 {
        const FAR: [(f64, f64); 3] = [(-2.0, 2.5), (-2.0, 2.0), (-8.0, 8.0)];
        if shape.iter().zip(FAR).any(|(s, (a, b))| !(a..=b).contains(s)) {
            return 1e10;
        }
        let Some(l) = factored(rows, shape) else { return 1e10 };
        let n = rows.len();
        0.5 * solved(&l, rows, false).iter().map(|x| x * x).sum::<f64>() + (0..n).map(|i| l[i * n + i].ln()).sum::<f64>()
    }

    /// With the lengths and the height that make the rows likeliest.
    pub fn new(rows: Vec<Row>) -> Fit {
        let best = [[-0.7, -0.4, 3.0], [-0.2, 0.2, 4.5]].into_iter().map(|s| lowest(s, [true; 3], &|s| Fit::unlikely(&rows, s))).min_by(|a, b| a.1.total_cmp(&b.1)).expect("two starts").0;
        Fit::shaped(rows, best)
    }

    /// With another's lengths, and only the height its own rows'.
    fn like(rows: Vec<Row>, shape: [f64; 3]) -> Fit {
        let best = [-3.0, 0.0, 3.0].into_iter().map(|h| lowest([shape[0], shape[1], h], [false, false, true], &|s| Fit::unlikely(&rows, s))).min_by(|a, b| a.1.total_cmp(&b.1)).expect("three starts").0;
        Fit::shaped(rows, best)
    }

    pub fn shaped(rows: Vec<Row>, shape: [f64; 3]) -> Fit {
        let l = factored(&rows, shape).expect("a shape its rows allow");
        Fit { by: solved(&l, &rows, true), rows, shape }
    }

    fn at(&self, x: f64, rho: f64, of: Of) -> f64 {
        self.rows.iter().zip(&self.by).map(|(r, b)| b * kernel((x, rho, of), (r.x, r.rho, r.of), self.shape)).sum()
    }
}

/// The lowest place found from `from`, walking along the numbers that are `free` by steps that
/// halve when none is a way down.
fn lowest(from: [f64; 3], free: [bool; 3], of: &dyn Fn([f64; 3]) -> f64) -> ([f64; 3], f64) {
    let (mut at, mut low) = (from, of(from));
    let mut step = 0.4;
    while step > 1e-3 {
        let was = at;
        for k in (0..3).filter(|k| free[*k]) {
            for by in [step, -step] {
                let mut next = at;
                next[k] += by;
                let e = of(next);
                if e < low {
                    (at, low) = (next, e);
                    break;
                }
            }
        }
        // On along the way just gone, for a valley is seldom along one number.
        let next = std::array::from_fn(|k| 2.0 * at[k] - was[k]);
        let e = of(next);
        if e < low {
            (at, low) = (next, e);
        } else if at == was {
            step *= 0.5;
        }
    }
    (at, low)
}

/// What a run said of a state: kelvin, g/cm3; kcal/mol and bar with their errors.
#[derive(Debug, Clone, Copy)]
pub struct State {
    pub kelvin: f64,
    pub density: f64,
    pub energy: [f64; 2],
    pub pressure: [f64; 2],
}

/// The states of a `states.txt`; those that were lost are left out and counted.
pub fn states(text: &str) -> Result<(Vec<State>, usize), String> {
    let (mut out, mut lost) = (Vec::new(), 0);
    for l in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        if l.contains("lost") {
            lost += 1;
            continue;
        }
        let v: Vec<f64> = l.split(['|', ' ']).filter(|w| !w.is_empty()).map(|w| w.parse().map_err(|e| format!("{l}: {e}"))).collect::<Result<_, _>>()?;
        let [kelvin, density, _, _, e, de, p, dp, ..] = v[..] else { return Err(format!("not a state: {l}")) };
        out.push(State { kelvin, density, energy: [e, de], pressure: [p, dp] });
    }
    Ok((out, lost))
}

/// The states with errors as large as the states' own agreement asks for. A run's error is from its few blocks, and
/// a box of 27 waters remembers itself for longer than one: a second run of all of water's 32 states was off the first by
/// 1.4 of the two's errors in energy and 2.2 in pressure. How many times too small they are, in energy
/// and in pressure, is what makes the states likeliest to lie on one smooth free energy.
fn honest(states: &[State], virial: &Virial, molar: f64) -> (Vec<State>, [f64; 2]) {
    let by = |[e, p]: [f64; 2]| -> Vec<State> { states.iter().map(|s| State { energy: [s.energy[0], e * s.energy[1]], pressure: [s.pressure[0], p * s.pressure[1]], ..*s }).collect() };
    let times = [1.0, 1.4, 2.0, 2.8, 4.0];
    let all: Vec<[f64; 2]> = times.iter().flat_map(|e| times.map(|p| [*e, p])).collect();
    let fits = shared(&all, |t| Free::new(&by(*t), virial, molar, None).parts[0].clone());
    let best = all.iter().zip(&fits).map(|(t, f)| (t, Fit::unlikely(&f.rows, f.shape))).min_by(|a, b| a.1.total_cmp(&b.1)).expect("some").0;
    (by(*best), *best)
}

/// The second virial coefficient, cm3/g, at some temperatures.
#[derive(Debug, Clone)]
pub struct Virial(Vec<(f64, f64)>);

impl Virial {
    /// Two molecules at rest in shape, turned at random and moved classically. Inside the
    /// walls nothing was taught: closed.
    pub fn of(surface: &Surface, kelvins: impl Iterator<Item = f64>, draws: usize) -> Virial {
        Virial::by(surface, surface.network.reach, &|a| surface.network.answer(a).energy, kelvins, draws)
    }

    /// The same with what is between molecules, but for the charges, said by another.
    pub fn by(surface: &Surface, reach: f64, network: &(dyn Fn(&Arrangement) -> f64 + Sync), kelvins: impl Iterator<Item = f64>, draws: usize) -> Virial {
        let mut stream = Stream::at(1, 3, 0, Purpose::Teaching);
        let far = 2.5 * reach;
        let (kinds, all, atoms) = (surface.kinds(2), surface.elements.len(), surface.own.atoms);
        let pairs: Vec<(f64, Arrangement)> = (0..draws)
            .map(|n| {
                let r = far * (n as f64 + stream.uniform()) / draws as f64;
                let mut one = || turned(&surface.own.shape, &mut stream);
                let mut at = one();
                at.extend(one().into_iter().map(|x| [x[0] + r, x[1], x[2]]));
                (r, Arrangement { lean: SQUARE, sides: CUBE, edge: f64::INFINITY, kinds: kinds.clone(), at })
            })
            .collect();
        let shut = |a: &Arrangement| (0..atoms).any(|i| (atoms..2 * atoms).any(|j| (0..3).map(|k| (a.at[i][k] - a.at[j][k]).powi(2)).sum::<f64>().sqrt() < surface.walls.nearest[kinds[i] * all + kinds[j]]));
        let energy = |a: &Arrangement| network(a) + surface.charges.answer(a).energy;
        // The network's part of two molecules that do not see each other is not quite nothing.
        let apart = {
            let some: Vec<Arrangement> = pairs.iter().step_by((draws / 200).max(1)).map(|(_, a)| Arrangement { at: a.at.iter().enumerate().map(|(i, x)| if i < atoms { *x } else { [x[0] + 100.0 * far, x[1], x[2]] }).collect(), ..a.clone() }).collect();
            let e = shared(&some, energy);
            e.iter().sum::<f64>() / e.len() as f64
        };
        let u: Vec<Option<f64>> = shared(&pairs, |(_, a)| (!shut(a)).then(|| energy(a) - apart));
        let grams = surface.masses.iter().sum::<f64>() / super::run::GRAM;
        Virial(kelvins.map(|t| {
            let mean = pairs.iter().zip(&u).map(|((r, _), u)| r * r * (u.map_or(0.0, |u| (-(u * KCAL / (R * t)).clamp(-60.0, 500.0)).exp()) - 1.0)).sum::<f64>() / draws as f64;
            (t, -2.0 * std::f64::consts::PI * far * mean * super::run::CM.powi(3) / grams)
        }).collect())
    }

    /// Boyle's temperature, where two molecules' pull and push are even and the coefficient is
    /// nothing, kelvin; and the volume that goes with it, `T dB/dT` there, cm3/g. By these two what one
    /// fluid does is, roughly, what another does.
    pub fn boyle(&self) -> Option<(f64, f64)> {
        let w = self.0.windows(2).find(|w| w[0].1 < 0.0 && w[1].1 >= 0.0)?;
        let ((a, p), (b, q)) = (w[0], w[1]);
        let slope = (q - p) / (1.0 / b - 1.0 / a);
        let t = 1.0 / (1.0 / a - p / slope);
        Some((t, -slope / t))
    }

    /// Between the temperatures it was worked out at, along `1/T`.
    pub fn at(&self, t: f64) -> f64 {
        let i = self.0.partition_point(|v| v.0 < t).clamp(1, self.0.len() - 1);
        let ((a, p), (b, q)) = (self.0[i - 1], self.0[i]);
        p + (q - p) * (1.0 / t - 1.0 / a) / (1.0 / b - 1.0 / a)
    }
}

/// A molecule turned any way about its first atom.
pub(super) fn turned(shape: &[[f64; 3]], stream: &mut Stream) -> Vec<[f64; 3]> {
    let q: [f64; 4] = std::array::from_fn(|_| stream.normal());
    let n = q.iter().map(|x| x * x).sum::<f64>().sqrt();
    let [a, b, c, d] = q.map(|x| x / n);
    let m = [
        [1.0 - 2.0 * (c * c + d * d), 2.0 * (b * c - a * d), 2.0 * (b * d + a * c)],
        [2.0 * (b * c + a * d), 1.0 - 2.0 * (b * b + d * d), 2.0 * (c * d - a * b)],
        [2.0 * (b * d - a * c), 2.0 * (c * d + a * b), 1.0 - 2.0 * (b * b + c * c)],
    ];
    shape.iter().map(|x| std::array::from_fn(|i| (0..3).map(|k| m[i][k] * (x[k] - shape[0][k])).sum())).collect()
}

/// The free energy of a substance over the ideal gas's.
#[derive(Debug, Clone)]
pub struct Free {
    parts: Vec<Fit>,
    /// The largest `1/T` and density of the runs, which `x` and `rho` are shares of.
    most: [f64; 2],
    /// Kelvin, coldest and hottest.
    pub(super) span: [f64; 2],
    /// Grams a mole.
    pub(super) molar: f64,
}

impl Free {
    /// What a bar is, in shares of `kT` a molecule, at a temperature and a density.
    pub(super) fn bar(molar: f64, kelvin: f64, density: f64) -> f64 {
        CAL_BAR_CM3 * molar / 1000.0 / (R * kelvin * density)
    }

    pub fn new(states: &[State], virial: &Virial, molar: f64, shape: Option<[f64; 3]>) -> Free {
        let span = [states.iter().map(|s| s.kelvin).fold(f64::INFINITY, f64::min), states.iter().map(|s| s.kelvin).fold(0.0, f64::max)];
        let most = [1.0 / span[0], states.iter().map(|s| s.density).fold(0.0, f64::max)];
        // A run's error is from a few blocks and can come out much too small.
        const LEAST: [f64; 2] = [0.025, 0.003];
        let mut rows = Vec::new();
        for s in states {
            let (x, rho) = (1.0 / s.kelvin / most[0], s.density / most[1]);
            // a's slope against 1/T is u/R.
            let warm = most[0] / R;
            rows.push(Row { x, rho, of: Of::Warmth, value: s.energy[0] * warm, error: s.energy[1].max(LEAST[0] * R * s.kelvin) * warm });
            let bar = Free::bar(molar, s.kelvin, s.density);
            rows.push(Row { x, rho, of: Of::Push, value: s.pressure[0] * bar - 1.0, error: (s.pressure[1] * bar).max(LEAST[1] / rho) });
        }
        // Below some four tenths of the hottest the pairs' deepest wells are all the coefficient says.
        for i in 0..4 {
            let t = span[1] / (1.0 + 0.5 * i as f64);
            let b = virial.at(t) * most[1];
            rows.push(Row { x: 1.0 / t / most[0], rho: 0.0, of: Of::Start, value: b, error: 0.02 * b.abs() + 0.05 * most[1] });
        }
        let fit = match shape {
            Some(s) => Fit::shaped(rows, s),
            None => Fit::new(rows),
        };
        Free { parts: vec![fit], most, span, molar }
    }

    /// Moved by `<D> - var(D)/2kT` at some states: kelvin, density, that in shares of `kT` a
    /// molecule, and its error.
    pub fn moved(&self, by: &[[f64; 4]]) -> Free {
        let rows = by.iter().map(|&[t, r, value, error]| Row { x: 1.0 / t / self.most[0], rho: r / self.most[1], of: Of::Whole, value, error: error + 0.003 }).collect();
        let mut out = self.clone();
        out.parts.push(Fit::like(rows, self.parts[0].shape));
        out
    }

    /// One smooth function through values that scatter about it by an energy they have in common: the function, and
    /// that energy as a share of `k` times a kelvin. Values are in `kT`.
    fn smooth(&self, values: &[([f64; 2], f64)]) -> (Fit, f64) {
        let by = |scatter: f64| -> Vec<Row> { values.iter().map(|([t, r], v)| Row { x: 1.0 / t / self.most[0], rho: r / self.most[1], of: Of::Whole, value: *v, error: scatter / t }).collect() };
        let warm = values.iter().map(|v| v.0[0]).sum::<f64>() / values.len() as f64;
        (0..36).map(|i| 0.02 * 1.2f64.powi(i) * warm).map(|s| (Fit::like(by(s), self.parts[0].shape), s)).min_by(|a, b| Fit::unlikely(&a.0.rows, a.0.shape).total_cmp(&Fit::unlikely(&b.0.rows, b.0.shape))).expect("a scatter")
    }

    /// What the electrons move the free energy by beyond the large networks, box by box, for
    /// [`Free::moved`]; or whatever is last in each of `boxes` beyond all before it. `molecules` are in a box.
    fn beyond(&self, what: &str, boxes: &[Solve], molecules: f64) -> Vec<[f64; 4]> {
        let (d, e): (Vec<_>, Vec<_>) = boxes.iter().map(|b| ((b.0, b.1), (b.0, b.2))).unzip();
        let ((small, _), (large, scatter)) = (self.smooth(&d), self.smooth(&e));
        let off = |fit: &Fit, v: &([f64; 2], f64)| v.1 - fit.at(1.0 / v.0[0] / self.most[0], v.0[1] / self.most[1], Of::Whole);
        // As energies, which is how they are alike: k times a kelvin, squared.
        let both = d.iter().zip(&e).map(|(a, b)| off(&small, a) * off(&large, b) * a.0[0] * a.0[0]).sum::<f64>() / boxes.len() as f64;
        println!("{what}: {} boxes scatter about one smooth function by {:.2} kcal/mol a box, and share {:+.2} squared with what was missed before", boxes.len(), scatter * R, both * R * R);
        boxes.iter().map(|([t, r], _, e)| [*t, *r, (e - (0.5 * scatter * scatter + both) / (t * t)) / molecules, scatter / t / molecules]).collect()
    }

    pub(super) fn at(&self, t: f64, density: f64, of: Of) -> f64 {
        self.parts.iter().map(|p| p.at(1.0 / t / self.most[0], density / self.most[1], of)).sum()
    }

    /// kcal/mol above separate molecules.
    pub fn energy(&self, t: f64, density: f64) -> f64 {
        self.at(t, density, Of::Warmth) * R / self.most[0]
    }

    /// Bar.
    pub fn pressure(&self, t: f64, density: f64) -> f64 {
        (1.0 + self.at(t, density, Of::Push)) / Free::bar(self.molar, t, density)
    }

    /// The liquid's density at a pressure, g/cm3: the densest at which it pushes so hard.
    pub fn density(&self, t: f64, bar: f64) -> Option<f64> {
        const PLACES: usize = 100;
        let place = |i: usize| self.most[1] * (0.35 + 0.8 * i as f64 / PLACES as f64);
        let off = |r: f64| self.pressure(t, r) - bar;
        let i = (0..PLACES).rev().find(|&i| off(place(i)) < 0.0 && off(place(i + 1)) >= 0.0)?;
        Some(crossing(place(i), place(i + 1), &off))
    }
}

/// Where a rising function is nothing, between two places.
fn crossing(mut a: f64, mut b: f64, of: &dyn Fn(f64) -> f64) -> f64 {
    for _ in 0..40 {
        let m = 0.5 * (a + b);
        if of(m) < 0.0 {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// The free energy's move at each of a directory's states, from what `nets` say of every
/// arrangement less what the surface's own network does. Prints each.
fn misses(surface: &Surface, nets: &[Large], directory: &str) -> Result<Vec<[f64; 4]>, String> {
    let mut files: Vec<_> = std::fs::read_dir(directory).map_err(|e| format!("{directory}: {e}"))?.filter_map(|f| f.ok().map(|f| f.path())).collect();
    files.sort();
    let mut out = Vec::new();
    for f in files {
        let Some((t, r)) = f.file_stem().and_then(|s| s.to_str()).and_then(|s| s.split_once('-')).and_then(|(t, r)| Some((t.parse::<f64>().ok()?, r.parse::<f64>().ok()?))) else { continue };
        let all = super::teach::arrangements(surface, &std::fs::read_to_string(&f).map_err(|e| e.to_string())?)?;
        // Large ones work with every thread they are given, an arrangement at a time.
        let small = shared(&all, |(_, a)| surface.network.answer(a).energy);
        let mut rings: Vec<(&str, Vec<f64>)> = Vec::new();
        for ((name, a), s) in all.iter().zip(small) {
            let d = nets.iter().map(|n| n.answer(a).energy).sum::<f64>() / nets.len() as f64 - s;
            let ring = name.split('q').next().expect("a name");
            match rings.last_mut().filter(|l| l.0 == ring) {
                Some(l) => l.1.push(d),
                None => rings.push((ring, vec![d])),
            }
        }
        if rings.len() < 10 {
            continue;
        }
        let d: Vec<f64> = rings.iter().map(|(_, v)| v.iter().sum::<f64>() / v.len() as f64 * KCAL / (R * t)).collect();
        let n = (all[0].1.at.len() / surface.own.atoms) as f64;
        let moves = |d: &[f64]| {
            let m = d.iter().sum::<f64>() / d.len() as f64;
            (m - d.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (d.len() - 1) as f64 / 2.0) / n
        };
        let parts: Vec<f64> = d.chunks(d.len().div_ceil(5)).filter(|c| c.len() > 1).map(moves).collect();
        let mean = parts.iter().sum::<f64>() / parts.len() as f64;
        let error = (parts.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / ((parts.len() - 1) * parts.len()) as f64).sqrt();
        println!("  {t:4.0} K {r:.3}: the free energy moves {:+.3} +- {:.3} kcal/mol a molecule; {} arrangements", moves(&d) * R * t, error * R * t, d.len());
        out.push([t, r, moves(&d), error]);
    }
    Ok(out)
}

/// A solved box: its state, the large networks' energy less the small one's and the electrons' less the
/// large ones', in `kT` a box.
type Solve = ([f64; 2], f64, f64);

/// The electrons' boxes with their states, and how many molecules are in one, for [`Free::beyond`].
fn solves(surface: &Surface, nets: &[Large], boxes: &str, conditions: &str) -> Result<(Vec<Solve>, f64), String> {
    let (solved, list) = boxes.split_once('=').ok_or("SOLVED=BOXES.txt")?;
    let text = std::fs::read_to_string(conditions).map_err(|e| format!("{conditions}: {e}"))?;
    let mut out = Vec::new();
    let mut molecules = None;
    for b in super::teach::boxes(surface, list.as_ref(), solved.as_ref())? {
        let state = text.lines().find_map(|l| l.split_whitespace().next().filter(|n| *n == b.name).and(l.split_whitespace().nth(1))).ok_or(format!("{}: no state", b.name))?;
        let (t, r) = state.split_once('-').and_then(|(t, r)| Some((t.parse::<f64>().ok()?, r.parse::<f64>().ok()?))).ok_or(format!("{}: not a state: {state}", b.name))?;
        let n = b.solved.a.at.len() / surface.own.atoms;
        if *molecules.get_or_insert(n) != n {
            return Err(format!("{}: boxes of one size only", b.name));
        }
        let large = nets.iter().map(|n| n.answer(&b.solved.a).energy).sum::<f64>() / nets.len() as f64;
        let kt = KCAL / (R * t);
        out.push(([t, r], (large - surface.network.answer(&b.solved.a).energy) * kt, (b.solved.energy - large) * kt));
    }
    Ok((out, molecules.ok_or("no solved box")? as f64))
}

/// The program: see the module.
pub fn run(args: Vec<String>) {
    let usage = "phys-properties SURFACE BAR,BAR.. RUNS.. [-- A.large,B.large RUNS_OF_EVERY_BEAD.. [-- SOLVED=BOXES.txt CONDITIONS [-- SAID SAID=MOLECULES.txt,..]]]";
    let parts: Vec<&[String]> = args.split(|a| a == "--").collect();
    let [surface, bars, runs @ ..] = parts[0] else { panic!("{usage}") };
    let read = |f: &str| std::fs::read_to_string(f).unwrap_or_else(|e| panic!("{f}: {e}"));
    let surface = Surface::read(&read(surface)).expect("a surface");
    let bars: Vec<f64> = bars.split(',').map(|b| b.parse().expect("bar")).collect();
    let (mut all, mut lost) = (Vec::new(), 0);
    for r in runs {
        let (s, l) = states(&read(&format!("{r}/states.txt"))).expect("states");
        all.extend(s);
        lost += l;
    }
    assert!(all.len() > 3, "{usage}");
    println!("{} states, {lost} more were lost", all.len());
    let (cold, hot) = all.iter().fold((f64::INFINITY, 0.0f64), |(a, b), s| (a.min(s.kelvin), b.max(s.kelvin)));
    let virial = Virial::of(&surface, (0..=30).map(|i| 1.0 / ((1.0 - i as f64 / 30.0) / cold + i as f64 / 30.0 / hot)), 20000);
    let molar = surface.masses.iter().sum::<f64>() / super::run::GRAM * 6.02214076e23;
    let (all, times) = honest(&all, &virial, molar);
    println!("the runs' errors are taken {:.1} times as large as they say in energy and {:.1} in pressure, by how the states agree", times[0], times[1]);
    let free = Free::new(&all, &virial, molar, None);
    // What each step moves the free energy by, one upon another.
    let mut moves: Vec<(&str, Vec<[f64; 4]>)> = Vec::new();
    // And what each other functional does after them all: inside molecules, and between.
    let mut others: Vec<(String, Vec<[f64; 4]>, Vec<[f64; 4]>)> = Vec::new();
    if let Some([nets, dirs @ ..]) = parts.get(1) {
        let nets: Vec<Large> = nets.split(',').map(|f| Large::read(&read(f)).expect("a large network")).collect();
        moves.push(("on the large networks' surface", dirs.iter().flat_map(|d| misses(&surface, &nets, d).expect("runs of every bead")).collect()));
        if let Some(solved) = parts.get(2) {
            let [boxes, conditions] = solved else { panic!("{usage}") };
            let (solved, molecules) = solves(&surface, &nets, boxes, conditions).expect("solved boxes");
            moves.push(("on the electrons'", free.beyond("electrons less the large networks", &solved, molecules)));
            if let Some([said, molecules_said]) = parts.get(3) {
                let known = super::other::alone(&surface, molecules_said).expect("the lone molecule's shapes");
                let list = boxes.split_once('=').expect("read before").1;
                let names: Vec<_> = super::teach::boxes(&surface, list.as_ref(), boxes.split_once('=').expect("read before").0.as_ref()).expect("read before").into_iter().map(|b| (b.name, b.solved.a)).collect();
                let between = super::other::between(&surface, &known, said, &names).expect("what the others say of the boxes");
                let mut inside: Vec<Vec<[f64; 4]>> = vec![Vec::new(); known.len()];
                for d in dirs {
                    inside.iter_mut().zip(super::other::inside(&surface, &known, d).expect("runs of every bead")).for_each(|(a, b)| a.extend(b));
                }
                for (((name, own), between), inside) in known.iter().zip(between).zip(inside) {
                    println!("{name}: of a molecule alone known to {:.3} kcal/mol", own.held * KCAL);
                    let rows: Vec<Solve> = solved.iter().zip(between).map(|((s, d, e), x)| (*s, d + e, x * KCAL / (R * s[0]))).collect();
                    others.push((name.clone(), inside, free.beyond(name, &rows, molecules)));
                }
            }
        }
    }
    println!("the second virial coefficient at {hot:.0} K: {:.1} cm3/mol, at {:.0} K {:.0}", virial.at(hot) * molar, 0.4 * hot, virial.at(0.4 * hot) * molar);
    // Whether the states agree with each other: each foretold by the rest, in shares of the two's errors.
    let foretold: Vec<(f64, f64, State)> = shared(&(0..all.len()).collect::<Vec<_>>(), |&i| {
        let mut rest = all.clone();
        let s = rest.remove(i);
        let f = Free::new(&rest, &virial, molar, Some(free.parts[0].shape));
        ((f.energy(s.kelvin, s.density) - s.energy[0]) / s.energy[1].max(0.025 * R * s.kelvin), (f.pressure(s.kelvin, s.density) - s.pressure[0]) / s.pressure[1].max(1.0), s)
    });
    let rms = |of: &dyn Fn(&(f64, f64, State)) -> f64| (foretold.iter().map(|x| of(x).powi(2)).sum::<f64>() / foretold.len() as f64).sqrt();
    println!("each state foretold by the others: off by {:.1} of its own errors in energy and {:.1} in pressure, root mean square", rms(&|x| x.0), rms(&|x| x.1));
    for (e, p, s) in foretold.iter().filter(|x| x.0.abs() > 4.0 || x.1.abs() > 4.0) {
        println!("  {:.0} K {:.3}: energy off by {e:+.1} of its error, pressure by {p:+.1}", s.kelvin, s.density);
    }
    // Drawn again within the runs' errors, for the errors of what is read off.
    let mut stream = Stream::at(1, 4, 0, Purpose::Teaching);
    let mut again = |by: &[&Vec<[f64; 4]>]| -> Free {
        let some: Vec<State> = all.iter().map(|s| State { energy: [s.energy[0] + s.energy[1] * stream.normal(), s.energy[1]], pressure: [s.pressure[0] + s.pressure[1] * stream.normal(), s.pressure[1]], ..*s }).collect();
        by.iter().fold(Free::new(&some, &virial, molar, Some(free.parts[0].shape)), |f, by| f.moved(&by.iter().map(|m| [m[0], m[1], m[2] + m[3] * stream.normal(), m[3]]).collect::<Vec<_>>()))
    };
    let whole: Vec<&Vec<[f64; 4]>> = moves.iter().map(|m| &m.1).collect();
    let mut ways: Vec<(String, Vec<&Vec<[f64; 4]>>)> = vec![("as it was run".into(), Vec::new())];
    ways.extend(moves.iter().enumerate().map(|(i, m)| (m.0.to_string(), whole[..=i].to_vec())));
    ways.extend(others.iter().map(|(name, inside, between)| (format!("on {name}'s electrons"), [&whole[..], &[inside, between]].concat())));
    let (waves, atoms) = (super::boiling::Waves::of(&surface), surface.own.atoms);
    println!("a molecule alone: waves of {} K, a gas's heat capacity {:.2} cal/mol/K at 300 K", waves.kelvins.iter().map(|w| format!("{w:.0}")).collect::<Vec<_>>().join(", "), waves.heat(300.0, atoms));
    let crystal = std::env::var("CRYSTAL").ok().map(|f| super::freezing::Solid::read(&read(&f)).expect("a crystal that was heard"));
    let same = super::freezing::alike(&surface) as f64;
    // The temperatures the liquid's own numbers are read at, the same for every way.
    let first = free.boils(&free.curve(), bars[0]).map(|b| b.kelvin);
    for (name, by) in &ways {
        println!("{name}:");
        let f = by.iter().fold(free.clone(), |f, by| f.moved(by));
        let mut chance = Stream::at(1, 5, 0, Purpose::Teaching);
        let drawn: Vec<(Free, Option<super::freezing::Solid>)> = (0..20).map(|_| (again(by), crystal.as_ref().map(|c| c.again(&mut chance)))).collect();
        // One free energy's every number, those it has none of left out.
        let numbers = |(f, crystal): &(Free, Option<super::freezing::Solid>)| -> Vec<Option<f64>> {
            let curve = f.curve();
            let mut out = Vec::new();
            for &bar in &bars {
                match f.boils(&curve, bar) {
                    Some(b) => {
                        let heat = |r: f64| Some(waves.heat(b.kelvin, atoms) + f.holds(b.kelvin, r));
                        out.extend([Some(b.kelvin), Some(f.takes(&b)), Some(b.liquid), Some(b.gas), heat(b.liquid), heat(b.gas)]);
                    }
                    None => out.extend([None; 6]),
                }
            }
            out.extend(curve.critical.map_or([None; 3], |c| c.map(Some)));
            for t in [0.8, 0.95].iter().filter_map(|s| first.map(|t| s * t)) {
                let r = f.density(t, bars[0]);
                out.extend([r, r.map(|r| waves.heat(t, atoms) + f.holds(t, r)), r.map(|r| 1e6 * f.gives(t, r))]);
            }
            for &bar in &bars {
                let m = crystal.as_ref().and_then(|c| c.melts(bar, &|t| Some(f.potential(&surface, &waves, t, f.density(t, bar)?, same))));
                out.extend(m.map_or([None; 3], |m| [Some(m.kelvin), Some(m.takes), Some(surface.masses.iter().sum::<f64>() / super::run::GRAM / (m.room * super::run::CM.powi(3)))]));
            }
            out
        };
        // What the crystal has over the liquid where it was heard: where they are in balance may lie outside of that.
        let over: Vec<String> = crystal.iter().flat_map(|c| c.kelvins().into_iter().map(|t| {
            let liquid = f.density(t, bars[0]).map(|r| f.potential(&surface, &waves, t, r, same));
            match (liquid, c.potential(t, bars[0])) {
                (Some(l), Some((s, _))) => format!("{:+.3} at {t:.0} K", s - l),
                (None, _) => format!("no liquid at {t:.0} K"),
                _ => format!("no crystal at {t:.0} K"),
            }
        })).collect();
        let (is, again) = (numbers(&(f, crystal.clone())), shared(&drawn, numbers));
        let say = |i: usize, digits: usize| -> String {
            let Some(x) = is[i] else { return "none".into() };
            let got: Vec<f64> = again.iter().filter_map(|d| d[i]).collect();
            let m = got.iter().sum::<f64>() / got.len().max(1) as f64;
            let e = (got.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (got.len().max(2) - 1) as f64).sqrt();
            format!("{x:.digits$} +- {e:.digits$}{}", if got.len() < drawn.len() { format!(" (nothing in {} of {})", drawn.len() - got.len(), drawn.len()) } else { String::new() })
        };
        println!("  bar | boils at, K | takes, kcal/mol | liquid, g/cm3 | gas | heat capacity of the liquid, cal/mol/K | of the gas");
        for (i, bar) in bars.iter().enumerate() {
            println!("  {bar} | {}", (0..6).map(|k| say(6 * i + k, [1, 2, 3, 5, 1, 1][k])).collect::<Vec<_>>().join(" | "));
        }
        let from = 6 * bars.len();
        println!("  liquid and gas are one from {} K, {} bar, {} g/cm3", say(from, 0), say(from + 1, 0), say(from + 2, 3));
        for (i, t) in [0.8, 0.95].iter().filter_map(|s| first.map(|t| s * t)).enumerate() {
            let from = from + 3 + 3 * i;
            println!("  liquid at {t:.0} K and {} bar: {} g/cm3; heat capacity {} cal/mol/K; a bar takes off {} millionths", bars[0], say(from, 3), say(from + 1, 1), say(from + 2, 0));
        }
        if crystal.is_some() {
            println!("  the crystal less the liquid at {} bar, kcal/mol a molecule: {}", bars[0], over.join(", "));
            println!("  bar | freezes at, K | takes, kcal/mol | crystal, g/cm3");
            let from = is.len() - 3 * bars.len();
            for (i, bar) in bars.iter().enumerate() {
                println!("  {bar} | {} | {} | {}", say(from + 3 * i, 1), say(from + 3 * i + 1, 2), say(from + 3 * i + 2, 3));
            }
        }
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;

    /// Van der Waals's fluid: `a = -ln(1 - b rho) - c rho / T`, its critical point at
    /// `8 c / 27 b`, and every answer known. `b` in cm3/g, `c` in K cm3/g.
    pub const B: f64 = 0.7;
    pub const C: f64 = 1500.0;
    pub const MOLAR: f64 = 40.0;

    pub fn told(t: f64, rho: f64) -> State {
        State { kelvin: t, density: rho, energy: [-R * C * rho, 0.0], pressure: [(1.0 / (1.0 - B * rho) - C * rho / t) / Free::bar(MOLAR, t, rho), 0.0] }
    }

    pub fn fluid() -> Free {
        let states: Vec<State> = [1000.0, 700.0, 450.0, 330.0, 260.0].iter().flat_map(|&t| (1..=8).map(move |i| told(t, 0.15 * i as f64))).collect();
        let virial = Virial((0..40).map(|i| 1.0 / (1.0 / 260.0 + i as f64 / 39.0 * (1.0 / 1000.0 - 1.0 / 260.0))).map(|t| (t, B - C / t)).collect());
        Free::new(&states, &virial, MOLAR, None)
    }

    /// A move of the free energy that is known moves the boiling point as the moved fluid's own.
    #[test]
    fn a_move_of_the_free_energy_moves_the_boiling_point() {
        // Every pair held less by c -> 0.97 c: a moves by +0.03 c rho / T.
        let f = fluid();
        let by: Vec<[f64; 4]> = [900.0, 600.0, 400.0, 300.0, 265.0].iter().flat_map(|&t| (1..=5).map(move |i| [t, 0.23 * i as f64, 0.03 * C * 0.23 * i as f64 / t, 0.0])).collect();
        let boils = |f: &Free| f.boils(&f.curve(), 10.0).expect("it boils");
        let (at, is) = (boils(&f), boils(&f.moved(&by)).kelvin);
        // At one pressure the liquid's chemical potential moves by as much, to first order, and the
        // two's difference rises by what boiling takes over R T^2.
        let (was, r) = (at.kelvin, at.liquid);
        let slope = f.takes(&at) / (R * was * was);
        let want = -0.03 * C * r / was / slope;
        println!("moved {:.2} K, by its slope {want:.2}", is - was);
        assert!(want < -3.0 && ((is - was) / want - 1.0).abs() < 0.12, "{} for {want}", is - was);
    }

    #[test]
    fn the_kernels_slopes_are_its_slopes() {
        let shape = [-0.6, -0.4, 0.3];
        let whole = |x: f64, r: f64, b| kernel((x, r, Of::Whole), b, shape);
        let h = 1e-5;
        for b in [(0.4, 0.8, Of::Whole), (0.4, 0.8, Of::Push), (0.4, 0.8, Of::Warmth), (0.4, 0.0, Of::Start)] {
            let (x, r) = (0.7, 0.5);
            let near = |got: f64, want: f64| assert!((got - want).abs() < 1e-8, "{b:?}: {got} {want}");
            near(kernel((x, r, Of::Warmth), b, shape), (whole(x + h, r, b) - whole(x - h, r, b)) / (2.0 * h));
            near(kernel((x, r, Of::Push), b, shape), r * (whole(x, r + h, b) - whole(x, r - h, b)) / (2.0 * h));
            near(kernel((x, r, Of::Start), b, shape), whole(x, r, b) / r);
            near(kernel((x, r, Of::Push), b, shape), kernel(b, (x, r, Of::Push), shape));
        }
    }

    /// States scattered by three times what they say in pressure and by what they say in energy are found out.
    #[test]
    fn errors_that_are_too_small_are_found_out() {
        let mut stream = Stream::at(4, 4, 4, Purpose::Teaching);
        let virial = Virial((0..40).map(|i| 1.0 / (1.0 / 260.0 + i as f64 / 39.0 * (1.0 / 1000.0 - 1.0 / 260.0))).map(|t| (t, B - C / t)).collect());
        let states: Vec<State> = [1000.0, 700.0, 450.0, 330.0, 260.0].iter().flat_map(|&t| (1..=8).map(move |i| told(t, 0.15 * i as f64))).map(|s| State { energy: [s.energy[0] + 0.08 * stream.normal(), 0.08], pressure: [s.pressure[0] + 180.0 * stream.normal(), 60.0], ..s }).collect();
        let (is, [energy, pressure]) = honest(&states, &virial, MOLAR);
        println!("{energy} {pressure}");
        assert!(energy <= 1.4 && (2.0..=4.0).contains(&pressure) && is[0].pressure[1] == 60.0 * pressure);
    }

    #[test]
    fn boyles_temperature_is_where_the_coefficient_is_nothing() {
        // Van der Waals's: b - c/T, nothing at c/b, and its volume b.
        let v = Virial((1..60).map(|i| 100.0 * i as f64).map(|t| (t, B - C / t)).collect());
        let (t, volume) = v.boyle().expect("a crossing");
        assert!((t / (C / B) - 1.0).abs() < 1e-9 && (volume / B - 1.0).abs() < 1e-9, "{t} {volume}");
    }

    #[test]
    fn states_are_read_and_the_lost_counted() {
        let (s, lost) = states("# kelvin\n1000.0 0.1000 27 10.0 | -0.8150 0.0609 | 402.9 7.5 | 0.9928\n400.0 0.9 27 lost: after 2 ps\n").expect("states");
        assert_eq!((s.len(), lost, s[0].energy, s[0].pressure), (1, 1, [-0.815, 0.0609], [402.9, 7.5]));
    }

    /// Boxes a state each, scattered about a smooth miss that is known: the scatter is found, and the move is
    /// that miss less half of it squared, less what is shared with the first step's.
    #[test]
    fn the_electrons_move_is_found_from_a_box_a_state() {
        let f = fluid();
        let mut stream = Stream::at(9, 9, 9, Purpose::Teaching);
        // Kelvin: energies over k.
        let (a, b, shared) = (300.0, 500.0, 0.4);
        let miss = |t: f64, r: f64| 400.0 * r * r / t;
        let boxes: Vec<Solve> = (0..128).map(|i| {
            let (t, r) = ([260.0, 330.0, 420.0, 550.0, 720.0, 1000.0][i % 6], 0.1 + 0.95 * stream.uniform());
            let (x, y) = (stream.normal(), stream.normal());
            ([t, r], a * x / t, miss(t, r) + b * (shared * x + (1.0f64 - shared * shared).sqrt() * y) / t)
        }).collect();
        let moves = f.beyond("a box", &boxes, 8.0);
        let scatter = moves[0][3] * 8.0 * moves[0][0];
        println!("scatter {scatter:.0} K for {b}");
        assert!((scatter / b - 1.0).abs() < 0.2, "{scatter}");
        let is = f.moved(&moves);
        for (t, r) in [(330.0, 0.9), (420.0, 0.8), (550.0, 0.6)] {
            let got = (is.at(t, r, Of::Whole) - f.at(t, r, Of::Whole)) * 8.0;
            let want = miss(t, r) - (0.5 * b * b + a * b * shared) / (t * t);
            println!("{t} {r}: {got:.2} for {want:.2}");
            // A few boxes' worth of each one's own scatter.
            assert!((got - want).abs() < 0.4 * b / t, "{t} {r}: {got} for {want}");
        }
    }
}
