//! A box without a gap: levels filled in part, by Fermi and Dirac, over all its ways of turning.
//!
//! A metal's levels run on through the last one filled, and which way of turning has how many of its
//! electrons is part of the answer. Whole orbitals, as many in every way ([`super::solve`]), have no
//! solution there: two levels cross, the filling jumps, the matrix with it. So each level at `e` holds
//! `f = 1 / (1 + exp((e - mu) / kT))` of an electron of each spin, one `mu` for all the ways, and what is least is
//! the **free energy** `A = E - T S`, `S = -2 sum (f ln f + (1 - f) ln (1 - f))`. The solution's energy
//! is `A`, and its forces are `A`'s slope.
//!
//! **The electrons' cold energy.** The width is there for the sums over the ways to converge, not because the metal
//! is that hot. `A` falls and `E` rises by the same `c T^2` at first (Gillan, J. Phys.: Condens. Matter 1, 689,
//! 1989), so half way between them, `A + T S / 2`, is the cold energy but for the fourth power ([`Smeared::cold`]).
//!
//! **What is made small.** The other solvers ask that the matrix and the density commute. Here that is not enough: a density
//! that fills the right orbitals by the wrong amounts commutes too. In the levels `e_i` the density `P` was
//! made at, the next one differs from it to first order by
//!
//! `(f_i - f_j) / (e_i - e_j) (<i|F|j> - e_i d_ij - dmu d_ij)`,
//!
//! the fraction being `f'` between equal levels and `dmu` what keeps the count. That is the
//! orbitals' turning and the filling's change in one, weighed as the density feels them, and the solve is done when it is small.
//!
//! **How it is made small.** What is sought is the matrix `F'` whose levels, filled, give a density whose matrix is `F'`. The
//! other solvers extrapolate the matrices the densities give and take the result whole. Copper's 3d levels lie at the Fermi level
//! and a small move of them moves whole electrons, whose repulsion moves them back and further: taken whole, two atoms in
//! eight ways went to and fro by an electron and more for as long as they were watched. So each step has `F'` and what it gave, `F`, the
//! extrapolation is of their differences, and only [`TAKEN`] of the difference left is taken (Pulay's mixing of the
//! potential). The differences are weighed by the fraction above at a width of [`WEIGHED`], where that is wider than the levels': at the
//! levels' own the few of them at the Fermi level count for everything, far from the answer where they say nothing.
//!
//! **Waves of any length.** Functions that repeat or change sign are the waves of half a turn a cell and none; copper wants dozens of
//! others between. One turning by `2 pi q` a cell is `C + i S` with `C = sum_T cos(k.T) f(r - T)` and `S` likewise with sines,
//! and both are real functions made of the same images: so a way is a basis with every shell twice, its cosines and its
//! sines, and all that makes densities and matrices on a grid serves as it stands. An orbital `(a + i b) (C + i S)` and the same times `i` are the two rows
//! `(a, -b)` and `(b, a)` over `(C, S)`, which together have the orbital's density; the matrix `[[R, I], [-I, R]]` they are
//! the levels of, each level twice, has `R = CC + SS` and `I = CS - SC`, which is the grid's matrix `M` and the same
//! turned a quarter, `J M J^T`, together ([`quarters`]). Sums over images, of overlap, kinetic energy and attraction, are
//! made in that form at once (`periodic::of_parts`). With `C` and `S` each `2^(1/2)` larger the pair of rows counts as two electrons do, and a way
//! has half its share of the density.
//!
//! In its own file, with its own loop, so that nothing here can move an answer of the solvers for gaps.

mod denser;
mod together;
pub use denser::{standing, Denser};

use super::super::occupied::{applied, between, Reference};
use super::*;

/// What a solve with levels filled in part has besides ([`super::super::Report::smeared`]).
#[derive(Debug, Clone)]
pub struct Smeared {
    /// The Fermi level, hartree, from the box's own zero of potential.
    pub fermi: f64,
    /// `T S`, hartree: what the solution's energy has been lowered by.
    pub heat: f64,
    /// The energy with the electrons cold, hartree.
    pub cold: f64,
    /// Each way's levels up to some way above the Fermi level, a wave's twice each.
    pub levels: Vec<Vec<f64>>,
    /// The largest number in the density's last change ([`self`]).
    pub left: f64,
    /// What a finer grid of waves makes of it (`Settings::denser`).
    pub denser: Option<Denser>,
}

/// The waves of a grid of `times` along the box's sides, `Settings::waves`: `(n + by) / times` of a turn a cell.
///
/// `by` a quarter is worth having in a crystal whose cell is its own mirror image: with the wave turning the other
/// way along any side, which are then the same to it, these are the grid of twice as many along every side, `(n + 1/2) / 2 times`.
pub fn waves(times: [usize; 3], by: f64) -> Vec<[f64; 3]> {
    let [a, b, c] = times;
    let all = (0..a).flat_map(|i| (0..b).flat_map(move |j| (0..c).map(move |k| [i, j, k])));
    all.map(|n| std::array::from_fn(|k| (n[k] as f64 + by) / times[k] as f64)).collect()
}

/// `(M + J M J^T) / 2` of each way's matrix, `J` a quarter turn between cosines and sines: what of it
/// a wave's levels see.
fn quarters(all: &mut [Matrix]) {
    for m in all {
        let (n, two) = (m.n / 2, m.n);
        for i in 0..n {
            for j in 0..n {
                let at = [i * two + j, (n + i) * two + n + j, i * two + n + j, (n + i) * two + j];
                let (r, s) = (0.5 * (m.a[at[0]] + m.a[at[1]]), 0.5 * (m.a[at[2]] - m.a[at[3]]));
                (m.a[at[0]], m.a[at[1]], m.a[at[2]], m.a[at[3]]) = (r, r, s, -s);
            }
        }
    }
}

/// Every way's matrix of `grids` at the densities `p` and the energies, as [`Grids::matrices`].
fn matrices(grids: &mut Grids, ways: &Ways, p: &[Matrix], timing: &mut [f64; 5]) -> (Vec<Matrix>, [f64; 3]) {
    let (mut f, energies) = grids.matrices(ways, p, timing);
    if ways.all[0].cell.wave.is_some() {
        quarters(&mut f);
    }
    (f, energies)
}

/// [`matrices`] at the density the levels of `from` make, by `with` where it is given.
fn matrices_of(grids: &mut Grids, with: Option<&together::Together>, ways: &Ways, from: &Filling, p: &[Matrix], timing: &mut [f64; 5]) -> (Vec<Matrix>, [f64; 3]) {
    let Some(with) = with else { return matrices(grids, ways, p, timing) };
    let clock = Instant::now();
    let (waves, orbitals) = (waves_of(ways), from.rooted(ways.n()));
    let ((slopes, constant), energies) = from_orbitals(grids, with, ways, &waves, &orbitals, p, clock, timing);
    let clock = Instant::now();
    let mut f = with.matrices(1, &waves, &slopes);
    for (m, way) in f.iter_mut().zip(&ways.all) {
        add(&mut m.a, &way.h.a, 1.0);
        add(&mut m.a, &way.s.a, constant);
    }
    quarters(&mut f);
    timing[3] += clock.elapsed().as_secs_f64();
    (f, energies)
}

/// The waves the ways are.
fn waves_of(ways: &Ways) -> Vec<[f64; 3]> {
    ways.all.iter().map(|w| w.cell.wave.expect("a wave").0).collect()
}

/// [`Grids::potential`] by `with`, of rooted orbitals.
#[allow(clippy::too_many_arguments)]
fn from_orbitals(grids: &mut Grids, with: &together::Together, ways: &Ways, waves: &[[f64; 3]], orbitals: &[Vec<f64>], p: &[Matrix], clock: Instant, timing: &mut [f64; 5]) -> (([Vec<f64>; 4], f64), [f64; 3]) {
    let [rho, ..] = with.density(0, waves, orbitals, 2.0 * ways.share, false);
    let dens = with.density(1, waves, orbitals, ways.share, ways.problem.functional.needs_gradient());
    grids.potential_of(ways, p, rho, Some(dens), clock, timing)
}

/// The part of a level `x` widths above the Fermi level that is filled.
fn filled(x: f64) -> f64 {
    if x > 0.0 { (-x).exp() / (1.0 + (-x).exp()) } else { 1.0 / (1.0 + x.exp()) }
}

/// The Fermi level at which the ways' levels, each counting `share`, hold `pairs`.
fn fermi(levels: &[&[f64]], share: f64, pairs: f64, width: f64) -> f64 {
    let held = |mu: f64| share * levels.iter().flat_map(|l| l.iter()).map(|e| filled((e - mu) / width)).sum::<f64>();
    let all = || levels.iter().flat_map(|l| l.iter()).copied();
    let (mut low, mut high) = (all().fold(f64::INFINITY, f64::min) - 40.0 * width, all().fold(f64::NEG_INFINITY, f64::max) + 40.0 * width);
    assert!(held(high) > pairs, "more electrons than the functions hold");
    // Down to neighbouring numbers.
    loop {
        let mid = 0.5 * (low + high);
        if mid <= low || mid >= high {
            return mid;
        }
        if held(mid) < pairs { low = mid } else { high = mid }
    }
}

/// Every way's levels and how far each is filled, and what they make.
struct Filling {
    /// The matrices these are the levels of.
    of: Vec<Half>,
    ways: Vec<Reference>,
    parts: Vec<Vec<f64>>,
    fermi: f64,
    /// `T S` of both spins.
    heat: f64,
}

/// The part of the difference between a step's matrix and the one its density gives that the next takes.
const TAKEN: f64 = 0.3;

/// The least width, hartree, the differences are weighed at.
const WEIGHED: f64 = 0.05;

/// A matrix the loop has seen: without its shift, and the filling its density was made with.
struct Seen {
    f: Vec<Half>,
    from: std::rc::Rc<Filling>,
    error: Vec<f64>,
}

struct Loop<'a> {
    ways: &'a Ways<'a>,
    width: f64,
    pairs: f64,
    /// The first filling's levels: errors of different steps are compared in them.
    basis: std::rc::Rc<Filling>,
}

/// Below this a level is empty.
const EMPTY: f64 = 1e-15;

impl Filling {
    fn of(ways: &Ways, f: &[Matrix], width: f64, pairs: f64) -> Filling {
        let of: Vec<Reference> = ways.all.iter().zip(f).map(|(way, f)| Reference::of(f, &Metric { overlap: &way.s, factor: &way.ortho.z, out: way.ortho.out.as_deref() })).collect();
        let mu = fermi(&of.iter().map(|r| &r.levels[..]).collect::<Vec<_>>(), ways.share, pairs, width);
        let parts: Vec<Vec<f64>> = of.iter().map(|r| r.levels.iter().map(|e| filled((e - mu) / width)).collect()).collect();
        let one = |x: f64| if x > 0.0 { x * x.ln() } else { 0.0 };
        // 1 - f by its own exponential, which keeps its digits where f is nearly one.
        let entropy: f64 = of.iter().flat_map(|r| &r.levels).map(|e| -(one(filled((e - mu) / width)) + one(filled((mu - e) / width)))).sum();
        Filling { of: f.iter().map(Half::of).collect(), ways: of, parts, fermi: mu, heat: 2.0 * ways.share * width * entropy }
    }

    /// The orbitals that hold anything, a row each, times the root of what they hold.
    fn rooted_of(r: &Reference, parts: &[f64], n: usize) -> Vec<f64> {
        let some = parts.iter().take_while(|f| **f > EMPTY).count();
        r.by_level.chunks_exact(n).zip(parts).take(some).flat_map(|(row, f)| row.iter().map(move |x| x * f.sqrt())).collect()
    }

    /// [`Filling::rooted_of`] each way.
    fn rooted(&self, n: usize) -> Vec<Vec<f64>> {
        self.ways.iter().zip(&self.parts).map(|(r, parts)| Self::rooted_of(r, parts, n)).collect()
    }

    /// Each way's density of one spin, and the energy-weighted one.
    fn densities(&self, n: usize) -> (Densities, Densities) {
        self.ways.iter().zip(&self.parts).map(|(r, parts)| {
            let some = parts.iter().take_while(|f| **f > EMPTY).count();
            let rooted = Self::rooted_of(r, parts, n);
            super::super::occupied::Found { orbitals: rooted, levels: r.levels[..some].to_vec(), steps: 0, whole: 1, left: 0.0, gap: None }.densities()
        }).unzip()
    }
}

impl Loop<'_> {
    /// The difference between the matrices `f` and those `from` has the levels of, weighed, in the first
    /// filling's levels; and the most that the density would change by, in its own.
    fn error(&self, f: &[Matrix], from: &Filling) -> (Vec<f64>, f64) {
        let n = self.ways.n();
        // F in the levels, less the levels.
        let changes: Vec<Vec<f64>> = f.iter().zip(&from.ways).map(|(f, r)| {
            let m = r.levels.len();
            let mut g = between(&r.by_level, &applied(&f.a, n, n, &r.by_level), n);
            (0..m).for_each(|i| g[i * m + i] -= r.levels[i]);
            g
        }).collect();
        let soft = self.width.max(WEIGHED);
        // The fraction between two levels at the width `w`, filled `fi` and `fj`.
        let fraction = |w: f64, apart: f64, fi: f64, fj: f64| if apart.abs() > 1e-4 * w { (fi - fj) / apart } else { -0.25 * (fi + fj) * (2.0 - fi - fj) / w };
        let (mut up, mut down) = (0.0, 0.0);
        for (g, parts) in changes.iter().zip(&from.parts) {
            let m = parts.len();
            for (i, f) in parts.iter().enumerate() {
                let slope = fraction(self.width, 0.0, *f, *f);
                (up, down) = (up + slope * g[i * m + i], down + slope);
            }
        }
        // With every level full or empty the count keeps itself.
        let dmu = if down < 0.0 { up / down } else { 0.0 };
        let (mut all, mut most) = (Vec::new(), 0.0f64);
        for (((mut g, r), parts), (first, way)) in changes.into_iter().zip(&from.ways).zip(&from.parts).zip(self.basis.ways.iter().zip(&self.ways.all)) {
            let m = parts.len();
            let softly: Vec<f64> = r.levels.iter().map(|e| filled((e - from.fermi) / soft)).collect();
            for i in 0..m {
                g[i * m + i] -= dmu;
                for j in 0..m {
                    let apart = r.levels[i] - r.levels[j];
                    let x = &mut g[i * m + j];
                    most = most.max((*x * fraction(self.width, apart, parts[i], parts[j])).abs());
                    *x *= fraction(soft, apart, softly[i], softly[j]);
                }
            }
            // U = T0^T S T, then U g U^T.
            let u = between(&first.by_level, &applied(&way.s.a, n, n, &r.by_level), n);
            all.extend(between(&between(&u, &g, m), &u, m));
        }
        (all, most)
    }

    fn whole(f: &[Half], shift: Option<&[Matrix]>) -> Vec<Matrix> {
        let mut f: Vec<Matrix> = f.iter().map(|f| f.whole()).collect();
        if let Some(shift) = shift {
            f.iter_mut().zip(shift).for_each(|(f, s)| add(&mut f.a, &s.a, 1.0));
        }
        f
    }

    /// Notes the matrices `f`, less their shift, that the density made with `from` gave, and makes the
    /// next filling, of what the matrices seen come to together.
    fn next(&self, seen: &mut Vec<Seen>, f: &[Matrix], from: &std::rc::Rc<Filling>, error: Vec<f64>, shift: Option<&[Matrix]>) -> Filling {
        seen.push(Seen { f: f.iter().map(Half::of).collect(), from: from.clone(), error });
        if seen.len() > REMEMBERED {
            seen.remove(0);
        }
        let weights = (seen.len() > 1).then(|| super::super::super::scf::diis_weights(&seen.iter().map(|s| &s.error[..]).collect::<Vec<_>>())).flatten().unwrap_or_else(|| {
            let mut last = vec![0.0; seen.len()];
            *last.last_mut().expect("just noted") = 1.0;
            last
        });
        let mut f: Vec<Matrix> = (0..self.ways.all.len()).map(|k| {
            let mut f = Half::mixed(&weights, &seen.iter().map(|s| &s.from.of[k]).collect::<Vec<_>>());
            f.a.iter_mut().for_each(|x| *x *= 1.0 - TAKEN);
            add(&mut f.a, &Half::mixed(&weights, &seen.iter().map(|s| &s.f[k]).collect::<Vec<_>>()).a, TAKEN);
            f
        }).collect();
        // The weights add up to one, so the shift goes in once, after them.
        if let Some(shift) = shift {
            f.iter_mut().zip(shift).for_each(|(f, s)| add(&mut f.a, &s.a, TAKEN));
        }
        Filling::of(self.ways, &f, self.width, self.pairs)
    }

    /// Steps on the coarse grids with `shift` added, from the filling `from`, whose coarse
    /// matrices `first` are known, until the density would change by less than `enough`.
    fn settle(&self, coarse: &mut Grids, with: Option<&together::Together>, shift: Option<&[Matrix]>, mut from: std::rc::Rc<Filling>, first: Option<Vec<Matrix>>, seen: &mut Vec<Seen>, enough: f64, timing: &mut [f64; 5]) -> (std::rc::Rc<Filling>, usize, bool) {
        for s in seen.iter_mut() {
            s.error = self.error(&Self::whole(&s.f, shift), &s.from).0;
        }
        let mut known = first;
        for step in 1.. {
            let f = known.take().unwrap_or_else(|| matrices_of(coarse, with, self.ways, &from, &from.densities(self.ways.n()).0, timing).0);
            let clock = Instant::now();
            let half: Vec<Half> = f.iter().map(Half::of).collect();
            let (error, most) = self.error(&Self::whole(&half, shift), &from);
            from = std::rc::Rc::new(self.next(seen, &f, &from, error, shift));
            timing[4] += clock.elapsed().as_secs_f64();
            if profile() {
                eprintln!("    coarse step {step}: density to change by {most:.1e}, Fermi level {:.5}, T S {:.2e}", from.fermi, from.heat);
            }
            if most < enough || step >= COARSE_STEPS {
                return (from, step, most < enough);
            }
        }
        unreachable!("the loop returns")
    }
}

/// [`super::solve`] with levels filled in part, `Settings::smearing` hartree wide. The
/// solution's energy is the free energy, and `Report::smeared` has the cold one.
pub(in super::super) fn solve(problem: &Problem, max_iterations: usize, tolerance: f64, settings: &Settings, forces: bool) -> (Solution, Report, Option<Vec<[f64; 3]>>) {
    let p = settings.periodic.expect("levels filled in part are a box's");
    assert!(problem.alpha == problem.beta && problem.alpha > 0.0, "levels are filled in part for both spins alike");
    assert!(settings.breakpoint.is_none(), "a solve with levels filled in part keeps no breakpoint");
    assert!(p.grid_below == 0.0 && settings.xc_skip == 0.0 && settings.others.is_empty(), "the hybrid attraction, the screened exchange-correlation and other functionals are the other solvers'");
    let spec = settings.coulomb_spec().expect("a box needs the grid Coulomb's settings");
    assert!(spec.matrix_radial == problem.radial, "both potentials are on one grid");
    let waving = !settings.waves.is_empty();
    let twice;
    let problem = if waving {
        assert!(settings.turns.is_empty(), "waves are in place of turning functions");
        // A density of atoms is the same among the cosines and among the sines.
        let guess = problem.guess.as_ref().map(|(a, b)| {
            let none = Matrix::zeros(a.n);
            (periodic::of_parts(a, &none), periodic::of_parts(b, &none))
        });
        twice = Problem { basis: super::super::super::basis::Basis::new(problem.basis.shells.iter().chain(&problem.basis.shells).cloned().collect()), guess, ..problem.clone() };
        &twice
    } else {
        problem
    };
    let basis = &problem.basis;
    let mut timing = [0.0f64; 5];
    let cells: Vec<Cell> = if waving { settings.waves.iter().map(|&by| Cell { wave: Some((by, periodic::Part::Both)), ..p.cell }).collect() } else { std::iter::once(p.cell).chain(settings.turns.iter().map(|&t| p.cell.turning(t))).collect() };
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let clock = Instant::now();
    let (mut full, grid) = Grids::new(problem, p, &cells, periodic::grid(&p.cell, &atoms, problem.radial, problem.theta, problem.prune), spec, true);
    let mut dispersion = problem.nonlocal.map(|spec| Dispersion::new(problem, p, &cells, spec));
    let mut coarse = settings.coarse_grid(problem).map(|c| {
        let spec = PoissonSpec { radial: c.radial, theta: c.angular, lmax: c.lmax, matrix_radial: c.radial, ..spec };
        let mut made = Grids::new(problem, p, &cells, periodic::grid(&p.cell, &atoms, c.radial, c.angular, problem.prune), spec, false).0;
        made.coulomb.overlaps_as(&full.coulomb);
        made
    });
    assert!(waving || !settings.together, "together is for waves");
    // The cell's own functions are the first half of a wave's.
    let half = settings.together.then(|| super::super::super::basis::Basis::new(basis.shells[..basis.shells.len() / 2].to_vec()));
    let by = [Some(&full), coarse.as_ref()].map(|g| half.as_ref().zip(g).map(|(half, g)| together::Together::new(half, &p.cell, &g.coulomb.whole_grids())));
    timing[1] = clock.elapsed().as_secs_f64();
    let clock = Instant::now();
    let layout = Layout::of_basis(basis);
    let (mut inverse, mut whitening) = (purify::Iterated { steps: 0, products: 0, residual: 0.0 }, 0.0f64);
    let relativity = problem.relativistic.then(|| crate::electrons::dressed::Relativity::new(basis, &problem.nuclei, Some(&cells[0])));
    let relativity = relativity.as_ref().map(|r| r.blocks());
    let all = cells.iter().enumerate().map(|(k, cell)| {
        let (t, s) = (periodic::overlap_kinetic(basis, cell).1, full.coulomb.overlap_of(k));
        let mut h = full.coulomb.nuclear_short(basis, k);
        add(&mut h.a, &t.a, 1.0);
        if let Some(r) = &relativity {
            add(&mut h.a, &r.matrix(Some(cell)).a, 1.0);
        }
        let (way, how, off) = Way::new(*cell, s, h, &layout, settings);
        (inverse, whitening) = (how, whitening.max(off));
        way
    }).collect();
    let relativity = relativity.filter(|_| !settings.denser.is_empty());
    let ways = Ways { problem, settings, layout, all, share: 1.0 / (cells.len() * (1 + waving as usize)) as f64, pairs: problem.alpha.ceil() as usize * (1 + waving as usize) };
    timing[0] = clock.elapsed().as_secs_f64();
    if profile() {
        eprintln!("  set-up: grids {:.1} s, what is between the functions {:.1} s", timing[1], timing[0]);
    }
    let filled = |f: &[Matrix]| std::rc::Rc::new(Filling::of(&ways, f, settings.smearing, problem.alpha));
    // The first matrices are the given density's, which no levels were filled to make.
    let begin = ways.start(None, &full.coulomb);
    let mut now = filled(&matrices(coarse.as_mut().unwrap_or(&mut full), &ways, &begin, &mut timing).0);
    drop(begin);
    let run = Loop { ways: &ways, width: settings.smearing, pairs: problem.alpha, basis: now.clone() };
    let (mut past, mut whole): (Vec<Seen>, Vec<Seen>) = Default::default();
    let mut coarse_steps = 0;
    if let Some(c) = &mut coarse {
        let (made, steps, _) = run.settle(c, by[1].as_ref(), None, now, None, &mut past, BEGUN, &mut timing);
        (now, coarse_steps) = (made, steps);
    }
    let e_nn = full.coulomb.nuclear_repulsion();
    let (mut energy, mut converged, mut iterations, mut most) = (0.0, false, 0, f64::INFINITY);
    let (mut parts, mut last_nonlocal) = ((0.0, 0.0, 0.0), 0.0);
    let mut history = Vec::new();
    let (mut last, mut p_now, mut weighted) = (f64::INFINITY, Densities::new(), Densities::new());
    for it in 0..max_iterations {
        iterations = it + 1;
        (p_now, weighted) = now.densities(ways.n());
        let (mut f, [ej, exc, smooth]) = matrices_of(&mut full, by[0].as_ref(), &ways, &now, &p_now, &mut timing);
        last_nonlocal = dispersion.as_mut().map_or(0.0, |d| {
            let (e, mut v) = d.matrices(&p.cell, &p_now, ways.share);
            if waving {
                quarters(&mut v);
            }
            f.iter_mut().zip(v).for_each(|(f, v)| add(&mut f.a, &v.a, 1.0));
            e
        });
        let e1: f64 = ways.all.iter().zip(&p_now).map(|(w, p)| 2.0 * ways.share * w.h.dot(p)).sum::<f64>() + smooth;
        parts = (e1, ej, exc);
        energy = e1 + ej + exc + last_nonlocal + e_nn - now.heat;
        let clock = Instant::now();
        let (error, left) = run.error(&f, &now);
        timing[4] += clock.elapsed().as_secs_f64();
        history.push((energy, left));
        if profile() {
            eprintln!("  full step {}: free energy {energy:.10}, T S {:.6}, density to change by {left:.1e}; so far Coulomb {:.1} s, exchange-correlation {:.1} s, levels {:.1} s", it + 1, now.heat, timing[2], timing[3], timing[4]);
        }
        let worse = left > 0.5 * most;
        most = left;
        if ((energy - last).abs() < tolerance && most < tolerance.sqrt()) || most < COMMUTATOR_CONVERGED {
            converged = true;
            break;
        }
        last = energy;
        if worse {
            coarse = None;
        }
        if let Some(c) = &mut coarse {
            // What the full grids' matrices have that the coarse ones' lack, at this density.
            let on_coarse = matrices_of(c, by[1].as_ref(), &ways, &now, &p_now, &mut timing).0;
            let mut shift: Vec<Matrix> = f.clone();
            shift.iter_mut().zip(&on_coarse).for_each(|(f, c)| add(&mut f.a, &c.a, -1.0));
            let (made, steps, settled) = run.settle(c, by[1].as_ref(), Some(&shift), now.clone(), Some(on_coarse), &mut past, (SETTLED * most).max(COMMUTATOR_CONVERGED), &mut timing);
            coarse_steps += steps;
            if settled {
                now = made;
                continue;
            }
            coarse = None;
        }
        now = std::rc::Rc::new(run.next(&mut whole, &f, &now, error, None));
    }
    let clock = Instant::now();
    drop((coarse, past, whole, (settings.denser.is_empty()).then(|| (std::mem::take(&mut full.on_grid), std::mem::take(&mut full.on_poisson)))));
    let g = forces.then(|| gradient(&ways, p, &atoms, &grid, &full, dispersion.as_mut(), &p_now, &weighted));
    let denser = (!settings.denser.is_empty()).then(|| {
        assert!(dispersion.is_none(), "a finer grid's potential has no dispersion in it");
        denser::asked(&mut full, by[0].as_ref().map(|t| (t, now.rooted(ways.n()))), &ways, &p_now, &settings.denser, energy, relativity.as_ref())
    });
    let mean = |of: &[Matrix]| {
        let mut m = Matrix::zeros(ways.n());
        of.iter().for_each(|x| add(&mut m.a, &x.a, ways.share));
        m
    };
    let (d, w) = (mean(&p_now), mean(&weighted));
    let smeared = Smeared {
        fermi: now.fermi,
        heat: now.heat,
        cold: energy + 0.5 * now.heat,
        levels: now.ways.iter().map(|r| r.levels[..(ways.pairs + ways.pairs / 2 + 2).min(r.levels.len())].to_vec()).collect(),
        left: most,
        denser,
    };
    let solution = Solution {
        energy,
        converged,
        iterations,
        levels_alpha: Vec::new(),
        levels_beta: Vec::new(),
        weighted_alpha: w.clone(),
        weighted_beta: w,
        density_alpha: d.clone(),
        density_beta: d,
        kinetic_and_nuclear: parts.0,
        coulomb: parts.1,
        exchange_correlation: parts.2,
        nuclear_repulsion: e_nn,
        nonlocal: last_nonlocal,
        timing,
        history,
        kept: ways.all.iter().map(|w| ways.n() - w.ortho.dropped).min().expect("a way"),
        smallest_overlap: ways.all.iter().map(|w| w.ortho.smallest).fold(f64::INFINITY, f64::min),
        fitted: Vec::new(),
    };
    let how = purify::Iterated { steps: 0, products: 0, residual: most };
    let report = Report { inverse_sqrt: inverse, purified: [how; 2], fill: (1.0, 1.0), resumed_from: None, whitening, gradient_seconds: if forces { clock.elapsed().as_secs_f64() } else { 0.0 }, coarse_steps, others: Vec::new(), smeared: Some(smeared) };
    (solution, report, g)
}
