//! A box whose functions are not only the ones that repeat from cell to cell.
//!
//! The box's other solver (`super::solve`) takes every orbital to be the same in every
//! cell, which is the Gamma point: the electrons of a cell and of its images are then
//! one another's copies, phase and all, and where the density matrix still reaches from a
//! point to that point's image the box is too small for them. Doubling boxes of eight
//! waters (`runs/e8f/hogg/cheaper.md`, 27 December) moved an atom's energy by 7 to 31
//! meV, falling by `e` for every 1.3 A of side.
//!
//! **The other ways.** A cell doubled along a side has twice as many orbitals, and they
//! come in two kinds: the ones that repeat over the half and the ones that change sign
//! from one half to the next. Each kind can be solved in the half by itself, over
//! functions
//!
//! ```text
//! phi^s_i(r) = sum_T s(T) phi_i(r - T),   s(T) = +-1,
//! ```
//!
//! and the doubled cell's density is the mean of the two. These are the points of
//! reciprocal space whose orbitals can be real, so the arithmetic is the Gamma point's
//! with a sign on every image (`periodic::Cell::turned`): products of two functions of
//! one way repeat, so do the density and every potential, and only what is between
//! functions is made for each way: overlap, kinetic energy, attraction, matrices and the
//! occupied orbitals.
//!
//! **Which ways** ([`FACES`]). An image `T` is in the density with the mean of `s(T)`
//! over the ways where it ought to be with nothing. The cell's own way and the three that
//! turn along two sides at once make that mean zero for the six nearest images and for the
//! twelve next, and one for the eight at the corners, `3^(1/2)` sides away. That is what
//! a cell of four times the volume does, whose lattice is these corners'.
//!
//! The solve is `super::solve`'s with the ways' matrices side by side: coarse
//! iterations corrected to the full grids', the extrapolation over all the ways at once.
//! It is for closed shells: `n / 2` orbitals of every way are full, which is so where
//! there is a gap; without one, [`smeared`].

pub mod smeared;

use super::super::basis::Basis;
use super::super::linalg::{DensityFactor, Matrix, DENSITY_CUTOFF};
use super::super::scf::{Problem, Solution, COMMUTATOR_CONVERGED};
use super::super::vdw::{has_row_engine, nonlocal_slopes, NonlocalSpec};
use super::box_coulomb::{BoxCoulomb, BoxSpec};
use super::box_vdw::BoxNonlocalGrid;
use super::follow::{Followed, Whole};
use super::aside::Aside;
use super::occupied::{applied, between, Following, Metric};
use super::periodic::{self, Cell};
use super::poisson::PoissonSpec;
use super::sparse::{Layout, Sparse};
use super::{below, commutator, commutator_of_orbitals, fragments, inverse_factor_checked, inverse_factor_held_once, purify, xc, Finish, Half, Inverse, Orthonormal, Periodic, Report, Settings, Start};
use super::{ANSWER, BEGUN, COARSE_STEPS, REMEMBERED, SETTLED};
use std::time::Instant;

/// The ways of turning beside the cell's own that leave only its corners' images.
pub const FACES: [[bool; 3]; 3] = [[true, true, false], [true, false, true], [false, true, true]];

/// One way of turning: its functions' images on the solve's grids and what is between
/// them.
struct Way {
    cell: Cell,
    s: std::sync::Arc<Matrix>,
    /// The overlap by blocks, where it has blocks to skip.
    ss: Option<Sparse>,
    /// The kinetic energy and the nuclei's attraction, but for what of that is on the
    /// matrix grid (`BoxCoulomb::nuclear_smooth`).
    h: Matrix,
    ortho: Orthonormal,
}

impl Way {
    /// What is between a way's functions. Where the overlap has nothing to skip it is held once, and of its
    /// inverse factor, which is its own transpose, only what orbitals are found with.
    fn new(cell: Cell, s: std::sync::Arc<Matrix>, h: Matrix, layout: &Layout, settings: &Settings) -> (Way, purify::Iterated, f64) {
        let ss = Some(Sparse::from_dense(&s, layout, settings.filter)).filter(|ss| !ss.is_full());
        let (ortho, how, off) = match (&ss, settings.inverse) {
            (None, Inverse::WithoutRedundant(least)) => inverse_factor_held_once(&s, layout, least),
            (Some(ss), _) => inverse_factor_checked(&s, ss, settings),
            _ => inverse_factor_checked(&s, &Sparse::from_dense(&s, layout, settings.filter), settings),
        };
        (Way { cell, s, ss, h, ortho }, how, off)
    }

    fn commutator(&self, f: &Matrix, d: &Matrix, layout: &Layout, filter: f64) -> Vec<f64> {
        if let Some(ss) = &self.ss {
            return commutator(f, d, &self.s, ss, &self.ortho, layout, filter);
        }
        commutator_of_orbitals(f, d, &self.s, &self.ortho).unwrap_or_else(|| {
            // Seldom: a density that is not few orbitals'. What was left out is then taken off by its projector.
            let (n, ortho) = (self.s.n, &self.ortho);
            let mut kept = Matrix::zeros(n);
            (0..n).for_each(|i| kept.a[i * n + i] = 1.0);
            if let Some(out) = &ortho.out {
                kept.a.iter_mut().zip(&between(out, out, ortho.dropped)).for_each(|(k, o)| *k -= o);
            }
            let whole = Orthonormal { z: Sparse::none(layout), zt: Sparse::none(layout), spaces: ortho.out.as_ref().map(|_| (Sparse::from_dense(&kept, layout, 0.0), Sparse::none(layout))), out: ortho.out.clone(), dropped: ortho.dropped, smallest: ortho.smallest };
            commutator(f, d, &self.s, &Sparse::from_dense(&self.s, layout, filter), &whole, layout, filter)
        })
    }
}

/// What the ways share.
struct Ways<'a> {
    problem: &'a Problem,
    settings: &'a Settings,
    layout: Layout,
    all: Vec<Way>,
    /// Each way's part of the density.
    share: f64,
    pairs: usize,
}

/// Each way's density matrix, one spin's.
type Densities = Vec<Matrix>;

/// One grid for the exchange-correlation and the Coulomb matrix, and the Poisson grid.
struct Grids {
    points: usize,
    weights: Vec<f64>,
    /// With the grids' batches and the functions' images, which are the exchange-correlation's too.
    coulomb: BoxCoulomb,
    /// Each way's matrix and densities on the first, and densities on the second,
    /// followed by their changes where an engine is installed that can.
    on_grid: Vec<Option<Followed>>,
    on_poisson: Vec<(Option<Followed>, Whole)>,
}

/// Whether what a solve prints of itself was asked for.
fn profile() -> bool {
    std::env::var_os("PHYS_PROFILE").is_some()
}

fn add(to: &mut [f64], from: &[f64], times: f64) {
    to.iter_mut().zip(from).for_each(|(x, y)| *x += times * y);
}

impl Grids {
    /// With `exact` the densities are made whole at every step, an energy being taken of
    /// them (`Followed::density`).
    fn new(problem: &Problem, p: Periodic, cells: &[Cell], grid: super::super::grid::Grid, spec: PoissonSpec, exact: bool) -> (Grids, super::super::grid::Grid) {
        let basis = &problem.basis;
        let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, x), r)| (*x, *r)).collect();
        let charges: Vec<f64> = problem.nuclei.iter().map(|(z, _)| *z).collect();
        let turns: Vec<[bool; 3]> = cells[1..].iter().map(|c| c.turned).collect();
        let coulomb = BoxCoulomb::new(basis, p.cell, &atoms, &charges, grid.clone(), BoxSpec { poisson: spec, width: p.width, nuclear_width: p.nuclear_width, grid_below: 0.0 });
        let coulomb = if cells[0].wave.is_some() { coulomb.waving(basis, cells) } else { coulomb.turning(basis, &turns) };
        let (on, there) = ((0..cells.len()).map(|k| coulomb.way(k).0).collect::<Vec<_>>(), coulomb.grids()[0].0);
        let on_grid = Followed::of_ways(&on, coulomb.grids()[1].0, basis.size, exact, problem.functional.needs_gradient());
        let on_poisson = if exact || !super::follow::engine().is_some_and(|e| e.makes_densities()) {
            Whole::of_ways(&on, there, basis.size, false).into_iter().map(|whole| (None, whole)).collect()
        } else {
            Followed::of_ways(&on, there, basis.size, false, false).into_iter().map(|f| (f, Whole::default())).collect()
        };
        let made = Grids { points: grid.points.len(), weights: grid.weights.clone(), coulomb, on_grid, on_poisson };
        (made, grid)
    }

    /// One spin's density on the exchange-correlation's grid, and its slope if the functional wants it.
    fn density(&mut self, ways: &Ways, p: &[Matrix]) -> xc::AtPoints {
        let (grad, cutoff) = (ways.problem.functional.needs_gradient(), ways.settings.density_cutoff);
        let mut dens: xc::AtPoints = std::array::from_fn(|_| vec![0.0; self.points]);
        let batches = self.coulomb.grids()[1].0;
        for (k, (p, follow)) in p.iter().zip(&mut self.on_grid).enumerate() {
            let images = self.coulomb.way(k).0;
            let made = match follow {
                Some(f) => f.density(images, batches, self.points, p, cutoff, grad),
                None => xc::density_at(images, batches, p, DensityFactor::of(p, cutoff), self.points, grad),
            };
            dens.iter_mut().zip(&made).for_each(|(all, more)| add(all, more, ways.share));
        }
        dens
    }

    /// Every way's whole matrix but for dispersion's at the densities `p`, and the energies
    /// of the Coulomb repulsion, the exchange-correlation and the nuclei's smooth part. All
    /// three potentials are on one grid, so one matrix is made of them.
    fn matrices(&mut self, ways: &Ways, p: &[Matrix], timing: &mut [f64; 5]) -> (Vec<Matrix>, [f64; 3]) {
        let ((slopes, constant), energies) = self.potential(ways, p, timing);
        let clock = Instant::now();
        let grad = ways.problem.functional.needs_gradient();
        let (coulomb, batches) = (&self.coulomb, self.coulomb.grids()[1].0);
        let made = ways.all.iter().enumerate().zip(&mut self.on_grid).map(|((k, way), follow)| {
            let images = coulomb.way(k).0;
            let n = way.s.n;
            let mut m = match follow {
                Some(f) => f.matrix(images, batches, n, slopes.clone(), grad),
                None => xc::matrix_of_slopes(images, batches, &slopes, n, grad),
            };
            add(&mut m.a, &way.h.a, 1.0);
            add(&mut m.a, &way.s.a, constant);
            m
        }).collect();
        timing[3] += clock.elapsed().as_secs_f64();
        (made, energies)
    }

    /// What [`Grids::matrices`] makes its matrices of: the potential on the grid, weighed, with its slopes, and the constant that goes with
    /// the overlap; and its energies.
    fn potential(&mut self, ways: &Ways, p: &[Matrix], timing: &mut [f64; 5]) -> (([Vec<f64>; 4], f64), [f64; 3]) {
        let cutoff = ways.settings.density_cutoff;
        let clock = Instant::now();
        let [(pbatches, ppoints), _] = self.coulomb.grids();
        let mut rho = vec![0.0; ppoints];
        for (k, (p, (follow, whole))) in p.iter().zip(&mut self.on_poisson).enumerate() {
            let images = self.coulomb.way(k).0;
            let made = match follow {
                Some(f) => Some(f.density(images, pbatches, ppoints, p, cutoff, false)),
                None => whole.density(images, pbatches, ppoints, p, cutoff, false),
            };
            let made = made.map_or_else(|| self.coulomb.density_of_way(k, p), |[n, ..]| n);
            add(&mut rho, &made, 2.0 * ways.share);
        }
        self.potential_of(ways, p, rho, None, clock, timing)
    }

    /// [`Grids::potential`] of the density `rho` of both spins on the Poisson grid, and one spin's with its slope on the
    /// other, if that is known; since `clock` they were made.
    fn potential_of(&mut self, ways: &Ways, p: &[Matrix], rho: Vec<f64>, dens: Option<xc::AtPoints>, clock: Instant, timing: &mut [f64; 5]) -> (([Vec<f64>; 4], f64), [f64; 3]) {
        let f = ways.problem.functional;
        let (mut v, constant) = self.coulomb.potential_from(&rho, clock.elapsed().as_secs_f64());
        timing[2] += clock.elapsed().as_secs_f64();
        let clock = Instant::now();
        let dens = dens.unwrap_or_else(|| self.density(ways, p));
        // 1/2 sum_p w v n, and the constant's part, which is of the whole charge.
        let charge: f64 = p.iter().zip(&ways.all).map(|(p, way)| 2.0 * ways.share * p.dot(&way.s)).sum();
        let smooth = self.coulomb.nuclear_smooth();
        let attraction = -2.0 * smooth.iter().zip(&dens[0]).zip(&self.weights).map(|((v, n), w)| w * v * n).sum::<f64>();
        let ej = v.iter().zip(&dens[0]).zip(&self.weights).map(|((v, n), w)| w * v * n).sum::<f64>() + 0.5 * constant * charge;
        add(&mut v, smooth, -1.0);
        let (exc, mut slopes) = xc::slopes_of_densities(self.coulomb.grids()[1].0, self.points, f, &[dens], Some(&v));
        timing[3] += clock.elapsed().as_secs_f64();
        ((slopes.remove(0), constant), [ej, exc, attraction])
    }
}

/// The non-local correlation on its own grid.
struct Dispersion {
    spec: NonlocalSpec,
    grid: BoxNonlocalGrid,
    images: Vec<Basis>,
    follow: Vec<Option<Followed>>,
}

impl Dispersion {
    fn new(problem: &Problem, p: Periodic, cells: &[Cell], spec: NonlocalSpec) -> Dispersion {
        let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, x), r)| (*x, *r)).collect();
        let grid = BoxNonlocalGrid::new(&problem.basis, &p.cell, &atoms, &spec);
        let images: Vec<Basis> = cells.iter().map(|c| grid.images_of(&problem.basis, c)).collect();
        let follow = Followed::of_ways(&images.iter().collect::<Vec<_>>(), &grid.batches, problem.basis.size, true, true);
        Dispersion { spec, grid, images, follow }
    }

    /// The whole density and its gradient, of the ways' densities `p`.
    fn density(&mut self, p: &[Matrix], share: f64) -> Vec<(f64, [f64; 3])> {
        let points = self.grid.grid.points.len();
        let mut all = vec![(0.0, [0.0; 3]); points];
        for ((p, images), follow) in p.iter().zip(&self.images).zip(&mut self.follow) {
            let [n, x, y, z] = match follow {
                Some(f) => f.density(images, &self.grid.batches, points, p, DENSITY_CUTOFF, true),
                None => Whole::default().density(images, &self.grid.batches, points, p, DENSITY_CUTOFF, true).unwrap_or_else(|| xc::density_at(images, &self.grid.batches, p, DensityFactor::of(p, DENSITY_CUTOFF), points, true)),
            };
            for (i, all) in all.iter_mut().enumerate() {
                all.0 += 2.0 * share * n[i];
                (all.1.iter_mut().zip([x[i], y[i], z[i]])).for_each(|(a, b)| *a += 2.0 * share * b);
            }
        }
        all
    }

    fn matrices(&mut self, cell: &Cell, p: &[Matrix], share: f64) -> (f64, Vec<Matrix>) {
        let dens = self.density(p, share);
        let made = self.grid.nonlocal(cell, &self.spec, &dens, false);
        let slopes = nonlocal_slopes(&self.grid.batches, &dens, &made.nl);
        let n = p[0].n;
        let matrices = self.images.iter().zip(&mut self.follow).map(|(images, follow)| match follow {
            Some(f) => f.matrix(images, &self.grid.batches, n, slopes.clone(), true),
            None => xc::matrix_of_slopes(images, &self.grid.batches, &slopes, n, true),
        }).collect();
        (made.nl.energy, matrices)
    }
}

/// Densities a solve has been at and the matrices they gave, without a shift, by halves:
/// `(matrix, density)` of each way.
type Visited = Vec<(Half, Half)>;

/// The occupied orbitals of every way, followed from step to step.
#[derive(Default)]
struct Occupied {
    following: Vec<Following>,
    /// The last step's orbitals, rows of the functions, and their levels.
    last: Vec<(Vec<f64>, Vec<f64>)>,
}

/// What a step makes: each way's density and energy-weighted density.
struct Made {
    p: Densities,
    w: Densities,
    how: purify::Iterated,
}

impl Ways<'_> {
    fn n(&self) -> usize {
        self.all[0].s.n
    }

    /// Every way's commutator, and the largest number in any.
    fn commutators(&self, f: &[Matrix], p: &[Matrix]) -> (Vec<Aside>, f64) {
        let (mut out, mut most) = (Vec::new(), 0.0f64);
        for (w, (f, p)) in self.all.iter().zip(f.iter().zip(p)) {
            let e = w.commutator(f, p, &self.layout, self.settings.filter);
            most = e.iter().fold(most, |a, b| a.max(b.abs()));
            out.push(Aside::of(below(&e, self.n())));
        }
        (out, most)
    }

    /// The lowest orbitals of every way's matrix.
    fn step(&self, f: &[Matrix], occupied: &mut Occupied) -> Made {
        occupied.following.resize_with(self.all.len(), Default::default);
        occupied.last.clear();
        let mut made = Made { p: Vec::new(), w: Vec::new(), how: purify::Iterated { steps: 0, products: 0, residual: 0.0 } };
        for ((way, f), following) in self.all.iter().zip(f).zip(&mut occupied.following) {
            let found = following.lowest(f, &Metric { overlap: &way.s, factor: &way.ortho.z, out: way.ortho.out.as_deref() }, self.pairs, 0);
            let (p, w) = found.densities();
            made.p.push(p);
            made.w.push(w);
            made.how.steps = made.how.steps.max(found.steps);
            made.how.products += 4 * found.steps;
            made.how.residual = made.how.residual.max(found.left);
            occupied.last.push((found.orbitals, found.levels));
        }
        made
    }

    /// The weights that make the errors' combination smallest, as `fragments::Molecules::weights`
    /// weighs them, by the changes of density they stand for; over the commutators
    /// themselves before there are orbitals.
    fn weights(&self, errors: &[Vec<Aside>], occupied: &Occupied) -> Option<Vec<f64>> {
        if errors.len() < 2 {
            return None;
        }
        let n = self.n();
        let changes = |e: &Vec<Aside>| -> Option<Vec<f64>> {
            let mut all = Vec::new();
            for (k, e) in e.iter().enumerate() {
                let (orbitals, levels) = occupied.last.get(k)?;
                let e = e.get();
                let mut whole = vec![0.0; n * n];
                let mut at = 0;
                for i in 1..n {
                    for j in 0..i {
                        (whole[i * n + j], whole[j * n + i]) = (e[at], -e[at]);
                        at += 1;
                    }
                }
                all.extend(occupied.following[k].mixing(&applied(&whole, n, n, orbitals), n, levels)?);
            }
            Some(all)
        };
        let of = |all: &[Vec<f64>]| super::super::scf::diis_weights(&all.iter().map(|e| &e[..]).collect::<Vec<_>>());
        errors.iter().map(changes).collect::<Option<Vec<_>>>().and_then(|c| of(&c)).or_else(|| of(&errors.iter().map(|e| e.iter().flat_map(|e| e.get().into_owned()).collect()).collect::<Vec<_>>()))
    }

    /// The trace of both ends' matrices with the change of the densities: what the energy
    /// changes by on the way, by the trapezoid.
    fn along(&self, from: &[(Aside, Aside)], f: &[Matrix], p: &[Matrix]) -> f64 {
        from.iter().zip(f.iter().zip(p)).map(|((f0, p0), (f, p))| {
            let (f0, p0) = (f0.get(), p0.get());
            self.share * (0..f.a.len()).map(|k| (f0[k] + f.a[k]) * (p.a[k] - p0[k])).sum::<f64>()
        }).sum()
    }

    /// The matrices with the weights `c` of those in `past`, or the last ones.
    fn mixed(&self, c: Option<Vec<f64>>, past: &[Visited], last: Vec<Matrix>) -> Vec<Matrix> {
        match c {
            Some(c) => (0..self.all.len()).map(|k| Half::mixed(&c, &past.iter().map(|v| &v[k].0).collect::<Vec<_>>())).collect(),
            None => last,
        }
    }

    /// Iterates on the coarse grids: `super::CoarseLevel::settle`, whose words these are,
    /// over all the ways at once.
    #[allow(clippy::too_many_arguments)]
    fn settle(&self, coarse: &mut Grids, shift: Option<&[Matrix]>, mut p: Densities, first: Option<Vec<Matrix>>, past: &mut Vec<Visited>, enough: f64, tolerance: Option<f64>, occupied: &mut Occupied, timing: &mut [f64; 5]) -> (Option<Made>, usize, f64) {
        let shifted = |mut f: Vec<Matrix>| {
            if let Some(shift) = shift {
                f.iter_mut().zip(shift).for_each(|(f, s)| add(&mut f.a, &s.a, 1.0));
            }
            f
        };
        let clock = Instant::now();
        // The commutators of what `past` holds, with this settling's shift.
        let mut errors: Vec<Vec<Aside>> = past.iter().map(|v| {
            let (f, p): (Vec<Matrix>, Vec<Matrix>) = v.iter().map(|(f, p)| (f.whole(), p.whole())).unzip();
            self.commutators(&shifted(f), &p).0
        }).collect();
        timing[4] += clock.elapsed().as_secs_f64();
        let mut known = first;
        let mut began: Option<Vec<(Aside, Aside)>> = None;
        let mut change = f64::INFINITY;
        for step in 1.. {
            let before = *timing;
            let f = known.take().unwrap_or_else(|| coarse.matrices(self, &p, timing).0);
            let clock = Instant::now();
            past.push(f.iter().zip(&p).map(|(f, p)| (Half::of(f), Half::of(p))).collect());
            let f = shifted(f);
            let (e, most) = self.commutators(&f, &p);
            errors.push(e);
            if errors.len() > REMEMBERED {
                errors.remove(0);
                past.remove(0);
            }
            let began = began.get_or_insert_with(|| f.iter().zip(&p).map(|(f, p)| (Aside::of(f.a.clone()), Aside::of(p.a.clone()))).collect());
            let was = change;
            // Nothing between the first and itself.
            change = if step == 1 { 0.0 } else { self.along(began, &f, &p) };
            let steady = step > 1 && tolerance.is_some_and(|t| (change - was).abs() < 0.1 * t);
            let settled = most < enough || steady;
            if self.settings.finish == Finish::Visited && steady && change.abs() < tolerance.unwrap_or(0.0) {
                timing[4] += clock.elapsed().as_secs_f64();
                return (None, step, change);
            }
            // The weights add up to one, so the shift goes in once, after them.
            let weights = self.weights(&errors, occupied);
            let f = if weights.is_some() {
                drop(f);
                shifted(self.mixed(weights, past, Vec::new()))
            } else {
                f
            };
            drop(p);
            let made = self.step(&f, occupied);
            drop(f);
            timing[4] += clock.elapsed().as_secs_f64();
            if profile() {
                eprintln!("    coarse step {step}: commutator {most:.1e}, change {change:.2e}; Coulomb {:.1} s, exchange-correlation {:.1} s, purification {:.1} s", timing[2] - before[2], timing[3] - before[3], timing[4] - before[4]);
            }
            if settled || step >= COARSE_STEPS {
                return (Some(made), step, if settled { change } else { f64::INFINITY });
            }
            p = made.p;
        }
        unreachable!("the loop returns")
    }

    /// The densities to start from: the molecules' (`fragments`), the given one, or the
    /// electrons' alone with the nuclei.
    fn start(&self, molecules: Option<&fragments::Molecules>, coulomb: &BoxCoulomb) -> Densities {
        let of_molecules = molecules.and_then(|m| self.all.iter().map(|w| m.density_in(&w.s, &w.cell)).collect::<Option<Vec<_>>>());
        of_molecules.or_else(|| self.problem.guess.as_ref().map(|(p, _)| vec![p.clone(); self.all.len()])).unwrap_or_else(|| {
            let alone = |(k, w): (usize, &Way)| {
                let mut h = w.h.clone();
                add(&mut h.a, &coulomb.nuclear_smooth_matrix(self.n(), k).a, -1.0);
                h
            };
            self.step(&self.all.iter().enumerate().map(alone).collect::<Vec<_>>(), &mut Occupied::default()).p
        })
    }
}

/// `super::solve_with_gradient` with the density the mean over the cell's own way of
/// turning and `Settings::turns`; the gradient where `forces` asks for it.
///
/// The solution's densities are the ways' means: between two functions of one cell, the
/// density matrix of the whole crystal. There is no breakpoint: a solve that is cut off
/// starts again.
pub(super) fn solve(problem: &Problem, max_iterations: usize, tolerance: f64, settings: &Settings, forces: bool) -> (Solution, Report, Option<Vec<[f64; 3]>>) {
    let p = settings.periodic.expect("functions turn along the sides of a box");
    assert!(problem.alpha == problem.beta && problem.alpha == problem.alpha.round() && problem.alpha > 0.0, "functions turning along the box's sides are for closed shells");
    assert!(settings.breakpoint.is_none(), "a solve with functions turning along the box's sides keeps no breakpoint");
    assert!(p.grid_below == 0.0 && settings.xc_skip == 0.0, "the hybrid attraction and the screened exchange-correlation are for functions that repeat");
    let spec = settings.coulomb_spec().expect("a box needs the grid Coulomb's settings");
    assert!(spec.matrix_radial == problem.radial, "with functions turning along the box's sides both potentials are on one grid");
    let basis = &problem.basis;
    let mut timing = [0.0f64; 5];
    let start = Instant::now();
    let lap = |name: &str| {
        if profile() {
            eprintln!("  set-up: {name} by {:.1} s", start.elapsed().as_secs_f64());
        }
    };
    let cells: Vec<Cell> = std::iter::once(p.cell).chain(settings.turns.iter().map(|&t| p.cell.turning(t))).collect();
    let atoms: Vec<([f64; 3], f64)> = problem.nuclei.iter().zip(&problem.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let clock = Instant::now();
    let (mut full, grid) = Grids::new(problem, p, &cells, periodic::grid(&p.cell, &atoms, problem.radial, problem.theta, problem.prune), spec, true);
    let mut dispersion = problem.nonlocal.map(|spec| Dispersion::new(problem, p, &cells, spec));
    timing[1] = clock.elapsed().as_secs_f64();
    lap("the full grids");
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
        drop(t);
        let (way, how, off) = Way::new(*cell, s, h, &layout, settings);
        (inverse, whitening) = (how, whitening.max(off));
        way
    }).collect();
    drop(relativity);
    let ways = Ways { problem, settings, layout, all, share: 1.0 / cells.len() as f64, pairs: problem.alpha as usize };
    timing[0] = clock.elapsed().as_secs_f64();
    lap("what is between the functions");
    let clock = Instant::now();
    let molecules = (settings.start == Start::Molecules).then(|| fragments::Molecules::new(problem, &ways.all[0].s, settings)).flatten();
    if let Some(m) = &molecules {
        lap(&format!("{} molecules by themselves", m.count()));
    }
    let mut p_now = ways.start(molecules.as_ref(), &full.coulomb);
    drop(molecules);
    timing[4] += clock.elapsed().as_secs_f64();
    let clock = Instant::now();
    let mut coarse = settings.coarse_grid(problem).map(|c| {
        let spec = PoissonSpec { radial: c.radial, theta: c.angular, lmax: c.lmax, matrix_radial: c.radial, ..spec };
        let mut made = Grids::new(problem, p, &cells, periodic::grid(&p.cell, &atoms, c.radial, c.angular, problem.prune), spec, false).0;
        made.coulomb.overlaps_as(&full.coulomb);
        made
    });
    timing[1] += clock.elapsed().as_secs_f64();
    lap("first density and coarse grids");
    let mut occupied = Occupied::default();
    let mut past: Vec<Visited> = Vec::new();
    let mut coarse_steps = 0;
    let mut weighted: Option<Densities> = None;
    let mut how = inverse;
    if let Some(c) = &mut coarse {
        // To where the grids' difference is what is left, and no further.
        let (made, steps, _) = ways.settle(c, None, p_now, None, &mut past, BEGUN, None, &mut occupied, &mut timing);
        let made = made.expect("without a tolerance the densities are made");
        (p_now, weighted, how) = (made.p, Some(made.w), made.how);
        coarse_steps += steps;
    }
    let e_nn = full.coulomb.nuclear_repulsion();
    let (mut energy, mut converged, mut iterations) = (0.0, false, 0);
    let (mut parts, mut last_nonlocal) = ((0.0, 0.0, 0.0), 0.0);
    let mut history = Vec::new();
    let (mut last, mut visited, mut changed) = (f64::INFINITY, f64::INFINITY, 0.0f64);
    // Of the full grids', for where there are no coarse ones.
    let (mut hist, mut errors): (Vec<Visited>, Vec<Vec<Aside>>) = Default::default();
    for it in 0..max_iterations {
        iterations = it + 1;
        let clock = Instant::now();
        let spent = timing[2] + timing[3];
        let share = ways.share;
        let mut disperse = || dispersion.as_mut().map(|d| d.matrices(&p.cell, &p_now, share));
        // As in the other solver: the processor would wait for the engine's double sum.
        let ((mut f, [ej, exc, smooth]), nonlocal) = if problem.nonlocal.is_some() && has_row_engine() {
            std::thread::scope(|s| {
                let beside = s.spawn(disperse);
                (full.matrices(&ways, &p_now, &mut timing), beside.join().expect("dispersion beside the others"))
            })
        } else {
            (full.matrices(&ways, &p_now, &mut timing), disperse())
        };
        if profile() {
            eprintln!("  the full grids' matrices, with dispersion's: {:.1} s", clock.elapsed().as_secs_f64());
        }
        timing[3] += clock.elapsed().as_secs_f64() - (timing[2] + timing[3] - spent);
        let clock = Instant::now();
        let enl = nonlocal.map_or(0.0, |(e, v)| {
            f.iter_mut().zip(v).for_each(|(f, v)| add(&mut f.a, &v.a, 1.0));
            e
        });
        let e1: f64 = ways.all.iter().zip(&p_now).map(|(w, p)| 2.0 * ways.share * w.h.dot(p)).sum::<f64>() + smooth;
        energy = e1 + ej + exc + enl + e_nn;
        (parts, last_nonlocal) = ((e1, ej, exc), enl);
        let (e, most) = ways.commutators(&f, &p_now);
        history.push((energy, most));
        if ((energy - last).abs() < tolerance && most < tolerance.sqrt()) || most < COMMUTATOR_CONVERGED {
            converged = true;
            timing[4] += clock.elapsed().as_secs_f64();
            break;
        }
        last = energy;
        if most > 0.5 * visited {
            coarse = None;
        }
        visited = most;
        if let Some(c) = &mut coarse {
            timing[4] += clock.elapsed().as_secs_f64();
            // What the full grids' matrices have that the coarse ones' lack, at these
            // densities; then the coarse iterations with that added.
            let n = ways.n();
            let aside = |m: &[Matrix]| m.iter().map(|m| Aside::of(m.a.clone())).collect::<Vec<_>>();
            let back = |m: Vec<Aside>| m.into_iter().map(|a| Matrix { n, a: a.take() }).collect::<Vec<_>>();
            // The visit's own, for where the coarse steps come to nothing.
            let (whole, visit, levels) = (aside(&f), aside(&p_now), weighted.take().map(|w| aside(&w)));
            let mut shift = std::mem::take(&mut f);
            let on_coarse = c.matrices(&ways, &p_now, &mut timing).0;
            shift.iter_mut().zip(&on_coarse).for_each(|(f, c)| add(&mut f.a, &c.a, -1.0));
            let answer = settings.finish == Finish::Settled && most < tolerance.sqrt();
            let enough = (if answer { ANSWER } else { SETTLED } * most).max(COMMUTATOR_CONVERGED);
            let near = (settings.finish == Finish::Visited && most < tolerance.sqrt()).then_some(tolerance);
            let (made, steps, change) = ways.settle(c, Some(&shift), std::mem::take(&mut p_now), Some(on_coarse), &mut past, enough, near, &mut occupied, &mut timing);
            coarse_steps += steps;
            if profile() {
                eprintln!("  full step {}: energy {energy:.12}, commutator {most:.1e}, then {steps} coarse steps to {change:.4e} from here; so far Coulomb {:.1} s, exchange-correlation {:.1} s, purification {:.1} s", it + 1, timing[2], timing[3], timing[4]);
            }
            let left = match settings.finish {
                Finish::Visited => change,
                Finish::Settled => change * (change / changed).abs().sqrt().min(1.0),
            };
            changed = change;
            drop(shift);
            if most < tolerance.sqrt() && left.abs() < tolerance {
                match (settings.finish, made) {
                    (Finish::Settled, Some(made)) => {
                        (p_now, weighted, how) = (made.p, Some(made.w), made.how);
                        energy += change;
                    }
                    _ => {
                        (p_now, weighted) = (back(visit), levels.map(back));
                    }
                }
                converged = true;
                break;
            }
            if change.is_finite() {
                let made = made.expect("a change above the tolerance comes with densities");
                (p_now, weighted, how) = (made.p, Some(made.w), made.how);
                continue;
            }
            (f, p_now, weighted) = (back(whole), back(visit), levels.map(back));
            coarse = None;
        }
        hist.push(f.iter().zip(&p_now).map(|(f, p)| (Half::of(f), Half::of(p))).collect());
        errors.push(e);
        if hist.len() > 10 {
            hist.remove(0);
            errors.remove(0);
        }
        let made = ways.step(&ways.mixed(ways.weights(&errors, &occupied), &hist, f), &mut occupied);
        (p_now, weighted, how) = (made.p, Some(made.w), made.how);
        timing[4] += clock.elapsed().as_secs_f64();
        if profile() {
            eprintln!("  linear step {}: energy {energy:.10}, commutator {most:.1e}; so far Coulomb {:.1} s, exchange-correlation {:.1} s, purification {:.1} s", it + 1, timing[2], timing[3], timing[4]);
        }
    }
    let others = if settings.others.is_empty() {
        Vec::new()
    } else {
        let d = dispersion.as_mut().expect("other functionals are asked of a problem with a non-local correlation");
        let (dens, on_grid) = (d.density(&p_now, ways.share), full.density(&ways, &p_now));
        super::others_than(
            (problem.functional, d.spec.z_ab),
            &settings.others,
            &|f| xc::slopes_of_densities(full.coulomb.grids()[1].0, full.points, f, std::slice::from_ref(&on_grid), None).0,
            &|z_ab| d.grid.nonlocal(&p.cell, &NonlocalSpec { z_ab, ..d.spec }, &dens, false).nl.energy,
        )
    };
    // The engine's room is wanted for the forces.
    drop((coarse, past, hist, std::mem::take(&mut full.on_grid), std::mem::take(&mut full.on_poisson)));
    if let Some(d) = &mut dispersion {
        d.follow.iter_mut().for_each(|f| *f = None);
    }
    let weighted = weighted.unwrap_or_else(|| p_now.iter().map(|p| Matrix::zeros(p.n)).collect());
    let clock = Instant::now();
    let g = forces.then(|| gradient(&ways, p, &atoms, &grid, &full, dispersion.as_mut(), &p_now, &weighted));
    let mean = |of: &[Matrix]| {
        let mut m = Matrix::zeros(ways.n());
        of.iter().for_each(|x| add(&mut m.a, &x.a, ways.share));
        m
    };
    let (d, w) = (mean(&p_now), mean(&weighted));
    let fill = (ways.all[0].ortho.z.fill(), Sparse::from_dense(&d, &ways.layout, settings.filter).fill());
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
    let report = Report { inverse_sqrt: inverse, purified: [how; 2], fill, resumed_from: None, whitening, gradient_seconds: if forces { clock.elapsed().as_secs_f64() } else { 0.0 }, coarse_steps, others, smeared: None };
    (solution, report, g)
}

/// The energy's gradient at the ways' densities `p` and energy-weighted ones: every term
/// of `super::box_gradient`, the ones between functions a way at a time and the others of
/// the whole density.
#[allow(clippy::too_many_arguments)]
fn gradient(ways: &Ways, p: Periodic, atoms: &[([f64; 3], f64)], grid: &super::super::grid::Grid, full: &Grids, dispersion: Option<&mut Dispersion>, one: &[Matrix], weighted: &[Matrix]) -> Vec<[f64; 3]> {
    let (problem, basis) = (ways.problem, &ways.problem.basis);
    let owner: Vec<usize> = basis.shells.iter().map(|sh| problem.nuclei.iter().position(|(_, x)| *x == sh.centre).expect("every shell on a nucleus")).collect();
    let positions: Vec<[f64; 3]> = problem.nuclei.iter().map(|(_, x)| *x).collect();
    let scaled = |of: &[Matrix], by: f64| -> Vec<Matrix> { of.iter().map(|m| Matrix { n: m.n, a: m.a.iter().map(|x| by * x).collect() }).collect() };
    let mut clock = Instant::now();
    let mut lap = |name: &str| {
        if profile() {
            eprintln!("  forces, {name}: {:.1} s", clock.elapsed().as_secs_f64());
        }
        clock = Instant::now();
    };
    let (spin, d, w) = (scaled(one, ways.share), scaled(one, 2.0 * ways.share), scaled(weighted, 2.0 * ways.share));
    let nonlocal = || dispersion.map(|x| {
        let clock = Instant::now();
        let dens = x.density(one, ways.share);
        let f = x.grid.nonlocal(&p.cell, &x.spec, &dens, true);
        let g = x.grid.gradient_of_ways(basis, &p.cell, &positions, &owner, &x.images.iter().zip(&d).collect::<Vec<_>>(), &dens, &f);
        if profile() {
            eprintln!("  forces, non-local correlation: {:.1} s", clock.elapsed().as_secs_f64());
        }
        g
    });
    let mut of_the_rest = || {
        let (coulomb, constant) = full.coulomb.gradient_but_overlap_for(basis, &d.iter().collect::<Vec<_>>(), &owner);
        lap("grid electrostatics");
        let mut all = vec![coulomb];
        for (k, (d, w)) in d.iter().zip(&w).enumerate() {
            // The electrostatics' own overlap term goes with the energy-weighted density's.
            let mut w = w.clone();
            add(&mut w.a, &d.a, -0.5 * constant);
            all.push(full.coulomb.one_electron_gradient_for(basis, &owner, d, &w, k));
        }
        if problem.relativistic {
            let ways: Vec<_> = d.iter().enumerate().map(|(k, d)| (Some(full.coulomb.way_cell(k)), d)).collect();
            all.push(crate::electrons::dressed::Relativity::new(basis, &problem.nuclei, Some(&full.coulomb.way_cell(0))).gradient(&ways));
        }
        lap("one-electron");
        all.push(periodic::xc_gradient_of_ways(basis, &p.cell, atoms, &owner, grid, &spin.iter().enumerate().map(|(k, d)| (full.coulomb.way(k).0, [d, d])).collect::<Vec<_>>(), full.coulomb.grids()[1].0, problem.functional, ways.settings.density_cutoff));
        lap("exchange-correlation");
        all
    };
    let (mut all, nl) = if problem.nonlocal.is_some() && has_row_engine() {
        std::thread::scope(|s| {
            let beside = s.spawn(nonlocal);
            (of_the_rest(), beside.join().expect("dispersion beside the others"))
        })
    } else {
        (of_the_rest(), nonlocal())
    };
    all.push(full.coulomb.nuclear_repulsion_gradient());
    all.extend(nl);
    let mut g = vec![[0.0; 3]; atoms.len()];
    for part in &all {
        g.iter_mut().zip(part).for_each(|(a, b)| (0..3).for_each(|e| a[e] += b[e]));
    }
    g
}
