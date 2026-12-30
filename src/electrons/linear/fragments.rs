//! The molecules an arrangement is made of, each by itself, used to
//! shorten the solve of the whole (`Settings::start`, `runs/e8f/hogg/children/fewer-steps.md`).
//!
//! **The start.** The free atoms' densities put no electrons in the bonds, and
//! a solve that starts from them spends most of its first steps making molecules
//! that are nearly the same wherever they stand. Here each is solved by itself
//! first, on the coarse grid and only as far as a start is worth, and their
//! orbitals are put together and made orthonormal. All of them cost less than one
//! step of the whole.
//!
//! **The errors.** What is extrapolated from is weighed by the changes of density
//! it stands for ([`Molecules::weights`]).
//!
//! **The step** ([`Molecules::step`]), for as many of the first as
//! `Settings::answering` says, and that is none. A plain step fills the levels of
//! the field the electrons made before they moved, and so moves them too far: where
//! they go they are not yet repelled. Most of that answer is inside a molecule, so
//! a step can be taken with every molecule's own field following its own
//! electrons. It saves a third of the steps and costs, on the owner's PC with the
//! grids on its card, twice what a step does.
//!
//! **Which atoms are one molecule is read off the arrangement**, and nothing
//! about it can reach the answer: the solve goes to the same fixed point from
//! any start, so a wrong division costs steps. Two atoms are joined where
//! Pauling's order of the bond between them, `10^((r_a + r_b - d) / 0.71 A)`
//! from their covalent radii, is a half or more. A piece with an odd number of
//! electrons is then joined to whatever is nearest it, until it is even: that
//! keeps a stretched bond's hydrogen on its own molecule, and a molecule that
//! has lost a proton with the one that has it, whose charges nobody stated.
//!
//! Where the arrangement is one piece (a covalent solid, a molecule alone) or
//! the spins differ there is nothing to divide, and the start is the given one.

use super::super::basis::{Basis, Shell};
use super::super::integrals::one_electron;
use super::super::linalg::{alone, eigh, pivoted_factor, product_nt_shared, transpose, Matrix};
use std::sync::atomic::Ordering::Relaxed;
use super::super::scf::{diis_weights, parallel_in_turn, Problem};
use super::occupied::{applied, between, combined, less, Following, Found, Metric};
use super::periodic::Cell;
use super::sparse::{Layout, Sparse};
use super::{Coarse, CoarseGrid, CoarseLevel, Periodic, Settings, Start};

/// Pauling's `D(n) = D(1) - 0.71 log10 n` (angstrom), in bohr.
const PAULING: f64 = 0.71 * 1.889726;

/// The commutator a molecule is solved to: what putting it among the others
/// disturbs is ten times this and more.
const ENOUGH: f64 = 1e-3;

/// The molecules of `problem`: each a list of `(atom, position)`, the positions
/// moved by whole cells so that a molecule across a face is in one piece.
pub fn molecules(problem: &Problem, periodic: Option<Periodic>) -> Vec<Vec<(usize, [f64; 3])>> {
    let at: Vec<[f64; 3]> = problem.nuclei.iter().map(|(_, p)| *p).collect();
    let n = at.len();
    // From `a` to the nearest image of `b`.
    let to = |a: usize, b: usize| -> [f64; 3] {
        std::array::from_fn(|k| {
            let d = at[b][k] - at[a][k];
            periodic.map_or(d, |p| d - p.cell.lengths[k] * (d / p.cell.lengths[k]).round())
        })
    };
    let far = |d: [f64; 3]| (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let mut piece: Vec<usize> = (0..n).collect();
    let mut bonds: Vec<(usize, usize)> = Vec::new();
    let mut join = |piece: &mut Vec<usize>, a: usize, b: usize| {
        let (x, y) = (piece[a].min(piece[b]), piece[a].max(piece[b]));
        if x != y {
            piece.iter_mut().filter(|p| **p == y).for_each(|p| *p = x);
            bonds.push((a, b));
        }
    };
    for a in 0..n {
        for b in 0..a {
            let order = 10f64.powf((problem.sizes[a] + problem.sizes[b] - far(to(a, b))) / PAULING);
            if order >= 0.5 {
                join(&mut piece, a, b);
            }
        }
    }
    loop {
        let odd = |p: usize| (0..n).filter(|a| piece[*a] == p).map(|a| problem.nuclei[a].0).sum::<f64>().rem_euclid(2.0) > 0.5;
        // The closest pair of atoms with one in an odd piece and one outside it.
        let nearest = (0..n)
            .filter(|a| odd(piece[*a]))
            .flat_map(|a| (0..n).map(move |b| (a, b)))
            .filter(|(a, b)| piece[*a] != piece[*b])
            .min_by(|x, y| far(to(x.0, x.1)).total_cmp(&far(to(y.0, y.1))));
        match nearest {
            Some((a, b)) => join(&mut piece, a, b),
            None => break,
        }
    }
    let mut out = Vec::new();
    for first in (0..n).filter(|a| piece[*a] == *a) {
        // Out along the bonds, each atom placed by the one it was reached from.
        let mut placed = vec![(first, at[first])];
        let mut k = 0;
        while k < placed.len() {
            let (a, p) = placed[k];
            for (x, y) in bonds.iter().flat_map(|(x, y)| [(*x, *y), (*y, *x)]) {
                if x == a && placed.iter().all(|(b, _)| *b != y) {
                    let d = to(a, y);
                    placed.push((y, std::array::from_fn(|i| p[i] + d[i])));
                }
            }
            k += 1;
        }
        placed.sort_by_key(|(a, _)| *a);
        out.push(placed);
    }
    out
}

/// One molecule: its functions among the whole problem's, and it by itself.
struct Part {
    functions: Vec<usize>,
    /// How far each function was moved, by whole cells, to have the molecule in one piece.
    moved: Vec<[f64; 3]>,
    problem: Problem,
    /// For the thread that is making its field.
    level: std::sync::Mutex<CoarseLevel>,
    /// Its own orbitals, solved by itself, in its own functions.
    orbitals: Vec<f64>,
    /// What a combination of the whole problem's functions is in this molecule's
    /// own, as nearly as they make it: `S_AA^(-1) S_A` over [`INDEPENDENT`].
    onto: Vec<f64>,
}

/// The overlap's eigenvalue below which a combination of a molecule's functions
/// is left out of what stands for its share of the whole ([`Part::onto`]).
///
/// In a periodic box a diffuse function overlaps its own images, and next to
/// nothing in the whole can be a large and meaningless number in one molecule's
/// functions. With the solver's own 1e-8 four waters in 9.5 bohr ran away
/// (commutators of 0.02 to 0.06 for ten steps); 1e-3 wandered; 1e-2 and 1e-1
/// settle, in seven steps to 1e-6 where the plain step takes ten. It decides how
/// good a step is and nothing about the answer.
const INDEPENDENT: f64 = 1e-2;

/// How far a step's own rounds go, as a share of the first one's change.
const FOLLOWED: f64 = 0.1;

/// Rounds of one step, at most.
const ROUNDS: usize = 8;

/// The molecules of a problem, each ready to say how its own field answers a
/// change of its own electrons.
pub(super) struct Molecules {
    parts: Vec<Part>,
    settings: Settings,
    /// `S C` of every molecule's own orbitals, one molecule's after another's.
    known: Vec<f64>,
    /// The levels of the last step, which the next one's errors are measured by.
    levels: std::sync::Mutex<Option<Levels>>,
    /// Steps taken so far.
    taken: std::sync::atomic::AtomicUsize,
}

/// The occupied orbitals, a row of `n` each, and their energies.
struct Levels {
    occupied: Vec<f64>,
    energies: Vec<f64>,
}

/// `a`, `rows x k`, times `b`, `k x cols`.
fn times(a: &[f64], b: &[f64], rows: usize, k: usize, cols: usize) -> Vec<f64> {
    let mut out = vec![0.0; rows * cols];
    product_nt_shared(a, &turned(b, k, cols), rows, cols, k, &mut out);
    out
}

fn turned(a: &[f64], rows: usize, cols: usize) -> Vec<f64> {
    let mut out = vec![0.0; rows * cols];
    transpose(a, rows, cols, &mut out);
    out
}

/// `l l^T`, `n` rows of `r`.
fn density(l: &[f64], n: usize, r: usize) -> Matrix {
    let mut d = Matrix::zeros(n);
    product_nt_shared(l, l, n, n, r, &mut d.a);
    d
}

/// The block of the `n x n` matrix `a` over `of`.
fn block(a: &[f64], n: usize, of: &[usize]) -> Matrix {
    Matrix { n: of.len(), a: of.iter().flat_map(|&i| of.iter().map(move |&j| a[i * n + j])).collect() }
}

/// `m^(-1/2)` of the `r x r` positive `m`; `None` where the orbitals whose
/// overlap it is are nearly one another.
fn inverse_root(m: &[f64], r: usize) -> Option<Vec<f64>> {
    let (values, v) = eigh(&Matrix { n: r, a: (0..r * r).map(|k| 0.5 * (m[k] + m[(k % r) * r + k / r])).collect() });
    if !(values[0] > 1e-3) {
        return None;
    }
    let scaled: Vec<f64> = v.a.iter().enumerate().map(|(k, x)| x / values[k % r].sqrt()).collect();
    Some(times(&scaled, &turned(&v.a, r, r), r, r, r))
}

/// The orbitals of `p` solved by itself on the grids of `level`; `None` where that
/// does not settle, for what it was thrown to is no start.
fn by_itself(p: &Problem, level: &CoarseLevel, settings: &Settings) -> Option<Vec<f64>> {
    let layout = Layout::of_basis(&p.basis);
    let (s, t, v) = one_electron(&p.basis, &p.nuclei);
    let mut h = Matrix { n: s.n, a: t.a.iter().zip(&v.a).map(|(t, v)| t + v).collect() };
    crate::electrons::dressed::add_to(&mut h, p);
    let ss = Sparse::from_dense(&s, &layout, settings.filter);
    let (ortho, _, _) = super::inverse_factor_checked(&s, &ss, settings);
    let (da, db) = p.guess.clone().unwrap_or_else(|| {
        let d = super::density_of(&h, &s, &ortho, &layout, p.alpha, settings, (&mut Default::default(), 0)).0;
        (d.clone(), d)
    });
    let (made, _, change) = level.settle(&h, None, p, da, db, None, &mut Vec::new(), ENOUGH, None, None, &s, &ss, &ortho, &layout, settings, &mut [0.0; 5]);
    pivoted_factor(&made.filter(|_| change.is_finite())?.0, p.alpha.round() as usize)
}

impl Part {
    fn pairs(&self) -> usize {
        self.problem.alpha.round() as usize
    }

    fn size(&self) -> usize {
        self.functions.len()
    }
}

impl Molecules {
    /// `None` where the arrangement is one piece, or its electrons cannot be
    /// divided among its pieces in pairs.
    pub(super) fn new(problem: &Problem, overlap: &Matrix, settings: &Settings) -> Option<Molecules> {
        // As much coarser again: for what these are used for (25, 7, 6) serves as
        // well as (50, 10, 8), step for step.
        // Where a molecule does not settle there it is solved on the coarse grid itself:
        // with functions down to an exponent of 0.05 a water does not on 25 radial points,
        // and in five steps does on 50 (`runs/e8f/hogg/children/t20.md`).
        let coarse = settings.coarse_grid(problem)?;
        let grid = CoarseGrid { radial: coarse.radial / 2, angular: (5 * coarse.angular).div_ceil(8), lmax: (2 * coarse.lmax).div_ceil(3) };
        let whole = |z: f64| z > 0.0 && z == z.round();
        if problem.alpha != problem.beta || !problem.nuclei.iter().all(|(z, _)| whole(*z)) || problem.nuclei.iter().map(|(z, _)| z).sum::<f64>() != problem.alpha + problem.beta {
            return None;
        }
        let pieces = molecules(problem, settings.periodic);
        if pieces.len() < 2 {
            return None;
        }
        let owner: Vec<usize> = problem.basis.shells.iter().map(|s| problem.nuclei.iter().position(|(_, x)| *x == s.centre)).collect::<Option<_>>()?;
        let mut offsets = Vec::new();
        let mut from = 0;
        for s in &problem.basis.shells {
            offsets.push(from);
            from += s.size();
        }
        let n = problem.basis.size;
        let settings = Settings { periodic: None, coarse: Coarse::Never, breakpoint: None, start: Start::Given, others: Vec::new(), ..settings.clone() };
        let part = |piece: &Vec<(usize, [f64; 3])>| {
            let mine: Vec<usize> = (0..owner.len()).filter(|s| piece.iter().any(|(a, _)| *a == owner[*s])).collect();
            let place = |a: usize| piece.iter().find(|(b, _)| *b == a).expect("the piece's atom").1;
            let shells: Vec<Shell> = mine.iter().map(|&s| Shell { centre: place(owner[s]), ..problem.basis.shells[s].clone() }).collect();
            let functions: Vec<usize> = mine.iter().flat_map(|&s| offsets[s]..offsets[s] + problem.basis.shells[s].size()).collect();
            let moved = mine.iter().flat_map(|&s| {
                let (to, from) = (place(owner[s]), problem.basis.shells[s].centre);
                std::iter::repeat_n(std::array::from_fn(|k| to[k] - from[k]), problem.basis.shells[s].size())
            }).collect();
            let nuclei: Vec<(f64, [f64; 3])> = piece.iter().map(|(a, p)| (problem.nuclei[*a].0, *p)).collect();
            let pairs = 0.5 * nuclei.iter().map(|(z, _)| z).sum::<f64>();
            let guess = problem.guess.as_ref().map(|(d, _)| {
                let d = block(&d.a, n, &functions);
                (d.clone(), d)
            });
            // What disperses hardly moves the electrons.
            let one = Problem { basis: Basis::new(shells), sizes: piece.iter().map(|(a, _)| problem.sizes[*a]).collect(), nuclei, alpha: pairs, beta: pairs, guess, nonlocal: None, ..problem.clone() };
            // Not on an engine: a molecule's field is some milliseconds' work, and a
            // step wants every molecule's five times over. With a card's queue and
            // the way there and back in each, on the owner's PC a step took 2 to 5 s.
            let (level, orbitals) = [grid, coarse].into_iter().find_map(|grid| {
                let level = CoarseLevel::new(&one, &settings, grid, false);
                by_itself(&one, &level, &settings).map(|orbitals| (level, orbitals))
            })?;
            let m = functions.len();
            let (root, ..) = super::without_redundant(&block(&overlap.a, n, &functions), INDEPENDENT);
            let rows: Vec<f64> = functions.iter().flat_map(|&i| overlap.a[i * n..(i + 1) * n].iter().copied()).collect();
            Some(Part { onto: times(&times(&root.a, &root.a, m, m, m), &rows, m, m, n), functions, moved, problem: one, level: std::sync::Mutex::new(level), orbitals })
        };
        let mut parts: Vec<(usize, Option<Part>)> = parallel_in_turn(pieces.len(), &|it: &mut dyn Iterator<Item = usize>| alone(|| it.map(|i| (i, part(&pieces[i]))).collect::<Vec<_>>())).into_iter().flatten().collect();
        parts.sort_by_key(|x| x.0);
        let mut made = Molecules { parts: parts.into_iter().map(|x| x.1).collect::<Option<_>>()?, settings, known: Vec::new(), levels: std::sync::Mutex::new(None), taken: Default::default() };
        made.known = times(&overlap.a, &made.orbitals(n), n, n, problem.alpha.round() as usize);
        Some(made)
    }

    /// Whether the next step's molecules answer for themselves (`Settings::answering`).
    pub(super) fn answer(&self) -> bool {
        self.taken.load(Relaxed) < self.settings.answering
    }

    pub(super) fn count(&self) -> usize {
        self.parts.len()
    }

    /// Every molecule's own orbitals in the whole problem's `n` functions.
    fn orbitals(&self, n: usize) -> Vec<f64> {
        let r: usize = self.parts.iter().map(|p| p.pairs()).sum();
        let mut all = vec![0.0; n * r];
        let mut from = 0;
        for p in &self.parts {
            for (&x, row) in p.functions.iter().zip(p.orbitals.chunks_exact(p.pairs())) {
                all[x * r + from..x * r + from + p.pairs()].copy_from_slice(row);
            }
            from += p.pairs();
        }
        all
    }

    /// The density of all the molecules' own orbitals, made orthonormal:
    /// `C (C^T S C)^(-1) C^T`. Two molecules' electrons keep out of each other's
    /// way, which costs energy that the plain sum of their densities lacks: from
    /// that sum the first commutator of four CO2 is 3.2e-2, from this 4.6e-3.
    pub(super) fn density(&self) -> Option<Matrix> {
        let r: usize = self.parts.iter().map(|p| p.pairs()).sum();
        let n = self.known.len() / r;
        let c = self.orbitals(n);
        let l = times(&c, &inverse_root(&times(&turned(&c, n, r), &self.known, r, n, r), r)?, n, r, r);
        Some(density(&l, n, r))
    }

    /// [`Molecules::density`] in the functions of `cell`, which may turn along its sides,
    /// and their overlap: where a function was moved to have its molecule in one piece, it
    /// is the cell's times the sign it has there.
    pub(super) fn density_in(&self, overlap: &Matrix, cell: &Cell) -> Option<Matrix> {
        let n = overlap.n;
        let mut c = self.orbitals(n);
        let r = c.len() / n;
        for (&i, by) in self.parts.iter().flat_map(|p| p.functions.iter().zip(&p.moved)) {
            let sign = cell.sign(*by);
            c[i * r..(i + 1) * r].iter_mut().for_each(|x| *x *= sign);
        }
        let known = times(&overlap.a, &c, n, n, r);
        let l = times(&c, &inverse_root(&times(&turned(&c, n, r), &known, r, n, r), r)?, n, r, r);
        Some(density(&l, n, r))
    }

    /// Each molecule's share of a density with the orbitals `d S C`, `known` being
    /// `S C`: of all the ways to turn the occupied orbitals among themselves the
    /// one nearest the molecules' own, and of each what its molecule's functions
    /// can make. Not the density's block: where the functions of different
    /// molecules nearly make each other, blocks are large numbers that only
    /// cancel in the whole.
    fn shares(&self, l: &[f64], n: usize) -> Option<Vec<Matrix>> {
        let r = self.known.len() / n;
        let l = times(l, &inverse_root(&times(&turned(&self.known, n, r), l, r, n, r), r)?, n, r, r);
        let mut from = 0;
        Some(self.parts.iter().map(|p| {
            let k = p.pairs();
            let mine: Vec<f64> = l.chunks_exact(r).flat_map(|l| l[from..from + k].iter().copied()).collect();
            from += k;
            density(&times(&p.onto, &mine, p.size(), n, k), p.size(), k)
        }).collect())
    }

    /// Each molecule's own field at its share of a density (as `shares`), the
    /// molecules shared among the threads and not their parts (`linalg::alone`).
    fn fields(&self, l: &[f64], n: usize) -> Option<Vec<Matrix>> {
        let shares = self.shares(l, n)?;
        let mut made: Vec<(usize, Matrix)> = parallel_in_turn(self.parts.len(), &|it: &mut dyn Iterator<Item = usize>| {
            alone(|| it.map(|i| {
                let (p, d) = (&self.parts[i], &shares[i]);
                let level = p.level.lock().expect("a molecule's grids");
                (i, level.fock(&Matrix::zeros(d.n), &p.problem, d, d, &self.settings, &mut [0.0; 5]).0)
            }).collect::<Vec<_>>())
        }).into_iter().flatten().collect();
        made.sort_by_key(|x| x.0);
        Some(made.into_iter().map(|x| x.1).collect())
    }

    /// The weights that make the changes of density `errors` stand for smallest,
    /// each a commutator's lower half (`below`): what each says of an occupied and
    /// an empty orbital over their difference in energy, by the last step's
    /// orbitals and the levels `following` keeps. The commutator's own size is
    /// mostly orbitals at hundreds of hartree, which hardly mix. `None` before
    /// there are levels.
    pub(super) fn weights(&self, errors: &[Vec<f64>], n: usize, following: &Following) -> Option<Vec<f64>> {
        let levels = self.levels.lock().expect("the levels");
        let Levels { occupied, energies } = levels.as_ref()?;
        let changes: Vec<Vec<f64>> = errors.iter().map(|e| {
            let mut whole = vec![0.0; n * n];
            let mut k = 0;
            for i in 1..n {
                for j in 0..i {
                    (whole[i * n + j], whole[j * n + i]) = (e[k], -e[k]);
                    k += 1;
                }
            }
            following.mixing(&applied(&whole, n, n, occupied), n, energies)
        }).collect::<Option<_>>()?;
        diis_weights(&changes.iter().map(|e| &e[..]).collect::<Vec<_>>())
    }

    /// The density that the matrix `f` at the density `d` leads to when each
    /// molecule's own field follows its own electrons, and its energy-weighted
    /// one: `D = P[f + sum_A (F_A[D] - F_A[d])]`, `P` the projector on the lowest
    /// `r` levels, solved for the mixing of empty orbitals into occupied ones to
    /// the first order in the sum. Where nothing is left to change the sum is
    /// zero, so the fixed point is the plain step's.
    ///
    /// `P[f]` is exact and followed from the last step's (`occupied`). The mixing is
    /// by the levels of the last whole matrix that `following` diagonalised, a
    /// step or more old: how good a step is and nothing about the answer.
    ///
    /// Without `d` it is the plain step, `P[f]`, whose levels the errors of the next
    /// are measured by (`weights`).
    ///
    /// `None` where there is no telling the molecules' orbitals apart, or their
    /// answers do not settle: the caller takes the plain step.
    pub(super) fn step(&self, f: &Matrix, d: Option<&Matrix>, metric: &Metric, following: &mut Following) -> Option<(Matrix, Matrix)> {
        let n = f.n;
        let r = self.known.len() / n;
        if r + metric.out.map_or(0, |o| o.len() / n) >= n {
            return None;
        }
        let clock = std::time::Instant::now();
        let Found { orbitals: c, levels: e, steps, whole, .. } = following.lowest(f, metric, r, 0);
        let followed = clock.elapsed().as_secs_f64();
        *self.levels.lock().expect("the levels") = Some(Levels { occupied: c.clone(), energies: e.clone() });
        self.taken.fetch_add(1, Relaxed);
        let Some(d) = d else {
            if std::env::var_os("PHYS_PROFILE").is_some() {
                eprintln!("  molecules' step: orbitals followed in {steps} steps, whole matrices {whole}, {followed:.2} s");
            }
            return Some(Found { orbitals: c, levels: e, steps, whole, left: 0.0, gap: None }.densities());
        };
        let sc = applied(&metric.overlap.a, n, n, &c);
        let before = self.fields(&times(&d.a, &self.known, n, n, r), n)?;
        // Each molecule's functions' part of the orbitals, a column each.
        let own: Vec<Vec<f64>> = self.parts.iter().map(|p| between(&p.onto, &c, n)).collect();
        // The occupied orbitals with the mixing `x`, a row of the levels each, orthonormal.
        let mixed = |x: &[f64]| -> Option<Vec<f64>> {
            let mut l = following.in_functions(x, n)?;
            let mut sl = applied(&metric.overlap.a, n, n, &l);
            let within = between(&l, &sc, n);
            less(&mut l, &combined(&within, &c, n));
            less(&mut sl, &combined(&within, &sc, n));
            let mut m = between(&l, &sl, n);
            (0..r).for_each(|i| m[i * r + i] += 1.0);
            l.iter_mut().zip(&c).for_each(|(l, c)| *l += c);
            Some(combined(&inverse_root(&m, r)?, &l, n))
        };
        let mut x: Vec<f64> = Vec::new();
        let (mut xs, mut errors): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
        let (mut first, mut least) = (0.0, (f64::INFINITY, Vec::new()));
        for round in 0..ROUNDS {
            let l = turned(&if round == 0 { c.clone() } else { mixed(&x)? }, r, n);
            // `L L^T S C`, whose turn nearest the molecules' own is what `shares` finds.
            let after = self.fields(&times(&l, &times(&turned(&l, n, r), &self.known, r, n, r), n, r, r), n)?;
            let mut change = vec![0.0; n * r];
            for (p, ((a, b), own)) in self.parts.iter().zip(after.iter().zip(&before).zip(&own)) {
                let m = p.size();
                let by: Vec<f64> = a.a.iter().zip(&b.a).map(|(a, b)| a - b).collect();
                change.iter_mut().zip(times(&turned(&p.onto, m, n), &times(&by, own, m, m, r), n, m, r)).for_each(|(x, y)| *x += y);
            }
            let next = following.mixing(&turned(&change, n, r), n, &e)?;
            if round == 0 {
                x = vec![0.0; next.len()];
            }
            let error: Vec<f64> = next.iter().zip(&x).map(|(a, b)| a - b).collect();
            let size = error.iter().map(|e| e * e).sum::<f64>().sqrt();
            if round == 0 {
                first = size;
            }
            if size < least.0 {
                least = (size, x.clone());
            }
            if size <= FOLLOWED * first {
                break;
            }
            xs.push(next);
            errors.push(error);
            let c = if round > 0 { diis_weights(&errors.iter().map(|e| &e[..]).collect::<Vec<_>>())? } else { vec![1.0] };
            x = (0..x.len()).map(|k| c.iter().zip(&xs).map(|(c, x)| c * x[k]).sum()).collect();
        }
        if std::env::var_os("PHYS_PROFILE").is_some() {
            eprintln!("  molecules' step: orbitals followed in {steps} steps, whole matrices {whole}, {followed:.2} s; {} rounds of the molecules' fields, {:.2} s", xs.len() + 1, clock.elapsed().as_secs_f64() - followed);
        }
        // The rounds' nearest to an answer, if they came nearer one at all.
        let l = (least.0 < first || first == 0.0).then(|| mixed(&least.1)).flatten()?;
        // L^T (L F L^T) L.
        let at_levels = combined(&between(&l, &applied(&f.a, n, n, &l), n), &l, n);
        let (l, at_levels) = (turned(&l, r, n), turned(&at_levels, r, n));
        let mut w = Matrix::zeros(n);
        product_nt_shared(&at_levels, &l, n, n, r, &mut w.a);
        Some((density(&l, n, r), w))
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::functional::Functional;
    use super::super::super::molecule::Molecule;
    use super::super::periodic::Cell;
    use super::*;

    fn pieces(atoms: &[(u32, [f64; 3])], edge: f64) -> Vec<Vec<(usize, [f64; 3])>> {
        let m = Molecule { z: atoms.iter().map(|a| a.0).collect(), positions: atoms.iter().map(|a| a.1).collect(), charge: 0, unpaired: 0 };
        let none = vec![Vec::new(); atoms.len()];
        molecules(&m.problem_with(Functional::Pbe, Some(&none)), Some(Periodic::new(Cell::cubic(edge), 1.5)))
    }

    /// Each molecule's orbitals are the ones its own field leads to, with functions so
    /// diffuse that the first grid it is solved on does not settle.
    #[test]
    fn a_molecule_that_does_not_settle_is_not_started_from() {
        use super::super::{poisson::PoissonSpec, Inverse};
        let water = |x: f64| [(8u32, [x, 0.0, 0.0]), (1, [x + 1.1, 1.43, 0.0]), (1, [x + 1.1, -1.43, 0.0])];
        let atoms = [water(0.0), water(12.0)].concat();
        let m = Molecule { z: atoms.iter().map(|a| a.0).collect(), positions: atoms.iter().map(|a| a.1).collect(), charge: 0, unpaired: 0 };
        let mut problem = m.problem_with(Functional::Pbe, None);
        problem.without_primitives_below(0.05);
        let settings = Settings { grid_coulomb: Some(PoissonSpec::default()), inverse: Inverse::WithoutRedundant(1e-8), coarse: Coarse::Derived, ..Settings::default() };
        let molecules = Molecules::new(&problem, &one_electron(&problem.basis, &problem.nuclei).0, &settings).expect("two waters");
        for p in &molecules.parts {
            let (one, n) = (&p.problem, p.size());
            let (s, t, v) = one_electron(&one.basis, &one.nuclei);
            let h = Matrix { n, a: t.a.iter().zip(&v.a).map(|(t, v)| t + v).collect() };
            let layout = Layout::of_basis(&one.basis);
            let ss = Sparse::from_dense(&s, &layout, settings.filter);
            let (ortho, _, _) = super::super::inverse_factor_checked(&s, &ss, &settings);
            let d = density(&p.orbitals, n, p.pairs());
            let f = p.level.lock().expect("its grids").fock(&h, one, &d, &d, &molecules.settings, &mut [0.0; 5]).0;
            let left = super::super::commutator(&f, &d, &s, &ss, &ortho, &layout, settings.filter).iter().fold(0.0f64, |a, e| a.max(e.abs()));
            println!("commutator {left:.1e}");
            assert!(left < 5e-3, "a molecule's own orbitals are {left:.1e} from settled");
        }
    }

    /// The molecules' density where functions turn along the box's sides does not depend on
    /// which cell a hydrogen was stated in: its functions there are the other's with a sign.
    #[test]
    fn a_molecule_across_a_turning_side_has_its_functions_signs() {
        use super::super::{periodic, poisson::PoissonSpec, Inverse};
        const EDGE: f64 = 12.0;
        let cell = Cell::cubic(EDGE).turning([true, false, true]);
        let of = |across: f64| {
            let at = [(8.0, [11.5, 2.0, 2.0]), (1.0, [12.8 - across, 3.1, 2.0]), (1.0, [10.2, 3.1, 2.3]), (8.0, [6.1, 8.0, 7.0]), (1.0, [7.5, 9.1, 7.0]), (1.0, [4.7, 9.1, 7.3])];
            let shells = at.iter().flat_map(|&(z, x)| (0..if z > 1.0 { 5 } else { 3 }).map(move |k| Shell::primitive(x, 0, 0.3 * 3f64.powi(k))).chain((0..2).map(move |k| Shell::primitive(x, 1, 0.5 * 3f64.powi(k))))).collect();
            let problem = Problem { basis: Basis::new(shells), nuclei: at.to_vec(), sizes: at.iter().map(|a| if a.0 > 1.0 { 1.0 } else { 0.6 }).collect(), alpha: 10.0, beta: 10.0, functional: Functional::Pbe, radial: 50, theta: 10, auxiliary: None, prune: true, guess: None, nonlocal: None, relativistic: false };
            let settings = Settings { grid_coulomb: Some(PoissonSpec::default()), inverse: Inverse::WithoutRedundant(1e-8), periodic: Some(Periodic::new(Cell::cubic(EDGE), 1.5)), coarse: Coarse::At(CoarseGrid { radial: 50, angular: 10, lmax: 8 }), ..Settings::default() };
            let own = periodic::overlap_kinetic(&problem.basis, &Cell::cubic(EDGE)).0;
            let molecules = Molecules::new(&problem, &own, &settings).expect("two waters");
            let here = molecules.density_in(&own, &Cell::cubic(EDGE)).expect("independent");
            assert!(here.a.iter().zip(&molecules.density().expect("as here").a).all(|(a, b)| (a - b).abs() < 1e-12));
            let s = periodic::overlap_kinetic(&problem.basis, &cell).0;
            (molecules.density_in(&s, &cell).expect("independent"), problem.basis.offsets[7]..problem.basis.offsets[12])
        };
        let ((whole, hydrogen), (across, _)) = (of(0.0), of(EDGE));
        let n = whole.n;
        let sign = |i: usize| if hydrogen.contains(&i) { -1.0 } else { 1.0 };
        let far = |by: &dyn Fn(usize) -> f64| (0..n * n).map(|k| (whole.a[k] - by(k / n) * by(k % n) * across.a[k]).abs()).fold(0.0, f64::max);
        println!("off by {:.1e}, by {:.1e} without the sign", far(&sign), far(&|_| 1.0));
        assert!(far(&sign) < 1e-9 && far(&|_| 1.0) > 0.1);
    }

    /// A water across the cell's face is one molecule and in one piece; one whose
    /// bond is stretched past half a bond keeps its hydrogen, which has no pair
    /// without it; what has a proton too many and what lacks one are one piece;
    /// and carbon dioxide's double bonds are bonds.
    #[test]
    fn the_molecules_are_read_off_the_arrangement() {
        let edge = 20.0;
        let across = [(8, [19.6, 5.0, 5.0]), (1, [1.2, 5.6, 5.0]), (1, [19.0, 3.3, 5.0])];
        let stretched = [(8, [8.0, 5.0, 5.0]), (1, [8.0, 6.8, 5.0]), (1, [10.7, 5.0, 5.0])];
        let dioxide = [(6, [5.0, 14.0, 14.0]), (8, [7.2, 14.0, 14.0]), (8, [2.8, 14.0, 14.0])];
        let found = pieces(&[&across[..], &stretched[..], &dioxide[..]].concat(), edge);
        let atoms: Vec<Vec<usize>> = found.iter().map(|p| p.iter().map(|a| a.0).collect()).collect();
        assert_eq!(atoms, [vec![0, 1, 2], vec![3, 4, 5], vec![6, 7, 8]]);
        let far = |a: [f64; 3], b: [f64; 3]| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt();
        assert!(found[0][1..].iter().all(|(_, p)| far(*p, found[0][0].1) < 2.0), "{:?}", found[0]);
        // Hydronium and hydroxide, 5 bohr from oxygen to oxygen, and a water.
        let ions = [(8, [5.0, 5.0, 5.0]), (1, [6.8, 5.0, 5.0]), (1, [4.2, 6.6, 5.0]), (1, [4.2, 3.4, 5.0]), (8, [10.0, 5.0, 5.0]), (1, [10.6, 6.7, 5.0])];
        let found = pieces(&[&ions[..], &[(8, [5.0, 14.0, 14.0]), (1, [6.8, 14.0, 14.0]), (1, [4.2, 15.6, 14.0])][..]].concat(), edge);
        assert_eq!(found.iter().map(Vec::len).collect::<Vec<_>>(), [6, 3]);
    }
}
