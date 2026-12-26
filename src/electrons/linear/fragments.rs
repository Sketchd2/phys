//! The molecules an arrangement is made of, each by itself, used twice to
//! shorten the solve of the whole (`Settings::start`, `runs/e8f/hogg/children/fewer-steps.md`).
//!
//! **The start.** The free atoms' densities put no electrons in the bonds, and
//! a solve that starts from them spends most of its first steps making molecules
//! that are nearly the same wherever they stand. Here each is solved by itself
//! first, on the coarse grid and only as far as a start is worth, and their
//! orbitals are put together and made orthonormal. All of them cost less than one
//! step of the whole.
//!
//! **The step** ([`Molecules::step`]). A plain step fills the levels of the
//! field the electrons made before they moved, and so moves them too far: where
//! they go they are not yet repelled. Most of that answer is inside a molecule,
//! where it costs next to nothing to have, so each step is taken with every
//! molecule's own field following its own electrons.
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
use super::super::linalg::{eigh, pivoted_factor, product_nt_shared, transpose, Matrix};
use super::super::scf::{diis_weights, Problem};
use super::sparse::{Layout, Sparse};
use super::{Coarse, CoarseGrid, CoarseLevel, Orthonormal, Periodic, Settings, Start};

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
    problem: Problem,
    level: CoarseLevel,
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
    levels: std::cell::RefCell<Option<Levels>>,
}

/// Occupied and empty orbitals, `n` rows each, and all their energies.
struct Levels {
    occupied: Vec<f64>,
    empty: Vec<f64>,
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

/// The orbitals of `p` solved by itself on the grids of `level`.
fn alone(p: &Problem, level: &CoarseLevel, settings: &Settings) -> Option<Vec<f64>> {
    let layout = Layout::of_basis(&p.basis);
    let (s, t, v) = one_electron(&p.basis, &p.nuclei);
    let h = Matrix { n: s.n, a: t.a.iter().zip(&v.a).map(|(t, v)| t + v).collect() };
    let ss = Sparse::from_dense(&s, &layout, settings.filter);
    let (ortho, _, _) = super::inverse_factor_checked(&s, &ss, settings);
    let (da, db) = p.guess.clone().unwrap_or_else(|| {
        let d = super::density_of(&h, &s, &ortho, &layout, p.alpha, settings, (&mut Default::default(), 0)).0;
        (d.clone(), d)
    });
    let (made, _, _) = level.settle(&h, None, p, da, db, None, &mut Vec::new(), ENOUGH, None, None, &s, &ss, &ortho, &layout, settings, &mut [0.0; 5]);
    pivoted_factor(&made?.0, p.alpha.round() as usize)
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
        let grid = settings.coarse_grid(problem)?;
        let grid = CoarseGrid { radial: grid.radial / 2, angular: (5 * grid.angular).div_ceil(8), lmax: (2 * grid.lmax).div_ceil(3) };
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
        let settings = Settings { periodic: None, coarse: Coarse::Never, breakpoint: None, start: Start::Given, ..settings.clone() };
        let parts = pieces.iter().map(|piece| {
            let mine: Vec<usize> = (0..owner.len()).filter(|s| piece.iter().any(|(a, _)| *a == owner[*s])).collect();
            let place = |a: usize| piece.iter().find(|(b, _)| *b == a).expect("the piece's atom").1;
            let shells: Vec<Shell> = mine.iter().map(|&s| Shell { centre: place(owner[s]), ..problem.basis.shells[s].clone() }).collect();
            let functions: Vec<usize> = mine.iter().flat_map(|&s| offsets[s]..offsets[s] + problem.basis.shells[s].size()).collect();
            let nuclei: Vec<(f64, [f64; 3])> = piece.iter().map(|(a, p)| (problem.nuclei[*a].0, *p)).collect();
            let pairs = 0.5 * nuclei.iter().map(|(z, _)| z).sum::<f64>();
            let guess = problem.guess.as_ref().map(|(d, _)| {
                let d = block(&d.a, n, &functions);
                (d.clone(), d)
            });
            // What disperses hardly moves the electrons.
            let one = Problem { basis: Basis::new(shells), sizes: piece.iter().map(|(a, _)| problem.sizes[*a]).collect(), nuclei, alpha: pairs, beta: pairs, guess, nonlocal: None, ..problem.clone() };
            let level = CoarseLevel::new(&one, &settings, grid);
            let orbitals = alone(&one, &level, &settings)?;
            let m = functions.len();
            let (root, ..) = super::without_redundant(&block(&overlap.a, n, &functions), INDEPENDENT);
            let rows: Vec<f64> = functions.iter().flat_map(|&i| overlap.a[i * n..(i + 1) * n].iter().copied()).collect();
            Some(Part { onto: times(&times(&root.a, &root.a, m, m, m), &rows, m, m, n), functions, problem: one, level, orbitals })
        });
        let mut made = Molecules { parts: parts.collect::<Option<_>>()?, settings, known: Vec::new(), levels: std::cell::RefCell::new(None) };
        made.known = times(&overlap.a, &made.orbitals(n), n, n, problem.alpha.round() as usize);
        Some(made)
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

    /// Each molecule's own field at its share of a density (as `shares`).
    fn fields(&self, l: &[f64], n: usize) -> Option<Vec<Matrix>> {
        Some(self.parts.iter().zip(self.shares(l, n)?).map(|(p, d)| p.level.fock(&Matrix::zeros(d.n), &p.problem, &d, &d, &self.settings, &mut [0.0; 5]).0).collect())
    }

    /// The weights that make the changes of density `errors` stand for smallest,
    /// each a commutator's lower half (`below`): what each says of an occupied and
    /// an empty orbital over their difference in energy, by the last step's
    /// levels. The commutator's own size is mostly orbitals at hundreds of
    /// hartree, which hardly mix. `None` before there are levels.
    pub(super) fn weights(&self, errors: &[Vec<f64>], n: usize) -> Option<Vec<f64>> {
        let levels = self.levels.borrow();
        let Levels { occupied, empty, energies } = levels.as_ref()?;
        let r = occupied.len() / n;
        let v = n - r;
        let et = turned(empty, n, v);
        let changes: Vec<Vec<f64>> = errors.iter().map(|e| {
            let mut whole = vec![0.0; n * n];
            let mut k = 0;
            for i in 1..n {
                for j in 0..i {
                    (whole[i * n + j], whole[j * n + i]) = (e[k], -e[k]);
                    k += 1;
                }
            }
            let mut x = times(&et, &times(&whole, occupied, n, n, r), v, n, r);
            x.iter_mut().enumerate().for_each(|(k, x)| *x /= energies[r + k / r] - energies[k % r]);
            x
        }).collect();
        diis_weights(&changes.iter().map(|e| &e[..]).collect::<Vec<_>>())
    }

    /// The density that the matrix `f` at the density `d` leads to when each
    /// molecule's own field follows its own electrons, and its energy-weighted
    /// one: `D = P[f + sum_A (F_A[D] - F_A[d])]`, `P` the projector on the lowest
    /// `r` levels, solved for the mixing of empty orbitals into occupied ones to
    /// the first order in the sum. Where nothing is left to change the sum is
    /// zero, so the fixed point is the plain step's.
    ///
    /// `None` where there is no telling the molecules' orbitals apart, or their
    /// answers do not settle: the caller takes the plain step.
    pub(super) fn step(&self, f: &Matrix, d: &Matrix, ortho: &Orthonormal, layout: &Layout) -> Option<(Matrix, Matrix)> {
        let n = f.n;
        let r = self.known.len() / n;
        let v = n - r;
        let mut fo = ortho.zt.mul(&Sparse::from_dense(f, layout, 0.0), 0.0).mul(&ortho.z, 0.0);
        if let Some((_, out)) = &ortho.spaces {
            let top = fo.gershgorin().1;
            fo = fo.combine(1.0, out, top, 0.0);
        }
        let (e, u) = eigh(&fo.to_dense());
        let c = times(&ortho.z.to_dense().a, &u.a, n, n, n);
        let pick = |from: usize, to: usize| -> Vec<f64> { c.chunks_exact(n).flat_map(|c| c[from..to].iter().copied()).collect() };
        let (co, cv) = (pick(0, r), pick(r, n));
        let before = self.fields(&times(&d.a, &self.known, n, n, r), n)?;
        let own: Vec<(Vec<f64>, Vec<f64>)> = self.parts.iter().map(|p| (times(&p.onto, &co, p.size(), n, r), turned(&times(&p.onto, &cv, p.size(), n, v), p.size(), v))).collect();
        // The occupied orbitals with `x` of the empty ones mixed in, orthonormal.
        let mixed = |x: &[f64]| -> Option<Vec<f64>> {
            let mut l = times(&cv, x, n, v, r);
            l.iter_mut().zip(&co).for_each(|(l, c)| *l += c);
            let mut m = times(&turned(x, v, r), x, r, v, r);
            (0..r).for_each(|i| m[i * r + i] += 1.0);
            Some(times(&l, &inverse_root(&m, r)?, n, r, r))
        };
        let mut x = vec![0.0; v * r];
        let (mut xs, mut errors): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
        let (mut first, mut least) = (0.0, (f64::INFINITY, Vec::new()));
        for round in 0..ROUNDS {
            let l = mixed(&x)?;
            // `L L^T S C`, whose turn nearest the molecules' own is what `shares` finds.
            let after = self.fields(&times(&l, &times(&turned(&l, n, r), &self.known, r, n, r), n, r, r), n)?;
            let mut next = vec![0.0; v * r];
            for (p, ((a, b), (co, cvt))) in self.parts.iter().zip(after.iter().zip(&before).zip(&own)) {
                let m = p.size();
                let change: Vec<f64> = a.a.iter().zip(&b.a).map(|(a, b)| a - b).collect();
                next.iter_mut().zip(times(cvt, &times(&change, co, m, m, r), v, m, r)).for_each(|(x, y)| *x -= y);
            }
            next.iter_mut().enumerate().for_each(|(k, x)| *x /= e[r + k / r] - e[k % r]);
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
            x = (0..v * r).map(|k| c.iter().zip(&xs).map(|(c, x)| c * x[k]).sum()).collect();
        }
        // The rounds' nearest to an answer, if they came nearer one at all.
        let l = (least.0 < first || first == 0.0).then(|| mixed(&least.1)).flatten();
        *self.levels.borrow_mut() = Some(Levels { occupied: co, empty: cv, energies: e });
        let l = l?;
        let le = times(&l, &times(&turned(&l, n, r), &times(&f.a, &l, n, n, r), r, n, r), n, r, r);
        let mut w = Matrix::zeros(n);
        product_nt_shared(&le, &l, n, n, r, &mut w.a);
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
