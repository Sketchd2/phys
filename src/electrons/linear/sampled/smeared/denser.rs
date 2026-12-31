//! A finer grid of waves in the potential of a coarser one's density.
//!
//! What converges slowly with the waves is the sum over the levels: which of them lie under the Fermi level. The
//! density, and with it the potential, settles much sooner. So the potential is found with few waves and the
//! levels of many are asked for in it once each, and the energy is moved by what the sum over
//! the levels moves:
//!
//! `A' = A + [sum f e - T S]' - [sum f e - T S]`,
//!
//! both sums in the one potential. The energy written as levels less what they count twice is stationary against
//! the density the potential is made of (Harris, Phys. Rev. B 31, 1770, 1985), so what is left out is of the second order in how much the
//! density would have moved.
//!
//! One wave is held at a time, so the finer grid costs no memory, and a wave costs its matrices and one
//! diagonalisation where a wave of the solve costs some fifteen. A crystal's waves that are each other's by its symmetry have the same levels,
//! and are asked for once with their weights: that is allowed here and not in the solve, whose density has to have every one.
//!
//! No forces come of it.

use super::*;

/// What a finer grid of waves makes of a solve ([`self`]).
#[derive(Debug, Clone)]
pub struct Denser {
    /// The free energy, the cold one, `T S` and the Fermi level, hartree.
    pub free: f64,
    pub cold: f64,
    pub heat: f64,
    pub fermi: f64,
    /// Each wave's levels, once each, up to some way above the Fermi level.
    pub levels: Vec<Vec<f64>>,
}

/// The grid `(n + by) / times` of waves over the crystal of `atoms` (element, place) in `cell`, each with how many it stands for: those that are
/// one another's by the crystal's symmetry, or by running backwards, once.
///
/// The symmetries are looked for among the ways of putting lattice vectors in the sides' places that leave their lengths and the
/// corners between them what they were, each with whatever shift brings every atom onto one of its element. The vectors are
/// those of at most one of each side: every one there is where the sides are the lattice's shortest, and of a longer cell
/// some, so that waves are only asked for twice. A grid that one of them does not bring onto itself is not made
/// smaller by it.
pub fn standing(times: [usize; 3], by: f64, cell: &Cell, atoms: &[(f64, [f64; 3])]) -> Vec<([f64; 3], f64)> {
    let near = |a: f64, b: f64| (a - b - (a - b).round()).abs() < 1e-6;
    let places: Vec<(f64, [f64; 3])> = atoms.iter().map(|(z, x)| { let x = cell.upright(*x); (*z, std::array::from_fn(|k| x[k] / cell.lengths[k])) }).collect();
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let sides = [[1, 0, 0], [0, 1, 0], [0, 0, 1]].map(|n| cell.vector(n));
    let few: Vec<[i64; 3]> = (0..27).map(|i| [i / 9 - 1, i / 3 % 3 - 1, i % 3 - 1]).collect();
    // What the sides become: each row a side's, in sides.
    let same = |a: f64, b: f64, k: usize, l: usize| (a - b).abs() < 2e-9 * (dot(sides[k], sides[k]) * dot(sides[l], sides[l])).sqrt();
    let as_long: [Vec<[i64; 3]>; 3] = std::array::from_fn(|k| few.iter().copied().filter(|n| same(dot(cell.vector(*n), cell.vector(*n)), dot(sides[k], sides[k]), k, k)).collect());
    let mut ways: Vec<[[f64; 3]; 3]> = Vec::new();
    for a in &as_long[0] {
        for b in &as_long[1] {
            for c in &as_long[2] {
                let to = [cell.vector(*a), cell.vector(*b), cell.vector(*c)];
                if ![(0, 1), (0, 2), (1, 2)].into_iter().all(|(k, l)| same(dot(to[k], to[l]), dot(sides[k], sides[l]), k, l)) {
                    continue;
                }
                let way = [a, b, c].map(|n| n.map(|n| n as f64));
                // A place goes with the sides it is so far along.
                let all: Vec<(f64, [f64; 3])> = places.iter().map(|(z, x)| (*z, std::array::from_fn(|k| (0..3).map(|l| x[l] * way[l][k]).sum()))).collect();
                let kept = places.iter().filter(|p| p.0 == all[0].0).any(|to| {
                    let shift: [f64; 3] = std::array::from_fn(|k| to.1[k] - all[0].1[k]);
                    all.iter().all(|(z, x)| places.iter().any(|(w, y)| z == w && (0..3).all(|k| near(x[k] + shift[k], y[k]))))
                });
                if kept {
                    // Backwards as well, which every crystal allows.
                    ways.push(way);
                    ways.push(way.map(|n| n.map(|n| -n)));
                }
            }
        }
    }
    let grid = waves(times, by);
    let mut counted = vec![false; grid.len()];
    let mut out = Vec::new();
    for i in 0..grid.len() {
        if counted[i] {
            continue;
        }
        let mut many = 0.0;
        for way in &ways {
            // A wave turns along what a side became as it did along the sides that is made of.
            let to: [f64; 3] = way.map(|n| dot(n, grid[i]));
            if let Some(j) = grid.iter().position(|q| (0..3).all(|k| near(q[k], to[k]))) {
                many += if counted[j] { 0.0 } else { 1.0 };
                counted[j] = true;
            }
        }
        out.push((grid[i], many));
    }
    out
}

/// The Fermi level of weighed levels, `sum f e` and `T S` of both spins. The weights add up to one and are for levels listed twice.
fn sums(levels: &[(Vec<f64>, f64)], pairs: f64, width: f64) -> (f64, f64, f64) {
    let all = || levels.iter().flat_map(|(l, w)| l.iter().map(move |e| (*e, 0.5 * w)));
    let held = |mu: f64| all().map(|(e, w)| w * filled((e - mu) / width)).sum::<f64>();
    let (mut low, mut high) = (all().fold(f64::INFINITY, |a, x| a.min(x.0)) - 40.0 * width, all().fold(f64::NEG_INFINITY, |a, x| a.max(x.0)) + 40.0 * width);
    let mu = loop {
        let mid = 0.5 * (low + high);
        if mid <= low || mid >= high {
            break mid;
        }
        if held(mid) < pairs { low = mid } else { high = mid }
    };
    let one = |x: f64| if x > 0.0 { x * x.ln() } else { 0.0 };
    let (mut band, mut entropy) = (0.0, 0.0);
    for (e, w) in all() {
        let x = (e - mu) / width;
        // From the Fermi level, that the sum over deep levels does not lose digits to it.
        band += 2.0 * w * filled(x) * (e - mu);
        entropy -= 2.0 * w * (one(filled(x)) + one(filled(-x)));
    }
    (mu, band + 2.0 * pairs * mu, width * entropy)
}

/// The finer grid `waves` asked of the density `p`, whose free energy on the solve's own is `energy`.
pub(super) fn asked(full: &mut Grids, with: Option<(&together::Together, Vec<Vec<f64>>)>, ways: &Ways, p: &[Matrix], waves: &[([f64; 3], f64)], energy: f64, relativity: Option<&crate::electrons::dressed::Blocks>) -> Denser {
    let (width, pairs, basis) = (ways.settings.smearing, ways.problem.alpha, &ways.problem.basis);
    let ((slopes, constant), _) = match &with {
        Some((with, orbitals)) => from_orbitals(full, with, ways, &waves_of(ways), orbitals, p, Instant::now(), &mut [0.0; 5]),
        None => full.potential(ways, p, &mut [0.0; 5]),
    };
    let grad = ways.problem.functional.needs_gradient();
    let levels_of = |coulomb: &BoxCoulomb, k: usize, way: &Way| -> Vec<f64> {
        let mut m = match &with {
            Some((with, _)) => with.matrices(1, &[way.cell.wave.expect("a wave").0], &slopes),
            None => vec![xc::matrix_of_slopes(coulomb.way(k).0, coulomb.grids()[1].0, &slopes, way.s.n, grad)],
        };
        add(&mut m[0].a, &way.h.a, 1.0);
        add(&mut m[0].a, &way.s.a, constant);
        quarters(&mut m);
        Reference::of(&m[0], &Metric { overlap: &way.s, factor: &way.ortho.z, out: way.ortho.out.as_deref() }).levels
    };
    let own: Vec<(Vec<f64>, f64)> = ways.all.iter().enumerate().map(|(k, way)| (levels_of(&full.coulomb, k, way), 1.0 / ways.all.len() as f64)).collect();
    let whole: f64 = waves.iter().map(|w| w.1).sum();
    let finer: Vec<(Vec<f64>, f64)> = waves.iter().map(|&(by, weight)| {
        let cell = Cell { wave: Some((by, periodic::Part::Both)), ..ways.all[0].cell };
        let levels = full.coulomb.with_wave(basis, cell, |coulomb, k| {
            let mut h = coulomb.nuclear_short(basis, k);
            add(&mut h.a, &periodic::overlap_kinetic(basis, &cell).1.a, 1.0);
            if let Some(r) = relativity {
                add(&mut h.a, &r.matrix(Some(&cell)).a, 1.0);
            }
            levels_of(coulomb, k, &Way::new(cell, coulomb.overlap_of(k), h, &ways.layout, ways.settings).0)
        });
        (levels, weight / whole)
    }).collect();
    let ((_, band, heat), (fermi, finer_band, finer_heat)) = (sums(&own, pairs, width), sums(&finer, pairs, width));
    let free = energy + (finer_band - finer_heat) - (band - heat);
    let some = ways.pairs + ways.pairs / 2 + 2;
    Denser { free, cold: free + 0.5 * finer_heat, heat: finer_heat, fermi, levels: finer.into_iter().map(|(l, _)| l.into_iter().step_by(2).take(some / 2).collect()).collect() }
}
