//! The linear-scaling solver (`electrons::linear`), stage 1: its sparse kernels
//! against dense linear algebra, its answer against the dense solver and an
//! independent implementation, and its breakpoints against an uninterrupted run.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::integrals::one_electron;
use phys::electrons::linalg::{eigh, Matrix};
use phys::electrons::linear::sparse::{Layout, Sparse};
use phys::electrons::linear::purify::{Product, Purifier};
use phys::electrons::linear::{breakpoint_key, checkpoint, inverse, purify, solve as linear_solve, Inverse, Settings};
use phys::electrons::scf::{solve, Problem};

/// A symmetric matrix from a fixed generator, decaying away from the diagonal.
fn banded(n: usize, seed: u64, diag: f64) -> Matrix {
    let mut s = seed;
    let mut next = || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((s >> 11) as f64 / (1u64 << 53) as f64) - 0.5
    };
    let mut m = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..=i {
            let v = if i == j { diag + next() } else { next() * (-((i - j) as f64) / 3.0).exp() };
            m.a[i * n + j] = v;
            m.a[j * n + i] = v;
        }
    }
    m
}

fn worst(a: &Matrix, b: &Matrix) -> f64 {
    a.a.iter().zip(&b.a).fold(0.0f64, |w, (x, y)| w.max((x - y).abs()))
}

#[test]
fn a_sparse_product_is_the_dense_product() {
    let n = 37;
    let layout = Layout::uniform(n, 5);
    let (a, b) = (banded(n, 1, 2.0), banded(n, 2, -1.0));
    let ps = Sparse::from_dense(&a, &layout, 0.0).mul(&Sparse::from_dense(&b, &layout, 0.0), 0.0).to_dense();
    let pd = a.mul(&b);
    println!("  37x37 in 5-blocks: largest difference {:.1e}", worst(&ps, &pd));
    assert!(worst(&ps, &pd) < 1e-13);
    let t = Sparse::from_dense(&a, &layout, 0.0).trace_of_product(&Sparse::from_dense(&b, &layout, 0.0));
    let td: f64 = (0..n).map(|i| pd.a[i * n + i]).sum();
    assert!((t - td).abs() < 1e-12);
}

#[test]
fn the_inverse_square_root_whitens_the_overlap() {
    let n = 30;
    let layout = Layout::uniform(n, 4);
    let s = banded(n, 3, 1.5);
    let ss = Sparse::from_dense(&s, &layout, 0.0);
    let (z, it) = purify::inverse_sqrt(&ss, 0.0, 100);
    let zsz = z.mul(&ss, 0.0).mul(&z, 0.0).to_dense();
    println!("  Z S Z against I: {:.1e} after {} steps", worst(&zsz, &Matrix::identity(n)), it.steps);
    assert!(worst(&zsz, &Matrix::identity(n)) < 1e-11);
}

#[test]
fn purification_is_the_projector_onto_the_lowest_states() {
    let n = 40;
    let layout = Layout::uniform(n, 6);
    let f = banded(n, 4, 0.0);
    let (vals, vecs) = eigh(&f);
    let count = 13;
    let gap = vals[count] - vals[count - 1];
    let mut want = Matrix::zeros(n);
    for k in 0..count {
        for i in 0..n {
            for j in 0..n {
                want.a[i * n + j] += vecs.get(i, k) * vecs.get(j, k);
            }
        }
    }
    let (p, it) = purify::sp2(&Sparse::from_dense(&f, &layout, 0.0), count as f64, 0.0, 200);
    let got = p.to_dense();
    println!("  13 of 40 states, gap {gap:.3}: {} steps, projector off by {:.1e}, idempotency {:.1e}", it.steps, worst(&got, &want), it.residual);
    assert!(worst(&got, &want) < 1e-9);
    assert!((p.trace() - count as f64).abs() < 1e-9);
}

fn even_tempered(centre: [f64; 3], l: usize, first: f64, ratio: f64, count: usize) -> Vec<Shell> {
    (0..count).map(|k| Shell::primitive(centre, l, first * ratio.powi(k as i32))).collect()
}

/// The water molecule of `tests/electrons.rs`, whose PBE energy PySCF gives as
/// -75.81621481 hartree in the same basis.
fn water() -> Problem {
    let o = [0.0, 0.0, 0.0];
    let h1 = [0.0, 1.43, 1.1];
    let h2 = [0.0, -1.43, 1.1];
    let mut sh = even_tempered(o, 0, 0.1, 3.0, 8);
    sh.extend(even_tempered(o, 1, 0.15, 3.0, 4));
    sh.push(Shell::primitive(o, 2, 0.8));
    for c in [h1, h2] {
        sh.extend(even_tempered(c, 0, 0.06, 3.0, 5));
        sh.push(Shell::primitive(c, 1, 0.7));
    }
    Problem {
        basis: Basis::new(sh),
        nuclei: vec![(8.0, o), (1.0, h1), (1.0, h2)],
        sizes: vec![1.0, 0.6, 0.6],
        alpha: 5.0,
        beta: 5.0,
        functional: Functional::Pbe,
        radial: 70,
        theta: 16,
        auxiliary: None,
        prune: false,
        guess: None,
        nonlocal: None,
        relativistic: false,
    }
}

/// The same answer as the dense solver, with no eigensolver: the energy to
/// the tolerance both converge to, against PySCF as well, and the densities.
#[test]
fn water_by_purification_is_water_by_diagonalisation() {
    let p = water();
    let dense = solve(&p, 100, 1e-10);
    let (lin, rep) = linear_solve(&p, 100, 1e-10, &Settings { filter: 0.0, ..Settings::default() });
    println!(
        "  water, PBE: dense {:.10} in {} iterations, linear {:.10} in {} ({:.1e} apart; PySCF -75.81621481); inverse square root {} steps, last purification {} steps",
        dense.energy,
        dense.iterations,
        lin.energy,
        lin.iterations,
        (lin.energy - dense.energy).abs(),
        rep.inverse_sqrt.steps,
        rep.purified[0].steps
    );
    assert!(lin.converged);
    assert!((lin.energy - dense.energy).abs() < 1e-8);
    assert!((lin.energy + 75.81621481).abs() < 1e-6);
    assert!(worst(&lin.density_alpha, &dense.density_alpha) < 1e-5, "{}", worst(&lin.density_alpha, &dense.density_alpha));
    assert!(worst(&lin.weighted_alpha, &dense.weighted_alpha) < 1e-5, "{}", worst(&lin.weighted_alpha, &dense.weighted_alpha));
}

/// A run cut off and resumed from its breakpoint is the uninterrupted run, bit
/// for bit. The test can fail: a resume that loses the DIIS history (what a
/// save of the densities alone would give) is shown to come out different.
#[test]
fn a_resumed_solve_is_the_uninterrupted_solve() {
    let p = water();
    let dir = std::env::temp_dir().join(format!("phys-linear-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("water.breakpoint");
    let _ = std::fs::remove_file(&path);
    let plain = Settings { filter: 0.0, ..Settings::default() };
    let (whole, _) = linear_solve(&p, 100, 1e-10, &plain);
    let saving = Settings { filter: 0.0, breakpoint: Some(path.clone()), save_every: 0.0, ..Settings::default() };
    let (cut, _) = linear_solve(&p, 4, 1e-10, &saving);
    assert!(!cut.converged, "the cut-off run should not have finished");
    let (resumed, rep) = linear_solve(&p, 100, 1e-10, &saving);
    println!("  whole {:.12} in {}; resumed from iteration {:?}, {:.12} in {}", whole.energy, whole.iterations, rep.resumed_from, resumed.energy, resumed.iterations);
    assert_eq!(rep.resumed_from.map(|k| k >= 4), Some(true));
    assert_eq!(resumed.energy.to_bits(), whole.energy.to_bits());
    assert_eq!(resumed.iterations, whole.iterations);
    assert_eq!(resumed.density_alpha, whole.density_alpha);
    // What the last save resumes to is converged at its first visit, and has
    // made no density of its own: its energy-weighted one, which the forces
    // read, must be the answer's and not the bare nuclei's.
    let (again, rep) = linear_solve(&p, 100, 1e-10, &saving);
    assert_eq!(Some(again.iterations - 1), rep.resumed_from, "converged at its first visit");
    println!("  resumed at the end: energy-weighted density {:.1e} from the uninterrupted one", worst(&again.weighted_alpha, &whole.weighted_alpha));
    assert!(worst(&again.weighted_alpha, &whole.weighted_alpha) < 1e-5);

    // Without its history the same save resumes to a different path.
    let _ = std::fs::remove_file(&path);
    let _ = linear_solve(&p, 4, 1e-10, &saving);
    let key = breakpoint_key(&p, &saving);
    let mut st = checkpoint::load(&path, &key).expect("a save");
    st.history.clear();
    checkpoint::save(&path, &key, &st).unwrap();
    let (amnesic, _) = linear_solve(&p, 100, 1e-10, &saving);
    // The energy is variational, so two paths to the same fixed point agree in
    // it below one unit in the last place; the density is first order and
    // shows the difference.
    println!("  resumed without the DIIS history: {:.12} in {}, density {:.1e} from the uninterrupted one", amnesic.energy, amnesic.iterations, worst(&amnesic.density_alpha, &whole.density_alpha));
    assert!(amnesic.density_alpha != whole.density_alpha);

    // A save is never read into another problem.
    let mut other = water();
    other.nuclei[1].1[2] += 0.01;
    assert!(checkpoint::load(&path, &breakpoint_key(&other, &saving)).is_none());
    // Nor into the same problem solved another way.
    assert!(checkpoint::load(&path, &breakpoint_key(&p, &Settings { purifier: Purifier::Trs4, ..saving.clone() })).is_none());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Norm screening skips block products too small to matter and keeps the error
/// within the filter: on a matrix that decays away from its diagonal, most
/// blocks of the product are never formed, and what is left out of any block
/// is bounded by the filter (skipped products at most `filter` in norm, dropped
/// result blocks at most `filter` in their largest element).
#[test]
fn screening_drops_work_and_keeps_the_error_within_the_filter() {
    let n = 600;
    let layout = Layout::uniform(n, 20);
    let mut m = banded(n, 9, 2.0);
    for i in 0..n {
        for j in 0..n {
            let d = (i as f64 - j as f64).abs();
            m.a[i * n + j] *= (-d / 6.0).exp();
        }
    }
    let filter = 1e-8;
    let s = Sparse::from_dense(&m, &layout, filter);
    let p = s.mul(&s, filter);
    let exact = m.mul(&m);
    let err = worst(&p.to_dense(), &exact);
    println!("  600x600 in 20-blocks, filter {filter:e}: stored {:.3} of the product's blocks, largest error {err:.1e}", p.fill());
    assert!(p.fill() < 0.5, "screening dropped too little to be tested: {}", p.fill());
    assert!(err <= 2.0 * filter, "{err}");
}

/// Recursive inverse factorisation gives a true inverse factor, `Z^T S Z = I`,
/// on an overlap-like matrix of 12 blocks (four levels of recursion).
#[test]
fn the_recursive_inverse_factor_whitens_the_overlap() {
    let n = 60;
    let layout = Layout::uniform(n, 5);
    let s = banded(n, 11, 1.6);
    let ss = Sparse::from_dense(&s, &layout, 0.0);
    let (z, it) = inverse::factor(&ss, Product::Filter(0.0), 100);
    let ztsz = z.transpose().mul(&ss, 0.0).mul(&z, 0.0).to_dense();
    println!("  Z^T S Z against I: {:.1e}; {} levels, {} products", worst(&ztsz, &Matrix::identity(n)), it.steps, it.products);
    assert!(worst(&ztsz, &Matrix::identity(n)) < 1e-11);
}

/// The error-controlled product keeps its promise: the whole product within
/// `tau` in Frobenius norm, while leaving work out (else the test proves
/// nothing).
#[test]
fn a_bounded_product_is_within_its_bound() {
    let n = 600;
    let layout = Layout::uniform(n, 20);
    let mut m = banded(n, 9, 2.0);
    for i in 0..n {
        for j in 0..n {
            m.a[i * n + j] *= (-(i as f64 - j as f64).abs() / 6.0).exp();
        }
    }
    let s = Sparse::from_dense(&m, &layout, 0.0);
    let exact = m.mul(&m);
    for tau in [1e-4, 1e-6, 1e-8] {
        let p = s.mul_bounded(&s, tau);
        let err = p.to_dense().a.iter().zip(&exact.a).map(|(x, y)| (x - y) * (x - y)).sum::<f64>().sqrt();
        let filtered = s.mul(&s, tau);
        let ferr = filtered.to_dense().a.iter().zip(&exact.a).map(|(x, y)| (x - y) * (x - y)).sum::<f64>().sqrt();
        println!("  tau {tau:e}: bounded keeps {:.3} of the blocks with error {err:.2e}; filtered at the same number keeps {:.3} with error {ferr:.2e}", p.fill(), filtered.fill());
        assert!(err <= tau, "{err} > {tau}");
        assert!(p.fill() < 0.6);
    }
}

/// The density rebuilt from its projector's factor (`Settings::clean_density`)
/// solves the same problem, and what it leaves is a projector of the electron
/// count in the overlap to rounding, with `W = D F D`'s own identity
/// `D S W = W` kept: what the forces rest on.
#[test]
fn a_density_from_its_factor_is_the_same_density_and_a_cleaner_one() {
    // Closely spaced exponents: a basis as nearly dependent as the solver takes.
    let mut p = water();
    let mut sh = p.basis.shells.clone();
    sh.extend(even_tempered(p.nuclei[0].1, 0, 0.13, 2.05, 9));
    p.basis = Basis::new(sh);
    let (plain, rep) = linear_solve(&p, 60, 1e-9, &Settings { clean_density: false, ..Settings::default() });
    let (clean, _) = linear_solve(&p, 60, 1e-9, &Settings { clean_density: true, ..Settings::default() });
    println!("energies direct {:.13} ({} steps), clean {:.13} ({})", plain.energy, plain.iterations, clean.energy, clean.iterations);
    assert!(plain.converged && clean.converged);
    // The direct route's own round-off is what separates them: summing the same
    // products fused instead of with a separate addition moved its energy by
    // 1.2e-9 and the clean one's by 1.2e-10.
    assert!((plain.energy - clean.energy).abs() < 3e-9, "{} against {}", plain.energy, clean.energy);
    let (s, _, _) = phys::electrons::integrals::one_electron(&p.basis, &p.nuclei);
    let dp = plain.density_alpha.mul(&s);
    println!("whitening {:.1e}; direct: DSD - D {:.1e}, DSW - W {:.1e}", rep.whitening, worst(&dp.mul(&plain.density_alpha), &plain.density_alpha), worst(&dp.mul(&plain.weighted_alpha), &plain.weighted_alpha));
    let ds = clean.density_alpha.mul(&s);
    let electrons: f64 = (0..s.n).map(|i| ds.a[i * s.n + i]).sum();
    let (idem, weighted) = (worst(&ds.mul(&clean.density_alpha), &clean.density_alpha), worst(&ds.mul(&clean.weighted_alpha), &clean.weighted_alpha));
    println!("energy off {:.1e}, electrons off {:.1e}, DSD - D {idem:.1e}, DSW - W {weighted:.1e}", plain.energy - clean.energy, electrons - p.alpha);
    // Measured 1.1e-11 and 1.7e-10; the direct route's are 3.2e-9 and 3.2e-8.
    assert!((electrons - p.alpha).abs() < 1e-11);
    assert!(idem < 1e-10 && weighted < 1.5e-9);
}

/// A basis the other inverse factors refuse solves with its redundant
/// directions left out (`Inverse::WithoutRedundant`), to the dense solver's
/// energy: it leaves out the same directions by the same rule. And where
/// nothing is redundant it is the Newton-Schulz solve.
#[test]
fn a_redundant_basis_solves_with_the_redundant_directions_left_out() {
    let at = |inverse| Settings { inverse, ..Settings::default() };
    let p = water();
    let (plain, _) = linear_solve(&p, 60, 1e-9, &at(Inverse::NewtonSchulz));
    let (same, _) = linear_solve(&p, 60, 1e-9, &at(Inverse::WithoutRedundant(1e-8)));
    println!("nothing redundant: {:.1e} apart, {} of {} kept, smallest {:.1e}", same.energy - plain.energy, same.kept, p.basis.size, same.smallest_overlap);
    assert_eq!(same.kept, p.basis.size);
    assert!((same.energy - plain.energy).abs() < 1e-9);
    // Nine s functions crowded among the oxygen's eight.
    let mut q = water();
    let mut sh = q.basis.shells.clone();
    sh.extend(even_tempered(q.nuclei[0].1, 0, 0.13, 1.6, 9));
    q.basis = Basis::new(sh);
    assert!(std::panic::catch_unwind(|| linear_solve(&q, 1, 1e-9, &at(Inverse::NewtonSchulz))).is_err(), "the basis is one the others refuse");
    let dense = solve(&q, 100, 1e-9);
    let (lin, rep) = linear_solve(&q, 100, 1e-9, &at(Inverse::WithoutRedundant(1e-8)));
    println!("redundant: {} of {} kept (dense {}), {:.1e} from the dense energy, whitening {:.1e}", lin.kept, q.basis.size, dense.kept, lin.energy - dense.energy, rep.whitening);
    assert!(lin.converged && lin.kept < q.basis.size);
    assert_eq!(lin.kept, dense.kept);
    assert!((lin.energy - dense.energy).abs() < 1e-8, "{} against {}", lin.energy, dense.energy);
    assert!(worst(&lin.density_alpha.mul(&one_electron(&q.basis, &q.nuclei).0), &dense.density_alpha.mul(&one_electron(&q.basis, &q.nuclei).0)) < 1e-3);
}

/// Iterating on coarse grids with the correction to the full ones
/// (`Settings::coarse`) gives the full grids' answer, in open space, in a box
/// and with an electron unpaired, though the coarse grids alone are 3.5e-3
/// hartree off; and it visits the full grids at most half as often.
#[test]
fn iterating_on_coarse_grids_gives_the_full_grids_answer() {
    use phys::electrons::linear::periodic::Cell;
    use phys::electrons::linear::poisson::PoissonSpec;
    use phys::electrons::linear::{Coarse, CoarseGrid, Periodic};
    let coarse = CoarseGrid { radial: 40, angular: 8, lmax: 6 };
    let cases = [("open space", 5.0, None), ("a box", 5.0, Some(Periodic::new(Cell::cubic(12.0), 1.5))), ("an electron short", 4.0, None)];
    std::thread::scope(|scope| {
        for (name, beta, periodic) in cases {
            scope.spawn(move || {
                let mut p = water();
                (p.beta, p.auxiliary, p.radial, p.theta) = (beta, None, 80, 14);
                let spec = |radial, theta, lmax| PoissonSpec { radial, theta, lmax, matrix_radial: radial, ..PoissonSpec::default() };
                let full = Settings { coarse: Coarse::Never, grid_coulomb: Some(spec(80, 14, 10)), periodic, ..Settings::default() };
                let (a, _) = linear_solve(&p, 60, 1e-9, &full);
                let (b, _) = linear_solve(&p, 60, 1e-9, &Settings { coarse: Coarse::At(coarse), ..full.clone() });
                let mut q = p.clone();
                (q.radial, q.theta) = (coarse.radial, coarse.angular);
                let (c, _) = linear_solve(&q, 60, 1e-9, &Settings { grid_coulomb: Some(spec(coarse.radial, coarse.angular, coarse.lmax)), ..full });
                println!("  {name}: coarse {:.1e} off by itself, {:.1e} corrected, density {:.1e}; {} visits to the full grids against {}", c.energy - a.energy, b.energy - a.energy, worst(&a.density_alpha, &b.density_alpha), b.iterations, a.iterations);
                assert!(a.converged && b.converged);
                assert!((c.energy - a.energy).abs() > 1e-5);
                assert!((b.energy - a.energy).abs() < 1e-8);
                assert!(2 * b.iterations <= a.iterations);
                // A tolerance the first visit misses by a factor of two while its
                // commutator passes: only the predicted change says to go on.
                if name == "open space" {
                    let (first, commutator) = b.history[0];
                    let loose = 0.5 * (first - a.energy).abs();
                    assert!(commutator < loose.sqrt(), "{commutator:.1e} against {loose:.1e}");
                    let (d, _) = linear_solve(&p, 60, loose, &Settings { coarse: Coarse::At(coarse), grid_coulomb: Some(spec(80, 14, 10)), periodic, ..Settings::default() });
                    println!("  to {loose:.1e}: {:.1e} off after {} visits", d.energy - a.energy, d.iterations);
                    assert!(d.converged && (d.energy - a.energy).abs() < loose);
                }
            });
        }
    });
}

/// Starting from the molecules (`Settings::start`) is the same answer in fewer
/// steps, and in fewer again where each one's field follows its own electrons
/// (`Settings::answering`); ending where the coarse steps settle
/// (`Settings::finish`) is it to the tolerance.
#[test]
fn starting_from_the_molecules_is_the_same_answer_sooner() {
    use phys::electrons::linear::periodic::Cell;
    use phys::electrons::linear::poisson::PoissonSpec;
    use phys::electrons::linear::{Coarse, CoarseGrid, Finish, Periodic, Start};
    let mut p = water();
    let by = [5.2, 0.6, 0.4];
    let moved = |x: [f64; 3]| [x[0] + by[0], x[1] + by[1], x[2] + by[2]];
    let mut shells = p.basis.shells.clone();
    shells.extend(p.basis.shells.iter().map(|s| Shell { centre: moved(s.centre), ..s.clone() }));
    p.basis = Basis::new(shells);
    p.nuclei.extend(p.nuclei.clone().into_iter().map(|(z, x)| (z, moved(x))));
    p.sizes.extend(p.sizes.clone());
    (p.alpha, p.beta, p.radial, p.theta) = (10.0, 10.0, 80, 14);
    let settings = Settings {
        coarse: Coarse::At(CoarseGrid { radial: 40, angular: 8, lmax: 6 }),
        grid_coulomb: Some(PoissonSpec { radial: 80, theta: 14, lmax: 10, matrix_radial: 80, ..PoissonSpec::default() }),
        periodic: Some(Periodic::new(Cell::cubic(11.0), 1.5)),
        ..Settings::default()
    };
    let solved = |start, answering, finish, tolerance| linear_solve(&p, 60, tolerance, &Settings { start, answering, finish, ..settings.clone() });
    let (given, molecules, answering, settled) = std::thread::scope(|scope| {
        let a = scope.spawn(|| solved(Start::Given, 0, Finish::Visited, 1e-9));
        let b = scope.spawn(|| solved(Start::Molecules, 0, Finish::Visited, 1e-9));
        let d = scope.spawn(|| solved(Start::Molecules, usize::MAX, Finish::Visited, 1e-9));
        let c = scope.spawn(|| solved(Start::Molecules, 0, Finish::Settled, 1e-4));
        (a.join().expect("solved"), b.join().expect("solved"), d.join().expect("solved"), c.join().expect("solved"))
    });
    for (name, (s, r)) in [("given", &given), ("molecules", &molecules), ("answering", &answering), ("settled", &settled)] {
        println!("  {name}: {:.10} in {} visits and {} coarse steps, density {:.1e} off", s.energy, s.iterations, r.coarse_steps, worst(&s.density_alpha, &given.0.density_alpha));
        assert!(s.converged);
    }
    assert!((given.0.energy - molecules.0.energy).abs() < 1e-8 && (given.0.energy - answering.0.energy).abs() < 1e-8);
    assert!(answering.1.coarse_steps < molecules.1.coarse_steps);
    // To 1e-4 the first visit is the last, with 4.2e-6 left: what the coarse steps say
    // of it has to be in the energy, which is then 1.2e-6 off. Before the coarse steps had
    // the nuclei on their own grid (`runs/e8f/hogg/children/t20.md`) 1.6e-5 was left and
    // the answer as far off, so the bound is that visit's tenth still and not this one's.
    let (first, _) = settled.0.history[0];
    assert!(settled.0.iterations == 1 && first - given.0.energy > 3e-6, "{:.1e}", first - given.0.energy);
    assert!((given.0.energy - settled.0.energy).abs() < 1.6e-6);
    // Its density is the coarse steps' own, and they go on until it is one: not
    // only until the energy stands still, which left four CO2's forces 1.9e-4 off.
    assert!(worst(&settled.0.density_alpha, &given.0.density_alpha) < 5e-6);
    assert!(4 * molecules.1.coarse_steps <= 3 * given.1.coarse_steps);
}

/// A solve resumed at its last visit has no step left to make, and its
/// energy-weighted density, which the forces need, is still its own. It was the
/// one of the electrons alone with the nuclei, 6 off in its largest element.
#[test]
fn a_solve_resumed_at_its_end_keeps_its_weighted_density() {
    use phys::electrons::linear::poisson::PoissonSpec;
    use phys::electrons::linear::{Coarse, CoarseGrid};
    let dir = std::env::temp_dir().join(format!("phys-linear-end-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut p = water();
    (p.auxiliary, p.radial, p.theta) = (None, 80, 14);
    let settings = Settings {
        coarse: Coarse::At(CoarseGrid { radial: 40, angular: 8, lmax: 6 }),
        grid_coulomb: Some(PoissonSpec { radial: 80, theta: 14, lmax: 10, matrix_radial: 80, ..PoissonSpec::default() }),
        breakpoint: Some(dir.join("water.breakpoint")),
        ..Settings::default()
    };
    let (whole, _) = linear_solve(&p, 60, 1e-7, &settings);
    let (again, rep) = linear_solve(&p, 60, 1e-7, &settings);
    println!("  resumed from {:?} of {}: energy {:.1e} off, weighted density {:.1e}", rep.resumed_from, whole.iterations, again.energy - whole.energy, worst(&again.weighted_alpha, &whole.weighted_alpha));
    let _ = std::fs::remove_dir_all(&dir);
    assert!(rep.resumed_from.is_some() && again.converged && (again.energy - whole.energy).abs() < 1e-7);
    assert!(worst(&again.weighted_alpha, &whole.weighted_alpha) < 1e-3, "{:.1e}", worst(&again.weighted_alpha, &whole.weighted_alpha));
}

/// The coarse grid is there without being asked for, of the size measured, and
/// is left out where there is no grid Coulomb or it would not be coarser.
#[test]
fn the_coarse_grid_is_derived_from_the_full_one() {
    use phys::electrons::linear::poisson::PoissonSpec;
    use phys::electrons::linear::CoarseGrid;
    let p = water();
    let grid = Settings { grid_coulomb: Some(PoissonSpec::default()), ..Settings::default() };
    assert_eq!(grid.coarse_grid(&p), Some(CoarseGrid { radial: 50, angular: 10, lmax: 8 }));
    assert_eq!(Settings::default().coarse_grid(&p), None);
    let small = Settings { grid_coulomb: Some(PoissonSpec { radial: 60, ..PoissonSpec::default() }), ..Settings::default() };
    assert_eq!(small.coarse_grid(&p), None);
    let q = Problem { radial: 50, ..water() };
    assert_eq!(grid.coarse_grid(&q), None);
}

/// TRS4 is the same projector as SP2, and both are the exact one; how many
/// products each takes is printed, which is the comparison that matters.
#[test]
fn trs4_and_sp2_find_the_same_projector() {
    let n = 40;
    let layout = Layout::uniform(n, 6);
    let f = banded(n, 4, 0.0);
    let fs = Sparse::from_dense(&f, &layout, 0.0);
    let (a, ia) = purify::sp2(&fs, 13.0, 0.0, 200);
    let (b, ib) = purify::trs4(&fs, 13.0, Product::Filter(0.0), 200);
    println!("  SP2 {} steps, {} products; TRS4 {} steps, {} products; apart {:.1e}", ia.steps, ia.products, ib.steps, ib.products, worst(&a.to_dense(), &b.to_dense()));
    assert!(worst(&a.to_dense(), &b.to_dense()) < 1e-9);
}

/// Every combination of the new options solves water to the dense answer.
#[test]
fn water_by_every_option_is_water_by_diagonalisation() {
    let p = water();
    let dense = solve(&p, 100, 1e-10);
    for (purifier, inv, bound) in [(Purifier::Trs4, Inverse::NewtonSchulz, None), (Purifier::Sp2, Inverse::Recursive, None), (Purifier::Sp2, Inverse::NewtonSchulz, Some(1e-10)), (Purifier::Trs4, Inverse::Recursive, Some(1e-10))] {
        let st = Settings { filter: 0.0, purifier, inverse: inv, bound, ..Settings::default() };
        let (lin, rep) = linear_solve(&p, 100, 1e-10, &st);
        println!("  {purifier:?}, {inv:?}, bound {bound:?}: {:.10} in {} iterations ({:.1e} from dense); inverse factor {} products, last purification {} products", lin.energy, lin.iterations, (lin.energy - dense.energy).abs(), rep.inverse_sqrt.products, rep.purified[0].products);
        assert!(lin.converged);
        assert!((lin.energy - dense.energy).abs() < 1e-8);
    }
}

/// The local Coulomb's multipoles: two molecules far apart, the Coulomb matrix
/// with every atom pair exact against the same with the distant pairs by
/// multipoles. They differ only by the quadrupole truncation, which falls as
/// the molecules separate; a sign or factor wrong anywhere in the fourth-order
/// tensors would not.
#[test]
fn distant_atoms_interact_through_their_multipoles() {
    use phys::electrons::linear::coulomb::LocalCoulomb;
    let mk = |sep: f64| {
        let mut sh = Vec::new();
        let mut aux = Vec::new();
        let mut atoms = Vec::new();
        for (k, x) in [0.0, sep].iter().enumerate() {
            let o = [*x, 0.3 * k as f64, -0.2 * k as f64];
            let h = [*x + 1.4, 1.1, 0.0];
            sh.extend(even_tempered(o, 0, 0.2, 3.0, 5));
            sh.extend(even_tempered(o, 1, 0.3, 3.0, 3));
            sh.extend(even_tempered(h, 0, 0.2, 3.0, 3));
            aux.extend(even_tempered(o, 0, 0.4, 2.5, 6));
            aux.extend(even_tempered(o, 1, 0.5, 2.5, 3));
            aux.extend(even_tempered(o, 2, 0.6, 2.5, 2));
            aux.extend(even_tempered(h, 0, 0.4, 2.5, 4));
            aux.extend(even_tempered(h, 1, 0.6, 2.5, 1));
            atoms.extend([o, h]);
        }
        (Basis::new(sh), Basis::new(aux), atoms)
    };
    let mut last = f64::INFINITY;
    for sep in [12.0, 18.0, 27.0] {
        let (basis, aux, atoms) = mk(sep);
        let n = basis.size;
        // A density: a fixed symmetric matrix, positive on the diagonal.
        let mut d = banded(n, 21, 0.3);
        for i in 0..n {
            d.a[i * n + i] = d.a[i * n + i].abs();
        }
        let exact = LocalCoulomb::new(&basis, &aux, &atoms, 0.0, 3.0);
        let multi = LocalCoulomb::new(&basis, &aux, &atoms, 1e-8, 3.0);
        let (je, ee) = exact.build(&d);
        let (jm, em) = multi.build(&d);
        let far = multi.extent().far_pairs;
        let err = worst(&je, &jm);
        println!("  {sep} bohr: {far} atom pairs by multipoles; energy {ee:.10} against {em:.10} ({:.1e}); largest J difference {err:.1e}", (ee - em).abs());
        assert!(far > 0, "nothing was treated by multipoles at {sep} bohr");
        // Below about 1e-12 the difference is rounding in two builds of the
        // same matrix, not truncation: measured 5.7e-14 then 2.8e-14 at 18 and
        // 27 bohr with the Boys series, 5.7e-14 at both with the table. So the
        // error must fall while it is above that floor, and stay under it once
        // it reaches it.
        assert!(err < last || (err < 1e-12 && last < 1e-12), "the multipole error did not fall with distance: {err:.1e} after {last:.1e}");
        // And the truncation is small already at the nearest separation:
        // measured 1.4e-12 at 12 bohr. A quadrupole term a fifth too large
        // still falls with distance (5.7e-6, 7.7e-7, 1.0e-7) and ends under
        // the last bound, so only this catches it.
        assert!(err < 1e-10, "the multipole error is {err:.1e} at {sep} bohr");
        last = err;
    }
    assert!(last < 1e-6, "{last}");
}

/// The multicentre Poisson Coulomb has no fit to be wrong: on the test water it
/// converges to the exact four-index Coulomb as its grid is refined, and the
/// self-consistent energy follows. Its real harmonics are orthonormal on the
/// sphere, which the projection rests on.
#[test]
fn the_grid_coulomb_converges_to_the_exact_coulomb() {
    use phys::electrons::grid::{molecular_pruned, sphere};
    use phys::electrons::linear::poisson::{real_harmonics, GridCoulomb, PoissonSpec};
    use phys::electrons::scf::Repulsion;
    let (pts, ws) = sphere(12);
    let lmax = 6;
    let nlm = (lmax + 1) * (lmax + 1);
    let mut gram = vec![0.0; nlm * nlm];
    for (d, w) in pts.iter().zip(&ws) {
        let y = real_harmonics(lmax, *d);
        for i in 0..nlm {
            for j in 0..nlm {
                gram[i * nlm + j] += w * y[i] * y[j];
            }
        }
    }
    let off = (0..nlm * nlm).map(|k| (gram[k] - if k / nlm == k % nlm { 1.0 } else { 0.0 }).abs()).fold(0.0, f64::max);
    assert!(off < 1e-12, "harmonics not orthonormal: {off}");
    let p = water();
    let s = solve(&p, 100, 1e-10);
    let n = p.basis.size;
    let mut d = s.density_alpha.clone();
    for k in 0..n * n {
        d.a[k] += s.density_beta.a[k];
    }
    let exact = Repulsion::new(&p.basis).coulomb(&d);
    let e_exact = 0.5 * exact.dot(&d);
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let egrid = molecular_pruned(&atoms, p.radial, p.theta, p.prune);
    let mut last = f64::INFINITY;
    for (radial, theta, lmax) in [(70, 12, 8), (150, 20, 16)] {
        let g = GridCoulomb::new(&p.basis, &atoms, egrid.clone(), PoissonSpec { radial, theta, lmax, matrix_radial: 100, skip: 0.0, ..PoissonSpec::default() });
        let (j, e) = g.build(&p.basis, &d);
        let err = (e - e_exact).abs();
        println!("  grid ({radial}, {theta}, {lmax}): E_J {e:.10} against exact {e_exact:.10} ({err:.1e}); largest J difference {:.1e}", worst(&j, &exact));
        assert!(err < last);
        last = err;
    }
    assert!(last < 1e-5, "{last}");
    let (lin, _) = linear_solve(&p, 100, 1e-10, &Settings { filter: 0.0, grid_coulomb: Some(PoissonSpec { radial: 150, theta: 20, lmax: 16, matrix_radial: 100, skip: 0.0, ..PoissonSpec::default() }), ..Settings::default() });
    println!("  self-consistent with the grid Coulomb: {:.10} against {:.10} with exact Coulomb ({:.1e})", lin.energy, s.energy, (lin.energy - s.energy).abs());
    assert!(lin.converged);
    assert!((lin.energy - s.energy).abs() < 1e-5);
}

/// The grid Coulomb's own matrix build holds a few batches' blocks at a time
/// rather than all of them (four waters' were 11 GB), and must still be
/// `vdw::nonlocal_matrix`. Water's grid has more batches than one chunk, so the
/// chunking is crossed. It was bit for bit until each batch's block became one
/// product over its points, which groups the same terms differently; so it is
/// now held to rounding, a few parts in 1e15 of the largest entry, and to
/// exact symmetry. Measured: the two agree to 2.2e-16 of the largest entry,
/// and dropping one batch from the middle of the sum moves them 7.9e-9 apart,
/// which this fails.
#[test]
fn the_potential_matrix_is_the_nonlocal_matrix() {
    use phys::electrons::grid::molecular_pruned;
    use phys::electrons::linear::poisson::potential_matrix;
    use phys::electrons::scf::Batches;
    use phys::electrons::vdw::{nonlocal_matrix, Nonlocal};
    let p = water();
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let grid = molecular_pruned(&atoms, p.radial, p.theta, p.prune);
    let batches = Batches::new(&p.basis, &grid);
    assert!(batches.batches.len() > 64, "only {} batches: the chunking is not crossed", batches.batches.len());
    let v: Vec<f64> = grid.points.iter().map(|x| 1.0 / (1.0 + x[0] * x[0] + 0.5 * x[1] * x[1] + 0.25 * x[2] * x[2]).sqrt()).collect();
    let np = v.len();
    let reference = nonlocal_matrix(&p.basis, &batches, &vec![(0.0, [0.0; 3]); np], &Nonlocal { energy: 0.0, v_n: v.clone(), v_g2: vec![0.0; np] });
    let chunked = potential_matrix(&p.basis, &batches, &v);
    let largest = reference.a.iter().fold(0.0f64, |w, x| w.max(x.abs()));
    let off = worst(&reference, &chunked) / largest;
    println!("  potential matrix against the nonlocal matrix: worst {off:.1e} of the largest entry {largest:.3e}");
    assert!(off < 1e-13, "worst {off:.1e} of the largest entry");
    assert_eq!(chunked.asymmetry(), 0.0);
}

/// The grid Coulomb's screening keeps its promise: with `skip` set, the
/// density on the Poisson grid is within `skip` of the unscreened one at every
/// point, while some work is actually skipped. Measured against a screen that
/// drops too much: dropping while the running total stays under `50 * skip`
/// instead of `skip / 2` fails the density bound. (Its matrix sum is no longer
/// screened; see `PoissonSpec::skip`.)
#[test]
fn the_grid_coulombs_screening_stays_within_its_bounds() {
    use phys::electrons::grid::molecular_pruned;
    use phys::electrons::linear::poisson::{GridCoulomb, PoissonSpec};
    let p = water();
    let s = solve(&p, 100, 1e-10);
    let n = p.basis.size;
    let mut d = s.density_alpha.clone();
    for k in 0..n * n {
        d.a[k] += s.density_beta.a[k];
    }
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let egrid = molecular_pruned(&atoms, p.radial, p.theta, p.prune);
    let spec = |skip: f64| PoissonSpec { radial: 70, theta: 12, lmax: 8, matrix_radial: p.radial, skip, ..PoissonSpec::default() };
    let (full, w0) = GridCoulomb::new(&p.basis, &atoms, egrid.clone(), spec(0.0)).density(&p.basis, &d);
    assert_eq!(w0.fraction(), 1.0);
    for skip in [1e-6, 1e-4] {
        let (rho, w) = GridCoulomb::new(&p.basis, &atoms, egrid.clone(), spec(skip)).density(&p.basis, &d);
        let worst = full.iter().zip(&rho).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        println!("  skip {skip:.0e}: density work kept {:.3}, worst point {worst:.2e}", w.fraction());
        assert!(worst <= skip, "density moved {worst:.2e} at skip {skip:.0e}");
        if skip == 1e-4 {
            assert!(w.fraction() < 1.0, "nothing skipped at {skip:.0e}: {:.3}", w.fraction());
        }
    }
}

fn worst_of(a: &Matrix, b: &Matrix) -> f64 {
    a.a.iter().zip(&b.a).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
}

/// The screened exchange-correlation build keeps its promises: with `skip`
/// zero it is the dense build; with `skip` set, each spin's density is within
/// `skip` of the unscreened one at every point and each gradient component
/// within `2 skip`, and some work is actually skipped. Measured against a screen
/// that drops too much: dropping while the running total stays under
/// `50 * skip` instead of `skip / 2` fails the density bound.
#[test]
fn the_screened_exchange_correlation_stays_within_its_bounds() {
    use phys::electrons::grid::molecular_pruned;
    use phys::electrons::linear::xc::{density_screened, exchange_correlation_screened};
    use phys::electrons::scf::{exchange_correlation, exchange_correlation_reference, Batches};
    let p = water();
    let s = solve(&p, 100, 1e-10);
    let (da, db) = (&s.density_alpha, &s.density_beta);
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let grid = molecular_pruned(&atoms, p.radial, p.theta, p.prune);
    let batches = Batches::new(&p.basis, &grid);
    let f = p.functional;

    // The build both solvers use is the previous one to the last bit: closed
    // and open shell, with and without a gradient.
    let mut db_open = db.clone();
    for x in db_open.a.iter_mut() {
        *x *= 0.9;
    }
    for func in [Functional::Lda, Functional::Pbe, Functional::PbeXLdaC] {
        for (name, dbx) in [("closed", db), ("open", &db_open)] {
            let (er, ar, br) = exchange_correlation_reference(&p.basis, &batches, func, da, dbx);
            let (e, a, b) = exchange_correlation(&p.basis, &batches, func, da, dbx);
            let (es, as_, bs, _) = exchange_correlation_screened(&p.basis, &batches, func, da, dbx, 0.0);
            assert!(e == er && a.a == ar.a && b.a == br.a, "{func:?} {name}: not the reference build to the bit");
            assert!(es == er && as_.a == ar.a && bs.a == br.a, "{func:?} {name}: skip 0 is not the reference build");
        }
    }
    let (e0, a0, _) = exchange_correlation(&p.basis, &batches, f, da, db);

    let full = density_screened(&p.basis, &batches, f, da, db, grid.points.len(), 0.0);
    for skip in [1e-6, 1e-4] {
        let rho = density_screened(&p.basis, &batches, f, da, db, grid.points.len(), skip);
        let (mut worst, mut gworst) = (0.0f64, 0.0f64);
        for (x, y) in full.iter().zip(&rho) {
            for sp in 0..2 {
                worst = worst.max((x[sp].0 - y[sp].0).abs());
                for d in 0..3 {
                    gworst = gworst.max((x[sp].1[d] - y[sp].1[d]).abs());
                }
            }
        }
        let (es, va, _, dw) = exchange_correlation_screened(&p.basis, &batches, f, da, db, skip);
        println!(
            "  skip {skip:.0e}: density worst {worst:.2e}, gradient worst {gworst:.2e}; build kept {:.3} of the density work, energy moved {:.2e}, matrix moved {:.2e}",
            dw.fraction(),
            es - e0,
            worst_of(&a0, &va)
        );
        assert!(worst <= skip, "density moved {worst:.2e} at skip {skip:.0e}");
        assert!(gworst <= 2.0 * skip, "gradient moved {gworst:.2e} at skip {skip:.0e}");
        if skip == 1e-4 {
            assert!(dw.fraction() < 1.0, "nothing skipped at {skip:.0e}");
        }
    }
}

/// A solve with the exchange-correlation screened converges to the unscreened
/// answer, on the engine's own basis for water, whose overlap's smallest
/// eigenvalue is 3e-9. Measured against the defect it was written for:
/// screening each batch's matrix sum too (by Cauchy-Schwarz, within `skip` per
/// element per batch) passed every bound above on the converged density, and
/// the solve diverged at 1e-6 (-76.29 to -22.59 hartree in one step with the
/// grid Coulomb), because a matrix that is no potential's is amplified along
/// the basis's near-null combinations (`linear::xc`). The small basis of
/// `water()` has no such combinations and converged with the defect in place.
#[test]
fn a_solve_with_the_exchange_correlation_screened_converges() {
    use phys::electrons::molecule::Molecule;
    let p = Molecule { z: vec![8, 1, 1], positions: vec![[0.0, 0.0, 0.0], [0.0, 1.43, 1.1], [0.0, -1.43, 1.1]], charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let (exact, _) = linear_solve(&p, 40, 1e-10, &Settings::default());
    assert!(exact.converged);
    for skip in [1e-8, 1e-6] {
        let (s, _) = linear_solve(&p, 40, 1e-10, &Settings { xc_skip: skip, ..Settings::default() });
        println!("  xc_skip {skip:.0e}: {} in {} steps, {:.10} against {:.10}, moved {:.2e}", if s.converged { "converged" } else { "not converged" }, s.iterations, s.energy, exact.energy, s.energy - exact.energy);
        assert!(s.converged, "not converged at {skip:.0e}");
        assert!((s.energy - exact.energy).abs() < 1e3 * skip, "energy moved {:.2e} at {skip:.0e}", s.energy - exact.energy);
    }
}

/// The linear solver's gradient with the grid Coulomb is the derivative of the
/// energy it solves for: on water, against central differences of the solve's
/// own energy (each displaced solve from the undisplaced density), every
/// component of the oxygen's gradient within 2e-5 hartree/bohr, and the net
/// force zero to 1e-8. The Coulomb term is `CoulombGradient::Exact`, the
/// analytic derivative of the grid Coulomb energy with the grids' own motion.
/// Measured: 1.3e-6 here, net force 1e-10; the exact-integral form
/// (`CoulombGradient::Continuous`), which leaves out the grids' motion, is
/// 1.9e-4 off and fails it. On a coarse grid (radial 70, lmax 8) even the
/// term by differences of the energy was 5.7e-5 off, likely because the grid
/// Coulomb's asymmetry leaves the converged density short of stationary; that
/// was not pursued.
#[test]
fn the_grid_coulomb_gradient_is_the_derivative_of_its_energy() {
    use phys::electrons::linear::{gradient, poisson::PoissonSpec, CoulombGradient};
    let p = water();
    let settings = Settings { grid_coulomb: Some(PoissonSpec::default()), ..Settings::default() };
    let (s0, _) = linear_solve(&p, 100, 1e-11, &settings);
    assert!(s0.converged);
    let g = gradient(&p, &s0, &settings, CoulombGradient::Exact);
    let gc = gradient(&p, &s0, &settings, CoulombGradient::Continuous);
    let h = 1e-3;
    let (mut worst, mut worst_c) = (0.0f64, 0.0f64);
    for e in 0..3 {
        let energy = |sign: f64| {
            let mut q = p.clone();
            q.nuclei[0].1[e] += sign * h;
            for sh in q.basis.shells.iter_mut() {
                if sh.centre == p.nuclei[0].1 {
                    sh.centre[e] += sign * h;
                }
            }
            q.guess = Some((s0.density_alpha.clone(), s0.density_beta.clone()));
            let (s, _) = linear_solve(&q, 100, 1e-11, &settings);
            assert!(s.converged);
            s.energy
        };
        let fd = (energy(1.0) - energy(-1.0)) / (2.0 * h);
        println!("  oxygen {e}: exact {:+.8e}, continuous {:+.8e}, finite difference of the energy {fd:+.8e}", g[0][e], gc[0][e]);
        worst = worst.max((g[0][e] - fd).abs());
        worst_c = worst_c.max((gc[0][e] - fd).abs());
    }
    let net: Vec<f64> = (0..3).map(|e| g.iter().map(|x| x[e]).sum::<f64>()).collect();
    println!("  worst {worst:.2e} (continuous {worst_c:.2e}), net force {:.1e} {:.1e} {:.1e}", net[0], net[1], net[2]);
    assert!(worst < 2e-5, "the gradient is {worst:.2e} off the energy's differences");
    assert!(net.iter().all(|x| x.abs() < 1e-8), "net force {net:?}");
}
