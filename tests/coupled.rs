//! Coupled clusters (`src/electrons/coupled.rs`): exact for two electrons, additive for molecules far apart, and on a water what
//! another program finds in the same functions.

use phys::electrons::coupled::{coupled, Coupled};
use phys::electrons::functional::Functional;
use phys::electrons::hf::{hartree_fock, mp2};
use phys::electrons::integrals::one_electron;
use phys::electrons::linalg::{eigh, Matrix};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::{Fitted, Problem};

fn problem(z: &[u32], at: &[[f64; 3]], more: impl Fn(u32) -> Vec<(usize, f64)>) -> Problem {
    let extra: Vec<_> = z.iter().map(|z| more(*z)).collect();
    Molecule { z: z.to_vec(), positions: at.to_vec(), charge: 0, unpaired: 0 }.problem_with(Functional::Pbe, Some(&extra))
}

fn few(z: u32) -> Vec<(usize, f64)> {
    if z == 1 { vec![(0, 0.15), (1, 0.7)] } else { vec![(0, 0.25), (1, 0.2), (2, 0.9)] }
}

fn found(p: &Problem, frozen: usize) -> (f64, Coupled) {
    let hf = hartree_fock(p, 100, 1e-11);
    assert!(hf.converged);
    let c = coupled(p, &hf, frozen, 1e-9);
    assert!(c.converged);
    assert!((c.mp2 - mp2(p, &hf, frozen).correlation).abs() < 1e-7, "it starts from MP2");
    (hf.energy, c)
}

/// Two electrons have singles and doubles and nothing else, so CCSD is the exact answer in the functions given: the lowest state
/// of the two electrons' whole matrix, over every product of two orbitals.
#[test]
fn two_electrons_are_solved_exactly() {
    let p = problem(&[1, 1], &[[0.0; 3], [0.0, 0.3, 1.5]], few);
    let (hf_energy, c) = found(&p, 0);
    let hf = hartree_fock(&p, 100, 1e-11);
    let (n, m) = (p.basis.size, hf.m);
    let (s, t, v) = one_electron(&p.basis, &p.nuclei);
    let fit = Fitted::new(&p.basis, p.auxiliary.as_ref().unwrap(), &s);
    let (half, nk) = fit.whitened_half(&hf.c, m, 0, m);
    let orbital = |i: usize, q: usize| hf.c[i * m + q];
    let mut b = vec![0.0; m * m * nk];
    let mut h = vec![0.0; m * m];
    for q in 0..m {
        for r in 0..m {
            for i in 0..n {
                (0..nk).for_each(|k| b[(q * m + r) * nk + k] += half[(q * n + i) * nk + k] * orbital(i, r));
                (0..n).for_each(|j| h[q * m + r] += orbital(i, q) * orbital(j, r) * (t.a[i * n + j] + v.a[i * n + j]));
            }
        }
    }
    let mut all = Matrix::zeros(m * m);
    for (q, r, x, y) in (0..m).flat_map(|q| (0..m).flat_map(move |r| (0..m).flat_map(move |x| (0..m).map(move |y| (q, r, x, y))))) {
        // <q r | x y> = (q x | r y).
        let mut e: f64 = (0..nk).map(|k| b[(q * m + x) * nk + k] * b[(r * m + y) * nk + k]).sum();
        e += if r == y { h[q * m + x] } else { 0.0 } + if q == x { h[r * m + y] } else { 0.0 };
        all.set(q * m + r, x * m + y, e);
    }
    let apart = (0.3f64.powi(2) + 1.5f64.powi(2)).sqrt();
    let exact = eigh(&all).0[0] + 1.0 / apart;
    println!("exact {exact:.9}, CCSD {:.9}, MP2 {:.9}", hf_energy + c.ccsd, hf_energy + c.mp2);
    assert!((hf_energy + c.ccsd - exact).abs() < 2e-7);
    assert!(c.triples.abs() < 1e-10, "two electrons have no triples: {}", c.triples);
}

/// Two molecules out of each other's reach hold what they hold alone, triples too.
#[test]
fn what_is_far_apart_adds_up() {
    let one = [[0.0; 3], [0.0, 0.0, 1.75]];
    let two = [one[0], one[1], [300.0, 0.0, 0.0], [300.0, 0.0, 1.75]];
    let small = |z: u32| if z == 1 { vec![(1, 0.7)] } else { vec![(1, 0.2)] };
    let (_, a) = found(&problem(&[9, 1], &one, small), 1);
    let (_, b) = found(&problem(&[9, 1, 9, 1], &two, small), 2);
    println!("one: {:.8} {:.8}; two: {:.8} {:.8}", a.ccsd, a.triples, b.ccsd, b.triples);
    assert!(a.triples < -1e-4);
    assert!((b.ccsd - 2.0 * a.ccsd).abs() < 3e-7 && (b.triples - 2.0 * a.triples).abs() < 3e-7);
}

/// A water in seventy-eight functions, by PySCF 2.15 with the same functions and the same fitting set (`runs/e8f/hogg/blind/judge.py`):
/// CCSD -0.2323253557, triples -0.0065915326. It leaves out other faint directions, which is the 2e-7.
#[test]
fn a_water_is_what_another_program_finds() {
    let more = |z: u32| {
        let (top, widest): (usize, [f64; 3]) = if z == 1 { (1, [0.04, 0.12, 0.0]) } else { (2, [0.09, 0.07, 0.25]) };
        (0..=top).flat_map(|l| (0..top - l + 1 + usize::from(l < 2)).map(move |k| (l, widest[l] * 2.8f64.powi(k as i32)))).collect::<Vec<_>>()
    };
    let p = problem(&[8, 1, 1], &[[0.0; 3], [1.8, 0.0, 0.0], [-0.45, 1.75, 0.0]], more);
    assert_eq!(p.basis.size, 78);
    let (_, c) = found(&p, 1);
    println!("CCSD {:.10}, triples {:.10}", c.ccsd, c.triples);
    assert!((c.ccsd + 0.2323253557).abs() < 5e-7 && (c.triples + 0.0065915326).abs() < 1e-7);
}

/// Leaving out nothing changes nothing; leaving out what MP2 hardly uses changes little, and less the less is left out.
#[test]
fn few_empty_orbitals_say_what_all_do() {
    use phys::electrons::coupled::trimmed;
    let p = problem(&[8, 1, 1], &[[0.0; 3], [1.81, 0.0, 0.0], [-0.45, 1.75, 0.0]], few);
    let hf = hartree_fock(&p, 100, 1e-11);
    let past = |x: f64| {
        let t = trimmed(&p, &hf, 1, x);
        let c = coupled(&p, &t, 1, 1e-9);
        (t.m, c.ccsd + c.triples - c.mp2)
    };
    let (all, nothing, some, more) = (coupled(&p, &hf, 1, 1e-9), past(-1.0), past(1e-4), past(1e-3));
    let whole = all.ccsd + all.triples - all.mp2;
    println!("whole {whole:.8} of {}; {nothing:?} {some:?} {more:?}", hf.m);
    assert_eq!(nothing.0, hf.m);
    assert!((nothing.1 - whole).abs() < 1e-8);
    assert!(more.0 < some.0 && some.0 < hf.m);
    assert!((some.1 - whole).abs() < 3e-4 && (some.1 - whole).abs() < (more.1 - whole).abs());
}
