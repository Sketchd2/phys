//! What leaving the most diffuse functions out of the engine's water basis
//! costs: one and two waters cut from a snapshot, each solved by the dense
//! solver in the engine's basis (`Molecule::problem`) and in cut versions of it.
//! A cut at `a` drops every primitive with exponent below `a` from every shell,
//! renormalises what is left of each contraction (`Shell::contracted`), and drops
//! a shell left empty. The auxiliary set is the uncut one in every case, so only
//! the orbital basis changes. Measurement only (owner's request of 2026-12-06):
//! which basis the liquid uses is the owner's decision.
//!
//! Reported per cut: functions, the overlap's smallest eigenvalue, each water's
//! energy and dipole, and the dimer's binding, raw and counterpoise-corrected
//! (each water again in the dimer's whole basis, the partner's nuclei made
//! ghosts of charge zero). Every solve starts from the core Hamiltonian, so the
//! uncut basis is solved the same way as the cut ones.
//!
//! ```sh
//! cargo run --release --example basis_cut -- runs/e8d/ewald/core_B7/bulk-water-298.snap 0 0.02 0.05 0.1
//! cargo run --release --example basis_cut -- s22 0 0.02 0.05 0.1
//! ```
//!
//! `DEDUP=1` also drops every single-primitive shell whose exponent already
//! appears in a contracted shell on the same atom with the same angular
//! momentum, applied after the cut. A test of whether those repeats are what
//! makes the basis nearly dependent (`runs/e8f/hogg/basis-cut.md`).
//!
//! `s22` takes the S22 set's hydrogen-bonded water dimer (the geometry in
//! `tests/zz_mp2.rs`, CCSD(T) binding -5.0203 kcal/mol) instead of the
//! snapshot's nearest pair, which binds weakly.
use phys::electrons::basis::{primitive_norm, Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::integrals::{dipole, one_electron};
use phys::electrons::linalg::eigh;
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::{solve, Problem, Solution};
use phys::pairs::Snapshot;

const HARTREE_KCAL: f64 = 627.509474;
const AU_DEBYE: f64 = 2.541746;

/// `basis` without primitives below `cut`, each contraction renormalised.
fn cut_basis(basis: &Basis, cut: f64) -> Basis {
    let mut shells = Vec::new();
    for sh in &basis.shells {
        let kept: Vec<(f64, f64)> = sh.exponents.iter().zip(&sh.coefficients).filter(|(a, _)| **a >= cut).map(|(a, c)| (*a, c / primitive_norm(*a, sh.l))).collect();
        if kept.is_empty() {
            continue;
        }
        shells.push(Shell::contracted(sh.centre, sh.l, kept.iter().map(|x| x.0).collect(), kept.iter().map(|x| x.1).collect()));
    }
    Basis::new(shells)
}

/// `basis` without the single-primitive shells that repeat an exponent of a
/// contracted shell on the same centre with the same `l`.
fn dedup_basis(basis: &Basis) -> Basis {
    let contracted: Vec<&Shell> = basis.shells.iter().filter(|s| s.exponents.len() > 1).collect();
    let repeats = |sh: &Shell| sh.exponents.len() == 1 && contracted.iter().any(|c| c.centre == sh.centre && c.l == sh.l && c.exponents.iter().any(|a| (a - sh.exponents[0]).abs() <= 1e-12 * a));
    Basis::new(basis.shells.iter().filter(|s| !repeats(s)).cloned().collect())
}

fn cut_problem(mut p: Problem, cut: f64) -> Problem {
    if cut > 0.0 {
        p.basis = cut_basis(&p.basis, cut).cut_by(cut, &std::env::var("PHYS_BASIS_DROP").unwrap_or_default());
    }
    if std::env::var_os("DEDUP").is_some() {
        p.basis = dedup_basis(&p.basis);
    }
    p.guess = None;
    p
}

/// The dipole moment, atomic units, about the origin.
fn moment(p: &Problem, s: &Solution) -> [f64; 3] {
    let d = dipole(&p.basis, [0.0; 3]);
    let mut out = [0.0; 3];
    for k in 0..3 {
        out[k] = -(d[k].dot(&s.density_alpha) + d[k].dot(&s.density_beta)) + p.nuclei.iter().map(|(z, r)| z * r[k]).sum::<f64>();
    }
    out
}

fn smallest_overlap(b: &Basis, p: &Problem) -> f64 {
    let (s, _, _) = one_electron(b, &p.nuclei);
    eigh(&s).0[0]
}

fn water(positions: &[[f64; 3]]) -> Problem {
    let z: Vec<u32> = (0..positions.len() / 3).flat_map(|_| [8u32, 1, 1]).collect();
    Molecule { z, positions: positions.to_vec(), charge: 0, unpaired: 0 }.problem(Functional::Pbe)
}

fn run(p: &Problem) -> Solution {
    let s = solve(p, 200, 1e-10);
    assert!(s.converged, "not converged");
    s
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let cuts: Vec<f64> = args[1..].iter().map(|a| a.parse().unwrap()).collect();
    let pos: Vec<[f64; 3]> = if args[0] == "s22" {
        let a = 1.0 / 0.529177210903;
        [[-1.551007, -0.11452, 0.0], [-1.934259, 0.762503, 0.0], [-0.599677, 0.040712, 0.0], [1.350625, 0.111469, 0.0], [1.680398, -0.373741, -0.758561], [1.680398, -0.373741, 0.758561]].iter().map(|p| [p[0] * a, p[1] * a, p[2] * a]).collect()
    } else {
        let snap = Snapshot::load(&args[0], 3);
        snap.cluster(0, 2).iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect()
    };
    println!("# cut functions(monomer) functions(dimer) smallest_overlap(monomer) smallest_overlap(dimer) E_A E_B E_AB bind_raw_kcal bind_cp_kcal dipole_A_D dipole_B_D kept_dimer");
    for &cut in &cuts {
        let t = std::time::Instant::now();
        let pa = cut_problem(water(&pos[0..3]), cut);
        let pb = cut_problem(water(&pos[3..6]), cut);
        let pab = cut_problem(water(&pos), cut);
        let (sa, sb, sab) = (run(&pa), run(&pb), run(&pab));
        // Counterpoise: each water in the dimer's basis, the partner a ghost.
        let ghost = |keep: std::ops::Range<usize>| {
            let mut g = cut_problem(water(&pos), cut);
            for (i, n) in g.nuclei.iter_mut().enumerate() {
                if !keep.contains(&i) {
                    n.0 = 0.0;
                }
            }
            g.alpha = 5.0;
            g.beta = 5.0;
            g
        };
        let (ga, gb) = (ghost(0..3), ghost(3..6));
        let (sga, sgb) = (run(&ga), run(&gb));
        let raw = (sab.energy - sa.energy - sb.energy) * HARTREE_KCAL;
        let cp = (sab.energy - sga.energy - sgb.energy) * HARTREE_KCAL;
        let norm = |m: [f64; 3]| (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt() * AU_DEBYE;
        println!(
            "{cut} {} {} {:.3e} {:.3e} {:.10} {:.10} {:.10} {:.4} {:.4} {:.4} {:.4} {}   ({:.0} s)",
            pa.basis.size,
            pab.basis.size,
            smallest_overlap(&pa.basis, &pa),
            smallest_overlap(&pab.basis, &pab),
            sa.energy,
            sb.energy,
            sab.energy,
            raw,
            cp,
            norm(moment(&pa, &sa)),
            norm(moment(&pb, &sb)),
            sab.kept,
            t.elapsed().as_secs_f64()
        );
    }
}
