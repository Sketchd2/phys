//! The local Coulomb matrix against the full fit's for one density (debugging aid).
use phys::electrons::functional::Functional;
use phys::electrons::linear::coulomb::LocalCoulomb;
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::{solve, Fitted};
use phys::pairs::Snapshot;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let size: usize = args[1].parse().unwrap();
    let snap = Snapshot::load(&args[0], 3);
    let mols = snap.cluster(0, size);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let s = solve(&p, 200, 1e-8);
    let n = p.basis.size;
    let mut d = s.density_alpha.clone();
    for k in 0..n * n {
        d.a[k] += s.density_beta.a[k];
    }
    let (ov, _, _) = phys::electrons::integrals::one_electron(&p.basis, &p.nuclei);
    let full = Fitted::new(&p.basis, p.auxiliary.as_ref().unwrap(), &ov);
    let (jf, ef) = full.coulomb_and_energy(&d);
    let atoms: Vec<[f64; 3]> = p.nuclei.iter().map(|(_, x)| *x).collect();
    let domain: f64 = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(0.0);
    let local = LocalCoulomb::new(&p.basis, p.auxiliary.as_ref().unwrap(), &atoms, 0.0, domain);
    let (jl, el) = local.build(&d);
    println!("domain {domain} bohr");
    let worst = jf.a.iter().zip(&jl.a).fold(0.0f64, |w, (x, y)| w.max((x - y).abs()));
    let big = jf.a.iter().fold(0.0f64, |w, x| w.max(x.abs()));
    let (mut wi, mut wv) = (0, 0.0f64);
    for k in 0..n * n {
        let e = (jf.a[k] - jl.a[k]).abs();
        if e > wv {
            wv = e;
            wi = k;
        }
    }
    let (r, c) = (wi / n, wi % n);
    let shell_of = |f: usize| p.basis.offsets.iter().rposition(|&o| o <= f).unwrap();
    let (sr, sc) = (shell_of(r), shell_of(c));
    let desc = |s: usize| format!("shell {s} l {} exps {:?} at {:?}", p.basis.shells[s].l, p.basis.shells[s].exponents, p.basis.shells[s].centre);
    println!("worst at ({r},{c}): full {:.6} local {:.6}; {} | {}", jf.a[wi], jl.a[wi], desc(sr), desc(sc));
    let mut rows: Vec<(f64, usize)> = (0..n).map(|i| ((0..n).map(|j| (jf.a[i * n + j] - jl.a[i * n + j]).abs()).fold(0.0, f64::max), i)).collect();
    rows.sort_by(|a, b| b.0.total_cmp(&a.0));
    println!("worst rows: {:?}", rows.iter().take(8).map(|(e, i)| format!("{i}:{e:.2e} s{} l{}", shell_of(*i), p.basis.shells[shell_of(*i)].l)).collect::<Vec<_>>());
    println!("{size} waters: full E_J {ef:.8}, local E_J {el:.8} ({:.2e}); J largest {big:.3}, largest difference {worst:.3e}; {:?}", el - ef, local.extent());
}
