//! How little an atom's inner orbitals change between atoms: what holding them as in the free atom would
//! leave out (`runs/e8f/heavy/solver.md`, the frozen core).
//!
//! ```sh
//! cargo run --profile fast --example heavy_core -- Z TOLERANCE CUT INNER UNPAIRED DISTANCE
//! ```
//! `INNER` is how many orbitals of s, p, d are held, `3,2,0` for copper's 1s 2s 3s 2p 3p. For the atom
//! and for two of them `DISTANCE` angstrom apart, each inner orbital `a` of the free atom, which is one of
//! the basis's own functions: `<a|1 - P|a>`, the part of it outside what is occupied, the mean of
//! its components and spins; its level there; and the sum over them all of that part times the level's depth, which
//! is what holding them costs to second order, up to where above zero the rest of them lies.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::{overlap_kinetic, Cell};
use phys::electrons::molecule::{use_basis, Molecule};
use phys::electrons::scf;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (z, tol, cut) = (a[0].parse::<u32>().unwrap(), a[1].parse::<f64>().unwrap(), a[2].parse::<f64>().unwrap());
    let inner: Vec<usize> = a[3].split(',').map(|x| x.parse().unwrap()).collect();
    let (unpaired, apart) = (a[4].parse::<u32>().unwrap(), a[5].parse::<f64>().unwrap() / 0.529177210903);
    let own = common::basis_of(z, tol);
    use_basis(own.clone(), Functional::Pbe);
    let mut costs = Vec::new();
    for (name, positions, unpaired) in [("atom", vec![[0.0; 3]], own.unpaired), ("two", vec![[0.0; 3], [0.0, 0.0, apart]], unpaired)] {
        let atoms = positions.len();
        let mut p = Molecule { z: vec![z; atoms], positions, charge: 0, unpaired }.problem_with(Functional::Pbe, None);
        p.without_primitives_below(cut);
        (p.radial, p.theta) = (100, 16);
        let s = scf::solve(&p, 80, 1e-9);
        let over = overlap_kinetic(&p.basis, &Cell::cubic(1e3)).0;
        let n = over.n;
        let mut cost = 0.0;
        let mut seen = [0usize; 8];
        println!("{name}: energy {:.6}, settled {}", s.energy, s.converged);
        // The first shells are the first atom's contracted orbitals, in order.
        for (k, (l, _)) in own.contracted.iter().enumerate() {
            seen[*l] += 1;
            if seen[*l] > inner.get(*l).copied().unwrap_or(0) {
                continue;
            }
            let (mut out, mut level, mut count) = (0.0, 0.0, 0.0);
            for m in 0..2 * l + 1 {
                // p functions as they are; a d shell's Cartesian six would want their combinations.
                assert!(*l < 2, "s and p");
                let row = &over.a[(p.basis.offsets[k] + m) * n..(p.basis.offsets[k] + m + 1) * n];
                for (d, w) in [(&s.density_alpha, &s.weighted_alpha), (&s.density_beta, &s.weighted_beta)] {
                    let of = |x: &phys::electrons::linalg::Matrix| (0..n).map(|i| row[i] * (0..n).map(|j| x.a[i * n + j] * row[j]).sum::<f64>()).sum::<f64>();
                    let inside = of(d);
                    (out, level, count) = (out + 1.0 - inside, level + of(w) / inside, count + 1.0);
                }
            }
            cost += out * -level / count;
            println!("  {}{}: outside {:.3e}, level {:.4}", seen[*l] + l, ["s", "p"][*l], out / count, level / count);
        }
        println!("  part outside times depth, an atom: {cost:.6} hartree");
        costs.push(cost);
    }
    println!("{z}: two atoms' less one's, an atom: {:.6} hartree", costs[1] - costs[0]);
}
