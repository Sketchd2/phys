//! What relativity is worth in molecules, in the solver itself (E10): each solved with it and without, each in its own basis, and the
//! atoms' changes against the whole molecule decoupled at once. `dressed_molecules water|pair|hcl|cl2|copper`.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::dressed::Relativity;
use phys::electrons::functional::Functional;
use phys::electrons::molecule::{use_basis, Molecule};
use phys::electrons::scf::solve;

const KCAL: f64 = 627.5095;
const A: f64 = 1.8897261;

/// Energy without and with; and on the latter's density what relativity adds, by atoms and whole.
fn energy(z: &[u32], positions: &[[f64; 3]], unpaired: u32) -> [f64; 4] {
    let m = Molecule { z: z.to_vec(), positions: positions.iter().map(|x| x.map(|x| x * A)).collect(), charge: 0, unpaired };
    let p = m.problem_of(Functional::Pbe, None, None, true);
    let with = solve(&p, 100, 1e-9);
    let without = solve(&m.problem_of(Functional::Pbe, None, None, false), 100, 1e-9);
    assert!(with.converged && without.converged);
    let r = Relativity::new(&p.basis, &p.nuclei, None);
    let blocks = r.blocks();
    let mut d = with.density_alpha.clone();
    d.a.iter_mut().zip(&with.density_beta.a).for_each(|(x, y)| *x += y);
    [without.energy, with.energy, d.dot(&blocks.matrix(None)), d.dot(&blocks.exact())]
}

fn show(name: &str, parts: &[(f64, [f64; 4])]) {
    let of = |k: usize| parts.iter().map(|(c, x)| c * x[k]).sum::<f64>() * KCAL;
    println!("{name}: without {:.4}, relativity {:+.4}; first order by atom {:+.4}, whole {:+.4} kcal/mol", of(0), of(1) - of(0), of(2), of(3));
}

fn main() {
    let which = std::env::args().nth(1).expect("which");
    let zs: &[u32] = match which.as_str() { "water" | "pair" => &[1, 8], "hcl" => &[1, 17], "cl2" => &[17], _ => &[29] };
    for &z in zs {
        use_basis(common::basis_with(z, 1e-4, true), Functional::Pbe);
        use_basis(common::basis_with(z, 1e-4, false), Functional::Pbe);
    }
    let one = |z: u32, u: u32| energy(&[z], &[[0.0; 3]], u);
    // As `heavy_molecules` has them.
    let water = |x: f64, flip: bool| -> Vec<[f64; 3]> {
        let h = if flip { [[0.5857, 0.7572], [0.5857, -0.7572]] } else { [[0.9572, 0.0], [-0.2400, 0.9266]] };
        vec![[x, 0.0, 0.0], [x + h[0][0], 0.0, h[0][1]], [x + h[1][0], 0.0, h[1][1]]]
    };
    match which.as_str() {
        "water" => show("water taken to three atoms", &[(1.0, one(8, 2)), (2.0, one(1, 1)), (-1.0, energy(&[8, 1, 1], &water(0.0, false), 0))]),
        "pair" => {
            let (x, y) = (energy(&[8, 1, 1], &water(0.0, false), 0), energy(&[8, 1, 1], &water(0.0, true), 0));
            for r in [2.7, 2.9] {
                let both = [water(0.0, false), water(r, true)].concat();
                show(&format!("water pair at {r} A, less two waters"), &[(1.0, energy(&[8, 1, 1, 8, 1, 1], &both, 0)), (-1.0, x), (-1.0, y)]);
            }
        }
        "hcl" => show("HCl taken apart", &[(1.0, one(17, 1)), (1.0, one(1, 1)), (-1.0, energy(&[17, 1], &[[0.0; 3], [1.2746, 0.0, 0.0]], 0))]),
        "cl2" => show("Cl2 taken apart", &[(2.0, one(17, 1)), (-1.0, energy(&[17, 17], &[[0.0; 3], [1.988, 0.0, 0.0]], 0))]),
        _ => show("Cu2 taken apart, from 2.22 A", &[(2.0, one(29, 1)), (-1.0, energy(&[29, 29], &[[0.0; 3], [2.22, 0.0, 0.0]], 0))]),
    }
}
