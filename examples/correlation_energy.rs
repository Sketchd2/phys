//! A molecule's own correlation energy: MP2 less Hartree-Fock, at the shape its growth
//! relaxed it to, in the basis and with the frozen cores the pair files use.
//!
//! ```sh
//! cargo run --release --example correlation_energy -- runs/e8f/species/water water
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::grow::Resume;
use phys::electrons::hf::{frozen_core, hartree_fock, mp2};
use phys::electrons::molecule::Molecule;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (dir, name) = (&args[0], &args[1]);
    std::env::set_current_dir(dir).unwrap();
    let z = phys::pairs::atoms_of(name);
    let state = Resume::from_text(&std::fs::read_to_string(format!("grow-{name}.state")).unwrap()).unwrap();
    let mol = Molecule { z: z.clone(), positions: state.positions.clone(), charge: 0, unpaired: 0 };
    let p = mol.problem(Functional::Pbe);
    let all: Vec<usize> = (0..z.len()).collect();
    let fc = frozen_core(&z, &all);
    let hf = hartree_fock(&p, 300, 1e-11);
    assert!(hf.converged);
    let c = mp2(&p, &hf, fc).correlation;
    println!("{name}: {} functions, {fc} frozen cores; Hartree-Fock {:.10} hartree, MP2 correlation {:.10} hartree = {:.3} kcal/mol = {:.3} eV", p.basis.size, hf.energy, c, c * 627.509474, c * 27.211386);
}
