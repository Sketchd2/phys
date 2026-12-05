//! Where the local Coulomb's memory goes: each fitted atom pair's functions on
//! each atom and the auxiliary functions its fit kept, at several domains.
use phys::electrons::functional::Functional;
use phys::electrons::linear::coulomb::LocalCoulomb;
use phys::electrons::molecule::Molecule;
use phys::pairs::Snapshot;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let size: usize = args[1].parse().unwrap();
    let snap = Snapshot::load(&args[0], 3);
    let mols = snap.cluster(0, size);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let p = Molecule { z: z.clone(), positions: positions.clone(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    let aux = p.auxiliary.as_ref().unwrap();
    let names: Vec<String> = z.iter().enumerate().map(|(i, z)| format!("{}{}", if *z == 8 { "O" } else { "H" }, i / 3 + 1)).collect();
    let per_atom: Vec<usize> = (0..positions.len()).map(|a| aux.shells.iter().filter(|s| s.centre == positions[a]).map(|s| s.size()).sum()).collect();
    println!("positions (bohr): {:?}", positions);
    println!("auxiliary functions per atom: {:?}", names.iter().zip(&per_atom).collect::<Vec<_>>());
    let dist = |a: usize, b: usize| (0..3).map(|d| (positions[a][d] - positions[b][d]).powi(2)).sum::<f64>().sqrt();
    for i in 0..positions.len() {
        for j in 0..i {
            print!("{}-{} {:.2}  ", names[i], names[j], dist(i, j));
        }
    }
    println!("(bohr)");
    for dom in args[2..].iter().map(|d| d.parse::<f64>().unwrap()) {
        let l = LocalCoulomb::new(&p.basis, aux, &positions, 0.0, dom);
        let sizes = l.pair_sizes();
        let total: usize = sizes.iter().map(|(a, b, k)| a * b * k).sum();
        println!("domain {dom}: {} pairs, {:.1} M doubles of (ab|P)", sizes.len(), total as f64 / 1e6);
        for (a, b, k) in &sizes {
            print!("{}x{}x{}={:.1}M  ", a, b, k, (a * b * k) as f64 / 1e6);
        }
        println!();
    }
}
