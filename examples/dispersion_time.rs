//! The non-local correlation's time and answer in a box, part by part, from a
//! stored density (`runs/e8f/hogg/children/dispersion.md`).
//!
//! ```sh
//! cargo run --release --example dispersion_time -- BOXES.txt ID DIR solve      # a density for it, once
//! cargo run --release --example dispersion_time -- BOXES.txt ID DIR reference  # every row summed directly, once
//! PHYS_PROFILE=1 cargo run --release --example dispersion_time -- BOXES.txt ID DIR visit|forces
//! ```
//! `solve` is PBE on small grids: a density of the right shape and not the last
//! digit. `reference` keeps the energy, what each point's potential is made of, and
//! the forces; the other two time one visit or the forces and compare.
use phys::electrons::functional::Functional;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_vdw::BoxNonlocalGrid;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::vdw_far::FarSpec;
use phys::electrons::linear::{solve, Inverse, Periodic, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::vdw::{density_and_gradient_on, kernel_table, own, NonlocalSpec};

fn numbers(path: &str) -> Vec<f64> {
    std::fs::read(path).expect("a file of numbers").chunks(8).map(|b| f64::from_le_bytes(b.try_into().expect("eight bytes"))).collect()
}

fn store(path: &str, x: impl Iterator<Item = f64>) {
    std::fs::write(path, x.flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).expect("it can be stored");
}

pub fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the arrangements");
    let mut lines = text.lines().skip_while(|l| l.split_whitespace().nth(1) != Some(a[1].as_str()));
    let h: Vec<&str> = lines.next().expect("that arrangement").split_whitespace().collect();
    let (edge, count) = (h[2].parse::<f64>().expect("an edge"), h[3].parse::<usize>().expect("a count"));
    let atoms: Vec<Vec<f64>> = lines.take(count).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
    let mut p = Molecule { z: atoms.iter().map(|x| x[0] as u32).collect(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let (cell, m) = (Cell::cubic(edge), p.basis.size);
    let file = |kind: &str| format!("{}/{}.{kind}", a[2], a[1]);
    if a[3] == "solve" {
        (p.radial, p.theta) = (50, 10);
        let spec = PoissonSpec { radial: 50, theta: 10, lmax: 8, matrix_radial: 50, ..PoissonSpec::default() };
        let settings = Settings { inverse: Inverse::WithoutRedundant(1e-8), grid_coulomb: Some(spec), periodic: Some(Periodic::new(cell, 1.5)), ..Settings::default() };
        let (s, _) = solve(&p, 40, 1e-5, &settings);
        println!("{} {:.8} in {} visits", a[1], s.energy, s.iterations);
        store(&file("density"), s.density_alpha.a.iter().zip(&s.density_beta.a).map(|(x, y)| x + y));
        return;
    }
    let d = Matrix { n: m, a: numbers(&file("density")) };
    // GRID=radial,angular for another grid than the solver's.
    let mut spec = NonlocalSpec::smooth(-1.887);
    if let Ok(g) = std::env::var("GRID") {
        let g: Vec<usize> = g.split(',').map(|x| x.parse().expect("a count")).collect();
        (spec.radial, spec.theta) = (g[0], g[1]);
    }
    // FAR=1 for the far part through the reciprocal lattice, or FAR=from,to,nodes,k,window,finer,cutoff.
    if let Ok(f) = std::env::var("FAR") {
        let x: Vec<f64> = f.split(',').map(|x| x.parse().expect("a number")).collect();
        spec.far = Some(match x[..] {
            [from, to, nodes, k_max, window, finer, cutoff] => FarSpec { from, to, nodes: nodes as usize, k_max, window: window as usize, finer, cutoff, ..FarSpec::default() },
            _ => FarSpec::default(),
        });
    }
    let nuclei: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    kernel_table();
    own();
    let clock = std::time::Instant::now();
    let g = BoxNonlocalGrid::new(&p.basis, &cell, &nuclei, &spec);
    println!("{}: edge {edge:.2}, {} functions, {} points; the grid {:.2} s", a[1], m, g.grid.points.len(), clock.elapsed().as_secs_f64());
    let positions: Vec<[f64; 3]> = p.nuclei.iter().map(|(_, x)| *x).collect();
    let owner: Vec<usize> = p.basis.shells.iter().map(|s| positions.iter().position(|q| (0..3).all(|k| (q[k] - s.centre[k]).abs() < 1e-10)).expect("on a nucleus")).collect();
    let clock = std::time::Instant::now();
    match a[3].as_str() {
        "reference" => {
            let dens = density_and_gradient_on(&g.images.basis, &g.batches, &d, g.grid.points.len());
            let f = g.nonlocal(&cell, &spec, &dens, true);
            println!("energy {:.12}; {:.1} s", f.nl.energy, clock.elapsed().as_secs_f64());
            let forces = g.gradient_of(&p.basis, &cell, &positions, &owner, &d, &dens, &f);
            store(&file("rows"), std::iter::once(f.nl.energy).chain(f.nl.v_n).chain(f.nl.v_g2).chain(f.de_dw).chain(f.de_dr.into_iter().flatten()));
            store(&file("forces"), forces.into_iter().flatten());
        }
        "visit" => {
            let (e, v) = g.energy_and_matrix(&cell, &spec, &d);
            println!("energy {e:.12}; one visit {:.2} s; tr(V D) {:.12}", clock.elapsed().as_secs_f64(), v.dot(&d));
            let kept = file("matrix");
            if std::path::Path::new(&kept).exists() {
                let q = numbers(&kept);
                println!("  off the reference: energy {:.2e}, matrix {:.2e}", e - q[0], v.a.iter().zip(&q[1..]).fold(0.0f64, |w, (x, y)| w.max((x - y).abs())));
            }
            // KEEP=1 makes this one the reference.
            if std::env::var_os("KEEP").is_some() {
                store(&kept, std::iter::once(e).chain(v.a));
            }
        }
        "forces" => {
            let f = g.gradient(&p.basis, &cell, &positions, &owner, &spec, &d);
            println!("forces {:.2} s", clock.elapsed().as_secs_f64());
            let q = numbers(&file("forces"));
            println!("  off the reference: {:.2e} at most, of {:.2e}", f.iter().flatten().zip(&q).fold(0.0f64, |w, (x, y)| w.max((x - y).abs())), q.iter().fold(0.0f64, |w, x| w.max(x.abs())));
        }
        what => panic!("no {what}"),
    }
}
