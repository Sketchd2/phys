//! The grid Coulomb's gradient term against finite differences of the grid
//! Coulomb energy alone, `E_J = D . J(D) / 2`, at a fixed converged density:
//! no solve is repeated, so what differs is the Coulomb term and nothing else.
//! Three differences for each displaced coordinate:
//!   all      the basis, the Poisson grid and the matrix grid all move with the atom;
//!   e-fixed  the matrix grid stays where it was (the basis and Poisson grid move);
//!   both-fixed  only the basis moves, neither grid does.
//! `GridCoulomb::gradient` is the derivative through the basis alone, so it
//! should match `both-fixed` exactly (to the grid Coulomb's asymmetry), and the
//! gaps to `e-fixed` and `all` are the Poisson grid's and the matrix grid's
//! response.
//!
//! ```sh
//! cargo run --release --example coulomb_fd -- SNAPSHOT WATERS [RADIAL] [STEP]   # ATOMS=0,1
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::grid::molecular_pruned;
use phys::electrons::gradient::function_owners;
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::{poisson::{GridCoulomb, PoissonSpec}, solve as linear_solve, Settings};
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::Problem;
use phys::pairs::Snapshot;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (snapshot, size) = (&args[0], args[1].parse::<usize>().unwrap());
    let radial: usize = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(100);
    let h: f64 = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(1e-3);
    let snap = Snapshot::load(snapshot, 3);
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = snap.cluster(0, size).iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let build = |pos: &[[f64; 3]]| -> Problem { Molecule { z: z.clone(), positions: pos.to_vec(), charge: 0, unpaired: 0 }.problem(Functional::Pbe) };
    let (theta, lmax) = if radial >= 200 { (24, 20) } else if radial >= 150 { (20, 16) } else { (16, 12) };
    let spec = PoissonSpec { radial, theta, lmax, matrix_radial: 100, skip: 0.0, ..PoissonSpec::default() };
    let p0 = build(&positions);
    let (s0, _) = linear_solve(&p0, 200, 1e-11, &Settings { grid_coulomb: Some(spec), ..Settings::default() });
    let mut d = s0.density_alpha.clone();
    for (x, y) in d.a.iter_mut().zip(&s0.density_beta.a) {
        *x += y;
    }
    let atoms_of = |p: &Problem| -> Vec<([f64; 3], f64)> { p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect() };
    let egrid = |p: &Problem| molecular_pruned(&atoms_of(p), spec.matrix_radial, p.theta, p.prune);
    let g0 = GridCoulomb::new(&p0.basis, &atoms_of(&p0), egrid(&p0), spec);
    let analytic = g0.gradient(&p0.basis, &d, &function_owners(&p0.basis, &p0.nuclei), positions.len());
    let t = std::time::Instant::now();
    let exact = g0.gradient_exact(&p0.basis, &d, &function_owners(&p0.basis, &p0.nuclei));
    println!("  gradient_exact took {:.1} s", t.elapsed().as_secs_f64());
    let e_j = |g: &GridCoulomb, p: &Problem, d: &Matrix| g.build(&p.basis, d).1;
    println!("{size} waters, grid Coulomb radial {radial}, E_J {:.10}, step {h}", e_j(&g0, &p0, &d));
    println!("  atom dir   continuous     all            e-fixed        both-fixed     | cont-bothfixed  Poisson-grid part  matrix-grid part | exact          exact-all");
    let atoms: Vec<usize> = std::env::var("ATOMS").ok().map(|v| v.split(',').filter_map(|x| x.parse().ok()).collect()).unwrap_or_else(|| (0..positions.len()).collect());
    let mut net = [[0.0f64; 3]; 3];
    for &a in &atoms {
        for e in 0..3 {
            let mut fd = [0.0; 3];
            for (sign, w) in [(1.0, 1.0), (-1.0, -1.0)] {
                let mut pos = positions.clone();
                pos[a][e] += sign * h;
                let p = build(&pos);
                // all: every grid at the moved geometry.
                let all = e_j(&GridCoulomb::new(&p.basis, &atoms_of(&p), egrid(&p), spec), &p, &d);
                // e-fixed: the Poisson grid moves with the atoms, the matrix grid does not.
                let efix = e_j(&GridCoulomb::new(&p.basis, &atoms_of(&p), egrid(&p0), spec), &p, &d);
                // both-fixed: the operator built at the old geometry, used with the moved basis.
                let both = e_j(&g0, &p, &d);
                for (k, x) in [all, efix, both].into_iter().enumerate() {
                    fd[k] += w * x / (2.0 * h);
                }
            }
            for k in 0..3 {
                net[k][e] += fd[k];
            }
            println!("  {a} {}  {:+.6e}  {:+.6e}  {:+.6e}  {:+.6e} | {:+.2e}  {:+.2e}  {:+.2e} | {:+.6e}  {:+.2e}", ["x", "y", "z"][e], analytic[a][e], fd[0], fd[1], fd[2], analytic[a][e] - fd[2], fd[1] - fd[2], fd[0] - fd[1], exact[a][e], exact[a][e] - fd[0]);
        }
    }
    if atoms.len() == positions.len() {
        println!("  net: all {:+.1e} {:+.1e} {:+.1e}; e-fixed {:+.1e} {:+.1e} {:+.1e}; both-fixed {:+.1e} {:+.1e} {:+.1e}", net[0][0], net[0][1], net[0][2], net[1][0], net[1][1], net[1][2], net[2][0], net[2][1], net[2][2]);
    }
}
