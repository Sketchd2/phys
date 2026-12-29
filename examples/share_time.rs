//! What a point of the grids costs, part by part, on a sample of the batches
//! and one thread: basis functions with and without gradients
//! (`values::over_points`), and the partition's gradient
//! (`periodic::share_gradient`). For work on those alone, without a solve.
//!
//! `cargo run --release --example share_time -- BOXES.txt ID [EVERY]`
use phys::electrons::functional::Functional;
use phys::electrons::grid::{radial, sphere, Grid};
use phys::electrons::linear::periodic::{box_basis, box_batches, extent, grid, share_gradient, Cell};
use phys::electrons::linear::shares::{Partition, Working};
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::parallel_interleaved;
use phys::electrons::values::{over_points, slopes_against};
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the arrangements");
    let every: usize = a.get(2).map_or(40, |x| x.parse().expect("a number"));
    let mut lines = text.lines().skip_while(|l| l.split_whitespace().nth(1) != Some(a[1].as_str()));
    let h: Vec<&str> = lines.next().expect("that arrangement").split_whitespace().collect();
    let (edge, n) = (h[2].parse::<f64>().expect("an edge"), h[3].parse::<usize>().expect("a count"));
    let atoms: Vec<Vec<f64>> = lines.take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
    let mut p = Molecule { z: atoms.iter().map(|x| x[0] as u32).collect(), positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    p.without_primitives_below(0.1);
    let first = p.basis.shells[0].centre;
    for sh in p.basis.shells.iter().filter(|s| s.centre == first) {
        println!("l {} exponents {}", sh.l, sh.exponents.iter().map(|x| format!("{x:.4}")).collect::<Vec<_>>().join(" "));
    }
    let cell = Cell::cubic(edge);
    let sized: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, x), r)| (*x, *r)).collect();
    let positions: Vec<[f64; 3]> = sized.iter().map(|x| cell.wrap(x.0)).collect();
    let spec = PoissonSpec::default();
    let (sph, _) = sphere(spec.theta);
    // The Poisson grid, as `BoxCoulomb::new` lays it down.
    let mut pg = Grid::default();
    let t = Instant::now();
    let shells: Vec<(usize, f64)> = sized.iter().enumerate().flat_map(|(ia, (_, size))| radial(spec.radial, *size).0.into_iter().map(move |r| (ia, r))).collect();
    let shares = Partition::new(&cell, &positions);
    let made = parallel_interleaved(shells.len(), &|it: &mut dyn Iterator<Item = usize>| {
        let mut out = Vec::new();
        let mut w = Working::default();
        for i in it {
            let (ia, r) = shells[i];
            let c = positions[ia];
            for d in &sph {
                let q = [c[0] + r * d[0], c[1] + r * d[1], c[2] + r * d[2]];
                let s = shares.share(ia, q, &mut w);
                if s >= 1e-14 {
                    out.push((i, q, s));
                }
            }
        }
        out
    });
    let mut made: Vec<_> = made.into_iter().flatten().collect();
    made.sort_by_key(|x| x.0);
    for (i, q, s) in made {
        pg.points.push(q);
        pg.weights.push(s);
        pg.raw.push(1.0);
        pg.owner.push(shells[i].0);
    }
    println!("Poisson grid: {} points, shares in {:.1} s", pg.points.len(), t.elapsed().as_secs_f64());
    let eg = grid(&cell, &sized, spec.matrix_radial, p.theta, p.prune);
    let ((lo, hi), (l2, h2)) = (extent(&pg), extent(&eg));
    let bb = box_basis(&p.basis, &cell, std::array::from_fn(|k| lo[k].min(l2[k])), std::array::from_fn(|k| hi[k].max(h2[k])));
    for (name, g) in [("matrix", &eg), ("Poisson", &pg)] {
        let b = box_batches(&bb, g);
        let (mut points, mut shells, mut prims, mut functions, mut done) = (0, 0, 0, 0, 0);
        let mut took = [0.0; 8];
        let mut sum = 0.0;
        let mut of = Vec::new();
        for bi in (0..b.batches.len()).step_by(every) {
            let (pts, _, funcs, list) = &b.batches[bi];
            let list = &list.all();
            let (np, k) = (pts.len(), funcs.len());
            done += 1;
            points += np;
            shells += list.len();
            functions += k;
            prims += list.iter().map(|s| bb.basis.shells[*s].exponents.len()).sum::<usize>();
            let mut f = vec![0.0; k * np];
            let mut d = [vec![0.0; k * np], vec![0.0; k * np], vec![0.0; k * np]];
            let t = Instant::now();
            over_points(&bb.basis, list, b.slots_of(bi), pts, &mut f, None);
            took[0] += t.elapsed().as_secs_f64();
            let [x, y, z] = &mut d;
            let t = Instant::now();
            over_points(&bb.basis, list, b.slots_of(bi), pts, &mut f, Some([x, y, z]));
            took[1] += t.elapsed().as_secs_f64();
            let t = Instant::now();
            let (turned, _) = phys::electrons::values::by_point(&bb.basis, list, b.slots_of(bi), k, pts, false);
            took[6] += t.elapsed().as_secs_f64();
            // The density through a factor of five orbitals a molecule.
            let r = 5 * positions.len() / 3;
            let l: Vec<f64> = (0..r * k).map(|i| (i as f64).sin()).collect();
            let mut a = vec![0.0; r * np];
            let t = Instant::now();
            phys::electrons::linalg::product_nt(&turned, &l, np, r, k, &mut a);
            took[7] += t.elapsed().as_secs_f64();
            std::hint::black_box(&a);
            let mut at = vec![[0.0; 3]; 1];
            let [x, y, z] = &mut d;
            let t = Instant::now();
            slopes_against(&bb.basis, list, b.slots_of(bi), pts, &f, &mut |_, v| at[0][0] += v[0], [x, y, z]);
            took[5] += t.elapsed().as_secs_f64();
            of.extend(pts.iter().zip(b.points_of(bi)).map(|(q, gi)| (*q, g.owner[*gi])));
        }
        let t = Instant::now();
        let mut moved = 0;
        for (q, own) in &of {
            let g = share_gradient(&cell, &positions, *own, *q);
            moved += g.len();
            sum += g.iter().map(|x| x.1[0]).sum::<f64>();
        }
        took[2] = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let shares = Partition::new(&cell, &positions);
        let lists = t.elapsed().as_secs_f64();
        let (mut w, mut to) = (Working::default(), vec![[0.0; 3]; positions.len()]);
        let t = Instant::now();
        let mut whole = 0.0;
        for (q, own) in &of {
            whole += shares.share(*own, *q, &mut w);
        }
        took[3] = t.elapsed().as_secs_f64();
        let t = Instant::now();
        for (q, own) in &of {
            shares.add_gradient(*own, *q, 1.0, &mut w, &mut to);
        }
        took[4] = t.elapsed().as_secs_f64();
        let scale = g.points.len() as f64 / points as f64;
        println!("{name}: {} points in {} batches; a batch {} shells {} primitives {} functions; {:.1} atoms a share", g.points.len(), b.batches.len(), shells / done, prims / done, functions / done, moved as f64 / points as f64);
        println!("  whole grid, thread-seconds: values {:.1}, with gradients {:.1}, share gradients {:.1} ({sum:.3e})\n  by lists (made in {lists:.2} s): shares {:.1}, their gradients {:.1} ({whole:.3e})\n  slopes against a number {:.1}; values by point {:.1}, through a density's factor {:.1}", took[0] * scale, took[1] * scale, took[2] * scale, took[3] * scale, took[4] * scale, took[5] * scale, took[6] * scale, took[7] * scale);
    }
}
