//! What building a periodic water box costs at liquid density, stage by stage
//! (`runs/e8f/hogg/box-cost.md`). Measurement only: nothing in `src/` is
//! instrumented, so `BoxCoulomb::new` is timed whole and its stages are
//! re-run separately from outside with the same public functions it calls.
//!
//! ```sh
//! cargo run --release --example box_cost -- SIDE BASIS RADIAL STAGES
//! #   SIDE: waters per edge (2, 3, 4 -> 8, 27, 64 waters, edge SIDE * 203^(1/3) bohr)
//! #   BASIS: small (tests/box_coulomb.rs's water()) | engine (Molecule::problem, PBE)
//! #   RADIAL: the Poisson grid's radial points (100 = PoissonSpec::default(), 200)
//! #   STAGES: comma list of grid, parts, new, nuclear, build, xc, ok, cluster, images, screened, count, forces
//! # CUT=0.05 leaves out primitives with exponents below 0.05 (`Basis::without_below`).
//! # NUCLEAR_WIDTH=0.75 narrows the nuclei's Gaussians; GRID_BELOW=0.3 puts the attraction
//! # between parts of exponent below 0.3 on the grid (`BoxSpec`).
//! ```
//!
//! Waters: oxygens on a simple cubic lattice of spacing `203^(1/3)` = 5.877
//! bohr, offset half a spacing from the cell's corner; each water's shape is
//! `tests/box_coulomb.rs`'s (O-H 1.804 bohr), turned about its oxygen by a
//! uniform random rotation (Shoemake's quaternion) from a fixed xorshift seed.
//! One configuration per process, so the peak memory (VmHWM) is its own.

use phys::electrons::basis::{Basis, Shell};
use phys::electrons::functional::Functional;
use phys::electrons::grid::{molecular_pruned, radial, sphere};
use phys::electrons::linalg::Matrix;
use phys::electrons::linear::box_coulomb::{BoxCoulomb, BoxSpec};
use phys::electrons::linear::periodic::{self, box_basis, box_batches, extent, grid, overlap_kinetic, Cell};
use phys::electrons::linear::poisson::{GridCoulomb, PoissonSpec};
use phys::electrons::linear::xc::exchange_correlation_screened;
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::parallel_interleaved;
use std::time::Instant;

fn peak_gb() -> f64 {
    std::fs::read_to_string("/proc/self/status").ok().and_then(|s| s.lines().find(|l| l.starts_with("VmHWM:")).and_then(|l| l.split_whitespace().nth(1).and_then(|v| v.parse::<f64>().ok()))).map(|kb| kb / 1024.0 / 1024.0).unwrap_or(f64::NAN)
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A uniform random rotation matrix (Shoemake).
fn rotation(rng: &mut Rng) -> [[f64; 3]; 3] {
    let (u1, u2, u3) = (rng.next(), rng.next(), rng.next());
    let tau = 2.0 * std::f64::consts::PI;
    let (a, b) = ((1.0 - u1).sqrt(), u1.sqrt());
    let (w, x, y, z) = (a * (tau * u2).sin(), a * (tau * u2).cos(), b * (tau * u3).sin(), b * (tau * u3).cos());
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// The waters' atoms (O, H, H per water), bohr.
fn waters(side: usize, spacing: f64) -> Vec<[f64; 3]> {
    let shape = [[0.0, 0.0, 0.0], [0.0, 1.43, 1.1], [0.0, -1.43, 1.1]];
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let mut out = Vec::new();
    for i in 0..side {
        for j in 0..side {
            for k in 0..side {
                let o = [(i as f64 + 0.5) * spacing, (j as f64 + 0.5) * spacing, (k as f64 + 0.5) * spacing];
                let r = rotation(&mut rng);
                for s in shape {
                    let mut p = o;
                    for a in 0..3 {
                        p[a] += r[a][0] * s[0] + r[a][1] * s[1] + r[a][2] * s[2];
                    }
                    out.push(p);
                }
            }
        }
    }
    out
}

/// `tests/box_coulomb.rs`'s water basis on each water, and its grid scales.
fn small(positions: &[[f64; 3]]) -> (Basis, Vec<f64>) {
    let mut sh = Vec::new();
    let mut sizes = Vec::new();
    for w in positions.chunks(3) {
        let (o, h1, h2) = (w[0], w[1], w[2]);
        for k in 0..6 {
            sh.push(Shell::primitive(o, 0, 0.3 * 3f64.powi(k)));
        }
        for k in 0..3 {
            sh.push(Shell::primitive(o, 1, 0.4 * 3f64.powi(k)));
        }
        sh.push(Shell::primitive(o, 2, 0.8));
        for c in [h1, h2] {
            for k in 0..3 {
                sh.push(Shell::primitive(c, 0, 0.3 * 3f64.powi(k)));
            }
            sh.push(Shell::primitive(c, 1, 0.7));
        }
        sizes.extend([1.0, 0.6, 0.6]);
    }
    (Basis::new(sh), sizes)
}

/// `0.11` on the diagonal and `0.01` within each water's own block, scaled so
/// that `tr(D S) = 10` per water with `s` the overlap it is used with.
fn density(owner: &[usize], s: &Matrix, waters: usize) -> Matrix {
    let n = s.n;
    let mut d = Matrix::zeros(n);
    for i in 0..n {
        for j in 0..n {
            if owner[i] == owner[j] {
                d.a[i * n + j] = if i == j { 0.11 } else { 0.01 };
            }
        }
    }
    let count = d.dot(s);
    for x in d.a.iter_mut() {
        *x *= 10.0 * waters as f64 / count;
    }
    d
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let side: usize = args[0].parse().expect("waters per edge");
    let which = args[1].as_str();
    let pradial: usize = args[2].parse().expect("radial points");
    let stages: Vec<&str> = args[3].split(',').collect();
    let has = |s: &str| stages.contains(&s);
    let spacing = 203f64.cbrt();
    let edge = side as f64 * spacing;
    let nw = side * side * side;
    let positions = waters(side, spacing);
    let cell = Cell::cubic(edge);

    // Closest approach between atoms of different waters, by minimum image.
    let mut closest = (f64::INFINITY, f64::INFINITY);
    for a in 0..positions.len() {
        for b in 0..a {
            if a / 3 == b / 3 {
                continue;
            }
            let d: f64 = (0..3).map(|k| {
                let mut u = (positions[a][k] - positions[b][k]).rem_euclid(edge);
                if u > 0.5 * edge {
                    u -= edge;
                }
                u * u
            }).sum::<f64>().sqrt();
            closest.0 = closest.0.min(d);
            if a % 3 == 0 && b % 3 == 0 {
                closest.1 = closest.1.min(d);
            }
        }
    }

    let t = Instant::now();
    let (basis, sizes) = match which {
        "small" => small(&positions),
        "engine" => {
            let z: Vec<u32> = (0..nw).flat_map(|_| [8u32, 1, 1]).collect();
            let p = Molecule { z, positions: positions.clone(), charge: 0, unpaired: 0 }.problem(Functional::Pbe);
            (p.basis, p.sizes)
        }
        b => panic!("basis {b}"),
    };
    // CUT: leave out primitives with exponents below it (`Basis::without_below`).
    let basis = match std::env::var("CUT").ok().and_then(|v| v.parse::<f64>().ok()) {
        Some(c) if c > 0.0 => basis.without_below(c),
        _ => basis,
    };
    let t_basis = t.elapsed().as_secs_f64();
    let atoms: Vec<([f64; 3], f64)> = positions.iter().zip(&sizes).map(|(p, s)| (*p, *s)).collect();
    let charges: Vec<f64> = (0..nw).flat_map(|_| [8.0, 1.0, 1.0]).collect();
    // Which water each cell function belongs to.
    let mut owner = vec![0usize; basis.size];
    for (is, sh) in basis.shells.iter().enumerate() {
        let atom = positions.iter().position(|p| *p == sh.centre).expect("a shell on an atom");
        for k in 0..sh.size() {
            owner[basis.offsets[is] + k] = atom / 3;
        }
    }
    println!(
        "waters {nw} edge {edge:.3} bohr basis {which} functions {} ({} per water) shells {} basis_s {t_basis:.1}; closest atoms of different waters {:.3}, closest O-O {:.3}; cores {}",
        basis.size,
        basis.size / nw,
        basis.shells.len(),
        closest.0,
        closest.1,
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1)
    );

    // NUCLEAR_WIDTH: the nuclei's Gaussians' width (default the compensating
    // width, 1.5); GRID_BELOW: the hybrid attraction's exponent (default 0,
    // analytic throughout).
    let env = |k: &str, d: f64| std::env::var(k).ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(d);
    let spec = BoxSpec { nuclear_width: env("NUCLEAR_WIDTH", 1.5), grid_below: env("GRID_BELOW", 0.0), ..BoxSpec::new(PoissonSpec { radial: pradial, ..PoissonSpec::default() }, 1.5) };
    println!("split: compensating width {}, nuclear width {}, grid below {}", spec.width, spec.nuclear_width, spec.grid_below);
    let ps = spec.poisson;

    // 1. The matrix / exchange-correlation grid.
    let t = Instant::now();
    // Skipped when only the cluster or the overlap is asked for.
    let egrid = if stages.iter().any(|s| !matches!(*s, "cluster" | "ok")) {
        let g = grid(&cell, &atoms, ps.matrix_radial, 16, true);
        println!("grid: periodic::grid({}, 16, prune) {:.2} s, {} points; peak {:.3} GB", ps.matrix_radial, t.elapsed().as_secs_f64(), g.points.len(), peak_gb());
        g
    } else {
        phys::electrons::grid::Grid::default()
    };

    // How many (primitive pair, image, nucleus) the screened attraction
    // evaluates: as it screens now (each shell pair's most diffuse product
    // sets the reach for all its primitives), and with each primitive pair
    // screened by its own product.
    if has("count") {
        let wrapped: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(a.0)).collect();
        let omega = 1.0 / (2.0f64.sqrt() * 1.5);
        let r_screen = 5.9 / omega;
        let near = |c: [f64; 3], r: f64| -> usize { wrapped.iter().map(|x| cell.images_within([x[0] - c[0], x[1] - c[1], x[2] - c[2]], r).len()).sum() };
        let shells = &basis.shells;
        let pairs: Vec<(usize, usize)> = (0..shells.len()).flat_map(|a| (0..=a).map(move |b| (a, b))).collect();
        let t = Instant::now();
        let counts = parallel_interleaved(pairs.len(), &|idx: &mut dyn Iterator<Item = usize>| {
            let (mut now, mut own) = (0f64, 0f64);
            for (ia, ib) in idx.map(|i| pairs[i]) {
                let (a, b) = (&shells[ia], &shells[ib]);
                let d = [b.centre[0] - a.centre[0], b.centre[1] - a.centre[1], b.centre[2] - a.centre[2]];
                let ea = a.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
                let eb = b.exponents.iter().cloned().fold(f64::INFINITY, f64::min);
                let reach = (36.0 * (ea + eb) / (ea * eb)).sqrt();
                let extent = (36.0 / (ea + eb)).sqrt();
                let np = (a.exponents.len() * b.exponents.len()) as f64;
                for t in cell.images_within(d, reach) {
                    let bc = [b.centre[0] + t[0], b.centre[1] + t[1], b.centre[2] + t[2]];
                    let mid = [0.5 * (a.centre[0] + bc[0]), 0.5 * (a.centre[1] + bc[1]), 0.5 * (a.centre[2] + bc[2])];
                    let half = 0.5 * ((d[0] + t[0]).powi(2) + (d[1] + t[1]).powi(2) + (d[2] + t[2]).powi(2)).sqrt();
                    now += np * near(mid, r_screen + half + extent) as f64;
                    let ab2 = (d[0] + t[0]).powi(2) + (d[1] + t[1]).powi(2) + (d[2] + t[2]).powi(2);
                    for &al in &a.exponents {
                        for &be in &b.exponents {
                            let p = al + be;
                            if al * be / p * ab2 > 36.0 {
                                continue;
                            }
                            let pc = [(al * a.centre[0] + be * bc[0]) / p, (al * a.centre[1] + be * bc[1]) / p, (al * a.centre[2] + be * bc[2]) / p];
                            own += near(pc, r_screen + (36.0 / p).sqrt()) as f64;
                        }
                    }
                }
            }
            (now, own)
        });
        let (now, own) = counts.iter().fold((0.0, 0.0), |x, y| (x.0 + y.0, x.1 + y.1));
        println!("count: screened attraction (primitive pair, image, nucleus) as screened now {now:.3e}, by each primitive pair's own product {own:.3e} ({:.1}x fewer); {:.1} s", now / own, t.elapsed().as_secs_f64());
    }

    // The nuclear attraction's analytic short part alone (erfc over images),
    // which needs no grid.
    if has("screened") {
        let wrapped: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(a.0)).collect();
        let t = Instant::now();
        let v = phys::electrons::linear::box_coulomb::screened_attraction_box(&basis, &cell, &wrapped, &charges, 1.0 / (2.0f64.sqrt() * 1.5));
        println!("screened: {:.2} s (trace {:.6}); peak {:.3} GB", t.elapsed().as_secs_f64(), (0..basis.size).map(|i| v.a[i * basis.size + i]).sum::<f64>(), peak_gb());
    }

    // The images the matrix grid alone sees (what the exchange-correlation
    // path builds), without the Poisson grid: cheap, for a basis whose box
    // build does not fit in memory.
    if has("images") {
        let t = Instant::now();
        let (lo, hi) = extent(&egrid);
        let images = box_basis(&basis, &cell, lo, hi);
        let t_i = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let eb = box_batches(&images, &egrid);
        let nb = eb.batches.len();
        let tot: usize = eb.batches.iter().map(|x| x.2.len()).sum();
        let pts: usize = eb.batches.iter().map(|x| x.0.len()).sum();
        let mx = eb.batches.iter().map(|x| x.2.len()).max().unwrap_or(0);
        // Values of every kept function at every point of its batch, 8 bytes each.
        let values: f64 = eb.batches.iter().map(|x| (x.0.len() * x.2.len()) as f64).sum::<f64>() * 8.0 / 1e9;
        println!(
            "images: box_basis {t_i:.2} s, {} functions ({} shells) for {} in the cell; matrix batches {:.2} s, {nb} batches of {:.0} points, {:.0} functions each, at most {mx}; one value per function per point {values:.2} GB; peak {:.3} GB",
            images.basis.size,
            images.basis.shells.len(),
            basis.size,
            t.elapsed().as_secs_f64(),
            pts as f64 / nb as f64,
            tot as f64 / nb as f64,
            peak_gb()
        );
    }

    // The stages of BoxCoulomb::new, re-run from outside with the functions it
    // calls, in its order.
    if has("parts") {
        let positions_w: Vec<[f64; 3]> = atoms.iter().map(|a| cell.wrap(a.0)).collect();
        let t = Instant::now();
        let (sph, sw) = sphere(ps.theta);
        let mut jobs = Vec::new();
        for (ia, (_, size)) in atoms.iter().enumerate() {
            let (rr, rw) = radial(ps.radial, *size);
            for (r, wr) in rr.iter().zip(&rw) {
                jobs.push((ia, *r, *wr));
            }
        }
        let parts = parallel_interleaved(jobs.len(), &|idx: &mut dyn Iterator<Item = usize>| {
            let mut out = Vec::new();
            for j in idx {
                let (ia, r, _) = jobs[j];
                let c = positions_w[ia];
                for d in sph.iter() {
                    let p = [c[0] + r * d[0], c[1] + r * d[1], c[2] + r * d[2]];
                    if periodic::share(&cell, &positions_w, c, p) >= 1e-14 {
                        out.push(p);
                    }
                }
            }
            out
        });
        let pts: Vec<[f64; 3]> = parts.into_iter().flatten().collect();
        let t_share = t.elapsed().as_secs_f64();
        let considered = jobs.len() * sph.len();
        let _ = sw;
        let mut pg = phys::electrons::grid::Grid::default();
        pg.points = pts;
        pg.weights = vec![1.0; pg.points.len()];
        pg.raw = vec![1.0; pg.points.len()];
        pg.owner = vec![0; pg.points.len()];
        let t = Instant::now();
        let (mut lo, mut hi) = extent(&pg);
        let (elo, ehi) = extent(&egrid);
        for k in 0..3 {
            lo[k] = lo[k].min(elo[k]);
            hi[k] = hi[k].max(ehi[k]);
        }
        let images = box_basis(&basis, &cell, lo, hi);
        let t_images = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let pb = box_batches(&images, &pg);
        let t_pb = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let eb = box_batches(&images, &egrid);
        let t_eb = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let _ = overlap_kinetic(&basis, &cell);
        let t_ok = t.elapsed().as_secs_f64();
        let fpb = |b: &phys::electrons::scf::Batches| -> (usize, f64, usize) {
            let n = b.batches.len();
            let tot: usize = b.batches.iter().map(|x| x.2.len()).sum();
            (n, tot as f64 / n.max(1) as f64, b.batches.iter().map(|x| x.2.len()).max().unwrap_or(0))
        };
        let (pn, pm, px) = fpb(&pb);
        let (en, em, ex) = fpb(&eb);
        println!(
            "parts (radial {}): Poisson share {t_share:.2} s over {considered} candidate points, {} kept; extent {:?}..{:?}; box_basis {t_images:.2} s, {} functions ({} shells); Poisson batches {t_pb:.2} s ({pn} batches, {pm:.0} functions each, at most {px}); matrix batches {t_eb:.2} s ({en} batches, {em:.0} each, at most {ex}); overlap_kinetic {t_ok:.2} s; peak {:.3} GB",
            ps.radial,
            pg.points.len(),
            lo.map(|x| (x * 10.0).round() / 10.0),
            hi.map(|x| (x * 10.0).round() / 10.0),
            images.basis.size,
            images.basis.shells.len(),
            peak_gb()
        );
    }

    if has("new") || has("nuclear") || has("build") || has("xc") || has("forces") {
        let t = Instant::now();
        let bc = BoxCoulomb::new(&basis, cell, &atoms, &charges, egrid.clone(), spec);
        println!("new (radial {}, theta {}, lmax {}, width {}): {:.2} s; points {:?}; peak {:.3} GB", ps.radial, ps.theta, ps.lmax, spec.width, t.elapsed().as_secs_f64(), bc.points(), peak_gb());
        let s = overlap_kinetic(&basis, &cell).0;
        let d = density(&owner, &s, nw);
        if has("nuclear") {
            let t = Instant::now();
            let v = bc.nuclear(&basis);
            println!("nuclear: {:.2} s (tr V D {:.6}); peak {:.3} GB", t.elapsed().as_secs_f64(), v.dot(&d), peak_gb());
        }
        if has("build") {
            let t = Instant::now();
            let (_, ej) = bc.build(&d);
            println!("build: {:.2} s (E_J {ej:.6}); peak {:.3} GB", t.elapsed().as_secs_f64(), peak_gb());
        }
        // The electrostatic forces at the same density: the one-electron
        // terms (overlap and kinetic with W = 0, the screened attraction and
        // its constant) and the grid's (Coulomb and the nuclei's Gaussians).
        if has("forces") {
            let shell_owner: Vec<usize> = basis.shells.iter().map(|sh| positions.iter().position(|p| *p == sh.centre).expect("a shell on an atom")).collect();
            let zero = Matrix::zeros(basis.size);
            let t = Instant::now();
            let g1 = bc.one_electron_gradient(&basis, &shell_owner, &d, &zero);
            let t1 = t.elapsed().as_secs_f64();
            let t = Instant::now();
            let g2 = bc.gradient(&basis, &d, &shell_owner);
            let t2 = t.elapsed().as_secs_f64();
            let net: f64 = (0..3).map(|k| g1.iter().zip(&g2).map(|(a, b)| a[k] + b[k]).sum::<f64>().abs()).fold(0.0, f64::max);
            println!("forces: one-electron {t1:.2} s, grid electrostatics {t2:.2} s (net {net:.2e}, first atom {:.6} {:.6} {:.6}); peak {:.3} GB", g1[0][0] + g2[0][0], g1[0][1] + g2[0][1], g1[0][2] + g2[0][2], peak_gb());
        }
        drop(bc);
        if has("xc") {
            let t = Instant::now();
            let (lo, hi) = extent(&egrid);
            let images = box_basis(&basis, &cell, lo, hi);
            let batches = box_batches(&images, &egrid);
            let t_setup = t.elapsed().as_secs_f64();
            let mut h = d.clone();
            for x in h.a.iter_mut() {
                *x *= 0.5;
            }
            let t = Instant::now();
            let (exc, _, _, _) = exchange_correlation_screened(&images.basis, &batches, Functional::Pbe, &h, &h, 0.0);
            let nb = batches.batches.len();
            let fm = batches.batches.iter().map(|x| x.2.len()).sum::<usize>() as f64 / nb as f64;
            println!("xc: images and batches {t_setup:.2} s ({} box functions, {nb} batches, {fm:.0} functions each), exchange_correlation_screened {:.2} s (E_xc {exc:.6}); peak {:.3} GB", images.basis.size, t.elapsed().as_secs_f64(), peak_gb());
        }
    }
    if has("ok") {
        let t = Instant::now();
        let _ = overlap_kinetic(&basis, &cell);
        println!("overlap_kinetic: {:.2} s; peak {:.3} GB", t.elapsed().as_secs_f64(), peak_gb());
    }
    if has("cluster") {
        // The same waters as a cluster (no images), Becke's partition.
        let t = Instant::now();
        let cg = molecular_pruned(&atoms, ps.matrix_radial, 16, true);
        let t_g = t.elapsed().as_secs_f64();
        let t = Instant::now();
        let gc = GridCoulomb::new(&basis, &atoms, cg.clone(), ps);
        let t_new = t.elapsed().as_secs_f64();
        let (s, _, _) = phys::electrons::integrals::one_electron(&basis, &[]);
        let d = density(&owner, &s, nw);
        let t = Instant::now();
        let (_, ej) = gc.build(&basis, &d);
        println!("cluster (Becke): molecular_pruned {t_g:.2} s ({} points), GridCoulomb::new {t_new:.2} s, build {:.2} s (E_J {ej:.6}); peak {:.3} GB", cg.points.len(), t.elapsed().as_secs_f64(), peak_gb());
    }
}
