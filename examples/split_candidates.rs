//! The candidates for splitting a molecule's polarisability among its atoms, each scored
//! on probe-charge induction energies it was not fitted to (owner's request, 2026-12-04).
//!
//! ```sh
//! cargo run --release --example split_candidates -- runs/e8f/species/water water
//! ```
//!
//! `phys-polar` fits one polarisability per symmetry class to the molecule's 3x3 tensor:
//! six numbers for six to eleven unknowns, so a class can be driven to zero and which one
//! moves with the tensor's second significant figure. The candidates, each fitted by the
//! same Levenberg-Marquardt on logs to its own data, all at Hartree-Fock (the level every
//! candidate's data can be had at; the probes would cost MP2 per position otherwise):
//!
//! - `tensor/class`: phys-polar's fit, to the Hartree-Fock tensor (6 numbers).
//! - `tensor/element`: one value per element, to the same tensor.
//! - `partition`: each atom's induced dipole measured in a uniform field, by Hirshfeld's
//!   partition (the engine's own free atoms) of the field's change in the density, local
//!   dipole plus charge flow about the centroid; the coupled model fitted to all 9 per atom.
//! - `probe`: fitted to the induction energy of point charges on a shell 5 bohr from the
//!   nearest atom, `E2 = (E(+q) + E(-q) - 2 E0) / 2`, the charge a nucleus with no basis.
//! - `pairs`: fitted to the pair files' Hartree-Fock induction, `E_hf(cp) - E_HL`, with the
//!   law's own clouds as the permanent charges (where the species has pair files).
//!
//! Scored on probe charges on shells at 4.0 and 6.5 bohr, which no candidate saw. Every
//! Hartree-Fock energy goes to `split-<name>.cache` as it is solved and is read back on a
//! restart (a breakpoint, by the standing rule).
//!
//! `--shard i/k` (after the other arguments) solves only probe positions `j` with
//! `j % k == i`, appending to `split-<name>.shard<i>.cache` rather than the shared cache, and
//! stops without fitting: ten machines each take a share, their files never overwrite one
//! another in a merge, and concatenating them onto `split-<name>.cache` gives a run that
//! only fits. A shard reads the shared cache too, so nothing already solved is solved again.

use phys::electrons::functional::Functional;
use phys::electrons::grow::{equivalent_atoms, Resume};
use phys::electrons::hf::{hartree_fock, hartree_fock_in_field, polarisabilities_from, HartreeFock};
use phys::electrons::linalg::Matrix;
use phys::electrons::molecule::Molecule;
use phys::electrons::partition::FreeAtom;
use phys::electrons::scf::{Batches, Problem};
use phys::induction::{erf, sigma_of, solve, Charge, Cluster, Link, PolSite};
use phys::math::Vec3;
use std::collections::HashMap;
use std::io::Write;

const PI: f64 = std::f64::consts::PI;
const Q: f64 = 0.1;

fn v3(r: [f64; 3]) -> Vec3 {
    Vec3 { x: r[0], y: r[1], z: r[2] }
}

/// `induction::dd_terms`, copied (it is private): the screened dipole-dipole tensor.
fn dd_terms(r: f64, s: f64) -> (f64, f64) {
    let x = r / s;
    let (g, c) = (erf(x), 2.0 / (PI.sqrt() * s) * (-x * x).exp());
    let (r2, r3) = (r * r, r * r * r);
    (g / r3 - c / r2, 3.0 * g / (r3 * r2) - c * (3.0 / (r2 * r2) + 2.0 / (s * s * r2)))
}

/// The model's per-atom response to a uniform field: `[atom][d][e]` = d mu_atom,d / d F_e,
/// solving `(1/alpha + T) mu = F` as `induction::molecular_polarisability` does.
fn atom_responses(pos: &[[f64; 3]], alpha: &[f64]) -> Vec<[[f64; 3]; 3]> {
    let n = pos.len();
    let sigma: Vec<f64> = alpha.iter().map(|a| sigma_of(*a)).collect();
    let dim = 3 * n;
    let mut m = vec![0.0f64; dim * dim];
    for a in 0..n {
        for d in 0..3 {
            m[(3 * a + d) * dim + 3 * a + d] = 1.0 / alpha[a];
        }
        for b in 0..n {
            if a == b {
                continue;
            }
            let rv = [pos[a][0] - pos[b][0], pos[a][1] - pos[b][1], pos[a][2] - pos[b][2]];
            let r = (rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]).sqrt();
            let s = (2.0 * (sigma[a].powi(2) + sigma[b].powi(2))).sqrt();
            let (ta, tbp) = dd_terms(r, s);
            for d in 0..3 {
                for e in 0..3 {
                    m[(3 * a + d) * dim + 3 * b + e] += (if d == e { ta } else { 0.0 }) - tbp * rv[d] * rv[e];
                }
            }
        }
    }
    let mut out = vec![[[0.0; 3]; 3]; n];
    for e in 0..3 {
        let mut a = m.clone();
        let mut b: Vec<f64> = (0..dim).map(|i| if i % 3 == e { 1.0 } else { 0.0 }).collect();
        // Gaussian elimination with partial pivoting
        for col in 0..dim {
            let piv = (col..dim).max_by(|&x, &y| a[x * dim + col].abs().total_cmp(&a[y * dim + col].abs())).unwrap();
            if piv != col {
                for k in 0..dim {
                    a.swap(piv * dim + k, col * dim + k);
                }
                b.swap(piv, col);
            }
            for r in col + 1..dim {
                let f = a[r * dim + col] / a[col * dim + col];
                for k in col..dim {
                    a[r * dim + k] -= f * a[col * dim + k];
                }
                b[r] -= f * b[col];
            }
        }
        let mut x = vec![0.0; dim];
        for r in (0..dim).rev() {
            let mut s = b[r];
            for k in r + 1..dim {
                s -= a[r * dim + k] * x[k];
            }
            x[r] = s / a[r * dim + r];
        }
        for at in 0..n {
            for d in 0..3 {
                out[at][d][e] = x[3 * at + d];
            }
        }
    }
    out
}

fn tensor_of(resp: &[[[f64; 3]; 3]]) -> [[f64; 3]; 3] {
    let mut t = [[0.0; 3]; 3];
    for r in resp {
        for d in 0..3 {
            for e in 0..3 {
                t[d][e] += r[d][e];
            }
        }
    }
    t
}

/// The model's induction energy of a point charge `q` at `p`, by `induction::solve`.
fn probe_energy(pos: &[[f64; 3]], alpha: &[f64], p: [f64; 3], q: f64) -> f64 {
    let cl = Cluster {
        pol: vec![pos.iter().zip(alpha).map(|(r, a)| PolSite { pos: v3(*r), alpha: *a }).collect(), vec![]],
        charges: vec![vec![], vec![Charge { pos: v3(p), q, sigma: 0.0 }]],
    };
    let c = centroid(pos);
    let links = [Link { i: 0, j: 1, shift: Vec3::ZERO, weight: 1.0, dweight: 0.0, d: v3(c) - v3(p) }];
    solve(&cl, &links, None, 1e-12).energy
}

fn centroid(pos: &[[f64; 3]]) -> [f64; 3] {
    let n = pos.len() as f64;
    let mut c = [0.0; 3];
    for r in pos {
        for k in 0..3 {
            c[k] += r[k] / n;
        }
    }
    c
}

/// Levenberg-Marquardt on logs, as phys-polar's (with its refusal of a non-finite step).
fn lm(classes: usize, x0: f64, residual: &dyn Fn(&[f64]) -> Vec<f64>) -> (Vec<f64>, f64) {
    let mut x = vec![x0; classes];
    let cost = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>();
    let mut r = residual(&x);
    let mut c = cost(&r);
    let mut lambda = 1e-3;
    for _ in 0..200 {
        let mut jac = vec![vec![0.0; classes]; r.len()];
        for q in 0..classes {
            let (mut xp, mut xm) = (x.clone(), x.clone());
            xp[q] += 1e-6;
            xm[q] -= 1e-6;
            let (rp, rm) = (residual(&xp), residual(&xm));
            for i in 0..r.len() {
                jac[i][q] = (rp[i] - rm[i]) / 2e-6;
            }
        }
        let mut improved = false;
        for _ in 0..30 {
            let mut a = vec![0.0; classes * classes];
            let mut b = vec![0.0; classes];
            for p in 0..classes {
                for q in 0..classes {
                    a[p * classes + q] = (0..r.len()).map(|i| jac[i][p] * jac[i][q]).sum::<f64>();
                }
                a[p * classes + p] *= 1.0 + lambda;
                b[p] = (0..r.len()).map(|i| jac[i][p] * r[i]).sum::<f64>();
            }
            for col in 0..classes {
                for row in col + 1..classes {
                    let f = a[row * classes + col] / a[col * classes + col];
                    for k in col..classes {
                        a[row * classes + k] -= f * a[col * classes + k];
                    }
                    b[row] -= f * b[col];
                }
            }
            let mut dx = vec![0.0; classes];
            for row in (0..classes).rev() {
                let mut s = b[row];
                for k in row + 1..classes {
                    s -= a[row * classes + k] * dx[k];
                }
                dx[row] = s / a[row * classes + row];
            }
            let trial: Vec<f64> = x.iter().zip(&dx).map(|(a, d)| a - d).collect();
            if trial.iter().any(|v| !v.is_finite()) {
                lambda *= 4.0;
                continue;
            }
            let rt = residual(&trial);
            if cost(&rt) < c {
                x = trial;
                r = rt;
                c = cost(&r);
                lambda = (lambda / 3.0).max(1e-12);
                improved = true;
                break;
            }
            lambda *= 4.0;
        }
        if !improved {
            break;
        }
    }
    (x.iter().map(|l| l.exp()).collect(), (c / r.len() as f64).sqrt())
}

struct Cache {
    path: String,
    map: HashMap<String, f64>,
}

impl Cache {
    fn load(path: &str) -> Cache {
        let mut map = HashMap::new();
        if let Ok(t) = std::fs::read_to_string(path) {
            for l in t.lines() {
                if let Some((k, v)) = l.rsplit_once(' ') {
                    if let Ok(bits) = u64::from_str_radix(v, 16) {
                        map.insert(k.to_string(), f64::from_bits(bits));
                    }
                }
            }
        }
        Cache { path: path.into(), map }
    }
    fn get_or(&mut self, key: String, solve: impl FnOnce() -> f64) -> f64 {
        if let Some(e) = self.map.get(&key) {
            return *e;
        }
        let t = std::time::Instant::now();
        let e = solve();
        let mut f = std::fs::OpenOptions::new().create(true).append(true).open(&self.path).unwrap();
        writeln!(f, "{key} {:016x}", e.to_bits()).unwrap();
        f.sync_all().ok();
        eprintln!("  solved {key} in {:.1} s", t.elapsed().as_secs_f64());
        self.map.insert(key, e);
        e
    }
}

fn converged(hf: HartreeFock, what: &str) -> HartreeFock {
    assert!(hf.converged, "Hartree-Fock {what} did not converge");
    hf
}

fn density_matrix(hf: &HartreeFock, n: usize) -> Matrix {
    let mut d = Matrix { n, a: vec![0.0; n * n] };
    for i in 0..hf.occupied {
        for a in 0..n {
            let ca = hf.c[a * hf.m + i];
            for b in 0..n {
                d.a[a * n + b] += 2.0 * ca * hf.c[b * hf.m + i];
            }
        }
    }
    d
}

/// Points `d` from the nearest atom, on spheres about each atom, `per` directions each.
fn shell(pos: &[[f64; 3]], d: f64, per: usize, twist: f64) -> Vec<[f64; 3]> {
    let golden = PI * (3.0 - 5f64.sqrt());
    let mut out: Vec<[f64; 3]> = Vec::new();
    for c in pos {
        for i in 0..per {
            let y = 1.0 - 2.0 * (i as f64 + 0.5) / per as f64;
            let rr = (1.0 - y * y).sqrt();
            let th = golden * i as f64 + twist;
            let p = [c[0] + d * rr * th.cos(), c[1] + d * y, c[2] + d * rr * th.sin()];
            let nearest = pos.iter().map(|a| ((p[0] - a[0]).powi(2) + (p[1] - a[1]).powi(2) + (p[2] - a[2]).powi(2)).sqrt()).fold(f64::INFINITY, f64::min);
            if nearest >= d - 1e-9 && out.iter().all(|o| ((p[0] - o[0]).powi(2) + (p[1] - o[1]).powi(2) + (p[2] - o[2]).powi(2)).sqrt() > 1.0) {
                out.push(p);
            }
        }
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (dir, name) = (&args[0], &args[1]);
    let per: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    std::env::set_current_dir(dir).unwrap();
    let z = phys::pairs::atoms_of(name);
    let state = Resume::from_text(&std::fs::read_to_string(format!("grow-{name}.state")).unwrap()).unwrap();
    let pos = state.positions.clone();
    let mol = Molecule { z: z.clone(), positions: pos.clone(), charge: 0, unpaired: 0 };
    let sym = equivalent_atoms(&mol);
    let mut elems = z.clone();
    elems.sort();
    elems.dedup();
    let by_el: Vec<usize> = z.iter().map(|e| elems.iter().position(|x| x == e).unwrap()).collect();
    let p = mol.problem(Functional::Pbe);
    let nb = p.basis.size;
    let mut cache = Cache::load(&format!("split-{name}.cache"));
    let shard: Option<(usize, usize)> = args.iter().position(|a| a == "--shard").and_then(|i| args.get(i + 1)).and_then(|v| v.split_once('/')).and_then(|(a, b)| Some((a.parse().ok()?, b.parse().ok()?)));
    if let Some((i, k)) = shard {
        let own = Cache::load(&format!("split-{name}.shard{i}.cache"));
        cache.map.extend(own.map);
        cache.path = format!("split-{name}.shard{i}.cache");
        let mut all = shell(&pos, 5.0, per, 0.0);
        all.extend(shell(&pos, 4.0, per, 0.37));
        all.extend(shell(&pos, 6.5, per, 0.71));
        let mine: Vec<[f64; 3]> = all.iter().enumerate().filter(|(j, _)| j % k == i).map(|(_, t)| *t).collect();
        println!("{name}: shard {i} of {k}, {} of {} probe positions", mine.len(), all.len());
        for pt in &mine {
            for q in [Q, -Q] {
                cache.get_or(format!("probe {q} {:.6} {:.6} {:.6}", pt[0], pt[1], pt[2]), || {
                    let mut pp: Problem = p.clone();
                    pp.nuclei.push((q, *pt));
                    converged(hartree_fock(&pp, 300, 1e-11), "with a probe").energy
                });
            }
        }
        println!("  shard {i} done");
        return;
    }
    println!("{name}: {} atoms, {nb} functions, symmetry classes {sym:?}", z.len());

    // The Hartree-Fock tensor, from the fields phys-polar saved where it has them.
    let mut saved: HashMap<[u64; 3], f64> = HashMap::new();
    if let Ok(t) = std::fs::read_to_string(format!("polar-{name}.fields")) {
        for l in t.lines().skip(1) {
            let w: Vec<u64> = l.split_whitespace().filter_map(|s| u64::from_str_radix(s, 16).ok()).collect();
            if w.len() == 5 {
                saved.insert([w[0], w[1], w[2]], f64::from_bits(w[3]));
            }
        }
    }
    let step = 0.002;
    let (hf_t, _) = polarisabilities_from(step, |f| {
        let k = [f[0].to_bits(), f[1].to_bits(), f[2].to_bits()];
        let e = match saved.get(&k) {
            Some(e) => *e,
            None => cache.get_or(format!("field {} {} {}", f[0], f[1], f[2]), || converged(hartree_fock_in_field(&p, f, 300, 1e-11), "in a field").energy),
        };
        (e, e)
    });
    let mean = (hf_t[0][0] + hf_t[1][1] + hf_t[2][2]) / 3.0;
    println!("  Hartree-Fock tensor: mean {mean:.4}, diagonal {:.4} {:.4} {:.4}, off-diagonal {:.3} {:.3} {:.3}", hf_t[0][0], hf_t[1][1], hf_t[2][2], hf_t[0][1], hf_t[0][2], hf_t[1][2]);
    let x0 = (mean / z.len() as f64).ln();

    // The partition: densities in +-F along each axis, Hirshfeld shares from free atoms.
    let atoms: Vec<([f64; 3], f64)> = p.nuclei.iter().zip(&p.sizes).map(|((_, r), s)| (*r, *s)).collect();
    let grid = phys::electrons::grid::molecular_pruned(&atoms, p.radial, p.theta, false);
    let batches = Batches::new(&p.basis, &grid);
    let free: Vec<FreeAtom> = elems.iter().map(|e| FreeAtom::new(*e, Functional::Pbe)).collect();
    let free_of: Vec<&FreeAtom> = z.iter().map(|e| free.iter().find(|f| f.z == *e).unwrap()).collect();
    let shares: Vec<Vec<f64>> = grid
        .points
        .iter()
        .map(|g| {
            let pro: Vec<f64> = pos.iter().zip(&free_of).map(|(c, fa)| fa.density(((g[0] - c[0]).powi(2) + (g[1] - c[1]).powi(2) + (g[2] - c[2]).powi(2)).sqrt())).collect();
            let t: f64 = pro.iter().sum();
            if t > 0.0 { pro.iter().map(|x| x / t).collect() } else { vec![1.0 / pos.len() as f64; pos.len()] }
        })
        .collect();
    let cen = centroid(&pos);
    let fpart = 0.002;
    let mut part = vec![[[0.0f64; 3]; 3]; z.len()];
    let dens_path = format!("split-{name}.partition");
    if let Ok(t) = std::fs::read_to_string(&dens_path) {
        let v: Vec<f64> = t.split_whitespace().map(|s| f64::from_bits(u64::from_str_radix(s, 16).unwrap())).collect();
        for (i, x) in v.iter().enumerate() {
            part[i / 9][(i % 9) / 3][i % 3] = *x;
        }
    } else {
        for e in 0..3 {
            let mut rho = Vec::new();
            for sgn in [1.0, -1.0] {
                let mut f = [0.0; 3];
                f[e] = sgn * fpart;
                let t = std::time::Instant::now();
                let hf = converged(hartree_fock_in_field(&p, f, 300, 1e-11), "for the partition");
                eprintln!("  partition field {f:?} in {:.1} s", t.elapsed().as_secs_f64());
                let d = density_matrix(&hf, nb);
                rho.push(phys::electrons::vdw::density_and_gradient_on(&p.basis, &batches, &d, grid.points.len()));
            }
            for (gi, (g, w)) in grid.points.iter().zip(&grid.weights).enumerate() {
                let drho = (rho[0][gi].0 - rho[1][gi].0) / (2.0 * fpart);
                for a in 0..z.len() {
                    let wn = w * shares[gi][a] * drho;
                    for d in 0..3 {
                        // local dipole (about the atom) plus the charge flow's, about the centroid
                        part[a][d][e] -= wn * (g[d] - pos[a][d]) + wn * (pos[a][d] - cen[d]);
                    }
                }
            }
        }
        let text: Vec<String> = part.iter().flat_map(|m| m.iter().flat_map(|r| r.iter().map(|x| format!("{:016x}", x.to_bits())))).collect();
        std::fs::write(&dens_path, text.join(" ")).unwrap();
    }
    let pt = tensor_of(&part);
    println!("  partition: atoms' responses add to diagonal {:.4} {:.4} {:.4} (the tensor's {:.4} {:.4} {:.4})", pt[0][0], pt[1][1], pt[2][2], hf_t[0][0], hf_t[1][1], hf_t[2][2]);
    for (a, m) in part.iter().enumerate() {
        println!("    atom {a} (z {}): trace/3 {:.3}", z[a], (m[0][0] + m[1][1] + m[2][2]) / 3.0);
    }

    // Probe charges: training shell 5.0, test shells 4.0 and 6.5.
    let e0 = cache.get_or("zero".into(), || converged(hartree_fock(&p, 300, 1e-11), "alone").energy);
    let mut probe = |pt: [f64; 3], cache: &mut Cache| -> f64 {
        let mut e = [0.0; 2];
        for (i, q) in [Q, -Q].iter().enumerate() {
            e[i] = cache.get_or(format!("probe {q} {:.6} {:.6} {:.6}", pt[0], pt[1], pt[2]), || {
                let mut pp: Problem = p.clone();
                pp.nuclei.push((*q, pt));
                converged(hartree_fock(&pp, 300, 1e-11), "with a probe").energy
            });
        }
        (e[0] + e[1] - 2.0 * e0) / 2.0
    };
    let train = shell(&pos, 5.0, per, 0.0);
    let tests: Vec<(f64, Vec<[f64; 3]>)> = vec![(4.0, shell(&pos, 4.0, per, 0.37)), (6.5, shell(&pos, 6.5, per, 0.71))];
    let train_e: Vec<f64> = train.iter().map(|t| probe(*t, &mut cache)).collect();
    let test_e: Vec<(f64, Vec<([f64; 3], f64)>)> = tests.iter().map(|(d, s)| (*d, s.iter().map(|t| (*t, probe(*t, &mut cache))).collect())).collect();
    println!("  probes: {} training at 5.0 bohr, {} and {} test at 4.0 and 6.5; q {Q}", train.len(), test_e[0].1.len(), test_e[1].1.len());

    // The candidates.
    let per_atom = |cls: &[usize], a: &[f64]| -> Vec<f64> { cls.iter().map(|c| a[*c]).collect() };
    let ncl = |cls: &[usize]| cls.iter().max().unwrap() + 1;
    let mut results: Vec<(String, Vec<usize>, Vec<f64>, f64)> = Vec::new();
    for (label, cls) in [("tensor/class", sym.clone()), ("tensor/element", by_el.clone())] {
        let (a, rms) = lm(ncl(&cls), x0, &|x: &[f64]| {
            let al: Vec<f64> = x.iter().map(|l| l.exp()).collect();
            let t = tensor_of(&atom_responses(&pos, &per_atom(&cls, &al)));
            (0..9).map(|i| t[i / 3][i % 3] - hf_t[i / 3][i % 3]).collect()
        });
        results.push((label.into(), cls, a, rms));
    }
    {
        let cls = sym.clone();
        let (a, rms) = lm(ncl(&cls), x0, &|x: &[f64]| {
            let al: Vec<f64> = x.iter().map(|l| l.exp()).collect();
            let r = atom_responses(&pos, &per_atom(&cls, &al));
            (0..r.len() * 9).map(|i| r[i / 9][(i % 9) / 3][i % 3] - part[i / 9][(i % 9) / 3][i % 3]).collect()
        });
        results.push(("partition".into(), cls, a, rms));
    }
    {
        let cls = sym.clone();
        let (a, rms) = lm(ncl(&cls), x0, &|x: &[f64]| {
            let al: Vec<f64> = x.iter().map(|l| l.exp()).collect();
            let pa = per_atom(&cls, &al);
            train.iter().zip(&train_e).map(|(t, e)| (probe_energy(&pos, &pa, *t, Q) - e) / e.abs()).collect()
        });
        results.push(("probe".into(), cls, a, rms));
    }
    // probe + tensor together (owner's request, 2026-12-04): the training probes' fractional
    // residuals and the tensor's nine components relative to its mean, the tensor weighted by
    // w. Three weights, so the trade-off between the near field and the uniform field shows.
    let mean_hf = (hf_t[0][0] + hf_t[1][1] + hf_t[2][2]) / 3.0;
    for w in [1.0, 3.0, 10.0] {
        let cls = sym.clone();
        let (a, rms) = lm(ncl(&cls), x0, &|x: &[f64]| {
            let al: Vec<f64> = x.iter().map(|l| l.exp()).collect();
            let pa = per_atom(&cls, &al);
            let mut r: Vec<f64> = train.iter().zip(&train_e).map(|(t, e)| (probe_energy(&pos, &pa, *t, Q) - e) / e.abs()).collect();
            let t = tensor_of(&atom_responses(&pos, &pa));
            r.extend((0..9).map(|i| w * (t[i / 3][i % 3] - hf_t[i / 3][i % 3]) / mean_hf));
            r
        });
        results.push((format!("joint w={w}"), cls, a, rms));
    }
    // the probe fit's split, every atom scaled by one factor until the model's mean is the
    // tensor's: the shape from the near field, the size from the uniform field
    {
        let (_, cls, a, _) = results.iter().find(|r| r.0 == "probe").unwrap().clone();
        let (s, rms) = lm(1, 0.0, &|x: &[f64]| {
            let pa: Vec<f64> = per_atom(&cls, &a).iter().map(|v| v * x[0].exp()).collect();
            let t = tensor_of(&atom_responses(&pos, &pa));
            vec![(t[0][0] + t[1][1] + t[2][2]) / 3.0 - mean_hf]
        });
        results.push(("probe, scaled".into(), cls, a.iter().map(|v| v * s[0]).collect(), rms));
    }
    // pairs: E_hf(cp) - E_HL against the law's clouds, where the species has them
    if let (Ok(law), Ok(full), Ok(sel)) = (std::fs::read_to_string("law.txt"), std::fs::read_to_string(format!("full-{name}.txt")), std::fs::read_to_string(format!("pairs-{name}-sel.txt"))) {
        use phys::liquid::{extra_sites_from_text, induction_pair_energy, with_bisector_site, with_frame_sites, PairEnergy, SiteSite};
        let ss = SiteSite::from_text(&law).expect("a law");
        let bis = SiteSite::bisector_from_text(&law).map(|b| b.1);
        let frame = extra_sites_from_text(&law);
        let mut distinct: Vec<usize> = frame.iter().map(|s| s.ty).collect();
        distinct.sort();
        distinct.dedup();
        let ntypes = ss.charge.len();
        let atom_types = ntypes - bis.is_some() as usize - distinct.len();
        let refs: HashMap<usize, f64> = full.lines().filter_map(|l| {
            let t: Vec<f64> = l.split_whitespace().filter_map(|x| x.parse().ok()).collect();
            if t.len() > 11 { Some((t[0] as usize, t[11] - t[8])) } else { None }
        }).collect();
        let mut pairs: Vec<(PairEnergy, f64)> = Vec::new();
        let mut law_types: Vec<usize> = Vec::new();
        for l in sel.lines().filter(|l| !l.starts_with('#') && l.contains('|')) {
            let (h, tail) = l.split_once('|').unwrap();
            let k: usize = h.split_whitespace().next().unwrap().parse().unwrap();
            let Some(e) = refs.get(&k) else { continue };
            let t: Vec<&str> = tail.split_whitespace().collect();
            let at: Vec<(Vec3, usize)> = t.chunks(4).map(|c| (Vec3 { x: c[0].parse().unwrap(), y: c[1].parse().unwrap(), z: c[2].parse().unwrap() }, c[3].parse().unwrap())).collect();
            let n = at.len() / 2;
            law_types = at[..n].iter().map(|a| a.1).collect();
            let place = |m: &[(Vec3, usize)]| match bis {
                Some(d) => with_frame_sites(&with_bisector_site(m, atom_types, d), &frame),
                None => with_frame_sites(m, &frame),
            };
            pairs.push((PairEnergy { a: place(&at[..n]), b: place(&at[n..]), energy: 0.0 }, *e));
        }
        println!("  pairs: {} with E_hf(cp) - E_HL; the law's atom types {law_types:?}", pairs.len());
        let cls = law_types.clone();
        let (a, rms) = lm(ncl(&cls), x0, &|x: &[f64]| {
            let mut al = vec![0.0; ntypes];
            for (c, l) in x.iter().enumerate() {
                al[c] = l.exp();
            }
            pairs.iter().map(|(pe, e)| (induction_pair_energy(&al, &ss.charge, &ss.sigma, pe) - e) * 627.509).collect()
        });
        results.push(("pairs".into(), cls, a, rms));
    }

    // Review: each candidate on the tensor and on the probes it was not fitted to.
    println!("\n  {:<15} {:>8} {:>22} {:>9} {:>10} {:>10}  per-class polarisabilities (bohr^3)", "candidate", "own rms", "tensor diag (HF above)", "tensor", "test 4.0", "test 6.5");
    for (label, cls, a, rms) in &results {
        let pa = per_atom(cls, a);
        let t = tensor_of(&atom_responses(&pos, &pa));
        let trms = ((0..9).map(|i| (t[i / 3][i % 3] - hf_t[i / 3][i % 3]).powi(2)).sum::<f64>() / 9.0).sqrt();
        let score: Vec<f64> = test_e.iter().map(|(_, s)| {
            let num: f64 = s.iter().map(|(p, e)| (probe_energy(&pos, &pa, *p, Q) - e).powi(2)).sum();
            let den: f64 = s.iter().map(|(_, e)| e * e).sum();
            (num / den).sqrt()
        }).collect();
        let zero = a.iter().any(|x| *x < 0.05);
        println!("  {:<15} {:>8.3} {:>7.2} {:>6.2} {:>7.2} {:>9.3} {:>9.1}% {:>9.1}%  {}{}", label, rms, t[0][0], t[1][1], t[2][2], trms, 100.0 * score[0], 100.0 * score[1], a.iter().map(|x| format!("{x:.3}")).collect::<Vec<_>>().join(" "), if zero { "  (a class near zero)" } else { "" });
    }
    println!("  (own rms: tensor bohr^3; partition bohr^3 per element; probe fractional; pairs kcal/mol. test: rms error relative to the rms reference energy)");
}
