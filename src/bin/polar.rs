//! A molecule's polarisability from its own electrons, and the atomic
//! polarisabilities that reproduce it — `docs/PLAY.md` Phase 6, E8a.
//!
//! ```sh
//! cargo run --release --bin phys-polar -- water [field step, default 0.002]
//! ```
//!
//! The molecule at the shape its growth relaxed it to (`grow-<name>.state`),
//! Hartree-Fock and MP2 energies in 19 uniform fields, the tensor from their
//! second differences (`electrons::hf::polarisabilities`). Then the induced-
//! dipole model's atomic polarisabilities, one per symmetry class of atom, found
//! by least squares so that the model's molecular tensor
//! (`induction::molecular_polarisability`: the atoms' dipoles coupled by the
//! screened dipole-dipole tensor) is the MP2 tensor. Writes
//! `polar-<name>.txt`: one `alpha <class> <value>` line per class, which a law's
//! text may carry.

use phys::electrons::functional::Functional;
use phys::electrons::grow::{equivalent_atoms, Resume};
use phys::electrons::hf::{energy_in_field, frozen_core, polarisabilities_from};
use phys::electrons::molecule::Molecule;
use phys::induction::{molecular_polarisability, PolSite};
use phys::math::Vec3;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let name = args.first().cloned().unwrap_or_else(|| "water".into());
    let step: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(0.002);
    let z: Vec<u32> = phys::pairs::atoms_of(&name);
    let state = Resume::from_text(&std::fs::read_to_string(format!("grow-{name}.state")).expect("a growth state")).expect("readable");
    let mol = Molecule { z: z.clone(), positions: state.positions.clone(), charge: 0, unpaired: 0 };
    let types = equivalent_atoms(&mol);
    let mut p = mol.problem(Functional::Pbe);
    // `PHYS_BASIS_CUT=a` leaves out every primitive below exponent `a`, and
    // `PHYS_BASIS_DEDUP=1` the single primitives that repeat a contracted shell's
    // (`Basis::without_below`, `Basis::without_repeats`): for measuring what those
    // functions are worth to the polarisability (`runs/e8f/hogg/basis-cut.md`).
    // The basis size is in the fields file's key, so a cut basis never reads an
    // uncut one's fields; run it in a directory of its own, since a key that
    // does not match starts the file afresh.
    if let Some(cut) = std::env::var("PHYS_BASIS_CUT").ok().and_then(|v| v.parse::<f64>().ok()) {
        p.basis = p.basis.cut_by(cut, &std::env::var("PHYS_BASIS_DROP").unwrap_or_default());
        p.guess = None;
    }
    if std::env::var_os("PHYS_BASIS_DEDUP").is_some() {
        p.basis = p.basis.without_repeats();
        p.guess = None;
    }
    let all: Vec<usize> = (0..z.len()).collect();
    let frozen = frozen_core(&z, &all);
    println!("{name}: {} functions, field step {step}, {frozen} frozen cores", p.basis.size);
    let t = std::time::Instant::now();
    // `--target xx,yy,zz,xy` (bohr^3): the MP2 tensor already measured, to refit the
    // atoms' polarisabilities under another dipole width (`PHYS_IND_WIDTH`) without
    // the fields being run again.
    let target: Option<Vec<f64>> = args.iter().position(|a| a == "--target").and_then(|i| args.get(i + 1)).map(|v| v.split(',').filter_map(|x| x.parse().ok()).collect());
    let (hf, mp2) = match &target {
        Some(v) if v.len() == 4 => {
            let m = [[v[0], v[3], 0.0], [v[3], v[1], 0.0], [0.0, 0.0, v[2]]];
            (m, m)
        }
        _ => {
            // Breakpoints: each field's two energies go to `polar-<name>.fields` the moment
            // they are solved, as exact bit patterns, and a field already there is read back
            // rather than solved again. A run cut off by a usage limit, an idle session or a
            // timeout therefore loses at most the field it was in (a large molecule's whole run
            // was 24 to 48 hours and was lost outright, more than once). The record is kept
            // only for the same basis, step, frozen cores and geometry, and the arithmetic of
            // `polarisabilities_from` is the same either way, so a resumed tensor is bit for bit
            // the uninterrupted one.
            let path = format!("polar-{name}.fields");
            let key = format!(
                "key {} {:016x} {} {}",
                p.basis.size,
                step.to_bits(),
                frozen,
                state.positions.iter().flat_map(|r| r.iter()).map(|x| format!("{:016x}", x.to_bits())).collect::<Vec<_>>().join("")
            );
            let mut done: std::collections::HashMap<[u64; 3], (f64, f64)> = std::collections::HashMap::new();
            if let Ok(text) = std::fs::read_to_string(&path) {
                let mut lines = text.lines();
                if lines.next() == Some(key.as_str()) {
                    for l in lines {
                        let w: Vec<u64> = l.split_whitespace().filter_map(|s| u64::from_str_radix(s, 16).ok()).collect();
                        if w.len() == 5 {
                            done.insert([w[0], w[1], w[2]], (f64::from_bits(w[3]), f64::from_bits(w[4])));
                        }
                    }
                }
            }
            // `--fields 8,9,10 --part a`: solve only those fields (by the order
            // `polarisabilities_from` asks for them: 0 the zero field, 1-6 the
            // axes, 7-18 the corners) into `polar-<name>.part-<a>.fields`, and
            // stop. Several machines can then share one molecule's fields, each
            // writing its own file so that no merge overwrites another's; a run
            // without `--fields` reads every part file with the same key as well
            // as its own, so once all are in it solves nothing and goes straight
            // to the tensor and the split.
            let only: Option<Vec<usize>> = args.iter().position(|a| a == "--fields").and_then(|i| args.get(i + 1)).map(|v| v.split(',').filter_map(|x| x.parse().ok()).collect());
            let part = args.iter().position(|a| a == "--part").and_then(|i| args.get(i + 1)).cloned();
            let prefix = format!("polar-{name}.part-");
            if let Ok(dir) = std::fs::read_dir(".") {
                let mut parts: Vec<String> = dir.filter_map(|e| e.ok()).map(|e| e.file_name().to_string_lossy().into_owned()).filter(|f| f.starts_with(&prefix) && f.ends_with(".fields")).collect();
                parts.sort();
                for f in parts {
                    if let Ok(text) = std::fs::read_to_string(&f) {
                        let mut lines = text.lines();
                        if lines.next() == Some(key.as_str()) {
                            for l in lines {
                                let w: Vec<u64> = l.split_whitespace().filter_map(|s| u64::from_str_radix(s, 16).ok()).collect();
                                if w.len() == 5 {
                                    done.insert([w[0], w[1], w[2]], (f64::from_bits(w[3]), f64::from_bits(w[4])));
                                }
                            }
                        }
                    }
                }
            }
            let path = match &part {
                Some(tag) if only.is_some() => format!("{prefix}{tag}.fields"),
                _ => path,
            };
            if !std::path::Path::new(&path).exists() || std::fs::read_to_string(&path).map(|t| t.lines().next() != Some(key.as_str())).unwrap_or(true) {
                std::fs::write(&path, format!("{key}\n")).expect("the breakpoint file can be written");
            }
            println!("  {} of 19 fields already solved; writing to {path}{}", done.len(), only.as_ref().map(|o| format!(", this run solves fields {o:?}")).unwrap_or_default());
            let mut index = 0usize;
            let tensors = polarisabilities_from(step, |f| {
                let k = [f[0].to_bits(), f[1].to_bits(), f[2].to_bits()];
                let this = index;
                index += 1;
                if let Some(e) = done.get(&k) {
                    return *e;
                }
                if only.as_ref().is_some_and(|o| !o.contains(&this)) {
                    return (0.0, 0.0);
                }
                let e = energy_in_field(&p, frozen, f);
                use std::io::Write;
                let mut file = std::fs::OpenOptions::new().append(true).open(&path).expect("the breakpoint file");
                writeln!(file, "{:016x} {:016x} {:016x} {:016x} {:016x}", k[0], k[1], k[2], e.0.to_bits(), e.1.to_bits()).expect("a breakpoint written");
                file.sync_all().ok();
                println!("  field {this} ({:+.4} {:+.4} {:+.4}) solved, {:.0} s", f[0], f[1], f[2], t.elapsed().as_secs_f64());
                done.insert(k, e);
                e
            });
            if only.is_some() {
                println!("  part done: fields {:?} solved", only.unwrap());
                return;
            }
            tensors
        }
    };
    println!("  19 fields in {:.0} s (dipole width scale {})", t.elapsed().as_secs_f64(), phys::induction::dipole_width_scale());
    let mean = |a: &[[f64; 3]; 3]| (a[0][0] + a[1][1] + a[2][2]) / 3.0;
    for (label, a) in [("Hartree-Fock", &hf), ("MP2", &mp2)] {
        println!("  {label}: mean {:.4} bohr^3, diagonal {:.4} {:.4} {:.4}, off-diagonal {:.1e} {:.1e} {:.1e}", mean(a), a[0][0], a[1][1], a[2][2], a[0][1], a[0][2], a[1][2]);
    }
    // Atomic polarisabilities, one per class, by Levenberg-Marquardt on logs.
    let classes = types.iter().max().map(|m| m + 1).unwrap_or(1);
    let sites = |alpha: &[f64]| -> Vec<PolSite> { state.positions.iter().zip(&types).map(|(r, t)| PolSite { pos: Vec3 { x: r[0], y: r[1], z: r[2] }, alpha: alpha[*t] }).collect() };
    let residual = |logs: &[f64]| -> Vec<f64> {
        let alpha: Vec<f64> = logs.iter().map(|l| l.exp()).collect();
        let m = molecular_polarisability(&sites(&alpha));
        (0..3).flat_map(|i| (0..3).map(move |j| (i, j))).map(|(i, j)| m[i][j] - mp2[i][j]).collect()
    };
    let mut x = vec![(mean(&mp2) / z.len() as f64).ln(); classes];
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
            // (J^T J + lambda diag) dx = J^T r, by Gaussian elimination.
            let mut a = vec![0.0; classes * classes];
            let mut b = vec![0.0; classes];
            for p_ in 0..classes {
                for q in 0..classes {
                    a[p_ * classes + q] = (0..r.len()).map(|i| jac[i][p_] * jac[i][q]).sum::<f64>();
                }
                a[p_ * classes + p_] *= 1.0 + lambda;
                b[p_] = (0..r.len()).map(|i| jac[i][p_] * r[i]).sum::<f64>();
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
            // A class the tensor no longer feels (its polarisability driven to ~0, e^-37 for
            // diethyl ether's oxygen) has a zero Jacobian column, so its pivot is exactly 0
            // and the step 0/0. A non-finite step is refused like one that does not lower the
            // cost; the model is never evaluated at it (a NaN there once looped for ever).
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
    let alpha: Vec<f64> = x.iter().map(|l| l.exp()).collect();
    let fitted = molecular_polarisability(&sites(&alpha));
    println!("  atomic polarisabilities by class {alpha:?} bohr^3 (classes {types:?}); the model's tensor: mean {:.4}, diagonal {:.4} {:.4} {:.4}; residual rms {:.2e}", mean(&fitted), fitted[0][0], fitted[1][1], fitted[2][2], (c / 9.0).sqrt());
    let mut text = String::new();
    for (t, a) in alpha.iter().enumerate() {
        text += &format!("alpha {t} {a:e}\n");
    }
    std::fs::write(format!("polar-{name}.txt"), text).expect("the polarisabilities written");
    println!("  written to polar-{name}.txt");
}
