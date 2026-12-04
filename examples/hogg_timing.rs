//! How the cost of one Kohn-Sham solve grows with the number of water molecules in it,
//! measured for Hogg Method 1 (`runs/e8f/hogg-method-1.html`, "The cost, and the route to
//! closing it"), where one solve of a 64-water box was put at about three weeks by scaling
//! one ethanol Hartree-Fock solve by the cube of the basis. This measures it instead.
//!
//! ```sh
//! cargo build --release --example hogg_timing
//! target/release/examples/hogg_timing SNAPSHOT TAG [--centre I] [--sizes 1,2,4,8,16,32]
//!     [--out runs/e8f/hogg/timing.txt] [--limit-s 10800] [--push BRANCH]
//! ```
//!
//! Each size is a cluster of the `N` molecules nearest molecule `I` (default 0) of a
//! snapshot, cut by `pairs::Snapshot::cluster` (nearest image, so every cluster is in one
//! piece), so each cluster contains every smaller one. Each size is solved in a child
//! process of its own (`--one N`) so that the peak resident memory read from
//! `/proc/self/status` (`VmHWM`) is that size's alone. The solve is exactly what the engine
//! does for a molecule: `Molecule::problem(Functional::Pbe)`, then `scf::solve(&p, 200,
//! 1e-10)`, the iteration cap and tolerance every caller in `src/` uses.
//!
//! **Breakpoints** (`runs/e8f/fleet/ORCHESTRATOR.md`): each size's line is appended to the
//! output file the moment it finishes, keyed by `TAG` and size, and a size already in the
//! file is skipped on a rerun. With `--push BRANCH` the file is committed and pushed after
//! each size.
//!
//! **Stopping.** After each size the next one's time is predicted from the local trend (the
//! exponent between the last two measured sizes, applied to a doubling), and likewise its
//! peak memory. If the time exceeds `--limit-s` (default three hours) or the memory exceeds
//! the machine's `MemTotal`, the prediction is written as a `predicted` line instead of
//! running it, and the run stops.

use phys::electrons::functional::Functional;
use phys::electrons::molecule::Molecule;
use phys::electrons::scf::solve;
use phys::pairs::Snapshot;
use std::io::Write;
use std::process::Command;
use std::time::Instant;

fn status_kb(field: &str) -> f64 {
    let text = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    text.lines()
        .find(|l| l.starts_with(field))
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|v| v.parse().ok())
        .unwrap_or(f64::NAN)
}

fn mem_total_gb() -> f64 {
    let text = std::fs::read_to_string("/proc/meminfo").unwrap_or_default();
    text.lines()
        .find(|l| l.starts_with("MemTotal:"))
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|v| v.parse::<f64>().ok())
        .map(|kb| kb / 1024.0 / 1024.0)
        .unwrap_or(f64::NAN)
}

/// One size, in this process: the line to append, without the tag.
fn one(snapshot: &str, centre: usize, size: usize) -> String {
    let snap = Snapshot::load(snapshot, 3);
    let mols = snap.cluster(centre, size);
    let ids: Vec<usize> = mols.iter().map(|(i, _)| *i).collect();
    // The snapshot's molecules are oxygen then two hydrogens; check rather than assume.
    for (i, m) in &mols {
        for h in &m[1..] {
            let d = (*h - m[0]).norm();
            assert!((1.6..2.1).contains(&d), "molecule {i}: an O-H distance of {d} bohr; atom order is not O, H, H");
        }
    }
    let z: Vec<u32> = (0..size).flat_map(|_| [8u32, 1, 1]).collect();
    let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
    let molecule = Molecule { z, positions, charge: 0, unpaired: 0 };
    let wall = Instant::now();
    let problem = molecule.problem(Functional::Pbe);
    let setup = wall.elapsed().as_secs_f64();
    let functions = problem.basis.size;
    let auxiliary = problem.auxiliary.as_ref().map(|b| b.size).unwrap_or(0);
    eprintln!("size {size}: molecules {ids:?}; {functions} functions, {auxiliary} auxiliary; problem built in {setup:.1} s");
    let s = solve(&problem, 200, 1e-10);
    let total = wall.elapsed().as_secs_f64();
    let peak_gb = status_kb("VmHWM:") / 1024.0 / 1024.0;
    let t = s.timing;
    format!(
        "{size} functions {functions} aux {auxiliary} converged {} iterations {} total_s {total:.2} setup_s {setup:.2} integrals_s {:.2} grid_s {:.2} coulomb_s {:.2} xc_s {:.2} diag_s {:.2} peak_gb {peak_gb:.3} energy {:.10} kept {} molecules {}",
        s.converged,
        s.iterations,
        t[0],
        t[1],
        t[2],
        t[3],
        t[4],
        s.energy,
        s.kept,
        ids.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(","),
    )
}

/// A value after `key` on a result line.
fn field(line: &str, key: &str) -> Option<f64> {
    let w: Vec<&str> = line.split_whitespace().collect();
    w.iter().position(|x| *x == key).and_then(|i| w.get(i + 1)).and_then(|v| v.parse().ok())
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let flag = |f: &str| args.iter().position(|a| a == f).and_then(|i| args.get(i + 1)).cloned();
    let snapshot = args.first().cloned().expect("a snapshot file");
    let centre: usize = flag("--centre").and_then(|s| s.parse().ok()).unwrap_or(0);
    if let Some(n) = flag("--one").and_then(|s| s.parse().ok()) {
        println!("{}", one(&snapshot, centre, n));
        return;
    }
    // `--table N`: how much of size N's three-centre table the memory budget lets
    // `scf::solve` store (the rest is rebuilt on every Coulomb build), and nothing else.
    if let Some(n) = flag("--table").and_then(|s| s.parse::<usize>().ok()) {
        use phys::electrons::scf::{free_physical_memory, table_budget, Fitted};
        let snap = Snapshot::load(&snapshot, 3);
        let mols = snap.cluster(centre, n);
        let z: Vec<u32> = (0..n).flat_map(|_| [8u32, 1, 1]).collect();
        let positions: Vec<[f64; 3]> = mols.iter().flat_map(|(_, m)| m.iter().map(|v| [v.x, v.y, v.z])).collect();
        let p = Molecule { z, positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
        let free = free_physical_memory();
        let budget = table_budget(free, std::env::var("PHYS_TABLE_RAM_FRACTION").ok().as_deref());
        let (s, _, _) = phys::electrons::integrals::one_electron(&p.basis, &p.nuclei);
        let t = Instant::now();
        let fit = Fitted::new(&p.basis, p.auxiliary.as_ref().expect("an auxiliary basis"), &s);
        println!(
            "size {n}: {} functions; free {:.2} GB, budget {:.2} GB; stored fraction {:.4}; built in {:.1} s; peak {:.2} GB",
            p.basis.size,
            free.unwrap_or(0) as f64 / 1e9,
            budget as f64 / 1e9,
            fit.stored_fraction(),
            t.elapsed().as_secs_f64(),
            status_kb("VmHWM:") / 1024.0 / 1024.0
        );
        return;
    }
    let tag = args.get(1).cloned().expect("a tag naming the snapshot");
    let sizes: Vec<usize> = flag("--sizes").unwrap_or_else(|| "1,2,4,8,16,32".into()).split(',').map(|s| s.parse().expect("a size")).collect();
    let out = flag("--out").unwrap_or_else(|| "runs/e8f/hogg/timing.txt".into());
    let limit: f64 = flag("--limit-s").and_then(|s| s.parse().ok()).unwrap_or(10800.0);
    let push = flag("--push");
    let mem_gb = mem_total_gb();
    if let Some(dir) = std::path::Path::new(&out).parent() {
        std::fs::create_dir_all(dir).ok();
    }
    let commit = |msg: &str| {
        let Some(branch) = &push else { return };
        let ok = |c: &mut Command| c.status().map(|s| s.success()).unwrap_or(false);
        ok(Command::new("git").args(["add", &out]));
        ok(Command::new("git").args(["commit", "-q", "-m", msg]));
        for attempt in 0..4 {
            if ok(Command::new("git").args(["push", "-q", "-u", "origin", branch])) {
                return;
            }
            std::thread::sleep(std::time::Duration::from_secs(2 << attempt));
        }
        eprintln!("push failed; the line is committed locally");
    };
    for &size in &sizes {
        let have = std::fs::read_to_string(&out).unwrap_or_default();
        let mine: Vec<&str> = have.lines().filter(|l| l.split_whitespace().next() == Some(tag.as_str())).collect();
        if mine.iter().any(|l| l.split_whitespace().nth(1) == Some(&size.to_string()) && !l.contains(" predicted ")) {
            eprintln!("{tag} size {size}: already in {out}");
            continue;
        }
        if mine.iter().any(|l| l.contains(" predicted ")) {
            eprintln!("{tag}: a prediction is already recorded; stopping");
            return;
        }
        // The trend from the last two measured sizes, if there are two.
        let measured: Vec<(f64, f64, f64)> = mine
            .iter()
            .filter_map(|l| Some((l.split_whitespace().nth(1)?.parse().ok()?, field(l, "total_s")?, field(l, "peak_gb")?)))
            .collect();
        if measured.len() >= 2 {
            let (n1, t1, m1) = measured[measured.len() - 2];
            let (n2, t2, m2) = measured[measured.len() - 1];
            let r = (size as f64 / n2).ln();
            let p_t = (t2 / t1).ln() / (n2 / n1).ln();
            let p_m = (m2 / m1).ln() / (n2 / n1).ln();
            let t_next = t2 * (p_t * r).exp();
            let m_next = m2 * (p_m * r).exp();
            if t_next > limit || m_next > mem_gb {
                let line = format!(
                    "{tag} {size} predicted total_s {t_next:.0} peak_gb {m_next:.2} from sizes {n1} and {n2}: time exponent {p_t:.3}, memory exponent {p_m:.3}; limit {limit:.0} s, machine {mem_gb:.1} GB; not run"
                );
                let mut f = std::fs::OpenOptions::new().create(true).append(true).open(&out).expect("the output file");
                writeln!(f, "{line}").ok();
                f.sync_all().ok();
                eprintln!("{line}");
                commit(&format!("Hogg timing: {tag} {size} molecules predicted, not run\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\nClaude-Session: https://claude.ai/code/session_016vymdw29j7tWkpKZ16EGLW"));
                return;
            }
            eprintln!("{tag} size {size}: predicted {t_next:.0} s and {m_next:.2} GB; running");
        }
        let child = Command::new(std::env::current_exe().expect("this program"))
            .args([snapshot.as_str(), "--centre", &centre.to_string(), "--one", &size.to_string()])
            .stderr(std::process::Stdio::inherit())
            .output()
            .expect("the child ran");
        assert!(child.status.success(), "size {size} failed: {:?}", child.status);
        let body = String::from_utf8_lossy(&child.stdout);
        let body = body.lines().last().expect("a result line");
        let line = format!("{tag} {body}");
        let mut f = std::fs::OpenOptions::new().create(true).append(true).open(&out).expect("the output file");
        writeln!(f, "{line}").ok();
        f.sync_all().ok();
        println!("{line}");
        commit(&format!("Hogg timing: {tag} {size} molecules measured\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\nClaude-Session: https://claude.ai/code/session_016vymdw29j7tWkpKZ16EGLW"));
    }
}
