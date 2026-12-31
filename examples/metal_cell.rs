//! Cells of a metal or an alloy out of a file: energies, and forces, with levels filled in part.
//!
//! ```sh
//! RELATIVISTIC=1 cargo run --profile fast --example metal_cell -- CELLS.txt OUT.txt TOLERANCE CUT WIDTH RADIAL,ANGULAR,LMAX WAVES [NAME..]
//! ```
//! `CELLS.txt` holds, for each cell, a line `cell NAME A B C` (sides, bohr), or `cell NAME A B C XY XZ YZ` of one that leans
//! (`Cell::leaning`), and a line `Z X Y Z` (bohr) an atom.
//! `WAVES` is `i,j,k@q`, the waves `(n + q) / i` of a turn along each side (`smeared::waves`), `none` for functions that repeat,
//! or `apart:D@q`: along each side as many as keep neighbouring waves no further apart than `D` radians a bohr, so that cells of different sizes are
//! asked as finely. With `@half` the grid is `(n + 1/2) / i`, less the waves that are others' turned about: a way
//! and its opposite are one, whatever the atoms, by the running of time.
//! A cell already in `OUT` under the same settings is skipped. `FORCES=1` for forces, a line an atom after the cell's.
//! `DENSER=i,j,k@q` asks a finer grid of the finished density's potential (`smeared::denser`), the crystal's symmetry
//! taken out (`apart:D@q` for `D` radians a bohr between them, on any cell): ` | denser waves N free F cold C heat H fermi M` at the line's end.
//! `runs/e8f/heavy/copper-tin.md`.
#[path = "heavy/common.rs"]
mod common;
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::sampled::smeared::{standing, waves};
use phys::electrons::linear::{solve, solve_with_gradient, Inverse, Periodic, Settings};
use phys::electrons::molecule::{use_basis, Molecule};
use std::io::Write;

/// How many waves along each side are no further apart than `apart`: the planes a side goes between say how far they are.
fn no_further(apart: f64, cell: &Cell) -> [usize; 3] {
    cell.apart().map(|a| (2.0 * std::f64::consts::PI / (a * apart) - 1e-9).ceil().max(1.0) as usize)
}

/// The waves asked for, for this cell.
fn waves_of(said: &str, cell: &Cell) -> Vec<[f64; 3]> {
    if said == "none" {
        return Vec::new();
    }
    let (times, by) = said.split_once('@').expect("i,j,k@q");
    let times: [usize; 3] = if let Some(apart) = times.strip_prefix("apart:") {
        let apart: f64 = apart.parse().unwrap();
        let whole = if by == "half" { 1.0 } else { 2.0 };
        let mut times = no_further(whole * apart, cell);
        // With an odd number along every side one wave is its own opposite, which none may be (below).
        if by == "half" && times.iter().all(|n| n % 2 == 1) && times != [1; 3] {
            let between = cell.apart();
            let k = (0..3).min_by(|&a, &b| between[a].total_cmp(&between[b])).expect("three");
            times[k] += 1;
        }
        times
    } else {
        times.split(',').map(|x| x.parse().unwrap()).collect::<Vec<_>>().try_into().expect("three")
    };
    if by != "half" {
        return waves(times, by.parse().unwrap());
    }
    // `q` and `-q` are one way. `(n + 1/2) / N` turned about is `(N - 1 - n + 1/2) / N`.
    let all = waves(times, 0.5);
    let place = |q: &[f64; 3]| -> usize { (0..3).fold(0, |s, k| s * times[k] + (q[k] * times[k] as f64 - 0.5).round() as usize) };
    let about = |q: &[f64; 3]| q.map(|x| 1.0 - x);
    let once: Vec<[f64; 3]> = all.iter().copied().filter(|q| place(q) <= place(&about(q))).collect();
    // One that is its own opposite counts half what the others do; every way has one share, so there the grid is left whole.
    if once.iter().any(|q| place(q) == place(&about(q))) && once.len() > 1 { all } else { once }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the cells");
    let (tolerance, cut, width) = (a[2].parse::<f64>().unwrap(), a[3].parse::<f64>().unwrap(), a[4].parse::<f64>().unwrap());
    let grid: Vec<usize> = a[5].split(',').map(|x| x.parse().unwrap()).collect();
    let (said, only) = (&a[6], &a[7..]);
    let forces = std::env::var_os("FORCES").is_some();
    let relativistic = common::relativistic();
    let mut cells: Vec<(String, Cell, Vec<(u32, [f64; 3])>)> = Vec::new();
    for line in text.lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        let three = |w: &[&str]| -> [f64; 3] { std::array::from_fn(|k| w[k].parse().expect("a number")) };
        match w.first() {
            None => {}
            Some(x) if x.starts_with('#') => {}
            Some(&"cell") => cells.push((w[1].to_string(), if w.len() > 5 { Cell::leaning(three(&w[2..]), three(&w[5..])) } else { Cell::of(three(&w[2..])) }, Vec::new())),
            Some(z) => cells.last_mut().expect("a cell first").2.push((z.parse().expect("an element"), three(&w[1..]))),
        }
    }
    let mut elements: Vec<u32> = cells.iter().flat_map(|c| c.2.iter().map(|x| x.0)).collect();
    elements.sort_unstable();
    elements.dedup();
    for z in elements {
        use_basis(common::basis_of(z, tolerance), Functional::Pbe);
    }
    let asked = std::env::var("DENSER").map_or(String::new(), |d| format!(" denser {d}"));
    let head = format!("{tolerance:e} {cut} {width} {} {said}{}{asked}", a[5], if relativistic { " relativistic" } else { "" });
    for (name, cell, atoms) in &cells {
        if !only.is_empty() && !only.contains(name) {
            continue;
        }
        let tag = format!("cell {name} | {head} |");
        if std::fs::read_to_string(&a[1]).is_ok_and(|t| t.lines().any(|l| l.starts_with(&tag) && (!forces || l.contains(" forces")))) {
            continue;
        }
        let clock = std::time::Instant::now();
        let n = atoms.len();
        let mut p = Molecule { z: atoms.iter().map(|x| x.0).collect(), positions: atoms.iter().map(|x| x.1).collect(), charge: 0, unpaired: 0 }.problem_of(Functional::Pbe, None, None, relativistic);
        p.without_primitives_below(cut);
        (p.radial, p.theta, p.sizes) = (grid[0], grid[1], vec![2.0; n]);
        let ways = waves_of(said, cell);
        let denser: Vec<(String, Vec<([f64; 3], f64)>)> = std::env::var("DENSER").unwrap_or_default().split_whitespace().map(|d| {
            let (times, by) = d.split_once('@').expect("i,j,k@q");
            let times: [usize; 3] = match times.strip_prefix("apart:") {
                Some(apart) => no_further(apart.parse().unwrap(), cell),
                None => times.split(',').map(|x| x.parse().unwrap()).collect::<Vec<_>>().try_into().expect("three"),
            };
            let of: Vec<(f64, [f64; 3])> = atoms.iter().map(|(z, x)| (*z as f64, *x)).collect();
            (d.to_string(), standing(times, by.parse().unwrap(), cell, &of))
        }).collect();
        assert!(denser.len() < 2, "one finer grid a solve");
        let settings = Settings {
            inverse: Inverse::WithoutRedundant(1e-8),
            grid_coulomb: Some(PoissonSpec { radial: grid[0], theta: grid[1], lmax: grid[2], matrix_radial: grid[0], ..PoissonSpec::default() }),
            periodic: Some(Periodic::new(*cell, 1.5)),
            waves: ways.clone(),
            smearing: width,
            together: !ways.is_empty() && std::env::var_os("APART").is_none(),
            denser: denser.iter().flat_map(|d| d.1.clone()).collect(),
            ..Settings::default()
        };
        let (s, r, g) = if forces { let (s, r, g) = solve_with_gradient(&p, 25, 1e-7, &settings); (s, r, Some(g)) } else { let (s, r) = solve(&p, 25, 1e-7, &settings); (s, r, None) };
        let m = r.smeared.as_ref().expect("smeared");
        let peak = std::fs::read_to_string("/proc/self/status").ok().and_then(|t| t.lines().find(|l| l.starts_with("VmHWM")).and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok())).unwrap_or(0.0) / 1048576.0;
        let mut out = format!(
            "{tag} atoms {n} ways {} free {:.8} cold {:.8} heat {:.6} fermi {:.5} settled {} full {} coarse {} left {:.1e} functions {} kept {} {:.0} s {peak:.1} GB{}{}\n",
            ways.len().max(1), s.energy, m.cold, m.heat, m.fermi, s.converged, s.iterations, r.coarse_steps, m.left, s.density_alpha.n, s.kept, clock.elapsed().as_secs_f64(), if forces { " forces" } else { "" },
            m.denser.as_ref().map_or(String::new(), |d| format!(" | denser waves {} free {:.8} cold {:.8} heat {:.6} fermi {:.5}", denser[0].1.len(), d.free, d.cold, d.heat, d.fermi))
        );
        print!("{out}");
        for g in g.iter().flatten() {
            // The force, the slope turned about.
            out += &format!("  {:.8} {:.8} {:.8}\n", -g[0], -g[1], -g[2]);
        }
        std::fs::OpenOptions::new().create(true).append(true).open(&a[1]).unwrap().write_all(out.as_bytes()).unwrap();
    }
}
