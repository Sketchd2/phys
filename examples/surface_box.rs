//! The electrons' energy and forces for listed arrangements of nuclei: what a
//! stored energy surface is learned from (`runs/e8f/hogg/surface.md`).
//!
//! PBE in the engine's own basis cut at 0.1, every function kept and the
//! redundant combinations left out (`Inverse::WithoutRedundant(1e-8)`), from
//! the free atoms' densities. An edge of 0 is an isolated molecule.
//!
//! ```sh
//! cargo run --release --example surface_box -- BOXES.txt OUT ID...
//! ```
//! An `ID` stands for every arrangement whose name starts with it; `partner/NAME`
//! among them adds dispersion with that exchange partner (`pair_partners.rs`).
//! `BOXES.txt` holds, for each arrangement, `box ID EDGE ATOMS` and then a line
//! `Z x y z` an atom, in bohr; `EDGE` is `a,b,c` for a box that is not a cube. Each result goes to `OUT/ID.txt` when it is done;
//! one already there is skipped, and one cut off resumes from its breakpoint,
//! so the same command is simply run again.
use phys::electrons::functional::Functional;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::poisson::PoissonSpec;
use phys::electrons::linear::vdw_far::FarSpec;
use phys::electrons::linear::sampled::FACES;
use phys::electrons::linear::{solve, solve_with_gradient, Coarse, Finish, Inverse, Periodic, Settings, Start};
use phys::electrons::molecule::Molecule;
use phys::electrons::vdw::{NonlocalSpec, PARTNERS};
use std::fmt::Write;

pub fn main() {
    // SINGLE=1 makes the matrices of changes in single precision, on the processor.
    if std::env::var_os("SINGLE").is_some() {
        phys::electrons::linear::follow::set_matrix_engine(Some(std::sync::Arc::new(phys::electrons::linear::follow::SinglePrecision)));
    }
    let a: Vec<String> = std::env::args().skip(1).collect();
    let text = std::fs::read_to_string(&a[0]).expect("the arrangements");
    std::fs::create_dir_all(&a[1]).expect("a directory for the results");
    let mut lines = text.lines();
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split_whitespace().collect();
        assert_eq!(h[0], "box");
        let (id, edge, n) = (h[1], h[2], h[3].parse::<usize>().expect("a count"));
        // One edge for a cube, or `a,b,c`.
        let sides: Vec<f64> = edge.split(',').map(|x| x.parse().expect("an edge")).collect();
        let cell = Cell::of(if let [a, b, c] = sides[..] { [a, b, c] } else { [sides[0]; 3] });
        let atoms: Vec<Vec<f64>> = lines.by_ref().take(n).map(|l| l.split_whitespace().map(|x| x.parse().expect("a number")).collect()).collect();
        let done = format!("{}/{id}.txt", a[1]);
        if !a[2..].iter().any(|w| id.starts_with(w.as_str())) || std::path::Path::new(&done).exists() {
            continue;
        }
        let clock = std::time::Instant::now();
        // TOL=1e-6 is what the surface's boxes are solved to; this is for a check of them.
        let tolerance: f64 = std::env::var("TOL").map_or(1e-9, |t| t.parse().expect("a tolerance"));
        let z = atoms.iter().map(|x| x[0] as u32).collect();
        let molecule = Molecule { z, positions: atoms.iter().map(|x| [x[1], x[2], x[3]]).collect(), charge: 0, unpaired: 0 };
        // SMALL=1 keeps each atom's own orbitals and their contracted responses and
        // leaves the primitives out: a cheap level to learn from first (`cheaper.md`).
        let none = vec![Vec::new(); n];
        // RELATIVISTIC=1 for relativity in the bases and the operator (E10), whatever the engine's own default is; 0 for none.
        let relativistic = std::env::var("RELATIVISTIC").map_or(phys::electrons::dressed::BY_DEFAULT, |r| r != "0");
        let mut p = molecule.problem_of(Functional::Pbe, std::env::var_os("SMALL").is_some().then_some(&none[..]), None, relativistic);
        // CUT=x and REDUNDANT=x for other basis cuts and another line between functions that add
        // something and those the others make: to see what an energy owes to either.
        let given = |name: &str, or: f64| std::env::var(name).map_or(or, |v| v.parse().expect("a number"));
        p.without_primitives_below(given("CUT", 0.1));
        // `partner/rev-df2` among the names for dispersion in the field, with that exchange.
        if let Some(name) = a[2..].iter().find_map(|w| w.strip_prefix("partner/")) {
            let (_, functional, z_ab) = *PARTNERS.iter().find(|p| p.0 == name).unwrap_or_else(|| panic!("no partner {name}"));
            p.functional = functional;
            // Its far part through the reciprocal lattice (`children/dispersion.md`), the
            // owner's decision of 2026-12-26; FAR=0 for every pair one by one.
            let far = std::env::var("FAR").map_or(true, |f| f != "0").then(FarSpec::default);
            p.nonlocal = Some(NonlocalSpec { far, ..NonlocalSpec::smooth(z_ab) });
            // NL=radial,angular for the dispersion's grid.
            if let (Ok(g), Some(nl)) = (std::env::var("NL"), &mut p.nonlocal) {
                let g: Vec<usize> = g.split(',').map(|x| x.parse().expect("a count")).collect();
                (nl.radial, nl.theta) = (g[0], g[1]);
            }
        }
        // GRID=radial,angular,lmax[,the exchange-correlation grid's radial] for other grids.
        let mut spec = PoissonSpec::default();
        if let Ok(g) = std::env::var("GRID") {
            let g: Vec<usize> = g.split(',').map(|x| x.parse().expect("a count")).collect();
            (p.radial, p.theta) = (*g.get(3).unwrap_or(&g[0]), g[1]);
            spec = PoissonSpec { radial: g[0], theta: g[1], lmax: g[2], matrix_radial: g[0], ..spec };
        }
        // FULL=1 iterates on the full grid throughout.
        let coarse = if std::env::var_os("FULL").is_some() { Coarse::Never } else { Coarse::Derived };
        // TURNS=faces has the functions also change sign from cell to cell along each two of
        // its sides (`linear::sampled`), which leaves a box's electrons only the images at its
        // corners; or the ways themselves, `x`, `xy,xz,yz`. Such a solve keeps no breakpoint.
        // An isolated molecule has no cells to turn between, whatever is said for the boxes beside it.
        let turns: Vec<[bool; 3]> = match std::env::var("TURNS").as_deref() {
            _ if sides[0] == 0.0 => Vec::new(),
            // None that turn, by the solver for those that do: it holds less (`Settings::once`).
            Ok("none") => Vec::new(),
            Ok("faces") => FACES.to_vec(),
            Ok(ways) => ways.split(',').map(|w| {
                assert!(!w.is_empty() && w.chars().all(|c| "xyz".contains(c)), "a way of turning is some of x, y and z");
                ["x", "y", "z"].map(|k| w.contains(k))
            }).collect(),
            Err(_) => Vec::new(),
        };
        let once = sides[0] > 0.0 && std::env::var("TURNS").is_ok_and(|t| t == "none");
        if once {
            // The free atoms' densities are not begun from, and are two matrices.
            p.guess = None;
        }
        if once || !turns.is_empty() {
            // Both potentials' matrices are one there, on the finer of the two's grids.
            p.radial = spec.matrix_radial;
        }
        let saved = std::path::PathBuf::from(format!("{}/{id}.part", a[1]));
        // OTHERS=1 also asks every other partner about the density found: a line `other NAME DIFFERENCE` each.
        let others: &[_] = if std::env::var_os("OTHERS").is_some() { &PARTNERS } else { &[] };
        let settings = Settings {
            inverse: Inverse::WithoutRedundant(given("REDUNDANT", 1e-8)),
            grid_coulomb: Some(spec),
            coarse,
            periodic: (sides[0] > 0.0).then(|| Periodic::new(cell, 1.5)),
            breakpoint: (turns.is_empty() && !once).then(|| saved.clone()),
            // ATOMS=1 starts from the free atoms' densities instead of the lone molecules'.
            // FIELDS=n has each molecule's field follow its electrons for the first n steps.
            answering: std::env::var("FIELDS").map_or(0, |f| f.parse().expect("a count")),
            start: if std::env::var_os("ATOMS").is_some() { Start::Given } else { Start::Molecules },
            // At 1e-6 and looser the coarse steps' own answer is taken without the visit that
            // would confirm it (`Finish::Settled`), the owner's decision of 2026-12-26 for the
            // surface's boxes; tighter it gains nothing (`children/fewer-steps.md`).
            // SETTLED=1 or 0 says otherwise.
            finish: if std::env::var("SETTLED").map_or(tolerance >= 1e-6, |s| s != "0") { Finish::Settled } else { Finish::Visited },
            once,
            turns,
            others: others.iter().map(|(_, f, z)| (*f, *z)).collect(),
            ..Settings::default()
        };
        // ENERGY=1 leaves the forces out.
        // Every box solved so far needed 2 or 3 full steps. One of 27 waters (t20, 28 December)
        // fell into a disorder it did not come out of, two hours long, and nothing is learned from
        // the rest of such a solve: it is left as not converged.
        const MOST: usize = 20;
        let (s, rep, g) = if std::env::var_os("ENERGY").is_some() {
            let (s, rep) = solve(&p, MOST, tolerance, &settings);
            (s, rep, Vec::new())
        } else {
            solve_with_gradient(&p, MOST, tolerance, &settings)
        };
        let solved = clock.elapsed().as_secs_f64() - rep.gradient_seconds;
        let mut out = format!(
            "box {id} edge {edge} atoms {n}\nenergy {:.12}\nconverged {} steps {} coarse {} kept {} of {} gate {:.1e} resumed {:?} ways {}\nseconds solve {solved:.0} forces {:.0}\n",
            s.energy, s.converged, s.iterations, rep.coarse_steps, s.kept, p.basis.size, rep.whitening, rep.resumed_from, 1 + settings.turns.len(), rep.gradient_seconds
        );
        for ((name, ..), e) in others.iter().zip(&rep.others) {
            writeln!(out, "other {name} {e:.12}").expect("a string");
        }
        for x in &g {
            writeln!(out, "gradient {:.12} {:.12} {:.12}", x[0], x[1], x[2]).expect("a string");
        }
        // An isolated molecule's dipole, for the charges that pull on others (`learned::charges`).
        if sides[0] == 0.0 {
            let over = |m: &phys::electrons::linalg::Matrix, d: &phys::electrons::linalg::Matrix| m.a.iter().zip(&d.a).map(|(x, y)| x * y).sum::<f64>();
            let electrons = phys::electrons::integrals::dipole(&p.basis, [0.0; 3]).map(|m| over(&m, &s.density_alpha) + over(&m, &s.density_beta));
            let at = |k: usize| atoms.iter().map(|x| x[0] * x[k + 1]).sum::<f64>() - electrons[k];
            writeln!(out, "dipole {:.9} {:.9} {:.9}", at(0), at(1), at(2)).expect("a string");
        }
        std::fs::write(format!("{done}.new"), &out).expect("the result");
        std::fs::rename(format!("{done}.new"), &done).expect("the result");
        std::fs::remove_file(&saved).ok();
        println!("{id}: {:.10} in {} steps, {:.0} s", s.energy, s.iterations, clock.elapsed().as_secs_f64());
    }
}
