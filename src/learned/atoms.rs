//! Atoms that are in no molecule: a metal's cells, and the large network ([`super::large`]) taught by them.
//!
//! Everything else that teaches ([`super::teach`]) takes off each molecule's own energy and its charges' pull first. A
//! metal has neither. What is taken off here is each atom's energy by itself, one number an element, so
//! that what is learned is what the atoms do to one another; the network is the same one.
//!
//! **Two files.** The cells are a text of `cell NAME A B C` (the box's sides, bohr; `A B C XY XZ YZ` of one that leans, as [`Arrangement::lean`] has it) and a line `Z X Y Z` an atom; what the
//! electrons said is what `examples/metal_cell.rs` writes: `cell NAME | SETTINGS | ... free E cold E ...` and, with
//! forces, a line of three numbers an atom. The energy taken is the free one, for its slope is the forces
//! (`electrons::linear::sampled::smeared`).

use super::large::{Large, Solved};
use super::teach::{lessons, Box, Course};
use super::{leaning, Arrangement, CUBE, SQUARE};

/// The cells of a text, their elements numbered by their places in `elements`.
pub fn cells(text: &str, elements: &[u32]) -> Result<Vec<(String, Arrangement)>, String> {
    let mut out: Vec<(String, Arrangement)> = Vec::new();
    let mut kinds: Vec<Vec<usize>> = Vec::new();
    for line in text.lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        let three = |w: &[&str]| -> Result<[f64; 3], String> {
            let n: Vec<f64> = w.iter().map(|x| x.parse::<f64>().map_err(|e| format!("{line}: {e}"))).collect::<Result<_, _>>()?;
            n.try_into().map_err(|_| format!("not three numbers: {line}"))
        };
        match w.first() {
            None => {}
            Some(x) if x.starts_with('#') => {}
            Some(&"cell") if w.len() == 5 || w.len() == 8 => {
                let (edge, sides, lean) = leaning(three(&w[2..5])?, if w.len() == 8 { three(&w[5..])? } else { SQUARE });
                out.push((w[1].to_string(), Arrangement { edge, sides, lean, kinds: Vec::new().into(), at: Vec::new() }));
                kinds.push(Vec::new());
            }
            Some(z) => {
                let (Some(last), Some(kinds)) = (out.last_mut(), kinds.last_mut()) else { return Err(format!("an atom before any cell: {line}")) };
                let z: u32 = z.parse().map_err(|e| format!("{line}: {e}"))?;
                kinds.push(elements.iter().position(|e| *e == z).ok_or(format!("an element not named: {z}"))?);
                last.1.at.push(three(&w[1..])?);
            }
        }
    }
    out.iter_mut().zip(kinds).for_each(|(c, k)| c.1.kinds = k.into());
    Ok(out)
}

/// Whether every atom's neighbours lie so evenly about it that nothing can pull it, as in a perfect crystal: at each distance they sum to no
/// direction. An atom of another kind is a distance of its own. A crystal come to rest on a law is perfect to some thousandths of a bohr only, and what pulls
/// it for that is far under what a law can tell.
fn even(a: &Arrangement) -> bool {
    let reach = 1.5 * a.rows().iter().map(|r| if a.square() { r.iter().sum() } else { r.iter().map(|x| x * x).sum::<f64>().sqrt() }).fold(0.0, f64::max);
    let mut about: Vec<Vec<(usize, f64, [f64; 3])>> = vec![Vec::new(); a.at.len()];
    for p in super::network::pairs(a, reach) {
        let r = p.d.iter().map(|x| x * x).sum::<f64>().sqrt();
        // Those at the very reach may be there in part only, by a last figure.
        if r > reach - 1e-3 {
            continue;
        }
        about[p.i].push((a.kinds[p.j], r, p.d));
        about[p.j].push((a.kinds[p.i], r, p.d.map(|x| -x)));
    }
    about.iter_mut().all(|near| {
        near.sort_by(|x, y| (x.0, x.1).partial_cmp(&(y.0, y.1)).expect("a length"));
        near.chunk_by(|x, y| x.0 == y.0 && y.1 - x.1 < 1e-2).all(|shell| (0..3).all(|k| shell.iter().map(|n| n.2[k]).sum::<f64>().abs() < 5e-3 * shell.len() as f64))
    })
}

/// The cells that `said` has settled answers for, each less `alone`, its atoms' energies by themselves (hartree, one an element).
/// An answer has forces, or a finer grid of waves asked once for a cell in which nothing can pull an atom: the energy is then that grid's and the forces none. One with both has the finer grid's energy.
/// Of several answers for a cell the last stands. The second is the names of those left out.
pub fn solved(cells: &[(String, Arrangement)], said: &str, alone: &[f64]) -> Result<(Vec<Box>, Vec<String>), String> {
    let mut out = Vec::new();
    let mut without = Vec::new();
    for (name, a) in cells {
        let mut found = None;
        let mut lines = said.lines().peekable();
        while let Some(line) = lines.next() {
            let mut parts = line.split('|');
            if parts.next().and_then(|h| h.trim().strip_prefix("cell ")) != Some(name.as_str()) || !line.contains(" settled true") {
                continue;
            }
            if let (false, Some(at)) = (line.contains(" forces"), line.find("| denser waves ")) {
                let energy = line[at..].split_whitespace().skip_while(|w| *w != "free").nth(1).ok_or(format!("{name}: no energy"))?;
                if even(a) {
                    found = Some((energy.parse().map_err(|e| format!("{name}: {e}"))?, vec![[0.0; 3]; a.at.len()]));
                }
                continue;
            }
            if !line.contains(" forces") {
                continue;
            }
            let mut words = line.split_whitespace().skip_while(|w| *w != "free").skip(1);
            let mut energy: f64 = words.next().ok_or(format!("{name}: no energy"))?.parse().map_err(|e| format!("{name}: {e}"))?;
            if let Some(at) = line.find("| denser waves ") {
                energy = line[at..].split_whitespace().skip_while(|w| *w != "free").nth(1).ok_or(format!("{name}: no energy"))?.parse().map_err(|e| format!("{name}: {e}"))?;
            }
            let mut forces = Vec::new();
            while let Some(row) = lines.next_if(|l| l.starts_with(' ')) {
                let f: Vec<f64> = row.split_whitespace().map(|x| x.parse().map_err(|e| format!("{name}: {e}"))).collect::<Result<_, String>>()?;
                forces.push(f.try_into().map_err(|_| format!("{name}: not a force: {row}"))?);
            }
            if forces.len() == a.at.len() {
                found = Some((energy, forces));
            }
        }
        match found {
            Some((energy, forces)) => {
                let known: f64 = a.kinds.iter().map(|k| alone[*k]).sum();
                out.push(Box { name: name.clone(), solved: Solved { a: a.clone(), energy: energy - known, forces } });
            }
            None => without.push(name.clone()),
        }
    }
    Ok((out, without))
}

/// The large network taught by `boxes`. With `alone` an atom out of every other's reach is a lesson too, of no energy.
pub fn teach(boxes: &[Box], alone: bool, course: &Course, tell: &mut dyn FnMut(usize, &Large)) -> Large {
    let lone: Vec<Solved> = (0..course.shape.kinds).filter(|_| alone).map(|k| Solved {
        a: Arrangement { edge: f64::INFINITY, lean: SQUARE, sides: CUBE, kinds: vec![k].into(), at: vec![[0.0; 3]] },
        energy: 0.0,
        forces: vec![[0.0; 3]],
    }).collect();
    lessons(boxes, &[], &lone, &[], course, tell)
}

#[cfg(test)]
mod tests {
    use super::super::large::Shape;
    use super::*;

    const CELLS: &str = "# two\ncell a 8 8 8\n29 0 0 0\n50 4 4 4\n\ncell b 7 8 9\n29 0 0 0.5\n";

    #[test]
    fn what_was_said_of_a_cell_is_read_less_its_atoms() {
        let c = cells(CELLS, &[29, 50]).unwrap();
        assert_eq!((c.len(), &c[0].1.kinds[..], c[1].1.at[0][2]), (2, &[0usize, 1][..], 0.5));
        assert!((0..3).all(|k| (c[1].1.box_of()[k] - [7.0, 8.0, 9.0][k]).abs() < 1e-12));
        // A cell whose name begins as another's, an unsettled answer, and one solved twice.
        let said = "cell ab | s | atoms 1 free -9 cold -9 settled true 1 s forces\n  1 1 1\ncell a | s | atoms 2 free -110.0 cold -1 settled true 1 s forces\n  0 0 1\n  0 0 -1\ncell b | s | atoms 1 free -3 cold -3 settled false 1 s forces\n  0 0 0\ncell a | s | atoms 2 free -111.5 cold -1 settled true 1 s forces\n  0 0 2\n  0 0 -2\n";
        let (got, without) = solved(&c, said, &[-10.0, -100.0]).unwrap();
        assert_eq!((got.len(), without), (1, vec!["b".to_string()]));
        assert_eq!((got[0].solved.energy, got[0].solved.forces[0]), (-1.5, [0.0, 0.0, 2.0]));
        assert!(cells(CELLS, &[29]).is_err());
    }

    /// A perfect crystal's answer has no forces and its finer grid's energy is the one taken; one with an atom moved is left out, and so is an
    /// answer with neither.
    #[test]
    fn a_crystal_without_forces_is_taken_at_its_finer_grid() {
        // Packed layers, hexagonal: no atom has its neighbours' opposites, and each is held evenly all the same.
        let (a, b, c) = (5.0, 5.0 * 3f64.sqrt(), 5.0 * (8.0f64 / 3.0).sqrt());
        let hexagonal = |by: f64| format!("29 0 0 0\n29 {} {} 0\n29 0 {} {}\n29 {} {} {}\n", a / 2.0 + by, b / 2.0, b / 3.0, c / 2.0, a / 2.0, b * 5.0 / 6.0, c / 2.0);
        let text = format!("cell h {a} {b} {c}\n{}cell m {a} {b} {c}\n{}cell n {a} {b} {c}\n{}", hexagonal(0.0), hexagonal(0.05), hexagonal(0.0));
        let c = cells(&text, &[29]).unwrap();
        let answer = |n: &str| format!("cell {n} | s denser 1 | atoms 4 free -40.5 cold -1 settled true 1 s | denser waves 9 free -41.5 cold -2\n");
        let said = format!("{}{}cell n | s | atoms 4 free -40.5 cold -1 settled true 1 s\n", answer("h"), answer("m"));
        let (got, without) = solved(&c, &said, &[-10.0]).unwrap();
        assert_eq!(without, vec!["m".to_string(), "n".to_string()]);
        assert_eq!((got[0].solved.energy, &got[0].solved.forces[..]), (-1.5, &[[0.0; 3]; 4][..]));
        // At rest on a law: perfect to some thousandths of a bohr. And one that is pulled, with the finer grid asked as well.
        let tall = 5.0 * (8.0f64 / 3.0).sqrt();
        let c = cells(&format!("cell r {a} {b} {tall}\n{}cell m {a} {b} {tall}\n{}", hexagonal(0.002), hexagonal(0.05)), &[29]).unwrap();
        let both = "cell m | s denser 1 | atoms 4 free -40.5 cold -1 settled true 1 s forces | denser waves 9 free -41.5 cold -2\n  0 0 3\n  0 0 -3\n  0 0 0\n  0 0 0\n";
        let (got, without) = solved(&c, &format!("{}{both}", answer("r")), &[-10.0]).unwrap();
        assert!(without.is_empty());
        assert_eq!((got[1].solved.energy, got[1].solved.forces[0]), (-1.5, [0.0, 0.0, 3.0]));
        // Body-centred, two cubes long: some neighbours lie at just the distance looked to.
        let b = cells("cell b 11.24435305 5.62217652 5.62217652\n29 0 0 0\n29 2.81108826 2.81108826 2.81108826\n29 5.62217652 0 0\n29 8.43326479 2.81108826 2.81108826\n", &[29]).unwrap();
        assert!(even(&b[0].1));
    }

    /// A crowd whose energy is no sum of pairs (each atom's is the root of what its neighbours put on it, as a metal's is) is learned
    /// from cells of four atoms of two kinds, and a cell never shown is told better than by the mean.
    #[test]
    fn a_crowd_of_loose_atoms_is_learned() {
        let reach = 7.5;
        let told = |a: &Arrangement| -> Solved {
            let near = super::super::network::pairs(a, reach);
            let put = |r: f64| { let t = 1.0 - r / reach; let e = (-(r - 5.0)).exp(); (e * t * t, -e * t * t - 2.0 * e * t / reach) };
            let mut on = vec![0.0; a.at.len()];
            let size = |k: usize| [1.0, 0.6][a.kinds[k]];
            let far = |d: [f64; 3]| (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            for p in &near { let v = put(far(p.d)).0; on[p.i] += v * size(p.j); on[p.j] += v * size(p.i); }
            let mut s = Solved { a: a.clone(), energy: -0.1 * on.iter().map(|x| x.sqrt()).sum::<f64>(), forces: vec![[0.0; 3]; on.len()] };
            for p in &near {
                let r = far(p.d);
                let g = -0.05 * put(r).1 * (size(p.j) / on[p.i].sqrt() + size(p.i) / on[p.j].sqrt()) / r;
                for x in 0..3 { s.forces[p.i][x] += g * p.d[x]; s.forces[p.j][x] -= g * p.d[x]; }
            }
            s
        };
        let mut stream = crate::rng::Stream::at(5, 0, 0, crate::rng::Purpose::Teaching);
        let boxes: Vec<Box> = (0..24).map(|i| {
            let edge = 6.6 + 0.05 * i as f64;
            let at = [[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]].map(|f| f.map(|x| x * edge + 0.25 * stream.normal())).to_vec();
            Box { name: i.to_string(), solved: told(&Arrangement { edge, lean: SQUARE, sides: CUBE, kinds: vec![i % 2, 0, i % 3 / 2, 0].into(), at }) }
        }).collect();
        // The cells' own slope, or the lesson is of nothing.
        let moved = |by: f64| { let mut a = boxes[3].solved.a.clone(); a.at[1][0] += by; told(&a).energy };
        assert!((boxes[3].solved.forces[1][0] + (moved(1e-4) - moved(-1e-4)) / 2e-4).abs() < 1e-8);
        let (kept, shown): (Vec<Box>, Vec<Box>) = boxes.into_iter().partition(|b| b.name.parse::<usize>().unwrap() % 5 == 2);
        let course = Course { shape: Shape { kinds: 2, channels: 8, radials: 6, hidden: 12, last: 8 }, reach, steps: 2400, alone: 0, ..Course::usual(2) };
        let net = teach(&shown, false, &course, &mut |_, _| {});
        let [_, energy, force] = super::super::teach::miss(&net, &kept.iter().collect::<Vec<_>>());
        let size = (kept.iter().flat_map(|b| b.solved.forces.iter().flatten()).map(|f| f * f).sum::<f64>() / kept.iter().map(|b| 3 * b.solved.forces.len()).sum::<usize>() as f64).sqrt();
        println!("energy scattered {energy:.2e} an atom, forces {force:.2e} of {size:.2e}");
        assert!(force < 0.2 * size, "forces {force:.2e} of {size:.2e}");
    }
}
