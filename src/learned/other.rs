//! What another functional would have made of a substance, from boxes solved with one.
//!
//! A solve asks every other exchange and kernel about the density it ends with
//! (`linear::Settings::others`), which costs seconds. So one set of boxes says what every
//! functional has them at, less what it was solved with; and what that moves the boiling point by
//! is the last correction's own arithmetic once more (`free`): one more smooth function added to the free energy.
//!
//! What is asked of a box is not all between molecules. A functional that has a bond longer
//! by a hundredth pulls at every bond in the box, by more than it changes what is between them, and most of that is
//! the same in the gas. So the difference is taken in two:
//!
//! - **of a molecule by itself** ([`Alone`]): a polynomial in its shape, found from the lone molecule's own solves. The
//!   free energy moves by its mean over rings in the liquid less that over rings of a molecule alone, each
//!   with its own scatter: a ring's mean, for a single bead swings far more;
//! - **between molecules**: a box's difference less every molecule's own.
//!
//! What the two share with each other is left out: a tenth of a kcal/mol by half of one, or 0.01 a molecule.

use super::free::{KCAL, R};
use super::own::least;
use super::ring::{Boxes, Pace, Vessel};
use super::teach::arrangements;
use super::{any, shared, Between, Surface};
use std::path::Path;

/// One functional's energy of a lone molecule less another's, by its shape.
#[derive(Debug, Clone)]
pub struct Alone {
    class: Vec<usize>,
    /// Each class of pairs' length at rest.
    rest: Vec<f64>,
    words: any::Words,
    numbers: Vec<f64>,
    /// How far it was off those held out, hartree.
    pub held: f64,
}

/// `1 - r0 / r` of every pair: nothing at rest, and slow to grow as a bond is stretched.
fn seen(x: &[[f64; 3]], class: &[usize], rest: &[f64]) -> Vec<f64> {
    any::pairs(x.len()).iter().zip(class).map(|(&(i, j), c)| 1.0 - rest[*c] / (0..3).map(|k| (x[i][k] - x[j][k]).powi(2)).sum::<f64>().sqrt()).collect()
}

impl Alone {
    /// Out of a molecule's shapes, how high each is above rest and what the two functionals differ by there, hartree.
    pub fn of(surface: &Surface, shapes: &[(Vec<[f64; 3]>, f64, f64)]) -> Result<Alone, String> {
        let n = surface.own.atoms;
        let bonds = surface.own.any.as_ref().map_or_else(|| (1..n).map(|j| (0, j)).collect(), |a| a.bonds());
        let exchanges = any::exchanges(&surface.molecule, &bonds);
        let class = any::classes(n, &exchanges);
        let many = class.iter().max().ok_or("an atom by itself")? + 1;
        let length = |(i, j): (usize, usize)| (0..3).map(|k| (surface.own.shape[i][k] - surface.own.shape[j][k]).powi(2)).sum::<f64>().sqrt();
        let rest: Vec<f64> = (0..many).map(|c| {
            let of: Vec<f64> = any::pairs(n).into_iter().zip(&class).filter(|(_, k)| **k == c).map(|(p, _)| length(p)).collect();
            of.iter().sum::<f64>() / of.len() as f64
        }).collect();
        // The more the lower: a shape is asked about as often as it is met.
        let weight = |high: f64| 1.0 / (1.0 + high * KCAL / 10.0);
        let found = |some: &[&(Vec<[f64; 3]>, f64, f64)], words: &any::Words| -> Vec<f64> {
            let mut m = vec![Vec::new(); words.numbers];
            for (x, high, _) in some {
                m.iter_mut().zip(words.each(&seen(x, &class, &rest)).0).for_each(|(m, v)| m.push(v * weight(*high)));
            }
            // Held very lightly to nothing: more pairs than a shape has freedoms leave some open.
            m.iter_mut().enumerate().for_each(|(i, c)| c.extend((0..words.numbers).map(|j| if i == j { 1e-6 } else { 0.0 })));
            let mut y: Vec<f64> = some.iter().map(|s| s.2 * weight(s.1)).chain((0..words.numbers).map(|_| 0.0)).collect();
            least(&mut m, &mut y)
        };
        let said = |x: &[[f64; 3]], words: &any::Words, numbers: &[f64]| words.each(&seen(x, &class, &rest)).0.iter().zip(numbers).map(|(a, b)| a * b).sum::<f64>();
        let shown: Vec<_> = shapes.iter().enumerate().filter(|(i, _)| i % 5 != 0).map(|x| x.1).collect();
        let held: Vec<_> = shapes.iter().step_by(5).filter(|s| s.1 * KCAL < 30.0).collect();
        let best = (1..=6).filter(|t| any::many(class.len(), *t) <= any::MOST).map(|t| any::Words::new(n, &exchanges, t)).take_while(|w| 2 * w.numbers < shown.len()).map(|w| {
            let numbers = found(&shown, &w);
            ((held.iter().map(|s| (said(&s.0, &w, &numbers) - s.2).powi(2)).sum::<f64>() / held.len().max(1) as f64).sqrt(), w)
        }).min_by(|a, b| a.0.total_cmp(&b.0));
        let (off, words) = best.ok_or("too few shapes of the molecule alone")?;
        let numbers = found(&shapes.iter().collect::<Vec<_>>(), &words);
        Ok(Alone { class, rest, words, numbers, held: off })
    }

    pub fn at(&self, x: &[[f64; 3]]) -> f64 {
        self.words.each(&seen(x, &self.class, &self.rest)).0.iter().zip(&self.numbers).map(|(a, b)| a * b).sum()
    }
}

/// What a solve wrote: its energy and each `other NAME` line; an error if it did not converge.
fn said(directory: &Path, name: &str) -> Result<(f64, Vec<(String, f64)>), String> {
    let file = directory.join(format!("{name}.txt"));
    let text = std::fs::read_to_string(&file).map_err(|e| format!("{}: {e}", file.display()))?;
    if !text.contains("converged true") {
        return Err(format!("{name}: not converged"));
    }
    let number = |w: Option<&str>| w.and_then(|w| w.parse::<f64>().ok()).ok_or(format!("{name}: not a number"));
    let (mut energy, mut others) = (None, Vec::new());
    for l in text.lines() {
        let mut w = l.split_whitespace();
        match w.next() {
            Some("energy") => energy = Some(number(w.next())?),
            Some("other") => others.push((w.next().ok_or("a name")?.to_string(), number(w.next())?)),
            _ => {}
        }
    }
    Ok((energy.ok_or(format!("{name}: no energy"))?, others))
}

/// What the others have a molecule alone at, each with its name: `given` is `SAID=MOLECULES.txt,..`.
pub fn alone(surface: &Surface, given: &str) -> Result<Vec<(String, Alone)>, String> {
    let (directory, lists) = given.split_once('=').ok_or("SAID=MOLECULES.txt")?;
    let mut all: Vec<(Vec<[f64; 3]>, f64, Vec<(String, f64)>)> = Vec::new();
    for list in lists.split(',') {
        for (name, a) in arrangements(surface, &std::fs::read_to_string(list).map_err(|e| format!("{list}: {e}"))?)? {
            match said(directory.as_ref(), &name) {
                Ok((e, others)) => all.push((a.at, e, others)),
                Err(why) => println!("{why}: left out"),
            }
        }
    }
    let low = all.iter().map(|a| a.1).fold(f64::INFINITY, f64::min);
    let names: Vec<String> = all.first().ok_or("no molecule was solved")?.2.iter().map(|o| o.0.clone()).collect();
    names.into_iter().enumerate().map(|(i, name)| {
        let of: Vec<_> = all.iter().map(|(x, e, o)| (x.clone(), e - low, o[i].1)).collect();
        Ok((name, Alone::of(surface, &of)?))
    }).collect()
}

/// What the others have each box at less what it was solved with, less every molecule's own, hartree:
/// `[functional][box]`.
pub fn between(surface: &Surface, alone: &[(String, Alone)], directory: &str, boxes: &[(String, super::Arrangement)]) -> Result<Vec<Vec<f64>>, String> {
    let mut out = vec![Vec::new(); alone.len()];
    for (name, a) in boxes {
        let (_, others) = said(directory.as_ref(), name)?;
        for ((which, own), out) in alone.iter().zip(&mut out) {
            let whole = others.iter().find(|o| o.0 == *which).ok_or(format!("{name}: {which} was not asked"))?.1;
            out.push(whole - a.at.chunks_exact(surface.own.atoms).map(|x| own.at(x)).sum::<f64>());
        }
    }
    Ok(out)
}

struct Nothing;

impl Between for Nothing {
    fn answers(&self, a: &[super::Arrangement]) -> Vec<super::Answer> {
        assert!(a.is_empty(), "molecules by themselves have nothing between them");
        Vec::new()
    }
}

/// `-ln <e^(-x)>` of values that scatter about their mean evenly, and its error by five blocks.
fn moves(x: &[f64]) -> (f64, f64) {
    let one = |x: &[f64]| {
        let m = x.iter().sum::<f64>() / x.len() as f64;
        m - x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (x.len() - 1) as f64 / 2.0
    };
    let parts: Vec<f64> = x.chunks(x.len().div_ceil(5)).filter(|c| c.len() > 1).map(one).collect();
    let m = parts.iter().sum::<f64>() / parts.len() as f64;
    (one(x), (parts.iter().map(|p| (p - m).powi(2)).sum::<f64>() / (parts.len() * (parts.len() - 1).max(1)) as f64).sqrt())
}

/// How far each of the others' own part moves the free energy, `[functional]` rows of kelvin, density,
/// `kT` a molecule and its error: the rings of `directory`'s runs of every bead less those of a molecule alone.
pub fn inside(surface: &Surface, alone: &[(String, Alone)], directory: &str) -> Result<Vec<Vec<[f64; 4]>>, String> {
    let atoms = surface.own.atoms;
    let mut files: Vec<_> = std::fs::read_dir(directory).map_err(|e| format!("{directory}: {e}"))?.flatten().map(|f| f.path()).collect();
    files.sort();
    let mut gas: Vec<(f64, Vec<(f64, f64)>)> = Vec::new();
    let mut out = vec![Vec::new(); alone.len()];
    for f in files {
        let Some((t, r)) = f.file_stem().and_then(|s| s.to_str()).and_then(|s| s.split_once('-')).and_then(|(t, r)| Some((t.parse::<f64>().ok()?, r.parse::<f64>().ok()?))) else { continue };
        let all = arrangements(surface, &std::fs::read_to_string(&f).map_err(|e| e.to_string())?)?;
        let mut rings: Vec<(&str, Vec<&[[f64; 3]]>)> = Vec::new();
        for (name, a) in &all {
            let ring = name.split('q').next().expect("a name");
            match rings.last_mut().filter(|l| l.0 == ring) {
                Some(l) => l.1.push(&a.at),
                None => rings.push((ring, vec![&a.at])),
            }
        }
        if rings.len() < 10 {
            continue;
        }
        let kt = KCAL / (R * t);
        if !gas.iter().any(|g| g.0 == t) {
            let rings = apart(surface, t);
            gas.push((t, alone.iter().map(|(_, own)| moves(&shared(&rings, |ring| ring.iter().map(|x| own.at(x)).sum::<f64>() / ring.len() as f64 * kt))).collect()));
        }
        let gas = &gas.iter().find(|g| g.0 == t).expect("just put").1;
        let n = (all[0].1.at.len() / atoms) as f64;
        for (((_, own), gas), out) in alone.iter().zip(gas).zip(&mut out) {
            let liquid = moves(&shared(&rings, |(_, ring)| ring.iter().map(|b| b.chunks_exact(atoms).map(|x| own.at(x)).sum::<f64>()).sum::<f64>() / ring.len() as f64 * kt));
            out.push([t, r, liquid.0 / n - gas.0, (liquid.1 / n).hypot(gas.1)]);
        }
    }
    Ok(out)
}

/// Rings of a molecule by itself, by the few beads that a run writes, as the runs' own are.
fn apart(surface: &Surface, kelvin: f64) -> Vec<Vec<Vec<[f64; 3]>>> {
    let alone = (0..64).map(|i| Vessel::new(surface, 1, f64::INFINITY, kelvin, 11, i)).collect();
    let mut all = Boxes { surface, engine: &Nothing, boxes: alone, pace: Pace::default(), spent: [0.0; 3], still: false };
    all.begin(0.05, 2000);
    let steps = |ps: f64| (1000.0 * ps / all.covers()) as usize;
    let (settle, keep) = (steps(1.0), steps(0.05));
    (0..settle).for_each(|_| all.step());
    (0..60).flat_map(|_| {
        (0..keep).for_each(|_| all.step());
        all.boxes.iter().map(|b| b.few()).collect::<Vec<_>>()
    }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Another functional that is the first with its bonds pulled at and its angle left: the polynomial
    /// has it, exchanged hydrogens and all.
    #[test]
    fn what_differs_of_a_molecule_alone_is_found() {
        let surface = Surface::read(include_str!("../../runs/e8f/hogg/simulation/trial/pc-water/small-0.surface")).expect("a surface");
        let list = include_str!("../../runs/e8f/hogg/surface/hundred/lone.txt");
        let far = |x: &[[f64; 3]], i: usize, j: usize| (0..3).map(|k| (x[i][k] - x[j][k]).powi(2)).sum::<f64>().sqrt();
        let differs = |x: &[[f64; 3]]| 0.5 + 0.02 * (far(x, 0, 1) + far(x, 0, 2)) + 0.01 * (far(x, 1, 2) - 2.8).powi(2);
        let of: Vec<_> = arrangements(&surface, list).expect("shapes").into_iter().map(|(_, a)| {
            let high = surface.own.answer(&a.at, &mut [[0.0; 3]; 3]);
            let d = differs(&a.at);
            (a.at, high, d)
        }).collect();
        let is = Alone::of(&surface, &of).expect("a fit");
        println!("held out, kcal/mol: {:.5}, by {} numbers", is.held * KCAL, is.words.numbers);
        assert!(is.held * KCAL < 0.03);
        let one = [[0.0; 3], [1.9, 0.0, 0.0], [-0.5, 1.75, 0.0]];
        let turned = [[1.0; 3], [0.5, 2.75, 1.0], [2.9, 1.0, 1.0]];
        assert!((is.at(&one) - differs(&one)).abs() * KCAL < 0.02 && (is.at(&one) - is.at(&turned)).abs() < 1e-9);
    }

    #[test]
    fn half_the_square_of_the_scatter_is_taken_off() {
        // x of unit scatter about 3: -ln<e^-x> is 3 - 1/2.
        let mut stream = crate::rng::Stream::at(5, 5, 5, crate::rng::Purpose::Teaching);
        let x: Vec<f64> = (0..20000).map(|_| 3.0 + stream.normal()).collect();
        let (m, e) = moves(&x);
        assert!((m - 2.5).abs() < 4.0 * e.max(0.01) && e < 0.05, "{m} {e}");
    }
}
