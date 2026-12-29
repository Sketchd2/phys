//! A molecule's own energy, as if it were alone: two like atoms held by a third.
//!
//! A polynomial in how far each bond is stretched, measured as Morse did (`1 - e^{-a(r-r0)}`),
//! and in the angle's cosine, unchanged when the two like atoms change places. It is
//! fitted to solves of the lone molecule ([`Own::fit`]), and everything it is made with is found from
//! them: where it is at rest, how wide the bonds' wells are, how many powers are wanted and
//! how far past the solves it can be believed. Past that it goes on as a spring, so that
//! it cannot turn down. (Water, 252 solves: 0.0015 kcal/mol off those held out.)
//!
//! That form is for a molecule of three atoms and no other. **Any other molecule of a few atoms**
//! has [`any`](super::any)'s, a polynomial in every pair of its atoms, found the same way
//! ([`Own::fit_any`]); the rest of [`learned`](super) does not mind which.

use super::any::{self, Any, Words};

#[derive(Debug, Clone, PartialEq)]
pub struct Own {
    pub atoms: usize,
    /// The molecule at rest, bohr.
    pub shape: Vec<[f64; 3]>,
    /// `a`, `r0` and the angle's cosine the polynomial is taken about.
    pub morse: [f64; 3],
    /// Powers of one bond, of the other (no more than the first) and of the angle.
    pub words: Vec<[usize; 3]>,
    pub numbers: Vec<f64>,
    /// The electrons' whole energy of the molecule at rest, which solved boxes are counted
    /// from; nothing in a file that was not written to be taught from.
    pub rest: Option<f64>,
    /// The shortest and longest bond believed, and the spring's strength past them.
    pub edges: [f64; 3],
    /// The form for any few atoms, in place of the three's.
    pub any: Option<Any>,
}

/// A solve of the molecule alone: where its atoms were, the energy and the forces.
#[derive(Debug, Clone)]
pub struct Lone {
    pub at: Vec<[f64; 3]>,
    pub energy: f64,
    pub forces: Vec<[f64; 3]>,
}

/// How a fit does on solves it was not shown: the energy's root mean square miss, hartree,
/// the forces', and how many it is of.
pub type Held = (f64, f64, usize);

const KCAL: f64 = 627.509474;
const ANGSTROM: f64 = 0.529177210903;

impl Own {
    /// Whether a molecule is still one: no bond longer than it is believed at.
    pub fn whole(&self, x: &[[f64; 3]]) -> bool {
        let far = |i: usize, j: usize| (0..3).map(|k| (x[i][k] - x[j][k]).powi(2)).sum::<f64>().sqrt();
        match &self.any {
            Some(a) => any::pairs(a.atoms).into_iter().zip(&a.class).all(|((i, j), c)| far(i, j) < a.long[*c]),
            None => (1..x.len()).all(|j| far(0, j) < self.edges[1]),
        }
    }

    /// A molecule nothing is known of yet but its bonds and its shape.
    pub fn begun(kinds: &[usize], bonds: &[(usize, usize)], shape: &[[f64; 3]]) -> Own {
        let n = kinds.len();
        let exchanges = any::exchanges(kinds, bonds);
        let class = any::classes(n, &exchanges);
        let of = class.iter().max().map_or(0, |c| c + 1);
        let bonded = |c: usize| any::pairs(n).iter().zip(&class).any(|(p, k)| *k == c && bonds.contains(p));
        let long = (0..of).map(|c| if bonded(c) { 1e3 } else { f64::INFINITY }).collect();
        let words = Words::new(n, &exchanges, 0);
        let any = Any { atoms: n, class, rest: vec![1.0; of], width: vec![1.0; of], short: vec![0.0; of], long, spring: 0.0, numbers: vec![0.0; words.numbers], words };
        Own { atoms: n, shape: shape.iter().map(|x| std::array::from_fn(|k| x[k] - shape[0][k])).collect(), morse: [0.0; 3], words: Vec::new(), numbers: Vec::new(), rest: None, edges: [0.0; 3], any: Some(any) }
    }

    /// A molecule of any few atoms, of `kinds` and bonded as `bonds` say, out of its solves; and
    /// how it does on every fifth when those are held out, among those within 30 kcal/mol of the
    /// lowest.
    pub fn fit_any(kinds: &[usize], bonds: &[(usize, usize)], solves: &[Lone]) -> Result<(Own, Held), String> {
        let n = kinds.len();
        let lowest = solves.iter().min_by(|a, b| a.energy.total_cmp(&b.energy)).ok_or("no solve")?;
        if solves.iter().any(|s| s.at.len() != n || s.forces.len() != n) {
            return Err("a solve of another molecule".into());
        }
        let exchanges = any::exchanges(kinds, bonds);
        let class = any::classes(n, &exchanges);
        let pairs = any::pairs(n);
        let many = class.iter().max().ok_or("an atom by itself")? + 1;
        let length = |x: &[[f64; 3]], p: usize| (0..3).map(|k| (x[pairs[p].0][k] - x[pairs[p].1][k]).powi(2)).sum::<f64>().sqrt();
        let rest: Vec<f64> = (0..many).map(|c| {
            let of: Vec<f64> = (0..pairs.len()).filter(|p| class[*p] == c).map(|p| length(&lowest.at, p)).collect();
            of.iter().sum::<f64>() / of.len() as f64
        }).collect();
        let bonded: Vec<bool> = (0..many).map(|c| (0..pairs.len()).any(|p| class[p] == c && bonds.contains(&pairs[p]))).collect();
        let shell = |width: f64, words: Words| Any {
            atoms: n,
            class: class.clone(),
            width: rest.iter().map(|r| width / r).collect(),
            rest: rest.clone(),
            short: vec![0.0; many],
            long: bonded.iter().map(|b| if *b { f64::MAX } else { f64::INFINITY }).collect(),
            spring: 0.0,
            numbers: vec![0.0; words.numbers],
            words,
        };
        let held: Vec<&Lone> = solves.iter().step_by(5).collect();
        let shown: Vec<&Lone> = solves.iter().enumerate().filter(|(i, _)| i % 5 != 0).map(|x| x.1).collect();
        let near: Vec<&Lone> = held.iter().copied().filter(|s| (s.energy - lowest.energy) * KCAL < 30.0).collect();
        let near = if near.len() < 5 { held.clone() } else { near };
        let miss = |own: &Own| own.missed(&near);
        // The width by a middling power, then the power.
        let fits = |top: usize| any::many(pairs.len(), top) <= any::MOST;
        let words: Vec<Words> = (2..=12).filter(|t| fits(*t)).map(|t| Words::new(n, &exchanges, t)).take_while(|w| 2 * w.numbers < shown.len() * (1 + 3 * n)).collect();
        let middle = words.get(words.len().saturating_sub(2)).ok_or("too few solves")?;
        let (mut width, mut step) = (2.0, 0.5);
        let mut known: Vec<(f64, f64)> = Vec::new();
        while step > 0.1 {
            let mut of = |w: f64| match known.iter().find(|k| k.0 == w) {
                Some(k) => k.1,
                None => {
                    let e = miss(&solved_for(&shown, shell(w, middle.clone()))).0;
                    known.push((w, e));
                    e
                }
            };
            let next = [width - step, width, width + step].into_iter().filter(|w| *w >= 0.5).min_by(|a, b| of(*a).total_cmp(&of(*b))).expect("three");
            if next == width {
                step *= 0.5;
            }
            width = next;
        }
        let best = words.iter().map(|w| (miss(&solved_for(&shown, shell(width, w.clone()))), w)).min_by(|a, b| a.0.0.total_cmp(&b.0.0)).expect("a power");
        let every: Vec<&Lone> = solves.iter().collect();
        let mut own = solved_for(&every, shell(width, best.1.clone()));
        own.settle(&lowest.at);
        // Believed as far as it was solved, and a thirtieth more.
        let a = own.any.as_mut().expect("the form for any");
        for c in 0..many {
            let of = || solves.iter().flat_map(|s| (0..pairs.len()).filter(|p| class[*p] == c).map(|p| length(&s.at, p)).collect::<Vec<_>>());
            a.short[c] = of().fold(f64::INFINITY, f64::min) * (1.0 - 1.0 / 30.0);
            if bonded[c] {
                a.long[c] = of().fold(0.0, f64::max) * (1.0 + 1.0 / 30.0);
            }
        }
        // As stiff past there as twice the stiffest bond is at rest, or so: 1.0 hartree a square bohr is a strong one.
        a.spring = 0.5;
        Ok((own, (best.0.0, best.0.1, near.len())))
    }

    /// The molecule's own energy out of its solves, and how it does on every fifth when those
    /// are held out, among those within 30 kcal/mol of the lowest.
    pub fn fit(solves: &[Lone]) -> Result<(Own, Held), String> {
        let lowest = solves.iter().min_by(|a, b| a.energy.total_cmp(&b.energy)).ok_or("no solve")?;
        if solves.iter().any(|s| s.at.len() != 3 || s.forces.len() != 3) {
            return Err("a molecule's own energy is known for two like atoms on a third".into());
        }
        let (a, b, cos) = inside(&lowest.at);
        // The two are alike, so the place it is taken about is.
        let about = |width: f64| [width, 0.5 * (a + b), cos];
        let (held, shown): (Vec<_>, Vec<_>) = solves.iter().enumerate().partition(|(i, _)| i % 5 == 0);
        let (held, shown): (Vec<&Lone>, Vec<&Lone>) = (held.into_iter().map(|x| x.1).collect(), shown.into_iter().map(|x| x.1).collect());
        let near: Vec<&Lone> = held.iter().copied().filter(|s| (s.energy - lowest.energy) * KCAL < 30.0).collect();
        // The wells' width, then the powers, by what is held out.
        let miss = |width: f64, top: usize| fitted(&shown, about(width), top).missed(if near.is_empty() { &held } else { &near }).0;
        let (mut width, mut step) = (1.2, 0.2);
        while step > 0.02 {
            let next = [width - step, width, width + step].into_iter().filter(|w| *w > 0.2).min_by(|x, y| miss(*x, 6).total_cmp(&miss(*y, 6))).expect("three");
            if next == width {
                step *= 0.5;
            }
            width = next;
        }
        // The numbers must be fewer than what they are found from.
        let tops: Vec<usize> = (3..=10).filter(|t| words(*t).len() * 2 < shown.len() * 10).collect();
        let top = tops.iter().copied().min_by(|x, y| miss(width, *x).total_cmp(&miss(width, *y))).ok_or("too few solves")?;
        let of = fitted(&shown, about(width), top).missed(&near);
        let every: Vec<&Lone> = solves.iter().collect();
        let mut own = fitted(&every, about(width), top);
        let less = fitted(&every, about(width), top - 1);
        own.settle(&lowest.at);
        own.edges = own.believed(&less, solves);
        Ok((own, (of.0, of.1, near.len())))
    }

    fn missed(&self, solves: &[&Lone]) -> (f64, f64) {
        let (mut e2, mut f2) = (0.0, 0.0);
        for s in solves {
            let mut f = vec![[0.0; 3]; s.at.len()];
            e2 += (self.answer(&s.at, &mut f) + self.rest.unwrap_or(0.0) - s.energy).powi(2);
            f2 += f.iter().flatten().zip(s.forces.iter().flatten()).map(|(x, y)| (x - y).powi(2)).sum::<f64>();
        }
        ((e2 / solves.len() as f64).sqrt(), (f2 / (3 * self.atoms * solves.len()) as f64).sqrt())
    }

    /// Goes to the bottom, which is the molecule at rest, and counts from there.
    fn settle(&mut self, from: &[[f64; 3]]) {
        let (mut x, mut f, mut step) = (from.to_vec(), vec![[0.0; 3]; from.len()], 0.5);
        let mut e = self.answer(&x, &mut f);
        for _ in 0..20000 {
            let next: Vec<[f64; 3]> = x.iter().zip(&f).map(|(x, f)| std::array::from_fn(|k| x[k] + step * f[k])).collect();
            let mut g = vec![[0.0; 3]; from.len()];
            let there = self.answer(&next, &mut g);
            if there <= e {
                (x, f, e, step) = (next, g, there, step * 1.1);
            } else {
                step *= 0.5;
            }
            if step < 1e-9 || f.iter().flatten().all(|f| f.abs() < 1e-10) {
                break;
            }
        }
        self.shape = x.iter().map(|p| std::array::from_fn(|k| p[k] - x[0][k])).collect();
        self.rest = Some(self.rest.unwrap_or(0.0) + e);
        match &mut self.any {
            // The word that is one comes first.
            Some(a) => a.numbers[0] -= e,
            None => {
                let i = self.words.iter().position(|w| *w == [0; 3]).expect("a number for nothing moved");
                self.numbers[i] -= e;
            }
        }
    }

    /// The shortest and longest bond, going out from the solves' own, at which this and a fit
    /// of one power less still say the same to 1 kcal/mol, however bent, and the energy still rises; and
    /// a spring as stiff as the bond at rest is past them.
    fn believed(&self, less: &Own, solves: &[Lone]) -> [f64; 3] {
        let of: Vec<(f64, f64, f64)> = solves.iter().map(|s| inside(&s.at)).collect();
        let ends = |v: &dyn Fn(&(f64, f64, f64)) -> f64| of.iter().map(v).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
        let (short, long) = ends(&|x| x.0.min(x.1));
        let long = long.max(ends(&|x| x.0.max(x.1)).1);
        let bends = ends(&|x| x.2);
        let (rest, _, _) = inside(&self.shape);
        let e = |own: &Own, a: f64, c: f64| own.answer(&[[0.0; 3], [a, 0.0, 0.0], [rest * c, rest * (1.0 - c * c).sqrt(), 0.0]], &mut [[0.0; 3]; 3]) + own.rest.unwrap_or(0.0);
        let good = |a: f64, on: f64| (0..=4).map(|i| bends.0 + (bends.1 - bends.0) * i as f64 / 4.0).all(|c| (e(self, a, c) - e(less, a, c)).abs() * KCAL < 1.0 && e(self, a, c) > e(self, a - on, c));
        const ON: f64 = 0.005;
        let go = |from: f64, on: f64| (1..=200).map(|i| from + on * i as f64).take_while(|a| *a > 0.2 && good(*a, on)).last().unwrap_or(from);
        let stiff = (e(self, rest + 0.01, inside(&self.shape).2) + e(self, rest - 0.01, inside(&self.shape).2) - 2.0 * e(self, rest, inside(&self.shape).2)) / 1e-4;
        [go(short, -ON), go(long, ON), 0.5 * stiff]
    }

    /// Energy above the molecule at rest, and the force on each atom.
    pub fn answer(&self, x: &[[f64; 3]], forces: &mut [[f64; 3]]) -> f64 {
        if let Some(a) = &self.any {
            return a.answer(x, forces);
        }
        const TOP: usize = 16;
        let to = |j: usize| [x[j][0] - x[0][0], x[j][1] - x[0][1], x[j][2] - x[0][2]];
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let (u, v) = (to(1), to(2));
        let (a, b) = (dot(u, u).sqrt(), dot(v, v).sqrt());
        let [width, rest, about] = self.morse;
        let (ea, eb) = ((-width * (a - rest)).exp(), (-width * (b - rest)).exp());
        let cos = dot(u, v) / (a * b);
        let powers = |x: f64| {
            let mut p = [1.0; TOP];
            (1..TOP).for_each(|i| p[i] = p[i - 1] * x);
            p
        };
        let (p, q, t) = (powers(1.0 - ea), powers(1.0 - eb), powers(cos - about));
        let down = |p: &[f64; TOP], i: usize| if i == 0 { 0.0 } else { i as f64 * p[i - 1] };
        let (mut e, mut da, mut db, mut dt) = (0.0, 0.0, 0.0, 0.0);
        for ([i, j, k], c) in self.words.iter().zip(&self.numbers) {
            let c = 0.5 * c;
            let both = p[*i] * q[*j] + p[*j] * q[*i];
            e += c * both * t[*k];
            da += c * (down(&p, *i) * q[*j] + down(&p, *j) * q[*i]) * t[*k];
            db += c * (p[*i] * down(&q, *j) + p[*j] * down(&q, *i)) * t[*k];
            dt += c * both * down(&t, *k);
        }
        (da, db) = (da * width * ea, db * width * eb);
        let [least, most, spring] = self.edges;
        for (r, d) in [(a, &mut da), (b, &mut db)] {
            let past = (r - most).max(0.0) + (r - least).min(0.0);
            e += spring * past * past;
            *d += 2.0 * spring * past;
        }
        for i in 0..3 {
            let (n, m) = (u[i] / a, v[i] / b);
            let (fu, fv) = (da * n + dt * (m - cos * n) / a, db * m + dt * (n - cos * m) / b);
            forces[1][i] = -fu;
            forces[2][i] = -fv;
            forces[0][i] = fu + fv;
        }
        e
    }
}

/// The two bonds and the cosine between them.
fn inside(x: &[[f64; 3]]) -> (f64, f64, f64) {
    let to = |j: usize| -> [f64; 3] { std::array::from_fn(|k| x[j][k] - x[0][k]) };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let (u, v) = (to(1), to(2));
    let (a, b) = (dot(u, u).sqrt(), dot(v, v).sqrt());
    (a, b, dot(u, v) / (a * b))
}

/// Every power up to `top` in all, the second bond's no more than the first's.
fn words(top: usize) -> Vec<[usize; 3]> {
    (0..=top).flat_map(|i| (0..=i).flat_map(move |j| (0..=top).map(move |k| [i, j, k]))).filter(|w| w.iter().sum::<usize>() <= top).collect()
}

/// The polynomial nearest `solves` in energy and forces, the more so the lower they lie.
fn fitted(solves: &[&Lone], morse: [f64; 3], top: usize) -> Own {
    let low = solves.iter().map(|s| s.energy).fold(f64::INFINITY, f64::min);
    let words = words(top);
    let mut own = Own { atoms: 3, shape: Vec::new(), morse, words: Vec::new(), numbers: vec![1.0], rest: Some(low), edges: [0.0, f64::INFINITY, 0.0], any: None };
    // An energy counts by 1/(2 + a hundredth of its height) in 0.01 kcal/mol, and a force over a tenth of an angstrom beside it.
    let weight: Vec<f64> = solves.iter().map(|s| KCAL / (0.02 + 0.01 * (s.energy - low) * KCAL)).collect();
    let by = 0.1 / ANGSTROM;
    let rows = 10 * solves.len();
    // Column by column, each word's own energy and forces.
    let mut m: Vec<Vec<f64>> = words.iter().map(|w| {
        own.words = vec![*w];
        solves.iter().zip(&weight).flat_map(|(s, c)| {
            let mut f = [[0.0; 3]; 3];
            let e = own.answer(&s.at, &mut f);
            std::iter::once(c * e).chain(f.into_iter().flatten().map(move |f| c * by * f)).collect::<Vec<f64>>()
        }).collect()
    }).collect();
    let mut y: Vec<f64> = solves.iter().zip(&weight).flat_map(|(s, c)| std::iter::once(c * (s.energy - low)).chain(s.forces.iter().flatten().map(move |f| c * by * f)).collect::<Vec<f64>>()).collect();
    debug_assert_eq!(y.len(), rows);
    let sizes: Vec<f64> = m.iter_mut().map(|c| {
        let n = c.iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-300);
        c.iter_mut().for_each(|x| *x /= n);
        n
    }).collect();
    own.numbers = least(&mut m, &mut y).into_iter().zip(sizes).map(|(x, n)| x / n).collect();
    own.words = words;
    own
}

/// How much an energy counts, by how high it is, and a force beside it.
fn counts(solves: &[&Lone], low: f64) -> (Vec<f64>, f64) {
    (solves.iter().map(|s| KCAL / (0.02 + 0.01 * (s.energy - low) * KCAL)).collect(), 0.1 / ANGSTROM)
}

/// The numbers of `shell`'s words nearest `solves` in energy and forces, the more so the lower they lie.
fn solved_for(solves: &[&Lone], shell: Any) -> Own {
    let low = solves.iter().map(|s| s.energy).fold(f64::INFINITY, f64::min);
    let (weight, by) = counts(solves, low);
    let words = shell.words.numbers;
    let mut m: Vec<Vec<f64>> = vec![Vec::new(); words];
    for (columns, c) in super::shared(solves, |s| shell.columns(&s.at)).into_iter().zip(&weight) {
        for (m, column) in m.iter_mut().zip(columns) {
            m.extend(column.into_iter().enumerate().map(|(i, x)| if i == 0 { c * x } else { c * by * x }));
        }
    }
    let mut y: Vec<f64> = solves.iter().zip(&weight).flat_map(|(s, c)| std::iter::once(c * (s.energy - low)).chain(s.forces.iter().flatten().map(move |f| c * by * f)).collect::<Vec<f64>>()).collect();
    let sizes: Vec<f64> = m.iter_mut().map(|c| {
        let n = c.iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-300);
        c.iter_mut().for_each(|x| *x /= n);
        n
    }).collect();
    // Every number is held, very lightly, to nothing: the pairs of more than four atoms are not
    // independent, and what they leave open is not to be large.
    for (i, c) in m.iter_mut().enumerate() {
        c.extend((0..words).map(|j| if i == j { 1e-7 } else { 0.0 }));
    }
    y.extend(std::iter::repeat_n(0.0, words));
    let numbers = least(&mut m, &mut y).into_iter().zip(sizes).map(|(x, n)| x / n).collect();
    let atoms = shell.atoms;
    Own { atoms, shape: Vec::new(), morse: [0.0; 3], words: Vec::new(), numbers: Vec::new(), rest: Some(low), edges: [0.0, f64::INFINITY, 0.0], any: Some(Any { numbers, ..shell }) }
}

/// The least squares of `m x = y`, by columns turned one after another onto an axis.
pub(super) fn least(m: &mut [Vec<f64>], y: &mut [f64]) -> Vec<f64> {
    let k = m.len();
    let mut top = vec![0.0; k];
    for i in 0..k {
        let (now, rest) = m[i..].split_first_mut().expect("a column");
        let v = &mut now[i..];
        let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        top[i] = if v[0] > 0.0 { -n } else { n };
        v[0] -= top[i];
        let size = v.iter().map(|x| x * x).sum::<f64>();
        if size < 1e-28 {
            top[i] = 0.0;
            continue;
        }
        for c in rest.iter_mut().map(|c| &mut c[i..]).chain(std::iter::once(&mut y[i..])) {
            let t = 2.0 * v.iter().zip(c.iter()).map(|(a, b)| a * b).sum::<f64>() / size;
            c.iter_mut().zip(v.iter()).for_each(|(c, v)| *c -= t * v);
        }
    }
    let mut x = vec![0.0; k];
    for i in (0..k).rev() {
        let left = y[i] - (i + 1..k).map(|j| m[j][i] * x[j]).sum::<f64>();
        // A word that is nothing beyond the others says nothing.
        x[i] = if top[i].abs() < 1e-12 { 0.0 } else { left / top[i] };
    }
    x
}

/// Which atoms of a molecule are bonded: those no further apart than their covalent radii and
/// three tenths together (an element's measured size, `chem::elements`).
pub fn bonds(elements: &[u32], at: &[[f64; 3]]) -> Vec<(usize, usize)> {
    let size = |z: u32| crate::chem::elements::Element(z as u8).covalent_radius().expect("an element that bonds") * 1e10 / ANGSTROM;
    any::pairs(at.len()).into_iter().filter(|&(i, j)| (0..3).map(|k| (at[i][k] - at[j][k]).powi(2)).sum::<f64>().sqrt() < 1.3 * (size(elements[i]) + size(elements[j]))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Solves of a molecule whose energy is known: two springs that slacken, a bend, and a
    /// pull of the bonds on each other and on it.
    fn known(a: f64, b: f64, bend: f64) -> Lone {
        let at = vec![[0.1, 0.2, 0.3], [0.1 + a, 0.2, 0.3], [0.1 + b * bend.cos(), 0.2 + b * bend.sin(), 0.3]];
        let e = |x: &[[f64; 3]]| {
            let (a, b, c) = inside(x);
            let well = |r: f64| 0.18 * (1.0 - (-1.3 * (r - 1.7)).exp()).powi(2);
            -70.0 + well(a) + well(b) + 0.1 * (c.acos() - 1.9).powi(2) - 0.01 * (a - 1.7) * (b - 1.7) + 0.02 * (a + b - 3.4) * (c + 0.3)
        };
        let h = 1e-5;
        let forces = (0..3).map(|i| std::array::from_fn(|k| {
            let moved = |by: f64| { let mut x = at.clone(); x[i][k] += by; e(&x) };
            -(moved(h) - moved(-h)) / (2.0 * h)
        })).collect();
        Lone { energy: e(&at), forces, at }
    }

    #[test]
    fn a_known_molecule_is_found_from_its_solves() {
        let nodes = |n: usize, from: f64, to: f64| (0..n).map(move |i| 0.5 * (from + to) - 0.5 * (to - from) * (std::f64::consts::PI * (i as f64 + 0.5) / n as f64).cos());
        let solves: Vec<Lone> = nodes(8, 1.4, 2.2).enumerate().flat_map(|(i, a)| nodes(8, 1.4, 2.2).skip(i).flat_map(move |b| nodes(6, 1.3, 2.5).map(move |t| known(a, b, t)))).collect();
        let (own, (e, f, n)) = Own::fit(&solves).expect("a fit");
        println!("{} words of width {:.2}; held out {n}: {:.5} kcal/mol, {:.4} kcal/mol/A; edges {:?}", own.words.len(), own.morse[0], e * KCAL, f * KCAL / ANGSTROM, own.edges);
        assert!(n > 10 && e * KCAL < 0.01 && f * KCAL / ANGSTROM < 0.1);
        let (a, b, _) = inside(&own.shape);
        assert!((a - b).abs() < 1e-5, "{a} {b}");
        // At rest no solve of the known one is lower, and off the solves it is still right.
        let mut force = [[0.0; 3]; 3];
        assert!(own.answer(&own.shape, &mut force).abs() < 1e-9 && force.iter().flatten().all(|f| f.abs() < 1e-6));
        let far = known(1.95, 1.62, 2.05);
        let got = own.answer(&far.at, &mut force) + own.rest.expect("counted from the electrons'");
        assert!((got - far.energy).abs() * KCAL < 0.01, "{got} for {}", far.energy);
        assert!(own.edges[0] <= 1.41 && own.edges[1] >= 2.19 && own.edges[2] > 0.1);
    }

    #[test]
    fn a_known_molecule_of_four_is_found_from_its_solves() {
        // Three alike on a fourth: Morse's bonds, their pushes on each other, and the bends between.
        let e = |x: &[[f64; 3]]| {
            let far = |i: usize, j: usize| (0..3).map(|k| (x[i][k] - x[j][k]).powi(2)).sum::<f64>().sqrt();
            let mut e = -56.0;
            for i in 1..4 {
                e += 0.17 * (1.0 - (-1.1 * (far(0, i) - 1.92)).exp()).powi(2);
                for j in i + 1..4 {
                    e += 0.06 * (far(i, j) - 3.05).powi(2) + 0.02 * (far(0, i) + far(0, j) - 3.84) * (far(i, j) - 3.05);
                }
            }
            e
        };
        let rest = [[0.0; 3], [1.77, 0.0, 0.72], [-0.885, 1.533, 0.72], [-0.885, -1.533, 0.72]];
        let mut stream = crate::rng::Stream::at(1, 1, 1, crate::rng::Purpose::Teaching);
        let solves: Vec<Lone> = (0..150).map(|i| {
            let size = 0.05 + 0.3 * (i as f64 / 150.0);
            let at: Vec<[f64; 3]> = rest.iter().map(|r| r.map(|x| x + size * stream.normal())).collect();
            let forces = (0..4).map(|a| std::array::from_fn(|k| {
                let moved = |by: f64| { let mut y = at.clone(); y[a][k] += by; e(&y) };
                -(moved(1e-5) - moved(-1e-5)) / 2e-5
            })).collect();
            Lone { energy: e(&at), forces, at }
        }).collect();
        let bonds = bonds(&[7, 1, 1, 1], &rest);
        assert_eq!(bonds, [(0, 1), (0, 2), (0, 3)]);
        let (own, (miss, force, n)) = Own::fit_any(&[0, 1, 1, 1], &bonds, &solves).expect("a fit");
        let a = own.any.as_ref().expect("any"); println!("{n} held out: {:.4} kcal/mol, {:.4} kcal/mol/A; power {}, {} numbers, width {:.2}", miss * KCAL, force * KCAL / ANGSTROM, a.words.top, a.numbers.len(), a.width[0] * a.rest[0]);
        assert!(miss * KCAL < 0.05 && n >= 5);
        let mut f = vec![[0.0; 3]; 4];
        assert!(own.answer(&own.shape, &mut f).abs() < 1e-9 && f.iter().flatten().all(|f| f.abs() < 1e-5));
        // Rests where the known one does, whichever way it is turned.
        assert!((own.rest.expect("counted") - e(&own.shape)).abs() * KCAL < 0.01);
        assert!(own.whole(&own.shape));
        let mut apart = own.shape.clone();
        apart[2] = apart[2].map(|x| 2.0 * x);
        assert!(!own.whole(&apart));
    }
}
