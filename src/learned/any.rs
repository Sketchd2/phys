//! The own energy of a molecule of any few atoms: a polynomial in how far every two of its
//! atoms are from where they rest, the same whichever of its like atoms are exchanged.
//!
//! For each pair of atoms `y = 1 - exp(-a (r - r0))`, as Morse did; `r0` is the pair's length
//! at rest and `a` a share of it, one for all pairs. The words are the products of `y`s up to a
//! power, and words that an exchange of like atoms turns into each other have one number. Which
//! exchanges there are is found from the bonds: every renumbering that keeps the elements and who is
//! bonded to whom. Nothing in it is told what the molecule is.
//!
//! The pairs grow as the square of the atoms and the words as a power of that, so this is for some
//! half a dozen atoms: [`MOST`] words, and the power with them, is what a step can bear.
//!
//! **Past what was solved** springs hold every pair that would come nearer, and every bond that
//! would grow longer, than it is believed: a polynomial turns down where nothing holds it.

/// Words at the most: a molecule's answer takes a microsecond or two a thousand.
pub const MOST: usize = 3500;

/// Which two atoms a pair is of, for `n` atoms, in order.
pub fn pairs(n: usize) -> Vec<(usize, usize)> {
    (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j))).collect()
}

/// A molecule's exchanges: every order of its atoms with the same elements in the same places and
/// the same bonds.
pub fn exchanges(kinds: &[usize], bonds: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let n = kinds.len();
    let bound = |i: usize, j: usize| bonds.contains(&(i.min(j), i.max(j)));
    let mut out = Vec::new();
    let mut to: Vec<usize> = Vec::new();
    fn go(n: usize, kinds: &[usize], bound: &dyn Fn(usize, usize) -> bool, to: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        let i = to.len();
        if i == n {
            out.push(to.clone());
            return;
        }
        for j in 0..n {
            if kinds[i] == kinds[j] && !to.contains(&j) && (0..i).all(|k| bound(k, i) == bound(to[k], j)) {
                to.push(j);
                go(n, kinds, bound, to, out);
                to.pop();
            }
        }
    }
    go(n, kinds, &bound, &mut to, &mut out);
    out
}

/// What an exchange does to the pairs.
fn of_pairs(n: usize, exchange: &[usize]) -> Vec<usize> {
    let all = pairs(n);
    all.iter().map(|&(i, j)| {
        let (a, b) = (exchange[i].min(exchange[j]), exchange[i].max(exchange[j]));
        all.iter().position(|p| *p == (a, b)).expect("a pair")
    }).collect()
}

/// Pairs that an exchange turns into each other are of one class: the class of each, from nought.
pub fn classes(n: usize, exchanges: &[Vec<usize>]) -> Vec<usize> {
    let many = pairs(n).len();
    let turned: Vec<Vec<usize>> = exchanges.iter().map(|e| of_pairs(n, e)).collect();
    let mut out = vec![usize::MAX; many];
    let mut next = 0;
    for p in 0..many {
        if out[p] == usize::MAX {
            turned.iter().for_each(|t| out[t[p]] = next);
            next += 1;
        }
    }
    out
}

/// The words: each is an earlier one times one `y` more, and has a number shared with those an
/// exchange makes of it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Words {
    pub top: usize,
    /// `(earlier word, pair)`; the first word is one.
    from: Vec<(u32, u32)>,
    number: Vec<u32>,
    pub numbers: usize,
}

/// How many words `pairs` pairs have up to a power.
pub fn many(pairs: usize, top: usize) -> usize {
    (1..=top).fold(1usize, |m, k| m.saturating_mul(pairs + k) / k)
}

impl Words {
    pub fn new(n: usize, exchanges: &[Vec<usize>], top: usize) -> Words {
        let m = pairs(n).len();
        let turned: Vec<Vec<usize>> = exchanges.iter().map(|e| of_pairs(n, e)).collect();
        // A word is its pairs in order, each as often as its power.
        let mut words: Vec<Vec<usize>> = vec![Vec::new()];
        let mut from = vec![(0, 0)];
        let mut begin = 0;
        for _ in 0..top {
            let end = words.len();
            for w in begin..end {
                for p in words[w].last().copied().unwrap_or(0)..m {
                    let mut next = words[w].clone();
                    next.push(p);
                    words.push(next);
                    from.push((w as u32, p as u32));
                }
            }
            begin = end;
        }
        let mut seen = std::collections::HashMap::new();
        let number = words.iter().map(|w| {
            let first = turned.iter().map(|t| {
                let mut v: Vec<usize> = w.iter().map(|p| t[*p]).collect();
                v.sort();
                v
            }).min().expect("the order it is in");
            let next = seen.len() as u32;
            *seen.entry(first).or_insert(next)
        }).collect();
        Words { top, from, number, numbers: seen.len() }
    }

    /// The sum of the words by their numbers, and its slope by each `y`.
    fn sum(&self, y: &[f64], numbers: &[f64], slope: &mut [f64], room: &mut Vec<f64>) -> f64 {
        let n = self.from.len();
        room.clear();
        room.resize(2 * n, 0.0);
        let (value, back) = room.split_at_mut(n);
        value[0] = 1.0;
        let mut e = numbers[self.number[0] as usize];
        for k in 1..n {
            let (w, p) = self.from[k];
            value[k] = value[w as usize] * y[p as usize];
            back[k] = numbers[self.number[k] as usize];
            e += back[k] * value[k];
        }
        slope.iter_mut().for_each(|s| *s = 0.0);
        for k in (1..n).rev() {
            let (w, p) = self.from[k];
            slope[p as usize] += back[k] * value[w as usize];
            back[w as usize] += back[k] * y[p as usize];
        }
        e
    }

    /// Every number's own sum of words, and that sum's slopes by the `y`s: `[number][pair]`.
    pub fn each(&self, y: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>) {
        let (n, m) = (self.from.len(), y.len());
        let mut value = vec![1.0; n];
        let mut slopes = vec![0.0; n * m];
        let mut out = (vec![0.0; self.numbers], vec![vec![0.0; m]; self.numbers]);
        out.0[self.number[0] as usize] += 1.0;
        for k in 1..n {
            let (w, p) = (self.from[k].0 as usize, self.from[k].1 as usize);
            value[k] = value[w] * y[p];
            for q in 0..m {
                slopes[k * m + q] = slopes[w * m + q] * y[p] + if q == p { value[w] } else { 0.0 };
            }
            let to = self.number[k] as usize;
            out.0[to] += value[k];
            (0..m).for_each(|q| out.1[to][q] += slopes[k * m + q]);
        }
        out
    }
}

/// The own energy of a molecule of a few atoms.
#[derive(Debug, Clone, PartialEq)]
pub struct Any {
    pub atoms: usize,
    /// Each pair's class, and for each class the length at rest, the width, and the shortest and
    /// longest it is believed at (a pair that is not bonded has no longest).
    pub class: Vec<usize>,
    pub rest: Vec<f64>,
    pub width: Vec<f64>,
    pub short: Vec<f64>,
    pub long: Vec<f64>,
    pub spring: f64,
    pub words: Words,
    pub numbers: Vec<f64>,
}

impl Any {
    /// The pairs that are bonds.
    pub fn bonds(&self) -> Vec<(usize, usize)> {
        pairs(self.atoms).into_iter().zip(&self.class).filter(|(_, c)| self.long[**c].is_finite()).map(|x| x.0).collect()
    }

    /// Energy, and the force on each atom.
    pub fn answer(&self, x: &[[f64; 3]], forces: &mut [[f64; 3]]) -> f64 {
        thread_local!(static ROOM: std::cell::RefCell<Vec<f64>> = const { std::cell::RefCell::new(Vec::new()) });
        const TOP: usize = 64;
        let all = self.class.len();
        assert!(all <= TOP, "too many pairs");
        let (mut y, mut down, mut unit, mut slope) = ([0.0; TOP], [0.0; TOP], [[0.0; 3]; TOP], [0.0; TOP]);
        let mut e = 0.0;
        let mut held = [0.0; TOP];
        let mut p = 0;
        for i in 0..self.atoms {
            for j in i + 1..self.atoms {
                let d: [f64; 3] = std::array::from_fn(|k| x[j][k] - x[i][k]);
                let r = d.iter().map(|x| x * x).sum::<f64>().sqrt();
                let c = self.class[p];
                let fall = (-self.width[c] * (r - self.rest[c])).exp();
                (y[p], down[p], unit[p]) = (1.0 - fall, self.width[c] * fall, d.map(|x| x / r));
                let past = (r - self.long[c]).max(0.0) + (r - self.short[c]).min(0.0);
                e += self.spring * past * past;
                held[p] = 2.0 * self.spring * past;
                p += 1;
            }
        }
        e += ROOM.with(|room| self.words.sum(&y[..all], &self.numbers, &mut slope[..all], &mut room.borrow_mut()));
        forces.iter_mut().for_each(|f| *f = [0.0; 3]);
        let mut p = 0;
        for i in 0..self.atoms {
            for j in i + 1..self.atoms {
                let g = slope[p] * down[p] + held[p];
                (0..3).for_each(|k| {
                    forces[i][k] += g * unit[p][k];
                    forces[j][k] -= g * unit[p][k];
                });
                p += 1;
            }
        }
        e
    }

    /// Every number's own energy and forces, one after the other `(1 + 3 atoms)` rows a number: what
    /// the numbers are found by.
    pub fn columns(&self, x: &[[f64; 3]]) -> Vec<Vec<f64>> {
        let all = pairs(self.atoms);
        let (mut y, mut down, mut unit) = (Vec::new(), Vec::new(), Vec::new());
        for (p, &(i, j)) in all.iter().enumerate() {
            let d: [f64; 3] = std::array::from_fn(|k| x[j][k] - x[i][k]);
            let r = d.iter().map(|x| x * x).sum::<f64>().sqrt();
            let c = self.class[p];
            let fall = (-self.width[c] * (r - self.rest[c])).exp();
            y.push(1.0 - fall);
            down.push(self.width[c] * fall);
            unit.push(d.map(|x| x / r));
        }
        let (value, slopes) = self.words.each(&y);
        value.into_iter().zip(slopes).map(|(v, s)| {
            let mut out = vec![0.0; 1 + 3 * self.atoms];
            out[0] = v;
            for (p, &(i, j)) in all.iter().enumerate() {
                for k in 0..3 {
                    let g = s[p] * down[p] * unit[p][k];
                    out[1 + 3 * i + k] += g;
                    out[1 + 3 * j + k] -= g;
                }
            }
            out
        }).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exchanges_are_what_the_bonds_allow() {
        // Water, ammonia, methane, and methanol, whose fourth hydrogen is not one of the three.
        assert_eq!(exchanges(&[0, 1, 1], &[(0, 1), (0, 2)]).len(), 2);
        assert_eq!(exchanges(&[0, 1, 1, 1], &[(0, 1), (0, 2), (0, 3)]).len(), 6);
        assert_eq!(exchanges(&[0, 1, 1, 1, 1], &[(0, 1), (0, 2), (0, 3), (0, 4)]).len(), 24);
        let methanol = exchanges(&[0, 1, 2, 2, 2, 2], &[(0, 1), (0, 2), (0, 3), (0, 4), (1, 5)]);
        assert_eq!(methanol.len(), 6);
        assert!(methanol.iter().all(|e| e[5] == 5));
        let c = classes(6, &methanol);
        // C-O, C-H, C..HO, O..H, O-H, H..H of the methyl, H..HO.
        assert_eq!(c.iter().max(), Some(&6));
    }

    #[test]
    fn the_answer_is_the_words_and_its_slopes_and_the_same_exchanged() {
        let kinds = [0, 1, 1, 1];
        let all = exchanges(&kinds, &[(0, 1), (0, 2), (0, 3)]);
        let class = classes(4, &all);
        let words = Words::new(4, &all, 4);
        assert_eq!(words.from.len(), many(6, 4));
        let numbers: Vec<f64> = (0..words.numbers).map(|i| (i as f64 * 1.7).sin()).collect();
        let any = Any { atoms: 4, class, rest: vec![1.9, 3.1], width: vec![1.1, 0.7], short: vec![1.0, 2.9], long: vec![2.0, f64::INFINITY], spring: 0.3, words, numbers };
        assert_eq!(any.bonds(), [(0, 1), (0, 2), (0, 3)]);
        let x = [[0.1, 0.0, 0.2], [1.9, 0.3, 0.1], [-0.4, 1.8, 0.3], [-0.6, -0.7, 1.9]];
        let mut f = [[0.0; 3]; 4];
        let e = any.answer(&x, &mut f);
        for (i, k) in [(0, 0), (1, 1), (2, 2), (3, 0)] {
            let at = |by: f64| { let mut y = x; y[i][k] += by; any.answer(&y, &mut [[0.0; 3]; 4]) };
            let want = -(at(1e-5) - at(-1e-5)) / 2e-5;
            assert!((f[i][k] - want).abs() < 1e-7, "{} {want}", f[i][k]);
        }
        // Two hydrogens exchanged.
        assert!((any.answer(&[x[0], x[2], x[1], x[3]], &mut [[0.0; 3]; 4]) - e).abs() < 1e-12);
        // By the columns, less the springs.
        let free = Any { spring: 0.0, ..any.clone() };
        let e = free.answer(&x, &mut f);
        let columns = free.columns(&x);
        let sum = |row: usize| columns.iter().zip(&free.numbers).map(|(c, n)| c[row] * n).sum::<f64>();
        assert!((sum(0) - e).abs() < 1e-12);
        (0..12).for_each(|r| assert!((sum(1 + r) - f[r / 3][r % 3]).abs() < 1e-11));
    }
}
