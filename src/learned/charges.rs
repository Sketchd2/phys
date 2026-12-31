//! What charges do to each other, whole.
//!
//! Each atom carries a fixed charge, a little spread, and the charges of different
//! molecules pull on each other without end through a box that repeats. That is the one
//! thing here known in closed form that reaches past a network's sight, so it is worked
//! out and not learned. It is split by a Gaussian: the smooth part by its waves, and what
//! the Gaussian leaves by near pairs. A molecule's own charges do not meet, for its own
//! energy is known whole ([`own`](super::own)); those of its images do.
//!
//! For two days' work the near part was given to the small network to learn, to save the
//! sum. It could not: 110 meV/A off its teacher at a reach of 6.5 A, where this costs a
//! twentieth of what the network does.

use super::{network, Answer, Arrangement};
use crate::ewald::erf_over_r;
use std::f64::consts::PI;

/// Waves whose Gaussian is under this are left out.
const FAINT: f64 = 1e-11;

#[derive(Debug, Clone, PartialEq)]
pub struct Charges {
    /// A molecule's charges, atom by atom, adding to nothing.
    pub each: Vec<f64>,
    /// The width of the Gaussian that parts smooth from near, bohr: a matter of cost, not of the answer.
    pub width: f64,
    /// How spread the charges are: two of them pull as `erf(smear r)/r`.
    pub smear: f64,
}

/// The charge of each kind of atom that comes nearest a lone molecule's own dipoles: `kinds` are its
/// atoms', and every solve is where they were, the dipole, and how much it counts. A molecule has
/// no charge in all. How far the dipoles are then missed, as a share of them, comes with it.
pub fn from_dipoles(kinds: &[usize], solves: &[(Vec<[f64; 3]>, [f64; 3], f64)]) -> Option<(Vec<f64>, f64)> {
    let n = kinds.iter().max()? + 1;
    // The least squares with the sum held: one row and column more.
    let mut m = vec![vec![0.0; n + 2]; n + 1];
    kinds.iter().for_each(|&k| {
        m[k][n] += 1.0;
        m[n][k] += 1.0;
    });
    let arm = |at: &[[f64; 3]], x: usize| {
        let mut a = vec![0.0; n];
        kinds.iter().zip(at).for_each(|(&k, r)| a[k] += r[x] - at[0][x]);
        a
    };
    for (at, dipole, counts) in solves {
        for x in 0..3 {
            let a = arm(at, x);
            for i in 0..n {
                (0..n).for_each(|j| m[i][j] += counts * a[i] * a[j]);
                m[i][n + 1] += counts * a[i] * dipole[x];
            }
        }
    }
    // Gauss's elimination, the largest first.
    let size = m.iter().flatten().fold(0.0f64, |s, x| s.max(x.abs()));
    for i in 0..=n {
        let p = (i..=n).max_by(|a, b| m[*a][i].abs().total_cmp(&m[*b][i].abs()))?;
        m.swap(i, p);
        if m[i][i].abs() < 1e-10 * size {
            return None;
        }
        for j in (0..=n).filter(|j| *j != i) {
            let t = m[j][i] / m[i][i];
            (i..n + 2).for_each(|k| m[j][k] -= t * m[i][k]);
        }
    }
    let of: Vec<f64> = (0..n).map(|i| m[i][n + 1] / m[i][i]).collect();
    let (mut off, mut all) = (0.0, 0.0);
    for (at, dipole, counts) in solves {
        for x in 0..3 {
            off += counts * (arm(at, x).iter().zip(&of).map(|(a, q)| a * q).sum::<f64>() - dipole[x]).powi(2);
            all += counts * dipole[x].powi(2);
        }
    }
    Some((kinds.iter().map(|&k| of[k]).collect(), (off / all).sqrt()))
}

impl Charges {
    pub fn answer(&self, a: &Arrangement) -> Answer {
        if a.edge.is_infinite() {
            return self.open(a);
        }
        let mut out = self.smooth(a);
        let m = self.each.len();
        let wide = 1.0 / (2f64.sqrt() * self.width);
        // Where the Gaussian has left less than 2e-10 of a pull.
        for p in network::pairs(a, 4.5 / wide) {
            let r = p.d.iter().map(|x| x * x).sum::<f64>().sqrt();
            let own = p.i / m == p.j / m && (0..3).all(|x| (a.at[p.j][x] - a.at[p.i][x] - p.d[x]).abs() < 1e-6);
            let (smooth, meets) = (erf_over_r(r, 1.0 / wide), if own { (0.0, 0.0) } else { erf_over_r(r, 1.0 / self.smear) });
            let q = self.each[p.i % m] * self.each[p.j % m];
            out.energy += q * (meets.0 - smooth.0);
            let slope = q * (meets.1 - smooth.1);
            out.stretch += slope * r;
            for x in 0..3 {
                let g = slope * p.d[x] / r;
                out.forces[p.i][x] += g;
                out.forces[p.j][x] -= g;
            }
        }
        // Each charge met itself in the smooth part.
        out.energy -= a.at.iter().enumerate().map(|(i, _)| self.each[i % m].powi(2)).sum::<f64>() * wide / PI.sqrt();
        out
    }

    /// Nothing repeats: every two of them, once.
    fn open(&self, a: &Arrangement) -> Answer {
        let m = self.each.len();
        let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; a.at.len()], stretch: 0.0 };
        for i in 0..a.at.len() {
            for j in (i / m + 1) * m..a.at.len() {
                let d: [f64; 3] = std::array::from_fn(|x| a.at[j][x] - a.at[i][x]);
                let r = d.iter().map(|x| x * x).sum::<f64>().sqrt();
                let (e, slope) = erf_over_r(r, 1.0 / self.smear);
                let q = self.each[i % m] * self.each[j % m];
                out.energy += q * e;
                out.stretch += q * slope * r;
                for x in 0..3 {
                    out.forces[i][x] += q * slope * d[x] / r;
                    out.forces[j][x] -= q * slope * d[x] / r;
                }
            }
        }
        out
    }

    /// `2 pi/V` times the sum over waves of `exp(-(k w)^2/2)/k^2 |S|^2`, `S` the
    /// charges' own sum; its forces; and its answer to stretching. A wave's `S` does not
    /// change as everything grows, so that slope is each term times `(k w)^2 - 1`.
    fn smooth(&self, a: &Arrangement) -> Answer {
        let (n, m) = (a.at.len(), self.each.len());
        let step = a.box_of().map(|l| 2.0 * PI / l);
        let most = (-2.0 * FAINT.ln()).sqrt() / self.width;
        let ([_, ly, lz], [xy, xz, yz]) = (a.box_of(), a.lean_of());
        // A wave goes a whole number of times along each side, and along none faster than its own length lets it.
        let tops = if a.square() { step.map(|s| (most / s).floor() as i32) } else { a.rows().map(|r| (most * r.iter().map(|x| x * x).sum::<f64>().sqrt() / (2.0 * PI)).floor() as i32) };
        let top = tops.into_iter().max().expect("three");
        let before = 4.0 * PI / a.edge.powi(3); // both k and -k
        // e^{i k x} for each atom, axis and whole number of waves.
        let mut waves = vec![(1.0, 0.0); n * 3 * (top as usize + 1)];
        for i in 0..n {
            // How far along each side it is, times that side's reach along its axis.
            let [x, y, z] = a.at[i];
            let y = y - yz * (z / lz);
            let along = [x - xy * (y / ly) - xz * (z / lz), y, z];
            for x in 0..3 {
                let row = &mut waves[(i * 3 + x) * (top as usize + 1)..][..top as usize + 1];
                let (s, c) = (step[x] * along[x]).sin_cos();
                for k in 1..row.len() {
                    let (p, q) = row[k - 1];
                    row[k] = (p * c - q * s, p * s + q * c);
                }
            }
        }
        let wave = |i: usize, x: usize, k: i32| -> (f64, f64) {
            let (c, s) = waves[(i * 3 + x) * (top as usize + 1) + k.unsigned_abs() as usize];
            if k < 0 { (c, -s) } else { (c, s) }
        };
        let mut out = Answer { energy: 0.0, forces: vec![[0.0; 3]; n], stretch: 0.0 };
        let (mut two, mut own) = (vec![(0.0, 0.0); n], vec![(0.0, 0.0); n]);
        for kx in 0..=tops[0] {
            for ky in -tops[1]..=tops[1] {
                let (k0, k1) = (step[0] * kx as f64, step[1] * (ky as f64 - xy * (step[0] * kx as f64) / (2.0 * PI)));
                if (kx == 0 && ky < 0) || k0.powi(2) + k1.powi(2) > most * most {
                    continue;
                }
                for i in 0..n {
                    let ((a, b), (c, d)) = (wave(i, 0, kx), wave(i, 1, ky));
                    two[i] = (a * c - b * d, a * d + b * c);
                }
                for kz in -tops[2]..=tops[2] {
                    if kx == 0 && ky == 0 && kz <= 0 {
                        continue;
                    }
                    let k = [k0, k1, step[2] * (kz as f64 - (xz * k0 + yz * k1) / (2.0 * PI))];
                    let k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2];
                    if k2 > most * most {
                        continue;
                    }
                    let (mut c, mut s) = (0.0, 0.0);
                    for i in 0..n {
                        let ((p, q), (u, v)) = (two[i], wave(i, 2, kz));
                        own[i] = (p * u - q * v, p * v + q * u);
                        c += self.each[i % m] * own[i].0;
                        s += self.each[i % m] * own[i].1;
                    }
                    let wide = k2 * self.width * self.width;
                    let g = before * (-0.5 * wide).exp() / k2;
                    let term = g * (c * c + s * s);
                    out.energy += term;
                    out.stretch += term * (wide - 1.0);
                    for i in 0..n {
                        let f = 2.0 * g * self.each[i % m] * (c * own[i].1 - s * own[i].0);
                        (0..3).for_each(|x| out.forces[i][x] += f * k[x]);
                    }
                }
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn charges_are_found_from_their_dipoles() {
        // A molecule of three kinds, four atoms, whose dipoles charges do make, seen from afar.
        let (kinds, each) = ([0, 1, 1, 2], [-0.7, 0.2, 0.2, 0.3]);
        let shape = |i: usize| -> Vec<[f64; 3]> { (0..4).map(|a| std::array::from_fn(|x| 5.0 + ((a * 7 + x * 3 + i * 11) as f64).sin() * 2.0)).collect() };
        let solves: Vec<_> = (0..5).map(|i| {
            let at = shape(i);
            let d = std::array::from_fn(|x| at.iter().zip(&each).map(|(r, q)| r[x] * q).sum());
            (at, d, 1.0 + i as f64)
        }).collect();
        let (got, off) = from_dipoles(&kinds, &solves).expect("charges");
        assert!(got.iter().zip(&each).all(|(a, b)| (a - b).abs() < 1e-9) && off < 1e-9, "{got:?} {off}");
        // One kind has nothing to give another.
        assert!(from_dipoles(&[0, 0], &[(vec![[0.0; 3], [1.0, 0.0, 0.0]], [0.0; 3], 1.0)]).is_none_or(|(q, _)| q.iter().all(|q| q.abs() < 1e-9)));
    }
}
