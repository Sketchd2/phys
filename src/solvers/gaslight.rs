//! Light in a slice of a disc ([`super::gasgrid`]'s wedge): the star's, which comes straight and stops in the grains, and
//! the grains' own, which goes from one to the next until it gets out.
//!
//! The star's is followed out along each row of cells. The grains' is kept as how much of it there is in each cell, and goes down the way that
//! falls, a third of the way it gets between two grains for each share of a difference and never faster than light (Levermore
//! and Pomraning 1981). Both of them and the gas's warmth are taken at the step's end, for light settles in minutes and a step
//! is days. SI throughout; gas and grains are as warm as each other.

use super::gasgrid::{Size, Slice};
use crate::units::{C, K_B, SIGMA_SB};
use std::f64::consts::PI;

pub(crate) const A: f64 = 4.0 * SIGMA_SB / C;
/// The sky's own warmth, K.
pub(crate) const SKY: f64 = 2.725;

/// What the light is, and what stands in its way.
pub struct Light {
    /// W, and how much of it a kilogram of gas with its grains stops, m^2/kg.
    pub star: f64,
    pub stops: f64,
    /// The same for light such as a thing at this many K gives off.
    pub stops_at: fn(f64) -> f64,
    /// Mass of one of the gas's molecules, kg.
    pub molecule: f64,
    /// What is in the star's way before the first cell of each row, in grains' worths.
    pub before: Vec<f64>,
    /// The grains' own light in each cell, J/m^3.
    pub own: Vec<f64>,
}

/// J, for each radian round, in a [`Light::go`]: taken from the star, and lost out of the top and the bottom.
#[derive(Debug, Clone, Copy, Default)]
pub struct Went {
    pub took: f64,
    pub out: f64,
    /// Times round the solver, at the most.
    pub rounds: usize,
}

impl Light {
    /// In balance with the gas as it is. Inward of the slice is taken to be more of the same disc, for as far as the slice's
    /// inner edge is from the star, and to stay as it is.
    pub fn new(s: &Slice, star: f64, stops: f64, stops_at: fn(f64) -> f64, molecule: f64) -> Light {
        let before = (0..s.n[1]).map(|j| { let [r, z] = s.place(0, j); s.gas(0, j)[0] * stops * r.hypot(z) }).collect();
        let mut l = Light { star, stops, stops_at, molecule, before, own: Vec::new() };
        l.own = (0..s.cells.len()).map(|k| A * l.kelvin(s, k).powi(4)).collect();
        l
    }

    pub fn kelvin(&self, s: &Slice, k: usize) -> f64 {
        let w = s.gas(k % s.n[0], k / s.n[0]);
        w[4] / w[0] * self.molecule / K_B
    }

    /// The star's light stopped in each cell, W for each radian round.
    pub fn falls(&self, s: &Slice) -> Vec<f64> {
        let [nr, nz] = s.n;
        let mut q = vec![0.0; nr * nz];
        for j in 0..nz {
            // The share of all ways out that lie in this row: its face over the square of its distance.
            let r = { let [r, z] = s.place(0, j); r.hypot(z) - 0.5 * s.size.across[0][j * nr] };
            let mut left = self.star / (4.0 * PI) * s.size.face[0][j * (nr + 1)] / (r * r) * (-self.before[j]).exp();
            for i in 0..nr {
                let k = j * nr + i;
                let took = -left * (-self.stops * s.cells[k][0] * s.size.across[0][k]).exp_m1();
                q[k] = took;
                left -= took;
            }
        }
        q
    }

    /// `dt` on: the gas warmed and cooled where it is.
    pub fn go(&mut self, s: &mut Slice, dt: f64) -> Went {
        let n = s.cells.len();
        let q = self.falls(s);
        let cv = K_B / self.molecule / (s.gamma - 1.0);
        let had: Vec<f64> = (0..n).map(|k| self.kelvin(s, k)).collect();
        let mut t = had.clone();
        let holds: Vec<f64> = (0..n).map(|k| s.cells[k][0] * cv * s.size.room[k]).collect();
        let far: Vec<f64> = (0..s.n[0]).map(|i| s.place(i, s.n[1] / 2)[0]).collect();
        let way = |k: usize, t: f64| s.cells[k][0] * (self.stops_at)(t);
        let lies = Lies { n: s.n, size: &s.size, far: &far, way: &way, holds: &holds, open: [false, false, true, true], tries: 8 };
        let went = lies.settle(&mut self.own, &mut t, &q, dt);
        for k in 0..n {
            s.cells[k][4] += s.cells[k][0] * cv * (t[k] - had[k]);
        }
        went
    }
}

/// What light goes about in: cells, what stands in its way there, and what warms them.
pub(crate) struct Lies<'a> {
    pub n: [usize; 2],
    pub size: &'a Size,
    /// Of each column, how far from the star.
    pub far: &'a [f64],
    /// What a cell has in the way of light such as a thing at this many K gives off, for each metre.
    pub way: &'a dyn Fn(usize, f64) -> f64,
    /// J to warm each by a degree.
    pub holds: &'a [f64],
    /// Whether light gets out inward, outward, below and above.
    pub open: [bool; 4],
    pub tries: usize,
}

impl Lies<'_> {
    /// Each cell's light `own` and warmth `t`, `dt` on, where `q` W falls on it.
    pub fn settle(&self, light: &mut Vec<f64>, t: &mut [f64], q: &[f64], dt: f64) -> Went {
        let ([nr, nz], size) = (self.n, self.size);
        let n = nr * nz;
        let mut went = Went { took: q.iter().sum::<f64>() * dt, ..Went::default() };
        let (had, own) = (t.to_vec(), light.clone());
        let sky = A * SKY.powi(4);
        // Out of an end it goes one way, at half its speed on the whole.
        let mut out = vec![0.0; n];
        for (e, _) in self.open.iter().enumerate().filter(|(_, o)| **o) {
            for x in 0..if e < 2 { nz } else { nr } {
                let (k, face) = match e {
                    0 => (x * nr, size.face[0][x * (nr + 1)]),
                    1 => (x * nr + nr - 1, size.face[0][x * (nr + 1) + nr]),
                    2 => (x, size.face[1][x]),
                    _ => (n - nr + x, size.face[1][n + x]),
                };
                out[k] += 0.5 * C * face;
            }
        }
        for _ in 0..self.tries {
            let way: Vec<f64> = (0..n).map(|k| (self.way)(k, t[k])).collect();
            // How readily it goes through each face.
            let through = |a: usize, b: usize, v: usize, face: f64| {
                let d = 0.5 * (size.across[v][a] + size.across[v][b]);
                // Where next to nothing is in its way it still goes no farther than about its distance from the star before the way is another.
                let w = 0.5 * (way[a] + way[b]) + 1.0 / self.far[a % nr];
                let e = 0.5 * (light[a] + light[b]);
                let x = (light[a] - light[b]).abs() / (d * w * e);
                face * C * (2.0 + x) / (6.0 + 3.0 * x + x * x) / (w * d)
            };
            let mut right = vec![0.0; n];
            let mut above = vec![0.0; n];
            for k in 0..n {
                let (i, j) = (k % nr, k / nr);
                if i + 1 < nr { right[k] = through(k, k + 1, 0, size.face[0][j * (nr + 1) + i + 1]); }
                if j + 1 < nz { above[k] = through(k, k + nr, 1, size.face[1][k + nr]); }
            }
            let (mut diag, mut rhs) = (vec![0.0; n], vec![0.0; n]);
            // T' = give + take E, the fourth power being taken along its slope at the last guess.
            let (mut give, mut take) = (vec![0.0; n], vec![0.0; n]);
            for k in 0..n {
                let (i, j, v) = (k % nr, k / nr, size.room[k]);
                let hold = self.holds[k] / dt;
                let c = way[k] * C * v;
                let steep = 4.0 * A * t[k].powi(3);
                let under = hold + c * steep;
                // Where nothing is, nothing is warmed.
                (give[k], take[k]) = if under > 0.0 { ((hold * had[k] + q[k] + 0.75 * c * steep * t[k]) / under, c / under) } else { (t[k], 0.0) };
                diag[k] = v / dt + if under > 0.0 { c * hold / under } else { 0.0 } + right[k] + above[k] + out[k];
                rhs[k] = v / dt * own[k] + c * steep * (give[k] - 0.75 * t[k]) + out[k] * sky;
                if i > 0 { diag[k] += right[k - 1]; }
                if j > 0 { diag[k] += above[k - nr]; }
            }
            went.rounds = went.rounds.max(solve(&diag, &right, &above, &rhs, light, nr, nz));
            let mut moved = 0.0f64;
            for k in 0..n {
                let to = (give[k] + take[k] * light[k]).clamp(0.5 * t[k], 2.0 * t[k]).max(SKY);
                moved = moved.max((to / t[k] - 1.0).abs());
                t[k] = to;
            }
            if moved < 1e-5 { break; }
        }
        went.out = dt * (0..n).map(|k| out[k] * (light[k] - sky)).sum::<f64>();
        went
    }
}

/// Conjugate gradients, each column solved exactly at every turn. Says how many turns it took.
fn solve(diag: &[f64], right: &[f64], above: &[f64], b: &[f64], x: &mut [f64], nr: usize, nz: usize) -> usize {
    let n = diag.len();
    let times = |x: &[f64]| -> Vec<f64> {
        (0..n).map(|k| {
            let (i, j) = (k % nr, k / nr);
            let mut y = diag[k] * x[k];
            if i + 1 < nr { y -= right[k] * x[k + 1]; }
            if i > 0 { y -= right[k - 1] * x[k - 1]; }
            if j + 1 < nz { y -= above[k] * x[k + nr]; }
            if j > 0 { y -= above[k - nr] * x[k - nr]; }
            y
        }).collect()
    };
    let mut low = diag.to_vec();
    for k in nr..n { low[k] -= above[k - nr] * above[k - nr] / low[k - nr]; }
    let columns = |r: &[f64]| {
        let mut z = r.to_vec();
        for k in nr..n { z[k] += above[k - nr] / low[k - nr] * z[k - nr]; }
        for k in (0..n).rev() {
            if k + nr < n { z[k] += above[k] * z[k + nr]; }
            z[k] /= low[k];
        }
        z
    };
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let ax = times(x);
    let mut r: Vec<f64> = b.iter().zip(&ax).map(|(b, a)| b - a).collect();
    let mut z = columns(&r);
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    let enough = 1e-20 * dot(b, &columns(b));
    for turn in 0..2000 {
        if !(rz > enough) { return turn; }
        let ap = times(&p);
        let a = rz / dot(&p, &ap);
        for k in 0..n { x[k] += a * p[k]; r[k] -= a * ap[k]; }
        z = columns(&r);
        let next = dot(&r, &z);
        let b = next / rz;
        rz = next;
        for k in 0..n { p[k] = z[k] + b * p[k]; }
    }
    2000
}
