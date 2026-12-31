//! The small network: an energy for each atom out of where its neighbours are.
//!
//! Every atom sees its neighbours as a density: `radials` smooth functions of the
//! distance, nothing at the reach, times the sixteen real harmonics to `l = 3`, kept
//! apart by the neighbour's element. The learned weights mix those channels, the
//! products of the mixed channels that do not turn with the box (one for every pair
//! of channels and every `l`) go through two dense layers, and one number comes out.
//! Elements are numbered as they come in the file: nothing here knows water.
//!
//! The forces are the same sums gone through backwards, by hand; the tests hold them
//! against differences of the energy.

use super::{Answer, Arrangement};

/// Harmonics to `l = 3`.
const LM: usize = 16;
/// Where each `l` begins among them.
const FROM: [usize; 5] = [0, 1, 4, 9, 16];

/// The learned numbers and what they are for.
#[derive(Debug, Clone, PartialEq)]
pub struct Network {
    /// How far an atom sees, bohr.
    pub reach: f64,
    pub kinds: usize,
    pub radials: usize,
    pub mixes: usize,
    pub hidden: usize,
    /// `[kind][l][channel][mix]`, a channel being a neighbour's kind and a radial.
    pub mix: Vec<f64>,
    /// `[kind][feature]`: taken off and divided by before the layers.
    pub mean: Vec<f64>,
    pub spread: Vec<f64>,
    /// `[kind][feature][hidden]`, `[kind][hidden]`.
    pub first: Vec<f64>,
    pub first_shift: Vec<f64>,
    /// `[kind][hidden][hidden]`, `[kind][hidden]`.
    pub second: Vec<f64>,
    pub second_shift: Vec<f64>,
    /// `[kind][hidden]`, hartree; `[kind]`, hartree.
    pub last: Vec<f64>,
    pub rest: Vec<f64>,
}

/// Two atoms within reach of each other, once: `d` from `i` to `j`'s image.
pub(super) struct Pair {
    pub i: usize,
    pub j: usize,
    pub d: [f64; 3],
}

/// Every pair of images nearer than `reach`, each once.
pub(super) fn pairs(a: &Arrangement, reach: f64) -> Vec<Pair> {
    if !a.square() {
        return pairs_leaning(a, reach);
    }
    let (n, sides) = (a.at.len(), a.box_of());
    let mut out = Vec::with_capacity(n * 32);
    // One axis at a time: the images of this separation that could be near enough.
    let near = |d: f64, l: f64, out: &mut Vec<f64>| {
        out.clear();
        if l.is_infinite() {
            out.extend(Some(d).filter(|x| x.abs() < reach));
            return;
        }
        let span = (reach / l + 0.5).floor() as i32;
        let d = d - l * (d / l).round();
        out.extend((-span..=span).map(|k| d + l * k as f64).filter(|x| x.abs() < reach));
    };
    let (mut xs, mut ys, mut zs) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..n {
        for j in i..n {
            near(a.at[j][0] - a.at[i][0], sides[0], &mut xs);
            near(a.at[j][1] - a.at[i][1], sides[1], &mut ys);
            near(a.at[j][2] - a.at[i][2], sides[2], &mut zs);
            for &x in &xs {
                for &y in &ys {
                    let two = x * x + y * y;
                    if two >= reach * reach {
                        continue;
                    }
                    for &z in &zs {
                        if two + z * z >= reach * reach {
                            continue;
                        }
                        // An atom and its own images: half of them, for the other half is the same pairs.
                        if i == j && !(x > 1e-9 || (x.abs() <= 1e-9 && (y > 1e-9 || (y.abs() <= 1e-9 && z > 1e-9)))) {
                            continue;
                        }
                        out.push(Pair { i, j, d: [x, y, z] });
                    }
                }
            }
        }
    }
    out
}

/// The same in a box that leans: a step along its third side is one along the other axes too, and one along its second is one along x.
pub(super) fn pairs_leaning(a: &Arrangement, reach: f64) -> Vec<Pair> {
    let ([lx, ly, lz], [xy, xz, yz]) = (a.box_of(), a.lean_of());
    // The whole steps that leave this separation within reach along one axis.
    let steps = |d: f64, l: f64| ((-reach - d) / l).ceil() as i32..=((reach - d) / l).floor() as i32;
    let mut out = Vec::with_capacity(a.at.len() * 32);
    for i in 0..a.at.len() {
        for j in i..a.at.len() {
            let d: [f64; 3] = std::array::from_fn(|x| a.at[j][x] - a.at[i][x]);
            for k in steps(d[2], lz) {
                let k = k as f64;
                let (z, dy, dx) = (d[2] + k * lz, d[1] + k * yz, d[0] + k * xz);
                for m in steps(dy, ly) {
                    let m = m as f64;
                    let (y, dx) = (dy + m * ly, dx + m * xy);
                    let left = reach * reach - z * z - y * y;
                    if left <= 0.0 {
                        continue;
                    }
                    for n in steps(dx, lx) {
                        let x = dx + n as f64 * lx;
                        // Half of an atom's own images, as above; which half goes by the steps, that are whole.
                        if x * x >= left || i == j && (k, m, n) <= (0.0, 0.0, 0) {
                            continue;
                        }
                        out.push(Pair { i, j, d: [x, y, z] });
                    }
                }
            }
        }
    }
    out
}

/// The harmonics at a direction and their slopes as functions of the three numbers.
pub(super) fn harmonics(u: [f64; 3]) -> ([f64; LM], [[f64; 3]; LM]) {
    let [x, y, z] = u;
    let a = 3f64.sqrt();
    let b = 15f64.sqrt();
    let c = 5f64.sqrt() / 2.0;
    let (d, e, f, g) = ((35.0f64 / 8.0).sqrt(), 105f64.sqrt(), (21.0f64 / 8.0).sqrt(), 7f64.sqrt() / 2.0);
    (
        [
            1.0,
            a * x,
            a * y,
            a * z,
            b * x * y,
            b * y * z,
            c * (3.0 * z * z - 1.0),
            b * x * z,
            b / 2.0 * (x * x - y * y),
            d * y * (3.0 * x * x - y * y),
            e * x * y * z,
            f * y * (5.0 * z * z - 1.0),
            g * z * (5.0 * z * z - 3.0),
            f * x * (5.0 * z * z - 1.0),
            e / 2.0 * z * (x * x - y * y),
            d * x * (x * x - 3.0 * y * y),
        ],
        [
            [0.0; 3],
            [a, 0.0, 0.0],
            [0.0, a, 0.0],
            [0.0, 0.0, a],
            [b * y, b * x, 0.0],
            [0.0, b * z, b * y],
            [0.0, 0.0, 6.0 * c * z],
            [b * z, 0.0, b * x],
            [b * x, -b * y, 0.0],
            [6.0 * d * x * y, 3.0 * d * (x * x - y * y), 0.0],
            [e * y * z, e * x * z, e * x * y],
            [0.0, f * (5.0 * z * z - 1.0), 10.0 * f * y * z],
            [0.0, 0.0, g * (15.0 * z * z - 3.0)],
            [f * (5.0 * z * z - 1.0), 0.0, 10.0 * f * x * z],
            [e * x * z, -e * y * z, e / 2.0 * (x * x - y * y)],
            [3.0 * d * (x * x - y * y), -6.0 * d * x * y, 0.0],
        ],
    )
}

/// The smooth step and its slope: `x / (1 + e^-x)`.
fn silu(x: f64) -> (f64, f64) {
    let s = 1.0 / (1.0 + (-x).exp());
    (x * s, s * (1.0 + x * (1.0 - s)))
}

impl Network {
    /// Products that do not turn: one for each `l` and each pair of mixes.
    pub fn features(&self) -> usize {
        4 * self.mixes * (self.mixes + 1) / 2
    }

    /// The radial functions at a distance, and their slopes: sines over the distance,
    /// brought to nothing at the reach with two slopes nothing as well.
    fn radial(&self, s: f64, value: &mut [f64], slope: &mut [f64]) {
        let t = (s / self.reach).clamp(1e-3, 1.0);
        let (q, p) = ((1.0 - t) * (1.0 - t), 1.0 + 3.0 * t + 6.0 * t * t);
        let (cut, down) = (q * (1.0 - t) * p, -30.0 * q * t * t);
        let (s1, c1) = (std::f64::consts::PI * t).sin_cos();
        let (mut sn, mut cn) = (s1, c1);
        for n in 0..self.radials {
            let w = (n + 1) as f64 * std::f64::consts::PI;
            value[n] = sn / t * cut;
            slope[n] = ((w * cn - sn / t) * cut + sn * down) / (t * self.reach);
            (sn, cn) = (sn * c1 + cn * s1, cn * c1 - sn * s1);
        }
    }

    /// One atom's energy out of its density `c` (`[harmonic][channel]`), and the
    /// energy's slope against each of those numbers, left in `back`; and with `learn`, a
    /// network of the same shape, its slope against each learned number, added there.
    fn atom(&self, kind: usize, c: &[f64], back: &mut [f64], w: &mut Work, mut learn: Option<&mut Network>) -> f64 {
        let (k, m, h, f) = (self.kinds * self.radials, self.mixes, self.hidden, self.features());
        let mix = |l: usize| &self.mix[((kind * 4 + l) * k * m)..][..k * m];
        w.mixed.iter_mut().for_each(|x| *x = 0.0);
        for l in 0..4 {
            let mix = mix(l);
            for q in FROM[l]..FROM[l + 1] {
                let row = &mut w.mixed[q * m..][..m];
                for (cv, weights) in c[q * k..][..k].iter().zip(mix.chunks_exact(m)) {
                    row.iter_mut().zip(weights).for_each(|(r, x)| *r += cv * x);
                }
            }
        }
        let (mean, spread) = (&self.mean[kind * f..][..f], &self.spread[kind * f..][..f]);
        let mut at = 0;
        for l in 0..4 {
            let over = 1.0 / (2 * l + 1) as f64;
            for x in 0..m {
                for y in x..m {
                    let sum: f64 = (FROM[l]..FROM[l + 1]).map(|q| w.mixed[q * m + x] * w.mixed[q * m + y]).sum();
                    w.feature[at] = (sum * over - mean[at]) / spread[at];
                    at += 1;
                }
            }
        }
        w.given.copy_from_slice(&w.feature);
        w.one.copy_from_slice(&self.first_shift[kind * h..][..h]);
        for (v, row) in w.feature.iter().zip(self.first[kind * f * h..][..f * h].chunks_exact(h)) {
            w.one.iter_mut().zip(row).for_each(|(o, x)| *o += v * x);
        }
        for (o, d) in w.one.iter_mut().zip(&mut w.one_slope) {
            (*o, *d) = silu(*o);
        }
        w.two.copy_from_slice(&self.second_shift[kind * h..][..h]);
        for (v, row) in w.one.iter().zip(self.second[kind * h * h..][..h * h].chunks_exact(h)) {
            w.two.iter_mut().zip(row).for_each(|(o, x)| *o += v * x);
        }
        let last = &self.last[kind * h..][..h];
        let mut energy = self.rest[kind];
        for i in 0..h {
            let (v, d) = silu(w.two[i]);
            energy += (w.one[i] + v) * last[i];
            if let Some(to) = &mut learn {
                to.last[kind * h + i] += w.one[i] + v;
            }
            w.two[i] = d * last[i];
        }
        // Backwards.
        if let Some(to) = &mut learn {
            to.rest[kind] += 1.0;
            to.second_shift[kind * h..][..h].iter_mut().zip(&w.two).for_each(|(t, g)| *t += g);
            for (v, row) in w.one.iter().zip(to.second[kind * h * h..][..h * h].chunks_exact_mut(h)) {
                row.iter_mut().zip(&w.two).for_each(|(t, g)| *t += v * g);
            }
        }
        for i in 0..h {
            let row = &self.second[(kind * h + i) * h..][..h];
            w.one[i] = w.one_slope[i] * (last[i] + row.iter().zip(&w.two).map(|(a, b)| a * b).sum::<f64>());
        }
        if let Some(to) = &mut learn {
            to.first_shift[kind * h..][..h].iter_mut().zip(&w.one).for_each(|(t, g)| *t += g);
            for (v, row) in w.feature.iter().zip(to.first[kind * f * h..][..f * h].chunks_exact_mut(h)) {
                row.iter_mut().zip(&w.one).for_each(|(t, g)| *t += v * g);
            }
        }
        for (i, v) in w.feature.iter_mut().enumerate() {
            let row = &self.first[(kind * f + i) * h..][..h];
            *v = row.iter().zip(&w.one).map(|(a, b)| a * b).sum::<f64>() / spread[i];
        }
        w.mixed_back.iter_mut().for_each(|x| *x = 0.0);
        at = 0;
        for l in 0..4 {
            let over = 1.0 / (2 * l + 1) as f64;
            for x in 0..m {
                for y in x..m {
                    let g = w.feature[at] * over;
                    at += 1;
                    for q in FROM[l]..FROM[l + 1] {
                        w.mixed_back[q * m + x] += g * w.mixed[q * m + y];
                        w.mixed_back[q * m + y] += g * w.mixed[q * m + x];
                    }
                }
            }
            let mix = mix(l);
            for q in FROM[l]..FROM[l + 1] {
                let row = &w.mixed_back[q * m..][..m];
                if let Some(to) = &mut learn {
                    for (v, slopes) in c[q * k..][..k].iter().zip(to.mix[(kind * 4 + l) * k * m..][..k * m].chunks_exact_mut(m)) {
                        slopes.iter_mut().zip(row).for_each(|(t, g)| *t += v * g);
                    }
                }
                for (b, weights) in back[q * k..][..k].iter_mut().zip(mix.chunks_exact(m)) {
                    *b = row.iter().zip(weights).map(|(a, b)| a * b).sum();
                }
            }
        }
        energy
    }

    /// Energy, forces, and how the energy answers stretching the box with everything in it.
    pub fn answer(&self, a: &Arrangement) -> Answer {
        self.gone_through(a, None, None)
    }

    /// [`Network::answer`], and the energy's slope by every learned number, as a network of
    /// the same shape.
    pub fn slopes(&self, a: &Arrangement) -> (Answer, Network) {
        let mut slopes = Network { mix: vec![0.0; self.mix.len()], first: vec![0.0; self.first.len()], first_shift: vec![0.0; self.first_shift.len()], second: vec![0.0; self.second.len()], second_shift: vec![0.0; self.second_shift.len()], last: vec![0.0; self.last.len()], rest: vec![0.0; self.rest.len()], mean: Vec::new(), spread: Vec::new(), ..*self };
        let answer = self.gone_through(a, Some(&mut slopes), None);
        (answer, slopes)
    }

    /// What the layers are given for each atom before `mean` and `spread` are taken off.
    pub fn seen(&self, a: &Arrangement) -> Vec<Vec<f64>> {
        let mut out = Vec::new();
        self.gone_through(a, None, Some(&mut out));
        out.iter_mut().zip(a.kinds.iter()).for_each(|(v, k)| v.iter_mut().zip(self.mean[k * self.features()..].iter().zip(&self.spread[k * self.features()..])).for_each(|(v, (m, s))| *v = *v * s + m));
        out
    }

    /// The learned numbers, a kind of them at a time, `mean` and `spread` not among them.
    pub fn numbers(&mut self) -> [&mut Vec<f64>; 7] {
        [&mut self.mix, &mut self.first, &mut self.first_shift, &mut self.second, &mut self.second_shift, &mut self.last, &mut self.rest]
    }

    fn gone_through(&self, a: &Arrangement, mut learn: Option<&mut Network>, mut seen: Option<&mut Vec<Vec<f64>>>) -> Answer {
        let (n, k, r) = (a.at.len(), self.kinds * self.radials, self.radials);
        let near = pairs(a, self.reach);
        let mut density = vec![0.0; n * LM * k];
        let (mut value, mut slope) = (vec![0.0; near.len() * r], vec![0.0; near.len() * r]);
        let mut turn = Vec::with_capacity(near.len());
        for (e, p) in near.iter().enumerate() {
            let s = (p.d[0] * p.d[0] + p.d[1] * p.d[1] + p.d[2] * p.d[2]).sqrt();
            let u = [p.d[0] / s, p.d[1] / s, p.d[2] / s];
            self.radial(s, &mut value[e * r..][..r], &mut slope[e * r..][..r]);
            let y = harmonics(u);
            for (me, other, mirrored) in [(p.i, p.j, false), (p.j, p.i, true)] {
                let at = (me * LM) * k + a.kinds[other] * r;
                for l in 0..4 {
                    // Seen from the other end the odd ones change sign.
                    let sign = if mirrored && l % 2 == 1 { -1.0 } else { 1.0 };
                    for q in FROM[l]..FROM[l + 1] {
                        let f = sign * y.0[q];
                        density[at + q * k..][..r].iter_mut().zip(&value[e * r..][..r]).for_each(|(c, v)| *c += f * v);
                    }
                }
            }
            turn.push((s, u, y));
        }
        let mut back = vec![0.0; n * LM * k];
        let mut w = Work::of(self);
        let mut energy = 0.0;
        for i in 0..n {
            energy += self.atom(a.kinds[i], &density[i * LM * k..][..LM * k], &mut back[i * LM * k..][..LM * k], &mut w, learn.as_deref_mut());
            if let Some(seen) = &mut seen {
                seen.push(w.given.clone());
            }
        }
        let mut forces = vec![[0.0; 3]; n];
        let mut stretch = 0.0;
        for (e, (p, (s, u, y))) in near.iter().zip(&turn).enumerate() {
            let (value, slope) = (&value[e * r..][..r], &slope[e * r..][..r]);
            let (mine, theirs) = (p.i * LM * k + a.kinds[p.j] * r, p.j * LM * k + a.kinds[p.i] * r);
            let (mut along, mut across) = (0.0, [0.0; 3]);
            for l in 0..4 {
                let sign = if l % 2 == 1 { -1.0 } else { 1.0 };
                for q in FROM[l]..FROM[l + 1] {
                    let (mut v, mut d) = (0.0, 0.0);
                    for i in 0..r {
                        let g = back[mine + q * k + i] + sign * back[theirs + q * k + i];
                        v += g * value[i];
                        d += g * slope[i];
                    }
                    along += d * y.0[q];
                    (0..3).for_each(|x| across[x] += v * y.1[q][x]);
                }
            }
            let radial = across[0] * u[0] + across[1] * u[1] + across[2] * u[2];
            for x in 0..3 {
                let g = along * u[x] + (across[x] - radial * u[x]) / s;
                forces[p.i][x] += g;
                forces[p.j][x] -= g;
                stretch += g * p.d[x];
            }
        }
        Answer { energy, forces, stretch }
    }
}

/// Room for one atom's sums.
struct Work {
    mixed: Vec<f64>,
    mixed_back: Vec<f64>,
    feature: Vec<f64>,
    given: Vec<f64>,
    one: Vec<f64>,
    one_slope: Vec<f64>,
    two: Vec<f64>,
}

impl Work {
    fn of(n: &Network) -> Work {
        let (m, h) = (LM * n.mixes, n.hidden);
        Work { mixed: vec![0.0; m], mixed_back: vec![0.0; m], feature: vec![0.0; n.features()], given: vec![0.0; n.features()], one: vec![0.0; h], one_slope: vec![0.0; h], two: vec![0.0; h] }
    }
}
