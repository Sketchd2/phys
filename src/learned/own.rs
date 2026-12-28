//! A molecule's own energy, as if it were alone: two like atoms held by a third.
//!
//! A polynomial in how far each bond is stretched, measured as Morse did (`1 - e^{-a(r-r0)}`),
//! and in the angle's cosine, unchanged when the two like atoms change places. It was
//! fitted to solves of the lone molecule from 0.75 to 1.35 A
//! (`runs/e8f/hogg/surface/hundred/lone.py`: 0.0015 kcal/mol off the ones held out).
//! Past the solves' edge it goes on as a spring, so that it cannot turn down.
//!
//! This form is for a molecule of three atoms and no other. A second substance needs its
//! own; the rest of [`learned`](super) does not mind.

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
}

impl Own {
    /// Energy above the molecule at rest, and the force on each atom.
    pub fn answer(&self, x: &[[f64; 3]], forces: &mut [[f64; 3]]) -> f64 {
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
