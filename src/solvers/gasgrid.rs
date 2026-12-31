//! Gas on a grid: a slice through a star's disc, from below it to above and over a
//! stretch of distance, the same all the way round.
//!
//! **What it is for.** Nothing in `disc.rs` says how strongly a disc's gas stirs. This is
//! given the disc's real slope of warmth and its real time to lose heat, and a
//! touch too small to matter, and left alone: if it stirs, what the stirring
//! carries is read off ([`Slice::stress`]), and if not, it is nought. `solvers::hydro` cannot
//! do it: particles drag on each other a hundred times harder than what is looked for.
//!
//! **What it solves**: mass, momentum in and out and up and down, turning, and heat, in cells,
//! each edge's traffic worked out by the waves that leave it (Toro's HLLC), slopes within
//! a cell limited so that no new peak is made, two stages a step. What leaves one cell enters
//! the next, so mass and turning are kept to rounding.
//!
//! **A disc at rest stays at rest.** Its weight is held by pressure to a part in
//! millions of what it would take to stir it, and an ordinary grid gets that balance wrong by more. So the
//! balance is written in closed form and the grid follows only what differs from it:
//! where nothing differs, nothing changes.
//!
//! **Left out:** what goes on round the disc (all is the same round it), the gas's own weight,
//! magnetism, and light: a cell comes back to the warmth it should have in a stated time.
//!
//! Units are the caller's: any in which `gm`, lengths, speeds and densities agree.

/// Mass, momentum outward and up, turning (`density r v_around`), and heat with the motion in the slice.
/// The motion round is left out of the last: it is a thousand times the rest and would drown it.
type Cell = [f64; 5];

/// What the gas would be if nothing moved but round the star.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Rest {
    /// No star: the same all over. For holding the solver against what is known.
    Even { density: f64, pressure: f64 },
    /// Warmth, as the square of the speed `sqrt(k T / m)`, `warm (r/at)^slope`, the same at every height; density in
    /// the middle plane `density (r/at)^thins`. How it lies and turns follows exactly
    /// (Takeuchi and Lin 2002).
    Disc { gm: f64, at: f64, density: f64, thins: f64, warm: f64, slope: f64 },
}

/// Density, pressure, what a kilogram has of turning, and the star's pull inward and down.
#[derive(Debug, Clone, Copy, Default)]
struct Still {
    density: f64,
    pressure: f64,
    turning: f64,
    pull: [f64; 2],
}

impl Rest {
    fn there(&self, r: f64, z: f64) -> Still {
        match *self {
            Rest::Even { density, pressure } => Still { density, pressure, ..Still::default() },
            Rest::Disc { gm, at, density, thins, warm, slope } => {
                let c2 = warm * (r / at).powf(slope);
                let far = (r * r + z * z).sqrt();
                // 1/far - 1/r, without the loss of taking them apart.
                let deep = -z * z / (far * r * (far + r));
                let d = density * (r / at).powf(thins) * (gm / c2 * deep).exp();
                let turning2 = gm * r * ((thins + slope) * c2 * r / gm + 1.0 + slope * z * z / (far * (far + r)));
                let g = gm / (far * far * far);
                Still { density: d, pressure: d * c2, turning: turning2.max(0.0).sqrt(), pull: [g * r, g * z] }
            }
        }
    }
}

/// How a slice ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Edge {
    /// Nothing goes through: what comes is thrown back.
    Wall,
    /// What leaves on one side comes in on the other.
    Joined,
}

/// The grid, and what is in it.
#[derive(Debug, Clone)]
pub struct Slice {
    pub rest: Rest,
    /// The heat capacities' ratio.
    pub gamma: f64,
    /// Time in which a difference in warmth falls to `1/e`, at each distance; none where it never does.
    pub sheds: Vec<Option<f64>>,
    pub edges: [Edge; 2],
    from: [f64; 2],
    step: [f64; 2],
    n: [usize; 2],
    cells: Vec<Cell>,
    middles: Vec<Still>,
    /// At the edges between cells, along each way; `n + 1` of them.
    sides: [Vec<Still>; 2],
    pub time: f64,
}

/// How the state is told apart from rest for its slopes: density and pressure as shares, the rest as differences.
type Apart = [f64; 5];

const GHOST: isize = 2;

/// Fromm's slope, held to twice either side's (van Leer's monotonised one).
fn slope(a: f64, b: f64, c: f64) -> f64 {
    let (l, r) = (b - a, c - b);
    if l * r <= 0.0 {
        return 0.0;
    }
    let m = 0.5 * (l + r);
    m.signum() * m.abs().min(2.0 * l.abs()).min(2.0 * r.abs())
}

impl Slice {
    /// `n` cells between `from` and `to`, outward and upward, at rest.
    pub fn new(rest: Rest, gamma: f64, from: [f64; 2], to: [f64; 2], n: [usize; 2], edges: [Edge; 2]) -> Slice {
        let step = [(to[0] - from[0]) / n[0] as f64, (to[1] - from[1]) / n[1] as f64];
        let mid = |k: usize, i: usize| from[k] + (i as f64 + 0.5) * step[k];
        let middles: Vec<Still> = (0..n[1]).flat_map(|j| (0..n[0]).map(move |i| (i, j))).map(|(i, j)| rest.there(mid(0, i), mid(1, j))).collect();
        let out = (0..n[1]).flat_map(|j| (0..=n[0]).map(move |i| (i, j))).map(|(i, j)| rest.there(from[0] + i as f64 * step[0], mid(1, j))).collect();
        let up = (0..=n[1]).flat_map(|j| (0..n[0]).map(move |i| (i, j))).map(|(i, j)| rest.there(mid(0, i), from[1] + j as f64 * step[1])).collect();
        let cells = middles.iter().map(|s| [s.density, 0.0, 0.0, s.density * s.turning, s.pressure / (gamma - 1.0)]).collect();
        Slice { rest, gamma, sheds: vec![None; n[0]], edges, from, step, n, cells, middles, sides: [out, up], time: 0.0 }
    }

    pub fn size(&self) -> [usize; 2] {
        self.n
    }
    /// Where a cell's middle is.
    pub fn place(&self, i: usize, j: usize) -> [f64; 2] {
        [self.from[0] + (i as f64 + 0.5) * self.step[0], self.from[1] + (j as f64 + 0.5) * self.step[1]]
    }
    fn round(&self) -> bool {
        matches!(self.rest, Rest::Disc { .. })
    }
    /// Distance from the axis, or one where there is no axis.
    fn wide(&self, x: f64) -> f64 {
        if self.round() { x } else { 1.0 }
    }

    /// Density, speed outward and up, turning a kilogram, pressure.
    pub fn gas(&self, i: usize, j: usize) -> [f64; 5] {
        self.open(&self.cells[j * self.n[0] + i])
    }
    fn open(&self, u: &Cell) -> [f64; 5] {
        let d = u[0];
        let (a, b) = (u[1] / d, u[2] / d);
        [d, a, b, u[3] / d, (self.gamma - 1.0) * (u[4] - 0.5 * d * (a * a + b * b))]
    }
    /// State a cell.
    pub fn put(&mut self, i: usize, j: usize, w: [f64; 5]) {
        self.cells[j * self.n[0] + i] = [w[0], w[0] * w[1], w[0] * w[2], w[0] * w[3], w[4] / (self.gamma - 1.0) + 0.5 * w[0] * (w[1] * w[1] + w[2] * w[2])];
    }

    /// Mass and turning in it, for each radian round.
    pub fn books(&self) -> [f64; 2] {
        let mut b = [0.0; 2];
        for (k, u) in self.cells.iter().enumerate() {
            let v = self.wide(self.place(k % self.n[0], 0)[0]) * self.step[0] * self.step[1];
            b[0] += u[0] * v;
            b[1] += u[3] * v;
        }
        b
    }

    /// What the stirring carries of turning outward through a column, over what presses there:
    /// averaged over the columns `from..to`. Second: the mean square speed up and
    /// down over the square of the warmth, by mass.
    pub fn stress(&self, from: usize, to: usize) -> [f64; 2] {
        let (mut carried, mut presses, mut up, mut warm) = (0.0, 0.0, 0.0, 0.0);
        for i in from..to {
            let r = self.wide(self.place(i, 0)[0]);
            let (mut m, mut out) = (0.0, 0.0);
            for j in 0..self.n[1] {
                let w = self.gas(i, j);
                m += w[0];
                out += w[0] * w[1];
            }
            for j in 0..self.n[1] {
                let (w, s) = (self.gas(i, j), &self.middles[j * self.n[0] + i]);
                // Against rest, and with the column's own drift taken out.
                carried += w[0] * (w[1] - out / m) * (w[3] - s.turning) / r;
                presses += w[4];
                up += w[0] * w[2] * w[2];
                warm += s.pressure / s.density * w[0];
            }
        }
        [carried / presses, up / warm]
    }

    /// The longest step that no wave crosses a cell in.
    pub fn may_step(&self) -> f64 {
        let most = self.cells.iter().map(|u| {
            let w = self.open(u);
            let c = (self.gamma * w[4] / w[0]).sqrt();
            (w[1].abs() + c) / self.step[0] + (w[2].abs() + c) / self.step[1]
        }).fold(0.0, f64::max);
        0.6 / most
    }

    /// `dt` on.
    pub fn go(&mut self, dt: f64) {
        let was = self.cells.clone();
        let one = self.changes();
        for (u, d) in self.cells.iter_mut().zip(&one) {
            (0..5).for_each(|k| u[k] += dt * d[k]);
        }
        let two = self.changes();
        for ((u, w), (a, b)) in self.cells.iter_mut().zip(&was).zip(one.iter().zip(&two)) {
            (0..5).for_each(|k| u[k] = w[k] + 0.5 * dt * (a[k] + b[k]));
        }
        self.shed(dt);
        self.time += dt;
    }

    /// Heat given off and taken in, at the density it has: exactly, however long the step.
    fn shed(&mut self, dt: f64) {
        for k in 0..self.cells.len() {
            let Some(t) = self.sheds[k % self.n[0]] else { continue };
            let (w, s) = (self.open(&self.cells[k]), &self.middles[k]);
            let should = w[0] * (s.pressure / s.density);
            self.cells[k][4] += (should - w[4]) * -(-dt / t).exp_m1() / (self.gamma - 1.0);
        }
    }

    /// Every cell's difference from rest.
    fn apart(&self) -> Vec<Apart> {
        self.cells.iter().zip(&self.middles).map(|(u, s)| {
            let w = self.open(u);
            [w[0] / s.density - 1.0, w[1], w[2], w[3] - s.turning, w[4] / s.pressure - 1.0]
        }).collect()
    }

    /// What passes through each edge along one way: mass, momentum outward and up, turning, heat; and the
    /// pressure there above that of rest.
    fn traffic(&self, apart: &[Apart], way: usize) -> Vec<[f64; 6]> {
        let (n, other) = (self.n[way], self.n[1 - way]);
        let at = |i: usize, o: usize| if way == 0 { o * self.n[0] + i } else { i * self.n[0] + o };
        let sides = &self.sides[way];
        let mut out = vec![[0.0; 6]; (n + 1) * other];
        let mut line = vec![[0.0; 5]; n + 2 * GHOST as usize];
        let mut lean = vec![[0.0; 5]; n + 2 * GHOST as usize];
        for o in 0..other {
            for k in 0..line.len() {
                let i = k as isize - GHOST;
                let inside = i >= 0 && i < n as isize;
                line[k] = match self.edges[way] {
                    _ if inside => apart[at(i as usize, o)],
                    Edge::Joined => apart[at(i.rem_euclid(n as isize) as usize, o)],
                    Edge::Wall => {
                        let back = if i < 0 { -1 - i } else { 2 * n as isize - 1 - i };
                        let mut a = apart[at(back as usize, o)];
                        a[1 + way] = -a[1 + way];
                        a
                    }
                };
            }
            for k in 1..line.len() - 1 {
                for v in 0..5 {
                    lean[k][v] = 0.5 * slope(line[k - 1][v], line[k][v], line[k + 1][v]);
                }
            }
            for e in 0..=n {
                let s = if way == 0 { &sides[o * (n + 1) + e] } else { &sides[e * other + o] };
                let (a, b) = (e + 1, e + 2);
                let whole = |k: usize, sign: f64| {
                    let x = |v: usize| line[k][v] + sign * lean[k][v];
                    [s.density * (1.0 + x(0)), x(1), x(2), s.turning + x(3), s.pressure * (1.0 + x(4))]
                };
                out[if way == 0 { o * (n + 1) + e } else { e * other + o }] = across(self.gamma, &whole(a, 1.0), &whole(b, -1.0), way, s.pressure);
            }
        }
        out
    }

    fn changes(&self) -> Vec<Cell> {
        let apart = self.apart();
        let (out, up) = (self.traffic(&apart, 0), self.traffic(&apart, 1));
        let (n, [dr, dz]) = (self.n, self.step);
        let mut d = vec![[0.0; 5]; self.cells.len()];
        for j in 0..n[1] {
            for i in 0..n[0] {
                let k = j * n[0] + i;
                let r = self.wide(self.place(i, j)[0]);
                let (near, far) = (self.wide(self.from[0] + i as f64 * dr), self.wide(self.from[0] + (i + 1) as f64 * dr));
                let (a, b) = (&out[j * (n[0] + 1) + i], &out[j * (n[0] + 1) + i + 1]);
                let (lo, hi) = (&up[j * n[0] + i], &up[(j + 1) * n[0] + i]);
                for v in 0..5 {
                    d[k][v] = (near * a[v] - far * b[v]) / (r * dr) + (lo[v] - hi[v]) / dz;
                }
                d[k][1] -= (b[5] - a[5]) / dr;
                d[k][2] -= (hi[5] - lo[5]) / dz;
                if self.round() {
                    let (u, s) = (&self.cells[k], &self.middles[k]);
                    let w = self.open(u);
                    let extra = w[0] - s.density;
                    // What throws outward, and the star's pull: over what they are at rest.
                    let r3 = r * r * r;
                    let more = (w[3] - s.turning) * (w[3] + s.turning) / r3;
                    let held = s.turning * s.turning / r3 - s.pull[0];
                    d[k][1] += w[0] * more + extra * held;
                    d[k][2] -= extra * s.pull[1];
                    d[k][4] += u[1] * (more + held) - u[2] * s.pull[1];
                }
            }
        }
        d
    }
}

/// Toro, Spruce and Speares's (1994) three waves between two states, and what goes through where they meet.
fn across(gamma: f64, l: &[f64; 5], r: &[f64; 5], way: usize, still: f64) -> [f64; 6] {
    let v = 1 + way;
    let (cl, cr) = ((gamma * l[4] / l[0]).sqrt(), (gamma * r[4] / r[0]).sqrt());
    // How fast the outer two go: Einfeldt's, by Roe's average.
    let (a, b) = (l[0].sqrt(), r[0].sqrt());
    let u = (a * l[v] + b * r[v]) / (a + b);
    let c = ((a * cl * cl + b * cr * cr) / (a + b) + 0.5 * a * b / ((a + b) * (a + b)) * (r[v] - l[v]).powi(2)).sqrt();
    let (sl, sr) = ((l[v] - cl).min(u - c), (r[v] + cr).max(u + c));
    let (ml, mr) = (l[0] * (sl - l[v]), r[0] * (sr - r[v]));
    let middle = (r[4] - l[4] + ml * l[v] - mr * r[v]) / (ml - mr);
    let (w, s, m) = if middle >= 0.0 { (l, sl, ml) } else { (r, sr, mr) };
    let heat = w[4] / (gamma - 1.0) + 0.5 * w[0] * (w[1] * w[1] + w[2] * w[2]);
    let outside = if middle >= 0.0 { s >= 0.0 } else { s <= 0.0 };
    if outside {
        let f = w[0] * w[v];
        return [f, f * w[1], f * w[2], f * w[3], (heat + w[4]) * w[v], w[4] - still];
    }
    // Between the outer wave and the middle one.
    let d = m / (s - middle);
    let p = w[4] + m * (middle - w[v]);
    let e = ((s - w[v]) * heat - w[4] * w[v] + p * middle) / (s - middle);
    let f = d * middle;
    let mut out = [f, f * w[1], f * w[2], f * w[3], (e + p) * middle, p - still];
    out[v] = f * middle;
    out
}
