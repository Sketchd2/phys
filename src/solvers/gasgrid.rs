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
//! and magnetism. A cell comes back to the warmth it should have in a stated time, or light warms it
//! ([`crate::solvers::gaslight`]).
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

/// How a grid lies.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Shape {
    /// No axis.
    Flat,
    /// Distance from the axis, and height.
    Round,
    /// The logarithm of the distance from the star, and the angle up from the middle plane: cells that widen
    /// as a disc does.
    Wedge,
}

impl Shape {
    /// Distance from the axis and height of a place on the grid.
    fn at(self, x: f64, y: f64) -> [f64; 2] {
        match self {
            Shape::Wedge => [x.exp() * y.cos(), x.exp() * y.sin()],
            _ => [x, y],
        }
    }
}

/// What a grid's cells measure, for each radian round.
#[derive(Debug, Clone)]
pub(crate) struct Size {
    /// Room in each.
    pub room: Vec<f64>,
    /// Of the faces across each way; `n + 1` of them along it.
    pub face: [Vec<f64>; 2],
    /// Across it each way.
    pub across: [Vec<f64>; 2],
    /// The way out from the axis, in the grid's own two ways there.
    out: Vec<[f64; 2]>,
}

impl Size {
    /// A wedge cut at these distances and these angles up.
    pub fn wedge(far: &[f64], up: &[f64]) -> Size {
        let n = [far.len() - 1, up.len() - 1];
        let over = |a: usize, b: usize| (0..b).flat_map(move |j| (0..a).map(move |i| (i, j)));
        let turn = |j: usize| up[j + 1].sin() - up[j].sin();
        let mid = |i: usize| (far[i] * far[i + 1]).sqrt();
        Size {
            room: over(n[0], n[1]).map(|(i, j)| (far[i + 1].powi(3) - far[i].powi(3)) / 3.0 * turn(j)).collect(),
            face: [
                over(n[0] + 1, n[1]).map(|(i, j)| far[i].powi(2) * turn(j)).collect(),
                over(n[0], n[1] + 1).map(|(i, j)| 0.5 * (far[i + 1].powi(2) - far[i].powi(2)) * up[j].cos()).collect(),
            ],
            across: [
                over(n[0], n[1]).map(|(i, _)| far[i + 1] - far[i]).collect(),
                over(n[0], n[1]).map(|(i, j)| mid(i) * (up[j + 1] - up[j])).collect(),
            ],
            out: over(n[0], n[1]).map(|(_, j)| { let a = 0.5 * (up[j] + up[j + 1]); [a.cos(), -a.sin()] }).collect(),
        }
    }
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
    pub(super) n: [usize; 2],
    shape: Shape,
    pub(super) size: Size,
    /// No cell is let fall below this share of what it has at rest; none, where nought.
    pub least: f64,
    /// Mass put in to keep to that.
    pub made: f64,
    pub(super) cells: Vec<Cell>,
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
        let shape = if matches!(rest, Rest::Disc { .. }) { Shape::Round } else { Shape::Flat };
        Slice::shaped(shape, rest, gamma, from, to, n, edges)
    }

    /// A wedge of a disc from `inner` to `outer` from the star and `high` radians up and down, at rest, between walls.
    pub fn wedge(rest: Rest, gamma: f64, inner: f64, outer: f64, high: f64, n: [usize; 2]) -> Slice {
        Slice::shaped(Shape::Wedge, rest, gamma, [inner.ln(), -high], [outer.ln(), high], n, [Edge::Wall; 2])
    }

    fn shaped(shape: Shape, rest: Rest, gamma: f64, from: [f64; 2], to: [f64; 2], n: [usize; 2], edges: [Edge; 2]) -> Slice {
        let step = [(to[0] - from[0]) / n[0] as f64, (to[1] - from[1]) / n[1] as f64];
        let mid = |k: usize, i: usize| from[k] + (i as f64 + 0.5) * step[k];
        let end = |k: usize, i: usize| from[k] + i as f64 * step[k];
        let there = |x: f64, y: f64| {
            let [r, z] = shape.at(x, y);
            let mut s = rest.there(r, z);
            if shape == Shape::Wedge {
                // All of it is along the way in.
                s.pull = [s.pull[0].hypot(s.pull[1]), 0.0];
            }
            s
        };
        let over = |a: usize, b: usize| (0..b).flat_map(move |j| (0..a).map(move |i| (i, j)));
        let middles: Vec<Still> = over(n[0], n[1]).map(|(i, j)| there(mid(0, i), mid(1, j))).collect();
        let out = over(n[0] + 1, n[1]).map(|(i, j)| there(end(0, i), mid(1, j))).collect();
        let up = over(n[0], n[1] + 1).map(|(i, j)| there(mid(0, i), end(1, j))).collect();
        let size = if shape == Shape::Wedge {
            Size::wedge(&(0..=n[0]).map(|i| end(0, i).exp()).collect::<Vec<_>>(), &(0..=n[1]).map(|j| end(1, j)).collect::<Vec<_>>())
        } else {
            let wide = |x: f64| if shape == Shape::Round { x } else { 1.0 };
            Size {
                room: over(n[0], n[1]).map(|(i, _)| wide(mid(0, i)) * step[0] * step[1]).collect(),
                face: [
                    over(n[0] + 1, n[1]).map(|(i, _)| wide(end(0, i)) * step[1]).collect(),
                    over(n[0], n[1] + 1).map(|(i, _)| wide(mid(0, i)) * step[0]).collect(),
                ],
                across: [vec![step[0]; n[0] * n[1]], vec![step[1]; n[0] * n[1]]],
                out: vec![[1.0, 0.0]; n[0] * n[1]],
            }
        };
        let cells = middles.iter().map(|s| [s.density, 0.0, 0.0, s.density * s.turning, s.pressure / (gamma - 1.0)]).collect();
        Slice { rest, gamma, sheds: vec![None; n[0]], edges, from, step, n, shape, size, least: 0.0, made: 0.0, cells, middles, sides: [out, up], time: 0.0 }
    }

    pub fn size(&self) -> [usize; 2] {
        self.n
    }
    /// Where a cell's middle is: distance from the axis, and height.
    pub fn place(&self, i: usize, j: usize) -> [f64; 2] {
        self.shape.at(self.from[0] + (i as f64 + 0.5) * self.step[0], self.from[1] + (j as f64 + 0.5) * self.step[1])
    }
    /// Room in a cell, for each radian round; cells are counted outward, then up.
    pub fn room(&self, k: usize) -> f64 {
        self.size.room[k]
    }
    fn round(&self) -> bool {
        self.shape != Shape::Flat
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
            let v = self.size.room[k];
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
            let r = if self.round() { self.place(i, self.n[1] / 2)[0] } else { 1.0 };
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
        let most = self.cells.iter().enumerate().map(|(k, u)| {
            let w = self.open(u);
            let c = (self.gamma * w[4] / w[0]).sqrt();
            (w[1].abs() + c) / self.size.across[0][k] + (w[2].abs() + c) / self.size.across[1][k]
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
        self.hold_up();
        let two = self.changes();
        for ((u, w), (a, b)) in self.cells.iter_mut().zip(&was).zip(one.iter().zip(&two)) {
            (0..5).for_each(|k| u[k] = w[k] + 0.5 * dt * (a[k] + b[k]));
        }
        self.hold_up();
        self.shed(dt);
        self.time += dt;
    }

    /// Where next to nothing is left, something is put, as warm as what is there.
    fn hold_up(&mut self) {
        if !(self.least > 0.0) {
            return;
        }
        let nx = self.n[0];
        for k in 0..self.cells.len() {
            let least = self.least * self.middles[k].density;
            let w = self.open(&self.cells[k]);
            // A cell emptied past nought has no warmth of its own to go by.
            let still = &self.middles[k];
            let coldest = 1e-3 * still.pressure / still.density;
            // Nothing here is thrown faster than it takes to leave the star: next to empty cells are, by what is beside them.
            let most = std::f64::consts::SQRT_2 * still.turning / if self.round() { self.place(k % nx, k / nx)[0] } else { 1.0 };
            let over = if self.round() { (w[1].hypot(w[2]) / most).max(1.0) } else { 1.0 };
            if w[0] >= least && w[4] >= coldest * w[0] && over <= 1.0 {
                continue;
            }
            let (d, sane) = (w[0].max(least), w[0] > 0.0);
            self.made += (d - w[0]) * self.size.room[k];
            let c2 = if sane && w[4] > 0.0 { (w[4] / w[0]).max(coldest) } else { still.pressure / still.density };
            // What is put in goes only round.
            let own = if sane { w[0] / d } else { 0.0 };
            let slow = own / over;
            let (a, b, l) = if sane { (w[1] * slow, w[2] * slow, w[3] * own + still.turning * (1.0 - own)) } else { (0.0, 0.0, still.turning) };
            self.put(k % nx, k / nx, [d, a, b, l, d * c2]);
        }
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
        let (n, size) = (self.n, &self.size);
        let mut d = vec![[0.0; 5]; self.cells.len()];
        for j in 0..n[1] {
            for i in 0..n[0] {
                let k = j * n[0] + i;
                let (e, room) = (j * (n[0] + 1) + i, size.room[k]);
                let (a, b, lo, hi) = (&out[e], &out[e + 1], &up[k], &up[k + n[0]]);
                let (near, far, under, over) = (size.face[0][e] / room, size.face[0][e + 1] / room, size.face[1][k] / room, size.face[1][k + n[0]] / room);
                for v in 0..5 {
                    d[k][v] = (near * a[v] - far * b[v]) + (under * lo[v] - over * hi[v]);
                }
                d[k][1] -= (b[5] - a[5]) / size.across[0][k];
                d[k][2] -= (hi[5] - lo[5]) / size.across[1][k];
                if self.round() {
                    let (u, s) = (&self.cells[k], &self.middles[k]);
                    let w = self.open(u);
                    let extra = w[0] - s.density;
                    // What throws outward, and the star's pull: over what they are at rest.
                    let r3 = self.place(i, j)[0].powi(3);
                    let more = (w[3] - s.turning) * (w[3] + s.turning) / r3;
                    for v in 0..2 {
                        let held = s.turning * s.turning / r3 * size.out[k][v] - s.pull[v];
                        d[k][1 + v] += w[0] * more * size.out[k][v] + extra * held;
                        d[k][4] += u[1 + v] * (more * size.out[k][v] + held);
                    }
                    if self.shape == Shape::Wedge {
                        // What goes over the star goes outward by itself.
                        let far = w[0] * w[2] / self.shape.at(self.from[0] + (i as f64 + 0.5) * self.step[0], 0.0)[0];
                        d[k][1] += far * w[2];
                        d[k][2] -= far * w[1];
                    }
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
