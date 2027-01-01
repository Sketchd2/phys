//! Does a layer of sunk grains gather into lumps dense enough to fall together into rocks, how thick does it keep itself, and how fast do grains meet in it?
//!
//! `cargo run --release --example young_layer -- OUT HOURS [check | grid turns]`
//!
//! A small piece of a disc, going round with it, seen from the side: out from the star and up. Gas is in cells and grains are followed; each drags
//! the other. The gas is held up in part by its pressure and so goes round slower than the grains would: that is all that drives it
//! (Youdin and Goodman 2005). Nothing is stated but how large the grains are and how many.
//!
//! **Measured in** the headwind for speed, a turn over `2 pi` for time, and so the headwind over that for length (at 1 AU some hundred thousand km). Then only two numbers matter:
//! `stop`, how long the gas takes to stop a grain, and `much`, the grains over a square metre against the gas in a length's height. The gas's own
//! sound is `SOUND` headwinds, slower than it is (some 25), which a check shows to make no odds.
//!
//! Left out: the third direction, and with it the layer's turning over by its slide round the star (`disc::settle` has that); weight of the grains on each
//! other (a lump denser than `9 w^2 / 4 pi G` would fall together, `w` being how fast it goes round: some 350 times the gas at 1 AU); the gas's thinning upward.
#[path = "young/common.rs"]
mod common;

use phys::rng::{Purpose, Stream};
use std::f64::consts::PI;

const SOUND: f64 = 12.0;

struct Case { name: String, stop: f64, much: f64, n: usize, high: usize, long: f64, turns: f64, sinks: bool, each: usize, sound: f64 }

/// Gas: how much, and what it carries outward, round and up, in each cell.
struct Slab {
    nx: usize,
    nz: usize,
    d: f64,
    sound: f64,
    gas: Vec<[f64; 4]>,
    grains: Vec<[f64; 5]>,
    /// What one grain weighs, over what is in a cell of gas.
    weight: f64,
    stop: f64,
    sinks: bool,
    time: f64,
}

/// What goes round on its own (Hill's): `dt` of it, taken at its middle; `push` outward.
fn round(x: f64, y: f64, push: f64, dt: f64) -> (f64, f64) {
    // x' = 2 y + push, y' = -x/2.
    let (a, b) = (dt, 0.25 * dt);
    let (rx, ry) = (x + a * y + dt * push, y - b * x);
    let det = 1.0 + a * b;
    ((rx + a * ry) / det, (ry - b * rx) / det)
}

fn steep(a: f64, b: f64) -> f64 { if a * b <= 0.0 { 0.0 } else { 2.0 * a * b / (a + b) } }

impl Slab {
    fn new(c: &Case, s: &mut Stream) -> Slab {
        let d = c.long / c.n as f64;
        let count = c.n * c.high * c.each;
        // Over the whole slab: `much` is over a square metre, in gas of one over a length's height.
        let all = if c.sinks { c.much * c.long } else { c.much * c.long * c.high as f64 * d };
        let weight = all / count as f64 / (d * d);
        let tall = c.high as f64 * d;
        let mut grains = Vec::with_capacity(count);
        let (rows, cols) = (c.high * (c.each as f64).sqrt() as usize, c.n * (c.each as f64).sqrt() as usize);
        for k in 0..count {
            let (x, z) = if c.sinks { (s.uniform() * c.long, 0.5 * tall + 0.1 * tall * s.normal().clamp(-4.0, 4.0)) } else {
                // Evenly, with a wave too slight to matter laid on it: both ways.
                let (x, z) = (((k % cols) as f64 + 0.5) * c.long / cols as f64, ((k / cols) as f64 + 0.5) * tall / rows as f64);
                let q = 2.0 * PI / c.long;
                (x - 1e-4 / q * (q * x).sin() * (q * z).cos(), z)
            };
            grains.push([x.rem_euclid(c.long), z.rem_euclid(tall), 0.0, 0.0, 0.0]);
        }
        let mut slab = Slab { nx: c.n, nz: c.high, d, sound: c.sound, gas: vec![[1.0, 0.0, 0.0, 0.0]; c.n * c.high], grains, weight, stop: c.stop, sinks: c.sinks, time: 0.0 };
        // At the speeds they would keep if as many lay evenly all about as lie at their height (Nakagawa, Sekiya and Hayashi 1986): else all of it swings.
        let lies = slab.lies();
        let rows: Vec<f64> = lies.chunks(c.n).map(|r| r.iter().sum::<f64>() / c.n as f64).collect();
        let t = c.stop;
        let q = |e: f64| (1.0 + e).powi(2) + t * t;
        for (row, &e) in slab.gas.chunks_mut(c.n).zip(&rows) { row.fill([1.0, 2.0 * e * t / q(e), -(1.0 + e * t * t / q(e)) / (1.0 + e), 0.0]); }
        for g in &mut slab.grains {
            let e = rows[((g[1] / d) as usize).min(c.high - 1)];
            (g[2], g[3]) = (-2.0 * t / q(e), -(1.0 - t * t / q(e)) / (1.0 + e));
        }
        slab
    }

    fn step(&self) -> f64 { 0.4 * self.d / (self.sound + 3.0) }

    /// Gas to its neighbours, along `x` (`way` 1) or up (`way` 3): each cell a slope, and what crosses by Harten, Lax, van Leer and Einfeldt's two waves
    /// with the sliding one put back.
    fn flow(&mut self, way: usize, dt: f64) {
        let (n, lines, c) = if way == 1 { (self.nx, self.nz, self.sound) } else { (self.nz, self.nx, self.sound) };
        let (mut q, mut lo, mut hi, mut f) = (vec![[0.0f64; 4]; n], vec![[0.0f64; 4]; n], vec![[0.0f64; 4]; n], vec![[0.0f64; 4]; n]);
        let by = dt / self.d;
        for l in 0..lines {
            let at = |i: usize| if way == 1 { l * self.nx + i } else { i * self.nx + l };
            for i in 0..n { let g = self.gas[at(i)]; q[i] = [g[0], g[1] / g[0], g[2] / g[0], g[3] / g[0]]; }
            for i in 0..n {
                let (a, m, b) = (q[(i + n - 1) % n], q[i], q[(i + 1) % n]);
                let mut s = [0.0; 4];
                for k in 0..4 { s[k] = steep(m[k] - a[k], b[k] - m[k]); }
                // On by half a step.
                let u = m[way];
                let mut h = m;
                h[0] -= 0.5 * by * (u * s[0] + m[0] * s[way]);
                for k in 1..4 { h[k] -= 0.5 * by * u * s[k]; }
                h[way] -= 0.5 * by * c * c * s[0] / m[0];
                for k in 0..4 { lo[i][k] = h[k] - 0.5 * s[k]; hi[i][k] = h[k] + 0.5 * s[k]; }
            }
            for i in 0..n {
                let (l, r) = (hi[i], lo[(i + 1) % n]);
                let (sl, sr) = ((l[way] - c).min(r[way] - c), (l[way] + c).max(r[way] + c));
                let (ml, mr) = (l[0] * (sl - l[way]), r[0] * (sr - r[way]));
                let star = (c * c * (r[0] - l[0]) + l[0] * l[way] * (sl - l[way]) - r[0] * r[way] * (sr - r[way])) / (ml - mr);
                let (w, m, edge) = if star >= 0.0 { (l, ml, sl) } else { (r, mr, sr) };
                // Between the waves, on the side the sliding one leaves.
                let d = m / (edge - star);
                f[i][0] = w[0] * w[way] + edge * (d - w[0]);
                for k in 1..4 {
                    let to = if k == way { star } else { w[k] };
                    f[i][k] = w[0] * w[way] * w[k] + if k == way { w[0] * c * c } else { 0.0 } + edge * (d * to - w[0] * w[k]);
                }
            }
            for i in 0..n {
                let g = &mut self.gas[at(i)];
                for k in 0..4 { g[k] -= by * (f[i][k] - f[(i + n - 1) % n][k]); }
            }
        }
    }

    /// The nine cells about a place and the share of each.
    fn near(&self, x: f64, z: f64) -> ([usize; 3], [f64; 3], [usize; 3], [f64; 3]) {
        let one = |x: f64, n: usize| {
            let p = x / self.d;
            let i = (p as usize).min(n - 1);
            let f = p - i as f64 - 0.5;
            ([(i + n - 1) % n, i, (i + 1) % n], [0.5 * (0.5 - f).powi(2), 0.75 - f * f, 0.5 * (0.5 + f).powi(2)])
        };
        let (i, a) = one(x, self.nx);
        let (j, b) = one(z, self.nz);
        (i, a, j, b)
    }

    /// Grains and gas drag each other and go round, for `dt`, all at the step's end: no grain is too small or lump too heavy for it. What the
    /// one loses the other gains, to rounding.
    fn drag(&mut self, dt: f64) {
        let n = self.gas.len();
        let k = dt / self.stop;
        let take = k / (1.0 + k);
        let half = 0.5 * self.nz as f64 * self.d;
        let mut has = vec![[0.0f64; 4]; n];
        for p in 0..self.grains.len() {
            let mut g = self.grains[p];
            (g[2], g[3]) = round(g[2], g[3], 0.0, dt);
            if self.sinks { g[4] -= dt * (g[1] - half); }
            let (i, a, j, b) = self.near(g[0], g[1]);
            for (j, b) in j.iter().zip(b) { for (i, a) in i.iter().zip(a) {
                let (c, m) = (&mut has[j * self.nx + i], self.weight * a * b * take);
                c[0] += m;
                for x in 0..3 { c[x + 1] += m * g[x + 2]; }
            } }
            self.grains[p] = g;
        }
        for (g, h) in self.gas.iter_mut().zip(&has) {
            // Its pressure holds it up, by two headwinds.
            let (x, y) = round(g[1] / g[0], g[2] / g[0], 2.0, dt);
            let v = [x, y, g[3] / g[0]];
            for k in 0..3 { g[k + 1] = g[0] * (v[k] * g[0] + h[k + 1]) / (g[0] + h[0]); }
        }
        let tall = 2.0 * half;
        let long = self.nx as f64 * self.d;
        for p in 0..self.grains.len() {
            let mut g = self.grains[p];
            let (i, a, j, b) = self.near(g[0], g[1]);
            let mut u = [0.0; 3];
            for (j, b) in j.iter().zip(b) { for (i, a) in i.iter().zip(a) {
                let c = &self.gas[j * self.nx + i];
                let w = a * b / c[0];
                for x in 0..3 { u[x] += w * c[x + 1]; }
            } }
            for x in 0..3 { g[x + 2] = (g[x + 2] + k * u[x]) / (1.0 + k); }
            g[0] = (g[0] + dt * g[2]).rem_euclid(long);
            g[1] = (g[1] + dt * g[4]).rem_euclid(tall);
            self.grains[p] = g;
        }
    }

    fn go(&mut self) {
        let dt = self.step();
        self.flow(1, 0.5 * dt);
        self.flow(3, 0.5 * dt);
        self.drag(dt);
        self.flow(3, 0.5 * dt);
        self.flow(1, 0.5 * dt);
        self.time += dt;
    }

    /// Grains in each cell, over the gas that was there at first.
    fn lies(&self) -> Vec<f64> {
        let mut m = vec![0.0; self.gas.len()];
        for g in &self.grains {
            let (i, a, j, b) = self.near(g[0], g[1]);
            for (j, b) in j.iter().zip(b) { for (i, a) in i.iter().zip(a) { m[j * self.nx + i] += self.weight * a * b; } }
        }
        m
    }

    /// Thickness; speeds inward and up; how grains in one cell differ; the densest place, and what the densest thousandth and hundredth of the grains lie in.
    fn tell(&self) -> [f64; 8] {
        let n = self.grains.len() as f64;
        let half = 0.5 * self.nz as f64 * self.d;
        let (mut thick, mut inward, mut up) = (0.0, 0.0, 0.0);
        let mut cell = vec![[0.0f64; 5]; self.gas.len()];
        for g in &self.grains {
            thick += (g[1] - half).powi(2) / n;
            inward -= g[2] / n;
            up += g[4] * g[4] / n;
            let c = &mut cell[((g[1] / self.d) as usize).min(self.nz - 1) * self.nx + ((g[0] / self.d) as usize).min(self.nx - 1)];
            c[0] += 1.0;
            for k in 0..3 { c[k + 1] += g[k + 2]; }
            c[4] += g[2] * g[2] + g[3] * g[3] + g[4] * g[4];
        }
        let apart: f64 = cell.iter().filter(|c| c[0] > 1.0).map(|c| (c[4] - (c[1] * c[1] + c[2] * c[2] + c[3] * c[3]) / c[0]) * c[0] / (c[0] - 1.0)).sum::<f64>() / n;
        let lies = self.lies();
        let mut each: Vec<f64> = self.grains.iter().step_by(7).map(|g| lies[((g[1] / self.d) as usize).min(self.nz - 1) * self.nx + ((g[0] / self.d) as usize).min(self.nx - 1)]).collect();
        each.sort_by(|a, b| b.total_cmp(a));
        let at = |f: f64| each[((each.len() as f64 * f) as usize).min(each.len() - 1)];
        // In columns: how much more than the mean the fullest has.
        let mut column = vec![0.0; self.nx];
        for (k, m) in lies.iter().enumerate() { column[k % self.nx] += m; }
        let mean = column.iter().sum::<f64>() / self.nx as f64;
        [thick.sqrt(), inward, up.sqrt(), apart.max(0.0).sqrt(), lies.iter().fold(0.0, |a: f64, &b| a.max(b)), at(0.001), at(0.01), column.iter().fold(0.0, |a: f64, &b| a.max(b)) / mean]
    }

    fn put(&self, at: &std::path::Path) {
        let mut b: Vec<u8> = Vec::with_capacity(8 * (1 + 4 * self.gas.len() + 5 * self.grains.len()));
        b.extend(self.time.to_le_bytes());
        for x in self.gas.iter().flatten().chain(self.grains.iter().flatten()) { b.extend(x.to_le_bytes()); }
        common::swap(at, &b);
    }

    fn get(&mut self, at: &std::path::Path) -> bool {
        let Ok(b) = std::fs::read(at) else { return false };
        if b.len() != 8 * (1 + 4 * self.gas.len() + 5 * self.grains.len()) { return false; }
        let mut x = b.chunks(8).map(|c| f64::from_le_bytes(c.try_into().unwrap()));
        self.time = x.next().unwrap();
        for v in self.gas.iter_mut().flatten().chain(self.grains.iter_mut().flatten()) { *v = x.next().unwrap(); }
        true
    }
}

fn run(job: &common::Job, c: &Case) -> Option<String> {
    let mut s = Slab::new(c, &mut Stream::at(1, 1, 0, Purpose::Positions));
    let kept = job.keep.join(format!("{}.bin", c.name));
    let (log, old) = (job.out.join(format!("{}.txt", c.name)), s.get(&kept));
    let head = "turns thick inward up apart densest thousandth hundredth column hours\n";
    // What was said after the last keeping is said again.
    let mut said: Vec<String> = if old { std::fs::read_to_string(&log).unwrap_or_default().lines().skip(1).filter(|l| l.split(' ').next().and_then(|t| t.parse::<f64>().ok()).is_some_and(|t| t <= s.time / (2.0 * PI) + 1e-3)).map(String::from).collect() } else { Vec::new() };
    let (began, mut kept_at) = (std::time::Instant::now(), std::time::Instant::now());
    let every = (c.turns / 400.0).max(0.02) * 2.0 * PI;
    let mut next = ((s.time / every).floor() + 1.0) * every;
    while s.time < c.turns * 2.0 * PI {
        for _ in 0..20 { s.go(); }
        if s.time >= next {
            next += every;
            let t = s.tell();
            said.push(format!("{:.3} {} {:.3}", s.time / (2.0 * PI), t.map(|x| format!("{x:.4e}")).join(" "), began.elapsed().as_secs_f64() / 3600.0));
            common::swap(&log, format!("{head}{}\n", said.join("\n")).as_bytes());
            if !t[0].is_finite() { return Some("lost,,,,,,,,".into()); }
        }
        let over = job.over();
        if over || kept_at.elapsed().as_secs() > 600 {
            s.put(&kept);
            kept_at = std::time::Instant::now();
            if over { return None; }
        }
    }
    // Over the later half; and the densest ever.
    let rows: Vec<Vec<f64>> = said.iter().map(|l| l.split(' ').filter_map(|x| x.parse().ok()).collect()).collect();
    let late = &rows[rows.len() / 2..];
    let mean = |k: usize| late.iter().map(|r| r[k]).sum::<f64>() / late.len() as f64;
    let most = |k: usize| rows.iter().map(|r| r[k]).fold(0.0, f64::max);
    std::fs::remove_file(&kept).ok();
    Some(format!("{},{},{},{},{},{:.4e},{:.4e},{:.4e},{:.4e},{:.4e},{:.4e},{:.4e},{:.4e}", c.stop, c.much, c.n, c.long, c.sound, mean(1), mean(2), mean(3), mean(4), mean(5), most(5), mean(6), mean(8)))
}

/// A slight wave in an even mix grows as Youdin and Johansen (2007) reckoned: 0.4190 a turn over `2 pi` for `stop` 0.1, three times the gas, and waves of `2 pi / 30`.
fn check() {
    for n in [16, 32, 64] {
        let c = Case { name: "check".into(), stop: 0.1, much: 3.0, n, high: n, long: 2.0 * PI / 30.0, turns: 0.0, sinks: false, each: 4, sound: 20.0 };
        let mut s = Slab::new(&c, &mut Stream::at(1, 1, 0, Purpose::Positions));
        let wave = |s: &Slab| {
            let q = 2.0 * PI / c.long;
            let (mut a, mut b) = (0.0, 0.0);
            for g in &s.grains { a += (q * g[0]).cos() * (q * g[1]).cos(); b += (q * g[0]).sin() * (q * g[1]).cos(); }
            (a * a + b * b).sqrt() / s.grains.len() as f64
        };
        let mut last = (0.0, 0.0);
        while s.time < 10.0 {
            s.go();
            if s.time > last.0 + 2.0 {
                let w = wave(&s).ln();
                if last.0 > 0.0 { println!("{n} cells, at {:.1}: grows by {:.4} (0.4190 reckoned)", s.time, (w - last.1) / (s.time - last.0)); }
                last = (s.time, w);
            }
        }
    }
}

fn main() {
    let job = common::Job::new("layer");
    if job.rest.first().is_some_and(|r| r == "check") { return check(); }
    let arg = |k: usize, or: f64| job.rest.get(k).map_or(or, |a| a.parse().expect("a number"));
    let (n, turns) = (arg(0, 128.0) as usize, arg(1, 60.0));
    let mut all = Vec::new();
    // At 1 AU, a hundredth of the gas in grains is about 0.6 of `much`; less where grains were lost, more where they gathered.
    for much in [0.6, 1.2, 0.3, 2.4, 4.8, 0.15] { for stop in [0.1, 0.01, 0.3, 0.03, 1.0, 0.003] {
        // Wide enough for the layer and the waves of such grains, which are shorter the finer they are.
        let long = if stop < 0.02 { 1.0 } else if stop < 0.2 { 2.0 } else { 4.0 };
        all.push(Case { name: format!("s{stop}-m{much}-n{n}"), stop, much, n, high: n, long, turns, sinks: true, each: 4, sound: SOUND });
    } }
    // Does it matter how fast sound is?
    all.insert(4, Case { name: format!("s0.1-m0.6-n{n}-sound24"), stop: 0.1, much: 0.6, n, high: n, long: 2.0, turns, sinks: true, each: 4, sound: 24.0 });
    job.each("layers.csv", "name,stop,much,cells,long,sound,thick,inward,up,apart,densest,densest_ever,thousandth,column", &all, 0, |c| c.name.clone(), |c| run(&job, c));
}
