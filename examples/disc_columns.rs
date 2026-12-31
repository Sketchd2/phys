//! A disc in columns: each ring has its own layers from its faces to its middle, and light has to make its way in through them.
//! Does the middle follow the shadows? `disc_columns rings layers step_years years [grains' share, gas at 1 AU]`
//!
//! Each column lies as its own warmth holds it, at once; nothing goes sideways but starlight. Its light: Eddington's, with
//! what grains take up going as `min(1, 2 pi a / wave)`.
//!
//! **Seen, 2026-12-31, 17,000 kg/m^2 at 1 AU with a hundredth of it in micrometre grains:** the faces follow the light within decades, and the
//! middle within some ten thousand years, for its warmth has to work its way out through the grains. `disc::warm` once let the
//! whole ring follow at once, hundreds of times too fast while the grains are this fine; it keeps each depth's warmth now.
//! **Not to be believed:** that the whole disc then goes dark for good behind its innermost ring. Nothing here goes sideways, the gas cannot
//! move, and the innermost ring stands higher than those behind because the disc is cut off there.
use phys::units::{G, K_B, SIGMA_SB};
use std::f64::consts::PI;

const M: f64 = 2.34 * 1.6605e-27;
const AU: f64 = 1.496e11;
const YEAR: f64 = 3.15576e7;
const SUN: f64 = 1.989e30;

struct Column { r: f64, turn: f64, dr: f64, mass: Vec<f64>, t: Vec<f64>, z: Vec<f64>, rho: Vec<f64>, gets: Vec<f64> }

impl Column {
    /// Layers from the middle out: `z` at their outer edges.
    fn lie(&mut self) {
        let n = self.mass.len();
        for _ in 0..12 {
            let mut p = 0.0;
            let mut now = vec![0.0; n];
            for i in (0..n).rev() {
                let mid = if i == 0 { 0.5 * self.z[0] } else { 0.5 * (self.z[i] + self.z[i - 1]) };
                let w = self.turn * self.turn * mid * self.mass[i];
                now[i] = p + 0.5 * w;
                p += w;
            }
            let mut z = 0.0;
            for i in 0..n {
                self.rho[i] = now[i] * M / (K_B * self.t[i]);
                z += self.mass[i] / self.rho[i];
                self.z[i] = 0.5 * self.z[i] + 0.5 * z;
            }
        }
    }
}

fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (n, layers, dt, years) = (a[0] as usize, a[1] as usize, a[2] * YEAR, a[3]);
    let (dust, gas1) = (a.get(4).copied().unwrap_or(0.01), a.get(5).copied().unwrap_or(17_000.0));
    let size = 1e-6;
    let kap = |t: f64| 0.75 * dust / (2600.0 * size) * (2.0 * PI * size * t / 2.897_77e-3).min(1.0);
    let (light, wide) = (3.828e26, 6.957e8);
    let star = kap(5772.0);
    let high = 4.0 / (3.0 * PI) * wide;
    let (inner, outer) = (0.5f64, 50.0f64);
    let q = (outer / inner).powf(1.0 / n as f64);
    let mut c: Vec<Column> = (0..n).map(|k| {
        let (x, y) = (inner * AU * q.powi(k as i32), inner * AU * q.powi(k as i32 + 1));
        let r = (x * y).sqrt();
        let half = 0.5 * gas1 * AU / r;
        // Each layer outward is a like share of the last; the thinnest has a hundredth of a grain's worth of starlight in it.
        let least = (1e-4 / (star * half)).min(0.01);
        let edge: Vec<f64> = (0..=layers).map(|i| half * if i == layers { 0.0 } else { least.powf(i as f64 / (layers - 1) as f64) }).collect();
        let t = 138.0 * (r / AU).powf(-3.0 / 7.0);
        let turn = (G * SUN / r.powi(3)).sqrt();
        let h = (K_B * t / M).sqrt() / turn;
        let mut col = Column { r, turn, dr: y - x, mass: (0..layers).map(|i| edge[i] - edge[i + 1]).collect(), t: vec![t; layers], z: (0..layers).map(|i| h * 4.5 * (i + 1) as f64 / layers as f64).collect(), rho: vec![0.0; layers], gets: vec![0.0; layers] };
        for _ in 0..20 { col.lie(); }
        col
    }).collect();
    let steps = (years * YEAR / dt).round() as usize;
    let holds = 1.5 * K_B / M;
    for s in 0..=steps {
        if s % (steps / 8).max(1) == 0 {
            for (what, i) in [("middle", 0), ("half a grain down", layers)] {
                print!("{:8.0} yr {what:>18}:", s as f64 * dt / YEAR);
                for col in c.iter().step_by((n / 20).max(1)) {
                    // The layer where starlight comes to one grain's worth from above.
                    let i = if i == 0 { 0 } else { let mut m = 0.0; (0..layers).rev().find(|&i| { m += col.mass[i]; m * kap(col.t[i]) > 0.5 }).unwrap_or(0) };
                    print!(" {:.0}", col.t[i]);
                }
                println!();
            }
        }
        // Light: rays at even steps of angle; each half of the disc has half of it from each half of the star.
        c.iter_mut().for_each(|c| c.gets.iter_mut().for_each(|g| *g = 0.0));
        let (lo, up) = (-0.02, 0.45);
        let rays = 800;
        for i in 0..rays {
            let rise = lo + (up - lo) * (i as f64 + 0.5) / rays as f64;
            let mut left = light * 0.5 * (up - lo) / rays as f64;
            for k in 0..n {
                let z = (high / c[k].r + rise).abs() * c[k].r;
                let j = c[k].z.partition_point(|&x| x < z);
                if j >= layers { continue; }
                let far = if k == 0 { 0.5 * c[0].r } else { 0.0 };
                // As if the disc went on inward, unlit: the edge itself is not looked at.
                left *= (-star * c[k].rho[j] * far).exp();
                let took = -left * (-star * c[k].rho[j] * c[k].dr).exp_m1();
                left -= took;
                c[k].gets[j] += took / (2.0 * PI * c[k].r * c[k].dr);
                if left < 1e-14 * light { break; }
            }
        }
        if s % (steps / 8).max(1) == 0 {
            print!("{:>31}:", "share of light x 1e4");
            for col in c.iter().step_by((n / 20).max(1)) { print!(" {:.0}", 1e4 * col.gets.iter().sum::<f64>() * 2.0 * PI * col.r * col.dr / light); }
            print!("\n{:>31}:", "top over r x 1e3");
            for col in c.iter().step_by((n / 20).max(1)) { print!(" {:.0}", 1e3 * col.z[layers - 1] / col.r); }
            println!();
        }
        for col in c.iter_mut() {
            // Each face has half of what a ring takes.
            col.gets.iter_mut().for_each(|g| *g *= 0.5);
            // Up half and down half alike: of what comes at an angle and at its mirror, half each.
            let had = col.t.clone();
            for _ in 0..12 {
                let k: Vec<f64> = col.t.iter().map(|t| 4.0 * kap(*t)).collect();
                let (mut a1, mut b1, mut c1, mut d1) = (vec![0.0; layers], vec![0.0; layers], vec![0.0; layers], vec![0.0; layers]);
                let mut back = vec![(0.0, 0.0); layers];
                let depth: Vec<f64> = (0..layers).map(|i| 0.25 * k[i] * col.mass[i]).collect();
                for i in 0..layers {
                    let (t, km) = (col.t[i], k[i] * col.mass[i]);
                    let b = 4.0 * SIGMA_SB * t.powi(3);
                    let cm = holds * col.mass[i] / dt;
                    let base = SIGMA_SB * t.powi(4) - b * t;
                    let under = cm + km * b;
                    // T' = u + v j; S = base + b T'.
                    let (u, v) = ((cm * had[i] + col.gets[i] - km * base) / under, km / under);
                    back[i] = (u, v);
                    let below = if i > 0 { 4.0 / 3.0 / (0.5 * (depth[i] + depth[i - 1])) } else { 0.0 };
                    let above = if i + 1 < layers { 4.0 / 3.0 / (0.5 * (depth[i] + depth[i + 1])) } else { 2.0 };
                    a1[i] = -below;
                    c1[i] = if i + 1 < layers { -above } else { 0.0 };
                    b1[i] = below + above + km * (1.0 - b * v);
                    d1[i] = km * (base + b * u) + if i + 1 == layers { 2.0 * SIGMA_SB * 2.725f64.powi(4) } else { 0.0 };
                }
                for i in 1..layers {
                    let w = a1[i] / b1[i - 1];
                    b1[i] -= w * c1[i - 1];
                    d1[i] -= w * d1[i - 1];
                }
                let mut j = vec![0.0; layers];
                for i in (0..layers).rev() {
                    j[i] = (d1[i] - if i + 1 < layers { c1[i] * j[i + 1] } else { 0.0 }) / b1[i];
                }
                let mut moved = 0.0f64;
                for i in 0..layers {
                    let t = (back[i].0 + back[i].1 * j[i]).clamp(0.5 * col.t[i], 2.0 * col.t[i]).max(2.725);
                    moved = moved.max((t / col.t[i] - 1.0).abs());
                    col.t[i] = t;
                }
                if moved < 1e-6 { break; }
            }
            col.lie();
        }
    }
}
