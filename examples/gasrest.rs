//! The disc of `gaslit`, with every column always at rest under its own warmth: is that enough, and how long may its steps be?
//! `gasrest step_yr nr nz years [inner outer high gas]`
//!
//! Warmth stays with the gas it is in: what lies above it is what presses on it, so warming it costs what it does at one pressure.
use phys::solvers::gasgrid::{Rest, Slice};
use phys::solvers::gaslight::Light;
use phys::units::{G, K_B};

const M: f64 = 2.34 * 1.6605e-27;
const AU: f64 = 1.496e11;
const YEAR: f64 = 3.15576e7;

fn stops(t: f64) -> f64 {
    0.75 * 0.01 / (2600.0 * 1e-6) * (2.0 * std::f64::consts::PI * 1e-6 * t / 2.897_77e-3).min(1.0)
}

/// Column `i` laid as its warmth holds it, each share of its mass keeping its own.
fn settle(s: &mut Slice, i: usize, n: [usize; 2], gm: f64) {
    let half = n[1] / 2;
    // Each side by itself, from the middle out: warmth over mean mass, by how much lies within.
    for side in 0..2 {
        let row = |j: usize| if side == 0 { half + j } else { half - 1 - j };
        let cell = |j: usize| row(j) * n[0] + i;
        let room: Vec<f64> = (0..half).map(|j| s.room(cell(j))).collect();
        let was: Vec<[f64; 5]> = (0..half).map(|j| s.gas(i, row(j))).collect();
        let c2: Vec<f64> = was.iter().map(|w| w[4] / w[0]).collect();
        let mut ends = vec![0.0; half + 1];
        (0..half).for_each(|j| ends[j + 1] = ends[j] + was[j][0] * room[j]);
        let all = ends[half];
        // Heat within a given mass, for the mean over any stretch of it.
        let mut heat = vec![0.0; half + 1];
        (0..half).for_each(|j| heat[j + 1] = heat[j] + was[j][0] * room[j] * c2[j]);
        let within = |m: f64| { let k = ends[1..].partition_point(|&e| e < m).min(half - 1); heat[k] + (m - ends[k]).max(0.0) * c2[k] };
        let up: Vec<f64> = (0..half).map(|j| { let [r, z] = s.place(i, row(j)); (z.abs() / r).atan() }).collect();
        let far = { let [r, z] = s.place(i, row(0)); r.hypot(z) };
        let mut now = c2.clone();
        let mut d = vec![0.0; half];
        for _ in 0..200 {
            let mut p = 1.0f64;
            for j in 0..half {
                // From the middle, or from one cell to the next: pressure falls by its own weight.
                let (from, held) = if j == 0 { (0.0, now[0]) } else { (up[j - 1], 0.5 * (now[j - 1] + now[j])) };
                p *= (-(gm / far) * (from.cos() / up[j].cos()).ln() / held).exp();
                d[j] = p / now[j];
            }
            let sum: f64 = d.iter().zip(&room).map(|(d, r)| d * r).sum();
            d.iter_mut().for_each(|d| *d *= all / sum);
            let (mut m, mut most) = (0.0, 0.0f64);
            for j in 0..half {
                let t = m + d[j] * room[j];
                let new = if t - m > 1e-13 * all { (within(t) - within(m)) / (t - m) } else { c2[half - 1] };
                most = most.max((new / now[j] - 1.0).abs());
                now[j] = 0.5 * (now[j] + new);
                m = t;
            }
            if most < 1e-6 { break; }
        }
        for j in 0..half {
            let mut w = was[j];
            (w[0], w[1], w[2], w[4]) = (d[j], 0.0, 0.0, d[j] * now[j]);
            s.put(i, row(j), w);
        }
    }
}

fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (dt, n, years) = (a[0] * YEAR, [a[1] as usize, a[2] as usize], a[3]);
    let o = |k: usize, d: f64| a.get(k).copied().unwrap_or(d);
    let (inner, outer, high, gas) = (o(4, 1.0), o(5, 4.0), o(6, 0.22), o(7, 17_000.0));
    let gm = G * 1.989e30;
    let warm = K_B * 138.0 / M;
    let h = (warm / (gm / AU)).sqrt() * AU;
    let rest = Rest::Disc { gm, at: AU, density: gas / ((2.0 * std::f64::consts::PI).sqrt() * h), thins: -1.0 - 9.0 / 7.0, warm, slope: -3.0 / 7.0 };
    // 7/2 of the gas constant a mole and not 5/2: it swells as it warms.
    let mut s = Slice::wedge(rest, 9.0 / 7.0, inner * AU, outer * AU, high, n);
    let mut l = Light::new(&s, 3.828e26, stops(5772.0), stops, M);
    let t0 = std::time::Instant::now();
    let (all, mut time, mut next, mut went, mut rounds) = ((years * YEAR / dt).round() as u64, 0.0, 0.0, [0.0; 2], 0);
    let weighs = |s: &Slice| (0..n[0] * n[1]).map(|k| s.gas(k % n[0], k / n[0])[0] * s.room(k)).sum::<f64>();
    let had = weighs(&s);
    for step in 0..=all {
        if time >= next * YEAR * (1.0 - 1e-9) {
            let q = l.falls(&s);
            let show = |what: &str, f: &dyn Fn(usize) -> f64| {
                print!("{:7.1} yr {what:>22}:", time / YEAR);
                for i in (0..n[0]).step_by((n[0] / 20).max(1)) { print!(" {:.0}", f(i)); }
                println!();
            };
            show("middle, K", &|i| l.kelvin(&s, n[1] / 2 * n[0] + i));
            show("light, W/m^2 x 10", &|i| { let r = s.place(i, n[1] / 2)[0]; 10.0 * (0..n[1]).map(|j| q[j * n[0] + i]).sum::<f64>() / (r * r * (outer / inner).ln() / n[0] as f64) });
            println!("   took {:.3e} J, gave off {:.3e}; {step} steps, {rounds} turns at most, mass {:+.0e}, {:.1} s", went[0], went[1], weighs(&s) / had - 1.0, t0.elapsed().as_secs_f64());
            next += years / 20.0;
        }
        if step == all { break; }
        let w = l.go(&mut s, dt);
        (0..n[0]).for_each(|i| settle(&mut s, i, n, gm));
        time += dt;
        went[0] += w.took;
        went[1] += w.out;
        rounds = rounds.max(w.rounds);
    }
}
