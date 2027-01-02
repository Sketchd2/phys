//! Dust in one ring, from micrometre specks: how it sinks, meets and sticks, until what meets goes too fast to.
//!
//! `cargo run --profile fast --example disc_grow -- [AU] [stick below, m/s] [steps of mass in a doubling]`

use phys::disc::{grow, headwind, stopping, turns, Grains, Ring, Sector, EVEN};

fn main() {
    let arg = |k: usize, or: f64| std::env::args().nth(k).and_then(|a| a.parse().ok()).unwrap_or(or);
    let (at, below, fine) = (arg(1, 1.0), arg(2, 4.0), arg(3, 1.0));
    let (sun, au, year) = (1.989e30, 1.496e11, 3.15576e7);
    let make = |r: f64| {
        let gas = 17_000.0 / r;
        let n = (62.0 * fine) as usize;
        let grains = (0..n).map(|k| Grains { size: 1e-6 * 2f64.powf(k as f64 / fine / 3.0), density: 2644.0, mass: if k == 0 { 0.01 * gas } else { 0.0 }, inward: 0.0, around: 0.0, settled: 1.0 }).collect();
        Ring { place: Sector::ring(r * 0.95 * au, r * 1.05 * au), gas, temperature: 138.0 * r.powf(-3.0 / 7.0), molecule: 2.34 * 1.6605e-27, width: 2.7e-10, inward: 0.0, around: 0.0, grains, layers: EVEN }
    };
    let rings = [make(at / 1.1), make(at), make(at * 1.1)];
    let wind = headwind(sun, &rings)[1];
    let mut r = make(at);
    println!("{at} AU, headwind {wind:.0} m/s; two stick below {below} m/s");
    println!("  {:>9} {:>10} {:>10} {:>8} {:>9} {:>8} {:>9} {:>10} {:>6}", "years", "mid, mm", "largest", "stop", "thick/gas", "in m/s", "dust/gas", "shade", "s");
    let (mut t, began) = (0.0, std::time::Instant::now());
    for k in 0..=24 {
        let to = 10f64.powf(k as f64 / 4.0);
        grow(sun, &mut r, wind, (to - t) * year, |_, _, v| if v < below { 1.0 } else { 0.0 });
        t = to;
        let all: f64 = r.grains.iter().map(|g| g.mass).sum();
        let mut m = 0.0;
        let mid = r.grains.iter().position(|g| { m += g.mass; m >= 0.5 * all }).unwrap();
        let big = r.grains.iter().rposition(|g| g.mass > 1e-3 * all).unwrap();
        let g = &r.grains[mid];
        let thick = (r.grains.iter().map(|g| g.mass * g.settled * g.settled).sum::<f64>() / all).sqrt();
        let middle: f64 = r.grains.iter().map(|g| g.mass / g.settled).sum::<f64>() / r.gas;
        println!("  {t:9.1} {:10.4} {:10.4} {:8.1e} {thick:9.4} {:8.2} {middle:9.3} {:10.2e} {:6.1}", g.size * 1e3, r.grains[big].size * 1e3,
            stopping(sun, &r, g).unwrap_or(f64::NAN) * turns(sun, r.place.at()), g.inward, r.opacity(138.0).0, began.elapsed().as_secs_f64());
    }
}
