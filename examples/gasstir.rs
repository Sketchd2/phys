//! Does a piece of a disc stir itself? `gasstir thickness slope shed nr nz turns [wide high [out]]`
//!
//! The piece lies `wide` thicknesses in and out from 1, or `out` of them outward, and `high` up and down.
//!
//! `thickness` is over the distance from the star; `slope` is how warmth goes with distance;
//! `shed` is the time heat takes to go, in the time of a turn through one radian (`inf` for never).
//! Starts at rest with every cell knocked by up to a ten-thousandth of the warmth's speed.

use phys::solvers::gasgrid::{Edge, Rest, Slice};
use std::f64::consts::TAU;

fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (h, slope, shed, nr, nz, turns) = (a[0], a[1], a[2], a[3] as usize, a[4] as usize, a[5]);
    let (wide, high) = (a.get(6).copied().unwrap_or(4.0), a.get(7).copied().unwrap_or(4.0));
    let rest = Rest::Disc { gm: 1.0, at: 1.0, density: 1.0, thins: -1.5, warm: h * h, slope };
    let mut s = Slice::new(rest, 1.4, [1.0 - wide * h, -high * h], [1.0 + a.get(8).copied().unwrap_or(wide) * h, high * h], [nr, nz], [Edge::Wall; 2]);
    if shed.is_finite() {
        s.sheds = (0..nr).map(|i| Some(shed * s.place(i, 0)[0].powf(1.5))).collect();
    }
    let mut x = 0x9E37_79B9_7F4A_7C15u64;
    let mut any = || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x as f64 / u64::MAX as f64 - 0.5 };
    for j in 0..nz { for i in 0..nr {
        let mut w = s.gas(i, j);
        w[1] = 2e-4 * h * any();
        w[2] = 2e-4 * h * any();
        s.put(i, j, w);
    } }
    let was = s.books();
    let (mut next, mut steps, t0) = (0.0, 0u64, std::time::Instant::now());
    let mut before: Option<f64> = None;
    let (mut sum, mut n) = (0.0, 0.0);
    while s.time < turns * TAU {
        let dt = s.may_step();
        s.go(dt);
        assert!(s.time.is_finite(), "the gas at the edge is too thin to follow: a less high piece, or one that begins farther out");
        steps += 1;
        if s.time >= TAU * 0.5 * turns { sum += s.stress(nr / 4, 3 * nr / 4)[0] * dt; n += dt; }
        if s.time >= next * TAU {
            let [carried, up] = s.stress(nr / 4, 3 * nr / 4);
            let up = up.sqrt();
            let grows = before.map_or(0.0, |b| (up / b).ln() / (2.0 * TAU));
            println!("{:6.1} turns: up and down at {up:.2e} of the warmth's speed, growing {:+.4} a radian ({:+.3} of thickness x slope), carries {carried:+.1e}", s.time / TAU, grows, grows / (h * slope.abs()));
            before = Some(up);
            next += 2.0;
        }
    }
    let now = s.books();
    println!("over the second half: {:+.2e} of the pressure carried; mass {:.0e}, turning {:.0e}; {steps} steps, {:.0} s", sum / n, now[0] / was[0] - 1.0, now[1] / was[1] - 1.0, t0.elapsed().as_secs_f64());
}
