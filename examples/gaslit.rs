//! A wedge of a disc lit by its star, where the gas may move: do shadows form, and last? `gaslit still nr nz years [inner outer high gas]`
//!
//! `still` 1: the gas may move only up and down, as slowly as it likes, so each column lies as its warmth holds it.
use phys::solvers::gasgrid::{Rest, Slice};
use phys::solvers::gaslight::Light;
use phys::units::{G, K_B};

const M: f64 = 2.34 * 1.6605e-27;
const AU: f64 = 1.496e11;
const YEAR: f64 = 3.15576e7;

/// A hundredth of it in grains of a micrometre.
fn stops(t: f64) -> f64 {
    0.75 * 0.01 / (2600.0 * 1e-6) * (2.0 * std::f64::consts::PI * 1e-6 * t / 2.897_77e-3).min(1.0)
}

fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (still, n, years) = (a[0] > 0.5, [a[1] as usize, a[2] as usize], a[3]);
    let o = |k: usize, d: f64| a.get(k).copied().unwrap_or(d);
    let (inner, outer, high, gas) = (o(4, 1.0), o(5, 4.0), o(6, 0.22), o(7, 17_000.0));
    let gm = G * 1.989e30;
    let warm = K_B * 138.0 / M;
    let h = (warm / (gm / AU)).sqrt() * AU;
    let rest = Rest::Disc { gm, at: AU, density: gas / ((2.0 * std::f64::consts::PI).sqrt() * h), thins: -1.0 - 9.0 / 7.0, warm, slope: -3.0 / 7.0 };
    let mut s = Slice::wedge(rest, 1.4, inner * AU, outer * AU, high, n);
    s.least = 1e-2;
    let mut l = Light::new(&s, 3.828e26, stops(5772.0), stops, M);
    let (t0, mut next, mut steps, mut rounds) = (std::time::Instant::now(), 0.0, 0u64, 0);
    let (mut went, mut first) = ([0.0; 2], 0.0_f64);
    loop {
        if s.time >= next * YEAR {
            let q = l.falls(&s);
            let show = |what: &str, f: &dyn Fn(usize) -> f64| {
                print!("{:7.1} yr {what:>22}:", s.time / YEAR);
                for i in (0..n[0]).step_by((n[0] / 20).max(1)) { print!(" {:.0}", f(i)); }
                println!();
            };
            show("middle, K", &|i| l.kelvin(&s, n[1] / 2 * n[0] + i));
            // Where half of what a column takes has been taken.
            let face = |i: usize| { let all: f64 = (n[1] / 2..n[1]).map(|j| q[j * n[0] + i]).sum(); let mut m = 0.0; (n[1] / 2..n[1]).rev().find(|j| { m += q[j * n[0] + i]; m > 0.5 * all }).unwrap_or(n[1] / 2) };
            show("face, K", &|i| l.kelvin(&s, face(i) * n[0] + i));
            show("face up, 1e-3", &|i| { let [r, z] = s.place(i, face(i)); 1e3 * z / r });
            show("light, W/m^2 x 10", &|i| { let r = s.place(i, n[1] / 2)[0]; 10.0 * (0..n[1]).map(|j| q[j * n[0] + i]).sum::<f64>() / (r * r * (outer / inner).ln() / n[0] as f64) });
            println!("   took {:.3e} J, gave off {:.3e}; {steps} steps, {rounds} turns at most, made {:.0e} of the mass, {:.0} s", went[0], went[1], s.made / s.books()[0], t0.elapsed().as_secs_f64());
            next += years / 20.0;
        }
        if s.time >= years * YEAR { break; }
        let dt = s.may_step();
        assert!(dt > 0.0 && s.time.is_finite(), "lost at {} yr", s.time / YEAR);
        first = first.max(dt);
        // One runaway cell can bring everything to a crawl: say which, and stop.
        if dt < 1e-3 * first {
            let quick = |k: usize| { let w = s.gas(k % n[0], k / n[0]); (1.4 * w[4] / w[0]).sqrt() + w[1].hypot(w[2]) };
            let k = (0..n[0] * n[1]).max_by(|&a, &b| quick(a).total_cmp(&quick(b))).unwrap();
            let (i, j) = (k % n[0], k / n[0]);
            let ([r, z], w) = (s.place(i, j), s.gas(i, j));
            println!("crawling at {:.3} yr: step {dt:.1e} s of {first:.1e}; column {i} row {j}, {:.2} AU, {:.3} up: {:.1e} kg/m3, {:.0} and {:.0} m/s, {:.0} K", s.time / YEAR, r / AU, z / r, w[0], w[1], w[2], l.kelvin(&s, k));
            break;
        }
        s.go(dt);
        if still {
            for k in 0..n[0] * n[1] {
                let (i, j) = (k % n[0], k / n[0]);
                let mut w = s.gas(i, j);
                w[1] = 0.0;
                w[2] *= 0.8;
                s.put(i, j, w);
            }
        }
        let w = l.go(&mut s, dt);
        went[0] += w.took;
        went[1] += w.out;
        rounds = rounds.max(w.rounds);
        steps += 1;
    }
}
