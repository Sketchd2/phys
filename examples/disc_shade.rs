//! Does a disc warmed by its star stay smooth, or fall into humps and shadows? `disc_shade rings step_years years [inner outer]`
use phys::disc::{warm, Grains, Ring, Sector, Shine};
use phys::units::K_B;
fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (n, dt, years) = (a[0] as usize, a[1], a[2]);
    let (inner, outer) = (a.get(3).copied().unwrap_or(0.1), a.get(4).copied().unwrap_or(60.0));
    let (au, year, m) = (1.496e11, 3.15576e7, 2.34 * 1.6605e-27);
    let q = (outer / inner).powf(1.0 / n as f64);
    let mut rings: Vec<Ring> = (0..n).map(|k| {
        let place = Sector::ring(inner * au * q.powi(k as i32), inner * au * q.powi(k as i32 + 1));
        let r = place.at() / au;
        let gas = 17_000.0 / r;
        Ring { place, gas, temperature: 138.0 * r.powf(-3.0 / 7.0), molecule: m, width: 2.7e-10, inward: 0.0, around: 0.0, grains: vec![Grains { size: 1e-6, density: 2600.0, mass: 0.01 * gas, inward: 0.0, around: 0.0, settled: 1.0 }], layers: phys::disc::EVEN }
    }).collect();
    let holds: Vec<f64> = rings.iter().map(|r| 1.5 * K_B * r.mass() / m).collect();
    let steps = (years / dt).round() as usize;
    for i in 0..=steps {
        if i % (steps / 8).max(1) == 0 {
            print!("{:8.1} yr:", i as f64 * dt);
            for k in (0..n).step_by((n / 24).max(1)) { print!(" {:.0}", rings[k].temperature); }
            println!();
        }
        warm(1.989e30, &mut rings, Shine { light: 3.828e26, radius: 6.957e8 }, &holds, dt * year);
    }
}
