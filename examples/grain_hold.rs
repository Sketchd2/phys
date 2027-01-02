//! How hard two grains hold each other, and the speeds up to which they stick, from the engine's own silica and ice.
//!
//! `cargo run --profile fast --example grain_hold`
//!
//! Johnson, Kendall and Roberts (1971): two balls that pull on each other at their faces flatten where they touch. All of it is
//! elasticity and the energy of a face; the numbers in it are from working the two through.
use phys::material::{substances, Formation, Material};
use std::f64::consts::PI;

fn main() {
    let (nu, k) = (phys::eos::POISSON, 1.380649e-23);
    for (name, p) in [("silica", substances::silica()), ("ice", substances::water())] {
        let m = Material::of(&p, Formation::laid_down(138.0, 1e-9, 1.0));
        // What two faces give back on touching: at most what it cost to part them; or, once faces have healed, what holds a liquid.
        for (which, face) in [("fresh faces", m.surface_energy), ("what holds its liquid", phys::erode::surface_tension(&p))] {
            println!("{name}, {which}: {:.3} J/m^2, stiffness {:.1} GPa, {:.0} kg/m^3", face, m.stiffness * 1e-9, m.density);
            for a in [1e-7, 1e-6, 1e-5] {
                let (r, e) = (a / 2.0, m.stiffness / (2.0 * (1.0 - nu * nu)));
                let one = 4.0 / 3.0 * PI * a * a * a * m.density;
                // Pull that parts them, how far they stretch first, and the work to part them from rest.
                let pull = 3.0 * PI * face * r;
                let touch = (9.0 * PI * face * r * r / e).powf(1.0 / 3.0);
                let far = (9.0f64 / 16.0).powf(1.0 / 3.0) * touch * touch / (3.0 * r);
                let part = 1.54 * pull * far;
                // Thornton and Ning (1998): of what a hit brings, what snapping together and stretching apart does not give back.
                let lost = 7.09 * ((2.0 * face).powi(5) * r.powi(4) / (e * e)).powf(1.0 / 3.0);
                let sticks = (2.0 * lost / (one / 2.0)).sqrt();
                println!("  {:6.1} um: {part:.2e} J to part ({:.0} times warmth at 138 K); two stick below {sticks:.3} m/s; a clump has as much to part as it carries at {:.2} m/s",
                    a * 1e6, part / (k * 138.0), (8.0 * part / one).sqrt());
            }
        }
    }
}
