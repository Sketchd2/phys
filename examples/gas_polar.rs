//! How a gas's molecule answers a field, from its own electrons: what a gas scatters light by (`phys::air`).
//!
//! ```sh
//! cargo run --release --example gas_polar -- nitrogen [top, default 3]
//! ```
//! The molecule is brought to rest by its own forces (PBE) and asked in uniform fields for its polarisability (`electrons::hf`,
//! Hartree-Fock and MP2), both among the element's functions up to `top` ([`functions`], a stand-in like
//! `examples/blind_reference.rs`'s: what they are worth is seen by how the answer settles as `top` grows). A line comes out as
//! `runs/substances/gases.txt` keeps it. Only molecules whose electrons are all paired: oxygen's are not.
use phys::electrons::functional::Functional;
use phys::electrons::hf::{frozen_core, polarisabilities};
use phys::electrons::molecule::{relax_in, Molecule};

fn functions(z: u32, top: usize) -> Vec<(usize, f64)> {
    let heavy = z > 2;
    let top = if heavy { top } else { top - 1 };
    let widest = if heavy { [0.08, 0.06, 0.2, 0.35, 0.6] } else { [0.03, 0.1, 0.25, 0.5, 0.9] };
    (0..=top).flat_map(|l| (0..top - l + 2).map(move |k| (l, widest[l] * 2.5f64.powi(k as i32)))).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let top: usize = a.get(1).map_or(3, |t| t.parse().expect("a number"));
    // Near enough to begin from; where they come to rest is the electrons' to say.
    let (z, at): (Vec<u32>, Vec<[f64; 3]>) = match a[0].as_str() {
        "nitrogen" => (vec![7, 7], vec![[0.0; 3], [0.0, 0.0, 2.1]]),
        "hydrogen" => (vec![1, 1], vec![[0.0; 3], [0.0, 0.0, 1.4]]),
        "carbon-dioxide" => (vec![6, 8, 8], vec![[0.0; 3], [0.0, 0.0, 2.2], [0.0, 0.0, -2.2]]),
        "water" => (vec![8, 1, 1], vec![[0.0; 3], [1.45, 0.0, 1.1], [-1.45, 0.0, 1.1]]),
        "ammonia" => (vec![7, 1, 1, 1], vec![[0.0; 3], [1.77, 0.0, 0.72], [-0.885, 1.533, 0.72], [-0.885, -1.533, 0.72]]),
        "methane" => (vec![6, 1, 1, 1, 1], vec![[0.0; 3], [1.19, 1.19, 1.19], [-1.19, -1.19, 1.19], [-1.19, 1.19, -1.19], [1.19, -1.19, -1.19]]),
        other => panic!("no start for {other}"),
    };
    let clock = std::time::Instant::now();
    let extra: Vec<_> = z.iter().map(|z| functions(*z, top)).collect();
    let (m, steps, rested) = relax_in(&Molecule { z: z.clone(), positions: at, charge: 0, unpaired: 0 }, Functional::Pbe, Some(&extra), 40, (1e-5, 1e-3));
    let p = m.problem_with(Functional::Pbe, Some(&extra));
    let all: Vec<usize> = (0..z.len()).collect();
    let (hf, mp) = polarisabilities(&p, frozen_core(&z, &all), 0.002);
    let said = |t: &[[f64; 3]; 3]| {
        let mean = (t[0][0] + t[1][1] + t[2][2]) / 3.0;
        // How much more it answers along one way than another: gamma of Rayleigh's law.
        let off = t[0][1].powi(2) + t[0][2].powi(2) + t[1][2].powi(2);
        let gamma2 = 0.5 * ((t[0][0] - t[1][1]).powi(2) + (t[1][1] - t[2][2]).powi(2) + (t[2][2] - t[0][0]).powi(2)) + 3.0 * off;
        (mean, gamma2.sqrt())
    };
    let ((h, hg), (a2, g2)) = (said(&hf), said(&mp));
    println!("# {} top{top}: {} functions, rested {rested} in {}, {:.0} s; atoms {:?}; Hartree-Fock {h:.4} {hg:.4}", a[0], p.basis.size, steps.len(), clock.elapsed().as_secs_f64(), m.positions);
    println!("{} {a2:.4} {g2:.4}", a[0]);
}
