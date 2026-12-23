//! Which basis cut lets waters at liquid density through the linear solver's
//! conditioning gate, in a periodic box: the overlap's smallest eigenvalue and
//! `max |Z^T S Z - I|` (allowed 1e-6), with no solve. The box is
//! `box_cost`'s: waters on a cubic lattice at 203 cubic bohr each, turned at
//! random; `SEED` turns them differently. (`runs/e8f/hogg/basis-cut.md`)
//!
//! `PHYS_BASIS_DROP=1:0.1` also drops the p functions of exponent 0.1 (`l:exponent`,
//! comma-separated; here and in `basis_cut`, `clean_factor` and `phys-polar`).
//!
//! ```sh
//! cargo run --release --example cut_gate -- SIDE CUT...
//! ```
use phys::electrons::functional::Functional;
use phys::electrons::linalg::eigh;
use phys::electrons::linear::periodic::{overlap_kinetic, Cell};
use phys::electrons::linear::purify::inverse_sqrt;
use phys::electrons::linear::sparse::{Layout, Sparse};
use phys::electrons::molecule::Molecule;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A uniform random rotation matrix (Shoemake).
fn rotation(rng: &mut Rng) -> [[f64; 3]; 3] {
    let (u1, u2, u3) = (rng.next(), rng.next(), rng.next());
    let tau = 2.0 * std::f64::consts::PI;
    let (a, b) = ((1.0 - u1).sqrt(), u1.sqrt());
    let (w, x, y, z) = (a * (tau * u2).sin(), a * (tau * u2).cos(), b * (tau * u3).sin(), b * (tau * u3).cos());
    [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]
}

/// The waters' atoms (O, H, H per water), bohr.
fn waters(side: usize, spacing: f64) -> Vec<[f64; 3]> {
    let shape = [[0.0, 0.0, 0.0], [0.0, 1.43, 1.1], [0.0, -1.43, 1.1]];
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15 ^ std::env::var("SEED").map_or(0, |s| s.parse::<u64>().expect("a seed") << 20));
    let mut out = Vec::new();
    for i in 0..side {
        for j in 0..side {
            for k in 0..side {
                let o = [(i as f64 + 0.5) * spacing, (j as f64 + 0.5) * spacing, (k as f64 + 0.5) * spacing];
                let r = rotation(&mut rng);
                for s in shape {
                    let mut p = o;
                    for a in 0..3 {
                        p[a] += r[a][0] * s[0] + r[a][1] * s[1] + r[a][2] * s[2];
                    }
                    out.push(p);
                }
            }
        }
    }
    out
}

fn main() {
    let args: Vec<f64> = std::env::args().skip(1).map(|a| a.parse().expect("a number")).collect();
    let side = args[0] as usize;
    let spacing = 203f64.cbrt();
    let positions = waters(side, spacing);
    let p = Molecule { z: (0..side.pow(3)).flat_map(|_| [8u32, 1, 1]).collect(), positions, charge: 0, unpaired: 0 }.problem(Functional::Pbe);
    if std::env::var_os("LIST").is_some() {
        for sh in &p.basis.shells[..p.basis.shells.len() / side.pow(3)] {
            println!("  l {} at {:.2?}: {:.4?}", sh.l, sh.centre, sh.exponents);
        }
    }
    let cell = Cell::cubic(side as f64 * spacing);
    for &cut in &args[1..] {
        let b = p.basis.cut_by(cut, &std::env::var("PHYS_BASIS_DROP").unwrap_or_default());
        let (s, _) = overlap_kinetic(&b, &cell);
        // The dense eigensolver is the slow part past 8 waters: NOEIG leaves it out.
        let e = if std::env::var_os("NOEIG").is_some() { f64::NAN } else { eigh(&s).0[0] };
        let ss = Sparse::from_dense(&s, &Layout::of_basis(&b), 1e-12);
        let (z, it) = inverse_sqrt(&ss, 1e-12, 200);
        let off = Sparse::identity(&ss.layout).combine(1.0, &z.transpose().mul(&ss, 0.0).mul(&z, 0.0), -1.0, 0.0).largest();
        println!("{} waters, cut {cut}: {} functions a water, smallest eigenvalue {e:.2e}, gate {off:.1e} {}, {} steps", side.pow(3), b.size / side.pow(3), if off < 1e-6 { "passes" } else { "REFUSED" }, it.steps);
    }
}
