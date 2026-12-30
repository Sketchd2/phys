//! What the heavy-atom measurements share: an element's derived basis kept in a
//! file, because deriving one takes minutes and a measurement is run many times
//! (`runs/e8f/heavy/solver.md`). Not a library: nothing in the engine reads these files.
use phys::electrons::element::{derive_with, ElementBasis};
use phys::electrons::functional::Functional;
use std::fmt::Write;

/// The basis of element `z` derived to `tolerance`, from `runs/e8f/heavy/basis` (or the directory `BASES`) if it is there.
/// With `RELATIVISTIC` set, one derived with relativity, in a file of its own.
pub fn basis_of(z: u32, tolerance: f64) -> ElementBasis {
    basis_with(z, tolerance, relativistic())
}

pub fn basis_with(z: u32, tolerance: f64, relativistic: bool) -> ElementBasis {
    let kept = std::env::var("BASES").unwrap_or_else(|_| concat!(env!("CARGO_MANIFEST_DIR"), "/runs/e8f/heavy/basis").to_string());
    let path = format!("{kept}/{z}-{tolerance:e}{}.txt", if relativistic { "-relativistic" } else { "" });
    if let Ok(t) = std::fs::read_to_string(&path) {
        return ElementBasis { relativistic, ..read(&t) };
    }
    let b = derive_with(z, Functional::Pbe, tolerance, relativistic);
    std::fs::write(&path, written(&b)).expect("the basis file");
    b
}

pub fn relativistic() -> bool {
    std::env::var_os("RELATIVISTIC").is_some()
}

/// Rust prints the shortest decimal that reads back as the same bits, so nothing is lost.
fn written(b: &ElementBasis) -> String {
    let mut s = format!("z {} unpaired {} energy {:?} evaluations {} error {:?} unsettled {}\n", b.z, b.unpaired, b.energy, b.evaluations, b.contraction_error, b.unsettled);
    for (name, list) in [("shell", &b.shells), ("free", &b.free), ("polarisation", &b.polarisation)] {
        for (l, e) in list {
            writeln!(s, "{name} {l} {}", e.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(" ")).unwrap();
        }
    }
    for ((l, t), (a, bb)) in b.contracted.iter().zip(&b.occupation) {
        writeln!(s, "contracted {l} {a:?} {bb:?} {}", t.iter().map(|x| format!("{:?} {:?}", x.0, x.1)).collect::<Vec<_>>().join(" ")).unwrap();
    }
    s
}

fn read(t: &str) -> ElementBasis {
    let mut lines = t.lines();
    let h: Vec<&str> = lines.next().expect("a head").split(' ').collect();
    let mut b = ElementBasis { z: h[1].parse().unwrap(), shells: vec![], unpaired: h[3].parse().unwrap(), energy: h[5].parse().unwrap(), evaluations: h[7].parse().unwrap(), contracted: vec![], occupation: vec![], free: vec![], polarisation: vec![], contraction_error: h[9].parse().unwrap(), unsettled: h.get(11).map_or(0, |x| x.parse().unwrap()), relativistic: false };
    for line in lines {
        let w: Vec<&str> = line.split_whitespace().collect();
        let l: usize = w[1].parse().unwrap();
        let n: Vec<f64> = w[2..].iter().map(|x| x.parse().unwrap()).collect();
        match w[0] {
            "shell" => b.shells.push((l, n)),
            "free" => b.free.push((l, n)),
            "polarisation" => b.polarisation.push((l, n)),
            _ => {
                b.occupation.push((n[0], n[1]));
                b.contracted.push((l, n[2..].chunks(2).map(|c| (c[0], c[1])).collect()));
            }
        }
    }
    b
}
