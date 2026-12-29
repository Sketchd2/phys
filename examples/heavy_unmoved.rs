//! What `element::derive` answers, to the last bit, for comparing two builds:
//! `heavy_unmoved <directory> <z>...` writes one file per element, functional
//! and tolerance. (Rust prints an `f64` so that it reads back exactly.)
use phys::electrons::{element::derive, functional::Functional};
use std::sync::Mutex;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut jobs = Vec::new();
    for z in a[2..].iter().map(|x| x.parse::<u32>().unwrap()) {
        for f in [Functional::Lda, Functional::Pbe] {
            for tolerance in [1e-4, 1e-5] { jobs.push((z, f, tolerance)); }
        }
    }
    let jobs = Mutex::new(jobs);
    std::thread::scope(|s| {
        for _ in 0..4 {
            s.spawn(|| loop {
                let Some((z, f, tolerance)) = jobs.lock().unwrap().pop() else { break };
                std::fs::write(format!("{}/{z:02}-{f:?}-{tolerance:e}", a[1]), format!("{:#?}\n", derive(z, f, tolerance))).unwrap();
            });
        }
    });
}
