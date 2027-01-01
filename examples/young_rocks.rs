//! Twelve discs of rocks at once, for as many million years as there is time for: how often, how soon and how large are worlds made?
//!
//! `cargo run --release --example young_rocks -- OUT HOURS`
//!
//! Each is `planet_disc`, with every meeting worked out by `planet_hit`: this program is all three, and starts itself again as the others. What each says is
//! in `OUT/NAME.txt`, its hits in `NAME-hits.csv`; what it needs to go on is in `target/kept`. The same words hold as for the rehearsals: laws as they were on
//! 30 December 2026, rocks begun large, none of this is the planet for the stories.
#[path = "young/common.rs"]
mod common;
#[allow(dead_code)]
#[path = "planet_disc.rs"]
mod disc;
#[allow(dead_code)]
#[path = "planet_hit.rs"]
mod hit;

use std::process::{Command, Stdio};

fn main() {
    // Asked by a disc what a meeting does.
    if std::env::var("MASS1").is_ok() { return hit::main(); }
    if std::env::var("YOUNG_DISC").is_ok() { return disc::main(); }
    let job = common::Job::new("rocks");
    let me = std::env::current_exe().expect("its own name");
    // What they weigh together in Earths, from where to where in AU, and which draw.
    let mut all: Vec<(f64, f64, f64, u64)> = [(2.5, 0.7, 1.0, 14), (2.5, 0.7, 1.5, 20), (4.0, 0.7, 1.5, 30)].into_iter().flat_map(|(m, a, b, s)| (0..8).map(move |k| (m, a, b, s + k))).collect();
    // Four of each first.
    all.sort_by_key(|d| [14, 20, 30].iter().any(|s| (*s..s + 4).contains(&d.3)) as u8 ^ 1);
    let name = |d: &(f64, f64, f64, u64)| format!("e{}-to{}-draw{}", d.0, d.2, d.3);
    job.each("discs.csv", "name,last", &all, 0, name, |d| {
        let n = name(d);
        let keep = |e: &str| std::fs::canonicalize(&job.keep).unwrap().join(format!("{n}{e}"));
        // What was under way when the power went is in the save, and what was written since is cut off there by the disc itself.
        let said = std::fs::OpenOptions::new().create(true).append(true).open(keep(".txt")).unwrap();
        let mut c = Command::new(&me);
        for (k, v) in [("YOUNG_DISC", "1".into()), ("COUNT", "100".into()), ("EARTHS", d.0.to_string()), ("INNER", d.1.to_string()), ("OUTER", d.2.to_string()), ("SEED", d.3.to_string()),
            ("DAYS", "4".into()), ("YEARS", "3e7".into()), ("FRAMES", "2000".into()), ("BITS", "400".into()), ("HITHOURS", "8".into()), ("SAVE_EVERY", "10".into()), ("MINUTES", format!("{:.2}", job.left() * 60.0))] { c.env(k, v); }
        c.env("SOLVER", &me).env("OUT", keep(".bin")).env("HITS", keep("-hits.csv")).env("PASSES", keep("-passes.csv")).env("SAVE", keep(".run"));
        let mut child = c.stdin(Stdio::null()).stdout(said.try_clone().unwrap()).stderr(said).spawn().expect("itself again");
        let show = || for e in [".txt", "-hits.csv"] { std::fs::copy(keep(e), job.out.join(format!("{n}{e}"))).ok(); };
        let mut shown = std::time::Instant::now();
        loop {
            std::thread::sleep(std::time::Duration::from_secs(2));
            if let Ok(Some(s)) = child.try_wait() {
                show();
                // With the time up it kept itself and said where it was; that is not the end of it.
                return (s.success() && !job.over()).then(|| std::fs::read_to_string(keep(".txt")).unwrap_or_default().lines().last().unwrap_or("").replace(',', ";"));
            }
            if shown.elapsed().as_secs() > 300 { show(); shown = std::time::Instant::now(); }
        }
    });
}
