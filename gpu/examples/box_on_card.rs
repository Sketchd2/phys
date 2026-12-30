//! `examples/surface_box.rs` with the matrices of changes, the sums over atoms'
//! images and dispersion's made on the card:
//! the same arguments, the same settings from the environment, the same results.
//!
//! ```sh
//! cd gpu && cargo run --release --example box_on_card -- BOXES.txt OUT ID...
//! ```
//! `CARD=0` leaves the card out, for the same program without it; `IMAGES=0` leaves
//! only the sums over atoms' images to the processor, and `CARD=images` everything else.
//! `FIRST=none` leaves the electrostatic forces' functions on the grids to the processor,
//! `SHARES=1` puts the shares of space moving in any force on the card as well, and
//! `WHOLE=processor` leaves a solve's first matrices to the processor.
//!
//! Windows can take the card away in the middle of a solve ("Parent device is
//! lost": seen twice on the owner's PC, at different points of one box, the cause
//! not found), and nothing made on that device can go on. So the work runs in a
//! second process of the same program, and when it ends badly it is begun again:
//! boxes that are done are passed over and the one it was at resumes from its
//! breakpoint. Three bad ends in a row with no box finished between them stop it.
//!
//! Arguments of the form `with/NAME/VALUE` anywhere after the third are the choices
//! of [`CHOICES`], for measuring one way against another. `with/FORCES/1` takes
//! `force_time.rs`' arguments and times the forces alone from a stored density.
#[path = "../../examples/surface_box.rs"]
mod surface_box;
#[path = "../../examples/force_time.rs"]
mod force_time;

/// The ways of making the same answer that an argument may choose between.
const CHOICES: [&str; 14] = ["RELATIVISTIC", "ENERGY", "OTHERS", "CUT", "TURNS", "REDUNDANT", "ATOMS", "FORCES", "FIRST", "SHARES", "DENSITIES", "CHECKED", "IMAGES", "WHOLE"];

/// Takes the choices among the arguments into the environment, before any thread is begun.
fn choices() {
    for a in std::env::args() {
        if let Some((name, value)) = a.strip_prefix("with/").and_then(|a| a.split_once('/')) {
            assert!(CHOICES.contains(&name), "no choice {name}");
            // SAFETY: nothing else runs yet in this process.
            unsafe { std::env::set_var(name, value) };
        }
    }
}

/// How many boxes are done, by the results in the directory given.
fn finished() -> usize {
    let out = std::env::args().nth(2).unwrap_or_default();
    std::fs::read_dir(out).map_or(0, |d| d.flatten().filter(|f| f.path().extension().is_some_and(|e| e == "txt")).count())
}

pub fn main() {
    choices();
    if std::env::var_os("BOX_WATCHED").is_none() {
        let mut bad = 0;
        loop {
            let before = finished();
            let mut run = std::process::Command::new(std::env::current_exe().expect("this program"));
            // Its input is a line to this process: it drops when this one is stopped, however that is done.
            let mut child = run.args(std::env::args_os().skip(1)).env("BOX_WATCHED", "1").stdin(std::process::Stdio::piped()).spawn().expect("this program can be run again");
            let line = child.stdin.take();
            let end = child.wait().expect("the solver's end");
            drop(line);
            if end.success() {
                return;
            }
            bad = if finished() > before { 1 } else { bad + 1 };
            eprintln!("ended badly ({end}), {} boxes done; {}", finished(), if bad < 3 { "begun again in 20 s from the last breakpoint" } else { "three times with nothing finished between: given up" });
            if bad == 3 {
                std::process::exit(1);
            }
            std::thread::sleep(std::time::Duration::from_secs(20));
        }
    }
    // Stopping the first process does not stop this one on Windows: a job taken off went on
    // for an hour beside the next, both at a third of their speed (2026-12-27).
    std::thread::spawn(|| {
        let mut nothing = [0u8; 64];
        while std::io::Read::read(&mut std::io::stdin(), &mut nothing).is_ok_and(|n| n > 0) {}
        eprintln!("stopped from outside");
        std::process::exit(3);
    });
    let card = std::env::var("CARD").unwrap_or_default();
    // The short potentials of atoms' images.
    if card != "0" && std::env::var("IMAGES").map_or(true, |i| i != "0") {
        println!("{}", phys_gpu::install_images().unwrap_or_else(|why| panic!("no card: {why}")));
    }
    if card != "0" && card != "images" {
        match phys_gpu::install_matrix() {
            Ok(name) => println!("{name}"),
            Err(why) => panic!("no card: {why}"),
        }
        // Dispersion's double sum, where there is one.
        phys_gpu::install().unwrap_or_else(|why| panic!("no card: {why}"));
        // The forces' sums, in double; a card without it leaves them to the processor.
        println!("{}", phys_gpu::install_forces().unwrap_or_else(|why| format!("forces on the processor: {why}")));
    }
    if std::env::var_os("FORCES").is_some() { force_time::main() } else { surface_box::main() }
}
