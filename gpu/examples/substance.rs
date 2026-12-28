//! `phys-substance` (`phys::learned::whole`) with the card's solver in the same program: from a
//! substance's lone molecule to its boiling point, with nothing else to be built.
//!
//! ```sh
//! cd gpu && TOL=1e-6 cargo run --release --example substance -- GIVEN WORK RESULTS partner/df2 with/TURNS/faces
//! ```
//! The arguments after the third are the solver's (`box_on_card.rs`), which runs as a process of its own.
#[path = "box_on_card.rs"]
#[allow(dead_code)]
mod box_on_card;

/// Says to this program begun again that it is the solver.
const SOLVES: &str = "SUBSTANCE_SOLVES";

fn main() {
    if std::env::var_os(SOLVES).is_some() {
        return box_on_card::main();
    }
    // SAFETY: nothing else runs yet in this process.
    unsafe { std::env::set_var(SOLVES, "1") };
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    assert!(args.len() >= 3, "substance GIVEN WORK RESULTS [the solver's arguments]");
    args.insert(3, std::env::current_exe().expect("this program").to_string_lossy().into_owned());
    phys::learned::whole::run(args);
}
