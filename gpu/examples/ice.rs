//! `examples/ice.rs` with the card's solver in the same program (`box_on_card.rs`), which runs as a process of its own.
//!
//! ```sh
//! cd gpu && TOL=1e-6 cargo run --release --example ice -- MOLECULE.txt OUT partner/rev-df2 with/TURNS/faces with/OTHERS/1
//! ```
#[path = "box_on_card.rs"]
#[allow(dead_code)]
mod box_on_card;
#[path = "../../examples/ice.rs"]
mod ice;

/// Says to this program begun again that it is the solver.
const SOLVES: &str = "ICE_SOLVES";

fn main() {
    if std::env::var_os(SOLVES).is_some() {
        return box_on_card::main();
    }
    // SAFETY: nothing else runs yet in this process.
    unsafe { std::env::set_var(SOLVES, "1") };
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    assert!(args.len() >= 2, "ice MOLECULE.txt OUT [the solver's arguments]");
    args.insert(2, std::env::current_exe().expect("this program").to_string_lossy().into_owned());
    ice::run(args);
}
