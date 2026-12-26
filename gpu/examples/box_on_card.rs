//! `examples/surface_box.rs` with the matrices of changes made on the card:
//! the same arguments, the same settings from the environment, the same results.
//!
//! ```sh
//! cd gpu && cargo run --release --example box_on_card -- BOXES.txt OUT ID...
//! ```
//! `CARD=0` leaves the card out, for the same program without it.
#[path = "../../examples/surface_box.rs"]
mod surface_box;

fn main() {
    if std::env::var("CARD").map_or(true, |c| c != "0") {
        match phys_gpu::install_matrix() {
            Ok(name) => println!("{name}"),
            Err(why) => panic!("no card: {why}"),
        }
        // The short potentials of atoms' images (`IMAGES=0` leaves them to the processor).
        if std::env::var("IMAGES").map_or(true, |i| i != "0") {
            println!("{}", phys_gpu::install_images().unwrap_or_else(|why| panic!("no card: {why}")));
        }
        // Dispersion's double sum, where there is one.
        phys_gpu::install().unwrap_or_else(|why| panic!("no card: {why}"));
    }
    surface_box::main();
}
