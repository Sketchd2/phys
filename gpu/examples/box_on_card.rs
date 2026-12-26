//! `examples/surface_box.rs` with the matrices of changes, the sums over atoms'
//! images and dispersion's made on the card:
//! the same arguments, the same settings from the environment, the same results.
//!
//! ```sh
//! cd gpu && cargo run --release --example box_on_card -- BOXES.txt OUT ID...
//! ```
//! `CARD=0` leaves the card out, for the same program without it; `IMAGES=0` leaves
//! only the sums over atoms' images to the processor, and `CARD=images` everything else.
#[path = "../../examples/surface_box.rs"]
mod surface_box;

fn main() {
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
    surface_box::main();
}
