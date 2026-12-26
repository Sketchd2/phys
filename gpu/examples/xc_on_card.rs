//! `examples/xc_time.rs` with the forces' sums made on the card: the same arguments,
//! the same numbers to compare. `cd gpu && cargo run --release --example xc_on_card --
//! BOXES.txt ID STATE REFERENCE forces`.
#[path = "../../examples/xc_time.rs"]
mod xc_time;

fn main() {
    println!("{}", phys_gpu::install_forces().unwrap_or_else(|why| panic!("no card: {why}")));
    xc_time::main();
}
