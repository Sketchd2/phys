//! `examples/dispersion_time.rs` with the double sum on the card: the same arguments.
#[path = "../../examples/dispersion_time.rs"]
mod dispersion_time;

fn main() {
    println!("{}", phys_gpu::install().unwrap_or_else(|why| panic!("no card: {why}")));
    dispersion_time::main();
}
