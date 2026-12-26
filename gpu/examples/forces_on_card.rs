//! `examples/force_time.rs` with everything a force can have made on the card, and the
//! same arguments. `FIRST` as `box_on_card`'s; `IMAGES=0` leaves the images' sums to the
//! processor. The solve, where `STATE` is not there yet, has its matrices from the card.
#[path = "../../examples/force_time.rs"]
mod force_time;

fn main() {
    if std::env::var("IMAGES").map_or(true, |i| i != "0") {
        println!("{}", phys_gpu::install_images().unwrap_or_else(|why| panic!("no card: {why}")));
    }
    println!("{}", phys_gpu::install_matrix().unwrap_or_else(|why| panic!("no card: {why}")));
    println!("{}", phys_gpu::install_forces().unwrap_or_else(|why| panic!("no card: {why}")));
    force_time::main();
}
