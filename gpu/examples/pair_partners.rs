//! `examples/pair_partners.rs` with the non-local double sum on the card: the same
//! arguments, settings and results, to what single precision does to them
//! (`runs/e8f/hogg/partners.md`).
//!
//! ```sh
//! cd gpu && cargo run --release --example pair_partners -- BOXES.txt OUT ID...
//! ```
#[path = "../../examples/pair_partners.rs"]
mod pair_partners;

fn main() {
    match phys_gpu::install() {
        Ok(name) => println!("{name}"),
        Err(why) => panic!("no card: {why}"),
    }
    pair_partners::ON_CARD.store(true, std::sync::atomic::Ordering::Relaxed);
    pair_partners::main();
}
