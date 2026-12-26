//! Liquids and gases on a stored surface, the network on the card:
//! `phys::learned::run`, which says what the arguments are.
//!
//! ```sh
//! cargo run --release -p phys-gpu --example learned -- water.surface OUT 373/0.92/27/4/20
//! ```
//! `processor` before them all leaves the network there, to compare.

use phys::learned::Between;
use phys_gpu::GpuNetwork;

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|a| a == "processor") {
        args.remove(0);
        return phys::learned::run::run(args, None);
    }
    phys::learned::run::run(
        args,
        Some(&|s| {
            let card = GpuNetwork::new(&s.network).expect("a card");
            println!("the network on {}", card.name());
            Box::new(card) as Box<dyn Between>
        }),
    );
}
