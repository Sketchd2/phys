//! Reads properties off runs on a stored surface: the work is `phys::learned::free::run`; see there.

fn main() {
    phys::learned::free::run(std::env::args().skip(1).collect());
}
