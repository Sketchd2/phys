//! Brings crystals to rest on a stored surface: the work is `phys::learned::crystal::run`; see there.

fn main() {
    phys::learned::crystal::run(std::env::args().skip(1).collect());
}
