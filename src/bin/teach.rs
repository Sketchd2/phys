//! Teaches the large network from solved boxes: the work is `phys::learned::teach::run`; see there.

fn main() {
    phys::learned::teach::run(std::env::args().skip(1).collect());
}
