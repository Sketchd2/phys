//! Liquids and gases on a stored energy surface: the work is `phys::learned::run::run`; see there.

fn main() {
    phys::learned::run::run(std::env::args().skip(1).collect(), None);
}
