//! The small network on the card is the one on the processor, to what single precision holds.

use phys::learned::{CUBE, SQUARE, Arrangement, Between, Surface};
use phys::rng::{Purpose, Stream};
use phys_gpu::GpuNetwork;

#[test]
fn the_cards_network_is_the_processors() {
    let s = Surface::read(include_str!("../../tests/data/small.surface")).expect("the surface");
    let card = match GpuNetwork::new(&s.network) {
        Ok(c) => c,
        Err(e) => panic!("{e}"),
    };
    println!("{}", card.name());
    let mut r = Stream::at(5, 1, 0, Purpose::Positions);
    // Boxes of different sizes and crowding at once, one with atoms outside it; the last too crowded for the room there is at first.
    let boxes: Vec<Arrangement> = [(3, 10.0), (8, 12.0), (1, 9.0), (27, 17.0), (27, 11.0)]
        .iter()
        .map(|&(n, edge)| {
            let at = (0..n).flat_map(|_| {
                let c: [f64; 3] = std::array::from_fn(|_| r.range(-0.3, 1.2) * edge);
                s.own.shape.iter().map(|x| std::array::from_fn(|i| c[i] + x[i] + 0.1 * r.normal())).collect::<Vec<[f64; 3]>>()
            });
            Arrangement { lean: SQUARE, sides: CUBE, edge, kinds: s.kinds(n), at: at.collect() }
        })
        .collect();
    // And one that is no cube.
    let long = Arrangement { sides: phys::learned::sides([13.0, 9.5, 16.0]).1, edge: phys::learned::sides([13.0, 9.5, 16.0]).0, ..boxes[1].clone() };
    let boxes = [boxes, vec![long]].concat();
    let (here, there) = (s.network.answers(&boxes), card.answers(&boxes));
    for ((b, h), t) in boxes.iter().zip(&here).zip(&there) {
        let size = h.forces.iter().flatten().map(|f| f * f).sum::<f64>().sqrt() / (b.at.len() as f64).sqrt();
        let off = h.forces.iter().flatten().zip(t.forces.iter().flatten()).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        println!("{} atoms in {}: energy {:.6} off {:.1e}, forces {size:.2e} off {off:.1e}, stretch {:.4} off {:.1e}", b.at.len(), b.edge, h.energy, t.energy - h.energy, h.stretch, t.stretch - h.stretch);
        assert!((t.energy - h.energy).abs() < 1e-6 * b.at.len() as f64);
        assert!(off < 1e-5 * size.max(1.0));
        assert!((t.stretch - h.stretch).abs() < 1e-5 * b.at.len() as f64 * size.max(1.0));
    }
}
