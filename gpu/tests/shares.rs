//! The shares of space moving with the atoms, on the card against the processor's: points
//! near atoms, between them, far out and in other cells, in a crowded cell, in a sparse
//! one, round a single atom, and round a drop in a cell otherwise empty, out where the
//! lists do not reach.

use phys::electrons::gradient::Moved;
use phys::electrons::linear::periodic::Cell;
use phys::electrons::linear::shares::{set_share_engine, Lists, Partition, ShareEngine};
use phys_gpu::GpuForces;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// The card, saying how many points it took: one that left out everything would pass.
struct Counted(phys_gpu::GpuShares, Arc<AtomicUsize>);

impl ShareEngine for Counted {
    fn moved(&self, lists: &Lists, of: &[Moved]) -> Option<(Vec<[f64; 3]>, Vec<u32>)> {
        let made = self.0.moved(lists, of)?;
        self.1.store(of.len() - made.1.len(), Ordering::SeqCst);
        Some(made)
    }

    fn name(&self) -> &str {
        self.0.name()
    }
}

#[test]
fn the_cards_shares_move_as_the_processors() {
    let gpu = GpuForces::with(false, None).unwrap_or_else(|e| panic!("this test needs a GPU with double precision: {e}"));
    let took = Arc::new(AtomicUsize::new(0));
    let card: Arc<dyn ShareEngine> = Arc::new(Counted(gpu.shares(), took.clone()));
    let mut seed = 77u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    // Points enough for more than one dispatch in the first.
    for (lengths, na, points, least, within, far) in [
        ([9.0, 11.0, 10.0], 18, 150_000, 0.99, 1.0, 12.0),
        ([17.0, 14.0, 21.0], 3, 20_000, 0.99, 1.0, 12.0),
        ([8.0, 8.0, 8.0], 1, 5_000, 0.99, 1.0, 12.0),
        ([40.0, 40.0, 40.0], 60, 3_000, 0.5, 0.25, 35.0),
    ] {
        let cell = Cell::of(lengths);
        let mut atoms: Vec<[f64; 3]> = Vec::new();
        while atoms.len() < na {
            let x: [f64; 3] = std::array::from_fn(|e| next() * lengths[e] * within);
            if atoms.iter().all(|y| cell.images_within(std::array::from_fn(|e| y[e] - x[e]), 1.7).is_empty()) {
                atoms.push(x);
            }
        }
        let of: Vec<Moved> = (0..points).map(|_| {
            let owner = ((next() * na as f64) as usize).min(na - 1);
            let r = 0.1 + far * next().powi(4);
            let d: [f64; 3] = std::array::from_fn(|_| next() - 0.5);
            let n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            Moved { owner, at: std::array::from_fn(|e| atoms[owner][e] + r * d[e] / n), weight: next() - 0.3 }
        }).collect();
        let shares = Partition::new(&cell, &atoms);
        set_share_engine(None);
        let here = shares.moved(&of);
        set_share_engine(Some(card.clone()));
        let there = shares.moved(&of);
        set_share_engine(None);
        let largest = here.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
        let off = here.iter().flatten().zip(there.iter().flatten()).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
        let took = took.load(Ordering::SeqCst);
        println!("  {na} atoms, {points} points, {took} by the card: off by {off:.1e} of {largest:.1e}");
        assert!(took as f64 > least * points as f64, "the card took {took} of {points}");
        // An only atom's images all move together, and nothing does.
        assert!(na == 1 || largest > 1.0);
        assert!(off < 1e-11 * largest.max(1.0), "{na} atoms: {off:.1e} of {largest:.1e}");
    }
}
