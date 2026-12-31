//! What a tree costs to keep, and whether that is enough to have it back.
//!
//! For the first video. The page (`viewer/index.html`) shows the size of the tree's developmental state in memory, which
//! is not what is written down and leaves out what the node round it holds. This saves the world the tree stands in,
//! throws the world away, reads the save, draws the tree again and compares every piece of it bit for bit.
//!
//!     cargo run --release --example tree_bytes [DIR]
//!
//! With DIR, what the tree adds to the save is written there too, so that a film can show the bytes themselves.

use phys::engine::{default_spec, galaxy, World};
use phys::ids::NodeIdx;
use phys::math::v3;
use phys::morph::{Environment, Program};
use phys::persist::{decode, encode};
use phys::solvers::structure::weather;
use phys::state::{Body, BodyKind, Composition, Matter};
use phys::units::{Tier, YEAR};

const RADIUS: f64 = 6.371e6;

fn an_earth() -> (World, NodeIdx) {
    let mut w = World::new(galaxy(0x5EED_5EED, 1e9), 20.0);
    let root = w.tree.root;
    w.tree.refine(root);
    let planet = w.tree.promote(root, 7, default_spec(Tier::Planetary));
    let n = &mut w.tree.nodes[planet.get()];
    n.matter = Matter::neutral(5.972e24, RADIUS, 290.0, Composition::crustal());
    n.spec.count = 8;
    n.spec.kind = BodyKind::Grain;
    w.tree.refine(planet);
    (w, planet)
}

fn bits(b: &[Body]) -> Vec<u64> {
    b.iter()
        .flat_map(|b| {
            [b.pos.x, b.pos.y, b.pos.z, b.mass, b.radius, b.orientation.w, b.orientation.v.x, b.orientation.v.y, b.orientation.v.z]
        })
        .map(f64::to_bits)
        .collect()
}

fn kept(name: &str, w: &mut World, tree: NodeIdx, without: &[u8]) {
    let drawn = bits(w.tree.refine(tree));
    let pieces = w.tree.nodes[tree.get()].bodies.len();
    let detail = pieces * std::mem::size_of::<Body>();
    let state = w.tree.nodes[tree.get()].morphology.as_ref().unwrap().state_bytes();
    w.tree.coarsen(tree);
    let gone = w.tree.nodes[tree.get()].bodies.len();
    let bytes = encode(w.view());
    if let Some(dir) = std::env::args().nth(1) {
        // The two saves are the same before the tree and after it, but for counts; what lies between is the tree.
        let end = bytes.iter().rev().zip(without.iter().rev()).take_while(|(a, b)| a == b).count();
        let from = bytes.len() - end - (bytes.len() - without.len());
        let differ = bytes[..from].iter().zip(without).filter(|(a, b)| a != b).count();
        let first = bytes.iter().zip(without).position(|(a, b)| a != b).unwrap();
        let spots = bytes[..from].iter().zip(without).enumerate().filter(|(_, (a, b))| a != b).map(|(k, _)| k).collect::<Vec<_>>();
        println!("  the saves first differ at {first}; before {from} they differ at {:?} .. {:?}; the same for the last {end}", &spots[..spots.len().min(12)], &spots[spots.len().saturating_sub(4)..]);
        println!("  the tree is the {} bytes from {from}; {differ} bytes before it differ too", bytes.len() - without.len());
        std::fs::write(format!("{dir}/{}.bin", name.replace(' ', "-")), &bytes[from..bytes.len() - end]).unwrap();
    }
    let mut back = World::from_snapshot(decode(&bytes).expect("the save reads back"), 20.0);
    assert!(back.tree.nodes[tree.get()].bodies.is_empty(), "the save held the pieces themselves");
    let again = bits(back.tree.refine(tree));
    let height = back.tree.nodes[tree.get()].morphology.as_ref().unwrap().height();
    println!(
        "{name}: {height:.3} m, {pieces} pieces, {detail} bytes drawn, {gone} pieces after coarsening; \
         state in memory {state}; save {} bytes, of which the tree {}; read back and drawn again: {}",
        bytes.len(),
        bytes.len() - without.len(),
        if again == drawn { "identical, bit for bit" } else { "DIFFERENT" }
    );
    if again != drawn {
        let far = again.iter().zip(&drawn).map(|(a, b)| (f64::from_bits(*a) - f64::from_bits(*b)).abs()).fold(0.0, f64::max);
        let which = ["x", "y", "z", "mass", "radius", "turn w", "turn x", "turn y", "turn z"];
        let mut worst = [0.0f64; 9];
        for (k, (a, b)) in again.iter().zip(&drawn).enumerate() {
            worst[k % 9] = worst[k % 9].max((f64::from_bits(*a) - f64::from_bits(*b)).abs());
        }
        println!("  worst difference in any number {far:.3e}; {} numbers against {}", again.len(), drawn.len());
        println!("  by kind: {:?}", which.iter().zip(worst).map(|(n, v)| format!("{n} {v:.2e}")).collect::<Vec<_>>());
    }
    let clock = std::time::Instant::now();
    w.tree.refine(tree);
    let drawing = clock.elapsed();
    let clock = std::time::Instant::now();
    w.tree.coarsen(tree);
    println!("  drawn in {drawing:.1?}, let go in {:.1?}; the node is a ball of {:.2} m", clock.elapsed(), w.tree.nodes[tree.get()].matter.radius);
    let here = bits(w.tree.refine(tree));
    println!("  drawn again in the running world: {}", if here == drawn { "identical" } else { "DIFFERENT" });
}

fn main() {
    let (mut w, planet) = an_earth();
    let without = encode(w.view());
    // As the page does it: `plot` in src/wasm.rs.
    let of = Composition::organic();
    let plot = Body { pos: v3(0.0, 0.0, RADIUS), mass: 60000.0, radius: 6.0, temperature: 291.0, composition: of, kind: BodyKind::GasParcel, ..Body::default() };
    let tree = w.tree.place(planet, plot, default_spec(Tier::Continuum));
    let n = &mut w.tree.nodes[tree.get()];
    n.matter = Matter::neutral(60000.0, 6.0, 291.0, of);
    n.spec.count = 4000;
    w.plant(tree, Program::Tree, Some(Environment::default()));
    // The film's tree: 0.1 of a year a picture, and as many pictures.
    for _ in 0..299 {
        w.grow_node(tree, 0.1 * YEAR);
    }
    println!("gravity {:.3} m/s2", w.tree.gravity_at(tree).norm());
    kept("grown", &mut w, tree, &without);
    kept("grown, forgotten once already", &mut w, tree, &without);
    for k in 1..=3 {
        w.tree.refine(tree);
        let entry = (w.tree.nodes[tree.get()].topology.as_ref().unwrap().joints.iter().filter(|j| j.radius > 0.0).count() as f64 * 0.45) as u32;
        let out = w.damage(tree, &[weather::lightning(2.0e9, entry)]);
        println!("  broke {} joints", out.broken_joints);
        println!("  in the air {}", w.falling().len());
        for _ in 0..1200 {
            if w.falling().is_empty() {
                break;
            }
            w.drop_fragments_in(1.0 / 60.0, &[]);
        }
        println!("  lying: {} limbs", w.lying(planet).len());
        kept(&format!("struck {k}"), &mut w, tree, &without);
    }
}
