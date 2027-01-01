//! What makes a kind of plant, what makes one of them, and its leaves. `docs/PLAY.md`, Phase 6, item 22.

use phys::dna::{Leaf, TREE};
use phys::engine::{default_spec, galaxy, World};
use phys::ids::NodeIdx;
use phys::math::v3;
use phys::morph::{Environment, Morphology, Program};
use phys::solvers::structure::weather;
use phys::state::{Body, BodyKind, Composition, Matter};
use phys::units::{Tier, YEAR};

fn grown(seed: u64, kg: f64) -> Morphology {
    let mut m = Morphology::new(Program::Tree, 1, 2, 0);
    m.seed = seed;
    m.built = kg;
    m.regenerate(&Environment::default(), &Program::Tree.material());
    m
}

/// Its kind, one value of its own and what it stands in are the whole of a plant: the same three the same tree, wherever
/// it is, and another value another tree within what its kind allows.
#[test]
fn a_plant_is_its_dna_and_one_value() {
    let places = |m: &Morphology| m.render(500).tip;
    let mut elsewhere = Morphology::new(Program::Tree, 77, 99, 3);
    elsewhere.seed = 42;
    elsewhere.built = 900.0;
    elsewhere.regenerate(&Environment::default(), &Program::Tree.material());
    assert_eq!(places(&grown(42, 900.0)), places(&elsewhere));
    let mut tall = Vec::new();
    for seed in 0..200 {
        let m = grown(seed, 900.0);
        let d = m.draws();
        let (lean, spread) = (TREE.lean.of(&d), TREE.spread.of(&d));
        assert!((TREE.lean.from..=TREE.lean.to).contains(&lean) && (TREE.spread.from..=TREE.spread.to).contains(&spread));
        tall.push(m.height());
    }
    tall.sort_by(f64::total_cmp);
    println!("  200 trees of 900 kg are {:.1} to {:.1} m high", tall[0], tall[199]);
    assert!(tall[199] / tall[0] > 1.4 && tall.windows(2).all(|t| t[0] != t[1]));
    // And it answers what it stands in: in water it closes up.
    let mut wet = grown(42, 900.0);
    wet.regenerate(&Environment { fluid_density: 1025.0, ..Environment::default() }, &Program::Tree.material());
    assert_ne!(places(&wet), places(&grown(42, 900.0)));
}

fn leaves(m: &Morphology, budget: usize, most: usize) -> Vec<(u32, Vec<Leaf>)> {
    let sk = m.render(budget);
    let f = m.foliage(sk.whole).unwrap();
    (0..sk.len()).map(|k| (sk.site[k], f.on([(sk.site[k], sk.base[k], sk.tip[k])].into_iter(), most))).filter(|(_, l)| !l.is_empty()).collect()
}

fn area(l: &[(u32, Vec<Leaf>)]) -> f64 {
    l.iter().flat_map(|l| &l.1).map(|l| (l.tip - l.base).norm() * l.half).sum()
}

/// Leaves stand on the outermost shoots at every age, and what bore them is bare when it bears shoots.
#[test]
fn leaves_are_on_the_outermost_shoots_as_it_grows() {
    let (young, older) = (grown(7, 1e-3), grown(7, 1e-1));
    let (a, b) = (leaves(&young, 4000, 100_000), leaves(&older, 4000, 100_000));
    assert!(a.len() > 5 && b.len() > 5 * a.len(), "{} shoots with leaves, then {}", a.len(), b.len());
    let still = a.iter().filter(|(s, _)| b.iter().any(|(t, _)| s == t)).count();
    assert_eq!(still, 0, "{still} shoots with others on them have their leaves yet");
    for (_, l) in &b {
        assert_eq!(l.len(), TREE.leaves.unwrap().each as usize);
    }
    assert!(Program::Coral.dna().leaves.is_none());
}

/// Drawn with fewer leaves, or with fewer of its shoots, it has as much leaf as it had.
#[test]
fn fewer_leaves_are_larger() {
    let m = grown(7, 900.0);
    let all = area(&leaves(&m, 200_000, 10_000_000));
    for (budget, most) in [(200_000, 5_000), (3_400, 10_000), (364, 1_000), (364, 100_000)] {
        let l = leaves(&m, budget, most);
        let a = area(&l);
        println!("  {budget} shoots and {most} leaves at the most: {} leaves, {:.3} of the area", l.iter().map(|l| l.1.len()).sum::<usize>(), a / all);
        // Leaves are no longer than their shoots, and those of the shoots drawn for others are longer.
        assert!((0.9..1.5).contains(&(a / all)), "{a} of {all} m2");
    }
}

/// A limb takes its leaves with it, and no other's; they are on it as it falls, where it lies, and when the world has been saved.
#[test]
fn leaves_go_with_their_limb() {
    let mut w = World::new(galaxy(0x5EED, 1e9), 20.0);
    let root = w.tree.root;
    w.tree.refine(root);
    let planet = w.tree.promote(root, 7, default_spec(Tier::Planetary));
    let r = 6.371e6;
    let n = &mut w.tree.nodes[planet.get()];
    n.matter = Matter::neutral(5.972e24, r, 290.0, Composition::crustal());
    (n.spec.count, n.spec.kind) = (8, BodyKind::Grain);
    w.tree.refine(planet);
    let plot = Body { pos: v3(0.0, 0.0, r), mass: 6e3, radius: 6.0, temperature: 291.0, composition: Composition::organic(), kind: BodyKind::GasParcel, ..Body::default() };
    let t: NodeIdx = w.tree.place(planet, plot, default_spec(Tier::Continuum));
    w.tree.nodes[t.get()].matter = Matter::neutral(6e3, 6.0, 291.0, Composition::organic());
    w.tree.nodes[t.get()].spec.count = 900;
    w.plant(t, Program::Tree, Some(Environment::default()));
    for _ in 0..40 {
        w.grow_node(t, YEAR);
    }
    let most = 5_000;
    w.tree.refine(t);
    let had = w.leaves(t, most, None).len();
    let gale = [weather::wind(95.0, v3(1.0, 0.0, 0.0))];
    let out = w.damage(t, &gale);
    assert!(out.detached_pieces > 0);
    w.tree.refine(t);
    let left = w.leaves(t, most, None).len();
    let falling: usize = w.leaves_falling(most).iter().map(|l| l.1.len()).sum();
    println!("  {had} leaves; {left} left and {falling} falling with {} pieces", out.detached_pieces);
    assert!(falling > 0 && left < had);
    assert_eq!(left + falling, had);
    while !w.falling().is_empty() {
        w.drop_fragments(1.0 / 60.0);
    }
    w.tree.refine(t);
    let lying = |w: &World| -> usize {
        w.lying(planet)
            .iter()
            .map(|n| {
                let m = w.tree.nodes[n.get()].morphology.as_ref().unwrap();
                let parts = &m.assembly().unwrap().parts;
                m.shed.map_or(0, |f| f.on(parts.iter().map(|p| (p.slot, p.pos, p.pos + p.orientation.rotate(v3(0.0, 0.0, p.half.z)))), most).len())
            })
            .sum()
    };
    let down = lying(&w);
    assert_eq!(w.leaves(t, most, None).len() + down, had, "leaves were lost in the fall");
    let back = World::from_snapshot(phys::persist::decode(&phys::persist::encode(w.view())).unwrap(), 20.0);
    assert_eq!(lying(&back), down, "and in the save");
}
