//! One law for a gas at every size (`docs/PLAY.md` Phase 6, item 21).

use phys::engine::{default_spec, World};
use phys::ids::NodeIdx;
use phys::sampler::{MassSpectrum, Profile};
use phys::state::{BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::{Tier, G, K_B};

/// A ball of gas drawn as `n` parcels and kept drawn, its solve due.
fn ball(m: Matter, tier: Tier, n: usize) -> (World, NodeIdx) {
    let mut spec = default_spec(tier);
    (spec.count, spec.kind, spec.profile, spec.spectrum) = (n, BodyKind::GasParcel, Profile::Uniform, MassSpectrum::Equal);
    let mut w = World::new(Tree::new(7, m, tier, spec), 20.0);
    let root = w.tree.root;
    w.tree.refine(root);
    w.tree.pin(root);
    w.experiment(Some(1e6));
    (w, root)
}

/// Its motion and its heat, J, and how far out half of it is, m.
fn look(w: &World, i: NodeIdx) -> (f64, f64, f64) {
    let b = &w.tree.nodes[i.get()].bodies;
    let mut out: Vec<f64> = b.iter().map(|b| b.pos.norm()).collect();
    out.sort_by(f64::total_cmp);
    (b.iter().map(|b| 0.5 * b.mass * b.vel.norm2()).sum(), b.iter().map(|b| b.internal_energy).sum(), out[out.len() / 2])
}

/// **A gas that its own weight holds together stands.** Half as much heat as binds it, which is
/// what a ball at rest has; twelve of its own times later it is there still. With the pull
/// alone, its heat drawn as motion, it was 3.2 times its size after eight.
#[test]
fn a_ball_of_gas_stands() {
    let (mass, r) = (1.0e27, 2.0e8);
    let held = G * mass * mass / r;
    let mut m = Matter::neutral(mass, r, 1.0, Composition::primordial());
    m.temperature = 0.3 * held / m.heat_capacity();
    (m.internal_energy, m.gravitational_binding) = (0.3 * held, -0.6 * held);
    for n in [8, 64, 200] {
        let (mut w, i) = ball(m, Tier::Planetary, n);
        let own = (r * r * r / (G * mass)).sqrt();
        w.pace_fixed(own / 20.0);
        // The pull at the reach the parcels press at, which is what the solver softens by.
        let reach = 1.2 * r / (n as f64).cbrt();
        let all = |w: &World| {
            let b = &w.tree.nodes[i.get()].bodies;
            let pull: f64 = (0..n).flat_map(|k| (0..k).map(move |j| (k, j))).map(|(k, j)| -G * b[k].mass * b[j].mass / ((b[k].pos - b[j].pos).norm2() + reach * reach).sqrt()).sum();
            let (motion, heat, _) = look(w, i);
            (motion + heat + pull) / held
        };
        let (begun, from) = (all(&w), look(&w, i).2);
        assert!(look(&w, i).0 < 1e-9 * held, "its heat is heat and not motion");
        let (mut least, mut most) = (f64::INFINITY, 0.0f64);
        for f in 0..240 {
            w.step_frame(1e6);
            if f >= 120 {
                let half = look(&w, i).2 / from;
                (least, most) = (least.min(half), most.max(half));
            }
        }
        let (motion, heat, _) = look(&w, i);
        println!("  {n:>4} parcels: half of it within {least:.2} to {most:.2} of where it was; energy {begun:.4} and then {:.4}; {:.3} of it in motion", all(&w), motion / heat);
        assert!(least > 0.55 && most < 1.15, "it went to {least} or {most} of its size");
        assert!((all(&w) - begun).abs() < 0.01 * begun.abs(), "it made {} of its energy", all(&w) / begun - 1.0);
        // Eight lumps swing past one another for a while, their friction being theirs alone; as many as
        // sixty rub it away in a few swings.
        assert!(motion < if n < 60 { 0.3 } else { 0.05 } * heat, "it does not come to rest");
    }
}

/// **The size of the node it is in is nothing to a gas.** One gas let go in a ball of five
/// kilometres and one of fifteen, which are solved in two different tiers, spreads three times
/// as far in three times as long; and what it gains in motion it has given in heat.
#[test]
fn a_small_ball_and_a_large_one_go_alike() {
    let mut went = Vec::new();
    for r in [5.0e3f64, 1.5e4] {
        let mut m = Matter::neutral(1.2e-3 * 4.0 / 3.0 * std::f64::consts::PI * r.powi(3), r, 290.0, Composition::primordial());
        m.internal_energy = m.thermal_energy();
        let tier = Tier::containing(r);
        let (mut w, i) = ball(m, tier, 100);
        let sound = (K_B * 290.0 / m.composition.mean_molecular_mass(290.0)).sqrt();
        w.pace_fixed(0.02 * r / sound);
        let (still, heat, from) = look(&w, i);
        assert!(still < 1e-9 * heat);
        assert!((heat / m.thermal_energy() - 1.0).abs() < 1e-3, "all its heat is in its parcels");
        for _ in 0..50 {
            w.step_frame(1e6);
        }
        let (motion, left, half) = look(&w, i);
        println!("  {r:.0} m, {tier:?}: spread to {:.4}, {:.4} of its heat gone to motion, {:+.1e} of it made", half / from, motion / heat, (motion + left) / heat - 1.0);
        assert!(((motion + left) / heat - 1.0).abs() < 2e-3, "{} made", (motion + left) / heat - 1.0);
        assert!(motion > 0.1 * heat && half > 1.2 * from, "it was let go");
        went.push((tier, half / from, motion / heat));
    }
    assert_ne!(went[0].0, went[1].0, "the two are to be solved in two tiers");
    assert!((went[0].1 / went[1].1 - 1.0).abs() < 0.02, "{went:?}");
    assert!((went[0].2 / went[1].2 - 1.0).abs() < 0.03, "{went:?}");
}
