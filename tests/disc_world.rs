//! A star's disc in a world: rings as nodes, beside the star and its planets.

use phys::disc::{Grains, Ring, Sector};
use phys::engine::World;
use phys::ids::NodeIdx;
use phys::math::{v3, Vec3};
use phys::sampler::{MassSpectrum, Profile, SampleSpec};
use phys::state::{Body, BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::{Tier, G};

const SUN: f64 = 1.989e30;
const AU: f64 = 1.496e11;
const DAY: f64 = 86_400.0;
const H2: f64 = 2.34 * 1.6605e-27;

/// A star that is one node, `n` rings from 0.1 to 30 AU, and an Earth at 1 AU.
fn world(n: usize, gas: f64, frame: f64) -> (World, NodeIdx, NodeIdx, Vec<NodeIdx>) {
    let spec = SampleSpec { count: 1, profile: Profile::Uniform, spectrum: MassSpectrum::Equal, kind: BodyKind::Grain, composition_scatter: 0.0, turbulent_fraction: 0.0 };
    let tree = Tree::new(7, Matter::neutral(SUN, 6.957e8, 5772.0, Composition::solar()), Tier::Stellar, spec);
    let mut w = World::new(tree, 20.0);
    w.pace_fixed(frame);
    let s = w.tree.root;
    w.tree.refine(s);
    let star = w.tree.promote(s, 0, spec);
    let m = 5.97e24;
    let e = w.tree.place(s, Body { pos: v3(AU, 0.0, 0.0), vel: v3(0.0, (G * (SUN + m) / AU).sqrt(), 0.0), mass: m, radius: 6.37e6, temperature: 280.0, composition: Composition::crustal(), ..Default::default() }, spec);
    let q = 300f64.powf(1.0 / n as f64);
    let rings = (0..n).map(|k| {
        let (a, b) = (0.1 * AU * q.powi(k as i32), 0.1 * AU * q.powi(k as i32 + 1));
        let r = Sector::ring(a, b).at() / AU;
        let gas = gas / r;
        let grains = [1e-6, 1e-3, 1e-2].map(|size| Grains { size, density: 1600.0, mass: 0.003 * gas, inward: 0.0, around: 0.0 }).to_vec();
        Ring { place: Sector::ring(a, b), gas, temperature: 138.0 * r.powf(-3.0 / 7.0), molecule: H2, width: 2.7e-10, inward: 0.0, around: 0.0, grains }
    }).collect();
    let rings = w.lay_disc(s, rings, v3(0.0, 0.0, 1.0), Composition::solar());
    assert_eq!(rings.len(), n);
    (w, star, e, rings)
}

fn grains(w: &World, rings: &[NodeIdx]) -> f64 {
    rings.iter().map(|c| { let r = &w.tree.nodes[c.get()].disc.as_ref().unwrap().ring; r.grains.iter().map(|g| g.mass).sum::<f64>() * r.place.area() }).sum()
}

#[test]
fn a_disc_goes_with_its_star_and_the_books_hold() {
    let (mut w, star, e, rings) = world(40, 17_000.0, 100.0 * DAY);
    let (was, dust, sun) = (w.tree.total_conserved(), grains(&w, &rings), w.tree.nodes[star.get()].matter.mass);
    for _ in 0..400 {
        w.step_frame(50_000.0);
    }
    let now = w.tree.total_conserved();
    let fell = w.tree.nodes[star.get()].matter.mass - sun;
    let turn = was.angular_momentum.norm();
    let (dl, dp) = ((now.angular_momentum - was.angular_momentum).norm() / turn, (now.momentum - was.momentum).norm() / (5.97e24 * 29_780.0));
    let db = now.baryon / was.baryon - 1.0;
    println!("{:.0} years: {:.2e} kg in the star, {:.3e} of the grains; turning {dl:.1e}, momentum {dp:.1e} of the Earth's, baryons {db:.1e}", w.time / 3.15576e7, fell, fell / dust);
    assert!(fell > 0.0 && ((dust - grains(&w, &rings)) / fell - 1.0).abs() < 1e-3);
    // (Its momentum is the relativistic one, 5e-9 more than mass by speed at 30 km/s, and the star's is not.)
    assert!(dl < 1e-13 && dp < 1e-8 && db.abs() < 1e-13);
    for c in &rings {
        assert!(w.tree.nodes[c.get()].alive);
        let apart = (w.tree.nodes[c.get()].motion.offset - w.tree.nodes[star.get()].motion.offset).norm();
        assert!(apart < 1.0, "{apart} m off its star");
    }
    let r = (w.tree.nodes[e.get()].motion.offset - w.tree.nodes[star.get()].motion.offset).norm() / AU;
    println!("the Earth at {r:.4} AU");
    assert!((r - 1.0).abs() < 0.05);
}

/// Gas inside the orbit pulls as if at the star, and what is outside it does not: the year is
/// shorter by what lies within.
#[test]
fn a_planet_feels_the_gas_within_its_orbit() {
    let round = |gas: f64| {
        let (mut w, star, e, rings) = world(80, gas, 5.0 * DAY);
        let within: f64 = rings.iter().map(|c| { let r = &w.tree.nodes[c.get()].disc.as_ref().unwrap().ring; let p = r.place; r.weight() * ((AU * AU - p.inner * p.inner) / (p.outer * p.outer - p.inner * p.inner)).clamp(0.0, 1.0) }).sum();
        // On a round orbit of what it feels.
        let v = (G * (SUN + within) / AU).sqrt();
        w.tree.nodes[e.get()].motion.velocity = v3(0.0, v, 0.0);
        let (mut far, mut near) = (0.0f64, f64::INFINITY);
        let mut from: Vec3 = v3(AU, 0.0, 0.0);
        let (mut swept, mut n) = (0.0, 0);
        while n < 200 {
            w.step_frame(50_000.0);
            let r = w.tree.nodes[e.get()].motion.offset - w.tree.nodes[star.get()].motion.offset;
            swept += from.cross(r).z.atan2(from.dot(r));
            (far, near) = (far.max(r.norm()), near.min(r.norm()));
            from = r;
            n += 1;
        }
        println!("{:.2e} suns within: {:.5} to {:.5} AU, turned {:.6} of what it should", within / SUN, near / AU, far / AU, swept * AU / (v * w.time));
        assert!(near > 0.999 * AU && far < 1.001 * AU);
        assert!((swept * AU / (v * w.time) - 1.0).abs() < 1e-3);
        within / SUN
    };
    assert!(round(1e6) > 0.05 && round(0.0) == 0.0);
}

/// Saved in the middle and gone on with, it comes to the same to the last bit.
#[test]
fn a_disc_is_kept_by_a_save() {
    let (mut w, _, _, rings) = world(12, 17_000.0, 100.0 * DAY);
    (0..20).for_each(|_| { w.step_frame(50_000.0); });
    let mut b = World::from_snapshot(phys::persist::decode(&phys::persist::encode(w.view())).unwrap(), 20.0);
    b.pace_fixed(100.0 * DAY);
    for c in &rings {
        assert_eq!(w.tree.nodes[c.get()].disc, b.tree.nodes[c.get()].disc);
    }
    for x in [&mut w, &mut b] { (0..20).for_each(|_| { x.step_frame(50_000.0); }); }
    for c in &rings {
        assert_eq!(w.tree.nodes[c.get()].disc, b.tree.nodes[c.get()].disc);
        assert_eq!(w.tree.nodes[c.get()].matter.mass, b.tree.nodes[c.get()].matter.mass);
    }
}

/// A planet beside its star in a system is lit by it, by the distance.
#[test]
fn a_star_lights_what_goes_round_beside_it() {
    let (mut w, star, e, _) = world(12, 17_000.0, DAY);
    let shines = w.tree.nodes[star.get()].matter.luminosity;
    w.tree.nodes[w.tree.root.get()].matter.luminosity = 0.0;
    let light = w.environment_at(e).light_flux;
    let apart = (w.tree.nodes[e.get()].motion.offset - w.tree.nodes[star.get()].motion.offset).norm();
    println!("{light:.1} W/m2 at 1 AU of a star of {shines:.3e} W");
    assert!((light / (shines / (4.0 * std::f64::consts::PI * apart * apart)) - 1.0).abs() < 1e-9);
}

/// What a client is sent of it is what it is.
#[test]
fn a_disc_is_told_to_who_looks() {
    let (w, star, _, rings) = world(12, 17_000.0, DAY);
    let ring = &w.tree.nodes[rings[5].get()].disc.as_ref().unwrap().ring;
    let sent = w.render(&phys::view::ViewRequest { placed: true, ..phys::view::ViewRequest::within(w.tree.root, [0.0, 0.0, 40.0 * AU], 100.0 * AU) });
    let d = sent.nodes.iter().filter_map(|n| match &n.described { Some(phys::view::Described::Disc(d)) => Some(d), _ => None }).collect::<Vec<_>>();
    assert_eq!(d.len(), 12);
    let d = d.iter().find(|d| d.inner == ring.place.inner).unwrap();
    assert_eq!((d.gas, d.thickness, d.grains.len(), d.span), (ring.gas, ring.thickness(w.tree.nodes[star.get()].matter.mass), 3, std::f64::consts::TAU));
}
