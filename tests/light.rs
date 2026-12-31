//! How much light reaches a thing: its star's, by the distance, by how high it stands and through the air (`World::starlight`, `phys::air`).

use phys::chem::{Arrangement, Bond, Element, Mixture, Order, Phase};
use phys::engine::World;
use phys::ids::NodeIdx;
use phys::material::substances;
use phys::math::{v3, Quat, Vec3};
use phys::sampler::{MassSpectrum, Profile, SampleSpec};
use phys::state::{stefan_boltzmann, BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::*;

/// A rock at each of the distances from a star like the Sun, held there until it is as warm as it gets: the light it had and how warm it is. By nothing
/// but the star and the distance a small dark ball is as warm as `T sqrt(R / 2d)`: absorbed over its disc, radiated from all of it.
#[test]
fn a_rock_is_as_warm_as_its_star_and_its_distance_make_it() {
    const AU: f64 = 1.496e11;
    let (star_r, star_t) = (6.957e8, 5772.0);
    // Mercury's nearest, Mercury, Venus, the Earth, Jupiter; and one that all but touches.
    for au in [0.0056, 0.3075, 0.3871, 0.7233, 1.0, 5.203] {
        let matter = Matter::neutral(1.989e30, star_r, star_t, Composition::crustal());
        let spec = SampleSpec { count: 8, profile: Profile::Uniform, spectrum: MassSpectrum::Equal, kind: BodyKind::Grain, composition_scatter: 0.0, turbulent_fraction: 0.0 };
        let mut w = World::new(Tree::new(0x11647, matter, Tier::Stellar, spec), 20.0);
        w.pace_fixed(3600.0);
        let star = w.tree.root;
        w.tree.refine(star);
        let rock = w.tree.promote(star, 0, spec);
        // A small one, so that it is soon as warm as it gets.
        w.tree.nodes[rock.get()].matter = Matter::neutral(1.0e3, 1.0, 250.0, Composition::crustal());
        for _ in 0..500 {
            w.tree.nodes[star.get()].matter.temperature = star_t;
            w.tree.nodes[star.get()].matter.luminosity = stefan_boltzmann(star_r, star_t);
            let m = &mut w.tree.nodes[rock.get()].motion;
            (m.offset, m.velocity) = (v3(au * AU, 0.0, 0.0), phys::math::Vec3::ZERO);
            w.step_frame(50_000.0);
        }
        let light = w.environment_at(rock).light_flux;
        let want = 5.670374e-8 * star_t.powi(4) * (star_r / (au * AU)).powi(2);
        let (warm, should) = (w.tree.nodes[rock.get()].matter.temperature, star_t * (star_r / (2.0 * au * AU)).sqrt());
        println!("{au:7.4} AU: {light:12.1} W/m2 (by the star and the distance {want:12.1}), {warm:7.1} K ({should:7.1})");
        assert!((light / want - 1.0).abs() < 1e-3 && (warm / should - 1.0).abs() < 0.02);
    }
}

const EARTH: f64 = 5.972e24;
const RADIUS: f64 = 6.371e6;

/// A star like the Sun, an Earth an AU from it with a sea, with its air of nitrogen or without, and a rock on its ground so many degrees north.
fn an_earth(north: f64, air: bool) -> (World, NodeIdx, NodeIdx) {
    let matter = Matter::neutral(1.989e30, 6.957e8, 5772.0, Composition::primordial());
    let spec = SampleSpec::new(65, Profile::Uniform, MassSpectrum::Equal, BodyKind::Grain);
    let mut w = World::new(Tree::new(0x5157, matter, Tier::Stellar, spec), 20.0);
    let star = w.tree.root;
    w.tree.nodes[star.get()].matter.luminosity = stefan_boltzmann(6.957e8, 5772.0);
    w.tree.refine(star);
    let e = w.tree.promote(star, 0, spec);
    let silica = w.substances.intern(substances::silica_arrangement()).unwrap();
    let h2o = w.substances.intern(substances::water_arrangement()).unwrap();
    let n2 = w.substances.intern(Arrangement::molecule(vec![Element(7), Element(7)], vec![Bond::new(0, 1, Order::Triple)])).unwrap();
    let (water, gas) = (1.4e21, if air { 5.1e18 } else { 0.0 });
    let mut mix = Mixture::new();
    mix.add(silica, Phase::Solid, 1.0 - (water + gas) / EARTH);
    mix.add(h2o, Phase::Liquid, water / EARTH);
    if air {
        mix.add(n2, Phase::Gas, gas / EARTH);
    }
    let composition = mix.composition(&w.substances).0;
    w.tree.nodes[e.get()].matter = Matter::neutral(EARTH, RADIUS, 290.0, composition);
    w.tree.nodes[e.get()].motion.offset = v3(1.496e11, 0.0, 0.0);
    w.set_mixture(e, mix);
    assert!(w.assess_surface(e) && w.assess_ocean(e) && w.assess_atmosphere(e) == air);
    w.tree.refine(e);
    let rock = w.tree.promote(e, 0, spec);
    let base = w.ocean_of(e).expect("a sea").radius;
    let n = &mut w.tree.nodes[rock.get()];
    n.matter = Matter::neutral(1.0e3, 1.0, 290.0, Composition::crustal());
    n.motion.offset = v3(north.to_radians().cos(), 0.0, north.to_radians().sin()).scale(base);
    (w, e, rock)
}

/// The light on the rock at each hour of a day, the planet leaning so many degrees towards its star, W/m^2.
fn a_day(w: &mut World, e: NodeIdx, rock: NodeIdx, leaning: f64) -> Vec<f64> {
    let turned = |axis: Vec3, by: f64| Quat::from_rate(axis, by);
    (0..24).map(|hour| {
        // The star is towards -x of the planet: noon at twelve.
        let day = turned(v3(0.0, 0.0, 1.0), (hour as f64 / 24.0) * std::f64::consts::TAU);
        w.tree.nodes[e.get()].motion.orientation = turned(v3(0.0, 1.0, 0.0), -leaning.to_radians()).then(day);
        w.starlight(rock)
    }).collect()
}

/// Day and night, summer and winter come of where the star is and how the planet lies, and nothing else; and the air takes its part. Against what falls without air
/// by the sine of how high the star stands, and a real clear noon's 1,000 W/m^2 or so.
#[test]
fn a_planet_has_days_and_seasons_and_its_air_scatters() {
    const SUN: f64 = 1361.1;
    let (mut w, e, rock) = an_earth(0.0, false);
    let bare = a_day(&mut w, e, rock, 0.0);
    let (mut a, ea, ra) = an_earth(0.0, true);
    let day = a_day(&mut a, ea, ra, 0.0);
    for h in 0..24 {
        let high = -(h as f64 / 24.0 * std::f64::consts::TAU).cos();
        println!("{h:2}: {:7.1} bare ({:7.1}), {:7.1} under its air", bare[h], SUN * high.max(0.0), day[h]);
        assert!((bare[h] - SUN * high.max(0.0)).abs() < 1.5, "hour {h}");
        assert!(if high > 1e-9 { day[h] < bare[h] && day[h] > 0.5 * bare[h] } else { day[h] < 1e-6 });
    }
    // Noon, when there is something to reckon.
    a.tree.nodes[ea.get()].motion.orientation = Quat::from_rate(v3(0.0, 0.0, 1.0), std::f64::consts::PI);
    let clock = std::time::Instant::now();
    let sum: f64 = (0..10_000).map(|_| a.starlight(ra)).sum();
    println!("asked of one node: {:.2} us ({sum:.0})", clock.elapsed().as_secs_f64() * 1e2);
    // What the air sends back out of a high sun's light is a twentieth or so.
    assert!((0.90..0.97).contains(&(day[12] / bare[12])), "{}", day[12] / bare[12]);
    // Fifty degrees north with the pole leaning to the star, and away from it.
    let (mut n, en, rn) = an_earth(50.0, true);
    let [summer, winter] = [23.44, -23.44].map(|lean| a_day(&mut n, en, rn, lean));
    let [s, v] = [&summer, &winter].map(|d| (d.iter().cloned().fold(0.0, f64::max), d.iter().filter(|x| **x > 1e-6).count(), d.iter().sum::<f64>() / 24.0));
    println!("50 north, summer: {:.0} at noon, light {} hours of 24, {:.0} over the day; winter: {:.0}, {}, {:.0}", s.0, s.1, s.2, v.0, v.1, v.2);
    let noon = |lean: f64| SUN * (50.0f64 - lean).to_radians().cos();
    assert!(s.0 < noon(23.44) && s.0 > 0.85 * noon(23.44) && v.0 < noon(-23.44) && v.0 > 0.6 * noon(-23.44));
    assert!(s.1 >= 15 && v.1 <= 9 && s.2 > 4.0 * v.2);
    // And the planet itself keeps less of its star's light with air than without.
    w.tree.nodes[e.get()].motion.orientation = Quat::IDENTITY;
    let air = a.air_over(ea, 0.0).expect("air");
    println!("the whole of it keeps {:.3}; nothing stored for {:.1e} molecules/m2", air.kept(5772.0), air.unknown);
    assert!((0.88..0.97).contains(&air.kept(5772.0)) && air.unknown == 0.0);
}
