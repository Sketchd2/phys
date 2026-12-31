//! How much light reaches a thing: its star's, by the distance.

use phys::engine::World;
use phys::math::v3;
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
