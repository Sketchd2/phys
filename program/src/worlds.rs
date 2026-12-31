//! Worlds this program can open for itself.
//!
//! Each runs on a thread of its own and reaches the viewer the way a test does,
//! over the same line and through the same encoding. They are matter and
//! nothing else: the shelf of `phys::scenario`, and one with an Earth in it.

use phys::disc::{Grains, Ring, Sector};
use phys::chem::{Arrangement, Bond, Element, Mixture, Order, Phase};
use phys::engine::World;
use phys::material::substances;
use phys::math::{v3, Vec3};
use phys::sampler::{MassSpectrum, Profile, SampleSpec};
use phys::scenario;
use phys::state::{BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::{Tier, AU, G, M_SUN, R_SUN};

/// A world by name.
pub struct Offer {
    pub name: &'static str,
    pub blurb: &'static str,
    build: fn(u64) -> World,
}

/// What a frame may cost, microseconds: twenty a second.
const BUDGET: f64 = 50_000.0;

fn on_the_shelf<const K: usize>(seed: u64) -> World {
    World::new(scenario::ALL[K].build(seed), 20.0)
}

pub const ALL: &[Offer] = &[
    Offer { name: "earth", blurb: "an Earth with its ground, sea and air, its moon and its sun", build: earth },
    Offer { name: "young", blurb: "a young sun and the disc of gas and dust round it", build: young },
    Offer { name: "galaxy", blurb: scenario::ALL[0].blurb, build: on_the_shelf::<0> },
    Offer { name: "cloud", blurb: scenario::ALL[1].blurb, build: on_the_shelf::<1> },
    Offer { name: "sun", blurb: scenario::ALL[2].blurb, build: on_the_shelf::<2> },
];

pub fn named(name: &str) -> Option<&'static Offer> {
    ALL.iter().find(|o| o.name == name)
}

impl Offer {
    /// Open it on a thread, and have it reach the viewer at `address`. It runs
    /// until nobody is looking.
    pub fn open(&'static self, address: String, seed: u64) -> std::io::Result<()> {
        std::thread::Builder::new()
            .name(self.name.into())
            .stack_size(16 << 20)
            .spawn(move || {
                let mut w = (self.build)(seed);
                if let Err(e) = w.open_to(&address, self.name, true) {
                    eprintln!("{}: no viewer at {address}: {e}", self.name);
                    return;
                }
                while w.is_watched() {
                    w.step_frame(BUDGET);
                }
            })
            .map(|_| ())
    }

    /// Keep it for whoever comes to a door, on this thread and for good. It
    /// stands still while nobody is looking, and the next to come finds it as it
    /// was left.
    pub fn keep(&self, door: &crate::door::Door, seed: u64) -> ! {
        let mut w = (self.build)(seed);
        loop {
            door.wait_for_a_viewer();
            if let Err(e) = w.open_to(&door.inside.to_string(), self.name, true) {
                eprintln!("{}: {e}", self.name);
                std::thread::sleep(std::time::Duration::from_secs(1));
            }
            while w.is_watched() {
                w.step_frame(BUDGET);
            }
        }
    }
}

const EARTH: f64 = 5.97e24;
const RADIUS: f64 = 6.371e6;
const MOON: f64 = 7.342e22;
const DISTANCE: f64 = 3.844e8;
const DAY: f64 = 86_164.0;

/// A sun and what worlds are made of: 0.07 suns of gas thinning as the distance and, past 20 of the Earth's
/// distances, falling away as gas that has spread does (Lynden-Bell and Pringle 1974), and a hundredth as much of silica dust in five sizes. What stirs the gas and warms it is not
/// in the engine yet: the warmth is that of starlight falling aslant on it, stated.
fn young(seed: u64) -> World {
    let spec = SampleSpec::new(1, Profile::Uniform, MassSpectrum::Equal, BodyKind::GasParcel);
    let mut w = World::new(Tree::new(seed, Matter::neutral(M_SUN, R_SUN, 5772.0, Composition::solar()), Tier::Stellar, spec), 20.0);
    let root = w.tree.root;
    w.tree.refine(root);
    (w.tree.nodes[root.get()].bodies[0].pos, w.tree.nodes[root.get()].bodies[0].vel) = (Vec3::ZERO, Vec3::ZERO);
    let star = w.tree.promote(root, 0, SampleSpec::new(512, Profile::Uniform, MassSpectrum::Equal, BodyKind::GasParcel));
    let binding = -0.6 * G * M_SUN * M_SUN / R_SUN;
    let m = &mut w.tree.nodes[star.get()].matter;
    (m.internal_energy, m.gravitational_binding, m.luminosity) = (-0.5 * binding, binding, 3.828e26);
    let silica = w.substances.intern(substances::silica_arrangement()).expect("silica is a substance");
    let hydrogen = Arrangement::molecule(vec![Element(1), Element(1)], vec![Bond::new(0, 1, Order::Single)]);
    let h2 = w.substances.intern(hydrogen).expect("hydrogen is a substance");
    let h2 = (h2, w.substances.get(h2).map_or(0.0, |s| s.props.unit_mass));
    let (rings, dust, sizes) = (48, 0.01, [1e-6, 1e-5, 1e-4, 1e-3, 1e-2]);
    let mut mix = Mixture::new();
    mix.add(silica, Phase::Solid, dust / (1.0 + dust));
    mix.add(h2.0, Phase::Gas, 1.0 / (1.0 + dust));
    let of = mix.composition(&w.substances).0;
    let density = w.substances.get(silica).map_or(2000.0, |s| s.props.density);
    let (inner, outer) = (0.1 * AU, 200.0 * AU);
    let ends = 20.0 * AU;
    let thin = 0.07 * M_SUN / (std::f64::consts::TAU * ends);
    let q = (outer / inner).powf(1.0 / rings as f64);
    let laid = (0..rings).map(|k| {
        let place = Sector::ring(inner * q.powi(k), inner * q.powi(k + 1));
        let gas = thin / place.at() * (-place.at() / ends).exp();
        let grains = sizes.map(|size| Grains { size, density, mass: dust * gas / sizes.len() as f64, inward: 0.0, around: 0.0, settled: 1.0 }).to_vec();
        Ring { place, gas, temperature: 138.0 * (place.at() / AU).powf(-3.0 / 7.0), molecule: h2.1, width: 2.7e-10, inward: 0.0, around: 0.0, grains, layers: phys::disc::EVEN }
    }).collect();
    for c in w.lay_disc(root, laid, v3(0.0, 0.0, 1.0), of) {
        w.set_mixture(c, mix);
    }
    let from = v3(-0.55, -0.75, 0.42).unit();
    w.add_observer(phys::observe::Observer { anchor: root, offset: from.scale(250.0 * AU), look: Vec3::ZERO - from, angular_resolution: 1.5, ..Default::default() });
    w
}

/// A sun, an Earth and its moon, let go on their orbits. The Earth is given its
/// matter — silica, an ocean's mass of water and an atmosphere's of nitrogen —
/// its heat and its turning, and the engine makes its ground, sea and air of
/// that (`tests/tidal_beach.rs` builds its Earth the same way).
fn earth(seed: u64) -> World {
    let total = M_SUN + EARTH + MOON;
    let matter = Matter::neutral(total, 1.5 * AU, 290.0, Composition::solar());
    let spec = SampleSpec::new(3, Profile::Uniform, MassSpectrum::Equal, BodyKind::Planet);
    let mut w = World::new(Tree::new(seed, matter, Tier::Planetary, spec), 20.0);
    let root = w.tree.root;
    w.tree.refine(root);
    let pair = EARTH + MOON;
    let year = (G * total / AU.powi(3)).sqrt();
    let month = (G * pair / DISTANCE.powi(3)).sqrt();
    // The pair about the sun, and the two about each other: all in one plane,
    // each at the place and speed its share of the mass gives it.
    let sun = v3(-AU * pair / total, 0.0, 0.0);
    let both = v3(AU * M_SUN / total, 0.0, 0.0);
    let ahead = v3(0.0, 1.0, 0.0);
    let (re, rm) = (DISTANCE * MOON / pair, DISTANCE * EARTH / pair);
    let along = v3(0.64, 0.768, 0.0).unit();
    let round = v3(0.0, 0.0, 1.0).cross(along);
    let (v_sun, v_both) = (ahead.scale(-year * AU * pair / total), ahead.scale(year * AU * M_SUN / total));
    let each = [
        (sun, v_sun, M_SUN, R_SUN, 5772.0),
        (both - along.scale(re), v_both - round.scale(month * re), EARTH, RADIUS, 290.0),
        (both + along.scale(rm), v_both + round.scale(month * rm), MOON, 1.737e6, 250.0),
    ];
    for (b, (pos, vel, mass, radius, temperature)) in w.tree.nodes[root.get()].bodies.iter_mut().zip(each) {
        (b.pos, b.vel, b.mass, b.radius, b.temperature) = (pos, vel, mass, radius, temperature);
    }

    let one = |w: &mut World, slot: usize, count: usize, kind| {
        w.tree.promote(root, slot, SampleSpec::new(count, Profile::Uniform, MassSpectrum::Equal, kind))
    };
    let star = one(&mut w, 0, 512, BodyKind::GasParcel);
    let ball = one(&mut w, 1, 54 * 54 + 1, BodyKind::Grain);
        {
        let n = &mut w.tree.nodes[star.get()];
        let offset = n.motion.offset;
        let binding = -0.6 * G * M_SUN * M_SUN / R_SUN;
        n.matter = Matter::neutral(M_SUN, R_SUN, 5772.0, Composition::solar());
        n.matter.internal_energy = -0.5 * binding;
        n.matter.gravitational_binding = binding;
        n.matter.luminosity = 3.828e26;
        n.motion.offset = offset;
    }
    let silica = w.substances.intern(substances::silica_arrangement()).expect("silica is a substance");
    let h2o = w.substances.intern(substances::water_arrangement()).expect("water is a substance");
    let nitrogen = Arrangement::molecule(vec![Element(7), Element(7)], vec![Bond::new(0, 1, Order::Triple)]);
    let n2 = w.substances.intern(nitrogen).expect("nitrogen is a substance");
    let (water, air) = (1.4e21, 5.1e18);
    let mut mix = Mixture::new();
    mix.add(silica, Phase::Solid, 1.0 - (water + air) / EARTH);
    mix.add(h2o, Phase::Liquid, water / EARTH);
    mix.add(n2, Phase::Gas, air / EARTH);
    // Leaning over by 23.4 degrees, away from the sun.
    let axis = v3(0.397, 0.0, 0.918).unit();
    let composition = mix.composition(&w.substances).0;
    {
        let n = &mut w.tree.nodes[ball.get()];
        let offset = n.motion.offset;
        n.matter = Matter::neutral(EARTH, RADIUS, 290.0, composition);
        n.matter.spin = axis.scale(std::f64::consts::TAU / DAY * n.matter.moment_of_inertia());
        n.motion.offset = offset;
        n.sync_spin_rate();
    }
    w.set_mixture(ball, mix);
    w.assess_surface(ball);
    w.assess_ocean(ball);
    w.assess_atmosphere(ball);
    // The moon stays a body, of silica, until somebody goes near it.
    w.tree.nodes[root.get()].bodies[2].substance = silica;
    // Looked at from over its morning side.
    let from = v3(-0.55, -0.75, 0.38).unit();
    w.add_observer(phys::observe::Observer {
        anchor: ball,
        offset: from.scale(3.2 * RADIUS),
        look: Vec3::ZERO - from,
        angular_resolution: 1.5,
        ..Default::default()
    });
    w
}
