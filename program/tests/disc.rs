//! A young star's disc, drawn, against a sum of the same light done another way.
//!
//! No world makes one yet, so each here is stated: a star, and pieces of a disc round
//! it, said to the viewer the way a world says things. `PHYS_SHOTS=<dir>` keeps the
//! pictures.

use std::f64::consts::TAU;

use phys::engine::World;
use phys::ids::NodeIdx;
use phys::math::{v3, Quat, Vec3};
use phys::sampler::{MassSpectrum, Profile, SampleSpec};
use phys::state::{BodyKind, Composition, Matter};
use phys::tree::Tree;
use phys::units::{Tier, AU, M_SUN, R_SUN};
use phys::view::{self, Client, Described, DiscView, GrainsView, ViewRequest, Volume};
use phys_program::camera::Camera;
use phys_program::client::{Arrival, Known};
use phys_program::disc::STEEPEST;
use phys_program::gpu::{Image, Offscreen};
use phys_program::hud::Words;
use phys_program::optics::{Approximate, Medium, Optics, Stuff, Surface};
use phys_program::picture::{compose, Choices, Lamp, Picture};

const WIDE: u32 = 480;
const HIGH: u32 = 300;

/// A star at the root's middle and one node for each piece, by way of the bytes.
fn said(pieces: &[DiscView], warm: &dyn Fn(&DiscView) -> f64) -> Known {
    let matter = Matter::neutral(M_SUN, 60.0 * AU, 100.0, Composition::solar());
    let spec = SampleSpec::new(pieces.len() + 1, Profile::Uniform, MassSpectrum::Equal, BodyKind::Planet);
    let mut w = World::new(Tree::new(7, matter, Tier::Planetary, spec), 20.0);
    let root = w.tree.root;
    w.tree.refine(root);
    w.tree.nodes[root.get()].pinned = true;
    let still = |w: &mut World, i: NodeIdx| {
        let n = &mut w.tree.nodes[i.get()];
        (n.motion.offset, n.motion.velocity, n.motion.spin_rate, n.motion.orientation) = (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO, Quat::IDENTITY);
    };
    still(&mut w, root);
    let mut nodes = Vec::new();
    for slot in 0..=pieces.len() {
        let i = w.tree.promote(root, slot, SampleSpec::new(2, Profile::Uniform, MassSpectrum::Equal, BodyKind::GasParcel));
        still(&mut w, i);
        w.tree.nodes[i.get()].matter = match slot.checked_sub(1) {
            None => {
                let mut m = Matter::neutral(M_SUN, R_SUN, 5772.0, Composition::solar());
                m.luminosity = 3.828e26;
                m
            }
            Some(k) => Matter::neutral(1e24, pieces[k].outer, warm(&pieces[k]), Composition::solar()),
        };
        nodes.push(w.tree.nodes[i.get()].key);
    }
    let ask = ViewRequest { volume: Some(Volume { detail_angle: 1e9, max_nodes: 8192, ..Default::default() }), placed: true, ..ViewRequest::of(root) };
    let mut scene = Client::new().frame(&w, &ask);
    for n in &mut scene.nodes {
        if let Some(k) = nodes[1..].iter().position(|key| *key == n.facts.key) {
            n.described = Some(Described::Disc(pieces[k].clone()));
        }
    }
    let mut scene = view::decode(&view::encode(&scene)).expect("it decodes");
    for n in &scene.nodes {
        if let Some(k) = nodes[1..].iter().position(|key| *key == n.facts.key) {
            assert_eq!(n.described, Some(Described::Disc(pieces[k].clone())), "a disc comes through its bytes as it went");
        }
    }
    scene.materialise().expect("it is made");
    let mut known = Known::default();
    known.take(Arrival { number: 1, frame_seconds: 0.0, bytes: 0, scene });
    known
}

fn piece(inner: f64, outer: f64) -> DiscView {
    DiscView { middle: Vec3::ZERO, up: v3(0.0, 0.0, 1.0), start: v3(1.0, 0.0, 0.0), inner, outer, from: 0.0, span: TAU, gas: 0.0, thickness: 0.0, grains: vec![] }
}

/// Looked at from `at`, towards the middle.
fn picture(known: &Known, at: Vec3, optics: &dyn Optics, wide: u32, high: u32) -> Picture {
    let camera = Camera::new(known.frame().unwrap(), at, Vec3::ZERO - at, v3(0.0, 0.0, 1.0));
    let choose = Choices { lamp: Lamp::IfDark, fov: camera.fov, pixel: camera.fov / high as f64, wide: wide as f64 / high as f64, single: false, whole: false };
    compose(known, &camera, optics, &choose)
}

fn screen(wide: u32, high: u32) -> Offscreen {
    Offscreen::new(wide, high, true).or_else(|_| Offscreen::new(wide, high, false)).expect("something to draw with")
}

fn keep(image: &Image, name: &str) {
    if let Ok(dir) = std::env::var("PHYS_SHOTS") {
        image.save(&format!("{dir}/{name}.png")).expect("it is kept");
    }
}

/// The light at a point of the screen, before the eye and the screen had it.
fn light_of(image: &Image, p: &Picture, x: u32, y: u32) -> f64 {
    let c = image.at(x, y).iter().copied().max().unwrap() as f64 / 255.0;
    let c = if c <= 0.04045 { c / 12.92 } else { ((c + 0.055) / 1.055).powf(2.4) };
    -(1.0 - c).ln() / 1.15 / p.exposure as f64
}

/// Grains that stop a square metre a kilogram and send on half, and nothing else.
struct Plain;
impl Optics for Plain {
    fn says(&self) -> &'static str { "" }
    fn surface(&self, _: &Stuff) -> Surface { Surface { albedo: [0.5; 3], rough: 1.0, metal: 0.0 } }
    fn medium(&self, _: &Stuff) -> Medium { Medium { absorbs: [0.0; 3], scatters: [0.0; 3], index: 1.0 } }
    fn grains(&self, _: &Stuff, _: f64) -> Medium { Medium { absorbs: [0.5; 3], scatters: [0.5; 3], index: 1.0 } }
}

/// A smooth disc of one kind of grain: how much stands at a distance and how thick.
const EDGE: (f64, f64) = (1.0, 30.0);
fn stands(r: f64, much: f64) -> f64 { much / r }
fn thick(r: f64) -> f64 { 0.05 * r * r.powf(0.25) }

/// **What is drawn is what the light does.** The star's light sent on by grains that
/// are also in its way, from above, aslant and along the disc: a sum of a hundred
/// thousand steps a ray, with the way to the star summed anew at each, against the
/// picture.
#[test]
fn a_disc_is_as_bright_as_a_sum_says() {
    let rings = 90;
    let edge = |k: usize| EDGE.0 * (EDGE.1 / EDGE.0).powf(k as f64 / rings as f64);
    let mut screen = screen(WIDE, HIGH);
    let mut worst = 0.0f64;
    for much in [0.3, 6.0] {
        let pieces: Vec<DiscView> = (0..rings)
            .map(|k| {
                let r = 0.5 * (edge(k) + edge(k + 1));
                let grains = vec![GrainsView { size: 1e-6, mass: stands(r, much), settled: thick(r) * AU, of: vec![] }];
                DiscView { grains, ..piece(edge(k) * AU, edge(k + 1) * AU) }
            })
            .collect();
        let known = said(&pieces, &|_| 50.0);
        let dense = |p: Vec3| {
            let r = p.x.hypot(p.y);
            if r < EDGE.0 || r > EDGE.1 { 0.0 } else { stands(r, much) / (thick(r) * TAU.sqrt()) * (-0.5 * (p.z / thick(r)).powi(2)).exp() }
        };
        for (name, tilt) in [("above", 5f64), ("aslant", 65.0), ("along", 86.0)] {
            let (s, c) = tilt.to_radians().sin_cos();
            let at = v3(0.0, -s, c).scale(70.0);
            let p = picture(&known, at.scale(AU), &Plain, WIDE, HIGH);
            assert_eq!(p.discs.len(), 1, "one disc, of all its rings");
            let image = screen.shoot(&p, &Words::none());
            keep(&image, &format!("sum-{much}-{name}"));
            let (forward, right) = ((Vec3::ZERO - at).unit(), v3(1.0, 0.0, 0.0));
            let upward = right.cross(forward);
            let f = 0.5 * HIGH as f64 / (0.5f64).tan();
            for (x, y) in [(300u32, 150u32), (330, 160), (240, 120), (200, 170), (240, 190), (380, 152), (90, 149)] {
                let ray = (forward + right.scale((x as f64 + 0.5 - 0.5 * WIDE as f64) / f) + upward.scale(-(y as f64 + 0.5 - 0.5 * HIGH as f64) / f)).unit();
                let (mut seen, mut through, n) = (0.0, 1.0f64, 20_000);
                let step = 80.0 / n as f64;
                for k in 0..n {
                    let q = at + ray.scale(30.0 + (k as f64 + 0.5) * step);
                    let here = dense(q);
                    if here * step < 1e-9 {
                        continue;
                    }
                    let d = q.norm();
                    let way: f64 = (0..400).map(|m| dense(q.scale((m as f64 + 0.5) / 400.0)) * d / 400.0).sum();
                    let lit = (70.0 / d).powi(2) * (-way).exp();
                    seen += through * here * step * 0.5 * lit * 0.25 * 1.5;
                    through *= (-here * step).exp();
                }
                // And what there is of a sky, where nothing is.
                seen += 0.0017 * through;
                let got = light_of(&image, &p, x, y);
                println!("  {much:>4} {name:>7} ({x}, {y}): {got:.4} drawn, {seen:.4} summed");
                if seen > 0.03 && seen < 3.0 {
                    worst = worst.max((got / seen - 1.0).abs());
                    assert!((got / seen - 1.0).abs() < 0.05, "{got} drawn for {seen}");
                }
            }
        }
    }
    println!("  at worst {:.1} per cent off; the star is followed to a slope of {STEEPEST}", 100.0 * worst);
    assert!(worst > 0.0, "nothing was held against anything");
}

/// A young sun's disc as it may be: gas and small grains, a gap that a world has made,
/// and a clump gone round with it. To be looked at.
#[test]
fn a_young_suns_disc() {
    let rings = 60;
    let edge = |k: usize| 0.3 * 200f64.powf(k as f64 / rings as f64);
    let mut pieces = Vec::new();
    for k in 0..rings {
        let r = 0.5 * (edge(k) + edge(k + 1));
        let gap = if (4.5..6.5).contains(&r) { 0.004 } else { 1.0 };
        let gas = 17_000.0 / r * gap;
        let high = 0.033 * r.powf(1.25) * AU;
        let grains = |much: f64| vec![
            GrainsView { size: 3e-7, mass: 1e-4 * gas * much, settled: 0.9 * high, of: vec![] },
            GrainsView { size: 1e-3, mass: 1e-2 * gas * much, settled: 0.1 * high, of: vec![] },
        ];
        let whole = DiscView { gas, thickness: high, grains: grains(1.0), ..piece(edge(k) * AU, edge(k + 1) * AU) };
        if (12.0..16.0).contains(&r) {
            pieces.push(DiscView { from: 0.6, span: 0.5, grains: grains(6.0), ..whole.clone() });
            pieces.push(DiscView { from: 1.1, span: TAU - 0.5, ..whole });
        } else {
            pieces.push(whole);
        }
    }
    let known = said(&pieces, &|v| 200.0 * (0.5 * (v.inner + v.outer) / AU).powf(-0.5));
    let big = std::env::var("PHYS_SHOTS").is_ok();
    let (wide, high) = if big { (1600, 1000) } else { (WIDE, HIGH) };
    let mut screen = screen(wide, high);
    for (name, tilt, far) in [("above", 25f64, 110.0), ("aslant", 68.0, 100.0), ("along", 86.0, 130.0), ("near", 62.0, 14.0)] {
        let (s, c) = tilt.to_radians().sin_cos();
        let p = picture(&known, v3(0.3 * s, -s, c).unit().scale(far * AU), &Approximate, wide, high);
        let t = std::time::Instant::now();
        let image = screen.shoot(&p, &Words::none());
        println!("  {name}: {:.2} s to draw, exposure {}", t.elapsed().as_secs_f64(), p.exposure);
        keep(&image, &format!("young-{name}"));
        let lit = image.rgb.chunks(3).filter(|c| c[0] > 20).count() as f64 / (wide * high) as f64;
        assert!(lit > 0.02, "{name}: {lit} of the picture has anything in it");
    }
}

/// Nothing dark lies across the brightest of it. A ray that skims the inner disc goes through many thin layers, and was given up
/// after 220 steps: what is behind the disc showed there, a black arc under the star.
#[test]
fn a_ray_along_the_inner_disc_is_followed_to_its_end() {
    let rings = 48;
    let edge = |k: usize| 0.1 * 2000f64.powf(k as f64 / rings as f64);
    let pieces: Vec<DiscView> = (0..rings)
        .map(|k| {
            let r = 0.5 * (edge(k) + edge(k + 1));
            let gas = 9_900.0 / r * (-r / 20.0).exp();
            let high = 0.033 * r.powf(9.0 / 7.0) * AU;
            let grains = [(1e-6, 1.0), (1e-5, 0.98), (1e-4, 0.8), (1e-3, 0.4), (1e-2, 0.13)].map(|(size, of)| GrainsView { size, mass: 2e-3 * gas, settled: of * high, of: vec![] }).to_vec();
            DiscView { gas, thickness: high, grains, ..piece(edge(k) * AU, edge(k + 1) * AU) }
        })
        .collect();
    let known = said(&pieces, &|_| 50.0);
    let from = v3(-0.55, -0.75, 0.42).unit();
    let p = picture(&known, from.scale(250.0 * AU), &Approximate, 1280, 800);
    let image = screen(1280, 800).shoot(&p, &Words::none());
    keep(&image, "skimmed");
    let mut darkest = (1.0f64, 0, 0);
    for x in (560..=720).step_by(4) {
        for y in 380..430u32 {
            let l = |y: u32| light_of(&image, &p, x, y);
            let beside = l(y - 8).min(l(y + 8));
            if beside > 0.0 && l(y) / beside < darkest.0 {
                darkest = (l(y) / beside, x, y);
            }
        }
    }
    println!("  the darkest dot beside its neighbours is {:.2} of them, at {}, {}", darkest.0, darkest.1, darkest.2);
    assert!(darkest.0 > 0.9, "it is dark at {}, {}: {:.2} of what is above and below", darkest.1, darkest.2, darkest.0);
}
