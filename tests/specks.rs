//! Dust specks that hold where they touch.

use phys::math::{v3, Vec3};
use phys::solvers::specks::{Face, Specks};

/// About what silica is.
const FACE: Face = Face { energy: 1.0, stiffness: 2e11, poisson: 0.3, density: 2600.0, step: 2.4e-10 };

/// Two that meet head on part again only above the speed Thornton and Ning (1998) worked out from what does not come back; below it they stay.
#[test]
fn two_stick_below_a_speed() {
    let (r, e) = (0.5e-6, FACE.stiffness / (2.0 * 0.91));
    let mass = 4.0 / 3.0 * std::f64::consts::PI * 1e-18 * 2600.0;
    let lost = 7.09 * ((2.0f64 * FACE.energy).powi(5) * f64::powi(r, 4) / (e * e)).powf(1.0 / 3.0);
    let due = (4.0 * lost / mass).sqrt();
    let stay = |v: f64| {
        let mut s = Specks::new(vec![v3(-1.001e-6, 0.0, 0.0), v3(1.001e-6, 0.0, 0.0)], 1e-6, FACE);
        (s.vel[0].x, s.vel[1].x) = (0.5 * v, -0.5 * v);
        let dt = s.step();
        s.go((2e-8 / v.min(1.0) / dt) as usize, dt);
        s.touches() == 1
    };
    let (mut low, mut high) = (0.1, 10.0);
    for _ in 0..14 { let m = 0.5 * (low + high); if stay(m) { low = m } else { high = m } }
    println!("two micrometre specks stay below {low:.3} m/s, for {due:.3}");
    assert!((low / due - 1.0).abs() < 0.05);
    println!("to part them from rest: {:.4} of pull by stretch", FACE.hold(1e-6, 1e-6).part / (FACE.hold(1e-6, 1e-6).pull * FACE.hold(1e-6, 1e-6).stretch));
}

/// A chain knocked about too gently to slip keeps its energy; and how it goes on the whole, and turns, however hard it is knocked.
#[test]
fn the_books_hold() {
    for (v, gentle) in [(1e-5, true), (1.0, false)] {
        let mut s = Specks::new((0..6).map(|k| v3(k as f64 * 1.9992e-6, 0.0, 0.0)).collect(), 1e-6, FACE);
        assert_eq!(s.touches(), 5);
        let rest = s.rest();
        s.pos.iter_mut().enumerate().for_each(|(k, p)| p.x = k as f64 * rest);
        for (k, u) in s.vel.iter_mut().enumerate() { *u = v3((k * k % 5) as f64 - 2.0, (k * 3 % 4) as f64 - 1.5, (k * 2 % 3) as f64 - 1.0).scale(v); }
        for (k, w) in s.spin.iter_mut().enumerate() { *w = v3(1.0, k as f64 - 2.0, 0.5).scale(v * 1e6); }
        let books = |s: &Specks| {
            let l = s.pos.iter().zip(&s.vel).zip(&s.spin).fold(Vec3::ZERO, |l, ((p, v), w)| l + p.cross(*v).scale(s.mass) + w.scale(0.4 * s.mass * s.radius * s.radius));
            (s.motion() + s.held(), s.vel.iter().fold(Vec3::ZERO, |a, v| a + *v).scale(s.mass), l)
        };
        let (was, moved) = (books(&s), s.motion());
        let dt = s.step();
        s.go(20_000, dt);
        let now = books(&s);
        let (de, dp, dl) = ((now.0 + s.rubbed - was.0) / moved, (now.1 - was.1).norm() / (s.mass * v), (now.2 - was.2).norm() / was.2.norm());
        println!("at {v} m/s: energy {de:.1e}, of which rubbed {:.1e}; motion {dp:.1e}, turning {dl:.1e}; {} touch", s.rubbed / moved, s.touches());
        assert!(dp < 1e-9 && dl < 1e-3);
        if gentle { assert!(de.abs() < 1e-2 && s.rubbed == 0.0 && s.touches() == 5); }
    }
}
