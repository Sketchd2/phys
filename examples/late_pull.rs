//! What `solvers::gravity`'s relativity does to Mercury, against the textbook's: the turn it gives the orbit, and what it leaks.
use phys::math::{v3, Vec3};
use phys::solvers::gravity::*;
use phys::state::Body;
use phys::units::{C2, G};
fn main() {
    let (m, a, e) = (1.989e30, 5.7909e10, 0.2056);
    let gm = G * m;
    let year = std::f64::consts::TAU * (a * a * a / gm).sqrt();
    let turns = 10.0;
    let run = |late: bool, pn: bool, right: bool, cuts: usize| {
        let v = (gm / a * (1.0 + e) / (1.0 - e)).sqrt();
        let mut b = vec![Body { mass: m, ..Default::default() }, Body { mass: 1.0, pos: v3(a * (1.0 - e), 0.0, 0.0), vel: v3(0.0, v, 0.0), ..Default::default() }];
        let p = GravityParams { theta: 0.0, softening: 0.0, retarded: late, post_newtonian: pn, quadrupole: false };
        let h = year / cuts as f64;
        let pull = |b: &[Body]| -> Vec3 {
            let mut t = Octree::build(b, p);
            let mut g = t.acceleration(b[1].pos, b[1].vel, 1);
            if right {
                let (r, v) = (b[1].pos - b[0].pos, b[1].vel);
                let d = r.norm();
                g += (r.scale(4.0 * gm / d - v.norm2()) + v.scale(4.0 * r.dot(v))).scale(gm / (C2 * d * d * d));
            }
            g
        };
        // Midpoint of fourth order, the same for all: only the pull differs.
        let at = |b: &[Body], q: Vec3, w: Vec3| { let mut c = b.to_vec(); c[1].pos = q; c[1].vel = w; pull(&c) };
        for _ in 0..(turns as usize * cuts) {
            let (q, w) = (b[1].pos, b[1].vel);
            let k1 = at(&b, q, w);
            let (q2, w2) = (q + w.scale(h / 2.0), w + k1.scale(h / 2.0));
            let k2 = at(&b, q2, w2);
            let (q3, w3) = (q + w2.scale(h / 2.0), w + k2.scale(h / 2.0));
            let k3 = at(&b, q3, w3);
            let (q4, w4) = (q + w3.scale(h), w + k3.scale(h));
            let k4 = at(&b, q4, w4);
            b[1].pos = q + (w + w2.scale(2.0) + w3.scale(2.0) + w4).scale(h / 6.0);
            b[1].vel = w + (k1 + k2.scale(2.0) + k3.scale(2.0) + k4).scale(h / 6.0);
        }
        let (r, v) = (b[1].pos, b[1].vel);
        let l = v.cross(r.cross(v)).scale(1.0 / gm) - r.scale(1.0 / r.norm());
        (l.y.atan2(l.x), 0.5 * v.norm2() - gm / r.norm(), l.norm())
    };
    let century = 36525.0 * 86400.0 / year / turns;
    let e0 = -gm / (2.0 * a);
    for cuts in [2000, 4000] {
        let n = run(false, false, false, cuts);
        for (name, r) in [("late pull", run(true, false, false, cuts)), ("correction", run(false, true, false, cuts)), ("both, as now", run(true, true, false, cuts)), ("textbook 1PN", run(false, false, true, cuts))] {
            println!("{cuts} | {name:13} | turns {:+9.2} arcsec a century | energy {:+.3e} of itself a turn | stretch {:+.2e} a turn", (r.0 - n.0) * 206264.8 * century, (r.1 - n.1) / e0.abs() / turns, (r.2 - n.2) / turns);
        }
    }
}
