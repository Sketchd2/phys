//! Small balls that hold on to each other where they touch: a clump of dust, speck by speck.
//!
//! **Nothing here is fitted.** Two balls whose faces pull flatten where they touch, and what that does is elasticity and the energy of a face
//! (Johnson, Kendall and Roberts 1971): they snap together on touching and let go only when pulled some way apart, and what the one gives and the other
//! takes do not match, which is how a hit loses speed. A touching face can also bear being slid, rolled and twisted, up to where its atoms step on by one
//! (Dominik and Tielens 1997, in the form of Wada and others 2007):
//!
//! * **slid** or **twisted** up to what shears a perfect face, a part in `2 pi` of its stiffness;
//! * **rolled** until its middle is one atom off: [`Face::step`]. This length is what the strength of a loose clump goes by, and it is known only as "about an atom".
//!
//! Left out: heat that a hit leaves as sound, breaking or flattening of the specks themselves, charge, and turning warmth.

use crate::math::Vec3;
use std::f64::consts::PI;

/// What specks are made of, for how they hold.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Face {
    /// J/m^2 for each of the two faces that come together.
    pub energy: f64,
    /// Young's modulus, Pa, and Poisson's ratio.
    pub stiffness: f64,
    pub poisson: f64,
    pub density: f64,
    /// m, how far a face rolls before its atoms let go of the ones they had.
    pub step: f64,
}

/// Two specks of `a` and `b` metres as they hold each other.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hold {
    /// Newtons that part them.
    pub pull: f64,
    /// How wide a face they rest on, m, and how far they stretch before they part.
    pub touch: f64,
    pub stretch: f64,
    /// J: from rest to parted; and to roll one on by a quarter turn of the other.
    pub part: f64,
    pub roll: f64,
    /// Of the two as one ball.
    round: f64,
    slides: f64,
    rolls: f64,
    twists: f64,
    slid_most: f64,
}

/// `1.54`: the work to part two balls from rest, over the pull by the stretch. From the law of [`Hold::press`], summed.
fn work() -> f64 {
    static W: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
    *W.get_or_init(|| {
        let n = 20_000;
        // From the face they rest on to the one they part at.
        let (from, to) = (1.0f64, 6f64.powf(-2.0 / 3.0));
        (0..n).map(|k| {
            let x = |k: usize| from + (to - from) * k as f64 / n as f64;
            let m = 0.5 * (x(k) + x(k + 1));
            4.0 * (m.powi(3) - m.powf(1.5)) * (gap(x(k + 1)) - gap(x(k)))
        }).sum()
    })
}

/// How far two press in for a face `x` of the one they rest on, over [`Hold::stretch`].
fn gap(x: f64) -> f64 {
    6f64.powf(1.0 / 3.0) * (2.0 * x * x - 4.0 / 3.0 * x.sqrt())
}

impl Face {
    pub fn hold(&self, a: f64, b: f64) -> Hold {
        let round = a * b / (a + b);
        let e = self.stiffness / (2.0 * (1.0 - self.poisson * self.poisson));
        let shear = self.stiffness / (2.0 * (1.0 + self.poisson));
        let pull = 3.0 * PI * self.energy * round;
        let touch = (9.0 * PI * self.energy * round * round / e).powf(1.0 / 3.0);
        let stretch = touch * touch / (2.0 * 6f64.powf(1.0 / 3.0) * round);
        let slid = shear / (2.0 * (2.0 - self.poisson));
        Hold {
            pull, touch, stretch,
            part: work() * pull * stretch,
            roll: 4.0 * pull / round * self.step * round * PI / 2.0,
            round,
            slides: 8.0 * touch * slid,
            rolls: 4.0 * pull / round,
            twists: 16.0 / 3.0 * (shear / 2.0) * touch.powi(3),
            slid_most: (2.0 - self.poisson) / (16.0 * PI) * touch,
        }
    }
}

impl Hold {
    /// Newtons pushing two apart that are pressed in by `d` metres (less than nought: stretched).
    pub fn press(&self, d: f64) -> f64 {
        let d = (d / self.stretch).max(-1.0);
        // The face for it: up from where they part, where the slope is nought; Newton, from above.
        let mut x = (1.0 + 0.5 * d.max(0.0)).sqrt().max(1.0);
        for _ in 0..30 {
            let f = gap(x) - d;
            let slope = 6f64.powf(1.0 / 3.0) * (4.0 * x - 2.0 / 3.0 / x.sqrt());
            if !(slope > 1e-9) { break; }
            let go = f / slope;
            x -= go;
            if go.abs() < 1e-12 { break; }
        }
        4.0 * self.pull * (x.powi(3) - x.powf(1.5))
    }
}

/// Two that touch.
#[derive(Debug, Clone, Copy)]
struct Touch {
    a: u32,
    b: u32,
    /// Where on each they touched, from its middle, turning with it.
    on: [Vec3; 2],
    twist: Vec3,
}

/// Many of them, adrift.
#[derive(Debug, Clone)]
pub struct Specks {
    pub pos: Vec<Vec3>,
    pub vel: Vec<Vec3>,
    pub spin: Vec<Vec3>,
    pub radius: f64,
    pub mass: f64,
    pub hold: Hold,
    /// m, see [`Face::step`].
    step: f64,
    touching: Vec<Touch>,
    near: Vec<(u32, u32)>,
    looked: Vec<Vec3>,
    /// J that rolling, sliding and twisting have taken.
    pub rubbed: f64,
}

impl Specks {
    /// All of one size. Those that lie within touch of each other begin held, at rest on each other.
    pub fn new(pos: Vec<Vec3>, radius: f64, face: Face) -> Specks {
        let n = pos.len();
        let mut s = Specks {
            vel: vec![Vec3::ZERO; n], spin: vec![Vec3::ZERO; n], looked: Vec::new(),
            radius, mass: 4.0 / 3.0 * PI * radius.powi(3) * face.density, hold: face.hold(radius, radius), step: face.step,
            touching: Vec::new(), near: Vec::new(), rubbed: 0.0, pos,
        };
        s.look();
        s.forces();
        s
    }

    /// How far apart the middles of two lie that rest on each other.
    pub fn rest(&self) -> f64 {
        2.0 * self.radius - self.hold.stretch * gap(1.0)
    }

    /// A step short enough for the stiffest face, s.
    pub fn step(&self) -> f64 {
        // Slope of the press at rest; six neighbours, and turning, which is lighter to do.
        let firm = 4.0 * self.hold.pull / self.hold.stretch * 1.5 / (6f64.powf(1.0 / 3.0) * (4.0 - 2.0 / 3.0));
        2.0 * PI * (self.mass / (6.0 * firm + 15.0 * self.hold.slides)).sqrt() / 20.0
    }

    fn look(&mut self) {
        let wide = 2.0 * self.radius * 1.1;
        let mut cells: std::collections::HashMap<[i64; 3], Vec<u32>> = std::collections::HashMap::new();
        let cell = |p: Vec3| [(p.x / wide).floor() as i64, (p.y / wide).floor() as i64, (p.z / wide).floor() as i64];
        self.near.clear();
        for (i, p) in self.pos.iter().enumerate() {
            let c = cell(*p);
            for x in -1..=1 { for y in -1..=1 { for z in -1..=1 {
                for &j in cells.get(&[c[0] + x, c[1] + y, c[2] + z]).map_or(&[][..], |v| v) {
                    if (self.pos[j as usize] - *p).norm2() < wide * wide { self.near.push((j, i as u32)); }
                }
            } } }
            cells.entry(c).or_default().push(i as u32);
        }
        let had: std::collections::HashSet<(u32, u32)> = self.touching.iter().map(|t| (t.a, t.b)).collect();
        self.near.retain(|p| !had.contains(p));
        self.looked = self.pos.clone();
    }

    /// Which hang together: for each, the number of its clump; and how many are in each.
    pub fn clumps(&self) -> (Vec<usize>, Vec<usize>) {
        let mut up: Vec<usize> = (0..self.pos.len()).collect();
        fn top(up: &mut [usize], mut i: usize) -> usize { while up[i] != i { up[i] = up[up[i]]; i = up[i]; } i }
        for t in &self.touching {
            let (a, b) = (top(&mut up, t.a as usize), top(&mut up, t.b as usize));
            up[a] = b;
        }
        let mut name = std::collections::HashMap::new();
        let mut count = Vec::new();
        let of = (0..up.len()).map(|i| {
            let r = top(&mut up, i);
            let k = *name.entry(r).or_insert_with(|| { count.push(0); count.len() - 1 });
            count[k] += 1;
            k
        }).collect();
        (of, count)
    }

    pub fn touches(&self) -> usize {
        self.touching.len()
    }

    pub fn motion(&self) -> f64 {
        let turns = 0.4 * self.mass * self.radius * self.radius;
        self.vel.iter().zip(&self.spin).map(|(v, w)| 0.5 * self.mass * v.norm2() + 0.5 * turns * w.norm2()).sum()
    }

    /// J held in the faces, from all apart.
    pub fn held(&self) -> f64 {
        let (h, two) = (self.hold, 2.0 * self.radius);
        self.touching.iter().map(|t| {
            let d = self.pos[t.a as usize] - self.pos[t.b as usize];
            let along = d.unit();
            let z = (t.on[0] - t.on[1]).scale(self.radius);
            let (z, rolled) = (z - along.scale(z.dot(along)), (t.on[0] + t.on[1]).scale(h.round));
            // Pressed from where they rest to where they are.
            let (from, to, n) = (gap(1.0) * h.stretch, two - d.norm(), 64);
            let press: f64 = (0..n).map(|k| h.press(from + (to - from) * (k as f64 + 0.5) / n as f64)).sum::<f64>() * (to - from) / n as f64;
            press - h.part + 0.5 * h.slides * z.norm2() + 0.5 * h.rolls * rolled.norm2() + 0.5 * h.twists * t.twist.norm2()
        }).sum()
    }

    /// `n` steps of `dt`.
    pub fn go(&mut self, n: usize, dt: f64) {
        let (mut force, mut twist) = self.forces();
        let turns = 0.4 * self.mass * self.radius * self.radius;
        for _ in 0..n {
            for i in 0..self.pos.len() {
                self.vel[i] += force[i].scale(0.5 * dt / self.mass);
                self.spin[i] += twist[i].scale(0.5 * dt / turns);
                self.pos[i] += self.vel[i].scale(dt);
            }
            for t in &mut self.touching {
                let w = [self.spin[t.a as usize], self.spin[t.b as usize]];
                for (o, w) in t.on.iter_mut().zip(w) {
                    // Turned about its own axis, to the second order, and kept as long as it was.
                    let half = w.scale(0.5 * dt);
                    let s = *o + half.cross(*o);
                    *o = (*o + half.cross(s).scale(2.0 / (1.0 + half.norm2()))).unit();
                }
                let along = (self.pos[t.a as usize] - self.pos[t.b as usize]).unit();
                t.twist = along.scale(t.twist.dot(along) + (w[0] - w[1]).dot(along) * dt);
            }
            (force, twist) = self.forces();
            for i in 0..self.pos.len() {
                self.vel[i] += force[i].scale(0.5 * dt / self.mass);
                self.spin[i] += twist[i].scale(0.5 * dt / turns);
            }
        }
    }

    fn forces(&mut self) -> (Vec<Vec3>, Vec<Vec3>) {
        let n = self.pos.len();
        let slack = 0.45 * 0.2 * self.radius;
        if self.pos.iter().zip(&self.looked).any(|(a, b)| (*a - *b).norm2() > slack * slack) {
            self.look();
        }
        let two = 2.0 * self.radius;
        let mut k = 0;
        while k < self.near.len() {
            let (a, b) = self.near[k];
            let d = self.pos[a as usize] - self.pos[b as usize];
            if d.norm2() < two * two {
                let along = d.unit();
                self.touching.push(Touch { a, b, on: [Vec3::ZERO - along, along], twist: Vec3::ZERO });
                self.near.swap_remove(k);
            } else { k += 1; }
        }
        let (h, r) = (self.hold, self.radius);
        let (mut force, mut twist) = (vec![Vec3::ZERO; n], vec![Vec3::ZERO; n]);
        let mut k = 0;
        let mut rubbed = 0.0;
        while k < self.touching.len() {
            let t = &mut self.touching[k];
            let (a, b) = (t.a as usize, t.b as usize);
            let d = self.pos[a] - self.pos[b];
            let far = d.norm();
            if far > two + h.stretch {
                self.near.push((t.a, t.b));
                self.touching.swap_remove(k);
                continue;
            }
            let along = d.scale(1.0 / far);
            // Slid: past what a face bears its atoms step on, and where they touch is moved, half on each.
            let slip = |on: &[Vec3; 2]| { let s = (on[0] - on[1]).scale(r) + along.scale(two); (s, s - along.scale(s.dot(along))) };
            let (_, z) = slip(&t.on);
            let much = z.norm();
            if much > h.slid_most {
                let back = z.scale((1.0 - h.slid_most / much) / (2.0 * r));
                rubbed += h.slides * h.slid_most * (much - h.slid_most);
                for (o, s) in t.on.iter_mut().zip([-1.0, 1.0]) {
                    // Along the ball only, so as much more as that leaves short.
                    let c = o.dot(back.unit());
                    *o = (*o + back.scale(s / (1.0 - c * c).max(0.1))).unit();
                }
            }
            let rolled = (t.on[0] + t.on[1]).scale(h.round);
            let much = rolled.norm();
            if much > self.step {
                let back = rolled.scale((1.0 - self.step / much) / (2.0 * h.round));
                rubbed += h.rolls * self.step * (much - self.step);
                for o in t.on.iter_mut() {
                    let c = o.dot(back.unit());
                    *o = (*o - back.scale(1.0 / (1.0 - c * c).max(0.1))).unit();
                }
            }
            let much = t.twist.norm();
            let most = 1.0 / (16.0 * PI);
            if much > most {
                rubbed += h.twists * most * (much - most);
                t.twist = t.twist.scale(most / much);
            }
            let (whole, z) = slip(&t.on);
            let rolled = (t.on[0] + t.on[1]).scale(h.round);
            let f = along.scale(h.press(two - far)) - z.scale(h.slides * (two - whole.dot(along)) / far);
            force[a] += f;
            force[b] -= f;
            let turned = t.twist.scale(h.twists);
            twist[a] += t.on[0].cross(z).scale(-h.slides * r) - t.on[0].cross(rolled).scale(h.rolls * h.round) - turned;
            twist[b] += t.on[1].cross(z).scale(h.slides * r) - t.on[1].cross(rolled).scale(h.rolls * h.round) + turned;
            k += 1;
        }
        self.rubbed += rubbed;
        (force, twist)
    }
}
