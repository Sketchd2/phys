//! EXPERIMENT: two rocks meeting, with strength, cracks, heat and melting.
//!
//! Rock is a solid that resists being sheared up to what it can bear, cracks
//! where it is asked for more, slides as rubble after that, and flows where it
//! has melted. Rubble or melt that freezes is whole rock again.
//!
//! Derived: stiffness, density, strength, friction (`neighbourhood::friction`),
//! heat capacity (Debye, from the rock's own stiffness), and the pressure of
//! heat (Grueneisen, from expansion, stiffness and heat capacity).
//! **Fitted, for rehearsal only:** melting, boiling and both latent heats.
//! **Chosen, not derived:** friction of crushed rock taken as two surfaces';
//! whole rock bearing `strength_of` plus friction up to `yield_stress`; how far
//! a bit's damping trusts the flow about it (`jump`). **Measured, of balls:** how
//! close a heap packs (`RANDOM_CLOSE_PACKING`; no hit tried hangs on it). **Left out:**
//! that grains climb over each other as they slide, and so open under pressure. **Missing:** vapour, melting under pressure, a law of cooling
//! (`COOL AFTER`, hours, is a stand-in: see where it is used).
//!
//! `MASS1 MASS2` (Earths) `SPEED ANGLE` (m/s and degrees at contact) `SHAPE`
//! (`1.5,1,0.7`: longer and shorter axes) `COUNT HOURS T0 FRAMES OUT NEAR FROM`
//! (`NEAR=1.5 ANGLE=90`: a pass whose closest point is 1.5 times touching)
use phys::chem::{react::{heat_of_fusion, heat_of_vaporisation}, Registry};
use phys::material::{Formation, Material};
use phys::math::{v3, Vec3};
use phys::neighbourhood::NeighbourGrid;
use phys::solvers::{gravity::{GravityParams, Octree}, hydro::{kernel_grad, spread}};
use phys::state::{Body, BodyKind, Composition, Matter};
use phys::units::{G, K_B};
use std::io::Write;

type M = [f64; 9];
/// Off to look at a hit alone (`WEIGHT=0`), without the rocks' own gravity.
static WEIGHT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(true);
/// Every pair of bits summed where there are few: the shortcut pulls the two
/// rocks a little unequally, which over a pass changes their orbit by as much as
/// the tide does.
fn opening(n: usize) -> f64 { static T: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *T.get_or_init(|| env("OPENING", if n <= 3000 { 0.0 } else { 0.6 })) }
fn weighs() -> bool { WEIGHT.load(std::sync::atomic::Ordering::Relaxed) }
/// How much of the damping between closing bits is left (`DAMP`): it is the arithmetic's and no rock's, and thins with the bits.
fn damp() -> f64 { static D: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *D.get_or_init(|| env("DAMP", 1.0)) }
/// `PORES=0`: broken rock closes up again for nothing, as it did before.
fn pores() -> bool { static D: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *D.get_or_init(|| env("PORES", 1.0) > 0.0) }
/// How the damping knows a shock (`JUMP`): 0, not at all; 1, by what the flow about
/// two bits leaves unexplained of how they close; 2, the same, trusting the
/// flow only as far as both bits tell alike of it (van Leer).
fn jump() -> u8 { static D: std::sync::OnceLock<u8> = std::sync::OnceLock::new(); *D.get_or_init(|| env("JUMP", 2.0) as u8) }
/// How much of a heap is rock where its grains first carry load: balls packed at
/// random as close as they go. **Measured, of balls**, and broken grains are
/// not balls: `D0`, to see what hangs on it. (Poured loose they stand at
/// `sampler::RANDOM_LOOSE_PACKING`.)
const RANDOM_CLOSE_PACKING: f64 = 0.64;
fn packed() -> f64 { static D: std::sync::OnceLock<f64> = std::sync::OnceLock::new(); *D.get_or_init(|| env("D0", RANDOM_CLOSE_PACKING)) }
/// What it takes to press a heap closer, of which `full` is rock, as a part of the
/// grains' own yield: grains flattening where they touch, at the hardness 3 Y, or the
/// last holes yielding through, whichever asks less.
fn closes(full: f64) -> f64 {
    if full >= 1.0 { return f64::INFINITY }
    (3.0 * full * full * (full - packed()) / (1.0 - packed())).max(0.0).min(-2.0 / 3.0 * (1.0 - full).ln())
}
/// `WHOLE=1`: rock that bears anything, to see what of a hit is not its breaking.
fn unbreaking() -> bool { static D: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); *D.get_or_init(|| env("WHOLE", 0.0) > 0.0) }
fn env(k: &str, d: f64) -> f64 { std::env::var(k).ok().and_then(|p| p.parse().ok()).unwrap_or(d) }
fn on(m: &M, v: Vec3) -> Vec3 { v3(m[0] * v.x + m[1] * v.y + m[2] * v.z, m[3] * v.x + m[4] * v.y + m[5] * v.z, m[6] * v.x + m[7] * v.y + m[8] * v.z) }
fn mul(a: &M, b: &M) -> M { let mut o = [0.0; 9]; for i in 0..3 { for j in 0..3 { for k in 0..3 { o[3 * i + j] += a[3 * i + k] * b[3 * k + j]; } } } o }
fn outer(a: Vec3, b: Vec3) -> M { [a.x * b.x, a.x * b.y, a.x * b.z, a.y * b.x, a.y * b.y, a.y * b.z, a.z * b.x, a.z * b.y, a.z * b.z] }
fn inverse(m: &M) -> Option<M> {
    let c = [m[4] * m[8] - m[5] * m[7], m[2] * m[7] - m[1] * m[8], m[1] * m[5] - m[2] * m[4], m[5] * m[6] - m[3] * m[8], m[0] * m[8] - m[2] * m[6], m[2] * m[3] - m[0] * m[5], m[3] * m[7] - m[4] * m[6], m[1] * m[6] - m[0] * m[7], m[0] * m[4] - m[1] * m[3]];
    let d = m[0] * c[0] + m[1] * c[3] + m[2] * c[6];
    (d.abs() > 0.05).then(|| c.map(|x| x / d))
}

/// What the rock is, once.
struct Rock { rho: f64, k: f64, stiffening: f64, g: f64, gamma: f64, yields: f64, mu: f64, warm: Vec<f64>, melt: f64, fuse: f64, boil: f64, vapour: f64, c: f64, conducts: [f64; 3], mat: Material }
impl Rock {
    fn silica(size: f64) -> Rock {
        let mut reg = Registry::default();
        let id = reg.intern(phys::material::substances::silica_arrangement()).unwrap();
        let p = reg.get(id).unwrap().props.clone();
        let mat = Material::of(&p, Formation::of_matter(&Matter::neutral(p.density * 4.19 * size.powi(3), size, 300.0, Composition::primordial()), &p));
        let e = phys::eos::Condensed::solid(&p, 300.0).unwrap();
        let g = 3.0 * e.bulk_modulus * (1.0 - 2.0 * phys::eos::POISSON) / (2.0 * (1.0 + phys::eos::POISSON));
        // Debye: every mode up to the one an atom's spacing allows.
        let (vl, vt) = (((e.bulk_modulus + 4.0 / 3.0 * g) / e.rest_density).sqrt(), (g / e.rest_density).sqrt());
        let v = (3.0 / (vl.powi(-3) + 2.0 * vt.powi(-3))).cbrt();
        let atom = p.unit_mass / p.atoms_per_unit as f64;
        let theta = 1.054571817e-34 / K_B * v * (6.0 * std::f64::consts::PI.powi(2) * e.rest_density / atom).cbrt();
        let top = 3.0 * K_B / atom;
        // Written with exp(-y), and stopped where nothing is left to add, so
        // that it holds to absolute zero.
        let cv = |t: f64| { let x = theta / t; let to = x.min(60.0); let n = 600; (0..n).map(|i| { let y = (i as f64 + 0.5) * to / n as f64; let q = (-y).exp(); y.powi(4) * q / (1.0 - q).powi(2) }).sum::<f64>() * to / n as f64 * 3.0 * top / x.powi(3) };
        let mut warm = vec![0.0];
        for i in 0..p.melting_point as usize { warm.push(warm[i] + cv(i as f64 + 0.5)); }
        Rock { rho: e.rest_density, k: e.bulk_modulus, stiffening: e.stiffening, g, gamma: p.expansion * e.bulk_modulus / (e.rest_density * top), yields: mat.yield_stress(), mu: 1.0 / (3.0 * 3f64.sqrt()), melt: p.melting_point, fuse: heat_of_fusion(&p), boil: p.boiling_point, vapour: heat_of_vaporisation(&p), c: top, conducts: [(phys::chem::Phase::Solid, 300.0), (phys::chem::Phase::Solid, 1500.0), (phys::chem::Phase::Liquid, 2000.0)].map(|(f, t)| phys::transport::conductivity(&p, f, t)), warm, mat }
    }
    /// Temperature, how much has melted, how much would boil, from its heat.
    fn read(&self, u: f64) -> (f64, f64, f64) {
        let full = *self.warm.last().unwrap();
        if u < full { let i = self.warm.partition_point(|x| *x <= u.max(0.0)).max(1); let (a, b) = (self.warm[i - 1], self.warm[i.min(self.warm.len() - 1)]); return (i as f64 - 1.0 + if b > a { (u.max(0.0) - a) / (b - a) } else { 0.0 }, 0.0, 0.0); }
        let u = u - full;
        if u < self.fuse { return (self.melt, u / self.fuse, 0.0) }
        let u = u - self.fuse;
        let to = self.c * (self.boil - self.melt);
        if u < to { return (self.melt + u / self.c, 1.0, 0.0) }
        (self.boil, 1.0, ((u - to) / self.vapour).min(1.0))
    }
    /// Its heat, and its pressure. The density it rests at is 300 K's, so heat
    /// pushes by how far it is from that. Broken rock opens rather than
    /// stretches, so past where it would push no more it stores no more.
    fn split(&self, x: &Bit) -> (f64, f64) {
        let bent = x.s.iter().map(|q| q * q).sum::<f64>() / (4.0 * self.g * x.rho);
        let push = |q: f64| self.gamma * self.rho * (q - self.warm[300]);
        if pores() { let q = (x.u - bent - self.spring(x.rho / x.full)).max(0.0); return (q, x.full * (self.cold(x.rho / x.full) + push(q))) }
        let mut q = x.u - bent - self.spring(x.rho);
        if x.broken { for _ in 0..4 {
            let open = self.rho * (1.0 - self.stiffening * push(q) / self.k).max(0.05).powf(1.0 / self.stiffening);
            q = x.u - bent - self.spring(x.rho.max(open));
        } }
        (q.max(0.0), self.cold(x.rho) + push(q.max(0.0)))
    }
    /// Broken rock that is let go opens, and does not stretch; and what has opened
    /// closes as the pressure on it asks, and gives nothing back.
    fn give(&self, x: &mut Bit) {
        let at = |full: f64, x: &Bit| { let y = Bit { full, ..*x }; self.split(&y) };
        let (q, p) = at(x.full, x);
        let (low, high) = if p < 0.0 && x.broken { (0.01f64.min(x.full), x.full) } else if x.full < 1.0 {
            // At the grains' own heat, as `settle` has their strength.
            let (t, melt, _) = self.read(q);
            let y = self.yields * self.mat.strength_at(t) * (1.0 - melt);
            if p <= y * closes(x.full) { return }
            let (mut lo, mut hi) = (x.full, 1.0);
            for _ in 0..60 { let m = 0.5 * (lo + hi); if at(m, x).1 > y * closes(m) { lo = m } else { hi = m } }
            // Closed to the last digit is whole.
            x.full = if hi > 1.0 - 1e-12 { 1.0 } else { hi };
            return
        } else { return };
        let (mut lo, mut hi) = (low, high);
        for _ in 0..60 { let m = 0.5 * (lo + hi); if at(m, x).1 < 0.0 { hi = m } else { lo = m } }
        x.full = lo;
    }
    fn cold(&self, rho: f64) -> f64 { self.k / self.stiffening * ((rho / self.rho).powf(self.stiffening) - 1.0) }
    /// Energy stored by squeezing or stretching from rest, J/kg.
    fn spring(&self, rho: f64) -> f64 { let (n, x) = (self.stiffening, rho / self.rho); self.k / (n * self.rho) * ((x.powf(n - 1.0) - 1.0) / (n - 1.0) + 1.0 / x - 1.0) }
}

#[derive(Clone, Copy)]
struct Bit { rho: f64, u: f64, s: M, broken: bool, weld: bool, runny: bool, of: u8, size: f64, t: f64, melt: f64, vap: f64, p: f64, damped: f64, full: f64, flow: M }

fn shear(s: &M) -> f64 { (1.5 * s.iter().map(|x| x * x).sum::<f64>()).sqrt() }

fn step(b: &mut Vec<Body>, x: &mut [Bit], rock: &Rock, h: f64, still: f64) -> f64 {
    let n = b.len();
    let fastest = b.iter().zip(x.iter()).map(|(b, _)| b.vel.norm()).fold(0.0, f64::max);
    let squeeze = x.iter().map(|x| x.rho).fold(rock.rho, f64::max) / rock.rho;
    let sound = ((rock.k * squeeze.powf(rock.stiffening - 1.0) + 4.0 / 3.0 * rock.g) / rock.rho).sqrt();
    let dt = 0.25 * h / (sound + 0.5 * fastest);
    let tree = Octree::build(b, GravityParams { theta: opening(b.len()), softening: 0.3 * h, retarded: false, post_newtonian: false, quadrupole: true });
    let grid = NeighbourGrid::build(b, 2.0 * h);
    let (bb, xx): (&[Body], &[Bit]) = (b, x);
    let near: Vec<Vec<(u32, Vec3)>> = spread(n, Vec::new, |nb: &mut Vec<u32>, i| {
        grid.neighbours(bb[i].pos, nb);
        nb.iter().filter_map(|&j| { let d = bb[i].pos - bb[j as usize].pos; let r = d.norm(); (j as usize != i && r > 0.0 && r < 2.0 * h).then(|| (j, d.scale(kernel_grad(r, h) / r))) }).collect()
    });
    let pull = |i: usize| -> M { let (x, r2) = (&xx[i], xx[i].rho * xx[i].rho); let mut m = x.s; for k in [0, 4, 8] { m[k] -= x.p; } m.map(|q| q / r2) };
    let push: Vec<M> = (0..n).map(pull).collect();
    let visc = |i: usize, j: usize| -> f64 {
        let (d, v) = (bb[i].pos - bb[j].pos, bb[i].vel - bb[j].vel);
        let mut vr = v.dot(d);
        if vr >= 0.0 { return 0.0 }
        let n = rock.stiffening;
        if jump() > 0 {
            // How the flow about each says the two should close. Two rocks that
            // first touch know nothing of each other's, and it is all jump.
            let (a, b) = (d.dot(on(&xx[i].flow, d)), d.dot(on(&xx[j].flow, d)));
            let trust = if jump() == 1 { 1.0 } else if a * b <= 0.0 { 0.0 } else { 4.0 * a * b / (a + b).powi(2) };
            // **Chosen, and held to `SLABS`:** twice the sound's part, and no
            // trust in bits pressed closer than they lie at rest. Cut without these,
            // the jump made 0.56 to 0.73 of a 12 km/s shock's heat and left it ringing.
            static K: std::sync::OnceLock<[f64; 3]> = std::sync::OnceLock::new();
            let k = K.get_or_init(|| [env("LIN", 2.0), env("QUAD", 1.0), env("CLOSE", 1.0)]);
            let near = d.norm() / h * 1.3;
            let trust = trust * if k[2] > 0.0 && near < k[2] { (-((near - k[2]) / 0.2).powi(2)).exp() } else { 1.0 };
            vr = (vr - 0.5 * trust * (a + b)).clamp(vr, 0.0);
            // A shock's own pressure: rho c dv + rho (n + 1)/4 dv^2.
            let mu = h * vr / (d.norm2() + 0.01 * h * h);
            return damp() * (-k[0] * sound * mu + k[1] * 0.25 * (n + 1.0) * mu * mu) / (0.5 * (xx[i].rho + xx[j].rho));
        }
        let mu = h * vr / (d.norm2() + 0.01 * h * h);
        damp() * (-sound * mu + 2.0 * mu * mu) / (0.5 * (xx[i].rho + xx[j].rho))
    };
    // Two rocks that touch push and rub; they hold together only where both
    // have melted. The pull of one on the other is dropped from force and heat.
    let apart = |i: usize, j: usize, w: Vec3| xx[i].of != xx[j].of && !(xx[i].weld && xx[j].weld) && (on(&push[i], w) + on(&push[j], w)).dot(bb[i].pos - bb[j].pos) < 0.0;
    let own: Vec<Vec3> = spread(n, || (), |_, i| near[i].iter().fold(Vec3::ZERO, |a, (j, w)| {
        let j = *j as usize; let q = visc(i, j);
        let f = if apart(i, j, *w) { Vec3::ZERO } else { on(&push[i], *w) + on(&push[j], *w) };
        a + (f - w.scale(q)).scale(bb[j].mass)
    }));
    let acc: Vec<Vec3> = { let own = &own; spread(n, || tree.clone(), |t, i| if weighs() { own[i] + t.acceleration(bb[i].pos, bb[i].vel, i as i32) } else { own[i] }) };
    let next: Vec<Bit> = { let acc = &acc; spread(n, || (), |_, i| {
        let mid = |i: usize| bb[i].vel + acc[i].scale(0.5 * dt);
        let (mut l, mut fix, mut du, mut damped) = ([0.0; 9], [0.0; 9], 0.0, 0.0);
        for (j, w) in &near[i] {
            let j = *j as usize;
            let v = mid(j) - mid(i);
            let vol = bb[j].mass / xx[j].rho;
            let (a, c) = (outer(v, *w), outer(bb[j].pos - bb[i].pos, *w));
            for k in 0..9 { l[k] += a[k] * vol; fix[k] += c[k] * vol; }
            damped -= 0.5 * bb[j].mass * visc(i, j) * v.dot(*w);
            du += bb[j].mass * (if apart(i, j, *w) { 0.0 } else { v.dot(on(&push[i], *w)) } - 0.5 * visc(i, j) * v.dot(*w)) ;
        }
        let mut x = xx[i];
        // The gradient made exact for a turning or straining rock.
        let l = match inverse(&fix) { Some(f) => mul(&l, &f), None => l };
        x.flow = l;
        let div = -(l[0] + l[4] + l[8]);
        x.rho = (x.rho * (1.0 + div * dt)).clamp(0.3 * rock.rho, 6.0 * rock.rho);
        let mut e = [0.0; 9]; let mut w = [0.0; 9];
        for r in 0..3 { for c in 0..3 { e[3 * r + c] = 0.5 * (l[3 * r + c] + l[3 * c + r]); w[3 * r + c] = 0.5 * (l[3 * r + c] - l[3 * c + r]); } }
        for k in [0, 4, 8] { e[k] += div / 3.0; }
        let (a, c) = (mul(&w, &x.s), mul(&x.s, &w));
        for k in 0..9 { x.s[k] += dt * (2.0 * rock.g * e[k] + a[k] - c[k]); }
        x.u += du * dt;
        x.damped += damped * dt;
        settle(&mut x, rock);
        x
    }) };
    for i in 0..n {
        b[i].vel = (b[i].vel + acc[i].scale(dt)).scale(1.0 - (still * dt).min(1.0));
        let v = b[i].vel;
        b[i].pos += v.scale(dt);
    }
    x.copy_from_slice(&next);
    dt
}

/// What a piece can bear as it now is, and what gives if it is asked for more.
fn settle(x: &mut Bit, rock: &Rock) {
    if pores() { rock.give(x); }
    let (q, p) = rock.split(x);
    (x.t, x.melt, x.vap) = rock.read(q);
    // Melt that has wholly set is whole rock, in the shape it had come to.
    if x.runny && x.melt <= 0.0 { x.broken = false; x.runny = false; }
    if x.melt >= 1.0 { x.broken = true; x.weld = true; x.runny = true; }
    let hot = rock.mat.strength_at(x.t) * (1.0 - x.melt);
    let whole = rock.mat.strength_of(x.size, x.t) * (1.0 - x.melt);
    let cap = rock.yields * hot;
    let s = shear(&x.s);
    if unbreaking() && x.melt <= 0.0 { x.p = p; return; }
    if !x.broken && (p < -whole || s > (whole + rock.mu * p.max(0.0)).min(cap).max(whole)) { x.broken = true; }
    let bears = if x.broken { (rock.mu * p.max(0.0)).min(cap) } else { (whole + rock.mu * p.max(0.0)).min(cap).max(whole) };
    if s > bears { let k = if s > 0.0 { bears / s } else { 0.0 }; for q in x.s.iter_mut() { *q *= k; } }
    if pores() && x.broken { rock.give(x); }
    x.p = if x.broken { rock.split(x).1.max(0.0) } else { p };
}

fn energy(b: &[Body], x: &[Bit], h: f64) -> f64 {
    let mut t = Octree::build(b, GravityParams { theta: 0.3, softening: 0.3 * h, retarded: false, post_newtonian: false, quadrupole: true });
    b.iter().zip(x).map(|(b, x)| b.mass * (0.5 * b.vel.norm2() + x.u)).sum::<f64>() + if weighs() { t.potential_energy(b) } else { 0.0 }
}

fn shape(b: &[Body], who: &[usize]) -> [f64; 3] {
    let m: f64 = who.iter().map(|&i| b[i].mass).sum();
    let c = who.iter().fold(Vec3::ZERO, |a, &i| a + b[i].pos.scale(b[i].mass / m));
    let mut t = [0.0; 9];
    for &i in who { let d = b[i].pos - c; let o = outer(d, d); for k in 0..9 { t[k] += o[k] * b[i].mass / m; } }
    // Eigenvalues of a symmetric 3x3, closed form.
    let q = (t[0] + t[4] + t[8]) / 3.0;
    let p = ((t[0] - q).powi(2) + (t[4] - q).powi(2) + (t[8] - q).powi(2) + 2.0 * (t[1] * t[1] + t[2] * t[2] + t[5] * t[5])) / 6.0;
    let p = p.sqrt().max(1e-300);
    let mut a = t; for k in [0, 4, 8] { a[k] -= q; } let a = a.map(|x| x / p);
    let r = (a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) + a[2] * (a[3] * a[7] - a[4] * a[6])) / 2.0;
    let f = r.clamp(-1.0, 1.0).acos() / 3.0;
    let (hi, lo) = (q + 2.0 * p * f.cos(), q + 2.0 * p * (f + 2.0943951023931953).cos());
    [hi, 3.0 * q - hi - lo, lo].map(|x| (5.0 * x.max(0.0)).sqrt())
}

/// What came of a hit, for the disc to carry on with: mass (kg), place and
/// velocity from the centre of mass, one line a piece.
///
/// A piece is bits that touch, and whatever is bound to it. **Chosen:** rock
/// that gets away in bits finer than `FLOOR` (kg) is gathered into rocks of about
/// that mass by which way it flies; less than one such rock's worth in all is
/// counted as fallen back on the biggest.
fn pieces(b: &[Body], h: f64) {
    let floor = env("FLOOR", 0.0);
    let grid = NeighbourGrid::build(b, 1.5 * h);
    let mut g = vec![false; b.len()]; let mut sets: Vec<(f64, Vec3, Vec3)> = Vec::new(); let mut nb = Vec::new();
    let join = |a: (f64, Vec3, Vec3), c: (f64, Vec3, Vec3)| { let m = a.0 + c.0; (m, (a.1.scale(a.0) + c.1.scale(c.0)).scale(1.0 / m), (a.2.scale(a.0) + c.2.scale(c.0)).scale(1.0 / m)) };
    for i in 0..b.len() { if g[i] { continue; } g[i] = true; let mut todo = vec![i]; let mut s = (0.0, Vec3::ZERO, Vec3::ZERO); while let Some(i) = todo.pop() { s = join(s, (b[i].mass, b[i].pos, b[i].vel)); grid.neighbours(b[i].pos, &mut nb); for &j in &nb { let j = j as usize; if !g[j] && (b[i].pos - b[j].pos).norm() < 1.5 * h { g[j] = true; todo.push(j); } } } sets.push(s); }
    sets.sort_by(|a, b| b.0.total_cmp(&a.0));
    // Small pieces go to what holds them most tightly, if anything does.
    let mut big: Vec<_> = sets.iter().copied().filter(|s| s.0 >= floor).collect();
    if big.is_empty() { big.push(sets[0]); }
    let cores = big.clone();
    let mut loose = vec![];
    for s in sets.iter().skip(big.len()) {
        let hold = |c: &(f64, Vec3, Vec3)| 0.5 * (c.2 - s.2).norm2() - G * (c.0 + s.0) / (c.1 - s.1).norm();
        let k = (0..cores.len()).min_by(|&i, &j| hold(&cores[i]).total_cmp(&hold(&cores[j]))).unwrap();
        if hold(&cores[k]) < 0.0 { big[k] = join(big[k], *s); } else { loose.push(*s); }
    }
    let free: f64 = loose.iter().map(|s| s.0).sum();
    let n = if floor > 0.0 { ((free / floor) as usize).min(8) } else { 0 };
    if n == 0 { for s in loose { big[0] = join(big[0], s); } }
    else {
        let mut mid: Vec<Vec3> = (0..n).map(|k| loose[k * loose.len() / n].2).collect();
        let mut own = vec![0; loose.len()];
        for _ in 0..30 {
            for (o, s) in own.iter_mut().zip(&loose) { *o = (0..n).min_by(|&i, &j| (mid[i] - s.2).norm2().total_cmp(&(mid[j] - s.2).norm2())).unwrap(); }
            for k in 0..n { let s = loose.iter().zip(&own).filter(|(_, o)| **o == k).fold((0.0, Vec3::ZERO, Vec3::ZERO), |a, (s, _)| join(a, *s)); if s.0 > 0.0 { mid[k] = s.2; } }
        }
        for k in 0..n { let s = loose.iter().zip(&own).filter(|(_, o)| **o == k).fold((0.0, Vec3::ZERO, Vec3::ZERO), |a, (s, _)| join(a, *s)); if s.0 > 0.0 { big.push(s); } }
    }
    for s in &big { println!("PIECE {:e} {:e} {:e} {:e} {:e} {:e} {:e}", s.0, s.1.x, s.1.y, s.1.z, s.2.x, s.2.y, s.2.z); }
    println!("FREE {:e}", free.max(0.0));
}

fn say(t: f64, b: &[Body], x: &[Bit], h: f64, e0: f64) {
    let grid = NeighbourGrid::build(b, 1.5 * h);
    let mut g = vec![usize::MAX; b.len()]; let mut sets: Vec<Vec<usize>> = Vec::new(); let mut nb = Vec::new();
    for i in 0..b.len() { if g[i] != usize::MAX { continue; } let k = sets.len(); let mut todo = vec![i]; g[i] = k; let mut got = vec![]; while let Some(i) = todo.pop() { got.push(i); grid.neighbours(b[i].pos, &mut nb); for &j in &nb { let j = j as usize; if g[j] == usize::MAX && (b[i].pos - b[j].pos).norm() < 1.5 * h { g[j] = k; todo.push(j); } } } sets.push(got); }
    sets.sort_by_key(|s| std::cmp::Reverse(s.len()));
    let n = b.len() as f64;
    let mean = |f: &dyn Fn(&Bit) -> f64| x.iter().map(|x| f(x)).sum::<f64>() / n;
    let a = shape(b, &sets[0]);
    if sets.len() > 1 && sets[1].len() > 9 {
        let sum = |s: &[usize]| { let m: f64 = s.iter().map(|&i| b[i].mass).sum(); (m, s.iter().fold(Vec3::ZERO, |a, &i| a + b[i].pos.scale(b[i].mass / m)), s.iter().fold(Vec3::ZERO, |a, &i| a + b[i].vel.scale(b[i].mass / m))) };
        let ((m1, p1, v1), (m2, p2, v2)) = (sum(&sets[0]), sum(&sets[1]));
        let e = 0.5 * (v1 - v2).norm2() - G * (m1 + m2) / (p1 - p2).norm();
        println!("            the two biggest: {:.0} km apart at {:.0} m/s, {}", (p1 - p2).norm() / 1e3, (v1 - v2).norm(), if e < 0.0 { "will fall back together" } else { "gone for good" });
    }
    println!("{:>7.2} h  pieces {:>4}  biggest {:.3} {:.3} of the mass  shape 1 : {:.2} : {:.2}  T {:.0} hottest {:.0} K  melted {:.3}  cracked {:.2}  boiling {:.4}  energy {:+.1e}", t / 3600.0, sets.len(), sets[0].len() as f64 / n, sets.get(1).map_or(0.0, |s| s.len() as f64 / n), a[1] / a[0], a[2] / a[0], mean(&|x| x.t), x.iter().map(|x| x.t).fold(0.0, f64::max), mean(&|x| x.melt), mean(&|x| x.broken as u8 as f64), mean(&|x| x.vap), (energy(b, x, h) - e0) / e0.abs());
}

/// Two flat slabs of the rock, face to face: `SLABS` bits thick each, `SPEED`
/// (m/s) between them. What is behind a shock follows from what goes in and what
/// comes out (Rankine and Hugoniot), whatever the damping: each kilogram gains
/// half the square of the speed it lost. Read in the middle, before the edges are heard of.
fn slabs(rock: &Rock, thick: i64, speed: f64) {
    let (gap, up) = (1.0 / thick as f64, 0.5 * speed);
    let (h, wide) = (1.3 * gap, (1.25 * thick as f64) as i64);
    let u = rock.warm[300];
    let (mut b, mut x) = (vec![], vec![]);
    for i in -thick..thick { for j in -wide..=wide { for l in -wide..=wide {
        let of = if i < 0 { 1 } else { 2 };
        b.push(Body { pos: v3(i as f64 + 0.5, j as f64, l as f64).scale(gap), vel: v3(if i < 0 { up } else { -up }, 0.0, 0.0), mass: gap.powi(3) * rock.rho, radius: 0.62 * gap, kind: BodyKind::Grain, ..Default::default() });
        x.push(Bit { rho: rock.rho, u, s: [0.0; 9], broken: false, weld: false, runny: false, of, size: 1.0, t: 300.0, melt: 0.0, vap: 0.0, p: 0.0, damped: 0.0, full: 1.0, flow: [0.0; 9] });
    } } }
    // By hand: the squeeze at which the pressure that stops it is the rock's own.
    let gain = 0.5 * up * up;
    let own = |rho: f64| rock.cold(rho) + rock.gamma * rock.rho * (gain - rock.spring(rho)).max(0.0);
    let asks = |rho: f64| up * up / (1.0 / rock.rho - 1.0 / rho);
    let (mut lo, mut hi) = (rock.rho * (1.0 + 1e-9), rock.rho * 6.0);
    for _ in 0..200 { let m = 0.5 * (lo + hi); if own(m) < asks(m) { lo = m } else { hi = m } }
    let front = up / (1.0 - rock.rho / lo);
    let from: Vec<Vec3> = b.iter().map(|b| b.pos).collect();
    let end = 0.7 / front;
    let (mut t, e0) = (0.0, energy(&b, &x, h));
    while t < end { t += step(&mut b, &mut x, rock, h, 0.0); }
    let core = |d: f64, e: f64| -> Vec<usize> { (0..b.len()).filter(|&i| { let p = from[i]; p.y.abs() < 0.3 && p.z.abs() < 0.3 && p.x.abs() >= d && p.x.abs() < e }).collect() };
    let mean = |who: &[usize], f: &dyn Fn(usize) -> f64| who.iter().map(|&i| f(i)).sum::<f64>() / who.len() as f64;
    let who = core(0.2, 0.45);
    let g = mean(&who, &|i| x[i].u - u);
    let sd = mean(&who, &|i| (x[i].u - u - g).powi(2)).sqrt();
    // Where the speed has halved, for how fast the shock goes.
    let at = (0..thick).rev().find(|&k| { let w = core(k as f64 * gap, (k + 1) as f64 * gap); mean(&w, &|i| b[i].vel.x.abs()) < 0.5 * up }).map_or(f64::NAN, |k| (k + 1) as f64 * gap / t);
    println!("SLABS | {} km/s | {} thick | {} bits | gained over what it must {:.3}, scatter {:.3} | heat {:.3e} by hand {:.3e} | squeezed {:.3} by hand {:.3} | pressure {:.1} GPa by hand {:.1} | shock {:.2} km/s by hand {:.2} | left moving {:.4} | at the meeting {:.3} | damped {:.3} of the gain | energy {:+.0e}",
        speed / 1e3, thick, b.len(), g / gain, sd / gain, mean(&who, &|i| rock.split(&x[i]).0 - u), gain - rock.spring(lo), mean(&who, &|i| x[i].rho / rock.rho), lo / rock.rho, mean(&who, &|i| x[i].p) / 1e9, asks(lo) / 1e9, at / 1e3, front / 1e3, mean(&who, &|i| b[i].vel.norm()) / up, mean(&core(0.0, 0.1), &|i| x[i].u - u) / gain, mean(&who, &|i| x[i].damped) / g, (energy(&b, &x, h) - e0) / e0);
}

fn main() {
    let (m1, m2) = (env("MASS1", 0.0125) * 5.972e24, env("MASS2", 0.0125) * 5.972e24);
    let count = env("COUNT", 4000.0);
    WEIGHT.store(env("WEIGHT", 1.0) > 0.0, std::sync::atomic::Ordering::Relaxed);
    let rock = Rock::silica((0.75 * m1 / (std::f64::consts::PI * 2644.0)).cbrt());
    println!("conducts {:.2} W/m/K solid at 300 K, {:.2} at 1500 K, {:.2} melted", rock.conducts[0], rock.conducts[1], rock.conducts[2]);
    println!("rest {:.0} kg/m3  bulk {:.2e}  shear {:.2e}  Grueneisen {:.2}  heat at 300 K {:.0} J/kg/K  yield {:.1e} Pa", rock.rho, rock.k, rock.g, rock.gamma, rock.warm[301] - rock.warm[300], rock.yields);
    assert!(rock.warm.iter().all(|x| x.is_finite()));
    if env("SLABS", 0.0) > 0.0 { return slabs(&rock, env("SLABS", 0.0) as i64, env("SPEED", 12000.0)); }
    let gap = ((m1 + m2) / count / rock.rho).cbrt();
    let h = 1.3 * gap;
    let axes: Vec<f64> = std::env::var("SHAPE").unwrap_or("1,1,1".into()).split(',').map(|x| x.parse().unwrap()).collect();
    let make = |m: f64, of: u8| -> (Vec<Body>, Vec<Bit>) {
        let r = (0.75 * m / (std::f64::consts::PI * rock.rho * axes[0] * axes[1] * axes[2])).cbrt();
        let k = (r * axes[0].max(axes[1]).max(axes[2]) / gap).ceil() as i64;
        let mut b = vec![];
        for i in -k..=k { for j in -k..=k { for l in -k..=k { let p = v3(i as f64 + 0.25, j as f64 + 0.13, l as f64 + 0.37).scale(gap); if (p.x / axes[0]).powi(2) + (p.y / axes[1]).powi(2) + (p.z / axes[2]).powi(2) < r * r { b.push(Body { pos: p, mass: gap.powi(3) * rock.rho, radius: 0.62 * gap, kind: BodyKind::Grain, ..Default::default() }); } } } }
        // The bits that fall inside are not quite the rock's mass: draw them out
        // a little, so that the rock weighs what it should.
        let each = m / b.len() as f64;
        let draw = (each / rock.rho).cbrt() / gap;
        for b in b.iter_mut() { b.mass = each; b.pos = b.pos.scale(draw); b.radius *= draw; }
        let u = rock.warm[env("T0", 300.0) as usize];
        let fresh = Bit { rho: rock.rho, u, s: [0.0; 9], broken: false, weld: false, runny: false, of, size: r, t: env("T0", 300.0), melt: 0.0, vap: 0.0, p: 0.0, damped: 0.0, full: 1.0, flow: [0.0; 9] };
        let mut x = vec![fresh; b.len()];
        // Let it take its own weight, held back so that it does not ring.
        let ring = 2.0 * r / (rock.k / rock.rho).sqrt();
        let (mut t, mut k) = (0.0, 0);
        while t < 6.0 * ring { t += step(&mut b, &mut x, &rock, h, 1.0 / ring); k += 1; }
        // As cool as it began, with the squeeze and the load it now carries.
        for x in x.iter_mut() { x.damped = 0.0; x.u = u + rock.spring(x.rho) + x.s.iter().map(|q| q * q).sum::<f64>() / (4.0 * rock.g * x.rho); settle(x, &rock); }
        let all: Vec<usize> = (0..b.len()).collect();
        let a = shape(&b, &all);
        println!("rock {of}: {} bits, radius {:.0} km, after its own weight ({k} steps): shape 1 : {:.2} : {:.2}, cracked {:.2}, densest {:.0}", b.len(), r / 1e3, a[1] / a[0], a[2] / a[0], x.iter().filter(|x| x.broken).count() as f64 / b.len() as f64, x.iter().map(|x| x.rho).fold(0.0, f64::max));
        for b in b.iter_mut() { b.vel = Vec3::ZERO; }
        (b, x)
    };
    let (mut b, mut x) = make(m1, 1);
    if m2 > 0.0 {
        let (mut c, y) = make(m2, 2);
        let (r1, r2) = (x[0].size, y[0].size);
        let a = env("ANGLE", 45.0).to_radians();
        let touch = r1 * axes[0] + r2 * axes[0];
        // `NEAR`: how far apart `SPEED` and `ANGLE` are given at, in the two
        // radii: 1 is touching, more is a pass. `FROM`: how far back to begin,
        // in the same, so that each rock feels the other's pull come on.
        let near = touch * env("NEAR", 1.0);
        let far = (touch + 1.5 * h).max(near * 1.0001).max(touch * env("FROM", 1.0));
        let v = env("SPEED", 2400.0);
        let (mut pos, mut vel) = (v3(far * a.cos(), far * a.sin(), 0.0), v3(-v, 0.0, 0.0));
        // `SPEED` and `ANGLE` are as they touch, and the bits need a gap to
        // begin with: so back along the pair's own path, to where they were.
        if weighs() {
            let (gm, r0) = (G * (m1 + m2), near);
            let (mut p, mut u) = (v3(r0 * a.cos(), r0 * a.sin(), 0.0), v3(v, 0.0, 0.0));
            let dt = 1e-4 * r0 / v.max((gm / r0).sqrt());
            let pull = |p: Vec3| p.scale(-gm / p.norm().powi(3));
            while p.norm() < far { u += pull(p).scale(0.5 * dt); p += u.scale(dt); u += pull(p).scale(0.5 * dt); if p.dot(u) < 0.0 { break; } }
            pos = p; vel = u.scale(-1.0);
        }
        for b in c.iter_mut() { b.pos += pos; b.vel += vel; }
        b.extend(c); x.extend(y);
    }
    // How deep a hit's heat goes: `DEPTH=1`, spheres.
    if env("DEPTH", 0.0) > 0.0 {
        let (r1, r2, v) = (x[0].size, x[x.len() - 1].size, env("SPEED", 2400.0));
        let a = env("ANGLE", 45.0).to_radians();
        let n = v3(a.cos(), a.sin(), 0.0);
        let deep: Vec<f64> = b.iter().zip(&x).map(|(b, x)| if x.of == 1 { r1 - b.pos.dot(n) } else { b.pos.dot(n) - r1 - 1.5 * h }).collect();
        let q0: Vec<f64> = x.iter().map(|x| rock.split(x).0).collect();
        let part = |b: &[Body]| { let m: f64 = b.iter().map(|b| b.mass).sum(); let p = b.iter().fold(Vec3::ZERO, |a, b| a + b.vel.scale(b.mass)); b.iter().map(|b| 0.5 * b.mass * b.vel.norm2()).sum::<f64>() - 0.5 * p.norm2() / m };
        let (k0, e0) = (part(&b), energy(&b, &x, h));
        let sound = (rock.k / rock.rho).sqrt();
        let end = 1.5 * h * a.cos().max(0.3) / v + env("LAST", 6.0) * r1.max(r2) / sound;
        // How fast the two come together, along the line between them: a hit is over when that has settled.
        let closing = |b: &[Body], x: &[Bit]| { let of = |w: u8| { let (mut m, mut p) = (0.0, Vec3::ZERO); for (b, x) in b.iter().zip(x) { if x.of == w { m += b.mass; p += b.vel.scale(b.mass); } } p.scale(1.0 / m) }; (of(1) - of(2)).dot(n) };
        let cracked = |x: &[Bit]| x.iter().filter(|x| x.broken).count() as f64 / x.len() as f64;
        let (mut t, mut told, met) = (0.0, 0.0, end - env("LAST", 6.0) * r1.max(r2) / sound);
        while t < end {
            t += step(&mut b, &mut x, &rock, h, 0.0);
            if env("TELL", 0.0) > 0.0 && t >= told { println!("  {:+.2} radii over sound: closing {:+.4} of what it was, cracked {:.3}", (t - met) * sound / r1.max(r2), closing(&b, &x) / v, cracked(&x)); told += end / 24.0; }
        }
        let hot: f64 = b.iter().zip(&x).zip(&q0).map(|((b, x), q)| b.mass * (rock.split(x).0 - q)).sum();
        println!("HOLES | {:.4} of the space at most in one bit, {:.4} over all", 1.0 - x.iter().map(|x| x.full).fold(1.0, f64::min), 1.0 - b.len() as f64 / x.iter().map(|x| 1.0 / x.full).sum::<f64>());
        println!("AFTER | closing {:+.4} of what it was | cracked {:.3} | heat {:.4} of the motion | damping's {:.3} of that", closing(&b, &x) / v, cracked(&x), hot / k0, b.iter().zip(&x).map(|(b, x)| b.mass * x.damped).sum::<f64>() / hot);
        let q: Vec<f64> = x.iter().zip(&q0).zip(&b).map(|((x, q), b)| b.mass * (rock.split(x).0 - q)).collect();
        let all: f64 = q.iter().sum();
        let half = |of: u8, f: f64, r: f64| { let mut o: Vec<usize> = (0..q.len()).filter(|&i| x[i].of == of).collect(); o.sort_by(|&i, &j| deep[i].total_cmp(&deep[j])); let sum: f64 = o.iter().map(|&i| q[i]).sum(); let mut s = 0.0; for i in o { s += q[i]; if s >= f * sum { return deep[i] / r } } f64::NAN };
        let share: f64 = (0..q.len()).filter(|&i| x[i].of == 2).map(|i| q[i]).sum::<f64>() / all;
        println!("DEPTH | {:.0e} : {:.0e} | {:.1} | {:.2} | {:.0} | {} | {:.3} | {:.2} | {:.2} | {:.2} | {:.2} | {:.2} | {:.3} | {:.3} | {:+.0e} |", r1, r2, v / 1e3, v / sound, env("ANGLE", 45.0), b.len(), 1.0 - part(&b) / k0, all / (k0 - part(&b)), half(1, 0.5, r1), half(1, 0.9, r1), half(2, 0.5, r2), half(2, 0.9, r2), share, h / 1.3 / r1.min(r2), (energy(&b, &x, h) - e0) / k0);
        return;
    }
    let m: f64 = b.iter().map(|b| b.mass).sum();
    let (p, v) = b.iter().fold((Vec3::ZERO, Vec3::ZERO), |a, b| (a.0 + b.pos.scale(b.mass / m), a.1 + b.vel.scale(b.mass / m)));
    for b in b.iter_mut() { b.pos -= p; b.vel -= v; }
    let e0 = energy(&b, &x, h);
    let heat = |x: &[Bit]| x.iter().map(|x| rock.split(x).0).sum::<f64>() / x.len() as f64;
    let (heat0, sound0) = (heat(&x), x.iter().filter(|x| !x.broken).count());
    let end = env("HOURS", 12.0) * 3600.0;
    let mut out = std::env::var("OUT").ok().map(|f| std::io::BufWriter::new(std::fs::File::create(f).unwrap()));
    let (mut t, mut said, mut next, began) = (0.0, 0.0, 0.0, std::time::Instant::now());
    let limit = env("MINUTES", 1e9) * 60.0;
    while t < end && began.elapsed().as_secs_f64() < limit {
        if t >= said { say(t, &b, &x, h, e0); said += end / 10.0; }
        if t >= next { next += end / env("FRAMES", 240.0); if let Some(f) = out.as_mut() {
            f.write_all(&(t as f32).to_le_bytes()).unwrap(); f.write_all(&(b.len() as u32).to_le_bytes()).unwrap();
            for (b, x) in b.iter().zip(&x) { for q in [b.pos.x, b.pos.y, b.pos.z, b.radius, x.t, x.melt, x.broken as u8 as f64, x.of as f64] { f.write_all(&(q as f32).to_le_bytes()).unwrap(); } }
        } }
        t += step(&mut b, &mut x, &rock, h, 0.0);
        assert!(x.iter().all(|x| x.u.is_finite() && x.rho.is_finite()) && b.iter().all(|b| b.pos.norm().is_finite()), "a value stopped being a number at {t} s");
    }
    say(t, &b, &x, h, e0);
    println!("HEATED {:.4e} J/kg, newly cracked {:.3}", heat(&x) - heat0, (sound0 as f64 - x.iter().filter(|x| !x.broken).count() as f64) / x.len() as f64);
    // **A stand-in for the long wait between hits**, not a law of cooling: a
    // crust is some 0.4 m thick after 8 hours and 3 km after 50,000 years, so nothing
    // sets while a hit lasts. Heat is drawn off everywhere over `COOL` hours
    // instead, and `AFTER` hours more show whether the shape then holds.
    let cool = env("COOL", 0.0) * 3600.0;
    if cool > 0.0 {
        let (from, cold) = (t, rock.warm[300]);
        while t < from + cool {
            let dt = step(&mut b, &mut x, &rock, h, 0.0);
            for x in x.iter_mut() { let q = rock.split(x).0; x.u -= (q - cold).max(0.0) * (8.0 * dt / cool).min(1.0); settle(x, &rock); }
            t += dt;
        }
        let e = energy(&b, &x, h);
        println!("cooled: {:.2} of it had melted and set", x.iter().filter(|x| x.weld && !x.runny).count() as f64 / x.len() as f64);
        say(t, &b, &x, h, e);
        let end = t + env("AFTER", 2.0) * 3600.0;
        while t < end { t += step(&mut b, &mut x, &rock, h, 0.0); }
        say(t, &b, &x, h, e);
    }
    if env("FLOOR", 0.0) > 0.0 { pieces(&b, h); println!("MELT {:.4}", x.iter().map(|x| x.melt).sum::<f64>() / x.len() as f64); }
    println!("took {:.0?}", began.elapsed());
}
