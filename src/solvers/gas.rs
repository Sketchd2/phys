//! A gas pressing on itself, and under its own weight where it is large enough to have
//! one.
//!
//! One law at every size (`docs/PLAY.md` Phase 6, item 21; the owner, 2026-12-31: "these gas rules
//! should be fairly universal"). Before it a gas had its pressure below ten kilometres and
//! no weight, and its weight above and no pressure: which of the two was a question of how
//! large the node was. A ball that should have stood still went to six times its size.
//!
//! **What is lost to motion is gained as heat, to rounding.** Each half kick moves every
//! pair by one force, and the work of that force, by the mean of the speeds before and
//! after it, is what the two take from their heat or give to it. Stepped as the
//! liquid's solver does, heat first and by the speeds before, a ball at rest gained
//! four fifths of what bound it in thirty of its own times.

use crate::eos::Eos;
use crate::math::Vec3;
use crate::solvers::gravity::{GravityParams, Octree};
use crate::solvers::hydro::{cooling_rate, holds_its_heat, kernel, kernel_grad, state_of, HydroParams};
use crate::units::K_B;
use crate::neighbourhood::NeighbourGrid;
use crate::solvers::SolveReport;
use crate::state::Body;

/// How far a parcel reaches, over the radius it was drawn with, which is half of the room
/// there was to each (`sampler::child_radius`): the kernel's `h`, a fifth over the
/// room, and it presses to twice that. By how it was drawn and not by how large the
/// node has become since, or a ball drawing in would press at an ever shorter reach.
pub const REACH: f64 = 2.4;

/// Two parcels within reach of one another.
struct Pair {
    i: u32,
    j: u32,
    /// From the second to the first, and the kernel's slope there.
    dir: Vec3,
    grad: f64,
    apart: f64,
}

/// How the parcels stand: who presses whom, and how hard.
struct Pressed {
    pairs: Vec<Pair>,
    /// `p / rho^2`, density, and the speed of sound in it.
    by: Vec<f64>,
    rho: Vec<f64>,
    cs: Vec<f64>,
}

impl Pressed {
    fn of(gas: &[Body], params: HydroParams) -> Pressed {
        let grid = NeighbourGrid::build(gas, 2.0 * params.h);
        let mut pairs = Vec::with_capacity(24 * gas.len());
        let mut rho: Vec<f64> = gas.iter().map(|b| b.mass * kernel(0.0, params.h)).collect();
        let mut near = Vec::with_capacity(128);
        for (i, b) in gas.iter().enumerate() {
            grid.neighbours(b.pos, &mut near);
            for &j in near.iter().filter(|&&j| j as usize > i) {
                let d = b.pos - gas[j as usize].pos;
                let r = d.norm();
                if r >= 2.0 * params.h {
                    continue;
                }
                let w = kernel(r, params.h);
                rho[i] += gas[j as usize].mass * w;
                rho[j as usize] += b.mass * w;
                if r > 0.0 {
                    pairs.push(Pair { i: i as u32, j, dir: d.scale(1.0 / r), grad: kernel_grad(r, params.h), apart: r });
                }
            }
        }
        let (by, cs) = gas
            .iter()
            .zip(&rho)
            .map(|(b, &r)| {
                let (p, c) = state_of(b, r, Eos::Gas, params.gamma);
                (p / (r * r), c)
            })
            .unzip();
        Pressed { pairs, by, rho, cs }
    }

    /// The pairs' friction, by the speeds as they are: none where they part.
    fn rubs(&self, gas: &[Body], params: HydroParams) -> Vec<f64> {
        let h = params.h;
        self.pairs
            .iter()
            .map(|p| {
                let (i, j) = (p.i as usize, p.j as usize);
                let closing = (gas[i].vel - gas[j].vel).dot(p.dir) * p.apart;
                if closing >= 0.0 {
                    return 0.0;
                }
                let mu = h * closing / (p.apart * p.apart + 0.01 * h * h);
                let c = 0.5 * (self.cs[i] + self.cs[j]);
                (-params.alpha * c * mu + params.beta * mu * mu) / (0.5 * (self.rho[i] + self.rho[j]))
            })
            .collect()
    }

    /// Kick for `h`: the pull given, and the pressure; the pressure's work out of the heat.
    fn kick(&self, gas: &mut [Body], pull: &[Vec3], params: HydroParams, h: f64) {
        let rubs = self.rubs(gas, params);
        let mut acc = pull.to_vec();
        for (p, rub) in self.pairs.iter().zip(&rubs) {
            let (i, j) = (p.i as usize, p.j as usize);
            let f = p.dir.scale(-(self.by[i] + self.by[j] + rub) * p.grad);
            acc[i] += f.scale(gas[j].mass);
            acc[j] -= f.scale(gas[i].mass);
        }
        let mean: Vec<Vec3> = gas.iter().zip(&acc).map(|(b, a)| b.vel + a.scale(0.5 * h)).collect();
        let mut gained = vec![0.0; gas.len()];
        let mut rubbed = vec![0.0; gas.len()];
        for (p, rub) in self.pairs.iter().zip(&rubs) {
            let (i, j) = (p.i as usize, p.j as usize);
            let going = (mean[i] - mean[j]).dot(p.dir) * p.grad * gas[i].mass * gas[j].mass * h;
            gained[i] += (self.by[i] + 0.5 * rub) * going;
            gained[j] += (self.by[j] + 0.5 * rub) * going;
            rubbed[i] += 0.5 * rub * going;
            rubbed[j] += 0.5 * rub * going;
        }
        for (((b, a), q), rubbed) in gas.iter_mut().zip(&acc).zip(gained).zip(rubbed) {
            b.vel += a.scale(h);
            let was = b.internal_energy;
            if holds_its_heat(b) {
                // Colder for what it did, by the same share.
                b.internal_energy = (was + q).max(1e-3 * was);
                b.temperature = (b.temperature * b.internal_energy / was).max(2.725);
            } else {
                // Its heat is in how it goes about, and it is warmer for what it rubbed.
                b.internal_energy += q;
                let mu = b.composition.mean_molecular_mass(b.temperature);
                if mu > 0.0 {
                    b.temperature = (b.temperature + rubbed / (1.5 * b.mass / mu * K_B)).max(2.725);
                }
            }
        }
    }
}

/// Step a gas on by up to `dt`, in no more than `most` steps; `dt_used` says how far it
/// got.
///
/// `presses` says which bodies are parcels of it. The rest, a world among them or a star's
/// companion, only pull and are pulled; and nothing pulls where `pull` is none.
pub fn step(bodies: &mut [Body], dt: f64, pull: Option<GravityParams>, params: HydroParams, presses: &[bool], most: u32) -> SolveReport {
    let before = crate::solvers::measure(bodies, 0.0);
    let who: Vec<usize> = (0..bodies.len()).filter(|&i| presses.get(i).copied().unwrap_or(false) && bodies[i].mass > 0.0).collect();
    let mut parcel = vec![usize::MAX; bodies.len()];
    who.iter().enumerate().for_each(|(k, &i)| parcel[i] = k);
    let mut out = SolveReport { before, ..Default::default() };
    let pulls = |bodies: &[Body], count: &mut u64| match pull {
        Some(p) => {
            let mut tree = Octree::build(bodies, p);
            let a = tree.accelerate_all(bodies);
            *count += tree.interactions;
            // What the parts of a thing pull on one another with moves it nowhere; a tree's
            // sums, by groups on one side and not the other, are out by a little.
            let all: f64 = bodies.iter().map(|b| b.mass).sum();
            let out = bodies.iter().zip(&a).fold(Vec3::ZERO, |s, (b, a)| s + a.scale(b.mass)).scale(1.0 / all.max(1e-300));
            a.into_iter().map(|a| a - out).collect()
        }
        None => vec![Vec3::ZERO; bodies.len()],
    };
    let mut gas: Vec<Body> = who.iter().map(|&i| bodies[i]).collect();
    let mut acc = pulls(bodies, &mut out.interactions);
    let mut stands = Pressed::of(&gas, params);
    while out.steps < most && out.dt_used < dt * (1.0 - 1e-12) {
        // As far as sound goes in a share of the reach, or anything falls in it.
        let quick = gas.iter().zip(&stands.cs).map(|(b, c)| c + b.vel.norm()).fold(1e-30, f64::max);
        let fall = acc.iter().map(|a| a.norm()).fold(0.0, f64::max);
        let mut h = (0.3 * params.h / quick).min(dt - out.dt_used);
        if fall > 0.0 {
            h = h.min(0.3 * (params.h / fall).sqrt());
        }
        if !(h > 0.0) {
            break;
        }
        let was: Vec<Vec3> = gas.iter().map(|b| b.vel).collect();
        let kick = |bodies: &mut [Body], gas: &mut Vec<Body>, acc: &[Vec3], stands: &Pressed| {
            let on: Vec<Vec3> = who.iter().map(|&i| acc[i]).collect();
            stands.kick(gas, &on, params, 0.5 * h);
            for (i, b) in bodies.iter_mut().enumerate() {
                match gas.get(parcel[i]) {
                    Some(g) => *b = *g,
                    None => b.vel += acc[i].scale(0.5 * h),
                }
            }
        };
        kick(bodies, &mut gas, &acc, &stands);
        bodies.iter_mut().for_each(|b| b.pos += b.vel.scale(h));
        gas.iter_mut().for_each(|b| b.pos += b.vel.scale(h));
        acc = pulls(bodies, &mut out.interactions);
        stands = Pressed::of(&gas, params);
        kick(bodies, &mut gas, &acc, &stands);
        if params.cooling {
            for ((b, &i), rho) in gas.iter_mut().zip(&who).zip(&stands.rho) {
                let loss = cooling_rate(b.temperature, *rho, b.composition.metallicity()) * b.mass / rho * h;
                let was = b.internal_energy;
                let gone = loss.min(0.5 * was.max(0.0));
                if gone > 0.0 && holds_its_heat(b) {
                    b.internal_energy -= gone;
                    b.temperature = (b.temperature * b.internal_energy / was).max(2.725);
                    out.non_mechanical_energy -= gone;
                }
                bodies[i] = *b;
            }
        }
        out.steps += 1;
        out.dt_used += h;
        out.interactions += 2 * stands.pairs.len() as u64;
        // What is left of the pull when the pressure has had its say.
        out.unrest = gas.iter().zip(&was).map(|(b, v)| (b.vel - *v).norm() / h).fold(0.0, f64::max);
    }
    out.after = crate::solvers::measure(bodies, 0.0);
    out.outside = out.after.momentum - out.before.momentum;
    out
}
