//! Sampling: manufacturing fine detail that is *provably* consistent with
//! the coarse state it came from.
//!
//! # The problem
//!
//! A node says "I am 3x10^4 solar masses of 20 K molecular gas, 12 pc across,
//! spinning this way, moving that way". The camera zooms in. We now need a
//! million gas parcels. They must:
//!
//! 1. reproduce the parent's conserved tuple **exactly** — not statistically,
//!    exactly, or energy and momentum drift every time the user pans;
//! 2. look right — the correct density profile, the correct velocity
//!    distribution, the correct correlations, or the deception is visible;
//! 3. be **reproducible** — pan away, come back, get the same million parcels,
//!    or the world is not a world.
//!
//! # The method
//!
//! Sample from the maximum-entropy distribution consistent with the coarse
//! state (that is requirement 2), then apply an exact linear projection onto
//! the constraint surface (requirement 1). Requirement 3 comes free from
//! `rng.rs`: the sample is a pure function of the node's path key.
//!
//! The projection is the interesting part. Done naively, fixing the momentum
//! breaks the angular momentum, fixing the angular momentum breaks the energy,
//! and so on around the loop forever. The fix is to build the corrections in an
//! order where each one lives in the null space of the previous constraints:
//!
//! ```text
//!   centre positions        =>  sum m r = 0
//!   subtract mean velocity  =>  sum m v = 0
//!   subtract rigid rotation =>  sum m r x v = 0        (leaves sum m v = 0)
//!   scale residual by s     =>  both still 0           (scaling is linear)
//!   add rigid rotation w_t  =>  L = L_target exactly   (adds no momentum)
//!   add bulk drift v_b      =>  P = P_target exactly   (adds no L about com)
//! ```
//!
//! Each step is in the kernel of the constraints already satisfied, so nothing
//! is ever undone. And because the residual field δ has zero angular momentum
//! by construction, it is *energetically orthogonal* to the rigid rotation we
//! add — `Σ m δ·(ω×r) = ω·Σ m r×δ = ω·L_res = 0` — which is what lets us solve
//! for the energy scale `s` in closed form instead of iterating.

use crate::math::{det_sum_by, det_sum_v3_by, Vec3};
use std::collections::HashMap;
use crate::rng::{Purpose, Stream};
use crate::state::{mutual_gravitational_energy, Matter, Body, BodyKind, Composition};
use crate::units::*;

/// Spatial arrangement of the children. Chosen by tier and by what the node is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Profile {
    /// Uniform ball. Gas parcels, unstructured debris.
    Uniform,
    /// Plummer sphere — the standard equilibrium model for a star cluster or a
    /// dark matter subhalo. Finite central density, so no cusp singularity.
    Plummer,
    /// Exponential disk with a sech^2 vertical profile. Galactic tier.
    Disk { scale_height_ratio: f64 },
    /// Thin shell. Supernova remnants, electron shells.
    Shell,
    /// Woods-Saxon: the empirical nuclear density profile.
    WoodsSaxon,
    /// Regular lattice with thermal displacement. Solids.
    Lattice,
}

/// How mass is divided among the children.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MassSpectrum {
    /// Equal shares. Statistical super-particles.
    Equal,
    /// Kroupa (2001) initial mass function. Turns a cloud into a cluster.
    Kroupa { min_msun: f64, max_msun: f64 },
    /// `dN/dm ∝ m^alpha`. Cloud fragmentation, debris, dust grains.
    PowerLaw { alpha: f64, ratio: f64 },
    /// Masses set by the composition — one child per nucleus, correct
    /// per-element masses. Used at molecular and finer tiers.
    CoarseElement,
}

/// Everything needed to turn one node's matter into many bodies.
#[derive(Debug, Clone, Copy)]
pub struct SampleSpec {
    pub count: usize,
    pub profile: Profile,
    pub spectrum: MassSpectrum,
    pub kind: BodyKind,
    /// Fractional scatter applied to per-child composition before exact
    /// renormalisation. Zero gives chemically identical children.
    pub composition_scatter: f64,
    /// Fraction of the velocity dispersion that is coherent turbulence rather
    /// than thermal noise. Drives the ISM's Larson relations.
    pub turbulent_fraction: f64,
}

impl SampleSpec {
    pub fn new(count: usize, profile: Profile, spectrum: MassSpectrum, kind: BodyKind) -> Self {
        SampleSpec {
            count,
            profile,
            spectrum,
            kind,
            composition_scatter: 0.0,
            turbulent_fraction: 0.0,
        }
    }
}

/// What actually happened during a sampling. The engine keeps these; the
/// consistency tests assert on them; the debug UI shows them.
#[derive(Debug, Clone, Copy)]
pub struct SampleReport {
    pub count: usize,
    /// Worst relative error across the conserved tuple. Must stay at round-off.
    pub conservation_error: f64,
    /// True if the requested radius was overridden because the requested
    /// angular momentum could not fit inside it at the requested energy.
    pub radius_overridden: bool,
    pub realised_radius: f64,
    /// Fraction of internal energy that ended up as coherent rotation.
    pub rotational_fraction: f64,
    /// Set when the target state was thermodynamically impossible and had to be
    /// relaxed. A non-empty reason is a bug in whatever produced the matter.
    pub relaxations: u32,
    /// How much of the energy budget had to be absorbed into the children's
    /// internal account rather than their motion, as a fraction of the
    /// parent's internal energy. Near zero when the velocity projection
    /// converged cleanly; a large value means the requested state was awkward
    /// (extreme mass ratios, near-degenerate geometry) but still exact.
    pub internal_energy_residual: f64,
    /// Factor applied to member radii to make the enclosed volume agree with
    /// the structural mass at the material's density. Far from 1 means the
    /// program's nominal proportions disagree with its own density.
    pub radius_correction: f64,
    /// What the on-creation design pass achieved.
    pub design: crate::solvers::structure::DesignReport,
    /// How many of the emitted parts belong to the structure itself, as
    /// opposed to the unstructured matter surrounding it in the same node.
    pub structural_parts: usize,
    /// Natural magnitudes the error above is measured against.
    pub scales: crate::state::Scales,
    /// The self-potential the sampler settled on. The engine must use this same
    /// value when summarising these bodies, or the two directions are measuring
    /// different quantities and the round trip is not a round trip.
    pub potential: f64,
    /// Worst surviving interpenetration between two bodies that cannot
    /// interpenetrate, as a fraction of their contact distance. Zero for a
    /// configuration that is physically realisable, and zero for kinds where
    /// the question does not arise — a gas parcel is a smoothing volume and
    /// overlapping its neighbours is what it is *for*.
    ///
    /// Reported rather than silently accepted, on §3.7's precedent: a node
    /// crossed by its own ensemble says so. A non-zero value here means the
    /// separation pass could not find room, which means the node is holding
    /// more solid matter than it has volume for.
    pub worst_overlap: f64,
}

impl Default for SampleReport {
    fn default() -> Self {
        SampleReport {
            count: 0,
            conservation_error: 0.0,
            radius_overridden: false,
            realised_radius: 0.0,
            rotational_fraction: 0.0,
            relaxations: 0,
            radius_correction: 1.0,
            design: crate::solvers::structure::DesignReport::default(),
            structural_parts: 0,
            internal_energy_residual: 0.0,
            scales: crate::state::Scales::unit(),
            potential: 0.0,
            worst_overlap: 0.0,
        }
    }
}

/// Inertia tensor straight from slices, with no intermediate allocation.
fn inertia_of_slices(pos: &[Vec3], masses: &[f64]) -> crate::math::Mat3 {
    let mut m = crate::math::Mat3::zero();
    for (p, &mass) in pos.iter().zip(masses) {
        let r2 = p.norm2();
        let o = p.outer(*p);
        for i in 0..3 {
            for j in 0..3 {
                let delta = if i == j { 1.0 } else { 0.0 };
                m.0[i][j] += mass * (r2 * delta - o.0[i][j]);
            }
        }
    }
    m
}

/// The sampling operator P.
///
/// Deterministic in `(world_seed, path_key, epoch)` — call it a thousand times,
/// on a thousand machines, get the same bodies.
pub fn sample(
    matter: &Matter,
    spec: SampleSpec,
    world_seed: u64,
    path_key: u128,
    epoch: u32,
) -> (Vec<Body>, SampleReport) {
    sample_in(matter, spec, world_seed, path_key, epoch, Setting::default())
}

/// What a node is sitting in, as far as how its contents lie is concerned:
/// the field it is in and the density its condensed matter has at rest.
///
/// Both are stored on the node (`Node::gravity`, `Node::rest_density`) and
/// travel in a recipe, because they are inputs to regeneration and a client
/// holding part of a tree cannot derive either.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Setting {
    pub gravity: Vec3,
    pub rest_density: f64,
    /// The angular velocity a structure's parts go round at, rad/s, in the
    /// axes it is drawn in — the node's own turning (`Tree::angular_velocity`)
    /// — or `None` for what its matter implies as a uniform sphere, which is
    /// right only for something round.
    pub turning: Option<Vec3>,
}

/// Where random loose packing sits: the fraction of a volume a pile of equal
/// grains fills when poured, and where a pile stops flowing and starts carrying
/// load. A universal of sphere packing, in the same family as Turnbull's 0.45.
pub const RANDOM_LOOSE_PACKING: f64 = 0.55;

/// Whether matter is condensed and packed: a liquid or a solid at a bulk
/// density its own grains or molecules are touching at.
///
/// A ball of silicate grains falling in to make a planet is condensed and is
/// *not* packed — 179 kg/m^3 against 2644 — and its draw is the cloud it is.
pub fn is_packed(matter: &Matter, rest_density: f64) -> bool {
    rest_density > 0.0
        && !matter.gas_law_applies()
        && matter.density() >= RANDOM_LOOSE_PACKING * rest_density
}

/// Lay `n` parcels of a packed condensed phase on a cubic lattice at the
/// spacing its rest density gives each, filling from the bottom.
///
/// **A liquid's positions are not a Poisson draw.** Measured, 64 parcels of
/// water drawn independently in a sphere put their SPH densities at 0.86 to 2.3
/// times rest, and Tait turns 2.3 into 10^11 Pa; the draw was an explosion
/// before any solver ran. A liquid is close-packed and the density it has is
/// the one its molecules touch at, so the parcels go where that density puts
/// them: `(m / rho)^(1/3)` apart.
///
/// **And a liquid lies at the bottom.** With a field, candidates are taken
/// lowest first along it, so the top of the draw is flat and level: that is
/// the free surface, and its height is where the liquid's own volume puts it
/// given what else is in the way. With no field, or for a solid, they are
/// taken nearest the centre first, which is a ball.
///
/// `excluded` says where something already is — a structure's members — so a
/// liquid laid into a recipe fills around them rather than through them.
/// `within` bounds the region the node owns. Deterministic: candidates are
/// ordered by a total key with the lattice index as the last tie-break.
pub fn packed_positions(
    n: usize,
    spacing: f64,
    within: f64,
    gravity: Vec3,
    liquid: bool,
    excluded: &dyn Fn(Vec3) -> bool,
) -> Vec<Vec3> {
    if n == 0 || !(spacing > 0.0) || !(within > 0.0) {
        return Vec::new();
    }
    let down = if liquid && gravity.norm() > 0.0 { Some(gravity.scale(1.0 / gravity.norm())) } else { None };
    // Grow the region until it holds enough candidates: a node denser than
    // its own rest density (compressed) needs more room than its radius, and
    // one with things in the way needs the room they take.
    let mut reach = within;
    for _ in 0..16 {
        let k = (reach / spacing).ceil() as i64;
        let mut cand: Vec<(f64, f64, i64, Vec3)> = Vec::new();
        let mut index = 0i64;
        for ix in -k..=k {
            for iy in -k..=k {
                for iz in -k..=k {
                    index += 1;
                    let p = crate::math::v3(ix as f64, iy as f64, iz as f64).scale(spacing);
                    if p.norm() > reach || excluded(p) {
                        continue;
                    }
                    let (first, second) = match down {
                        // Height against the field first, then distance off its
                        // axis, so a basin fills level and from the middle.
                        Some(d) => (-p.dot(d), (p - d.scale(p.dot(d))).norm()),
                        None => (p.norm(), 0.0),
                    };
                    cand.push((first, second, index, p));
                }
            }
        }
        if cand.len() >= n {
            cand.sort_by(|a, b| {
                a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)).then(a.2.cmp(&b.2))
            });
            return cand.into_iter().take(n).map(|c| c.3).collect();
        }
        reach *= 1.25;
    }
    Vec::new()
}

/// Where a liquid laid into a structure may lie: on top of whatever the
/// structure stacks beneath it.
///
/// A height map over the plane perpendicular to the field, one cell per parcel
/// spacing, holding the highest top of any part whose footprint covers the
/// cell. A point is open where a footprint covers it and it is above that top.
///
/// **Not "not inside a part".** That rule was tried first and laid a patch's
/// water *under* the patch — 1.03 m below its ground, in the space beneath the
/// slab — because the slab is a slab and the space under it is empty in the
/// recipe. For ground that space is more ground, and beside the slab is the
/// next patch. A bucket is the same rule: its floor's footprint covers its
/// inside, and its walls stack above it.
///
/// What it does not do is put a liquid *under* an overhang, which a real one
/// can flow into. That is a statement about where the draw lays it, and the
/// solver is free to carry it there.
struct Ground {
    down: Vec3,
    u: Vec3,
    v: Vec3,
    cell: f64,
    tops: HashMap<(i64, i64), f64>,
}

/// One solid a [`Ground`] is built from: a box, or a capsule.
enum Solid {
    Box { centre: Vec3, half: Vec3, orientation: crate::math::Quat },
    Capsule { base: Vec3, tip: Vec3, radius: f64 },
}

impl Solid {
    /// Every solid a structure states: an assembly's parts where it has them
    /// (a part is a box or a sphere and says so), and the skeleton's members
    /// otherwise — a slab where the generator emitted one, and a capsule from
    /// base to tip where it did not. `Assembly::render` hands each part back as
    /// a beam with an equal-area radius, and reading that as the part's shape
    /// made a bucket's floor a 0.126 m ball at its own centre.
    fn of(morph: &crate::morph::Morphology, skel: &crate::morph::Skeleton) -> Vec<Solid> {
        if let Some(a) = morph.assembly() {
            return a
                .parts
                .iter()
                .map(|p| {
                    if p.is_boxed() {
                        Solid::Box { centre: p.pos, half: p.half, orientation: p.orientation }
                    } else {
                        Solid::Capsule { base: p.pos, tip: p.pos, radius: p.radius }
                    }
                })
                .collect();
        }
        (0..skel.pos.len())
            .map(|i| {
                let half = skel.half.get(i).copied().unwrap_or(Vec3::ZERO);
                if half != Vec3::ZERO {
                    Solid::Box {
                        centre: skel.pos[i],
                        half,
                        orientation: skel.orientation.get(i).copied().unwrap_or(crate::math::Quat::IDENTITY),
                    }
                } else {
                    Solid::Capsule { base: skel.base[i], tip: skel.tip[i], radius: skel.radius[i] }
                }
            })
            .collect()
    }

    /// Its centre, and how far it reaches along a direction.
    fn centre(&self) -> Vec3 {
        match self {
            Solid::Box { centre, .. } => *centre,
            Solid::Capsule { base, tip, .. } => (*base + *tip).scale(0.5),
        }
    }

    fn reach(&self, dir: Vec3) -> f64 {
        match self {
            Solid::Box { half, orientation, .. } => {
                let q = *orientation;
                half.x * q.rotate(crate::math::v3(1.0, 0.0, 0.0)).dot(dir).abs()
                    + half.y * q.rotate(crate::math::v3(0.0, 1.0, 0.0)).dot(dir).abs()
                    + half.z * q.rotate(crate::math::v3(0.0, 0.0, 1.0)).dot(dir).abs()
            }
            Solid::Capsule { base, tip, radius } => 0.5 * (*tip - *base).dot(dir).abs() + radius,
        }
    }
}

impl Ground {
    fn of(solids: &[Solid], gravity: Vec3, spacing: f64) -> Ground {
        let g = gravity.norm();
        let down = if g > 0.0 { gravity.scale(1.0 / g) } else { crate::math::v3(0.0, 0.0, -1.0) };
        let seed = if down.x.abs() < 0.9 { crate::math::v3(1.0, 0.0, 0.0) } else { crate::math::v3(0.0, 1.0, 0.0) };
        let w = seed.cross(down);
        let u = w.scale(1.0 / w.norm());
        let v = down.cross(u);
        let mut tops: HashMap<(i64, i64), f64> = HashMap::new();
        for solid in solids {
            let c = solid.centre();
            let top = -c.dot(down) + solid.reach(down);
            let (cu, cv) = (c.dot(u), c.dot(v));
            let (ru, rv) = (solid.reach(u), solid.reach(v));
            let (i0, i1) = (((cu - ru) / spacing).floor() as i64, ((cu + ru) / spacing).ceil() as i64);
            let (j0, j1) = (((cv - rv) / spacing).floor() as i64, ((cv + rv) / spacing).ceil() as i64);
            for a in i0..i1 {
                for b in j0..j1 {
                    let e = tops.entry((a, b)).or_insert(f64::NEG_INFINITY);
                    *e = e.max(top);
                }
            }
        }
        Ground { down, u, v, cell: spacing, tops }
    }

    /// Lay `n` parcels on this ground, lowest first: in every covered cell, a
    /// column standing on that cell's own top, a half spacing up and then one
    /// spacing apart — so the bottom layer rests on the ground wherever the
    /// ground is, rather than wherever a lattice fixed to the node happened to
    /// cross it. A lattice was tried first and left a bucket's water 1.4
    /// spacings above its floor, to fall the difference when first solved.
    ///
    /// Taken within `within` of the node's centre, widening if that does not
    /// hold enough. Deterministic: the order is height, then distance from the
    /// field's axis through the centre, then the cell.
    fn lay(&self, n: usize, within: f64) -> Vec<Vec3> {
        let s = self.cell;
        let mut reach = within;
        for _ in 0..16 {
            let mut cand: Vec<(f64, f64, (i64, i64, i64), Vec3)> = Vec::new();
            let mut cells: Vec<(&(i64, i64), &f64)> = self.tops.iter().collect();
            cells.sort_by(|a, b| a.0.cmp(b.0));
            for (&(a, b), &top) in cells {
                let (cu, cv) = ((a as f64 + 0.5) * s, (b as f64 + 0.5) * s);
                let across = (cu * cu + cv * cv).sqrt();
                if across > reach {
                    continue;
                }
                let mut k = 0i64;
                loop {
                    let height = top + (k as f64 + 0.5) * s;
                    let p = self.u.scale(cu) + self.v.scale(cv) - self.down.scale(height);
                    if height > reach {
                        break;
                    }
                    if p.norm() <= reach {
                        cand.push((height, across, (a, b, k), p));
                    }
                    k += 1;
                }
            }
            if cand.len() >= n {
                cand.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.total_cmp(&y.1)).then(x.2.cmp(&y.2)));
                return cand.into_iter().take(n).map(|c| c.3).collect();
            }
            reach *= 1.25;
        }
        Vec::new()
    }
}

/// [`sample`], in a setting. See [`Setting`] and [`packed_positions`].
pub fn sample_in(
    matter: &Matter,
    spec: SampleSpec,
    world_seed: u64,
    path_key: u128,
    epoch: u32,
    setting: Setting,
) -> (Vec<Body>, SampleReport) {
    // You cannot materialise more atoms than there are atoms.
    //
    // Above the molecular tier a body is a statistical stand-in and the count
    // is purely a resolution choice: a hundred super-particles or ten thousand
    // both describe the same cloud. At the atomic and nuclear tiers that stops
    // being true, because the things being made are countable and the count is
    // a physical fact about the mass. Splitting a carbon atom into sixty-four
    // "atoms" of a fifth of a proton each, or an iron nucleus into more
    // nucleons than it has, produces particles whose spacing is far below their
    // own interaction radii — and a Lennard-Jones potential handed that
    // configuration answers with several hundred electron volts per pair.
    let n = particle_limit(matter, spec).max(1);
    let mut report = SampleReport {
        count: n,
        ..Default::default()
    };

    if matter.mass <= 0.0 || !matter.is_finite() {
        return (Vec::new(), report);
    }

    // ---- 1. masses ------------------------------------------------------
    let mut masses = sample_masses(matter, spec, n, world_seed, path_key, epoch);
    let m_sum = det_sum_by(n, &|i| masses[i]);
    let k = matter.mass / m_sum;
    for m in masses.iter_mut() {
        *m *= k; // exact by construction: sum is now matter.mass to round-off
    }

    // ---- 2. positions ---------------------------------------------------
    //
    // Packed condensed matter is laid at its own spacing and not rescaled to
    // the radius: the radius of a puddle is whatever its volume makes it. See
    // `packed_positions`.
    let laid = if is_packed(matter, setting.rest_density)
        && matches!(spec.profile, Profile::Uniform | Profile::Lattice)
    {
        let liquid = matter.mixture.in_phase(crate::chem::Phase::Liquid)
            >= matter.mixture.in_phase(crate::chem::Phase::Solid);
        let spacing = (matter.mass / n as f64 / setting.rest_density).cbrt();
        let laid = packed_positions(n, spacing, matter.radius, setting.gravity, liquid, &|_| false);
        (laid.len() == n).then_some(laid)
    } else {
        None
    };
    let packed = laid.is_some();
    let mut pos = match laid {
        Some(p) => p,
        None => sample_positions(spec, n, world_seed, path_key, epoch),
    };

    // Centre so that sum m r = 0, then scale to hit the requested radius.
    recentre(&mut pos, &masses, matter.mass);
    let mut scale = if packed { 1.0 } else { radius_scale(&pos, &masses, matter.mass, matter.radius) };
    for p in pos.iter_mut() {
        *p = p.scale(scale);
    }

    // ---- 2.5 excluded volume --------------------------------------------
    //
    // An independent draw is an *ideal gas* draw: every position is chosen
    // without reference to the others, so pairs land arbitrarily close. That is
    // right for stars in a galaxy and for parcels of gas, whose kernels are
    // supposed to overlap, and it is wrong for anything solid. A real
    // interacting system's pair correlation vanishes below contact, because the
    // repulsion that makes two things two things has already turned them
    // around.
    //
    // Nothing had noticed, because the one place it bites is a Lennard-Jones
    // force field and the three scenarios that reach one were all being
    // inflated by 4.3x10^5 by the relaxation loop below. Fixing that exposed
    // this: measured, the water vapour node's closest pair sat at 2.55x10^-11 m
    // against a sigma of 3.12x10^-10 — eight per cent of contact, where
    // `(sigma/r)^12` is 8.6x10^12 — and no timestep rescues it. The engine
    // throttled to 2.83x10^-20 s and the pair still left at 4.5x10^9 m/s.
    //
    // So the configuration is corrected rather than the solver defended. The
    // pass is skipped where it provably has nothing to do, which is most
    // samples; see `expected_overlapping_pairs`.
    // Computed once and carried to `close_books` rather than recomputed there,
    // so a kind that needs the question asked pays for the answer once. Empty
    // for a kind that does not, which is what `Parts::radii` already means.
    let mut radii: Vec<f64> = Vec::new();
    if is_impenetrable(spec.kind) {
        radii = (0..n).map(|i| child_radius(matter, spec, masses[i], n)).collect();
        // A packed lattice is already at contact spacing, and pushing it apart
        // would rescale it back onto the radius it deliberately is not on.
        if !packed && expected_overlapping_pairs(&radii, matter.radius) > 1e-6 {
            let mut previous = f64::INFINITY;
            for _ in 0..SEPARATION_PASSES {
                let worst = push_apart(&mut pos, &radii, true);
                if worst <= 0.0 {
                    break;
                }
                // Separating grows the configuration, so put it back on the
                // radius it is supposed to have. Shrinking can re-close a gap,
                // which is why this iterates rather than doing one pass.
                recentre(&mut pos, &masses, matter.mass);
                let k = radius_scale(&pos, &masses, matter.mass, matter.radius);
                for p in pos.iter_mut() {
                    *p = p.scale(k);
                }
                scale *= k;
                // A node can be holding more solid matter than it has room for,
                // and then no number of passes helps. An iron nucleus is the
                // standing case: `child_radius` gives a nucleon the 1.2 fm that
                // is the radius *per nucleon* in `R = r0 A^(1/3)`, so
                // fifty-six of them fill their own nucleus exactly, and a
                // packing fraction of one is above what any arrangement of
                // spheres reaches. Stopping when the pass stops helping leaves
                // that in `worst_overlap` to be read, and costs one sweep
                // rather than twenty-four.
                if worst > 0.99 * previous {
                    break;
                }
                previous = worst;
            }
            report.worst_overlap = push_apart(&mut pos, &radii, false);
        }
    }

    // ---- 3. energy budget, with the potential re-derived ----------------
    //
    // The parent's *total* energy is the invariant. How it splits between
    // thermal, rotational and gravitational is not — that split is re-derived
    // from the geometry we just sampled, and whatever the potential turns out
    // to be, the kinetic budget absorbs the difference. This is why zooming in
    // and out does not leak energy even though the children's positions were
    // never stored: we are not required to reproduce the old potential, only
    // the old total.
    let softening = matter.radius / (n as f64).cbrt() * 0.1;
    let mut phi = potential_estimate(&pos, &masses, softening, spec.profile, matter);
    let mut random_ke_target = matter.internal_energy + matter.gravitational_binding - phi;

    // A configuration can be too tightly bound to hold the energy it claims.
    // Physically the answer is that it must be bigger, so make it bigger.
    //
    // **Only the gravitational half of the binding is in this budget**, and
    // that is the loop's own precondition made explicit rather than assumed.
    // Scaling the geometry moves `phi` and nothing else, so it can only ever
    // relieve a deficit that `phi` caused. A granite block's deficit is a
    // silicate cohesive energy of 5 eV per atom against a self-gravity of
    // 10^-4 J, and against that the loop ran all thirty-two iterations, failed,
    // fell through to the fallback below — and left a 1.5^32 = 4.3x10^5
    // inflation in place that nothing undid. Measured: its contents sampled
    // 4.396x10^5 radii outside the node they are inside, against 3.1 for a
    // spiral galaxy, which is what a correctly relaxed configuration looks
    // like. `Matter::cohesive_binding` is the term that is deliberately absent
    // here.
    //
    // **And where no size will do, the size it says.** What is held by its strength and not by
    // its heat, a planet of rock, says less energy than its pieces have by lying where they do,
    // and spread out for ever it says less still. Left as the loop leaves it, the scenario
    // shelf's rocky planet was drawn four hundred thousand times too large, its pieces going
    // at 7.5e8 m/s: more than light. The books are closed in the pieces' own accounts.
    let (stated, stated_phi) = (pos.clone(), phi);
    let mut guard = 0;
    while random_ke_target <= 0.0 && guard < 32 {
        for p in pos.iter_mut() {
            *p = p.scale(1.5);
        }
        scale *= 1.5;
        phi = potential_estimate(&pos, &masses, softening * scale, spec.profile, matter);
        random_ke_target = matter.internal_energy + matter.gravitational_binding - phi;
        report.radius_overridden = true;
        report.relaxations += 1;
        guard += 1;
    }
    if random_ke_target <= 0.0 {
        if guard > 0 {
            pos = stated;
            phi = stated_phi;
            scale /= 1.5f64.powi(guard);
        }
        random_ke_target = matter.internal_energy.abs().max(1e-30);
        report.relaxations += 1;
    }

    // ---- 4. rotation feasibility ---------------------------------------
    //
    // L^2/(2I) is the energy locked up in rigid rotation. If that exceeds the
    // whole random-energy budget, the body cannot be this compact while
    // carrying this much spin — so, again, it gets bigger. (A real object in
    // this situation would shed mass; that belongs to the tier solver, not to
    // the sampler, so here we simply refuse to build an impossible state.)
    let mut inertia = inertia_tensor_of(&pos, &masses);
    let mut omega = inertia.solve(matter.spin).unwrap_or(Vec3::ZERO);
    let mut ke_rot = 0.5 * omega.dot(matter.spin);
    guard = 0;
    while ke_rot > 0.95 * random_ke_target && ke_rot > 0.0 && guard < 32 {
        let need = (ke_rot / (0.5 * random_ke_target)).sqrt().max(1.2);
        for p in pos.iter_mut() {
            *p = p.scale(need);
        }
        scale *= need;
        phi = potential_estimate(&pos, &masses, softening * scale, spec.profile, matter);
        random_ke_target =
            (matter.internal_energy + matter.gravitational_binding - phi).max(matter.internal_energy.abs().max(1e-30));
        inertia = inertia_tensor_of(&pos, &masses);
        omega = inertia.solve(matter.spin).unwrap_or(Vec3::ZERO);
        ke_rot = 0.5 * omega.dot(matter.spin);
        report.radius_overridden = true;
        report.relaxations += 1;
        guard += 1;
    }

    // **A parcel of condensed matter is a macroscopic object, not a molecule**
    // — the rule `sample_structured` already applies to a structure's parts,
    // for the same reason, applied to what it is actually about: the phase.
    //
    // For a gas a parcel's random velocity is how the temperature is
    // represented, and that stands. For a liquid or a solid it is not: the
    // molecules jiggle and the parcel does not. Measured, on a 0.15 m ball of
    // water at 290 K in 64 parcels: they were drawn at up to **4960 m/s**, and
    // SPH then did exactly what it was told with them.
    //
    // Only the *thermal* part moves, and that is what keeps this narrow.
    // `Matter::thermal_energy` is what the temperature accounts for; anything
    // above it is motion the temperature does not explain — infall, stirring —
    // and is real motion of the parcels, as `Matter::stirring_speed` already
    // takes it to be. The thermal energy above equipartition over the parcels
    // goes into their own internal accounts, which `close_books` fills with
    // whatever the motion does not take, and `summarise` adds back, so the
    // node's energy and temperature come out the same either way.
    //
    // **Only where the temperature and the energy agree about what is heat.**
    // A node whose stated temperature claims more thermal energy than the node
    // holds has the two disagreeing already — `BACKLOG.md`'s "a body leaves the
    // sampler with a temperature and an energy that disagree" — and there is
    // no reading of which part is heat. Measured on Phase 4's accretion ball,
    // silicate by mixture and hydrogen by composition: 300 K claims 1.86e31 J
    // against the 3.6e30 J it holds, and moving "the heat" out of the grains
    // took all of their motion and the collapse with it. Such a node is drawn
    // exactly as it was.
    //
    // **And so is a parcel of gas, wherever a gas presses** (`PLAY.md` Phase 6, item
    // 21; the owner, 2026-12-31: "these gas rules should be fairly universal"). Its
    // heat is what it pushes its neighbours with, and drawn as motion it was counted
    // twice below ten kilometres, where the solver pressed by the temperature besides,
    // and was all that held a planet's gas up above, where nothing pressed. All of what a
    // gas holds is taken for heat, whatever its stated temperature explains: a star
    // is stated by its surface's, which is a thousandth of what is in it; and what was
    // stirring when it was folded has come to rest in it, for a stir dies in the time
    // it takes to cross.
    let gas = parcels_press(matter, &spec);
    let thermal = if gas { f64::INFINITY } else { matter.thermal_energy() };
    if gas || (!matter.gas_law_applies() && thermal <= matter.internal_energy) {
        let equipartition = 1.5 * n as f64 * crate::units::K_B * matter.temperature.max(0.0);
        let held = (thermal - equipartition).max(0.0);
        let held = if gas { (random_ke_target - ke_rot - equipartition).max(0.0) } else { held };
        random_ke_target = (random_ke_target - held).max(ke_rot / 0.95).max(1e-30);
    }

    // ---- 5. velocities: sample, project, then polish --------------------
    //
    // The projection below is exact in Newtonian mechanics. The engine's
    // functionals are relativistic (`p = gamma m v`, `K = (gamma-1) m c^2`),
    // so the closed-form answer is a first guess that is wrong at O(v^2/c^2) —
    // one part in 10^6 for a galactic disk, which is far too large to accept
    // in a quantity that gets round-tripped thousands of times. So we finish
    // with a fixed-point polish against the *exact* functionals, the same ones
    // `summarise` uses. It converges in three passes because each correction
    // lives in the null space of the others.
    let masses_for_comp = masses.clone();
    let resid = sample_velocities(matter, spec, n, &pos, world_seed, path_key, epoch);

    let parts = Parts {
        pos,
        masses,
        comps: sample_compositions(matter, spec, &masses_for_comp, world_seed, path_key, epoch),
        radii,
        kind: spec.kind,
        carried: None,
    };
    let bodies = close_books(matter, parts, resid, phi, random_ke_target, omega, ke_rot, scale, &mut report);

    (bodies, report)
}

/// Inverse of `sample` for the purposes of the round trip: see
/// `state::summarise`. Kept here as documentation of the pairing.
pub use crate::state::summarise;

// ---------------------------------------------------------------------------
// samplers
// ---------------------------------------------------------------------------

fn sample_masses(
    matter: &Matter,
    spec: SampleSpec,
    n: usize,
    seed: u64,
    key: u128,
    epoch: u32,
) -> Vec<f64> {
    let mut st = Stream::at(seed, key, epoch, Purpose::Masses);
    let mut m = Vec::with_capacity(n);
    match spec.spectrum {
        MassSpectrum::Equal => m.resize(n, matter.mass / n as f64),
        MassSpectrum::Kroupa { min_msun, max_msun } => {
            for _ in 0..n {
                m.push(kroupa_sample(&mut st, min_msun, max_msun) * M_SUN);
            }
        }
        MassSpectrum::PowerLaw { alpha, ratio } => {
            let lo = matter.mass / n as f64 / ratio.max(1.0);
            let hi = lo * ratio.max(1.0);
            for _ in 0..n {
                m.push(st.power_law(lo, hi, alpha));
            }
        }
        MassSpectrum::CoarseElement => {
            // One child per nucleus, drawn from the composition. The masses are
            // then physical, not statistical.
            let mut weights = [0.0; COARSE_ELEMENTS];
            for (i, s) in CoarseElement::ALL.iter().enumerate() {
                weights[i] = matter.composition.get(*s) / s.mass_kg();
            }
            for _ in 0..n {
                let i = st.weighted(&weights);
                m.push(CoarseElement::ALL[i].mass_kg());
            }
        }
    }
    m
}

/// Kroupa (2001) three-part power law, sampled by inverse CDF.
fn kroupa_sample(st: &mut Stream, lo: f64, hi: f64) -> f64 {
    let breaks = [0.08f64, 0.5f64];
    let slopes = [-0.3f64, -1.3f64, -2.3f64];
    let seg = [
        (lo.max(0.01), breaks[0].min(hi), slopes[0]),
        (breaks[0].max(lo), breaks[1].min(hi), slopes[1]),
        (breaks[1].max(lo), hi.max(breaks[1]), slopes[2]),
    ];
    let mut weights = [0.0f64; 3];
    for (i, (a, b, al)) in seg.iter().enumerate() {
        if b > a {
            let p = al + 1.0;
            weights[i] = if p.abs() < 1e-9 {
                (b / a).ln()
            } else {
                (b.powf(p) - a.powf(p)) / p
            };
        }
    }
    let i = st.weighted(&weights);
    let (a, b, al) = seg[i];
    if b <= a {
        return a;
    }
    st.power_law(a, b, al)
}

fn sample_positions(spec: SampleSpec, n: usize, seed: u64, key: u128, epoch: u32) -> Vec<Vec3> {
    let mut st = Stream::at(seed, key, epoch, Purpose::Positions);
    let mut out = Vec::with_capacity(n);
    match spec.profile {
        Profile::Uniform => {
            for _ in 0..n {
                out.push(st.in_ball());
            }
        }
        Profile::Plummer => {
            for _ in 0..n {
                // Inverse CDF of the Plummer sphere: r = a / sqrt(u^{-2/3} - 1)
                let u = st.range(1e-9, 1.0 - 1e-9);
                let r = 1.0 / (u.powf(-2.0 / 3.0) - 1.0).max(1e-12).sqrt();
                out.push(st.direction().scale(r.min(12.0)));
            }
        }
        Profile::Disk { scale_height_ratio } => {
            for _ in 0..n {
                // Exponential in R (inverse CDF via a two-term approximation),
                // sech^2 in z — the observed structure of a stellar disk.
                let u = st.range(1e-9, 1.0 - 1e-9);
                let r = -(1.0 - u).ln();
                let phi = st.range(0.0, std::f64::consts::TAU);
                let uz = st.range(1e-9, 1.0 - 1e-9);
                let z = scale_height_ratio * 0.5 * ((uz / (1.0 - uz)).ln());
                out.push(crate::math::v3(r * phi.cos(), r * phi.sin(), z));
            }
        }
        Profile::Shell => {
            for _ in 0..n {
                let r = 1.0 + 0.05 * st.normal();
                out.push(st.direction().scale(r));
            }
        }
        Profile::WoodsSaxon => {
            // rho(r) = rho0 / (1 + exp((r - R)/a)); rejection-sample it.
            for _ in 0..n {
                let mut r = 1.0;
                for _ in 0..32 {
                    let cand = st.uniform().cbrt() * 1.4;
                    let p = 1.0 / (1.0 + ((cand - 1.0) / 0.11).exp());
                    if st.uniform() < p {
                        r = cand;
                        break;
                    }
                }
                out.push(st.direction().scale(r));
            }
        }
        Profile::Lattice => {
            // Simple cubic with thermal displacement — enough to be a solid.
            let side = (n as f64).cbrt().ceil() as usize;
            let step = 2.0 / side as f64;
            for i in 0..n {
                let ix = i % side;
                let iy = (i / side) % side;
                let iz = i / (side * side);
                let base = crate::math::v3(
                    ix as f64 * step - 1.0,
                    iy as f64 * step - 1.0,
                    iz as f64 * step - 1.0,
                );
                out.push(base + st.normal3().scale(step * 0.05));
            }
        }
    }
    out
}

fn sample_velocities(
    matter: &Matter,
    spec: SampleSpec,
    n: usize,
    pos: &[Vec3],
    seed: u64,
    key: u128,
    epoch: u32,
) -> Vec<Vec3> {
    let mut st = Stream::at(seed, key, epoch, Purpose::Velocities);
    let mut out = Vec::with_capacity(n);
    let turb = spec.turbulent_fraction.clamp(0.0, 1.0);
    let extent = {
        let mut m: f64 = 0.0;
        for p in pos.iter() {
            m = m.max(p.max_abs());
        }
        if m > 0.0 { m } else { 1.0 }
    };
    for i in 0..n {
        // Thermal part: isotropic Gaussian, i.e. Maxwell-Boltzmann.
        let thermal = st.normal3();
        if turb > 0.0 {
            // Turbulent part: a large-scale solenoidal field, giving neighbours
            // correlated velocities. Without this, "gas" looks like a gas of
            // independent points rather than a fluid, and the Larson
            // size-linewidth relation comes out flat.
            //
            // The positions are normalised before entering the trigonometry.
            // Feeding raw metres to `sin` at galactic scales evaluates the
            // sine of ~10^20 radians, where f64 has no fractional bits left and
            // the "field" is pure noise uncorrelated with position — which
            // silently defeats the entire point of the term.
            let p = pos[i].scale(1.0 / extent);
            let k1 = crate::math::v3(1.7, -0.9, 1.1);
            let k2 = crate::math::v3(-0.6, 1.5, 0.8);
            let s1 = (p.dot(k1)).sin();
            let s2 = (p.dot(k2)).cos();
            let swirl = crate::math::v3(s1 * k2.z - s2 * k1.z, s2 * k1.x - s1 * k2.x, s1 * k2.y - s2 * k1.y);
            out.push(thermal.scale(1.0 - turb) + swirl.scale(turb));
        } else {
            out.push(thermal);
        }
    }
    let _ = matter;
    out
}

fn sample_compositions(
    matter: &Matter,
    spec: SampleSpec,
    masses: &[f64],
    seed: u64,
    key: u128,
    epoch: u32,
) -> Vec<Composition> {
    let n = masses.len();
    if spec.composition_scatter <= 0.0 {
        return vec![matter.composition; n];
    }
    let mut st = Stream::at(seed, key, epoch, Purpose::Composition);
    let mut comps: Vec<Composition> = Vec::with_capacity(n);
    for _ in 0..n {
        let mut c = matter.composition.0;
        for v in c.iter_mut() {
            if *v > 0.0 {
                *v *= (1.0 + spec.composition_scatter * st.normal()).max(1e-6);
            }
        }
        comps.push(Composition(c).normalised());
    }
    // Exact rebalancing: the mass-weighted mean must equal the parent's
    // composition to the last bit, because baryon number, lepton number and
    // charge are all derived from it.
    //
    // Rescaling each element and then renormalising each body are two
    // constraints that fight: the renormalisation undoes part of the rescaling.
    // Alternating them converges geometrically (this is Sinkhorn scaling), and
    // eight rounds takes the residual to round-off. Doing it once — the obvious
    // implementation — leaves a 10^-3 error in the composition, which
    // propagates straight into baryon number and shows up as the world quietly
    // gaining nucleons every time a user zooms in.
    let total_mass = det_sum_by(n, &|i| masses[i]);
    for _round in 0..8 {
        for s in 0..COARSE_ELEMENTS {
            let have = det_sum_by(n, &|i| masses[i] * comps[i].0[s]) / total_mass;
            let want = matter.composition.0[s];
            if have > 1e-300 && want > 0.0 {
                let f = want / have;
                for c in comps.iter_mut() {
                    c.0[s] *= f;
                }
            } else if want <= 0.0 {
                for c in comps.iter_mut() {
                    c.0[s] = 0.0;
                }
            }
        }
        for c in comps.iter_mut() {
            *c = c.normalised();
        }
    }
    comps
}

// ---------------------------------------------------------------------------
// helpers
// ---------------------------------------------------------------------------

/// Shift positions so the centre of mass is at the origin, returning the shift
/// that was applied — callers with parallel geometry (joint locations, member
/// endpoints) must apply the same one or their geometry silently detaches from
/// the bodies it describes.
fn recentre(pos: &mut [Vec3], masses: &[f64], total: f64) -> Vec3 {
    let n = pos.len();
    let com = det_sum_v3_by(n, &|i| pos[i].scale(masses[i])).scale(1.0 / total);
    for p in pos.iter_mut() {
        *p -= com;
    }
    com
}

/// Choose the scale factor that makes `summarise` report exactly `target`.
/// `summarise` uses `1.291 * rms` (the RMS-to-uniform-sphere conversion), so we
/// invert that same expression rather than guessing.
/// Whether a body of this kind is a *thing*, and therefore cannot be in the
/// same place as another one.
///
/// The line is not "is it small" and not "which solver runs it": it is whether
/// one body stands for one object. A `Grain`, a `Molecule`, an `Atom`, a
/// `Nucleon`, a `Star` and a `Planet` each are one, and two of them at the same
/// point is a state that does not exist. A `Super` is a statistical stand-in
/// for many objects and a `GasParcel` is a smoothing volume whose whole method
/// depends on overlapping its neighbours — SPH with non-overlapping kernels
/// computes nothing. An `Electron` or a `Photon` has no hard core to speak of
/// at the scale a body radius describes.
fn is_impenetrable(kind: BodyKind) -> bool {
    matches!(
        kind,
        BodyKind::Star
            | BodyKind::CompactObject
            | BodyKind::Planet
            | BodyKind::Grain
            | BodyKind::Molecule
            | BodyKind::Atom
            | BodyKind::Nucleus
            | BodyKind::Nucleon
    )
}

/// Whether what this matter is drawn as is parcels of one gas, that press on one
/// another with the heat they hold.
///
/// Not where the pieces are things of their own, stars or rocks or molecules, whose going
/// about *is* the heat of the whole or is no heat at all; nor past the size of a star's
/// surroundings, where what is called a temperature is how fast stars go. **What a piece
/// is called does not make it one:** below ten kilometres a gas is drawn as grains or as
/// molecules by how its node was asked for, and eight thousand of them in 21 tonnes are
/// neither. A piece that stands for more than a thousand molecules is a parcel.
pub fn parcels_press(matter: &Matter, spec: &SampleSpec) -> bool {
    matter.is_pressing_gas()
        && match spec.kind {
            BodyKind::Star | BodyKind::CompactObject | BodyKind::Planet | BodyKind::Photon => false,
            BodyKind::GasParcel | BodyKind::Super => true,
            _ => Tier::containing(matter.radius) == Tier::Continuum && matter.particle_count() > 1e3 * spec.count.max(1) as f64,
        }
}

/// How many times the separation pass is allowed to run before the sampler
/// gives up and reports what is left.
///
/// A fixed point exists: `child_radius` gives an unstructured body half the
/// mean spacing, which fills exactly one eighth of the node's volume whatever
/// the count — well under the 0.64 of a random close packing — so there is
/// always room. What there is not always is *fast* convergence, and a pass
/// that ran until it converged would be an unbounded loop inside the one
/// function the whole engine's determinism rests on.
const SEPARATION_PASSES: usize = 24;

/// Push apart any two bodies whose surfaces overlap, or measure the worst
/// overlap without touching anything.
///
/// Jacobi rather than Gauss-Seidel — every displacement is accumulated against
/// the *same* starting positions and applied at the end — because the sweep
/// visits pairs in an order the neighbour grid chooses, and a solver that
/// depends on that order gives a different answer for the same node on a
/// different machine. Each pair is moved half the deficit from each side,
/// which leaves the centre of mass alone for an equal-mass pair and close to
/// it otherwise; `recentre` afterwards makes that exact.
///
/// Returns the worst overlap it saw, as a fraction of the pair's contact
/// distance.
fn push_apart(pos: &mut [Vec3], radii: &[f64], apply: bool) -> f64 {
    let n = pos.len();
    if n < 2 {
        return 0.0;
    }
    let reach = 2.0 * radii.iter().copied().fold(0.0f64, f64::max);
    if !(reach > 0.0) {
        return 0.0;
    }
    let grid = crate::neighbourhood::NeighbourGrid::of_points(pos.iter().copied(), reach);
    let mut shift = vec![Vec3::ZERO; n];
    let mut worst = 0.0f64;
    let mut nb: Vec<u32> = Vec::with_capacity(64);
    for i in 0..n {
        grid.neighbours(pos[i], &mut nb);
        for &jj in nb.iter() {
            let j = jj as usize;
            if j <= i {
                continue;
            }
            let contact = radii[i] + radii[j];
            if !(contact > 0.0) {
                continue;
            }
            let d = pos[j] - pos[i];
            let r = d.norm();
            if r >= contact {
                continue;
            }
            worst = worst.max((contact - r) / contact);
            if !apply {
                continue;
            }
            // Two bodies at exactly the same point have no line of centres, so
            // the direction is chosen from their indices — arbitrary, but the
            // same arbitrary choice on every machine and every regeneration.
            let dir = if r > 0.0 {
                d.scale(1.0 / r)
            } else {
                match (i + 3 * j) % 3 {
                    0 => Vec3 { x: 1.0, y: 0.0, z: 0.0 },
                    1 => Vec3 { x: 0.0, y: 1.0, z: 0.0 },
                    _ => Vec3 { x: 0.0, y: 0.0, z: 1.0 },
                }
            };
            let half = 0.5 * (contact - r);
            shift[i] -= dir.scale(half);
            shift[j] += dir.scale(half);
        }
    }
    if apply {
        for i in 0..n {
            pos[i] += shift[i];
        }
    }
    worst
}

/// Expected number of overlapping pairs in an independent draw, so the
/// separation pass can be skipped where it provably has nothing to do.
///
/// `n(n-1)/2` pairs, each overlapping with probability equal to the exclusion
/// volume over the node's volume. For a galaxy this is `3.6x10^-24` — a star
/// is 10^9 m across and its neighbours are 10^16 m away — and paying for a
/// grid over half a million bodies to discover that is the sort of cost that
/// ends up in `PERFORMANCE.md` for no reason. For a node of molecules at a
/// tenth of liquid density it is in the hundreds, which is exactly the case
/// this exists for.
fn expected_overlapping_pairs(radii: &[f64], node_radius: f64) -> f64 {
    let n = radii.len();
    if n < 2 || !(node_radius > 0.0) {
        return 0.0;
    }
    let mean_r = det_sum_by(n, &|i| radii[i]) / n as f64;
    let ratio = 2.0 * mean_r / node_radius;
    // (2r)^3 / R^3, the exclusion volume over the node's, the 4/3 pi cancelling.
    0.5 * (n as f64) * (n as f64 - 1.0) * ratio * ratio * ratio
}

fn radius_scale(pos: &[Vec3], masses: &[f64], total: f64, target: f64) -> f64 {
    let n = pos.len();
    let r2 = det_sum_by(n, &|i| masses[i] * pos[i].norm2()) / total;
    let rms = r2.max(0.0).sqrt();
    if rms > 0.0 && target > 0.0 {
        target / (1.291 * rms)
    } else {
        1.0
    }
}

fn inertia_tensor_of(pos: &[Vec3], masses: &[f64]) -> crate::math::Mat3 {
    inertia_of_slices(pos, masses)
}

/// Gravitational binding energy of the sampled configuration. Exact for small
/// sets; for large sets we use the analytic form for the profile, which is what
/// the sampled set converges to and avoids an O(n^2) blow-up during zoom.
fn potential_estimate(
    pos: &[Vec3],
    masses: &[f64],
    softening: f64,
    profile: Profile,
    matter: &Matter,
) -> f64 {
    let n = pos.len();
    if n <= 512 {
        let bodies: Vec<Body> = pos
            .iter()
            .zip(masses)
            .map(|(p, m)| Body {
                pos: *p,
                mass: *m,
                ..Default::default()
            })
            .collect();
        return mutual_gravitational_energy(&bodies, softening);
    }
    // Analytic coefficients: U = -k G M^2 / R.
    let k = match profile {
        Profile::Uniform => 0.6,
        Profile::Plummer => 0.5 * std::f64::consts::FRAC_PI_2 / 2.0,
        Profile::Disk { .. } => 0.4,
        Profile::Shell => 0.5,
        Profile::WoodsSaxon => 0.72,
        Profile::Lattice => 0.6,
    };
    let r = {
        let total = det_sum_by(n, &|i| masses[i]);
        let r2 = det_sum_by(n, &|i| masses[i] * pos[i].norm2()) / total;
        (r2.max(0.0).sqrt() * 1.291).max(1e-30)
    };
    -k * G * matter.mass * matter.mass / r
}

fn child_radius(matter: &Matter, spec: SampleSpec, mass: f64, n: usize) -> f64 {
    match spec.kind {
        BodyKind::Star => {
            // Main-sequence mass-radius relation, both branches.
            let m = mass / M_SUN;
            let r = if m < 1.0 {
                m.powf(0.8)
            } else {
                m.powf(0.57)
            };
            r * R_SUN
        }
        BodyKind::Nucleus | BodyKind::Nucleon => {
            let a = (mass / AMU).max(1.0);
            1.2e-15 * a.cbrt()
        }
        BodyKind::Atom => BOHR,
        BodyKind::Electron => LAMBDA_COMPTON_E,
        BodyKind::Photon => 0.0,
        _ => matter.radius / (n as f64).cbrt() * 0.5,
    }
}

/// Largest share of a materialisation budget that unstructured matter may take,
/// however much of the mass it represents.
pub const LITTER_BUDGET_SHARE: f64 = 0.15;

/// Geometry handed to [`close_books`]: where the parts are, how heavy they are,
/// and what they are made of. Produced either by the max-entropy samplers above
/// or by a developmental program in `morph.rs`.
pub(crate) struct Parts {
    pub pos: Vec<Vec3>,
    pub masses: Vec<f64>,
    pub comps: Vec<Composition>,
    /// Per-part radii. Empty means "derive them from the spec".
    pub radii: Vec<f64>,
    pub kind: BodyKind,
    /// The angular momentum the parts carry by going round, or `None` for all
    /// of it — parcels, which are points. What a structure's parts do not
    /// carry by going round is their own turning, and rides in their spin
    /// (`close_books`, step 6.5). See `sample_structured`.
    pub carried: Option<Vec3>,
}

/// Project a set of parts onto the conserved-quantity constraint surface and
/// emit bodies.
///
/// This is the single implementation of the engine's central guarantee, shared
/// by every way of producing geometry. A structured object generated by a
/// growth program goes through exactly the same projection as a sampled gas
/// cloud, which is the reason adding morphology did not require a second
/// conservation story — only a second way of choosing where the parts go.
#[allow(clippy::too_many_arguments)]
pub(crate) fn close_books(
    matter: &Matter,
    parts: Parts,
    resid: Vec<Vec3>,
    phi: f64,
    random_ke_target: f64,
    omega: Vec3,
    ke_rot: f64,
    scale: f64,
    report: &mut SampleReport,
) -> Vec<Body> {
    let Parts { pos, masses, comps, radii, kind, carried } = parts;
    let n = pos.len();
    let spec = SampleSpec::new(n.max(1), Profile::Uniform, MassSpectrum::Equal, kind);
    let inertia = inertia_of_slices(&pos, &masses);
    let mut resid = resid;

    // (a) remove net momentum
    let p_res = det_sum_v3_by(n, &|i| resid[i].scale(masses[i]));
    let v_mean = p_res.scale(1.0 / matter.mass);
    for v in resid.iter_mut() {
        *v -= v_mean;
    }
    // (b) remove net angular momentum
    let l_res = det_sum_v3_by(n, &|i| pos[i].cross(resid[i].scale(masses[i])));
    if let Some(w) = inertia.solve(l_res) {
        for i in 0..n {
            resid[i] -= w.cross(pos[i]);
        }
        let p2 = det_sum_v3_by(n, &|i| resid[i].scale(masses[i])).scale(1.0 / matter.mass);
        for v in resid.iter_mut() {
            *v -= p2;
        }
    }
    // `resid` now carries zero momentum and zero angular momentum, so it can be
    // scaled freely without disturbing either constraint.

    let ke_res = det_sum_by(n, &|i| 0.5 * masses[i] * resid[i].norm2());
    let mut s = if ke_res > 0.0 {
        ((random_ke_target - ke_rot).max(0.0) / ke_res).sqrt()
    } else {
        0.0
    };
    let mut om = omega;
    let mut vb = matter.momentum.scale(1.0 / matter.mass);

    // Targets, stated in exactly the form `summarise` will measure them.
    let p_target = matter.momentum;
    // The points go round with what is not the parts' own turning.
    let l_target = carried.unwrap_or(matter.spin);
    let k_target = random_ke_target + crate::state::bulk_kinetic(matter.mass, matter.momentum);

    let mut vel = vec![Vec3::ZERO; n];
    let build = |vel: &mut Vec<Vec3>, s: f64, om: Vec3, vb: Vec3| {
        for i in 0..n {
            vel[i] = resid[i].scale(s) + om.cross(pos[i]) + vb;
        }
    };
    let com_now = det_sum_v3_by(n, &|i| pos[i].scale(masses[i])).scale(1.0 / matter.mass);
    let mut gmass = vec![0.0f64; n];
    for _pass in 0..10 {
        build(&mut vel, s, om, vb);
        // The functionals are evaluated straight from the slices. Materialising
        // a `Vec<Body>` per pass (three per pass, at 184 bytes each) dominated
        // the cost of sampling — it was more expensive than every physical
        // computation in the sampler put together.
        for i in 0..n {
            gmass[i] = crate::coords::gamma(vel[i]) * masses[i];
        }
        let p_now = det_sum_v3_by(n, &|i| vel[i].scale(gmass[i]));
        let l_now = det_sum_v3_by(n, &|i| (pos[i] - com_now).cross(vel[i].scale(gmass[i])));
        let k_now = det_sum_by(n, &|i| (crate::coords::gamma(vel[i]) - 1.0) * masses[i] * crate::units::C2);

        // Energy: evaluate at s = 0 to isolate the part that does not scale.
        let k_fixed = det_sum_by(n, &|i| {
            let v = om.cross(pos[i]) + vb;
            (crate::coords::gamma(v) - 1.0) * masses[i] * crate::units::C2
        });

        let gm = det_sum_by(n, &|i| gmass[i]);
        if gm > 0.0 {
            vb += (p_target - p_now).scale(1.0 / gm);
        }
        let inertia_rel = inertia_of_slices(&pos, &gmass);
        if let Some(dw) = inertia_rel.solve(l_target - l_now) {
            om += dw;
        }
        let denom = k_now - k_fixed;
        if denom > 0.0 && (k_target - k_fixed) > 0.0 {
            s *= ((k_target - k_fixed) / denom).sqrt();
        }
    }
    build(&mut vel, s, om, vb);

    report.realised_radius = matter.radius * scale;
    report.rotational_fraction = if random_ke_target > 0.0 {
        ke_rot / random_ke_target
    } else {
        0.0
    };
    report.potential = phi;

    // ---- 6. composition, charge, internal energy ------------------------
    let mut bodies: Vec<Body> = Vec::with_capacity(n);
    for i in 0..n {
        let frac = masses[i] / matter.mass;
        bodies.push(Body {
            pos: pos[i] + matter.com,
            vel: vel[i],
            mass: masses[i],
            radius: if radii.is_empty() {
                child_radius(matter, spec, masses[i], n)
            } else {
                radii[i]
            },
            charge: matter.charge * frac,
            internal_energy: 0.0,
            temperature: matter.temperature,
            composition: comps[i],
            spin: Vec3::ZERO,
            slot: i as u32,
            kind: spec.kind,
            ..Body::default()
        });
    }

    // ---- 6.4 close the energy books exactly -----------------------------
    //
    // The velocity scaling above hits the energy target by iteration, and
    // iteration can fall short: an extreme mass spectrum makes the inertia
    // tensor ill-conditioned, and the rotational and residual components stop
    // separating cleanly. Rather than iterate harder and hope, close the
    // remaining gap *algebraically*.
    //
    // `summarise` computes the parent's internal energy as
    // `E_kinetic + sum(U_i) - K_bulk`, so `sum(U_i)` is a free parameter that
    // appears linearly and affects neither momentum nor angular momentum.
    // Solving for it makes total energy exact by construction for any
    // configuration whatsoever, and turns the velocity iteration from a
    // correctness requirement into a quality one: the better it converges, the
    // more of the energy sits where it physically belongs (bulk motion) rather
    // than in the internal account.
    {
        let e_kin = crate::state::kinetic_energy_of(&bodies);
        let target_internal_sum = crate::state::bulk_kinetic(matter.mass, matter.momentum)
            + matter.internal_energy
            + matter.gravitational_binding
            - phi
            - e_kin;
        report.internal_energy_residual = if matter.internal_energy.abs() > 0.0 {
            target_internal_sum / matter.internal_energy.abs()
        } else {
            0.0
        };
        for b in bodies.iter_mut() {
            b.internal_energy = target_internal_sum * (b.mass / matter.mass);
        }
    }

    // ---- 6.5 residual angular momentum becomes intrinsic spin -----------
    //
    // Some configurations simply cannot carry the requested angular momentum
    // as orbital motion: two point masses have no moment of inertia about their
    // own axis, and a collinear set has none about the line. The inertia solve
    // correctly reports this as singular. The angular momentum still has to go
    // somewhere, and the honest place is the children's intrinsic spin — which
    // is exactly what the parent's spin *was* before we refined it, one level
    // down. Distributing it by mass fraction makes L exact to round-off in
    // every configuration, degenerate or not, and disturbs neither momentum nor
    // energy (intrinsic spin energy stays in the parent's internal budget).
    {
        let com_now = det_sum_v3_by(n, &|i| bodies[i].pos.scale(bodies[i].mass)).scale(1.0 / matter.mass);
        let l_now = crate::state::total_spin(&bodies, com_now);
        let residual = matter.spin - l_now;
        for b in bodies.iter_mut() {
            b.spin += residual.scale(b.mass / matter.mass);
        }
    }

    // ---- 7. verify, do not assume ---------------------------------------
    //
    // Measured with the same potential estimator the engine will use when it
    // coarsens these bodies back down, because "conserved" is only meaningful
    // relative to a fixed definition of the terms.
    let mut back = crate::state::summarise(&bodies, phi);
    // These are properties the children cannot report on — the node's
    // surroundings, the free energy locked in its structure, and what it has
    // already dumped into the environment — so they pass through both
    // directions unchanged.
    back.external_potential = matter.external_potential;
    back.chemical_energy = matter.chemical_energy;
    back.entropy_exported = matter.entropy_exported;
    let scales = crate::state::Scales::of(&bodies);
    report.conservation_error = back.conserved().error_against(&matter.conserved(), &scales);
    report.scales = scales;

    bodies
}

/// Materialise a structure from its developmental state instead of from a
/// distribution.
///
/// The only thing that changes is where the parts come from. Everything after
/// that — the momentum, angular-momentum and energy projection, the algebraic
/// energy close, the intrinsic-spin residual, the verification — is the same
/// [`close_books`] the sampled path uses. A generated oak is held to exactly
/// the conservation standard a gas cloud is, because it goes through exactly
/// the same code.
///
/// Two things differ from `sample`, and both follow from the same principle:
/// **the developmental state is the authority on the structure's geometry.**
///
/// * The positions are *not* rescaled to hit some independently-stored radius.
///   The morphology decides how big the thing is, and the matter's radius is
///   kept equal to `Morphology::extent()` by the growth step, so the two agree
///   by construction rather than by correction.
/// * There is no gravitational relaxation loop. A tree is held together by
///   chemistry, not self-gravity, and expanding it until it is gravitationally
///   comfortable would be nonsense — its size is set by how much it has grown.
pub fn sample_structured(
    matter: &Matter,
    morph: &crate::morph::Morphology,
    budget: usize,
    world_seed: u64,
    path_key: u128,
    epoch: u32,
    gravity: crate::math::Vec3,
) -> (Vec<Body>, crate::topology::Topology, SampleReport) {
    sample_structured_in(
        matter,
        morph,
        budget,
        world_seed,
        path_key,
        epoch,
        Setting { gravity, rest_density: 0.0, turning: None },
    )
}

/// [`sample_structured`], in a setting: a liquid remainder is laid into the
/// structure the way a liquid lies, rather than scattered through it. See
/// [`packed_positions`].
pub fn sample_structured_in(
    matter: &Matter,
    morph: &crate::morph::Morphology,
    budget: usize,
    world_seed: u64,
    path_key: u128,
    epoch: u32,
    setting: Setting,
) -> (Vec<Body>, crate::topology::Topology, SampleReport) {
    let gravity = setting.gravity;
    let mut report = SampleReport {
        count: budget,
        ..Default::default()
    };
    if matter.mass <= 0.0 || !matter.is_finite() {
        return (Vec::new(), crate::topology::Topology::default(), report);
    }

    // ---- 1. geometry from the program -----------------------------------
    //
    // A node holding a structure is not made *only* of that structure: a forest
    // node has air, soil and leaf litter in it too. So the mass splits, and the
    // unstructured remainder is sampled the ordinary way and appended. Assuming
    // the node is nothing but structure is fine right up until a limb is
    // severed, at which point the structure's mass drops while the node's does
    // not, and the missing mass gets silently redistributed into the surviving
    // branches — a tree that grows heavier every time you prune it.
    let structural = morph.built.clamp(0.0, matter.mass);
    let residual = (matter.mass - structural).max(0.0);
    let residual_frac = residual / matter.mass;

    // Budget is allocated by *salience*, not by mass. Unstructured matter is
    // interchangeable — any sample of it is as good as any other — so a handful
    // of parcels represents it as well as thousands would. Structure is the
    // opposite: its specific arrangement is the whole information content, and
    // it is what an observer is looking at. Splitting the budget by mass gave a
    // 60-tonne forest floor 94% of it and left a three-tonne tree with 500
    // members.
    let litter_share = residual_frac.min(LITTER_BUDGET_SHARE);
    let skel = morph.render(((budget as f64) * (1.0 - litter_share)).round().max(1.0) as usize);
    let n_struct = skel.len();
    if n_struct == 0 {
        return (Vec::new(), crate::topology::Topology::default(), report);
    }

    let skel_geom = skel.clone();
    let mut masses = skel.mass;
    let m_sum = det_sum_by(n_struct, &|i| masses[i]);
    let k = if m_sum > 0.0 { structural / m_sum } else { 0.0 };
    for m in masses.iter_mut() {
        *m *= k;
    }

    let mut pos_all = skel.pos;
    let mut radii_all = skel.radius;
    // What the parts are made of. A grown program lays down its own substrate;
    // an assembled thing was *made* out of whatever the node already holds, so
    // its parts are the node's own composition and asking the program would be
    // asking the wrong question — a box of oak planks on a steel frame is not
    // `Program::Tree`'s substrate however the planks were grown.
    // **What it is made of, from the individual and not from its kind.**
    // `docs/PLAY.md` D11 retired `Program::substrate`: a structure is made of
    // the feedstock it was built from, which it records as it takes it in. A
    // structure a scenario simply *stated* has taken nothing in, so what it is
    // made of is what its node is made of — which is also the assembled case,
    // for the reason above.
    let substrate = if morph.is_assembled() { matter.composition } else { morph.made_of(matter.composition) };
    let mut comps: Vec<Composition> = vec![substrate; n_struct];

    // The unstructured remainder: litter, air, rubble. Sampled from the same
    // max-entropy machinery every other node uses.
    // **Unless it is a liquid**, which lies at the bottom of whatever holds it
    // at the spacing its own density gives it, and fills around the
    // structure's parts rather than through them. What is left at the top is
    // level, and that is a free surface: `docs/PLAY.md` §4.3's first piece,
    // with its height derived from how much liquid there is and what shape the
    // structure is, and nothing stored for it.
    let liquid = matter.mixture.in_phase(crate::chem::Phase::Liquid);
    // Below a part in 10^12 of the node there is no remainder, only the
    // rounding of the one subtracted from the other — the same floor the
    // litter below has. Laid as a free surface, the rounding left by taking a
    // patch of shore's water back out of it before a redraw had parcels
    // 1e-5 m apart, and a floor gridded at that across a metre and a half ran
    // the machine out of memory.
    let laid = if residual > 0.0 && residual_frac > 1e-12 && setting.rest_density > 0.0 && liquid >= 0.5 * residual_frac {
        let n_res = ((budget as f64) * litter_share).round().max(1.0) as usize;
        let spacing = (residual / n_res as f64 / setting.rest_density).cbrt();
        let ground = Ground::of(&Solid::of(morph, &skel_geom), gravity, spacing);
        let p = ground.lay(n_res, matter.radius);
        (p.len() == n_res).then_some((p, residual / n_res as f64))
    } else {
        None
    };
    if let Some((spots, each)) = laid {
        // A parcel of liquid is the cell it fills, so it carries that cell's
        // equivalent radius — a promoted parcel takes its tier from it, and a
        // radius of zero made one a nucleus.
        let cell = (each / setting.rest_density).cbrt() * (3.0 / (4.0 * std::f64::consts::PI)).cbrt();
        for p in spots {
            pos_all.push(p);
            masses.push(each);
            radii_all.push(cell);
            comps.push(matter.composition);
        }
    } else if residual > 0.0 && residual_frac > 1e-12 {
        let n_res = ((budget as f64) * litter_share).round().max(1.0) as usize;
        let mut st = Stream::at(world_seed, path_key, epoch, Purpose::Positions);
        let each = residual / n_res as f64;
        for _ in 0..n_res {
            // Litter is drawn in the unit ball and lives in the node's own
            // metres, so it is placed at the node's radius rather than at the
            // recipe's — the two are the same thing once the structure is
            // sized, and this is what keeps a node's loose matter inside it.
            pos_all.push(st.in_ball().scale(matter.radius));
            masses.push(each);
            radii_all.push(0.0);
            comps.push(matter.composition);
        }
    }
    let n = pos_all.len();
    report.count = n;
    report.structural_parts = n_struct;

    // **The recipe states metres, and the bodies go where it says.**
    //
    // This used to rescale the whole skeleton until `summarise` reported
    // `matter.radius` back, on the reasoning that the generator worked in units
    // of the structure's own extent — which meant the size a program *stated*
    // and the size it was *drawn* at were two different numbers. Measured, as
    // the factor the drawing was inflated by: tree 1.44, coral 1.53, tower
    // 0.89, wall 0.76, settlement 0.95. A tree was drawn 44% taller than its
    // own height.
    //
    // A generated program places its parts in metres and `extent()` is the
    // bounding radius of what it will place, so the two agree by construction
    // and there is nothing to reconcile. The scale survives as a *number* only
    // because the topology and the litter are expressed against it, and it is
    // one.
    let mut pos = pos_all;
    let com_shift = recentre(&mut pos, &masses, matter.mass);
    let scale = 1.0;

    // Member radii are set by the *density*, not by the position scale.
    //
    // Scaling radii geometrically alongside positions looks harmless and is
    // not: the resulting members enclose a volume with no relation to the mass
    // they carry. It produced a 13 m tree with a half-metre trunk radius —
    // three times the whole tree's volume in the trunk alone. Section modulus
    // goes as r^3, so a factor of two in radius is a factor of eight in
    // apparent strength, and every structural conclusion drawn from it would
    // have been wrong.
    let mut radii: Vec<f64> = radii_all.iter().map(|r| r * scale).collect();
    // Half-extents where the generator stated a box. Positions scaled, so these
    // scale with them; the cross-section correction below then moves only the
    // axes the generator did not lay out.
    let mut halves: Vec<Vec3> = skel_geom
        .half
        .iter()
        .map(|h| h.scale(scale))
        .collect();
    halves.resize(n, Vec3::ZERO);
    {
        let target_volume = structural / morph.density();
        let mut current = 0.0;
        for i in 0..n_struct.min(radii.len()) {
            if halves[i] != Vec3::ZERO {
                // A filled box, and the volume is the box's.
                let h = halves[i];
                current += 8.0 * h.x * h.y * h.z;
                continue;
            }
            let len = (skel_geom.tip[i] - skel_geom.base[i]).norm() * scale;
            current += std::f64::consts::PI * radii[i] * radii[i] * len;
        }
        if current > 0.0 && target_volume > 0.0 {
            // Both kinds scale as `f^2`: a tube's radius and a box's two free
            // axes. So the correction is the same square root it always was,
            // and a structure of mixed parts needs no second pass.
            let f = (target_volume / current).sqrt();
            for i in 0..n_struct.min(radii.len()) {
                if halves[i] == Vec3::ZERO {
                    radii[i] *= f;
                    continue;
                }
                // A box moves on the axes the generator said were free, and the
                // volume still has to scale as `f^2`, so `k` free axes each
                // take the `2/k` power. None free means the box is fully
                // stated and the discrepancy is the structure's own density
                // rather than a shape to be corrected.
                let mask = skel_geom.free_axes(i);
                let k = (mask.count_ones() as f64).max(0.0);
                if k == 0.0 {
                    continue;
                }
                let g = f.powf(2.0 / k);
                let h = halves[i];
                halves[i] = crate::math::v3(
                    if mask & crate::morph::FREE_X != 0 { h.x * g } else { h.x },
                    if mask & crate::morph::FREE_Y != 0 { h.y * g } else { h.y },
                    if mask & crate::morph::FREE_Z != 0 { h.z * g } else { h.z },
                );
                // **The section is not the bounding radius.** A member's
                // radius is what the frame solve reads for its stiffness and
                // its strength, and handing it the half-diagonal of a floor
                // plate gave a 77 m span a 54.8 m section — a member stiffer
                // than the rest of the tower put together, and a linear system
                // that ran to its iteration cap and returned noise. The honest
                // section of a box is the circle of the same area across it.
                let axial = skel_geom.axial_axis(i);
                let h = [halves[i].x, halves[i].y, halves[i].z];
                let (a, b) = match axial {
                    0 => (h[1], h[2]),
                    1 => (h[0], h[2]),
                    _ => (h[0], h[1]),
                };
                radii[i] = (4.0 * a * b / std::f64::consts::PI).sqrt().max(1e-12);
            }
            report.radius_correction = f;
        }
    }

    // ---- 2. energy budget ------------------------------------------------
    let softening = matter.radius / (n as f64).cbrt() * 0.1;
    let phi = potential_estimate(&pos, &masses, softening, Profile::Uniform, matter);
    // Same expression the sampled path uses. Self-gravity is negligible for a
    // structure, so this is essentially the thermal budget, but it is written
    // the same way so that the two paths cannot drift apart.
    let random_ke_target = (matter.internal_energy + matter.gravitational_binding - phi)
        .max(matter.internal_energy.abs().max(1e-30));
    // **A part is a macroscopic object, not a molecule**, and it does not carry
    // the whole node's thermal energy as motion.
    //
    // For a *sampled* node a body is a stand-in for an ensemble and its random
    // velocity is exactly how the temperature is represented. For a structured
    // one the parts are members, panels, cells — things — and equipartition
    // over them is `3/2 n k T`, not `3/2 N k T` over the molecules. Measured,
    // the difference is not subtle: a 4733 kg tree at 290 K has 1.05e8 J of
    // thermal energy, and spreading it over five hundred members gave each of
    // them 210 m/s of "jitter". A planet's six surface patches got 60 km/s and
    // left the planet.
    //
    // The remainder is not lost: `close_books` closes the energy books through
    // the bodies' own internal accounts, which is where a part's heat belongs
    // — inside it. `summarise` adds those back, so the node's temperature comes
    // out the same either way and only the *place* the energy sits changes.
    let equipartition = 1.5 * (n as f64) * crate::units::K_B * matter.temperature.max(0.0);
    let random_ke_target = random_ke_target.min(equipartition.max(1e-30));

    // ---- 3. thermal jitter, then the shared projection --------------------
    //
    // A structure is not motionless: its parts vibrate at the ambient
    // temperature. Sampling that jitter and then projecting it is what lets a
    // tree carry a temperature, radiate, and respond to being hit.
    let mut st = Stream::at(world_seed, path_key, epoch, Purpose::ThermalNoise);
    let resid: Vec<Vec3> = (0..n).map(|_| st.normal3()).collect();

    // **A structure's parts go round with it**, at the node's own angular
    // velocity, and what that leaves of its angular momentum is the parts'
    // own turning. Solving for the spin that points at the parts' centres
    // would carry — which is what a cloud of parcels is — spun a planet's six
    // faces 1.908 times faster than the ground they are made of, because a
    // point at a face's centre of mass holds far less `r x p` than the shell it
    // stands for; the faces slid over their own planet at 321 m/s. The parts'
    // own turning rides in their spin (`close_books`, step 6.5), and the total
    // is exact either way.
    //
    // **The angular velocity is the node's turning, not its angular momentum
    // over a sphere's inertia** — the owner's decision for Phase 5, that a
    // node turns by an offset from its parent's. A face of a planet is a
    // slab, and `L / (0.4 m r^2)` of the equivalent sphere drew its pieces at
    // 0.63 of the ground's rate; they slipped over the turning ground at 5.6
    // to 8.2 km/s by the sixth hour of being solved.
    let omega = setting.turning.unwrap_or_else(|| matter.angular_velocity());
    let slices = inertia_of_slices(&pos, &masses);
    let carried = slices.mul_vec(omega);
    let ke_rot = 0.5 * omega.dot(carried);

    let member_radii = radii.clone();
    let parts = Parts {
        pos,
        masses,
        comps,
        radii,
        kind: morph.body_kind(),
        carried: Some(carried),
    };
    let bodies = close_books(
        matter,
        parts,
        resid,
        phi,
        random_ke_target,
        omega,
        ke_rot,
        scale,
        &mut report,
    );

    // The joints, in the same index space and the same units as the bodies.
    // Regenerated from the program exactly as the geometry is, so cohesion
    // costs no more to store than shape does.
    let mut topo = crate::topology::Topology::from_skeleton(
        &skel_geom,
        morph.material(),
        com_shift,
        scale,
        &member_radii,
        bodies.len(),
    );

    // Analysed, then proportioned, on creation.
    //
    // The generator decides where members go. It has no way to know what any of
    // them will carry, so the radii it produces are a shape scaled as a group
    // to match the structural mass — which leaves a few members at the point of
    // failure and most of the material in members doing nothing. One analysis
    // and a few passes of fully-stressed sizing fixes both, at the mass the
    // structure already had.
    //
    // This runs every time the structure is materialised, and it must: the
    // radii are regenerated from the program like everything else, so the
    // optimisation has to be part of the regeneration or it would be lost the
    // first time anybody looked away.
    let mut bodies = bodies;
    // **A part that stated a box presents one.** The three fields a body
    // carries for this are stamped back on for a generated structure exactly as
    // they are for an assembled one below: a wall's blocks and a patch's
    // columns are filled solids, and a body that came back a sphere would have
    // lost what the generator wrote down.
    for (i, b) in bodies.iter_mut().enumerate().take(n_struct) {
        if let Some(q) = skel_geom.orientation.get(i) {
            b.orientation = *q;
        }
        if halves.get(i).copied().unwrap_or(Vec3::ZERO) != Vec3::ZERO {
            b.half = halves[i];
            b.radius = b.half.norm();
        }
    }
    // **An assembled thing is the size somebody made it.** Fully-stressed
    // sizing is how a *grown* structure proportions itself — a tree that has
    // been standing for thirty years has put wood where the load is, and
    // regenerating it without that step would regenerate a tree that could not
    // stand up. A box of 25 mm planks glued along their edges has had no such
    // process applied to it, and re-sizing its seams until they could carry the
    // load would silently make every join as strong as it needed to be, which
    // is the same thing as it never coming apart.
    if morph.is_assembled() {
        // **The parts *are* the bodies.** A recipe that stated an extent, an
        // orientation and a substance and then handed the solver a list of
        // featureless spheres would have lost exactly what it was written down
        // to keep, so the three fields a body carries for this reason are
        // stamped back on. Positions were scaled to the node's radius on the
        // way through, so extents scale with them.
        if let Some(a) = morph.assembly() {
            for (b, part) in bodies.iter_mut().zip(a.parts.iter()) {
                b.orientation = part.orientation;
                b.substance = part.substance;
                if part.is_boxed() {
                    b.half = part.half.scale(scale);
                    b.radius = b.half.norm();
                }
            }
        }
        return (bodies, topo, report);
    }
    // **Nor is ground, or anything else that neither grew nor was built.**
    // It is the shape its recipe states: a patch of an Earth's ground
    // proportioned against two and a half gravities and a design wind came
    // back with every cell and every column under it half as deep again, each
    // about its own middle, so that the columns stood 5.7 cm up through the
    // cells they were meant to be under and the surface water lay on was
    // theirs.
    if !morph.proportions_itself() {
        return (bodies, topo, report);
    }
    let (cases, passes) = if topo.is_determinate() {
        (design_cases(morph, &bodies, &topo, 3, gravity), crate::solvers::structure::DESIGN_PASSES)
    } else {
        // A redundant structure costs a conjugate-gradient solve per case per
        // pass, and the frame budget has to survive the observer looking at a
        // city. Two directions and two passes is what fits.
        (design_cases(morph, &bodies, &topo, 2, gravity), 2)
    };
    report.design = crate::solvers::structure::optimise(&mut bodies, &mut topo, &cases, passes);
    (bodies, topo, report)
}

/// The loads a structure is proportioned against when it is created.
///
/// Its own weight; a vertical overload standing in for anything that settles on
/// it — snow, fruit, a floor's contents; and the flow its program says it lives
/// in, from several directions. Sizing against a single case produces a
/// structure that is optimal for that case and brittle in every other, which is
/// how a tree proportioned only for a westerly ends up falling over in an
/// easterly.
fn design_cases(
    morph: &crate::morph::Morphology,
    bodies: &[Body],
    topo: &crate::topology::Topology,
    directions: usize,
    gravity: crate::math::Vec3,
) -> Vec<crate::solvers::structure::LoadField> {
    use crate::solvers::structure as st;
    let ambient = 290.0;
    let mut cases = Vec::with_capacity(directions + 1);

    // Vertical overload. Not a weather preset — a body-force field at two and a
    // half *local* gravities, which is what any load that settles on a structure
    // looks like to the members carrying it: snow on a crown, a fruit crop, a
    // floor's contents. Four was tried and is worse: the vertical case then
    // dominates the envelope and the structure is starved of what it needs to
    // stand up in a wind.
    //
    // Local, because the multiple is the design margin and the field is the
    // physics. A lunar building carries lunar snow, and proportioning it against
    // 2.5 Earth gravities would size every member for a load it will never see.
    let mut heavy = st::LoadField::new(bodies.len(), ambient);
    heavy.apply(
        &st::Mechanism::BodyAcceleration(gravity.scale(2.5)),
        bodies,
        topo,
    );
    cases.push(heavy);

    let (speed, density) = morph.program.design_flow();
    for k in 0..directions.max(1) {
        let angle = std::f64::consts::TAU * k as f64 / directions.max(1) as f64;
        let mut field = st::LoadField::new(bodies.len(), ambient);
        if speed > 0.0 {
            field.apply(
                &st::Mechanism::FlowDrag {
                    velocity: crate::math::v3(speed * angle.cos(), speed * angle.sin(), 0.0),
                    fluid_density: density,
                    drag_coefficient: 1.2,
                },
                bodies,
                topo,
            );
        }
        field.apply(&st::weather::gravity(gravity), bodies, topo);
        cases.push(field);
    }
    cases
}


/// How many bodies a materialisation may actually produce.
///
/// The requested count, bounded by physics wherever the bodies are countable
/// things rather than statistical stand-ins. See the note in [`sample`].
fn particle_limit(matter: &Matter, spec: SampleSpec) -> usize {
    let requested = spec.count.max(1);
    let cap = match spec.kind {
        BodyKind::Atom | BodyKind::Molecule => {
            let each = matter.composition.mean_atomic_mass();
            if each > 0.0 { matter.mass / each } else { f64::INFINITY }
        }
        // The baryon number *is* the nucleon count. There is no arguing with it.
        BodyKind::Nucleon => matter.baryon_number,
        BodyKind::Electron => matter.lepton_number,
        _ => f64::INFINITY,
    };
    if cap.is_finite() && cap >= 1.0 {
        // Rounded, not truncated: an iron nucleus carries 55.845 atomic mass
        // units and has fifty-six nucleons, and flooring gives it fifty-five.
        requested.min(cap.round() as usize)
    } else if cap.is_finite() {
        1
    } else {
        requested
    }
}

/// The default refinement policy, with the resolution tiers scaled to a budget.
///
/// This is the engine's "what is the universe made of" table. Each entry says
/// how many children a node of that tier has, how they are arranged, and how
/// mass is divided among them. Changing a line here changes the character of
/// the world at that scale and nothing else — the conservation machinery,
/// scheduler and observation path are all indifferent to it.
pub fn budgeted_spec(tier: Tier, requested: usize) -> SampleSpec {
    let mut spec = default_spec(tier);
    // Below the molecular tier the count is a number of *particles*, not a
    // resolution. A carbon atom has six electrons and an iron nucleus
    // fifty-six nucleons whatever the frame budget says, and a viewer that
    // offers to render five thousand of them is offering nonsense.
    if tier < Tier::Atomic {
        spec.count = requested.clamp(64, 40_000);
    }
    spec
}

/// The default refinement policy: how each tier splits into the next.
pub fn default_spec(tier: Tier) -> SampleSpec {
            match tier {
        // A galaxy resolves into star-forming complexes and dark matter.
        Tier::Galactic => SampleSpec {
            count: 20_000,
            profile: Profile::Disk { scale_height_ratio: 0.12 },
            spectrum: MassSpectrum::Equal,
            kind: BodyKind::Super,
            composition_scatter: 0.15,
            turbulent_fraction: 0.3,
        },
        // A complex resolves into individual stars, drawn from the IMF — which
        // is where "a statistical stand-in" becomes "a particular star".
        Tier::Stellar => SampleSpec {
            count: 4_000,
            profile: Profile::Plummer,
            spectrum: MassSpectrum::Kroupa { min_msun: 0.08, max_msun: 60.0 },
            kind: BodyKind::Star,
            composition_scatter: 0.05,
            turbulent_fraction: 0.45,
        },
        // A star resolves into its structural shells; a planet into its layers.
        Tier::Planetary => SampleSpec {
            count: 2_000,
            profile: Profile::Plummer,
            spectrum: MassSpectrum::PowerLaw { alpha: -1.5, ratio: 30.0 },
            kind: BodyKind::GasParcel,
            composition_scatter: 0.02,
            turbulent_fraction: 0.6,
        },
        // Continuum material resolves into fluid parcels or grains.
        Tier::Continuum => SampleSpec {
            count: 4_000,
            profile: Profile::Uniform,
            spectrum: MassSpectrum::Equal,
            kind: BodyKind::Grain,
            composition_scatter: 0.01,
            turbulent_fraction: 0.2,
        },
        // A parcel resolves into molecules.
        Tier::Molecular => SampleSpec {
            count: 8_000,
            profile: Profile::Uniform,
            spectrum: MassSpectrum::CoarseElement,
            kind: BodyKind::Molecule,
            composition_scatter: 0.0,
            turbulent_fraction: 0.0,
        },
        // A molecule resolves into atoms. Eight of them, not sixty-four: the
        // node's radius came from the molecule it represents, and packing
        // sixty-four atoms into a molecule-sized sphere puts every pair well
        // inside its own Lennard-Jones radius, where the potential is hundreds
        // of electron volts and the configuration is not a molecule at all.
        Tier::Atomic => SampleSpec {
            count: 8,
            profile: Profile::Lattice,
            spectrum: MassSpectrum::CoarseElement,
            kind: BodyKind::Atom,
            composition_scatter: 0.0,
            turbulent_fraction: 0.0,
        },
        // An atom resolves into a nucleus of nucleons. Below this the engine
        // stops producing trajectories and switches to the statistical
        // description in `solvers::quantum` — not because it runs out of
        // compute, but because there is nothing else there to describe.
        Tier::Nuclear => SampleSpec {
            count: 56,
            profile: Profile::WoodsSaxon,
            spectrum: MassSpectrum::Equal,
            kind: BodyKind::Nucleon,
            composition_scatter: 0.0,
            turbulent_fraction: 0.0,
        },
    }
}


/// The tier a body of this kind belongs to.
///
/// The inverse of the refinement table: given something that has been made,
/// which scale is it a thing at. Used to tell a caller's *intent* apart from a
/// caller's *mistake* when the spec it supplied does not match the tier a
/// child's radius put it in — asking to split an atom into nucleons is a
/// deliberate step finer, and asking to split an atom into molecules is not.
pub fn tier_of(kind: BodyKind) -> Tier {
    match kind {
        BodyKind::Super => Tier::Galactic,
        BodyKind::Star | BodyKind::CompactObject => Tier::Stellar,
        BodyKind::Planet | BodyKind::GasParcel => Tier::Planetary,
        BodyKind::Grain => Tier::Continuum,
        BodyKind::Molecule => Tier::Molecular,
        BodyKind::Atom => Tier::Atomic,
        BodyKind::Nucleus | BodyKind::Nucleon | BodyKind::Electron | BodyKind::Photon => {
            Tier::Nuclear
        }
    }
}
