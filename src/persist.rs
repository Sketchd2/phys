//! Saving and loading a world.
//!
//! # What is durable, and what is not
//!
//! The engine's whole argument is that most of the world is *derivable* — a
//! galaxy's stars are a maximum-entropy sample of its matter, and coarsening
//! them returns the matter exactly. So a save file does not contain the
//! world; it contains the part of the world that could not be worked out again:
//!
//! | Durable | Why |
//! |---|---|
//! | Node matter, motion, tiers, addresses | This *is* the world |
//! | Pinned detail (`Tree::persisted`) | Somebody touched it, so it is no longer a sample of anything |
//! | Morphology and topology | A tree that lost a branch has lost it |
//! | Ledger facts | A measurement made a value a fact; re-sampling it would be a lie |
//! | The audit log | The record of where conservation was deliberately broken |
//! | World clock, pace, environments | The scenario's own state |
//!
//! | Transient | Why |
//! |---|---|
//! | Materialised bodies of unpinned nodes | Regenerated from address and epoch, bit-for-bit |
//! | `last_report` | Diagnostic output of the last materialisation, reproduced by the next one |
//! | Histories and clocks | Rebuilt as the simulation runs |
//! | In-flight solver state (shaking, falling) | A save between frames has none |
//! | Observers, frame budget, causal gate | Session and machine configuration, not world state |
//!
//! Leaving the regenerable parts out is not an optimisation bolted on the side.
//! It is the same claim `tests/consistency.rs` already makes, stored: if a
//! reloaded world regenerates detail that differs from what it had, then either
//! sampling is not deterministic or the epoch bookkeeping is wrong, and
//! `tests/persistence.rs` fails rather than the difference going unnoticed.
//!
//! # Determinism of the file itself
//!
//! Two saves of the same world produce identical bytes. Hash maps are written
//! in sorted key order for exactly this reason: a file that differed run to run
//! would make "did anything actually change" unanswerable, and content
//! addressing impossible later.

use crate::causal::{Influence, InfluenceKind, Mailbox};
use crate::coords::Motion;
use crate::ids::{EntityId, NodeIdx, PathKey};
use crate::morph::{Environment, Event, EventKind, Morphology, Program};
use crate::observe::{AuthorEvent, Fact, Ledger, Property, Quantity};
use crate::sampler::{MassSpectrum, Profile, SampleReport, SampleSpec};
use crate::state::{Matter, Body, BodyKind, Composition};
use crate::topology::{Joint, Material, Tie, Topology};
use crate::tree::{Node, Residency, Tree, TreeStats};
use crate::units::{CoarseElement, Tier, COARSE_ELEMENTS};
use crate::wire::{Reader, Result, WireError, Writer};
use std::collections::HashMap;

// ---------------------------------------------------------------------------
// enums
// ---------------------------------------------------------------------------

fn put_tier(w: &mut Writer, t: Tier) {
    w.u8(t.index() as u8);
}
fn get_tier(r: &mut Reader) -> Result<Tier> {
    let t = r.tag("tier", Tier::ALL.len() as u8)?;
    Ok(Tier::ALL[t as usize])
}

const BODY_KINDS: [BodyKind; 12] = [
    BodyKind::Super,
    BodyKind::Star,
    BodyKind::CompactObject,
    BodyKind::Planet,
    BodyKind::GasParcel,
    BodyKind::Grain,
    BodyKind::Molecule,
    BodyKind::Atom,
    BodyKind::Nucleus,
    BodyKind::Nucleon,
    BodyKind::Electron,
    BodyKind::Photon,
];

fn put_body_kind(w: &mut Writer, k: BodyKind) {
    w.u8(k as u8);
}
fn get_body_kind(r: &mut Reader) -> Result<BodyKind> {
    let t = r.tag("body kind", BODY_KINDS.len() as u8)?;
    Ok(BODY_KINDS[t as usize])
}

const RESIDENCIES: [Residency; 4] = [
    Residency::Speculative,
    Residency::Observed,
    Residency::Causal,
    Residency::Pinned,
];

fn put_residency(w: &mut Writer, v: Residency) {
    let t = RESIDENCIES.iter().position(|&x| x == v).unwrap_or(0);
    w.u8(t as u8);
}
fn get_residency(r: &mut Reader) -> Result<Residency> {
    let t = r.tag("residency", RESIDENCIES.len() as u8)?;
    Ok(RESIDENCIES[t as usize])
}

const PROGRAMS: [Program; 6] = [
    Program::Tree,
    Program::Coral,
    Program::Tower,
    Program::Wall,
    // Appended, never reordered: the wire stores the *position*, so adding to
    // the end is format-safe and rearranging silently reinterprets old saves.
    Program::Terrain,
    Program::Settlement,
];

fn put_program(w: &mut Writer, p: Program) {
    let t = PROGRAMS.iter().position(|&x| x == p).unwrap_or(0);
    w.u8(t as u8);
}
fn get_program(r: &mut Reader) -> Result<Program> {
    let t = r.tag("program", PROGRAMS.len() as u8)?;
    Ok(PROGRAMS[t as usize])
}

const EVENT_KINDS: [EventKind; 4] = [
    EventKind::Severed,
    EventKind::Damaged,
    EventKind::Suppressed,
    EventKind::Completed,
];

fn put_event_kind(w: &mut Writer, k: EventKind) {
    let t = EVENT_KINDS.iter().position(|&x| x == k).unwrap_or(0);
    w.u8(t as u8);
}
fn get_event_kind(r: &mut Reader) -> Result<EventKind> {
    let t = r.tag("event kind", EVENT_KINDS.len() as u8)?;
    Ok(EVENT_KINDS[t as usize])
}

const QUANTITIES: [Quantity; 7] = [
    Quantity::DecayTime,
    Quantity::QuantumLevel,
    Quantity::Position,
    Quantity::Momentum,
    Quantity::Spin,
    Quantity::PhotonCount,
    Quantity::Temperature,
];

fn put_quantity(w: &mut Writer, q: Quantity) {
    let t = QUANTITIES.iter().position(|&x| x == q).unwrap_or(0);
    w.u8(t as u8);
}
/// Decode a quantity tag that arrived as a database column rather than from
/// the wire.
#[cfg(feature = "postgres")]
pub(crate) fn quantity_from(tag: u8) -> Result<Quantity> {
    QUANTITIES
        .get(tag as usize)
        .copied()
        .ok_or(crate::wire::WireError::BadTag { what: "quantity", tag: tag as u64 })
}

/// As `quantity_from`, for an authored property.
#[cfg(feature = "postgres")]
pub(crate) fn property_from(tag: u8) -> Result<Property> {
    PROPERTIES
        .get(tag as usize)
        .copied()
        .ok_or(crate::wire::WireError::BadTag { what: "property", tag: tag as u64 })
}

fn get_quantity(r: &mut Reader) -> Result<Quantity> {
    let t = r.tag("quantity", QUANTITIES.len() as u8)?;
    Ok(QUANTITIES[t as usize])
}

const PROPERTIES: [Property; 6] = [
    Property::Mass,
    Property::Temperature,
    Property::Radius,
    Property::Charge,
    Property::Luminosity,
    Property::TimeRate,
];

fn put_property(w: &mut Writer, p: Property) {
    let t = PROPERTIES.iter().position(|&x| x == p).unwrap_or(0);
    w.u8(t as u8);
}
fn get_property(r: &mut Reader) -> Result<Property> {
    let t = r.tag("property", PROPERTIES.len() as u8)?;
    Ok(PROPERTIES[t as usize])
}

// ---------------------------------------------------------------------------
// leaves
// ---------------------------------------------------------------------------

fn put_composition(w: &mut Writer, c: &Composition) {
    for s in CoarseElement::ALL {
        w.f64(c.get(s));
    }
}
fn get_composition(r: &mut Reader) -> Result<Composition> {
    let mut a = [0.0f64; COARSE_ELEMENTS];
    for slot in a.iter_mut() {
        *slot = r.f64()?;
    }
    Ok(Composition(a))
}

fn put_body(w: &mut Writer, b: &Body) {
    w.vec3(b.pos);
    w.vec3(b.vel);
    w.f64(b.mass);
    w.f64(b.radius);
    w.f64(b.charge);
    w.f64(b.internal_energy);
    w.f64(b.temperature);
    put_composition(w, &b.composition);
    w.vec3(b.spin);
    w.u32(b.slot);
    put_body_kind(w, b.kind);
    // Appended: a body's own orientation, extent and substance. See `Body`.
    w.quat(b.orientation);
    w.vec3(b.half);
    w.u32(b.substance.0);
}
fn get_body(r: &mut Reader) -> Result<Body> {
    Ok(Body {
        pos: r.vec3()?,
        vel: r.vec3()?,
        mass: r.f64()?,
        radius: r.f64()?,
        charge: r.f64()?,
        internal_energy: r.f64()?,
        temperature: r.f64()?,
        composition: get_composition(r)?,
        spin: r.vec3()?,
        slot: r.u32()?,
        kind: get_body_kind(r)?,
        orientation: r.quat()?,
        half: r.vec3()?,
        substance: crate::chem::SubstanceId(r.u32()?),
    })
}

/// Smallest number of bytes one body can occupy on the wire. Used to bound a
/// length prefix before allocating; it must never overstate the true size.
const BODY_MIN_BYTES: usize = 8 * (3 + 3 + 5 + COARSE_ELEMENTS + 3 + 4 + 3) + 4 + 1 + 4;

pub(crate) fn put_bodies_pub(w: &mut Writer, bodies: &[Body]) {
    w.seq(bodies.len());
    for b in bodies {
        put_body(w, b);
    }
}
pub(crate) fn get_bodies_pub(r: &mut Reader) -> Result<Vec<Body>> {
    let n = r.seq("bodies", BODY_MIN_BYTES)?;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        v.push(get_body(r)?);
    }
    Ok(v)
}

pub(crate) fn put_matter(w: &mut Writer, a: &Matter) {
    w.f64(a.mass);
    w.vec3(a.com);
    w.vec3(a.momentum);
    w.vec3(a.spin);
    w.f64(a.internal_energy);
    w.f64(a.gravitational_binding);
    w.f64(a.external_potential);
    w.f64(a.radius);
    w.f64(a.temperature);
    put_composition(w, &a.composition);
    w.f64(a.charge);
    w.f64(a.baryon_number);
    w.f64(a.lepton_number);
    w.f64(a.entropy);
    w.f64(a.entropy_exported);
    w.f64(a.chemical_energy);
    w.f64(a.magnetic_energy);
    w.f64(a.luminosity);
    // Appended, because the wire format encodes positions and inserting
    // a field where it reads well would reinterpret every older save.
    // `FORMAT_VERSION` moves with it; see `wire.rs`.
    w.f64(a.cohesive_binding);
    // D17: speciation is part of the matter now, not a side table keyed by
    // name. It is variable-length, so it goes last.
    put_mixture(w, &a.mixture);
}
pub(crate) fn get_matter(r: &mut Reader) -> Result<Matter> {
    Ok(Matter {
        mass: r.f64()?,
        com: r.vec3()?,
        momentum: r.vec3()?,
        spin: r.vec3()?,
        internal_energy: r.f64()?,
        gravitational_binding: r.f64()?,
        external_potential: r.f64()?,
        radius: r.f64()?,
        temperature: r.f64()?,
        composition: get_composition(r)?,
        charge: r.f64()?,
        baryon_number: r.f64()?,
        lepton_number: r.f64()?,
        entropy: r.f64()?,
        entropy_exported: r.f64()?,
        chemical_energy: r.f64()?,
        magnetic_energy: r.f64()?,
        luminosity: r.f64()?,
        cohesive_binding: r.f64()?,
        mixture: get_mixture(r)?,
    })
}

fn put_motion(w: &mut Writer, f: &Motion) {
    w.vec3(f.offset);
    w.vec3(f.velocity);
    w.quat(f.orientation);
    w.vec3(f.spin_rate);
    w.f64(f.proper_time);
}
fn get_motion(r: &mut Reader) -> Result<Motion> {
    Ok(Motion {
        offset: r.vec3()?,
        velocity: r.vec3()?,
        orientation: r.quat()?,
        spin_rate: r.vec3()?,
        proper_time: r.f64()?,
    })
}

fn put_profile(w: &mut Writer, p: &Profile) {
    match p {
        Profile::Uniform => w.u8(0),
        Profile::Plummer => w.u8(1),
        Profile::Disk { scale_height_ratio } => {
            w.u8(2);
            w.f64(*scale_height_ratio);
        }
        Profile::Shell => w.u8(3),
        Profile::WoodsSaxon => w.u8(4),
        Profile::Lattice => w.u8(5),
    }
}
fn get_profile(r: &mut Reader) -> Result<Profile> {
    Ok(match r.tag("profile", 6)? {
        0 => Profile::Uniform,
        1 => Profile::Plummer,
        2 => Profile::Disk { scale_height_ratio: r.f64()? },
        3 => Profile::Shell,
        4 => Profile::WoodsSaxon,
        _ => Profile::Lattice,
    })
}

fn put_spectrum(w: &mut Writer, s: &MassSpectrum) {
    match s {
        MassSpectrum::Equal => w.u8(0),
        MassSpectrum::Kroupa { min_msun, max_msun } => {
            w.u8(1);
            w.f64(*min_msun);
            w.f64(*max_msun);
        }
        MassSpectrum::PowerLaw { alpha, ratio } => {
            w.u8(2);
            w.f64(*alpha);
            w.f64(*ratio);
        }
        MassSpectrum::CoarseElement => w.u8(3),
    }
}
fn get_spectrum(r: &mut Reader) -> Result<MassSpectrum> {
    Ok(match r.tag("mass spectrum", 4)? {
        0 => MassSpectrum::Equal,
        1 => MassSpectrum::Kroupa { min_msun: r.f64()?, max_msun: r.f64()? },
        2 => MassSpectrum::PowerLaw { alpha: r.f64()?, ratio: r.f64()? },
        _ => MassSpectrum::CoarseElement,
    })
}

pub(crate) fn put_spec(w: &mut Writer, s: &SampleSpec) {
    w.u32(s.count as u32);
    put_profile(w, &s.profile);
    put_spectrum(w, &s.spectrum);
    put_body_kind(w, s.kind);
    w.f64(s.composition_scatter);
    w.f64(s.turbulent_fraction);
}
pub(crate) fn get_spec(r: &mut Reader) -> Result<SampleSpec> {
    Ok(SampleSpec {
        count: r.u32()? as usize,
        profile: get_profile(r)?,
        spectrum: get_spectrum(r)?,
        kind: get_body_kind(r)?,
        composition_scatter: r.f64()?,
        turbulent_fraction: r.f64()?,
    })
}


// ---------------------------------------------------------------------------
// chemistry
// ---------------------------------------------------------------------------
//
// The substance catalogue is world state, not scenery. A node's mixture names
// substances by id, so a world reloaded without its registry would be pointing
// at nothing — and the ids are positions in the catalogue, so the order it is
// written in *is* the identity. It is written as a list rather than a map for
// exactly that reason.

const SUBSTANCE_MIN_BYTES: usize = 4 + 4 + 1 + 8 * 12 + 1 + 1 + 4;

fn put_element(w: &mut Writer, e: crate::chem::Element) {
    w.u8(e.z());
}
fn get_element(r: &mut Reader) -> Result<crate::chem::Element> {
    Ok(crate::chem::Element(r.u8()?))
}

const ORDERS: [crate::chem::Order; 5] = [
    crate::chem::Order::Single,
    crate::chem::Order::Double,
    crate::chem::Order::Triple,
    crate::chem::Order::Ionic,
    crate::chem::Order::Hydrogen,
];

const PHASES: [crate::chem::Phase; 4] = [
    crate::chem::Phase::Solid,
    crate::chem::Phase::Liquid,
    crate::chem::Phase::Gas,
    crate::chem::Phase::Dissolved,
];

fn put_arrangement(w: &mut Writer, a: &crate::chem::Arrangement) {
    w.seq(a.atoms.len());
    for e in &a.atoms {
        put_element(w, *e);
    }
    w.seq(a.bonds.len());
    for b in &a.bonds {
        w.u16(b.a);
        w.u16(b.b);
        w.u8(ORDERS.iter().position(|o| *o == b.order).unwrap_or(0) as u8);
    }
    match a.lattice {
        crate::chem::Lattice::Molecular => w.u8(0),
        crate::chem::Lattice::Cubic { a } => {
            w.u8(1);
            w.f64(a);
        }
        crate::chem::Lattice::Hexagonal { a, c } => {
            w.u8(2);
            w.f64(a);
            w.f64(c);
        }
    }
    w.u8(a.charge as u8);
}

fn get_arrangement(r: &mut Reader) -> Result<crate::chem::Arrangement> {
    let n = r.seq("atoms", 1)?;
    let mut atoms = Vec::with_capacity(n);
    for _ in 0..n {
        atoms.push(get_element(r)?);
    }
    let n = r.seq("bonds", 5)?;
    let mut bonds = Vec::with_capacity(n);
    for _ in 0..n {
        let a = r.u16()?;
        let b = r.u16()?;
        let order = ORDERS[r.tag("bond order", 5)? as usize];
        bonds.push(crate::chem::Bond { a, b, order });
    }
    let lattice = match r.tag("lattice", 3)? {
        0 => crate::chem::Lattice::Molecular,
        1 => crate::chem::Lattice::Cubic { a: r.f64()? },
        _ => crate::chem::Lattice::Hexagonal { a: r.f64()?, c: r.f64()? },
    };
    let charge = r.u8()? as i8;
    Ok(crate::chem::Arrangement { atoms, bonds, lattice, charge })
}

const CONFIDENCES: [crate::chem::Confidence; 4] = [
    crate::chem::Confidence::Exact,
    crate::chem::Confidence::Derived,
    crate::chem::Confidence::Correlated,
    crate::chem::Confidence::Guessed,
];

fn put_properties(w: &mut Writer, p: &crate::chem::Properties) {
    for v in [
        p.unit_mass,
        p.molar_mass,
        p.cohesive_energy,
        p.ionicity,
        p.polarity,
        p.lattice_binding_ev,
        p.dipole,
        p.density,
        p.melting_point,
        p.boiling_point,
        p.water_solubility,
    ] {
        w.f64(v);
    }
    w.u8(p.hydrogen_bonds);
    w.u8(CONFIDENCES.iter().position(|c| *c == p.confidence).unwrap_or(3) as u8);
    // Appended: the position is the tag. See `wire.rs`.
    w.u32(p.atoms_per_unit);
    w.f64(p.electronegativity);
    w.bool(p.crystalline);
    w.f64(p.expansion);
}

fn get_properties(r: &mut Reader) -> Result<crate::chem::Properties> {
    Ok(crate::chem::Properties {
        unit_mass: r.f64()?,
        molar_mass: r.f64()?,
        cohesive_energy: r.f64()?,
        ionicity: r.f64()?,
        polarity: r.f64()?,
        lattice_binding_ev: r.f64()?,
        dipole: r.f64()?,
        density: r.f64()?,
        melting_point: r.f64()?,
        boiling_point: r.f64()?,
        water_solubility: r.f64()?,
        hydrogen_bonds: r.u8()?,
        confidence: CONFIDENCES[r.tag("confidence", 4)? as usize],
        atoms_per_unit: r.u32()?,
        electronegativity: r.f64()?,
        crystalline: r.bool()?,
        expansion: r.f64()?,
    })
}

pub fn put_registry(w: &mut Writer, reg: &crate::chem::Registry) {
    w.seq(reg.len());
    for s in reg.all() {
        put_arrangement(w, &s.arrangement);
        put_properties(w, &s.props);
        match &s.provenance {
            crate::chem::Provenance::Derived => w.u8(0),
            crate::chem::Provenance::Measured { replaced } => {
                w.u8(1);
                put_properties(w, replaced);
            }
        }
        match &s.label {
            Some(l) => {
                w.bool(true);
                w.str(l);
            }
            None => w.bool(false),
        }
    }
}

pub fn get_registry(r: &mut Reader) -> Result<crate::chem::Registry> {
    let n = r.seq("substances", SUBSTANCE_MIN_BYTES)?;
    let mut reg = crate::chem::Registry::new();
    for i in 0..n {
        let arrangement = get_arrangement(r)?;
        let props = get_properties(r)?;
        let provenance = match r.tag("provenance", 2)? {
            0 => crate::chem::Provenance::Derived,
            _ => crate::chem::Provenance::Measured { replaced: Box::new(get_properties(r)?) },
        };
        let label = if r.bool()? { Some(r.str()?) } else { None };
        // `intern_exact`, not `intern`: the ids are positions in the catalogue
        // and every mixture in the file refers to them, so deduplicating on the
        // way back in would renumber everything. A saved registry is restored
        // exactly as it was saved, including any deliberate duplicates.
        let id = reg
            .intern_exact(arrangement)
            .map_err(|e| WireError::Io(format!("substance {i} does not analyse: {e}")))?;
        reg.restore(id, props, provenance, label);
    }
    Ok(reg)
}

pub fn put_mixture(w: &mut Writer, m: &crate::chem::Mixture) {
    w.seq(m.len());
    for p in m.entries() {
        w.u32(p.substance.0);
        w.u8(PHASES.iter().position(|x| *x == p.phase).unwrap_or(0) as u8);
        w.f64(p.fraction);
    }
}

pub fn get_mixture(r: &mut Reader) -> Result<crate::chem::Mixture> {
    // Four bytes of substance id, one of phase tag, eight of fraction.
    let n = r.seq("pools", 13)?;
    let mut m = crate::chem::Mixture::new();
    for _ in 0..n {
        let id = crate::chem::SubstanceId(r.u32()?);
        let phase = PHASES[r.tag("phase", 4)? as usize];
        m.add(id, phase, r.f64()?);
    }
    Ok(m)
}

// ---------------------------------------------------------------------------
// morphology
// ---------------------------------------------------------------------------

pub(crate) fn put_morphology(w: &mut Writer, m: &Morphology) {
    put_program(w, m.program);
    w.u64(m.seed);
    w.f64(m.age);
    w.f64(m.built);
    w.f64(m.progress);
    w.seq(m.events.len());
    for e in &m.events {
        w.f64(e.at);
        put_event_kind(w, e.kind);
        w.u32(e.site);
        w.f64(e.magnitude);
    }
    w.f64(m.checkpoint_age);
    w.f64(m.design_mass);
    w.f64(m.lost);
    // Appended, like everything else: the wire format encodes positions and a
    // reader of an older layout would misread anything inserted above.
    //
    // **A part is a `Body`, and this writes a fraction of one.** That is not an
    // inconsistency, it is the third axiom: a recipe states what cannot be
    // re-derived, and a body's velocity, temperature, internal energy, charge,
    // spin, composition and kind all come back from the node's own matter the
    // moment `sample_structured` runs. What has to be stated is where the part
    // is, which way it faces, how big it is, how much of the node's mass it
    // accounts for, what it is made of, and what holds it on.
    let empty: Vec<crate::assembly::Join> = Vec::new();
    let (parts, joins): (&[crate::state::Body], &[crate::assembly::Join]) = match m.assembly() {
        Some(a) => (a.parts.as_slice(), a.joins.as_slice()),
        None => (&[], empty.as_slice()),
    };
    w.seq(parts.len());
    for (i, p) in parts.iter().enumerate() {
        w.vec3(p.pos);
        w.quat(p.orientation);
        w.vec3(p.half);
        w.f64(p.mass);
        w.u32(p.substance.0);
        w.u32(p.slot);
        let j = joins.get(i).copied().unwrap_or(crate::assembly::Join::NONE);
        w.u16(j.to);
        w.u32(j.substance.0);
        w.f64(j.area);
    }
    put_recipe(w, m.recipe.as_ref());
    // Appended: the field delta. `docs/PLAY.md` §5 — a deviation that took mass
    // away may never be forgotten, so it has to survive a save like everything
    // else in the conserved account.
    w.seq(m.field.len());
    for d in &m.field {
        w.f64(d.x);
        w.f64(d.y);
        w.f64(d.span);
        w.f64(d.amplitude);
        w.f64(d.moved);
    }
    // Appended: what it was built out of.
    for v in m.substrate.0 {
        w.f64(v);
    }
    // Appended: for what fell off a plant and lies there, what its leaves go by.
    let shed = m.shed.map_or((0, 0, 0), |s| (s.drawn, s.orders, s.forks));
    w.u32(shed.0);
    w.u32(shed.1);
    w.u32(shed.2);
    // Appended: where it stands.
    for x in m.foot {
        w.u32(x.to_bits());
    }
}

/// The generated program, where it is a rule rather than a parts list.
///
/// A parts list is written above, because it is what it is; a rule is a handful
/// of numbers and is written here. Both are the same field — `Morphology`
/// carries one recipe — and the two halves of the wire format are the two
/// shapes a recipe comes in.
fn put_recipe(w: &mut Writer, r: Option<&crate::recipe::Recipe>) {
    use crate::recipe::Recipe;
    match r {
        None => w.u8(0),
        Some(Recipe::Placed(_)) => w.u8(1),
        Some(Recipe::Branching(b)) => {
            w.u8(2);
            w.f64(b.taper);
            w.u8(b.splits);
            w.f64(b.shorter);
            w.f64(b.longer_spread);
            w.f64(b.turn);
            w.f64(b.lean);
            w.f64(b.twist);
            w.f64(b.spread);
            w.f64(b.slenderness);
            w.f64(b.density);
            w.f64(b.allometry);
        }
        Some(Recipe::Coursed(c)) => {
            w.u8(3);
            w.f64(c.length);
            w.f64(c.height);
            w.f64(c.thickness);
            w.f64(c.course);
            w.f64(c.density);
        }
        Some(Recipe::Framed(f)) => {
            w.u8(4);
            w.f64(f.density);
            w.u16(f.floors);
            w.f64(f.storey);
            w.f64(f.side);
            w.f64(f.plate);
        }
        Some(Recipe::Tiled(t)) => {
            w.u8(5);
            w.f64(t.density);
            w.f64(t.sphere);
            w.u8(t.face);
            w.u8(t.level);
            w.u64(t.u);
            w.u64(t.v);
            w.u8(t.cells);
            w.f64(t.side);
            w.f64(t.depth);
            for g in &t.relief {
                w.u32(g.to_bits());
            }
        }
        Some(Recipe::Granular(x)) => {
            w.u8(7);
            w.f64(x.grain);
            w.f64(x.density);
            w.f64(x.side);
        }
        Some(Recipe::Subdivided(s)) => {
            w.u8(6);
            w.f64(s.density);
            w.f64(s.side);
            w.f64(s.height);
            w.f64(s.street);
            w.u32(s.variation.to_bits());
        }
    }
}

fn get_recipe(
    r: &mut Reader,
    parts: Option<crate::assembly::Assembly>,
) -> Result<Option<crate::recipe::Recipe>> {
    use crate::recipe::*;
    Ok(match r.u8()? {
        0 => None,
        1 => parts.map(Recipe::Placed),
        2 => Some(Recipe::Branching(Branching {
            taper: r.f64()?,
            splits: r.u8()?,
            shorter: r.f64()?,
            longer_spread: r.f64()?,
            turn: r.f64()?,
            lean: r.f64()?,
            twist: r.f64()?,
            spread: r.f64()?,
            slenderness: r.f64()?,
            density: r.f64()?,
            allometry: r.f64()?,
        })),
        3 => Some(Recipe::Coursed(Coursed {
            length: r.f64()?,
            height: r.f64()?,
            thickness: r.f64()?,
            course: r.f64()?,
            density: r.f64()?,
        })),
        4 => Some(Recipe::Framed(Framed {
            density: r.f64()?,
            floors: r.u16()?,
            storey: r.f64()?,
            side: r.f64()?,
            plate: r.f64()?,
        })),
        5 => {
            let density = r.f64()?;
            let sphere = r.f64()?;
            let face = r.u8()?;
            let level = r.u8()?;
            let u = r.u64()?;
            let v = r.u64()?;
            let cells = r.u8()?;
            let side = r.f64()?;
            let depth = r.f64()?;
            let mut relief = [0.0f32; 8];
            for g in relief.iter_mut() {
                *g = f32::from_bits(r.u32()?);
            }
            Some(Recipe::Tiled(Tiled {
                density,
                sphere,
                face,
                level,
                u,
                v,
                cells,
                side,
                depth,
                relief,
            }))
        }
        6 => Some(Recipe::Subdivided(Subdivided {
            density: r.f64()?,
            side: r.f64()?,
            height: r.f64()?,
            street: r.f64()?,
            variation: f32::from_bits(r.u32()?),
        })),
        7 => Some(Recipe::Granular(Granular {
            grain: r.f64()?,
            density: r.f64()?,
            side: r.f64()?,
        })),
        other => return Err(WireError::BadTag { what: "recipe habit", tag: other as u64 }),
    })
}

/// What one part of a recipe costs on the wire: a position, an orientation,
/// half-extents, a mass, a substance, a slot, and the join that holds it on.
///
/// 24 + 32 + 24 + 8 + 4 + 4 + 2 + 4 + 8. This is the number `docs/PLAY.md` D15's
/// storage argument is about — not `size_of::<Body>()`, which counts fields the
/// recipe does not write because they regenerate.
pub const PART_WIRE_BYTES: usize = 110;
const PART_MIN_BYTES: usize = PART_WIRE_BYTES;

/// 8 + 1 + 4 + 8 for one event.
const EVENT_MIN_BYTES: usize = 21;

/// Five f64 for one deviation: where, how wide, how deep, and what it took.
const DEVIATION_MIN_BYTES: usize = 40;

pub(crate) fn get_morphology(r: &mut Reader) -> Result<Morphology> {
    let program = get_program(r)?;
    let seed = r.u64()?;
    let age = r.f64()?;
    let built = r.f64()?;
    let progress = r.f64()?;
    let n = r.seq("events", EVENT_MIN_BYTES)?;
    let mut events = Vec::with_capacity(n);
    for _ in 0..n {
        events.push(Event {
            at: r.f64()?,
            kind: get_event_kind(r)?,
            site: r.u32()?,
            magnitude: r.f64()?,
        });
    }
    Ok(Morphology {
        program,
        seed,
        age,
        built,
        progress,
        events,
        checkpoint_age: r.f64()?,
        design_mass: r.f64()?,
        lost: r.f64()?,
        recipe: {
            let n = r.seq("assembly parts", PART_MIN_BYTES)?;
            let parts = if n == 0 {
                None
            } else {
                let mut parts = Vec::with_capacity(n);
                let mut joins = Vec::with_capacity(n);
                for _ in 0..n {
                    let pos = r.vec3()?;
                    let orientation = r.quat()?;
                    let half = r.vec3()?;
                    let mass = r.f64()?;
                    let substance = crate::chem::SubstanceId(r.u32()?);
                    let slot = r.u32()?;
                    let mut b = crate::state::Body::solid(pos, half, mass, substance, slot);
                    b.orientation = orientation;
                    parts.push(b);
                    joins.push(crate::assembly::Join {
                        to: r.u16()?,
                        substance: crate::chem::SubstanceId(r.u32()?),
                        area: r.f64()?,
                    });
                }
                Some(crate::assembly::Assembly::new(parts, joins))
            };
            get_recipe(r, parts)?
        },
        field: {
            let n = r.seq("deviations", DEVIATION_MIN_BYTES)?;
            let mut field = Vec::with_capacity(n);
            for _ in 0..n {
                field.push(crate::erode::Deviation {
                    x: r.f64()?,
                    y: r.f64()?,
                    span: r.f64()?,
                    amplitude: r.f64()?,
                    moved: r.f64()?,
                });
            }
            field
        },
        // Appended: what the structure was actually built out of. D11's
        // `substrate` column lived on `Program` and is now a fact about this
        // individual, so it has to travel with it.
        substrate: {
            let mut c = [0.0f64; crate::units::COARSE_ELEMENTS];
            for v in c.iter_mut() {
                *v = r.f64()?;
            }
            crate::state::Composition(c)
        },
        shed: {
            let (drawn, orders, forks) = (r.u32()?, r.u32()?, r.u32()?);
            program.dna().leaves.filter(|_| drawn > 0).map(|leaves| crate::dna::Foliage { leaves, seed, forks, orders, drawn })
        },
        foot: [f32::from_bits(r.u32()?), f32::from_bits(r.u32()?), f32::from_bits(r.u32()?)],
    })
}

// ---------------------------------------------------------------------------
// topology
// ---------------------------------------------------------------------------

fn put_material(w: &mut Writer, m: &Material) {
    w.str(m.name);
    w.f64(m.density);
    w.f64(m.surface_energy);
    w.f64(m.flaw_size);
    w.f64(m.tensile_ratio);
    w.f64(m.stiffness);
    w.f64(m.thermal_onset);
    w.f64(m.thermal_gone);
    w.f64(m.destruction_enthalpy);
    w.f64(m.specific_heat);
    w.f64(m.resistivity);
    w.bool(m.combustible);
    w.f64(m.ductility);
    // Appended: the position is the tag. See `wire.rs`.
    w.f64(m.metallic);
    // Appended: the lower end of the flaw population. See `Material::nucleus`.
    w.f64(m.nucleus);
}
fn get_material(r: &mut Reader) -> Result<Material> {
    // The name is the one field that cannot come back from bytes: it is a
    // `&'static str`. Recover it from the preset table, or fall back to a
    // static label. Every number below round-trips exactly.
    let name = Material::static_name(&r.str()?);
    Ok(Material {
        name,
        density: r.f64()?,
        surface_energy: r.f64()?,
        flaw_size: r.f64()?,
        tensile_ratio: r.f64()?,
        stiffness: r.f64()?,
        thermal_onset: r.f64()?,
        thermal_gone: r.f64()?,
        destruction_enthalpy: r.f64()?,
        specific_heat: r.f64()?,
        resistivity: r.f64()?,
        combustible: r.bool()?,
        ductility: r.f64()?,
        metallic: r.f64()?,
        nucleus: r.f64()?,
    })
}

fn put_topology(w: &mut Writer, t: &Topology) {
    w.seq(t.joints.len());
    for b in &t.joints {
        w.u32(b.child);
        w.u32(b.parent);
        w.vec3(b.at);
        w.f64(b.radius);
        w.f64(b.integrity);
        // Appended: what the join itself is made of. The derived `Material`
        // is not written — it comes back from this.
        w.u32(b.bond.0);
    }
    w.seq(t.support.len());
    for &s in &t.support {
        w.u32(s);
    }
    w.seq(t.site.len());
    for &s in &t.site {
        w.u32(s);
    }
    w.seq(t.base.len());
    for &v in &t.base {
        w.vec3(v);
    }
    w.seq(t.tip.len());
    for &v in &t.tip {
        w.vec3(v);
    }
    put_material(w, &t.material);
    w.seq(t.ties.len());
    for tie in &t.ties {
        w.u32(tie.a);
        w.u32(tie.b);
        w.f64(tie.area);
        w.f64(tie.integrity);
    }
    w.u32(t.whole);
}

const BOND_MIN_BYTES: usize = 4 + 4 + 24 + 8 + 8 + 4;
const TIE_MIN_BYTES: usize = 4 + 4 + 8 + 8;

fn get_topology(r: &mut Reader) -> Result<Topology> {
    let n = r.seq("bonds", BOND_MIN_BYTES)?;
    let mut joints = Vec::with_capacity(n);
    for _ in 0..n {
        joints.push(Joint {
            child: r.u32()?,
            parent: r.u32()?,
            at: r.vec3()?,
            radius: r.f64()?,
            integrity: r.f64()?,
            bond: crate::chem::SubstanceId(r.u32()?),
        });
    }
    let n = r.seq("support", 4)?;
    let mut support = Vec::with_capacity(n);
    for _ in 0..n {
        support.push(r.u32()?);
    }
    let n = r.seq("site", 4)?;
    let mut site = Vec::with_capacity(n);
    for _ in 0..n {
        site.push(r.u32()?);
    }
    let n = r.seq("base", 24)?;
    let mut base = Vec::with_capacity(n);
    for _ in 0..n {
        base.push(r.vec3()?);
    }
    let n = r.seq("tip", 24)?;
    let mut tip = Vec::with_capacity(n);
    for _ in 0..n {
        tip.push(r.vec3()?);
    }
    let material = get_material(r)?;
    let n = r.seq("ties", TIE_MIN_BYTES)?;
    let mut ties = Vec::with_capacity(n);
    for _ in 0..n {
        ties.push(Tie { a: r.u32()?, b: r.u32()?, area: r.f64()?, integrity: r.f64()? });
    }
    // `bonds` is derived from each joint's substance, not stored. See
    // `World::derive_bonds`.
    Ok(Topology { whole: r.u32()?, joints, support, site, base, tip, material, bonds: Vec::new(), ties })
}

// ---------------------------------------------------------------------------
// nodes and the tree
// ---------------------------------------------------------------------------

fn put_option<T, F: FnOnce(&mut Writer, &T)>(w: &mut Writer, v: &Option<T>, f: F) {
    match v {
        None => w.bool(false),
        Some(x) => {
            w.bool(true);
            f(w, x);
        }
    }
}

pub(crate) fn put_node_payload(w: &mut Writer, n: &Node) {
    w.u128(n.key.0);
    w.u32(n.parent.0);
    w.u32(n.slot);
    w.u32(n.depth);
    put_tier(w, n.tier);
    put_matter(w, &n.matter);
    put_motion(w, &n.motion);
    // Only pinned detail is written. Everything else is regenerated from the
    // node's address and epoch, and `tests/persistence.rs` checks that the
    // regenerated bodies match what was discarded.
    if n.pinned {
        put_bodies_pub(w, &n.bodies);
    } else {
        w.seq(0);
    }
    w.f64(n.potential);
    w.seq(n.children.len());
    for c in &n.children {
        w.u32(c.0);
    }
    put_spec(w, &n.spec);
    w.u32(n.epoch);
    w.f64(n.time);
    w.f64(n.last_disturbed);
    w.f64(n.last_solved);
    w.f64(n.last_grown);
    put_residency(w, n.residency);
    w.bool(n.pinned);
    w.f64(n.bubble);
    w.bool(n.alive);
    put_option(w, &n.morphology, put_morphology);
    // How its parts are joined comes out of the drawing with them, so it is written where they are. A tree let go of was
    // written with 432 kB of joints that its next drawing made again and never read.
    put_option(w, if n.pinned { &n.topology } else { &None }, put_topology);
    w.u64(n.steps_taken);
    // Appended, never inserted: the position is the tag. See `wire.rs`.
    //
    // It travels because it is an *input to regeneration*. A structure is
    // proportioned against its own weight, so its members' radii depend on the
    // field it was built in, and a client that worked the field out for itself
    // from a partial tree would regenerate a different structure. `matter` and
    // `spec` are here for the same reason.
    w.vec3(n.gravity);
    // `PLAY.md` D19: a node whose *descendant* was changed, which is a
    // different claim from `pinned` and must not be recovered as one.
    w.bool(n.contains_edit);
    // An input to regeneration, like `gravity`: see `Node::rest_density`.
    w.f64(n.rest_density);
    // Where the node is has its own clock, separate from its contents'.
    w.f64(n.carried);
    // The frame it is carried in, which a reload needs before the next frame
    // derives it again: `catch_up` carries in it.
    w.vec3(n.turning);
    // A tide depends on its history, so the ocean is state and is written.
    // Its grid is not: that is regenerated from `n` and the radius.
    match &n.ocean {
        Some(o) => {
            w.bool(true);
            w.u64(o.n as u64);
            w.f64(o.radius);
            w.f64(o.depth);
            w.f64(o.g);
            w.f64(o.drag);
            w.f64(o.density);
            w.f64(o.tension);
            w.f64(o.time);
            w.f64(o.owed);
            w.seq(o.cells.len());
            for c in &o.cells {
                w.f64(c.eta);
                w.vec3(c.velocity);
                w.f64(c.waves);
                w.vec3(c.heading);
            }
            // Its books, which its matter cannot hold: `ocean::Account`.
            let a = &o.account;
            w.f64(a.mass);
            w.f64(a.energy);
            w.vec3(a.momentum);
            w.vec3(a.angular_momentum);
            w.f64(a.charge);
            w.f64(a.baryon);
            w.f64(a.lepton);
        }
        None => w.bool(false),
    }
    // The water over a patch of ground, which is state the same way.
    put_sheet(w, &n.sheet);
    // And where an atmosphere stands.
    match &n.atmosphere {
        Some(a) => {
            w.bool(true);
            w.f64(a.base);
        }
        None => w.bool(false),
    }
    // And the piece of a star's disc it is.
    w.bool(n.disc.is_some());
    if let Some(d) = &n.disc {
        d.put(w);
    }
}

fn put_sheet(w: &mut Writer, sheet: &Option<Box<crate::shallow::Sheet>>) {
    match sheet {
        Some(s) => {
            w.bool(true);
            w.u64(s.nx as u64);
            w.u64(s.ny as u64);
            w.f64(s.dx);
            w.vec3(s.u);
            w.vec3(s.v);
            w.vec3(s.up);
            w.vec3(s.corner);
            w.f64(s.density);
            w.f64(s.grain);
            w.f64(s.heat);
            w.u64(s.epoch as u64);
            w.seq(s.bed.len());
            for k in 0..s.bed.len() {
                w.f64(s.bed[k]);
                w.f64(s.depth[k]);
                w.f64(s.flow[k][0]);
                w.f64(s.flow[k][1]);
            }
        }
        None => w.bool(false),
    }
}

fn get_sheet(r: &mut Reader) -> Result<Option<Box<crate::shallow::Sheet>>> {
    if !r.bool()? {
        return Ok(None);
    }
    let (nx, ny) = (r.u64()? as usize, r.u64()? as usize);
    let dx = r.f64()?;
    let (u, v, up, corner) = (r.vec3()?, r.vec3()?, r.vec3()?, r.vec3()?);
    let (density, grain, heat) = (r.f64()?, r.f64()?, r.f64()?);
    let epoch = r.u64()? as u32;
    let count = r.seq("sheet columns", 32)?;
    if count != nx.saturating_mul(ny) {
        return Err(crate::wire::WireError::BadRecipe { what: "sheet columns" });
    }
    let (mut bed, mut depth, mut flow) = (Vec::with_capacity(count), Vec::with_capacity(count), Vec::with_capacity(count));
    for _ in 0..count {
        bed.push(r.f64()?);
        depth.push(r.f64()?);
        flow.push([r.f64()?, r.f64()?]);
    }
    Ok(Some(Box::new(crate::shallow::Sheet { nx, ny, dx, u, v, up, corner, bed, depth, flow, density, grain, heat, epoch })))
}

fn get_ocean(r: &mut Reader) -> Result<Option<Box<crate::ocean::Ocean>>> {
    if !r.bool()? {
        return Ok(None);
    }
    let n = r.u64()? as usize;
    let (radius, depth, g, drag) = (r.f64()?, r.f64()?, r.f64()?, r.f64()?);
    let (density, tension, time) = (r.f64()?, r.f64()?, r.f64()?);
    let mut o = crate::ocean::Ocean::new(n, radius, depth, g, drag, density, tension);
    o.time = time;
    o.owed = r.f64()?;
    let count = r.seq("ocean cells", 64)?;
    if count != o.cells.len() {
        return Err(crate::wire::WireError::BadRecipe { what: "ocean cells" });
    }
    for c in o.cells.iter_mut() {
        c.eta = r.f64()?;
        c.velocity = r.vec3()?;
        c.waves = r.f64()?;
        c.heading = r.vec3()?;
    }
    o.account = crate::ocean::Account {
        mass: r.f64()?,
        energy: r.f64()?,
        momentum: r.vec3()?,
        angular_momentum: r.vec3()?,
        charge: r.f64()?,
        baryon: r.f64()?,
        lepton: r.f64()?,
    };
    Ok(Some(Box::new(o)))
}

pub(crate) fn get_node_payload(r: &mut Reader) -> Result<Node> {
    let key = PathKey(r.u128()?);
    let parent = NodeIdx(r.u32()?);
    let slot = r.u32()?;
    let depth = r.u32()?;
    let tier = get_tier(r)?;
    let matter = get_matter(r)?;
    let motion = get_motion(r)?;
    let bodies = get_bodies_pub(r)?;
    let potential = r.f64()?;
    let n = r.seq("children", 4)?;
    let mut children = Vec::with_capacity(n);
    for _ in 0..n {
        children.push(NodeIdx(r.u32()?));
    }
    let spec = get_spec(r)?;
    Ok(Node {
        key,
        parent,
        slot,
        depth,
        tier,
        matter,
        motion,
        bodies,
        potential,
        children,
        spec,
        epoch: r.u32()?,
        time: r.f64()?,
        last_disturbed: r.f64()?,
        last_solved: r.f64()?,
        last_grown: r.f64()?,
        residency: get_residency(r)?,
        pinned: r.bool()?,
        bubble: r.f64()?,
        alive: r.bool()?,
        morphology: if r.bool()? { Some(get_morphology(r)?) } else { None },
        topology: if r.bool()? { Some(get_topology(r)?) } else { None },
        steps_taken: r.u64()?,
        // Read in wire order, which is why it sits here rather than beside
        // `potential`: struct literal fields evaluate in the order written.
        gravity: r.vec3()?,
        contains_edit: r.bool()?,
        rest_density: r.f64()?,
        // A measurement of the last solve, and a reloaded node has not had one.
        unrest: 0.0,
        carried: r.f64()?,
        round: None,
        turning: r.vec3()?,
        // Derived from the drawing on the first solve after it: see
        // `solvers::ground::Cache`.
        ground: None,
        ocean: get_ocean(r)?,
        sheet: get_sheet(r)?,
        atmosphere: if r.bool()? { Some(crate::ocean::Atmosphere { base: r.f64()? }) } else { None },
        disc: if r.bool()? { Some(Box::new(crate::disc::Piece::get(r)?)) } else { None },
        // Derived from the node's own contents, and regenerated on first use.
        // Storing it would be storing a derived value — the same reason
        // `last_report` is not written.
        surface: None,
        surface_epoch: u32::MAX,
        // Diagnostic output of the last materialisation. Regenerated by the
        // next one; storing it would be storing a derived value.
        last_report: SampleReport::default(),
    })
}

pub(crate) fn put_tree_stats(w: &mut Writer, s: &TreeStats) {
    w.u64(s.materialisations);
    w.u64(s.coarsenings);
    w.u64(s.idempotent_coarsenings);
    w.u64(s.structures);
    w.u64(s.growth_steps);
    w.u64(s.damage_events);
    w.f64(s.external_energy_absorbed);
    w.u64(s.bodies_created);
    w.u64(s.bodies_discarded);
    w.u64(s.promotions);
    w.u64(s.reparents);
    w.u64(s.persisted_bodies);
    w.f64(s.worst_conservation_error);
    // Appended, never inserted: the position is the tag. See `wire.rs`.
    w.u64(s.retiers);
    w.u64(s.over_described);
    w.f64(s.worst_description_lost);
    w.u64(s.joins);
    w.u64(s.detachments);
    w.u64(s.shed);
    w.u64(s.splits);
    w.u64(s.merges);
    w.u64(s.layouts_derived);
    w.u64(s.deviations_forgotten);
    // `settled` and `settled_idempotent` are deliberately **not** written. They
    // are the only counters a *save* moves — `World::view` settles the world on
    // its way past — so writing them would make a file depend on how many times
    // it had been saved, and two saves of one unchanged world would differ in
    // their last bytes. `saving_is_deterministic` is what says so.
}
pub(crate) fn get_tree_stats(r: &mut Reader) -> Result<TreeStats> {
    Ok(TreeStats {
        materialisations: r.u64()?,
        coarsenings: r.u64()?,
        idempotent_coarsenings: r.u64()?,
        structures: r.u64()?,
        growth_steps: r.u64()?,
        damage_events: r.u64()?,
        external_energy_absorbed: r.f64()?,
        bodies_created: r.u64()?,
        bodies_discarded: r.u64()?,
        promotions: r.u64()?,
        reparents: r.u64()?,
        persisted_bodies: r.u64()?,
        worst_conservation_error: r.f64()?,
        retiers: r.u64()?,
        over_described: r.u64()?,
        worst_description_lost: r.f64()?,
        joins: r.u64()?,
        detachments: r.u64()?,
        shed: r.u64()?,
        splits: r.u64()?,
        merges: r.u64()?,
        layouts_derived: r.u64()?,
        deviations_forgotten: r.u64()?,
        settled: 0,
        settled_idempotent: 0,
    })
}

/// Smallest a node can be: the fixed fields, with every optional part absent.
const NODE_MIN_BYTES: usize = 16 + 4 + 4 + 4 + 1 + 8 * 25 + 8 * 11 + 4 + 4 + 1 + 1 + 1 + 1 + 1 + 8;

fn put_tree(w: &mut Writer, t: &Tree) {
    w.u64(t.world_seed);
    w.u32(t.root.0);
    w.seq(t.nodes.len());
    for n in &t.nodes {
        put_node_payload(w, n);
    }
    // Sorted, so two saves of the same world are byte-identical.
    let mut keys: Vec<&PathKey> = t.persisted.keys().collect();
    keys.sort_by_key(|k| k.0);
    w.seq(keys.len());
    for k in keys {
        w.u128(k.0);
        put_bodies_pub(w, &t.persisted[k]);
    }
    put_tree_stats(w, &t.stats);
}

fn get_tree(r: &mut Reader) -> Result<Tree> {
    let world_seed = r.u64()?;
    let root = NodeIdx(r.u32()?);
    let n = r.seq("nodes", NODE_MIN_BYTES)?;
    let mut nodes = Vec::with_capacity(n);
    for _ in 0..n {
        nodes.push(get_node_payload(r)?);
    }
    let n = r.seq("persisted", 16 + 4)?;
    let mut persisted = HashMap::with_capacity(n);
    for _ in 0..n {
        let k = PathKey(r.u128()?);
        persisted.insert(k, get_bodies_pub(r)?);
    }
    let stats = get_tree_stats(r)?;
    Ok(Tree::restore(nodes, root, world_seed, persisted, stats))
}

// ---------------------------------------------------------------------------
// the world
// ---------------------------------------------------------------------------

/// Everything durable about a world, independent of how it is stored.
///
/// A `World` also carries observers, a frame budget and a causal gate. Those
/// are session and machine configuration rather than facts about the world, so
/// they are not saved: a world reloaded on another machine gets that machine's
/// budget, and whoever opens it supplies their own observers.
pub struct Snapshot {
    /// Reconstructed mailbox, so `view()` has something to borrow.
    pub mailbox_view: Mailbox,
    pub tree: Tree,
    pub ledger: Ledger,
    pub time: f64,
    pub pace: f64,
    pub time_rate: f64,
    pub time_throttle: f64,
    pub paced_to: NodeIdx,
    pub pace_mode: crate::engine::PaceMode,
    /// `FrameBudget::stated_us`: an experiment's frame.
    pub stated_us: Option<f64>,
    pub stood_in: u32,
    pub labour_rate: f64,
    pub rejected_growth_steps: u64,
    pub environments: HashMap<EntityId, Environment>,
    pub substances: crate::chem::Registry,
    /// Address to identity, for the nodes that have one. Only the entries a
    /// persisted table actually refers to are written: an identity issued for
    /// a clock or a history is not worth keeping, because neither of those is.
    pub identities: HashMap<PathKey, EntityId>,
    pub next_entity: u64,
    pub audit: Vec<AuthorEvent>,
    /// Influences posted and not yet arrived. Durable: an impulse in the
    /// light-delay between the act and its landing is an action somebody took,
    /// and a save that dropped it would quietly undo them.
    pub in_flight: Vec<Influence>,
    pub delivered: u64,
    pub in_flight_peak: usize,
}

/// A borrowed view of the same thing, for writing.
///
/// Saving must not clone the tree. A world large enough to be worth saving is
/// large enough that doubling it in memory to serialise it is the wrong shape,
/// and the borrow costs nothing.
pub struct WorldView<'a> {
    pub tree: &'a Tree,
    pub ledger: &'a Ledger,
    pub time: f64,
    pub pace: f64,
    pub time_rate: f64,
    pub time_throttle: f64,
    pub paced_to: NodeIdx,
    pub pace_mode: crate::engine::PaceMode,
    /// `FrameBudget::stated_us`: an experiment's frame.
    pub stated_us: Option<f64>,
    /// Which numbers stood in for laws in it: [`crate::disc::StandIn`].
    pub stood_in: u32,
    pub labour_rate: f64,
    pub rejected_growth_steps: u64,
    pub environments: &'a HashMap<EntityId, Environment>,
    pub substances: &'a crate::chem::Registry,
    pub identities: &'a HashMap<PathKey, EntityId>,
    pub next_entity: u64,
    pub audit: &'a [AuthorEvent],
    pub mailbox: &'a Mailbox,
}

impl Snapshot {
    pub fn view(&self) -> WorldView<'_> {
        WorldView {
            tree: &self.tree,
            ledger: &self.ledger,
            time: self.time,
            pace: self.pace,
            time_rate: self.time_rate,
            time_throttle: self.time_throttle,
            paced_to: self.paced_to,
            pace_mode: self.pace_mode,
            stated_us: self.stated_us,
            stood_in: self.stood_in,
            labour_rate: self.labour_rate,
            rejected_growth_steps: self.rejected_growth_steps,
            environments: &self.environments,
            identities: &self.identities,
            next_entity: self.next_entity,
            substances: &self.substances,
            audit: &self.audit,
            mailbox: &self.mailbox_view,
        }
    }
}

pub(crate) fn put_environment_pub(w: &mut Writer, e: &Environment) {
    w.f64(e.light_flux);
    w.f64(e.temperature);
    w.f64(e.water);
    w.f64(e.crowding);
    w.f64(e.reservoir_mass);
    w.f64(e.labour);
    // Appended: what the node is standing in, and what it has met.
    w.f64(e.fluid_density);
    w.f64(e.flow_speed);
    // Appended: what there is here to build out of.
    for v in e.feedstock.0 {
        w.f64(v);
    }
}
pub(crate) fn get_environment_pub(r: &mut Reader) -> Result<Environment> {
    Ok(Environment {
        light_flux: r.f64()?,
        temperature: r.f64()?,
        water: r.f64()?,
        crowding: r.f64()?,
        reservoir_mass: r.f64()?,
        labour: r.f64()?,
        fluid_density: r.f64()?,
        flow_speed: r.f64()?,
        feedstock: {
            let mut c = [0.0f64; crate::units::COARSE_ELEMENTS];
            for v in c.iter_mut() {
                *v = r.f64()?;
            }
            crate::state::Composition(c)
        },
    })
}

/// Serialise a snapshot. Deterministic: the same world always gives the same
/// bytes.
pub fn encode(s: WorldView<'_>) -> Vec<u8> {
    let mut w = Writer::new();
    w.header();
    put_tree(&mut w, s.tree);

    let mut facts: Vec<(PathKey, Quantity, Fact)> = s.ledger.entries().collect();
    facts.sort_by_key(|(k, q, _)| (k.0, *q as u8));
    w.seq(facts.len());
    for (k, q, f) in &facts {
        w.u128(k.0);
        put_quantity(&mut w, *q);
        w.f64(f.value);
        w.f64(f.time);
        w.u64(f.sequence);
    }
    w.u64(s.ledger.sequence);
    w.u64(s.ledger.queries);
    w.u64(s.ledger.commits);

    w.f64(s.time);
    w.f64(s.pace);
    w.f64(s.time_rate);
    w.f64(s.time_throttle);
    w.u32(s.paced_to.0);
    w.bool(s.pace_mode == crate::engine::PaceMode::Fixed);
    w.f64(s.stated_us.unwrap_or(0.0));
    w.u32(s.stood_in);
    w.f64(s.labour_rate);
    w.u64(s.rejected_growth_steps);

    let mut envs: Vec<(&EntityId, &Environment)> = s.environments.iter().collect();
    envs.sort_by_key(|(k, _)| k.0);
    w.seq(envs.len());
    for (k, e) in envs {
        w.u64(k.0);
        put_environment_pub(&mut w, e);
    }

    put_registry(&mut w, s.substances);
    // The `mixtures` side table is gone: `docs/PLAY.md` D17 puts a `Mixture` on
    // every `Matter`, so speciation is written with the node it belongs to and
    // needs no identity to survive a reload. The registry stays, because a
    // mixture names substances by id and a world reloaded without its
    // catalogue would be pointing at nothing.

    // The address-to-identity index, pruned to what the tables above refer to.
    // An identity handed out for a clock or a history is not written, because
    // neither of those survives a save either — see the transient table in this
    // module's own documentation.
    let mut wanted: Vec<(&PathKey, &EntityId)> = s
        .identities
        .iter()
        .filter(|(_, id)| s.environments.contains_key(id))
        .collect();
    wanted.sort_by_key(|(k, _)| k.0);
    w.seq(wanted.len());
    for (k, id) in wanted {
        w.u128(k.0);
        w.u64(id.0);
    }
    w.u64(s.next_entity);

    w.seq(s.audit.len());
    for a in s.audit {
        w.u128(a.key.0);
        put_property(&mut w, a.property);
        w.f64(a.delta_energy);
        w.f64(a.time);
    }

    // Sorted by arrival, so two saves of one world are the same bytes even
    // though a binary heap does not iterate in order.
    let mut flying: Vec<&Influence> = s.mailbox.in_flight().collect();
    flying.sort_by(|a, b| {
        a.arrives
            .partial_cmp(&b.arrives)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.target.0.cmp(&b.target.0))
    });
    w.seq(flying.len());
    for i in flying {
        w.f64(i.arrives);
        w.u32(i.target.0);
        put_influence_kind(&mut w, i.kind);
        w.f64(i.energy);
        w.vec3(i.momentum);
        w.f64(i.source_distance);
    }
    w.u64(s.mailbox.delivered);
    w.u32(s.mailbox.in_flight_peak as u32);
    w.finish()
}

const FACT_MIN_BYTES: usize = 16 + 1 + 8 + 8 + 8;
const ENV_MIN_BYTES: usize = 8 + 8 * 6;
const AUDIT_MIN_BYTES: usize = 16 + 1 + 8 + 8;
/// A `PathKey` and the `EntityId` it names.
const IDENTITY_MIN_BYTES: usize = 16 + 8;
const INFLUENCE_MIN_BYTES: usize = 8 + 4 + 1 + 8 + 24 + 8;

const INFLUENCE_KINDS: [InfluenceKind; 6] = [
    InfluenceKind::Radiation,
    InfluenceKind::Blast,
    InfluenceKind::Impact,
    InfluenceKind::Probe,
    InfluenceKind::UserImpulse,
    // Appended, never inserted: the tag is the position. See `wire.rs`.
    InfluenceKind::Exchange,
];

pub(crate) fn influence_kind_tag(k: InfluenceKind) -> u8 {
    INFLUENCE_KINDS.iter().position(|&x| x == k).unwrap_or(0) as u8
}

/// Decode an influence-kind tag that arrived as a database column.
#[cfg(feature = "postgres")]
pub(crate) fn influence_kind_from(tag: u8) -> Result<InfluenceKind> {
    INFLUENCE_KINDS
        .get(tag as usize)
        .copied()
        .ok_or(crate::wire::WireError::BadTag { what: "influence kind", tag: tag as u64 })
}

fn put_influence_kind(w: &mut Writer, k: InfluenceKind) {
    w.u8(influence_kind_tag(k));
}
fn get_influence_kind(r: &mut Reader) -> Result<InfluenceKind> {
    let t = r.tag("influence kind", INFLUENCE_KINDS.len() as u8)?;
    Ok(INFLUENCE_KINDS[t as usize])
}

/// Parse a snapshot. Never panics, whatever the bytes contain.
pub fn decode(bytes: &[u8]) -> Result<Snapshot> {
    let mut r = Reader::new(bytes);
    r.header()?;
    let tree = get_tree(&mut r)?;

    let n = r.seq("facts", FACT_MIN_BYTES)?;
    let mut facts = Vec::with_capacity(n);
    for _ in 0..n {
        let key = PathKey(r.u128()?);
        let quantity = get_quantity(&mut r)?;
        facts.push((
            key,
            quantity,
            Fact { value: r.f64()?, time: r.f64()?, quantity, sequence: r.u64()? },
        ));
    }
    let sequence = r.u64()?;
    let queries = r.u64()?;
    let commits = r.u64()?;
    let ledger = Ledger::restore(facts, sequence, queries, commits);

    let time = r.f64()?;
    let pace = r.f64()?;
    let time_rate = r.f64()?;
    let time_throttle = r.f64()?;
    let paced_to = NodeIdx(r.u32()?);
    let pace_mode = if r.bool()? {
        crate::engine::PaceMode::Fixed
    } else {
        crate::engine::PaceMode::Follow
    };
    let stated_us = Some(r.f64()?).filter(|us| *us > 0.0);
    let stood_in = r.u32()?;
    let labour_rate = r.f64()?;
    let rejected_growth_steps = r.u64()?;

    let n = r.seq("environments", ENV_MIN_BYTES)?;
    let mut environments = HashMap::with_capacity(n);
    for _ in 0..n {
        let k = EntityId(r.u64()?);
        environments.insert(k, get_environment_pub(&mut r)?);
    }

    let substances = get_registry(&mut r)?;

    let n = r.seq("identities", IDENTITY_MIN_BYTES)?;
    let mut identities = HashMap::with_capacity(n);
    for _ in 0..n {
        let k = PathKey(r.u128()?);
        identities.insert(k, EntityId(r.u64()?));
    }
    let next_entity = r.u64()?.max(1);

    let n = r.seq("audit", AUDIT_MIN_BYTES)?;
    let mut audit = Vec::with_capacity(n);
    for _ in 0..n {
        audit.push(AuthorEvent {
            key: PathKey(r.u128()?),
            property: get_property(&mut r)?,
            delta_energy: r.f64()?,
            time: r.f64()?,
        });
    }

    let n = r.seq("in flight", INFLUENCE_MIN_BYTES)?;
    let mut in_flight = Vec::with_capacity(n);
    for _ in 0..n {
        in_flight.push(Influence {
            arrives: r.f64()?,
            target: NodeIdx(r.u32()?),
            kind: get_influence_kind(&mut r)?,
            energy: r.f64()?,
            momentum: r.vec3()?,
            source_distance: r.f64()?,
        });
    }
    let delivered = r.u64()?;
    let in_flight_peak = r.u32()? as usize;

    r.finish()?;
    Ok(Snapshot {
        mailbox_view: Mailbox::restore(in_flight.clone(), delivered, in_flight_peak),
        in_flight,
        delivered,
        in_flight_peak,
        tree,
        ledger,
        time,
        pace,
        time_rate,
        time_throttle,
        paced_to,
        pace_mode,
        stated_us,
        stood_in,
        labour_rate,
        rejected_growth_steps,
        environments,
        substances,
        identities,
        next_entity,
        audit,
    })
}

// ---------------------------------------------------------------------------
// stores
// ---------------------------------------------------------------------------

/// Where a world lives.
///
/// A trait rather than a function because the point of Phase 1 is that the
/// *storage* decision stays reversible. `FileStore` is what exists today; a
/// SpacetimeDB-backed implementation is what §03 of the review proposes, and if
/// that bet goes badly it costs one implementation rather than the project.
pub trait WorldStore {
    /// Write the whole world.
    fn save(&mut self, view: WorldView<'_>) -> Result<()>;

    /// Write only what has changed since the world instant `since`.
    ///
    /// This is the operation that decides whether a store can carry a large
    /// world, and the reason it can is the scheduler: a node that was coasted
    /// has not been re-derived, so there is nothing new to say about it. Writes
    /// are proportional to *events* — solves and disturbances — rather than to
    /// how much world there is.
    ///
    /// The default implementation writes everything, so a blob store is still a
    /// perfectly valid store; it just does more work than it needs to. That
    /// default is what keeps the trait honest as a swap point rather than a
    /// Postgres-shaped hole.
    fn save_since(&mut self, view: WorldView<'_>, since: f64) -> Result<Flushed> {
        let total = view.tree.nodes.len();
        self.save(view)?;
        let _ = since;
        Ok(Flushed { nodes_written: total, nodes_skipped: 0, incremental: false })
    }

    fn load(&mut self) -> Result<Snapshot>;

    /// Bytes the store is holding, for reporting.
    fn size(&self) -> usize;
}

/// What a flush actually did.
#[derive(Debug, Clone, Copy, Default)]
pub struct Flushed {
    pub nodes_written: usize,
    pub nodes_skipped: usize,
    /// False when the store fell back to writing everything.
    pub incremental: bool,
}

/// Which nodes have something new to say since the instant `since`.
///
/// A node is dirty when its dynamics were re-derived (`last_solved`) or
/// something happened to it (`last_disturbed`). A node that was merely carried
/// forward is not: its position at any instant is a closed-form function of the
/// state already stored, so the reader can reconstruct it by coasting — which is
/// exactly what [`Snapshot::catch_up`] does on load. **What goes round something is
/// not that:** the others pull on it as it goes, so it is written.
pub fn dirty_nodes(tree: &Tree, since: f64) -> Vec<usize> {
    (0..tree.nodes.len())
        .filter(|&i| {
            let n = &tree.nodes[i];
            n.last_solved > since || n.last_disturbed > since || (n.round.is_some() && n.carried > since)
        })
        .collect()
}

impl Snapshot {
    /// Bring every node up to the world instant.
    ///
    /// A store that wrote only the dirty nodes left the rest at whatever instant
    /// they were last written at. Carrying them forward is the same closed-form
    /// step the scheduler performs every frame, and it is exact — which is what
    /// makes skipping the write safe rather than lossy.
    pub fn catch_up(&mut self) {
        let instant = self.time;
        for i in 0..self.tree.nodes.len() {
            if !self.tree.nodes[i].alive {
                continue;
            }
            // Where it is, in closed form and in the frame it is held in; and
            // its contents' clock where its contents are closed-form too — a
            // node holding only matter. A node with bodies stays at the time
            // they were solved to, and is scheduled: see `Node::carried`.
            self.tree.carry(NodeIdx(i as u32), instant);
            let n = &mut self.tree.nodes[i];
            if n.bodies.is_empty() && n.time < instant {
                n.time = instant;
            }
        }
    }
}

/// In memory. For tests, and for a world that has not been given a home yet.
#[derive(Default)]
pub struct MemoryStore {
    bytes: Vec<u8>,
}

impl MemoryStore {
    pub fn new() -> MemoryStore {
        MemoryStore::default()
    }
    pub fn raw(&self) -> &[u8] {
        &self.bytes
    }
}

impl WorldStore for MemoryStore {
    fn save(&mut self, view: WorldView<'_>) -> Result<()> {
        self.bytes = encode(view);
        Ok(())
    }
    fn load(&mut self) -> Result<Snapshot> {
        decode(&self.bytes)
    }
    fn size(&self) -> usize {
        self.bytes.len()
    }
}

/// One file on disk.
///
/// The write goes to a temporary file and is then renamed over the target, so
/// an interrupted save leaves the previous world intact rather than a truncated
/// one. A world file is the only copy of everything a player has done to it.
pub struct FileStore {
    path: std::path::PathBuf,
}

impl FileStore {
    pub fn new<P: Into<std::path::PathBuf>>(path: P) -> FileStore {
        FileStore { path: path.into() }
    }
    pub fn path(&self) -> &std::path::Path {
        &self.path
    }
}

impl WorldStore for FileStore {
    fn save(&mut self, view: WorldView<'_>) -> Result<()> {
        write_whole(&self.path, &encode(view))
    }
    fn load(&mut self) -> Result<Snapshot> {
        let bytes = std::fs::read(&self.path).map_err(|e| WireError::Io(e.to_string()))?;
        decode(&bytes)
    }
    fn size(&self) -> usize {
        std::fs::metadata(&self.path).map(|m| m.len() as usize).unwrap_or(0)
    }
}

/// Written beside and renamed over, so that a machine that stops halfway leaves
/// the last whole one.
pub fn write_whole(path: &std::path::Path, bytes: &[u8]) -> Result<()> {
    use std::io::Write;
    let io = |e: std::io::Error| WireError::Io(e.to_string());
    let tmp = path.with_extension("tmp");
    let mut f = std::fs::File::create(&tmp).map_err(io)?;
    f.write_all(bytes).map_err(io)?;
    f.sync_all().map_err(io)?;
    drop(f);
    std::fs::rename(&tmp, path).map_err(io)
}

// ---------------------------------------------------------------------------
// a long run that is not a world
// ---------------------------------------------------------------------------

/// Something a long run can be stopped at and gone on from.
///
/// A world is kept by [`WorldStore`]. This is for one solver run by itself for
/// days, where what has to come back is the solver's own state **to the bit**:
/// the run that was stopped and the one that was not must end the same.
pub trait Kept: Sized {
    /// Changes whenever what `put` writes does. Another kind's file, or an
    /// older one's, is refused.
    const KIND: &'static str;
    fn put(&self, w: &mut Writer);
    fn get(r: &mut Reader) -> Result<Self>;

    fn keep(&self, path: &std::path::Path) -> Result<()> {
        let mut w = Writer::new();
        w.header();
        w.str(Self::KIND);
        self.put(&mut w);
        write_whole(path, &w.finish())
    }

    /// `None` where there is no file: a run that has not begun.
    fn go_on(path: &std::path::Path) -> Result<Option<Self>> {
        let bytes = match std::fs::read(path) {
            Ok(b) => b,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(WireError::Io(e.to_string())),
        };
        let mut r = Reader::new(&bytes);
        r.header()?;
        if r.str()? != Self::KIND {
            return Err(WireError::BadText);
        }
        let s = Self::get(&mut r)?;
        r.finish()?;
        Ok(Some(s))
    }
}

/// A run's own record (frames, events), cut back to where it was when the run
/// was last kept: what was written after that will be written again.
pub fn append_from(path: &std::path::Path, len: u64) -> Result<std::fs::File> {
    let io = |e: std::io::Error| WireError::Io(e.to_string());
    let mut f = std::fs::OpenOptions::new().write(true).create(true).truncate(false).open(path).map_err(io)?;
    let have = f.metadata().map_err(io)?.len();
    if have < len {
        return Err(WireError::Truncated { what: "a run's record", need: len as usize, have: have as usize });
    }
    f.set_len(len).map_err(io)?;
    std::io::Seek::seek(&mut f, std::io::SeekFrom::End(0)).map_err(io)?;
    Ok(f)
}
