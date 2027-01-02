# The play space

How the engine becomes a world people live in.

`DESIGN.md` says what the engine is. `PHYSICS.md` says what it models. This says
what has to be true before a person can stand on a planet, pick something up,
build something, break it, and share the result with somebody else — and it
records the decisions that were taken to get there, with the reasoning, so that
a later reader can tell a choice from an accident.

Nothing here is built yet. Everything here is decided.

**How this document is to be used.** The decisions here are settled and are to
be followed rather than relitigated. Where the work reaches a question this
document does not answer — a law it names without specifying, an item that turns
out to be wider than it reads, a boundary it draws without saying which side
something falls on — **that is a question for the owner, not an assumption to
make on their behalf.** Ask, and record the answer here. Routine judgement
inside a decision already taken is not a deviation; state what was chosen and
carry on. `CLAUDE.md` carries the same rule with worked examples of each kind.

---

## 1. What was actually missing

Three of the four things this looked like it needed already exist in skeleton,
and saying so matters, because the plan is much smaller if you know it.

- **Actor input exists.** `control.rs` is the inbound half of the seam:
  `Actor` with force, power, flow, reach and duration limits; `Act::{Push, Heat,
  Release, Sense}`; capability clamping with `Outcome::Clamped` reporting the
  fraction that survived; `Refusal`; wire encode and decode; a `Roster`.
  `tests/control.rs` holds the invariants — an act cannot state a fact, an act
  is bounded by the body, and what the world knows about an actor it measured.
  What is missing is not the vocabulary. It is that nothing consumes commands
  from many senders over time.

- **World generation exists.** `Program::Terrain` and `Program::Settlement`
  landed, and biomes fall out of insolation and water rather than a table. What
  is missing is not terrain as a type. It is that terrain is a *patch* with no
  parameterisation onto a planet, and nothing can stand on it.

- **Moving between areas exists.** `World::reparent` landed and `phys-rehome`
  demonstrates it. What is missing is anything that *triggers* it, and an
  identity that survives it.

**What is genuinely missing is narrower and harder.** The engine models what
happens *inside* a node extremely well and what happens *between* nodes barely
at all. `BACKLOG.md`'s coupling audit already reaches this conclusion: contact,
conduction, diffusion, radiative exchange and friction are absent, and they are
one missing primitive rather than five features. On top of that sit two facts
that make real-time interaction impossible today:

1. **A promoted node never feels a force.** `motion.velocity` is written at
   promotion and nowhere else. Measured: a promoted child and the parent body it
   stands for diverge by 0.79 of the child's own radius in forty frames. Two
   vehicles in one frame cannot collide, attract or perturb each other.
2. **Nothing rests on anything.** "The ground" is `ground_of`, one z-plane
   belonging to one structure. There is no surface in the world to stand on.

Those two, plus adjacency, plus an identity that survives a move, are the whole
foundation. Everything else in this document is built on them.

---

## 2. The decisions

### D1 — One clock, at every scale, always

**The world runs at one second per second.** Not within a band of tiers —
everywhere. `PaceMode::Fixed(1.0)` is what a shared world is, and `pace_to`
survives only as a tool for single-player exploration and for offline study.

This retires the engine's most quotable property. `README.md` says that zooming
into a nucleus does not slow the frame rate, it slows *time*. That is a
beautiful answer to a single-observer question and the wrong answer to a shared
one: a player inspecting a rifle bolt must not slow down the war.

**Why one clock at every tier is coherent rather than a wish.** A nucleus has a
stable timestep near 10⁻²³ s and cannot integrate one second of trajectory —
that would be 10²³ steps. It does not have to. `MAX_SUBSTEPS` already routes a
node that cannot be followed to its *equilibrium ensemble* instead of its
trajectory, and being carried to the instant statistically is both cheaper and
more nearly correct. So "every scale is at the same instant" is already what the
engine does. The only thing that changes is that the clock stops being dragged
slower by whoever is looking most closely.

**What gives way instead.** Overload no longer shows up as a slower world. It
shows up as a *staler* one: `stats.worst_lateness` rises and detail debt
accumulates. This makes the frame budget's job harder and more honest, and it
means the knapsack needs a rule it does not have today — a lateness ceiling for
anything an actor is interacting with, with resolution as the thing that is
surrendered to hold it.

**Time bubbles stay.** `Admin::Dilate` remains exactly as it is: localised,
unphysical, clamped, audited. That is the deliberate exception, and keeping it
in `Admin` rather than `Act` is what makes it one.

**Slow motion is a recording, not a pace.** A player who wants to watch water
freeze at a thousandth speed is asking to *review*, not to change the world's
clock — the freeze happened at one second per second and they want to look at it
again, closely. That is a replay, and the engine can already almost do it:

- regeneration is a pure function of `(world_seed, path_key, epoch, purpose, index)`;
- `causal::History` already keeps per-node rings of past state;
- the ledger already commits observed values permanently and never re-samples them.

What is missing is a **checkpoint plus an ordered input log**, from which a
bounded subtree can be re-run at an arbitrarily fine cadence into a buffer the
client scrubs, while the world clock never moves. The same two artefacts are
what multiplayer needs for rollback and what any audit of "what actually
happened" needs. One mechanism, three customers.

**The caveat, which must not be quietly dropped.** Replaying a region at finer
resolution than it originally ran gives *a* valid microhistory, not *the* one,
because detail that was never materialised was never decided. This is not a
defect to fix — it is axiom two, and observation-as-commitment, doing exactly
what they say. It also lands the right way round: the case a player cares about
is the one they were *watching*, and what they watched is in the ledger, pinned,
and replays exactly. Unobserved surroundings replay as a fresh draw from the
same distribution. The API must say which is which rather than presenting both
as the same kind of truth.

### D2 — Issued identity; `PathKey` demoted to an address

A node gains an `EntityId`: issued by the world, monotonic, persisted, never
reused. `PathKey` keeps the two jobs it is good at — deriving children and
seeding the sampler — and loses the one it is bad at, being a name.

**The prize is not tidiness.** Side tables (`mixtures`, `environments`,
`clocks`, `histories`, and everything gameplay adds) rekey to `EntityId`, and
the moment they do, `reparent` stops having to move them at all — they are keyed
by something a move does not change. `CLAUDE.md`'s standing trap, *add a table,
add a line to `World::reparent` or a moved object arrives without its
chemistry*, is dissolved rather than documented.

**It stays affordable** because most nodes never need a name. A regenerable node
is fully described by its address; only pinned, structured or touched things
need identity — and that is precisely the set the design already stores instead
of regenerating. The id table is bounded by the same argument as pinned detail.

Wire format is append-only, `FORMAT_VERSION` bumps, and `tests/persistence.rs`
catches size changes but not reorderings — so nothing existing may be reordered.

### D3 — Adjacency is one primitive, designed once

Contact, heat conduction, mass diffusion, sibling-to-sibling radiation, friction,
fire spread, flooding and debris landing on something other than its parent are
one sentence in different clothes: *two adjacent things exchange a conserved
quantity across the boundary they share*. The engine has no notion of adjacency
at all. `BACKLOG.md` warns that building the four consumers first would produce
four incompatible answers, and it is right.

**`Neighbourhood`: a per-node spatial index over that node's contents**, where
contents means its promoted children and its materialised bodies, treated
uniformly. Built lazily, cached, invalidated when the node's epoch moves.

- **Scale-free by construction.** Cell size is the node's radius over the cube
  root of its count — the same spacing SPH's smoothing length already uses — and
  everything is in node-relative units. The same code indexes a galaxy's arms
  and a nucleus's nucleons, because the numbers it sees are of order one either
  way. No per-tier variant, which is the test of whether this obeyed the axioms.
- **Across the hierarchy, not only between siblings.** Two adjacent things need
  not be siblings; a person on a hillside is a promoted node beside a terrain
  patch's contents. The query resolves at the lowest common ancestor — which
  `Tree::separation` already walks to — indexing there and descending into
  overlapping children. Precision then comes out right for free by the same
  argument `coords::Located` makes, and the work is bounded by the causal gate,
  because things too far apart to interact within a frame need not be
  enumerated.

  *Built for the sibling case, which is what Phase 1's "a branch lands on the
  next tree" needed.* `drop_fragments` asks the parent's `Neighbourhood` what is
  near the node a piece is falling out of, and tests the piece against each
  neighbour that has a structure, with `Tree::separation` supplying the offset
  into the falling piece's frame so the two geometries are compared in one frame
  rather than two. `Contact` carries which candidate it hit, since before this a
  contact said which *member* without saying whose.

  Measured, on two trees 8 m apart grown to 10.4 m radius so their crowns
  overlap: nine limbs came off one in a gale, made 225 contacts and struck 160
  members, **every one of them in the tree they fell from**. With the sibling
  query the second tree loses 415 kg of structure to them.

  The general descent — an arbitrary pair resolved at their lowest common
  ancestor — is **not** built. Siblings under one parent is the case the play
  space has today, since nothing is nested more deeply than that yet, and the
  LCA walk becomes necessary when terrain patches hold what stands on them.
- **Exchange is one function.** Given two adjacent things and a shared area, move
  a conserved quantity at a rate set by a transport coefficient derived from
  their `Mixture`s. Conduction, diffusion and radiative exchange are three calls
  to it with different coefficients. Delivery goes through `causal::Influence`,
  which is already a causally-ordered cross-node event.

  *Built, with the radiative coefficient only.* `neighbourhood::exchange` is the
  function; it takes two `Reservoir`s — a potential and a capacity, so heat sees
  a temperature and a heat capacity and diffusing mass will see a concentration
  and a volume — and returns what crossed. It solves the pair rather than
  multiplying `G·Δ·dt`, because the engine's steps are seconds long and two
  small things in contact equilibrate in microseconds; the explicit form
  overshoots and oscillates. The exact two-body solution costs one `exp` and
  cannot overshoot.

  Radiation was taken first because it is the coefficient that is already
  derivable: `σ·A·(T⁴−T⁴)` factors exactly into a conductance, and the
  reciprocal exchange area comes from the two radii and their separation.
  **Conduction's coefficient does not exist yet and is a real gap** — there is
  no thermal conductivity anywhere in the codebase, `topology.rs::Material`
  carries a specific heat and an *electrical* resistivity but no thermal one,
  and `chem::analyse::Properties` has no transport quantities at all. Choosing
  that law is a `PHYSICS.md`-weight decision and is not made here. Diffusion's
  is in the same position.

  What is written is gated to `Tier::Planetary` and finer, on exactly the
  argument `evolve_matter` already makes: a galaxy's `temperature` is a velocity
  dispersion and two star clusters do not radiate at each other as blackbodies.

  Delivery does go through `causal::Influence`, as a new `InfluenceKind`. The
  new kind is not cosmetic: every existing kind pins the node it lands on,
  because a blast or a user's impulse is information from outside that no
  re-sampling reproduces. An exchange is ordinary physics between two things the
  engine already knows, and pinning on it would pin every node with a warm
  neighbour — and its whole ancestry, permanently, since `Tree::pin` is one-way.
  That is axiom four exactly inverted.
- **Contact is the impulsive one.** Overlap resolves as an impulse pair through
  the existing path, with restitution and friction derived from the materials
  `topology.rs` already carries as data. This is where friction — currently
  absent above the Langevin thermostat — enters the engine.

  *Built.* Overlap is `pairs(0.0)` on the same index — the gap at or below zero
  — so what is *near* what and what is *inside* what are one traversal. The
  impulse conserves momentum structurally (one impulse, both signs), angular
  momentum through the friction couple, and energy by putting what the
  restitution did not return back as heat.

  **Restitution is derived and is not a constant.** `Material` already carries
  Young's modulus, a rupture stress, a ductility that turns it into a yield
  stress, and a density, which is exactly what elastic-plastic impact needs:
  Hertzian contact first yields at a closing speed
  `v_y = 2.73 sqrt(Y^5 / (E*^4 rho))` — size-independent, the `R^3` cancelling
  on both sides — and above it `e = (v_y/v)^(1/4)`. So the same two surfaces
  return a third of a walking-pace approach and a seventh of a fast one, which
  no tabulated coefficient can do. It reproduces what it should: hardened steel
  yields at 0.22 m/s against a literature 0.1-0.2, and green wood on green wood
  at 5 m/s comes out at 0.23 where `drop_fragments` carried a hand-tuned 0.15.
  That constant is now derived at the speed of the actual impact.

  **Friction is derived and comes out material-independent**, which is a result
  rather than a shortcut. Bowden and Tabor's account gives `mu = tau/H`, and
  both terms belong to the softer of the two materials — it is the one that
  flows to make the junction and the one that shears to break it — so the
  strength cancels and `mu = 1/(3 sqrt 3) = 0.192`. That is why most dry
  coefficients sit between 0.2 and 0.5 whatever they are made of. What actually
  varies is roughness, surface films, and the melt layer that makes ice 0.05;
  none of those are measurable here, so none are guessed at.

  **Contact is for what the node's own solver does not couple.** Two bodies of
  one node are already related — by the structure solver if the node is a
  structure, by the tier's solver if it is a continuum — so only a promoted
  child against another, or against the bodies it is sitting in, is resolved.
  Without that a `Wall` takes its own courses as collisions: measured at 527
  overlapping pairs among 55 members, where a `Tower`, a `Tree` and a
  `Settlement` have none.

  **A thing with no material does not collide**, and that is the open question
  rather than a decision made here. A surface is read from a node's `Topology`
  or, unmaterialised, from its `Morphology` — so a built thing has one and a
  rock, a gas parcel and a star cluster do not. Giving them one would mean
  telling the engine they are solid. What a plain lump of matter should present
  to something that runs into it is not settled by this document.

### D4 — The promoted child is the authority

Of the two directions `BACKLOG.md` lays out, take the second: the child node is
real and the parent's body is its stand-in, so `sync_from_child` runs every
frame rather than only at `coarsen`. Cost is one write per promoted node per
frame. The parent's solver then sees the child's evolved position, and — the
half that does not exist at all today — the force the parent's solver computes
on that body is applied back to the child's `motion.velocity`.

This is what sibling interaction *is*. Without it there is no collision, no
mutual gravity between two ships, no debris that falls rather than floats, and
no reason to build any of the rest.

### D5 — Large rotation lives in the joint, not in the element

`dynamics.rs` is small-displacement linear about the reference geometry, exact
below about 0.1 rad of chord rotation and qualitatively wrong past 0.3. A
walking leg rotates through roughly a radian, so the obvious reading is that a
corotational element formulation is on the critical path for creatures.

**That reading is probably wrong, and it must be measured rather than assumed.**
`displacement_ratio` measures the transverse part of the relative displacement
*across each member*, over its length — the member bending, not the member being
carried. Its own doc makes the distinction: a twig at the end of a swaying
branch travels metres while rotating by almost nothing, because it is carried
rather than bent. A limb swinging about a hip is the same case: the large
rotation belongs to a *substructure moving rigidly*, and the members inside that
substructure barely deform.

So the decomposition is: **articulated segments carrying the large rotations,
the existing linear frame solver handling deformation within each segment.**
That is a corotational formulation in spirit — every segment carries its own
rotating frame — reached through substructuring rather than by rewriting the
element. And substructuring is already wanted twice over: `BACKLOG.md` needs it
for a vehicle whose load path spans promoted children, and D7 needs it so that a
scratch on a paw does not re-analyse a wolf.

`displacement_ratio` then stops being a limitation and becomes the *instrument*
that says whether the decomposition is adequate. Phase 0 probes it on a swinging
limb. If segments themselves turn out to exceed 0.1 rad, corotational elements
go back on the critical path — but that is a measurement, not a guess, and
guessing it is exactly the failure `CLAUDE.md` warns costs the most.

### D6 — Every planet walkable, by parameterisation not by type

A planetary surface is not a new kind of thing. It is a Planetary-tier node
which, on refinement, divides its sphere into **patches** — and a patch is a
node carrying `Program::Terrain`, which exists.

- **Cubed-sphere parameterisation.** Six faces, each patch a square in a local
  frame, each patch's children four squares. Chosen over HEALPix and geodesic
  subdivision for one reason that outranks their better area properties: the
  child relation is a clean four-way split, which is what `PathKey`'s
  child-index derivation consumes, so the surface tree *is* the scale tree with
  no adapter. Cubed-sphere's angular distortion is bounded and correctable at
  the patch level; a pentagon defect or a nested-ring indexing scheme is not.
- **Nothing is generated until approached.** A patch refines into sub-patches as
  an observer descends and coarsens behind them, and the terrain regenerates
  bit-identically — the invariant `tests/consistency.rs` already guards. A
  planet nobody has visited costs its `Matter` and nothing else.
- **Height derives, biomes already do.** Patch relief comes from address-derived
  noise conditioned on properties the node already carries; insolation and water
  already produce biomes without being told what a desert is.
- **Local gravity derives.** `drop_fragments` currently loads every falling piece
  with `G_EARTH`, a constant, while the engine computes real gravitational
  fields at every other tier. That constant goes; g comes from the planet's own
  mass and radius. A backlog entry closes as a side-effect.
- **Walking off the edge of a patch is a `reparent`**, triggered by leaving the
  patch's volume. That trigger did not exist, and it is the same spread
  measurement node-splitting needs — shared machinery, as `BACKLOG.md`
  predicted. **Phase 3 built it**: `World::cross_boundaries`, measured against
  what a node owns rather than against its radius alone. What is still Ground's
  is the tiling that makes a patch edge a thing to walk off.

### D7 — A creature is a body plan, mechanisms, and derived shortcuts

**Not humanoid, and not a special case.** `Program::Creature` generates a
skeleton — segments, articulated joints, and attachment points — from a genome,
exactly as `Program::Tree` generates a tree. A biped, a quadruped and something
with six legs are three genomes, not three code paths. Wolves, pets and people
are the same machinery.

**Motion is mechanisms.** `Mechanism` gains one variant — an actuation, a force
between two joints along their connecting line. Muscles, hydraulic rams and
thrusters are then one thing, and the vocabulary that already carries wind,
snow, lightning and fire carries locomotion too. Standing is contact against
D3's adjacency relation. Nothing is told what a leg is.

**Shortcuts are derived, then stored** — axiom three, applied to behaviour
rather than to matter. Solving a gait from muscle activations every frame is not
the goal; solving it *once* and storing it is:

- A **gait** is an optimisation over actuations for a given tuple of body plan,
  mass distribution, local gravity and surrounding medium. Solved once, cached
  under that tuple, thereafter a lookup and a phase advance.
- The **invalidation condition is the tuple itself**, which is what makes this a
  derived shortcut and not a table. Break a leg, shoulder a heavy load, walk
  onto a low-gravity moon, wade into water — the tuple changes, the gait is
  re-derived, and the creature moves differently with nobody having written a
  rule about moons.
- A **grasp** is the same shape: feasible hold configurations solved once per
  manipulator topology and object shape class, cached, and a held object becomes
  a temporary joint in the carrier's topology. Its mass is then genuinely in the
  load path, so a creature can be overloaded and that falls out rather than
  being checked for.

**Interactable at any scale without re-analysing the whole animal.** This is
D5's substructuring doing its second job. A local interaction resolves inside
the affected segment against its condensed boundary, and only propagates to the
coarse solve when it is large compared to that condensation's own tolerance —
which is a measured criterion, not a policy about what counts as a big hit.

**The mind is not part of the creature.** See D8.

### D8 — A mind is an actor, and it lives outside the engine

Behaviour is authored, and none of it is a law. A mind — a wolf's, an NPC's, a
door's, a factory's — holds an `ActorId`, perceives only through `Sense`, and
acts only through capability-clamped `Act`s. It is the same door a player uses,
with the same clamps and the same refusals. It cannot state a fact, because
`Act` has no variant that states one; it cannot reach `Admin`, because it cannot
construct that variant. Those are type-level guarantees `control.rs` already
holds, inherited for free.

**The engine cannot tell a player from a wolf, and that is the property worth
having.** One mechanism covers NPCs, pets, scripted objects, automation, and the
long-standing `DESIGN.md` limitation that *nothing builds the buildings* —
`Program::Tower` already advances on a supplied labour rate, and a mind actually
doing the work is what may supply it.

Note the boundary this draws, because §5.4 turns on it. A mind **building**
something is an actor spending real effort on a real act, and it is welcome. A
notional labour rate that **maintains** things nobody is working on is not a
mind, it is a number, and it is the thing §5.4 throws out. Construction by an
actor: yes. Ambient maintenance as a law: never.

**A mind is a client, and the reason is not the one it first appeared to be.**
`Cargo.toml` says the core crate has no dependencies and must keep building for
wasm32, and the first draft of this decision leaned on that: a script host is a
large dependency, therefore it cannot go in the core. That constraint is not
binding. The wasm build is real — it is what `viewer/` runs, and `src/wasm.rs`
is the C ABI it drives — but it is one target among several, not a rule that
forbids the core from ever taking a dependency. The reasoning has to stand on
its own, so here it is without the crutch:

A mind is an actor, an actor talks to the world through `Command`, and `Command`
already encodes, decodes and crosses a process boundary — `phys-headless` proves
it. Putting a mind on the far side of that boundary buys three things an
in-process host does not. The engine genuinely cannot tell a player from a wolf,
because both arrive the same way, so there is no second door to keep in step
with the first. Determinism and sandboxing are enforced by a serialised
interface rather than by trusting a guest sharing an address space. And the
sharding unit stays a subtree, because nothing about a mind is pinned to the
process holding the world.

**An in-process host is therefore an optimisation, not the architecture.** If
latency measurement later says a thousand wolves cannot afford a round trip, a
host crate behind a feature flag may run their guests in the engine's process —
but it must produce byte-identical `Command`s to the out-of-process path, and
the out-of-process path stays the definition of correct. That ordering is what
stops the fast path from quietly becoming a second, more privileged door.

**Determinism is a constraint on that host, and it is not optional.** A mind's
outputs enter the input log, and replay (D1) and multiplayer (D10) both require
that the log replays identically. A guest may not read a clock, may not use
threads, and gets its randomness from the engine's addressed streams like
everything else.

### D9 — A built thing is a build log

A player-made object is a `topology` of members and joints, and the state that
persists is the **ordered build log**: what member, of what material, between
which points, placed by whom and when. That log is a genome in `morph`'s
existing sense — the geometry derives from it — so it stores in the hundreds of
bytes that a structure's developmental state already does.

Grid snapping is a *client* convention. The wire carries a placement; the engine
never learns what a cell is. This is what keeps a block game and a free-form
builder from being two engines.

Everything downstream comes free: the frame solver analyses it, damage and
fragmentation apply to it, `dynamics` shakes it, and it breaks the same way a
tree does.

**One thing is deliberately not free, and it is a divergence worth writing
down.** Generated structures run a fully-stressed design pass — the generator
places members and the pass sizes each one for the load it actually takes. A
player who places a member has *chosen* its section, and resizing it behind them
would be the engine overruling the builder. So player-built work is analysed but
never proportioned, which means players can build things that fall down. That is
the point; it is also the first place where two structures in the same world
were made by different rules, and it should stay the only one.

### D10 — One authoritative world, and a mandatory input log

Designed now, built after the first slice, so that nothing has to be unpicked.

- **Authority is the server's.** Clients send `Command`s and receive `Scene`s.
  Both already encode; `phys-headless` already proves the split is real rather
  than notional.
- **The input log is mandatory from the first line of code.** World state is
  `f(world_seed, ordered input log)`. Every accepted command is appended,
  timestamped and sequenced. This costs a write per command and buys replay,
  hindsight review, rollback, audit, and the ability to reproduce any bug
  exactly. It is the highest-value item in this document per line of code.
- **The client predicts only its own avatar, through the same mechanisms.** No
  second physics implementation, ever. Divergence is corrected by the next
  `Scene`.
- **Interest management already exists** as `Volume` queries with distance LOD,
  and bandwidth already tracks screen rather than world through recipes and
  per-client deltas.
- **The sharding unit is a subtree**, not built now, but `EntityId` and the input
  log are what make it possible later.
- **What must be true immediately** so this is not a rewrite: single-player runs
  a server and a client in one process, talking through the same encode and
  decode. The moment anything reaches across that seam, it will keep reaching.

---

### D11 — One deposition law; `Program` becomes a genome, not a species

**`Program` is a species table, and it is the largest standing violation of the
first axiom in the codebase.** Six variants, fourteen `match self.program` sites,
and an `impl` carrying seven per-variant columns:

```rust
is_planned()     Tower | Wall | Settlement
design_flow()    Tree (20.0, 1.225)  Coral (1.2, 1025.0)  Tower (42.0, 1.225) …
density()        WOOD_DENSITY | CORAL_DENSITY | BUILDING_DENSITY | ROCK_DENSITY
energy_density() BIOMASS_ENERGY | CONSTRUCTION_ENERGY | 0.0
substrate()      a Composition per variant
maintenance()    Tree 0.02/YEAR  Coral 0.05/YEAR  Tower 0.005/YEAR  Terrain 1e-5/YEAR
```

"Nothing in the engine knows what salt is, what a forest is" — but
`Program::Tree` knows what a tree is, knows it grows in air at 1.225 kg/m³,
knows it is made of wood, and knows it decays at 2% a year. That last row is a
tabulated decay rate, which is precisely what §5.2 says must be derived. And D7
was about to add a seventh row for creatures, with more columns.

**Five of the seven columns are not properties of a species at all.** They are
properties of two things the engine already measures:

| column | what it actually is | where it comes from |
|---|---|---|
| `density` | the material | `topology.rs` already has materials as data. A wooden tower and a wooden tree have one density between them. |
| `energy_density` | embodied energy per kg | the material again — and §5.8 needs this real anyway |
| `substrate` | what it is made of | the material's composition |
| `design_flow` | the fluid, and the gust to build against | **measured.** A coral is in water because its node's mixture is water; nobody tells it. The design gust is the gust the structure has met, which its own history already holds. |
| `maintenance` | the decay rate | §5.2: cohesion, local flux, geometry |

So the table is not needed, because the information is already in state. That is
"measure, never be told" applied to the thing that was telling.

The sixth, `is_planned`, is the interesting one. Physically, growth and
construction are the same operation — **material is deposited where a field says
to deposit it** — and they differ only in where the field comes from. A tree's
comes from light and load; a tower's is supplied by whoever is building. So
`is_planned` stops being a species flag and becomes a statement about the
deposition field's *source*, which is a property of the act rather than of the
thing.

**Decay is the same law with the flux reversed.** Deposition where it pays,
removal where it does not: a rotting log, a weathering wall, a dissolving bone
and an eroding dune are one expression over material resistance, local flux and
surface geometry. §5.2 already wrote it for terrain; there is no second version
for structures.

**And weather stops being a feature.** `Mechanism` is *already* the general load
vocabulary — `BodyAcceleration`, `FlowDrag`, `SurfaceAccretion`,
`ConductedEnergy`, `ThermalField` — and `PHYSICS.md` already says snow, wind,
lightning and fire are constructors over them rather than named weather. What is
missing is not generality, it is *reach*: mechanisms are handed to `shake` and
`damage` by the caller, so weather today is a test harness rather than a thing
the world has.

D3's adjacency is what closes it. Once a structure can measure what is next to
it, the adjacent air has a velocity, a temperature and a mixture with a water
fraction, and `FlowDrag` is constructed from the measurement rather than passed
in. Then **one environment measurement drives three consumers at once**: a tree
in a gale is loaded by the wind, grows thicker because it is loaded, and weathers
faster because of the driven rain. No weather system exists anywhere, and a storm
is a thing the air is doing.

**What this does not unify, and I will not claim it does.** The rate laws go to
zero species knowledge. The *geometry* does not. Branching, coursed masonry and a
subdivided street grid are genuinely different space-filling rules, and asserting
they collapse into one would be the third over-claim in this document rather than
the first.

What they do reduce to is a small set of **habits** — branching (trees, corals,
lungs, river deltas, lightning), coursed (walls, brickwork, strata), subdivided
plane (settlements, cracked mud, leaf venation) — selected and parameterised by
the genome instead of named by an enum. A creature needs a fourth, segmented and
bilateral, and that is an honest addition rather than a per-species renderer.
Three or four habits against six-and-climbing species is a real reduction.

**D12 moves this line**, for the derived-field half: branching in particular does
not have to be a habit, because it is what transport into an occluded field looks
like. Coursed masonry and the planned programs stay habits, because a wall is
placed rather than grown.

**The honesty test, stated before the work rather than after.** Can a genome
*nobody designed* produce something coherent? If every genome that works had to
be hand-tuned into working, then thirty coefficients have replaced six enum
variants, the special cases are still there, and they are now less legible than
when they were honest about being a table. Sample a hundred random genomes; if
the failures are ugly rather than impossible, it generalised.

**Where it lands.** The material-and-environment collapse goes in Phase 2, because
terrain decay needs `maintenance` derived before it can erode anything. The habit
refactor lands before Phase 4, because creatures would otherwise arrive as a
seventh species and make the table worse at exactly the moment it is hardest to
undo.

---

### D12 — Shape derives too, for anything grown

D11 stopped at habits: branching, coursed, subdivided plane, selected by genome.
**That line is in the wrong place, and this moves it** — for the half of D11's
split where the deposition field is *derived* rather than supplied.

**What decides a tree's shape today.**

```rust
Program::Tree  => self.render_branching(n, 0.62, 3),   // taper, splits
Program::Coral => self.render_branching(n, 0.72, 4),
```

`taper` and `splits` are constants at the call site, per species. `lean`, `twist`
and `spread` come from the genome, which is per-instance and right. And `render`
is pure in `(genome, age, built, progress, events)` — **`Environment` is not one
of its arguments.** A tree's shape cannot respond to where the light is. It
responds to its genome and its mass, and nothing else.

The tell is in the doc comment. It says the taper obeys da Vinci's rule, that
total cross-section is preserved across a branch point — a real law, which would
*supply* the number: `splits · taper³ = 1` gives 0.693 for three-way branching
and 0.630 for four-way. The constants are 0.62 and 0.72, giving 0.715 and 1.493.
One structure loses a quarter of its cross-section per level and the other gains
half. **A law was cited and two hand-picked numbers were used instead**, and
because both are constants nothing can notice they disagree with it.

**Branching does not have to be written down, because it is what transport into
an occluded field looks like.** Four mechanisms, all derived, all standard:

1. **A resource field with occlusion.** Tips compete; a branch shades what is
   under it; material goes where the unshaded resource is. This alone produces
   branching — it is what Laplacian growth, viscous fingering, Lichtenberg
   figures and river networks all are.
2. **Transport cost.** Murray's law — minimise pumping plus the cost of
   maintaining the conduit — *derives* the branching ratio. That is `taper`,
   computed rather than tabulated, and it is why the exponent is somewhere
   between the area-preserving 2 and the flow-optimal 3 rather than being
   whichever of 0.62 or 0.72 somebody typed.
3. **The mechanical constraint**, which the engine already has in full: the
   fully-stressed design pass already sizes every member for the load it
   actually takes, and already re-proportions against a load envelope.
4. **Lateral inhibition** for spacing, which is what `twist` and `spread`
   currently stand in for.

**Two ingredients are missing, and one of them is D3 again.** The engine has (3)
outright and has the resource field for growth *rate* but not for growth
*direction*. It needs **occlusion** — a part shading the parts behind it, which
is the adjacency relation applied inside a structure — and **transport cost**
along the structure, which nothing models. That is the whole gap.

**What the genome becomes, and this is the part that answers the question as
asked.** Not shape. DNA does not encode branch angles; it encodes proteins and
thresholds, and shape falls out of those meeting a particular patch of ground. So
the genome becomes physiological constants: transport efficiency, the material,
which resource is limiting, shade tolerance, the allocation between growing and
defending. Shape is then an *outcome* of those constants meeting a light field,
in the same sense that it is in a real tree.

**The consequence that makes it worth doing, and it is falsifiable.** The same
genome grown in a forest comes out tall and thin; grown in the open it comes out
short and spreading. That is what real trees do, and it is **impossible today** —
`taper` and `splits` are constants and `render` never sees the environment, so
the only way to get two shapes is two genomes or two species. If the derived
version cannot produce that difference without changing the genome, it did not
derive anything.

And the same law is the branching in river deltas, lightning, veins, lungs,
cracks and street networks. This does not delete `render_branching`; it deletes
the *category* that `render_branching` was the first member of, which is the
"no special cases" axiom collecting a large debt.

**Derive the rate law per species; replay a shared event sequence per
individual.** This is the third axiom applied to morphogenesis, and it dissolves
most of what follows.

An earlier draft said the *outcome* was derived once per genome over a sampled
space of conditions, and that each individual then looked its own conditions up.
Phase 0 falsified that: growth is not Markovian in the integrated conditions, and
ordering is worth tens of percent (§6). A surface indexed by "how much light did
it get" cannot tell a tree shaded young from one shaded old.

So what is derived once per genome is the **rate law** — how this species answers
its conditions at its current size — and what an individual replays is the
**ordered event sequence of its region**, which §5.10 already stores once and
shares. An oak and a birch are two genomes and therefore two rate laws: same
physics, different physiology, different tree. The expensive derivation still
happens once per species, never per tree and never per frame.

Note that this is what axiom three's second clause was already asking for. A
rate law replayed against a live sequence *is* a function of its conditions; an
outcome surface over an integral is the frozen outcome the axiom forbids. The
axiom ruled out the first draft before the probe did.

Note what makes this axiom-compliant rather than a table with better manners.
Axiom three's operative clause is "a tabulated constant *that was never derived*
is the thing to avoid" — so the objection is to provenance, not to storage.
`taper = 0.62` is forbidden because nothing produced it. A surface computed from
Murray's law and light competition is exactly what the axiom asks for, even
though both end up as stored numbers.

It is also the third use of one pattern: D7 caches a gait per
`(body plan, mass, gravity, medium)` and a grasp per `(manipulator, object
shape)`, and this caches a morphology response per genome. Three independent
arrivals at the same shape is a good sign it is the right one.

**Three costs, of which the first two are now answered.**

**Answered — it is iterative.** Growing into an occluded field is not one
`render` call, and the design's single biggest win is that "growth runs on the
aggregate, so a forest grows without any of its trees existing". A million trees
cannot each run a light-competition simulation, and under the sequence-replay
form they do not: the light competition is what derives the *species'* rate law,
once, and an individual only replays its region's events through it.

That replay is `O(events)` per individual rather than the `O(1)` the outcome
surface promised, so it was measured rather than waved at. A 200-event life costs
**15 µs**: ten thousand materialised trees is 0.15 s, paid once when they are
materialised. A million trees would be 15 s — and is never paid, because a
million trees are never materialised at once. The fourth axiom is what makes the
difference between those two numbers, which is the same argument the rest of the
engine runs on.

**Answered — regenerability.** The worry was that shape would depend on the
environment a thing *grew in*, which is a history rather than a state, so a node
could no longer throw its detail away and rebuild it bit-identically. The
resolution is better than storing a summary of that history: **the environment
does not need storing, because it re-derives.** In a deterministic world the
conditions at a place are a pure function of that place and that time — the
terrain, the latitude, the climate all descend from the world seed. The same node
always had the same weather. So shape stays pure in `(genome, place, age)` and
the founding invariant is untouched.

The qualifier is the one that was already stated: *without significant triggering
factors*. A bushfire is a perturbation, and a perturbation is a deviation, which
§5 already handles as an event that either decays or is promoted. So a structure
is `derived_baseline(genome, place, age) + events` — which is exactly the
existing `structure = program(genome, age, events)` with `place` added and
`program` replaced by something that was derived rather than typed.

**The remaining risk, and it is now the only real one: is growth Markovian in
its conditions?** A response surface tabulates shape against *conditions*. If
shape instead depends on their *ordering* — a drought at age ten making a
different tree from a drought at age fifty — then the input is a history rather
than a point, and it does not tabulate at all. Real trees certainly record their
history, but mostly *internally*, in rings and reaction wood and scars, rather
than in gross form; height, spread and taper are plausibly driven by integrals.
Plausibly is not measured, and this one decides whether the cheap version exists.

Dimensionality is the second-order version of the same worry. Six conditions —
light, water, temperature, crowding, wind, soil — at five samples an axis is
about 15,600 growth runs per species, which is fine once and offline, and grows
badly if the list gets longer. Which conditions actually move the shape is worth
measuring before committing to a surface over all of them.

**Bounded: it does not apply to built things.** A wall is not grown into a field;
it is placed by an intention. D11's supplied-versus-derived split is exactly the
right boundary and it is not a species boundary — it is whether something meant
it. Coursed masonry stays a habit. A street grid is interestingly *both*, since
real street networks do follow transport optimisation, and the split is per
structure rather than per kind.

**The honesty test.** Grow one genome in three light fields and get three shapes
a botanist would call the same species in three situations. Grow two genomes in
one field and get two species. If the forest-versus-open difference needs a
genome change, nothing derived and the constants merely moved.

---

## 2A. Issue 1 — a thing has no shape

Everything in §2 was written before anybody asked what a solid *is*, and the
answer turns out to be: nothing. This section is the finding, and D13 to D16 are
what follows from it. It reorders §7.

**The engine has no representation for the shape of a solid, at any scale.**
Checked rather than assumed — `mesh`, `triangle`, `facet`, `vertex` and
`boundary` appear nowhere in `src/` except in prose describing what is being
*avoided*. What exists is:

| thing | its entire geometry |
|---|---|
| `Body` | a point and a radius — a sphere |
| `Matter` | `radius`. One scalar, for a whole node |
| a structural member | a segment with a thickness |
| everything else | nothing |

The member list is a *structural analysis* artefact: it exists so the stress
solver knows where bending peaks. Collision was improvised out of it because the
alternative — a cloud of balls — is worse. Neither was ever the boundary of
anything. Even the renderer has no mesh; it rasterises each member as a tube by
distance-to-segment, which is why "what is seen and what is solid are different
objects" has been a live backlog entry.

**Three consequences, each measured.**

1. **Only a built thing collides.** `surface_of` reads `topology.material` or
   `morphology.material()` and returns `None` for everything else, so a rock, a
   boulder and a ball of wood have no surface. This is a *provenance test
   standing in for a state measurement*, and §3.3 already made the same call
   correctly one layer down: `structural_mask` asks what a node's joints
   measure, not what generated it.

2. **The recorded fix does not work.** `BACKLOG.md` said Young's modulus falls
   out exactly from `E = rho c^2` because `Matter::sound_speed()` exists. It is
   the *gas* formula capped by velocity dispersion, not an elastic wave speed,
   and `density()` is bulk while a surface is a property of the material at the
   point of contact — a hollow box is mostly air. Measured against green wood's
   600 kg/m^3 and 1.0x10^10 Pa:

   ```text
                       density()              E = rho c^2
     box node      5.31e1   11.3x low      1.73e8   57.7x low
     ball node     3.73e1   16.1x low      1.22e8   82.1x low
   ```

   So none of the three numbers a `Surface` needs is derivable from a node's own
   `Matter`. Density and stiffness are not missing laws; they are being asked of
   the wrong object.

3. **Shape is derived without being stored.** `Node::collision_shape` rebuilds a
   proxy from the member list every frame and persists nothing — a derivation
   with no shortcut, which is the half of axiom three that saves nothing.

**And a node has no boundary, so three separate questions have no answer.** When
does detail get generated? When does a node change parent? Which parent does it
move to? A node carries one geometric number and it answers none of them.

**Two defects surfaced by the same investigation**, both cheap and both making
the rigid-body story untrue:

- `motion.spin_rate` is derived from `matter.spin` only at node construction —
  two sites, both creation paths — and never again. A collision adds angular
  momentum and the node never turns.
- `collision_shape` translates to where a node is and never rotates by
  `motion.orientation`, so a spinning box's walls stay put.

---

### D13 — A thing has a shape, and it is measured rather than inherited

**A node's boundary is derived from the arrangement of its matter, stored, and
invalidated when that arrangement changes.** It is not derived from what
generated the node, and a node does not need a `Program` to have one.

The discriminator is **solidity, measured** — does this arrangement hold
together — and not provenance. **D17 specifies it**: a node carrying its own
mixture can read a solid mass fraction from phase against melting point, so the
discriminator is a reading rather than a law still to be written. **D18
specifies what a surface is**: a union of solid convex primitives, emitted by
whatever generated the thing. That is the same move §3.3 made for dispatch, and
the disagreement between the two layers is what made a wooden ball uncollidable
while a wooden wall was not.

**This is a decision about solids, and only about solids.** A boundary can be
derived once and stored because a solid's shape is a property *of the solid*. A
liquid's surface is not: it is a property of its container and the field it is
in, so tilting a cup changes the water's surface while changing nothing about
the water — same mass, same temperature, same mixture. It cannot be derived once
and kept; it has to be solved whenever anything moves.

So a liquid's interface is **Water's**, and a different mechanism — §7's Phase 5
opens with it, "a free surface, so a node holds an interface and not only phase
fractions". D13 does not cover it and must not be read as though it does. The
worked case is a cup of water: the ceramic has a boundary under D13, the water
in it has phase fractions and no geometry at all until Phase 5, and the cavity
is simply where no primitive is.

A cloud of gas has no boundary for the same reason it has no shape, which is the
honest answer rather than a special case for unstructured matter.

**The surface carries material per region, not per node.** `Topology` holds one
material for a whole structure, and a house is stone walls, a wooden door and
glass windows. Material attaches to parts of the surface. Contact then reads the
material *at the point of impact*, which is also what damage and the renderer
need.

**It is stored.** Derived once, kept, regenerated when `epoch` moves. This is
axiom three read literally — "deriving *once* and storing the result" — applied
to shape, which is the one place the engine never applied it. An undisturbed
tree computes its boundary once and reuses it for a thousand frames; a felled
one recomputes because its arrangement changed.

**What survives from the interim work.** The GJK distance query and the
sphere-set hull in `src/shape.rs` are the narrow phase either way, and the
measurement that motivated them stands: every structural member now presents its
capsule rather than a midpoint bead — Tower 248/248, Tree 3400/3400, Wall
704/704, Settlement 256/256. What is replaced is the per-frame rebuild and the
assumption that a shape comes from a member list.

---

### D14 — Strength is theoretical strength cut by one flaw size

**Decided: Griffith.** `strength = sqrt(2 E gamma / (pi a))`, where `gamma` is
surface energy and `a` is a characteristic flaw size in metres.

The problem this solves is not which formula to use. Theoretical strength is
about `E/10` — how far atomic bonds stretch before letting go is a roughly fixed
fraction of how stiff they are — and **real materials are one to three orders
weaker**, because they fail at defects rather than everywhere at once. A crack
tip concentrates stress; a dislocation lets one plane slide past another in
sequence. The engine models chemistry in depth and models defects not at all.

So: **strength is not a property of what a thing is made of. It is a property of
how well it was made.** Chemistry cannot answer it and history can.

Three candidates were considered and two rejected:

- **Cohesive energy density alone** is fully derived and needs no table, and
  makes everything 10 to 1000 times too strong. A wooden box as strong as a
  flawless wood crystal never breaks when it should. Honest as an upper bound,
  useless as a value.
- **Keeping `Material`'s tabulated `rupture`** and auditing it as the exception
  is cheapest and leaves a table of eight arbitrary stresses that nothing
  derived.
- **Griffith** leaves exactly one stored number, and it is a *length with
  physical meaning* rather than a stress somebody chose. `gamma` derives from
  cohesive energy, `E` derives from the material.

**Why this fits here specifically.** Flaw size is set by how a thing was made —
a tree grown in wind carries different defects from one grown sheltered, a
forged bar differs from a cast one — and this engine *records how things were
made*. The growth model and D9's build log are where that history already lives,
so `a` starts as one number per material with a real route to being derived from
an object's own history. A tabulated rupture stress has no such route; it can
only ever be looked up. That is the difference between a shortcut and a table,
and axiom three permits the first.

**It pays for itself immediately.** Strength becomes *size-dependent*: a thin
fibre is genuinely stronger than a thick bar of the same material, because a
small piece cannot contain a large flaw. That is real, measurable, currently
inexpressible, and free — every member already carries a radius.

#### Where `a` comes from, and why it is not eight stored numbers

An earlier draft proposed calibrating `a` per material against the `rupture`
values already tabulated. **That is rejected**, and the reason is worth keeping:
it would have replaced a table of eight stresses with a table of eight lengths.
A number reverse-engineered from the table it replaces is a frozen outcome that
nothing derived, which is precisely what axiom three forbids — and worse, no
regional event could move it.

**`a` is derived from the conditions the material formed under, by a rule
derived once per material.** That is the axiom's own second clause: a shortcut
may hold a *rule* rather than a constant, derived once for the kind and run for
each individual of it.

The rule is classical nucleation theory, and it needs nothing new. A solid's
flaw scale follows its **grain** scale, and grain size is set by the competition
between how fast nuclei appear and how fast they grow while the material is
forming:

- **Nucleation rate** depends on the undercooling below the melting point and on
  the surface energy `gamma`. `chem::analyse` already computes a melting point
  per substance, and `gamma` is the same one Griffith needs, from cohesive
  energy over the area per atom that `number_density` gives.
- **Growth rate** depends on how fast material was laid down or heat was taken
  away — a *rate*, carried by the process that formed the thing.

So the stored thing per material is the rule; the value is per object, from its
own formation conditions. **A regional event moves it**, which is the clause that
matters: material quenched fast has fine grains, slowly cooled has coarse ones,
and a tree that laid down a drought year's ring did so under different conditions
from the ring above it.

This is also what the old table was secretly encoding. Cast iron against forged,
green wood against dry timber, annealed against work-hardened — those pairs are
the *same substance* at different formation histories, and a per-species stress
could only ever record the difference as two species.

**Where the conditions come from.** For anything grown or built, the growth model
and D9's build log already carry a deposition rate and a temperature. For matter
that was sampled rather than made — a rock that simply exists in a scenario —
the sampler draws formation conditions from the equilibrium the node is in, on
the same maximum-entropy grounds it draws everything else, so nothing is
authored and nothing is looked up.

**What this deliberately does not model**, because the engine has no
representation for it: work hardening, inclusions, and manufacturing defects.
Dislocations both weaken a material (they start cracks) and strengthen it (they
pin each other), and only the first is captured here. A grain is also not the
same as the worst flaw, so this is a scale rather than a precise length.

**The honest test, and it is not calibration.** The derivation must reproduce the
*ordering* and the *order of magnitude* of the eight materials the table
currently holds — steel above masonry above green wood — without ever being shown
their `rupture` values. Reproducing the numbers exactly would mean it had been
fitted to them. `rupture` is then deleted rather than kept as a reference.

---

### D15 — Joining and breaking are one scale transform on structure

**A composite thing is one node with a recipe, not a pile of promoted nodes.**

§5.7 already decided that an edit list and a field delta are "the fine and
coarse ends of one scale transform" — `summarise` and `sample` applied to
deviations instead of bodies. D15 is that same transform applied to *structure*
rather than to damage, which §5.7 did not reach.

A composite sits in one of three states, and the engine already has the verbs:

| state | what exists | when |
|---|---|---|
| **described** | one node, a recipe: "box, six walls, oak" | at rest, which is nearly always |
| **materialised** | its walls as *bodies* inside that one node | something needs to interact |
| **promoted** | one wall as a node of its own | something happened to *that wall* |

**Half of this already works and is worth not rebuilding.** `coarsen` takes a
node's bodies, summarises them, and never touches `morphology`; `refine`
regenerates the members from it. A generated tree genuinely is ~100 bytes at
rest. What is missing is that **coarsening collapses to *matter*, not to
*description***: `summarise` turns a promoted part into mass, momentum and
composition, which is exactly right for a cloud of gas and throws away the thing
that made a door a door. So a changed part can only be kept by storing its raw
bodies.

**Therefore joining is an act, not a structure.** Weld, glue and grown-together
are not three features and not a permanent inter-node bond: they are the forward
direction of this transform, differing only in what the join is made of and
therefore in its strength under D14. Two beams welded become **one node with one
recipe**; break it and the recipe samples back out into pieces, one of which
becomes a node again.

**The cost this is really about.** A `Node` is 576 bytes before its topology, its
clock, its scheduler entry and its slot in the neighbourhood index.

| | as promoted nodes | as one node and a recipe |
|---|---|---|
| a house of ~50 parts | ~29 KB, 50 scheduler entries | under 1 KB, one entry |
| a town of 500 houses | **25,000 nodes** | **500 nodes** |

§5A.5 measures 10^4 live nodes at 18.7% of a frame for chemistry alone. A town
is affordable in one representation and not in the other, so this is not
tidiness.

**Promotion is for *detached* parts, and that is a constraint rather than an
oversight.** A wall knocked off a box becomes a node; a door being leaned on
stays a body in the house's list. The reason is structural: a part promoted
while still attached puts the load path across a node boundary, and
`solvers::structure` takes one node's body list and cannot see across one.
`BACKLOG.md` calls that gap — "Structures cannot span promoted children" — "the
one item in the review that is a genuine architectural gap rather than unwritten
code", and its fix is D5's substructuring, which stays in **Bodies**. Writing the
constraint down here is cheap; discovering it in Phase 2 with a door half
promoted is not.

**And D15 governs *ordered* contents only, which is worth saying because the
mistake is a natural one.** Pouring water out of a cup looks like a piece of a
thing leaving it, and it is not this mechanism. A part under D15 is something
the recipe describes, held by a join, which **detaches** as a piece; water has no
parts to detach and leaves by flowing. The line is §3.3's own, already drawn and
already load-bearing: ordered contents are D15's, disordered ones are transport's
— Phase 5's multi-resolution transport, where mass crossing a scale boundary is
`sample` and `summarise` doing what they already do. Nobody should promote a
splash.

**Deliberately unresolved.** Things attached but independently meaningful — a
crate roped to a cart, an axle, a hinge between two separately owned objects —
may need a runtime relationship rather than absorption. Where the line falls
between "join and absorb" and "attach and keep separate" is not decided here,
and the first articulated thing is what should decide it.

---

### D16 — A boundary crossing is the event

One mechanism answers the three questions D13 observed have no answer:

| crossing | what happens |
|---|---|
| **inward** | generate the detail about to be interacted with |
| **outward** | re-home to the node above |
| **into a sibling** | re-home sideways; the parent arbitrates |

D6 already says "walking off the edge of a patch is a `reparent`, triggered by
leaving the patch's volume. **That trigger does not exist**". D16 is that
trigger, generalised — and the same "have my contents outgrown me" measurement
drives **node splitting**, which Phase 1 built the measurement for and connected
to nothing.

**The parent arbitrates but is not necessarily the destination**, and that
distinction is what keeps this one mechanism rather than two. A creature walking
from forest to desert lands inside a sibling and should never become a direct
child of the planet — it would be rekeyed twice, and for one frame its
neighbours would be *other regions* rather than the ground under its feet. A
rocket climbing out of the forest lands inside no sibling and genuinely belongs
to the planet. The rule is "re-home to whatever now contains you"; the parent's
adjacency index, which holds its bodies *and its promoted children in one
index*, is what answers it.

**Measured, on the case that shows why this is not optional.** At escape
velocity a rocket leaves a 1 km forest node in under a tenth of a second, and
nothing noticed: `reparent` was only ever called from `Interaction::Rehome`,
and there was no escape check anywhere in `src/`. (Phase 3 built one; the
rocket is now re-homed at t = 0.150 s and reaches the star at the planet's Hill
radius.) Gravity survives — it walks the
whole ancestry and applies the shell theorem per step, which is a genuinely good
piece of design — but the spatial index clamps far-away occupants into corner
cells, so the rocket quietly stops being able to collide with or exchange heat
with anything.

**Sideways handoff needs regions that share borders**, and spheres do not tile a
surface: two adjacent regions as spheres either overlap or leave a gap, so there
is no edge to walk off. That is why sideways lands in Ground and outward does
not.

---

### D17 — A node's mixture is part of its matter

**Decided: `Mixture` moves onto `Matter`, and `sample` and `summarise` carry it
like every other conserved quantity.**

D13 says material is measured and D14 needs a cohesive energy, and both assume
something that is not true of most nodes: that the engine can say what a node is
made of. Checked — it cannot. `Registry::intern` takes an **`Arrangement`**,
actual atoms and bonds, and `analyse` works only from one. A `Composition` is
eight mass fractions of coarse element buckets. **There is no path between
them**, and there is no honest way to build one: wood and coal have nearly the
same composition, and no amount of carbon-hydrogen-oxygen arithmetic yields
"oak".

**So this is not a missing derivation. `Composition` is the wrong resolution to
carry substance identity, and `Mixture` is the right one — it is simply kept in
a side table for a privileged few nodes.**

That reframing is what makes this axiom-consistent rather than a lookup. *Which
substance something is* **is state**. Put it on `Matter` and nothing is told
anything: `summarise` blends mixtures when detail collapses, `sample`
distributes them when it regenerates, and the answer travels down from wherever
the matter came from by the same transform that carries mass and energy.
`SubstanceId::UNSPECIATED` stays a real answer rather than a failure — matter at
ten million kelvin genuinely has no molecular identity, which is what the
variant already means.

**This settles solidity, which D13 named and did not specify.** Once a node
carries a mixture, phase is already a law the engine has — derived from
temperature against a melting point `chem::analyse` computes — and
`Mixture::in_phase(Phase::Solid)` is the solid mass fraction. D13's "measured
solidity" stops being an unspecified law and becomes a reading.

**What was rejected.**

- *Give every node a `Mixture` at creation.* Solves reachability and says
  nothing about *which* mixture a sampled node gets, so it moves the question
  down one level rather than answering it.
- *Derive an `Arrangement` from composition, temperature and pressure.* Real
  chemistry, and the engine has `arrange` and `react` — but mineralogy from bulk
  composition is **non-unique**: the same composition is basalt or granite
  depending on cooling history. The answer is historical, which is the same
  shape as D14's flaw size and the same reason neither can come from chemistry
  alone.
- *Carry the material on whatever placed the matter.* This is D17 with the
  framing that makes it look like being told. It is not told; it is state under
  a transform.

**Cost, from §5A.5's own measurements.** `Mixture` is 136 bytes against `Node`'s
576, about +24%. At 10^5 described nodes that is 13.6 MB against 71 MB. `react`
runs at 0.069 µs per node for one substance and 0.934 µs for eight — 1.4% to
18.7% of a frame at 10^4 nodes — so it should be gated on a mixture that is
actually non-trivial rather than run over `UNSPECIATED`.

**Two consequences to handle rather than discover.** The wire format changes, so
`FORMAT_VERSION` moves and the append-only rule applies. And a side table keyed
by `EntityId` goes away: `mixtures` survived `reparent` *because* it was keyed
by name, and matter that carries its own mixture does not need that protection —
which removes one of the side tables `BACKLOG.md` complains `World` has
accumulated, rather than adding one.

**Flag:** `MIXTURE_SLOTS` is 8, and the backlog entry saying the play space needs
more becomes load-bearing the moment every node has one.

**D17 cannot ship before `binding_energy` is split, and it is D17 that makes
that urgent.** The sampler inflates anything whose
`internal_energy + binding_energy` is negative by up to `1.5^32 = 4.3x10^5`,
because its relaxation loop expands a configuration to release binding that only
*gravity* releases. Measured: a granite block's contents sample 4.396x10^5 radii
outside the node they are inside, against 3.1 for a spiral galaxy. The backlog
entry says the blast radius today is three scenarios and that "tomorrow it is
everything… every solid and every liquid with a real cohesive energy" — and D17
is what makes tomorrow arrive, because giving every node a mixture is exactly
what gives every solid a real cohesive energy.

Of that entry's three options, take the one it calls most honest: **split
`binding_energy` into a gravitational term and a non-gravitational one**, so the
loop can tell which part expansion actually releases. It was rejected before for
touching the conserved set and the wire format — and D17 moves `FORMAT_VERSION`
anyway, so doing both in one migration costs one and not two. The cheaper option,
checking `phi` before relaxing, leaves the loop still wrong about what it is
doing for thirty-two iterations.

Phase 2's own done-when depends on this: the rock that bounces off a boulder is
the granite block.

---

### D18 — A surface is a union of solid convex primitives

**Decided: a solid presents its boundary as a set of convex primitives, each one
carrying its own material, emitted by the thing that generated it.**

**A primitive is always a filled solid. Never a shell, never hollow.** This is
the rule the rest of the decision rests on, so it is stated first and without
qualification. A hollow wooden box is **not one primitive**; it is six solid
slabs generated together. A void is not represented at all — it is simply where
no primitive is.

That rule is what makes the whole approach unambiguous, and it is the general
statement of a failure already measured: one convex hull over a box *encloses
its own cavity*, so anything inside reads as deeply interpenetrating on every
frame. A shape language that can express "hollow" invites exactly that mistake;
one that cannot, cannot.

**The generator emits the pieces. Nothing infers a decomposition.** This is the
part that makes convex decomposition — normally the hard, unsolved half of this
problem — not arise at all. Inferring convex pieces from arbitrary geometry is
difficult; a generator never infers, because it *knows*. A wall with a doorway
emits four boxes around the opening, because the recipe is what put the opening
there. A tree emits capsules. A rock emits hulls over its sampled bodies. The
thing that knows the shape states it.

**Material attaches per primitive**, which is D13's multi-material requirement
satisfied directly: a house is stone walls, an oak door and glass panes, and
contact reads the material of the piece it actually struck.

**And it must reconcile with the node's mixture, which is an invariant rather
than a convention.** D17 puts a mixture on `Matter` — what the node is made of
in bulk — and D18 puts a material on each surface primitive. Nothing in either
decision alone stops those disagreeing, and a node whose mixture is all water by
mass while its primitives present steel would be *telling* a contact something
its own bulk contradicts. That is the second axiom failing by way of having two
answers to one question, which is exactly the shape §2A found in `surface_of`.

So: **a node's surface materials are a partition of its solid pools.** A cup
that is 60% ceramic may present ceramic surfaces and may not present steel ones,
and the mass carried by its ceramic primitives reconciles against its ceramic
pool. This wants asserting rather than documenting — it is a conservation
statement about material, in the same family as `summarise(sample(m)) == m`, and
it is cheap to check at bake time and unpleasant to retrofit once both
representations exist and have drifted.

**The narrow phase is already built.** Convex against convex is GJK, which
landed with the interim shape work and is tested against distances that can be
written down without running the engine — point-to-segment, face-to-face, the
parallel axis theorem, and bit-exact symmetry from either side.

**What was rejected.**

- *A baked triangle mesh.* Storage grows with visual complexity, and D15's whole
  argument is that a house is hundreds of bytes: a few thousand triangles is
  tens of KB, and "a town is 500 nodes rather than 25,000" stops being true. It
  also does nothing for terrain.
- *A CSG tree with subtraction.* Expressive and attractive — "a stone box minus a
  door-shaped hole" — but it needs a second narrow phase, sphere-tracing rather
  than GJK, iterative where GJK is exact. And the solid-primitive rule removes
  the need: a generator that knows where the door goes emits the pieces around
  it instead of subtracting one.

**This is a shape vocabulary, not a species table, and the distinction is worth
stating because D11 exists.** `Box` is not a kind of thing in the world; it is a
geometric primitive, in the same way `Mechanism`'s `FlowDrag` and `ThermalField`
are a load vocabulary rather than named weather. The test is whether a new
*scenario* forces a new variant, and it does not — a cathedral and a crate are
both boxes.

**Terrain joins this later as another primitive kind**, a field query rather than
an analytic solid, in Phase 4. It is deliberately a kind within one vocabulary
and not a parallel system, because the alternative is the N-squared narrow phase
`BACKLOG.md` warned about.

---

### D19 — A change is an edit to the recipe, not a pile of stored bodies

**Decided: a node whose change its recipe can express collapses to recipe plus
edits. Only a change the recipe cannot express falls back to stored bodies.**

D15 says a composite is one node with a recipe and that a part collapses back
into the recipe once it stops being disturbed. The storage path contradicts it.
`pin` marks a node as holding detail nothing can regenerate, and `coarsen` on a
pinned node **persists its raw body list**. So a box that lost a wall becomes a
stored body list rather than a recipe describing five walls and a break, and
Phase 2's done-when — "returns to ~100 bytes when nobody is watching" — cannot be
met.

**The representation already exists and is already argued.** §5.7 decided that an
edit list and a field delta are the fine and coarse ends of one scale transform,
`summarise` and `sample` applied to deviations. It was scheduled in **Making**,
because that is where damage accumulates. **Its structure end moves to Phase 2**,
because D15 cannot work without it; its field end — a hundred bullet holes
summarising into pocking — stays in Making, where it belongs.

**Pinning stops being a boolean.** Today it means one thing and is used for two:

| the change | today | under D19 |
|---|---|---|
| the recipe can express it | pinned, raw bodies stored | **recipe + edit**, still collapsible |
| the recipe cannot | pinned, raw bodies stored | pinned, unchanged |

And the ancestry walk marks ancestors as *containing an edit* rather than
*holding non-derivable detail*, which is both true and materially different:
`pin` is one-way and walks to the root, and the scheduler refuses to coarsen a
pinned node at all, so **felling one tree currently makes a whole planet
permanently un-coarsenable**. An ancestor that merely contains an edit can still
collapse, because its recipe plus its descendants' edits is all it needs.

**What this does not change.** A change that genuinely cannot be described — a
node shattered into fragments whose arrangement no recipe generates — still pins
and still stores bodies. That path is correct and stays. D19 narrows when it is
reached, rather than removing it.

---

## 3. The tiers under these decisions

The ladder is the part of the architecture most likely to be assumed changed by
all of the above, so this says explicitly what happens to it. Short version:
**the ladder does not move, the play space occupies barely any of it, and one
clock exposes a boundary inside `Continuum` that observer-following pace was
hiding.**

### 3.1 The ladder does not move

Seven tiers, same boundaries, same meaning: a tier is a physics regime, not a
tree level, and `Tier::containing(metres)` still derives it from size. Nothing
in D1–D10 argues for a new tier, a moved boundary, or a different solver
assignment. A regime is a fact about physics and the decisions above are facts
about a game.

### 3.2 The play space is one tier and a bit

`Continuum` runs from 10⁻⁸ m to 10⁴ m — twelve orders of magnitude — and it
contains a grain of sand, a person, a wolf, a tree, a building, a settlement and
a ten-kilometre terrain patch. Above it, the bottom of `Planetary` (10⁴ to 10⁹ m)
holds the planet itself and a very large ship.

So **essentially the whole game is one tier**, and almost every level-of-detail
step in gameplay is a refinement *within* `Continuum` rather than a tier change.
That is exactly what `units.rs` says tiers are for — "many refinements happen
within one tier" — and it is good news: the game does not lean on the part of
the architecture that spans thirty-eight orders of magnitude. It leans on the
part that refines within one.

### 3.3 Dispatch must read state, not only size

`solvers::for_tier(Continuum)` is `Hydro`. A building, a wolf and a boulder are
all `Continuum`, and none of them is a fluid.

Measured, since this section asserted it without a number: SPH reads `Matter`
through a gas-plus-radiation equation of state, and asked about condensed matter
it answers with pressures nothing can hold — 1.0x10^8 Pa for a six-metre box of
timber, 1.7x10^9 Pa for a bucket of water, against green wood's tensile strength
of 4.5x10^7 Pa. A solid handed to that solver bursts from its own equation of
state before anything else happens to it. (The water figure is the same defect
Phase 3's "liquid equation of state" names; the timber one is this section's.)

They escape SPH today, but implicitly: ordered matter enters through `shake` and
`damage`, which require `morphology` and `topology` and never consult
`for_tier`, while disordered matter enters through `advance_node`, which
consults nothing else. Dispatch is already state-dependent — it is just split
across two entry points that no single node can straddle.

The play space is made of nodes that must straddle them. A room with furniture
and air in it. A ship with a hull and an atmosphere. A creature standing in
water. So the two paths become one: **the tier says which regime the disordered
contents are in, and the node's own state says which contents are ordered**, in
one node, in one pass. This is not a new tier and not a new solver; it is
"measure, never be told" applied to solver selection, made explicit instead of
emergent.

*Built.* `Node::structural_mask` answers which contents are ordered, from the
topology's joint radii rather than from `SampleReport::structural_parts` — the
report is a diagnostic of the last materialisation and is deliberately not
persisted, so reading it would have made dispatch change across a save.
`advance_node` then hands the tier solver the disordered contents only, and
leaves the members where they are, which is what a standing structure does.

What moves the members is still the structural path: `damage` asks whether a
structure stands up under a load and `shake` asks what it does while the load is
on it, and both are driven by a caller with mechanisms in hand. **Putting those
on the frame loop is a scheduling question and is not done** — `step_frame`
drives neither today.

Measured before the fix, on a forty-year-old tree standing on a planet and
advanced for one twentieth of a second: its members reached 1.9×10⁸ m/s — 64% of
the speed of light — and travelled 9.6×10⁶ m, in a tree 6.3 m across.

One thing had to come with it, or "steps both correctly" is not true of the
other half. **`hydro` had a `courant_dt` and nothing called it.** The loose
contents of that same tree wanted a step of 1.7×10⁻⁵ s and the frame asked for
0.05 — three thousand times over — so they left at 4×10⁷ m/s. It now substeps
exactly as molecular dynamics already did three lines away, covering the span it
can integrate stably and reporting the shortfall in `dt_used` so it becomes
lateness the scheduler can see.

That leaves one thing it does *not* fix, measured and in `BACKLOG.md`: those
parcels are still born fast. A grown tree's `internal_energy` is 231× its
thermal energy — growth adds heat that nothing sheds, because `evolve_matter`
reads `temperature` and growth does not move it — and the sampler faithfully
turns that into 14 km/s. Dispatch keeps the members out of it and substepping
stops the parcels being accelerated further; neither changes the speed they
start at.

### 3.4 One clock puts a resolution floor inside `Continuum`

This is the consequence of D1 that the first draft of this document missed, and
it is the most important thing in this section.

`node_dt` is `min(tier.dt(), dynamical_time/50, 0.25 · h/c_signal)` with
`h = radius / parts^(1/3)`. At one second per second and twenty updates per
second a frame covers 50 ms of world time, and `MAX_SUBSTEPS` is 256. Measured
by drilling the galaxy scenario from root to a half-millimetre node and reading
`node_dt` at every step:

```text
tier             radius        parts    node_dt (s)   substeps
galactic       4.629e20        20000       3.156e12        0.0
planetary       3.305e4         4000       1.429e-2        3.5
continuum       1.041e3         4000       4.785e-4      104.5
continuum       3.279e1         8000       1.104e-5     4529.4   <- ensemble
continuum      8.198e-1         8000       2.675e-7   186917.8   <- ensemble
continuum      5.124e-4         8000      1.727e-10 289551456.3  <- ensemble
```

**The trajectory path runs out inside `Continuum`.** Everything coarser is free —
the sky costs nothing, because a megayear-step regime crossing 50 ms is a coast.
`Planetary` is comfortable at a few substeps. And then within one tier the
requirement climbs through six orders of magnitude and falls off the end.

Where exactly it falls off depends on the material, not on the tier. Rearranging
the same expression, the finest a fluid can be resolved and still be *followed*
is `h ≥ 4 · frame_span · c_signal / MAX_SUBSTEPS`, which at a 50 ms frame is
`c_signal / 1280`:

| medium | signal speed | finest followed |
|---|---|---|
| air | 340 m/s | 0.27 m |
| water | 1500 m/s | 1.2 m |
| rock | 5000 m/s | 3.9 m |

The measured table above crosses over at a much coarser radius than the air row
suggests, because the galaxy scenario's `Continuum` gas is hot and its signal
speed is tens of km/s. Both say the same thing; the crossing point moves with
the material.

**Under observer-following pace none of this was visible**, because zooming in
slowed the clock until the substeps fit. Fixing the clock is what surfaces it.
That is not an argument against D1 — it is D1 doing what it was chosen to do,
which is to make the cost land somewhere honest instead of in a silently slower
world.

### 3.5 Solids escape the floor, and that is most of the game

`dynamics.rs` integrates structures with trapezoidal Newmark-beta, whose own
module doc says it "removes the stability limit entirely". `shake` substeps for
*accuracy* — the structure's own period — not for stability, capped at
`MAX_SHAKE_STEPS = 240`.

So the floor applies to **free fluid only**. Everything a player is, touches,
builds or breaks is ordered matter on the unconditionally-stable path: a
creature resolved to the centimetre, a building to the member, a ship to its
frame, all stepped across a 50 ms frame without a CFL condition anywhere. The
constraint bites on air in a room, water in a lake, smoke, and the blast from an
explosion — bulk flow, where a quarter-metre cell is coarse but not absurd, and
splashes and flames, where it is.

### 3.6 Below `Continuum`, replay is the only access

At 1 s/s a `Molecular` node needs ~5×10¹³ substeps to cross a frame, `Atomic`
~5×10¹⁶, `Nuclear` ~5×10¹⁹. They are always crossed by their ensemble. That was
already true and is not a regression — but with the clock fixed it becomes
permanent, and it has a consequence for what a player can ever see:

**A player cannot watch chemistry happen in real time.** They can watch its
consequences — the mixture changes, a phase changes, something freezes — because
those are `Continuum` facts. If they want to watch the mechanism, they use D1's
hindsight replay, which re-runs a bounded subtree at whatever cadence it likes
precisely because the world clock is not moving.

So the replay facility is not a luxury feature bolted onto the time model. Once
the clock is fixed, **it is the only way the fine tiers are ever directly
observable at all**, and that is the argument for building it rather than the
convenience of scrubbing.

### 3.7 What is decided, and the one thing that is not

Decided: the ladder stands; dispatch reads state as well as size; the resolution
floor is real, is derivable, and the engine should *report* it rather than
silently drop a node to its ensemble — the same discipline `displacement_ratio`
already applies to the small-displacement regime.

*Built.* `World::resolution_floor(c_signal)` is the derivation above, and
`resolution_floor_of(node)` asks it of a node's own contents, since the floor is
a property of the material. `Stats::worst_substeps` reports what the worst node
asked for, **uncapped** and with the `PathKey` that asked — 289 million and 257
are both "capped" and are not the same situation — and `Stats::ensembled` counts
the nodes actually crossed by their ensemble. That last was the silent one:
`unreachable` already counted the nodes that could *not* be dropped, and the
ones that *were* went unrecorded, which is the wrong way round, since falling
behind shows up in lateness anyway and being replaced by a draw from your own
equilibrium shows up in nothing.

**Writing it found that D1 had been built wrong.** The floor came out at 5.3 m
for air against §3.4's stated 0.27 — exactly twenty times coarser — and the
formula was right: the pace had been left at one second *per frame*, which at
twenty updates a second is twenty times real time. §3.4's own arithmetic is the
statement of it ("at one second per second and twenty updates per second a frame
covers 50 ms of world time"), and `World::pace_realtime` now derives the span
from the frame rate. With it corrected the floor reproduces the table exactly:
0.266, 1.172, 3.906 m against 0.27, 1.2, 3.9.

Open, and deliberately not decided here: **whether `Continuum` eventually gets
an unconditionally-stable fluid option**, so that free fluid stops being
CFL-bound the way solids already are not. Three ways to respond to the floor,
in the order they should be tried:

1. **Accept it.** This is D1 working as intended — detail gives way, not the
   clock — and metre-scale bulk air may simply be adequate. Costs nothing.
2. **Reduce the signal speed rather than the timestep.** The beach test (§4.2)
   found this after the list was first written, and it belongs second because it
   is far cheaper than (3) and buys most of what (3) buys. Weakly-compressible
   SPH replaces the physical sound speed with an artificial one about ten times
   the flow speed, chosen so density varies under a percent: for a 2 m/s wave,
   20 m/s instead of 1500, and a scene needing 30,000 substeps needs 80. It is
   an approximation with a known error bound rather than a fudge, and it is the
   standard treatment for exactly the free-surface case the play space is full
   of. It does nothing for a genuinely stiff medium.
3. **Raise `MAX_SUBSTEPS` for the play space.** Available immediately and
   directly buys resolution, but 256 is already a number nothing derives, and a
   larger one spends frame budget on exactly the nodes with the most of it.
   Phase 3 expects to need 512.
4. **Give `Continuum` an implicit integrator.** The principled answer and much
   the largest piece of work.

Try them in that order, and let a measurement decide when to move on. Choosing
(4) now would be the same mistake as assuming corotational elements were needed
in D5 — and note that the beach test already moved the play space past (1),
which is what a good acceptance scenario is for.

---

## 4. The beach test

One scene, checked link by link, because a plan that cannot be falsified by a
concrete question is not a plan:

> An actor is standing on a beach. They carve a 5 cm channel in the sand. Do the
> waves flow through it, in real time?

**As written, no.** Not because of hardware — the particle counts are
comfortable — but because two subsystems the scene needs are absent from the
engine and, worse, absent from every phase below. Recording it here because
finding that out is what the question was worth.

### 4.1 The chain, link by link

| # | What the scene needs | Status |
|---|---|---|
| 1 | A planet with a beach on it | Phase 2 |
| 2 | An actor standing on it, not falling through | Phases 1 and 3 |
| 3 | Sand that can be **carved** and stays carved | **not designed** |
| 4 | An ocean that has a **surface** | **absent** — see the coupling audit |
| 5 | Waves, i.e. free-surface gravity waves with a driver | **absent**, needs 4 |
| 6 | Water followed at ~1 cm at 1 s/s | **blocked on a scheme choice** |
| 7 | Water meeting arbitrary 5 cm sand geometry | **not designed** |
| 8 | Coarse ocean feeding the fine channel | **not designed** |

### 4.2 The timestep, measured

The interesting link is 6, and it is not the one that looked hardest.
`node_dt`'s CFL term is `0.25 · h / c_signal`, so for a 50 ms frame:

```text
water: rho = 1000.0 kg/m^3
  pressure()            = 4.0366e8 Pa
  velocity_dispersion() = 635.3 m/s
  sound_speed()         = 820.2 m/s   <- what node_dt uses
  real water            = 1500 m/s

signal speed                  h (m)      dt (s)   substeps
engine sound_speed()         0.0500   1.524e-5     3280.9  over
engine sound_speed()         0.0100   3.048e-6    16404.7  over
real water 1500              0.0100   1.667e-6    30000.0  over
WCSPH, 10x a 2 m/s wave      0.0500   6.250e-4       80.0  ok
WCSPH, 10x a 2 m/s wave      0.0156   1.950e-4      256.4  over
WCSPH, 10x a 2 m/s wave      0.0100   1.250e-4      400.0  over

particles, 2 m x 2 m x 0.1 m sheet of swash:
  h = 0.0500 m -> 3.200e3
  h = 0.0100 m -> 4.000e5
```

Three things fall out.

**The wall is a scheme choice, not hardware.** 4×10⁵ particles at 1 cm is inside
the 10⁵–10⁷ band `PERFORMANCE.md` projects. What fails is the timestep, and the
timestep is set by the signal speed the solver assumes. Weakly-compressible SPH
— the standard treatment for free-surface flow — replaces the physical sound
speed with an artificial one about ten times the flow speed, chosen so density
varies by under a percent. At a 2 m/s wave that is 20 m/s instead of 1500, and
the same scene goes from 30,000 substeps to 80.

**So the answer is a near miss rather than a fantasy.** With WCSPH, 5 cm cells
fit in 80 substeps; 1.56 cm sits exactly on the 256 cap; 1 cm needs 400. To see
water flow *through* a 5 cm channel you want three to five cells across it, so
~1 cm — which needs `MAX_SUBSTEPS` at 512 and about 4×10⁵ particles in the local
patch. That is a defensible configuration, not a wish.

**There is no condensed-matter equation of state.** `pressure()` returns
4×10⁸ Pa for water at room conditions, because the equation of state is ideal
gas everywhere; `sound_speed()` then comes out at 820 m/s rather than 1500,
capped by `1.3 · velocity_dispersion`. `chem` tracks phase fractions, but
nothing at the `Matter` level knows a liquid is not a gas. For a beach this
matters, and it is a gap the audit did not name.

### 4.3 What this exposes about the plan

The phases as first written delivered solids, creatures, terrain, contact,
construction and sessions, and **fluid at play resolution appeared in none of
them.** That was an omission rather than a deferral — "water behaves like water" is not a garnish on
the stated play space, it is most of a beach, a river, a flooded compartment, a
wake and a rainstorm.

The subsystem, stated once so it can be sequenced rather than rediscovered:

1. **A free surface.** The audit's own row: a node holds one `Mixture` with
   phase fractions, not an interface. No water level, no buoyancy, no sloshing.
   Everything else here waits on it.
2. **A liquid equation of state**, so pressure and sound speed stop being ideal
   gas for condensed matter.
3. **Weakly-compressible or projection-based SPH**, which is §3.7's open
   question with this scene as its trigger.
4. **Boundary conditions against arbitrary geometry**, so water meets a carved
   channel rather than a sphere.
5. **Multi-resolution transport** — particles crossing between a coarse ocean
   and a fine channel. `sample` and `summarise` are exactly the right
   abstraction, conserving across a scale change by construction; they have
   simply never been asked to do it for a flowing fluid crossing a live
   interface each frame.

And one thing that is not fluid at all: **terrain has to be editable.** A carve
is a persisted deviation over a derived base — pinned, because it was touched.
That is the same object as D9's build log seen from the other side, additive
there and subtractive here, so it should be one mechanism and not two.

**Both are now sequenced.** The five fluid pieces are Phase 3, immediately after
ground and before creatures; editable terrain moves into Phase 2 alongside the
surface it edits. The beach test is Phase 3's completion criterion, which is the
point of having written it down.

---

## 5. What the world keeps

The beach test asks whether the channel *fills*. This asks what happens to it
afterwards, and it turns out to be the same question as one of the engine's
founding axioms — asked at a resolution the axiom was not written for.

### 5.1 The binary that should be a rate

"Detail exists where something is happening" is implemented as: most of the tree
is deleted every frame, anything regenerable regenerates bit-identically, and
anything *touched* is pinned and persisted instead. `mixing_time` says it
literally —

```rust
if n.pinned || n.morphology.is_some() || n.topology.is_some() {
    return f64::INFINITY;
}
```

— so a user's fingerprint is exempt from forgetting **outright and forever**. At
the scales the axiom was written for that is right: a tree that lost a branch has
lost it, and a broken thing does not un-break. At play resolution it is wrong,
because it makes a footprint as permanent as a felled trunk. `DESIGN.md` already
flags the mixing time as "a discriminator, not a derivation"; this is where the
discrimination stops being adequate.

**The fix is to make the exemption a decay.** A deviation carries an amplitude,
and the amplitude falls at a rate the physics sets. When it drops below the
resolution anything could observe it at, the deviation is dropped and the node
goes back to being purely regenerable. Forgetting stops being the deletion of a
memory and becomes **the deviation reaching zero**, which is a different and much
better-behaved thing.

### 5.2 Erosion is not a mechanic, it is the deviation's own physics

A footprint fills in because grains move under wind, rain, gravity and traffic.
That rate derives from the material's cohesion, the local flux, and the feature's
own geometry — a sharp narrow notch has a steeper gradient than a broad shallow
dish, drives more flux, and goes faster. Nothing needs a table: wet sand at the
tide line goes in hours, dry sand above it in days, a rut in clay in months, a
scar in granite in millennia, and all four are the same expression with different
material and flux.

It is D7's pattern applied to terrain rather than to gaits: derive the rate once
for a `(material, flux, geometry)` tuple, store it, re-derive when the tuple
changes. A channel that the tide starts reaching erodes at a different rate that
afternoon, and nobody wrote a rule about tides.

**The honesty test for this, when it is built:** can one expression produce the
granite case and the wet-sand case with only material and flux differing? If it
needs a per-material correction, it is a table wearing a derivation's clothes and
it has failed.

### 5.3 Consequence is promotion to baseline, and the criterion is `summarise`

The sharp half of the beach example is that a squiggle should vanish while a
channel that breaks a river through should permanently change the region — and
that even then, the *fine* geometry can still be dropped.

That is not two behaviours. It is one, and the engine's central operation already
expresses it:

> **A deviation is absorbed into the baseline exactly when `summarise` of the
> edited node differs from `summarise` of the unedited node by more than the
> coarse level can represent. Otherwise it decays.**

The squiggle does not change the patch's summarised state, so it decays. The
breakthrough changes where the water goes — drainage, mass distribution, the
patch's own terrain parameters — so it is promoted, and the fine channel geometry
is then **dropped**, because it is no longer a deviation at all. The river running
here is the new derived baseline. Permanent large-scale change, and zero
fine-detail storage.

**Say what "differs" means, because §5.8 turns on it:** the comparison is over
the *conserved set* — energy, momentum, angular momentum, charge, baryon and
lepton number — and then over whatever the coarse level represents beyond it.
Stating it as "drainage and mass distribution" was an example standing in for the
rule, and the example is what lets a reader think a deviation that walked off
with a node's mass might be droppable. It cannot be.

Two properties worth naming. The criterion is a **measurement, not a judgement** —
nothing decides which edits are important, and no edit is tagged as significant
when it is made. And the threshold is not free to choose: it must be the coarse
level's own representational resolution, in the shape `IDEMPOTENT_TOLERANCE`
already has. A tuned number here is where "no special cases" would quietly die.

### 5.4 Nothing repairs anything; forgetting does the work

An earlier draft of this section had damage lower a planned program's progress
and a labour rate raise it back, so a city healed because its inhabitants were
notionally working on it. **That was wrong, and it was wrong in the way the
axioms are meant to catch.**

`env.labour` is a number nobody derives. A "target" state encodes intent. Real
masonry does not grow back, and the only thing that ever repairs a wall is
somebody deciding to and doing work — which is *intention*, and intention is not
physical law. "Only physical law is axiom-side" therefore forbids it outright,
and building a labour economy into the engine would have been exactly the
`if is_forest` the axiom warns about, wearing an economics costume.

The alternative is not to write repair agents either. It is to notice that
**nothing has to be repaired for the damage to stop being there.**

A bullet hole is a deviation over a derived base (§5.1). While it is remembered
it is remembered exactly. When it is dropped, the node **regenerates from its
program** — and the program describes a maintained wall, because a maintained
wall is what that program builds. No process ran. Nothing was mended. The
specific damage simply stopped being remembered, and what came back is what the
program says is there.

That is the same mechanism as the beach squiggle, applied one level up, and it
costs nothing new.

**Why the program may legitimately describe a maintained wall.** This is not
teleology sneaking back in. `README.md`'s fourth idea already establishes the
category: matter that is *ordered* cannot be regenerated by max-entropy sampling
because its configuration is contingent, so for those the generator becomes a
developmental program. A planned program encodes intent because **intent is what
made the thing** — `Program::is_planned` means "target known, progress-driven",
and that was accepted long before any of this. Using it for the building's
maintained condition is consistent with what it already is, not a new exception.

**Three outcomes, from one rule, with no agent anywhere:**

| what happened | does `summarise` notice? | outcome |
|---|---|---|
| bullet holes in a wall | no | dropped when convenient; regenerates as the program describes |
| the roof has come down | yes | promoted to baseline; permanent, and the program now generates a wreck |
| nobody lives here | — | the settlement's own state says derelict, so regeneration gives a ruin |

The last row matters: **an abandoned place does not heal**, and not because a
rule says so. Its program generates what it generates, and a settlement with no
population generates a ruin. That falls out rather than being enforced.

**And the hand-wave was the axiom all along.** "It got fixed off screen" is not a
fudge under this scheme — it is precisely correct, and it is the engine's ninth
idea. An unobserved quantity has no committed value. A wall nobody watched has no
fact of the matter about its bullet holes, so it comes back as its program
describes it. Observation-as-commitment is what makes that honest rather than
convenient, and `README.md` is blunt that this is not an approximation of quantum
mechanics but the thing itself.

**The rule that keeps it from being a visible pop:** never drop a deviation that
is currently resolved for an observer. That is already what `pinned` means; it
just has to be honoured here too. The consequence is real and is the next
section.

### 5.5 The busy square is a budget problem, not a semantics problem

The worry is that a place under constant observation never gets an unobserved
window in which to tidy up, so damage accumulates until something forces a
repair.

**Decay and repair run on the world clock, not on the absence of an audience.**
Wind, rain, feet and stallholders do not care whether anyone is watching. What
observation changes is not the rate — it is whether the intermediate detail has
to be *stored* rather than regenerated.

**So a watched place does not recover while it is watched.** Damage in a busy
market accumulates: it cannot be dropped, because dropping it in front of
somebody is the pop that §5.4 forbids. It goes from pristine, to pristine with
five holes, to pocked — and never back to pristine until it is out of sight. That
is the honest behaviour, and it is also the right one: a place under constant use
*should* look used.

So it is a budget question, and it has a bound. The stored deviation count in a
busy square is arrival rate times mean lifetime: footprints arriving ten a second
and lasting five minutes is three thousand stored, which is nothing; the same
footprints lasting a week is six million, which is not affordable. **The decay
rate is what bounds the memory**, it is derived rather than chosen, and whether a
given square is affordable is a measurement rather than a hope. It converges
instead of growing without bound, which is the property the design actually
needed.

### 5.6 When it does not converge, summarise rather than repair

If arrival outruns decay, something has to give, and D1 already says what: detail
gives way. But the right way is not deletion, and not a repair effect either —
it is §5.3 again, with many small edits instead of one consequential one.

**A thousand footprints summarise into trampled ground**: compacted, grass gone,
different roughness, different cohesion, different erosion rate. Which is exactly
what a desire path is. The individual prints are dropped, the coarse consequence
is promoted to baseline, and the world keeps the information that mattered
instead of the information that was merely recorded. It is physically right, it
is visually right, and it is the same operation as the river.

That is strictly better than popping an object back to a simplified state behind
an effect, because nothing is lost that a person would notice was lost.

The structural case is the same sentence: **a hundred bullet holes summarise
into a pocked wall.** The individual holes go; the surface's condition — its
roughness, its weathering, a little less section where the section was lost —
becomes part of the member's derived description and regenerates from it. And
note what that means at the coarse level: "a wall patched a hundred times" and "a
wall weathered by a hundred impacts" are the same description. At the resolution
where the individual holes stopped being tracked, the distinction between having
been repaired and having been worn stops existing. Nobody has to choose which
one it was.

**Where a visible repair is legitimate** is when a mind actually performs one. A
stallholder mending their stall is an actor issuing acts (D8) — real, observable,
and worth rendering because it is happening, not as cover for bookkeeping. That
is the only repair in the design, it is never required for the world to look
lived-in, and nothing has to be written for a city to avoid rotting.

### 5.7 Two representations, which turn out to be one scale transform

**Decided: a field delta for terrain, an edit list for structures.**

Terrain is always many small edits over a continuous surface, and a field
superposes for free — a thousand footprints cost what one costs, and storage
scales with area rather than with how eventful the ground has been. A structure
is a discrete thing built of discrete acts, the first bullet hole is
individually memorable, and an edit list is both far cheaper when edits are
sparse and the only representation in which "this member was placed by that
person" survives at all.

§4.3 said these "should be one mechanism and not two", and §5.7's first draft
retracted that as an over-claim. Both were wrong, and the truth is better than
either: **they are the fine and coarse ends of one scale transform.**

An edit list *summarises into* a field delta. A field delta *samples into*
plausible individual edits. That is `summarise` and `sample`, which is the
engine's central pair, applied to deviations instead of to bodies — and it is
what §5.6 is actually describing when a hundred bullet holes become a pocked
wall. The list is the resolved representation, the field is the coarse one, and
the merge nobody wanted to write is the scale transform that already exists.

So the two are not two mechanisms and not one representation. They are one
mechanism with two representations and a transform between them, which is
exactly the shape everything else in this engine has. Terrain mostly lives at
the field end because ground is never eventful one grain at a time; structures
start at the list end and slide toward the field as damage accumulates.

The conservation requirement comes along for free and must be honoured: the
transform has to conserve what a deviation *means* — lost section stays lost
section when a hundred holes become pocking — in the same way `summarise` already
conserves the conserved tuple.

---

### 5.8 Forgetting must be conservative

**The exploit.** Take a window out of a building. Walk away. Nobody is watching,
so the deviation is dropped, the wall regenerates from its program, and the
window is back tomorrow — while the glass is still in your pack. Repeat. Free
material, for ever.

**This is not a balance problem, and treating it as one is the mistake.** It is a
conservation bug: mass and energy appear from nowhere. The engine has the
strongest possible machinery for that already — `summarise(sample(m)) == m` on
the conserved set, held to 5.8 × 10⁻¹⁶ over 126 configurations — and the fix is
to hold forgetting to the same standard that materialisation is held to.

> **A deviation may be dropped only if dropping it leaves the conserved tuple
> unchanged.** Forgetting is not permitted to be a source or a sink.

§5.3 already said this and I stated it badly, by example — "drainage, mass
distribution" — rather than as what it is. The criterion is the conserved set:
energy, momentum, angular momentum, charge, baryon number, lepton number. Mass
walking out of a node in somebody's pack is the most obvious possible change to
it, which is why the exploit is caught by the rule that was already written
rather than needing a new one.

**The cases, walked through.**

| what the actor did | conserved tuple | outcome |
|---|---|---|
| takes the window away | baryon and rest-mass energy both drop | **promoted to baseline** — the window stays gone |
| breaks it, cullet on the floor | unchanged; the glass never left | droppable — re-glazed from its own cullet, and mass-neutral |
| dismantles it brick by brick | each removal changes it | every one promoted; permanently dismantled |
| swaps in an equal mass of sand | see below | **not caught today** — needs embodied energy derived rather than carried |

**The clever version deserves its own paragraph**, because it is the one that
nearly works. Match the mass. Glass is SiO₂ and sand is SiO₂, so against eight
lumped `CoarseElement` buckets their composition is very nearly identical, and
`DESIGN.md` is already honest that the elemental account is too coarse for
molecular diversity. Mass matches, composition matches, so the deviation looks
droppable and the swap is free.

It is *not* caught by the mechanism the first draft of this section claimed, and
the claim was made in exactly the way this project's first trap describes:
asserted from a plausible reading of a doc comment, and disproved by three
minutes of grep.

`Matter::chemical_energy` is indeed embodied energy — its own doc says "a steel
frame holds its embodied energy. Destroying the structure releases it" — and
`non_rest_energy` does fold it into the total that `Conserved::energy` reports.
All true, and none of it sufficient, because of how it crosses a scale
transition:

```rust
// state.rs, summarise()
// Not knowable from the children alone; the caller reinstates these.
external_potential: 0.0,
chemical_energy: 0.0,
```
```rust
// sampler.rs
back.chemical_energy = matter.chemical_energy;
```

**Embodied energy is carried, not derived.** `summarise` zeroes it and the caller
copies the stored value back unchanged, so it is opaque to the scale transform.
The §5.3 criterion compares `summarise` of the edited node against `summarise` of
the unedited one — and embodied energy is zero on both sides of that comparison.
It cannot catch anything. The swap works, and the exploit is open.

**The fix is to stop carrying it and start deriving it, for the case where it
can be.** The comment is right that a *body list* cannot report a structure's
embodied energy: it lives in the arrangement, not in the parts. But a structure
does not only have a body list. It has a `topology` — members, joints, materials
as data — and from those the embodied energy **is** derivable: it is the sum over
members of what that material cost to form into that member.

So for ordered matter, `chemical_energy` becomes a derived quantity with a stored
shortcut, which is the third axiom exactly: derive it once from the topology,
store it, re-derive when the topology changes. Then removing a window removes a
member, the derived total drops by that member's share, `summarise` differs, and
the deviation is promoted. **Nothing has to remember to debit anything**, which
is the property worth having — the alternative is a rule that every removal path
must observe, which is the same shape as the `reparent` side-table trap and would
fail the same way.

With that in place the substitution argument works as originally described, and
its closure is a satisfying one: to defeat the check you would need a substitute
matching the window in mass, in eight-bucket composition, *and* in embodied
energy — at which point you have not forged glass, you have made some. The
economy conserves because the physics does.

**A second hole in the same place, and it is the bigger one.** All of this checks
the node the window left. It says nothing about where the glass went. If taking
the window appends a row to an item list, then the world lost mass, the check
fires correctly, and the glass in the pack is matter that no node accounts for —
conservation broken at the boundary, with every node-side test still green.

So: **there is no inventory. There is matter that happens to be carried.** A
stowed object is matter inside the actor's node; a held one is jointed to them
(D7's grasp), so its mass is genuinely in the load path and a creature can be
overloaded. Taking the window is then a transfer between two nodes, checked on
both sides by machinery that already exists, and an actor's carrying capacity
stops being a number in a design document and becomes what their body can bear.

**Observation is irrelevant to this, which is what makes it un-gameable.** A
removal is never droppable, watched or not. There is no looking away, no waiting
for the node to coarsen, no server-restart trick — the test is on the conserved
tuple, not on who was present.

**Harvest is not theft, and the same account says why.** Fruit taken from a tree
regrows, and that is legitimate income rather than duplication, because growth is
a process with a real input: the sun's flux enters the energy balance and pays
for the fruit. Regeneration-from-forgetting has no input, so it may not be a
source. One account separates renewable resources from money-printing, and
nobody has to write a list of which is which.

**Two things that were already blocking neighbouring exploits**, worth naming so
they are not re-solved. Re-rolling a sample by coarsening and refining until the
contents are favourable does not work: regeneration is deterministic in
`(matter, spec, world_seed, path_key, epoch)`, and `epoch` moves only on a
recorded interaction. And a measured quantity is committed to the ledger and
never re-sampled, so measuring-then-rerolling is not available either.

**The cost is not a problem, because promotion is absorption rather than
retention.** A statue that souvenir-hunters chip at for a year does not
accumulate a year of stored chips; it becomes a smaller, more worn statue, folded
into the baseline by §5.6's summarising. Storage tracks how much genuine
modification happened, not how many times somebody poked it.

**Why not the obvious fixes.** Ownership flags on windows, loot cooldowns, "this
object cannot be taken twice" — each is a special case the engine has to be told,
each is a rule an ingenious player will find the edge of, and collectively they
are the table of melting points the axioms exist to prevent. Conservation is a
law, it is already enforced to machine epsilon, and there is no edge to find.

**One implementation trap, straight out of the code's own warning.** The
droppability check must difference `non_rest_energy()`, **never**
`total_energy()`. Rest mass exceeds every other term by roughly 10¹⁶, so a
difference of totals leaves about seven significant digits and none of them
reliable — `state.rs` says exactly this, about exactly this arithmetic. A
droppability test written against `total_energy()` would find every deviation
conservative, pass its tests, and leave the exploit wide open.

**And the weakness to hold onto.** Eight lumped elements cannot tell silica from
silica, so the sand-for-glass case rests on embodied energy and on nothing else.
That means two things must both be true, and neither is true today: embodied
energy must be **derived from the topology** rather than carried opaquely through
the scale transform, and every program must **book what building cost** so there
is something to derive from. A `Program::Tower` that raises a wall without
recording what raising it cost leaves that wall forgeable no matter how good the
check is. Both are testable invariants rather than hopes, and both belong in the
suite before any player can reach a building.

There is also a precision question, which is the same one that bites everywhere
else in this engine: one window's embodied energy against a whole building's is a
small number differenced from a large one. `non_rest_energy` removes the 10¹⁶ of
rest mass, but a building's own embodied energy may still dominate a single
member's by five or six orders. Whether the check has the digits it needs is a
measurement, not an assumption.

---

### 5.9 Which window, and what happens at the sixty-fifth edit

Two questions that turn out to have one good answer and one bad one, and the bad
one is a defect in code that ships today rather than a gap in this plan.

**Does the taken window always sample the same? Yes, and the design already
guarantees it.** A structure's geometry is not sampled statistically. `morph.rs`
states it twice — `structure = program(genome, age, events)` in the module doc,
and "Pure in `(genome, age, built, progress, events)`" on the generator — and
**`epoch` is not in that tuple.** That matters more than it looks: taking a
window is a recorded interaction, so it bumps the node's `epoch`, and everything
sampled statistically in that node redraws. If structures were epoch-seeded, a
player removing one window would watch the other nine jump. They do not, because
a structure's variation comes from a genome derived once from the path key and
then stored.

The taken window itself is no longer generated by anything. It is matter with an
`EntityId` (D2), carried as matter rather than as an item row (§5.8), and its
properties were committed at the moment somebody took it — which is the ledger
doing exactly its job. Before that interaction there was no fact of the matter
about that window's specifics; afterwards there is, permanently.

**Which of ten windows is missing is `Event { site }`, and that mechanism already
exists.** `morph::Event` is documented as "the generalisation of `Node::epoch`,
which can only say 'the procedural detail is stale' and not what changed… so the
deviations are logged and replayed rather than discarded", `EventKind::Severed`
is "a limb removed — pruned, snapped, demolished", and `Skeleton::site` is
described as "a program-stable name for this part, so an event can refer to it
and mean the same thing after the structure is regenerated" — which is precisely
the property the question asks about. The edit list §5.7 chose is not a thing to
invent. Whether it is a thing already built is the next paragraph, and the answer
is only partly.

**Then it was measured, and it is worse than reading the code suggested — in a
different place.** Severing sites one at a time on each program and re-rendering
after every one:

```text
program      intact   after 64 severed   after 65   severed sites present again
tree            512          0 parts      512 parts        33 of 65
coral           512          0 parts      512 parts        33 of 65
tower           296        296 parts      296 parts        64 of 64  (from the first)
wall            504        504 parts      504 parts        64 of 64  (from the first)
terrain         484        484 parts      484 parts        64 of 64  (from the first)
settlement      256        256 parts      256 parts        64 of 64  (from the first)
```

**Two separate defects, and the second is the one that matters here.**

**One: the log cap resurrects a destroyed structure.** For the branching programs
the event log works exactly as documented up to the cap — a tree severed at the
trunk goes to zero parts and stays there. Then the sixty-fifth event drops the
oldest thirty-two, and the tree **comes back whole**, all 512 parts, with only
the 33 most recent severances still honoured. A felled tree returns. `built` was
decremented each time, so the mass is right and the geometry is not, which is a
structure contradicting its own conserved state. This is live today and has
nothing to do with the play space.

**Two: four of the six programs never honour a severance at all.** Tower, wall,
terrain and settlement return exactly the same part count from the first
severance onward, with every severed site still present. The skip —

```rust
// A severed limb and everything above it is simply absent.
if self.events.iter().any(|e| e.kind == Severed && e.site == s.id) { continue; }
```

— lives in `render_branching`, which only `Tree` and `Coral` call. The planned
programs, which are exactly what buildings are made of, do not consult the event
log when generating geometry. So a demolished wall section does not survive
sixty-four edits; **it does not survive one.** The window is back on the next
regeneration, with no cap involved.

That makes the earlier sections' confidence misplaced in a specific way worth
recording: `morph.rs` documents that "deviations are logged and replayed rather
than discarded", and for two-thirds of the programs the logging happens and the
replay does not. The doc describes an intent that one renderer implements. §5.7
chose the edit list for structures on the strength of that doc; the choice is
still right, but it is a thing to finish rather than a thing to use.

**The fix is the rule from §5.8, applied one level down.** Ask of each event the
same question asked of each deviation: *did it change the conserved tuple?*

- **`Severed` changed it** — mass left the structure. It may never be compacted
  away. Either the event stays, or the removal is **promoted into the program's
  own description** so the program stops generating that member at all, which is
  §5.3's promotion done properly and keeps the log bounded without anything
  coming back.
- **`Damaged` and `Suppressed` did not** — nothing left. These are exactly the
  events that may merge into a surface field, which is §5.6 and §5.7 already.

So the compaction policy stops being a count and becomes the conservation test
that governs everything else here, and the split falls exactly where §5.7 put it:
**damage merges into a field, removal does not.** Raising `MAX_EVENTS` would only
move the wall; nothing derives 64, and nothing would derive a larger number
either.

Worth noting in passing that `genome[7]` is currently doing double duty as a sink
for accumulated history, which makes a per-instance variation slot mean two
things at once. Whatever replaces compaction should leave the genome alone.

---

### 5.10 How a region remembers

D12 says a grown shape depends on the conditions it grew in, and asserts those
conditions re-derive rather than needing storage. That is the load-bearing claim
and it deserves spelling out, because "the environment it grew in" sounds like a
time series and a time series per region would be ruinous.

**A region is a node. There is no other kind of thing.** A terrain patch, a
settlement, a continent and a planet are all nodes at different tiers, and
`Tier::containing(metres)` already maps a size to a regime. Adding a `Region`
type would be precisely the special case the axioms forbid, and it would
immediately need its own persistence, its own side table and its own line in
`reparent`.

**But a node holds an instant, not a history.** `Matter` is state at a moment.
`causal::History` does exist and must not be repurposed for this: it is a short
fixed-capacity ring of `Moment { position, velocity, mass, luminosity,
temperature }` whose job is retarded-light lookups into the past light cone. It
forgets by design and it carries none of the quantities a climate needs.
Conflating "where was this three seconds ago, for light travel" with "was there a
drought in 1340" would wreck both.

**Most of a climate needs no storage, because it re-derives.** Insolation from
latitude, axial tilt and orbital phase. Prevailing wind from rotation and the
equator-to-pole thermal gradient. Rainfall from orography and moisture
advection. Each is a pure function of place and time, and place and time descend
from the world seed — so the baseline is *computed* rather than remembered, and
the same node always had the same weather. This is the same argument that keeps
a regenerated terrain patch bit-identical, applied to the weather over it.

**So what is stored is only what deviated from that** — which is §5's model one
level up, and the shape proposed in the question is the right one. A drought is a
bounded episode with a start, an end, a magnitude and an extent: an *event*. A
slow warming is a *field*. Those are §5.7's two representations, so this is the
same mechanism rather than a parallel one, including the transform between them:
individual storms summarise into "that decade ran wetter than derived" exactly as
a hundred bullet holes summarise into a pocked wall.

**The event picks its own node, by extent.** Nobody declares a region. A
disturbance has a size, and it is stored on the coarsest node whose radius covers
it — the same move `Tier::containing` makes when it turns a size into a tier. A
continental drought lands on a continental node; a late frost lands on one patch.
Finer nodes read up the ancestor chain, which `environment_at` already does for a
parent's luminosity.

That is where the economy comes from: **one drought is stored once and read by a
million trees.** Storage is O(events), not O(events × individuals).

**And a tree does not need the history — it needs the integrals.** D12's response
surface takes conditions as its input, so what a tree consumes over its life is
integrated light, mean water, crowding, peak wind: a handful of accumulating
numbers. Because the baseline re-derives, the baseline's integrals re-derive too,
analytically or by cheap quadrature over a known function. Only the deviations'
contribution has to be accumulated, and that is a sum over a short event list.
**There is no time series anywhere in this.**

**One detail that will break a transplant if it is got wrong:** the integrals
belong to the *individual* and the climate belongs to the *region*. They must be
two different homes. A tree moved to another continent should meet its new
region's weather from now on while keeping the growth it has already done — and
if its accumulated integrals lived on the region node, `reparent` would silently
rewrite its history. So integrals ride with the entity (D2), climate deviations
ride with the region node, and `reparent` moves one and not the other.

**Compaction was decided by D12's probe, and not the way this section first
hoped.** The idea was that a drought could eventually be folded into the baseline
— a decade that ran drier becomes a shift in the derived baseline for that decade
— preserving the integral and discarding the ordering. That is safe if and only
if growth is Markovian in the integrals, and §6 measured that it is not: same
integral, opposite ordering, tens of percent apart in the tree you get.

**So averaging a history away is exactly the wrong compaction.** It destroys the
one thing that was worth 30%.

What is safe is to coarsen the *time resolution* while keeping the order: a
drought at year 12 becomes "a drought in the 10s", and then "a dry stretch in
that century", rather than becoming a shift in a mean. Ordering survives at
falling precision, which is the property replay actually consumes. That is
§5.7's edit-list-summarises-into-a-field with the field binned in time rather
than in space, so it is the same transform again and not a new one.

The other safe compaction is outright deletion once nothing can still be derived
from an event — when everything that lived through the drought is dead, the
drought has no reader left. That is §5.8's "conservative in the quantity that
matters" with the quantity being what a replay would produce.

And §5.9's lesson governs the compaction when it happens: **it must be
conservative in the quantity that matters.** There, folding severances into a
mean magnitude lost the fact of the severance and the structure regrew. Here the
quantity is the integral, so the invariant is that compaction preserves it. A
compaction that changes what a tree would have grown into is the same bug wearing
a climate's clothes.

---

## 5A. What a node is made of, and how that survives being summarised

`Matter::composition` is eight lumped elements — an astrophysical account. It
cannot tell brine from sodium metal, chlorine and water, and the play space is
made of things that differ in exactly that way. `chem::Mixture` is the account
that can, and it does not survive coarsening at all. This section is the plan
for that.

### 5A.1 A correction, and what is actually wrong

An earlier note said a full `Mixture` loses mass silently. **It does not, and
conservation is not broken.** Mass, elemental composition and chemical energy
are scalars on `Matter`; a `Mixture` is a descriptive overlay whose fractions
sum to `explained`, and dropping a pool lowers `explained` honestly — the node
simply becomes less described. `Mixture::composition` already returns
`(Composition, explained)` for exactly this reason.

Three things *are* wrong, and the third is the one that matters:

1. **Which description survives depends on insertion order.** `Mixture::add`
   displaces the smallest pool when full, so two nodes with identical contents
   entered in different orders describe themselves differently. That is an
   artefact, not a derivation, and its `false` return — documented as telling
   the caller "its trace species did not make the cut" — is read by nobody.
2. **`set_mixture` is called from nowhere in `src/`.** Chemistry is entirely
   author-supplied, which is why it currently looks sparse.
3. **Mixtures do not aggregate.** `Composition::blend` exists for the elemental
   account; there is no `Mixture` equivalent, and neither `summarise` nor
   `coarsen` touches chemistry. Coarsen a wood into its trees and the trees'
   chemistry is simply orphaned. **A forest cannot know it contains sugar**,
   which is the requirement this section exists to meet.

### 5A.2 Speciation has a resolution, like everything else

The move that makes this tractable is to stop treating the mixture as a fixed
description and treat it as a *resolution*. A tree's mixture is cellulose,
lignin, water, sucrose, pigment. A wood's mixture is wood, water, sugar. Those
are not the same list truncated; they are the same matter described at two
resolutions, and the transform between them is `summarise` and `sample` — the
pair the whole engine is built on.

That is the same relationship `Composition` and `Mixture` already have, one
level up: elements survive coarsening because a star has no use for salt.
Speciation should coarsen the same way rather than falling off a cliff at eight
slots.

### 5A.3 The merge criterion, derived rather than chosen

Blending children into a parent will overflow the slots. Which substances merge
must be derived, or it is a table of what matters:

> Two pools may merge when merging them perturbs nothing the coarse level can
> measure, by more than that level can represent.

What a coarse node measures *from* a mixture is a short list: elemental
composition, molar mass, phase behaviour (melting and boiling points), and
energy density. So the merge cost of a pair is their mass-weighted distance in
those quantities, and the pass repeatedly merges the cheapest pair until the
mixture fits.

This answers the apple without anybody classifying pigments. A pigment is a
~10⁻⁴ mass fraction whose elemental composition and phase behaviour sit on top
of the bulk plant tissue, so merging it changes nothing measurable and it goes.
Sucrose is a percent-level fraction with a distinct energy density and molar
mass, so merging it *is* measurable and it survives. The forest keeps its sugar
and forgets what makes the skins red, and the rule that decided it never
mentions either.

The elemental account is untouched throughout, because it was never derived from
the mixture — so mass, baryon number and energy are conserved by construction
rather than by care.

**Decided: the merged pool is an interned blend.** Merging two pools synthesises
a substance with mass-weighted properties and interns it, carrying a
`Provenance` naming what it came from. The alternatives were rejected for saying
something untrue: keeping the dominant identity calls a trace of pigment
"cellulose", and letting it fall into the unspeciated remainder leaves a forest
reading as *undescribed* rather than as sugary — and a forest that knows it has
sugar is the requirement.

`Provenance` already exists for this shape of problem. Its doc says it is kept
"so that a later build which can derive something this one had to be told can
find every substance whose value came from a table and recompute it". A blend is
the same case: a derived substance whose derivation can be revisited.

**What it costs, and the two bounds that keep it finite.** One registry entry per
distinct blend a world ever forms, which grows without limit if nothing stops it.
Blending is deterministic in its inputs, so the same pair at the same ratio
interns once and is found thereafter — and `Mixture::TOLERANCE`, one part in a
thousand, already defines when two recipes count as the same, which is exactly
the equivalence needed here. Second, a blend nothing references is garbage in the
same sense as an unreferenced identity, collectable by the rule §5.10 already
needs. Neither bound is built; both are named so the growth is bounded by design
rather than by hope.

### 5A.4 Granularity: promote when the description will not fit

If merging cannot bring a node inside its slots without exceeding the tolerance,
the node is holding more than it can describe, and the answer is to subdivide
rather than to forget. That is a *derived* granularity rule and it is not a new
idea: `needs_refinement` already refines a node whose Jeans length is
unresolved — "matter that has started lying". This is the same rule in the
chemical account.

A room as one node is already over: air is five substances, a wooden table
three, a beaker of brine two. So a room is a node with promoted children, and it
is the criterion rather than a judgement that says so.

### 5A.5 What a town costs, measured

`react` runs over every node carrying a mixture, every frame. Measured:

| substances in the mixture | `react` per node | 10³ nodes | 10⁴ nodes |
|---|---:|---:|---:|
| 1 | 0.069 µs | 0.14% | 1.4% |
| 4 | 0.481 µs | 0.96% | 9.6% |
| 8 | 0.934 µs | 1.9% | 18.7% |

as a share of a 50 ms frame, single core. And `Mixture` is 136 bytes against
`Node`'s 576:

| described nodes | mixtures | with their nodes |
|---|---:|---:|
| 5×10³ | 0.7 MB | 3.6 MB |
| 10⁵ | 13.6 MB | 71 MB |
| 10⁶ | 136 MB | 712 MB |

**That is only the chemistry. An earlier draft of this section then claimed the
per-node frame cost made a town impossible, and that claim was wrong** — the
measurement behind it averaged frame time across frames that periodically
included a Barnes-Hut solve over the root's 16,384 bodies, and divided by node
count. It manufactured a per-node cost out of one O(n log n) solve.

Timing the passes separately, at 8,193 live nodes with no task accepted:

| pass | ms |
|---|---:|
| survey | 1.5–1.8 |
| coast_to | 1.0–1.1 |
| evolve_matter | 0.40 |
| plan | 0.05–0.09 |
| record_histories | 0.03 |
| react_all | 0.0001 |
| **total** | **3.7 ms — 7.4% of a 50 ms frame** |

About 0.45 µs a node. Measured across a range, counting only frames where the
plan accepted nothing:

| live nodes | idle frame | µs/node | share of 50 ms |
|---:|---:|---:|---:|
| 2,049 | 0.88 ms | 0.43 | 1.8% |
| 8,193 | 3.69 ms | 0.45 | 7.4% |
| 32,769 | 27.1 ms | 0.83 | **54.3%** |
| 131,073 | 144.1 ms | 1.10 | **288.3%** |

**Flat to about 8k, then the per-node cost itself climbs** — n^1.32 overall. So
a town or a city street is free, **a forest of 10⁴ individually promoted trees
costs 9–18% of the frame doing nothing**, and 10⁵ live nodes is 288% before
anything happens. The wall is between 10⁴ and 10⁵, and the fourth axiom is what
is supposed to keep an interest volume below it.

Two real problems came out of that diagnosis instead, and both are recorded in
`docs/BACKLOG.md`: the frame's **cost model under-reads a large gravity step by
about 4×, increasingly with body count**, and **one indivisible task can be
fifteen times the frame budget** — deliberately, per `DESIGN.md` §3.7, which is
right for an explorer and wrong for a fixed clock, where a 738 ms frame is a
fifteen-frame hitch. Task splitting is the fix, not a smaller budget.


### 5A.5a The city, and the cup of coffee left on the counter

Ten million residents is not a bigger town, and the requirement that pins it
down is small: leave a cup of coffee on the counter, go away for years, come
back to find it cold and mouldy.

**Almost nothing in a city needs storing.** Ten million residents' homes and
possessions are what `Program::Settlement` generates — a genome and its events,
not nodes. What gets stored is what a *player* touched, because that is what
stopped being regenerable, and that scales with attention history rather than
with population. An NPC's cup is generated when someone opens the door. Yours is
stored, because you put it there.

**And almost nothing in a city needs stepping, because chemistry is already
closed-form.** `react`'s own comment says so: "an exponential relaxation, so the
answer does not depend on how the span happened to be cut up", with
`approach = 1 - exp(-dt/tau)`. Three years of coffee going cold and growing
mould is **one call with `dt` of three years**, arithmetically identical to
1.9e9 frames of stepping it.

So the cup need not be simulated while you are away. It needs *advancing when you
come back* — brought to the instant in closed form, exactly as `coast_to` already
brings motion to the instant. The engine has the mechanism and does not use it
for chemistry: `react_all` ticks every mixture every frame instead.

**Decided: not now, and the reason is measured.** Breaking the idle frame down
at 8,193 nodes gives `survey` 1.5–1.8 ms and `coast_to` 1.0–1.1 ms against
`evolve_matter`'s 0.40 and `react_all`'s 0.0001 — so the catch-up rule addresses
about **11% of the floor** and the two passes it does not touch are **73%**.
With the floor only biting above ~10⁴ live nodes, and nothing in Phase 1's
done-when reaching that, both stay in `docs/BACKLOG.md` with triggers rather
than being built speculatively. Attacking `survey` and `coast_to` would be new
work outside this plan, and the cause of their cost is unmeasured.

**And a decision the plan had left open: a reopened world resumes where it was
saved.** The clock stopped when the process did. Nothing ages on disk, the input
log has no gap, and replay stays exact. A single-player world behaves like a
paused game rather than one that kept running without you.

**The rule this points at is still worth having when the trigger fires:**

> Nothing that can be advanced in closed form is advanced by ticking. A node
> carries the instant its chemistry, growth and matter were last brought to, and
> catches up in one step when something needs it.

That is what `Node::time` already does for motion, applied to the other three
accounts. It is not a performance emergency — the measured floor is 0.45 µs a
node — but it is what makes a *years-long* absence work at all, since ticking
cannot cover three years however cheap each tick is.

**And the catch-up must be in the node's own proper time, not the world's.**
Coffee cooling in a ship at 10 km/s cools at the same rate as coffee in an
office; what differs is the *ship's* trajectory, which needs frequent
integration because its position is changing, while its interior does not.
`CLAUDE.md` already states the split — "trajectory runs on coordinate time;
interiors run on local time" — and `evolve_matter` and `react_all` already scale
their span by `local_rate`. The catch-up has to keep that: the span settled is
the node's own elapsed proper time, so a fast frame never ages what it carries.

The clean form is that a node's local rate is constant between *events on its
ancestors* — a ship that has not changed velocity does not change its cup's
rate — so proper elapsed is closed-form between those events and needs no
per-frame integration to track.

**What still limits a city once that lands** is how many nodes an observer can
see at once, which is the budget the frame knapsack exists to spend. That is
bounded by the screen rather than by the city, and it is the right thing for it
to be bounded by.

**The longer-term wall is persistence, not frame time.** Every named thing in
every town ever visited keeps a `Mixture` and an `EntityId`: 3,000 per town over
a thousand towns is three million mixtures, 408 MB, and it only grows. §5's
decay is what answers that — a pot in an abandoned house eventually merges into
the house's contents by the same criterion as everything else, because nothing
references it any more.

### 5A.6 What this changes elsewhere

- **D2's economy claim weakens.** If Continuum nodes densely carry mixtures they
  densely carry names, so "only touched things need identity" should be read as
  "only touched things, and most of the play space". The index is ~24 bytes
  against a 576-byte node, so this is a note rather than a problem.
- **D11 gains a customer.** `Program::Terrain::substrate()` returns a
  `Composition`; producing a `Mixture` would let a patch measure its own water
  instead of falling back to `water = 1.0`, which is honest now and a quiet lie
  once terrain generates ground that ought to be dry.
- **§5.8's forgery check gets sharper.** It rests on knowing what a thing is
  made of, and a mixture that coarsens by a derived criterion keeps exactly the
  distinctions that carry energy — which are the ones a forger would have to
  fake.

---

## 6. What has not been measured

Per `CLAUDE.md`'s first trap, these are stated as unmeasured rather than
assumed, and each has a probe in Phase 0. The substeps-per-tier question that
§3.4 answers was one of these and has been measured; the numbers there are from
a scratch probe that Phase 0 should commit properly rather than from arithmetic.

| Question | Why it matters | Probe |
|---|---|---|
| ~~What does a neighbour query cost at 10³–10⁵ contents?~~ | **Answered: affordable to ~10⁴ contents.** Build 114 µs at 10³, 1.16 ms at 10⁴, 16.8 ms at 10⁵; one query 1.6–4.5 µs. Build-plus-all-pairs is 3.4%, 47.1% and 925% of a frame. Same ceiling as the idle floor, so the two agree. | done — `examples/probe.rs`, `tests/adjacency.rs` |
| ~~Do segments of a walking limb exceed 0.1 rad of chord rotation?~~ | **Answered: no, and D5 is confirmed more strongly than it claimed.** The member ruptures at 700 N having travelled 1.3% of its length, with chord rotation only 0.018. A limb has no elastic path to a stride at all, so the large rotation must live in a joint between substructures and corotational elements are *off* the critical path — they would permit a bend the material does not. | done — `tests/probes.rs` |
| Does slaving the parent body every frame preserve `summarise(sample(m)) == m`? | D4 writes into the conserved set every frame. `IDEMPOTENT_TOLERANCE` is the contract. | Promote, run, coarsen, compare against the existing consistency harness. |
| How long does a gait optimisation take, and does it converge? | D7's shortcut is only a shortcut if deriving it is rare and bounded. | Solve one quadruped gait offline and time it. |
| ~~How large is the checkpoint for an interactive subtree?~~ | **Answered: 241 bytes per pinned body** — 181 until a `Body` gained an orientation, half-extents and a substance in Phase 2, which is what it costs for a part and a body to be one type. Only pinned nodes write bodies, and an interactive subtree is pinned by definition, so 10⁵ bodies is ~24 MB a checkpoint. Regenerable detail still costs far less. | done — `tests/probes.rs` |
| ~~Does metre-scale bulk fluid actually hurt?~~ | Answered by §4: yes, for anything at play scale — a 5 cm channel is two orders below the floor. §3.7's option (1) is not the end of the matter, and option (2) is what Phase 3 adopts. | — |
| Does a busy square's stored-deviation count converge, and to what? | §5.5 argues arrival rate times mean lifetime is a bound rather than a hope. If the number is millions, the decay rate is wrong or §5.6's summarising is load-bearing much earlier than expected. | Simulate arrivals at a plausible footfall against a derived sand/paving erosion rate and count what is held. |
| ~~Can one genome give a forest tree and an open-grown tree?~~ | **Answered: no, exactly as D12 predicted.** Three light fields grow masses differing 500-fold; at equal age and mass the skeletons are bit-identical. Conditions reach form only through how much mass they grew. | done — `tests/probes.rs` |
| ~~Is growth Markovian in its conditions?~~ | **Answered: no. D12's stated mechanism does not work.** Same light integral, opposite ordering: rising +29.7%, falling −26.3% in final mass against flat. A per-species surface over *integrated* conditions cannot reproduce a life. **This needs review before Phase 4** — see the note below. | done — `tests/probes.rs` |
| Which conditions actually move the shape? | Decides the response surface's dimensionality, and it grows badly. Six axes at five samples is ~15,600 runs per species. | Vary each condition alone and rank by how much the gross form moves. |
| Can a grown shape stay regenerable when it depends on a history? | D12's fatal risk. If the environment history will not summarise into ~200 bytes, shape stops regenerating bit-identically and the founding invariant breaks. | Grow a tree, summarise its environment history, regrow from the summary, and diff the skeletons. |
| ~~Can an undesigned genome make something coherent?~~ | **Answered: yes, 600 of 600.** A hundred randomised genomes per program, six programs, all finite and non-degenerate. Caveat: this tests the robustness of the *existing* genome slots, not of D11's proposed unified law. | done — `tests/probes.rs` |
| ~~At what edit count does a structure start regrowing removed parts?~~ | **Answered: 65 for the branching programs, 1 for the other four.** Tree and coral suppress all 64 then resurrect 32 on the sixty-fifth; tower, wall, terrain and settlement never suppress a severance at all. | done — `tests/probes.rs` |
| Can embodied energy be derived from a topology, and does removing one member show up? | §5.8's fix depends on it entirely. Carried opaquely, as today, the check is blind. | Derive it for a walled structure, remove one member, and difference `non_rest_energy` against the unedited regeneration. |
| ~~Does the embodied-energy check have the digits?~~ | **Answered: yes, comfortably — 12.0 to 13.5 digits** after differencing a whole structure to find its smallest member, against the ~6 the check needs. The precision worry is retired. | done — `tests/probes.rs` |
| ~~Does every program book the embodied energy of what it builds?~~ | **Answered: yes.** Tree and coral 1.7e7 J/kg, tower, wall and settlement 2.5e6 J/kg. Terrain books zero, correctly — rock was not manufactured, and that contrast is what §5.8 relies on. | done — `tests/probes.rs` |
| Does an edit list summarise into a field without losing what the damage meant? | §5.7 makes this the same guarantee `summarise` already carries for the conserved tuple. If lost section does not survive the merge, a wall repairs itself by being forgotten in the wrong sense. | Shoot a member a hundred times, summarise, and compare the member's strength against the un-summarised case. |
| Can one erosion expression give both granite and wet sand? | §5.2's honesty test. If it needs a per-material correction it is a table, and the axiom is broken. | Derive the rate for four materials from cohesion and flux alone and compare against observed rates. |
| Where does the §3.4 crossover fall on *terrestrial* material? | The measured table used the galaxy scenario, whose `Continuum` gas is hot and fast. A room is not that. | Re-run the same drill on a planetary-surface scenario once Phase 2 exists. |

### The one Phase 0 result that changes a decision

**D12's mechanism, as written, does not work, and this needs review before
Phase 4 rather than a unilateral rewrite.**

D12 says the growth response is derived once per species over a sampled space of
conditions and stored, then evaluated per individual. The probe says the space it
would be sampled over is the wrong one: growth is *not* Markovian in the
integrated conditions. Same light integral, opposite ordering, over a hundred
simulated years —

```text
history          final mass    against flat
flat 400          3.594e4 kg        —
rising 80->720    4.663e4 kg     +29.7%
falling 720->80   2.648e4 kg     -26.3%
```

Ordering is not a correction here, it is a third of the answer. A surface indexed
by "how much light did it get" cannot tell a tree that was shaded young from one
shaded old, and those are different trees.

What this does *not* kill is the axiom D12 rests on. Axiom three's second clause
already says a stored rule "stays a function of its conditions and never a frozen
outcome" — and an outcome surface over integrated conditions is exactly a frozen
outcome. So the axiom forbade what the probe disproved, which is a good sign for
the axiom and a bad one for the paragraph.

The obvious repair is to store a **rate law over the current state** rather than
an outcome over an integral: a surface mapping `(current size, current
conditions)` to an increment, applied step by step. That is Markovian in the
*state*, which is a different and much weaker claim than being Markovian in the
integral, and it is what `advance` already does. It would keep D12's economy —
derive once per species, evaluate per individual — while dropping the part the
probe just falsified.

**Resolved.** The repair taken is not the one sketched above. Rather than a rate
law over the current state alone, D12 now derives the **rate law per species** and
replays the **region's ordered event sequence** through it — §5.10 already stores
that sequence once per region and shares it, so ordering is preserved rather than
integrated away, and the thing the probe broke is fixed rather than worked
around.

The cost of that was measured rather than assumed: replay is `O(events)` per
materialised individual, at **15 µs for a 200-event life**, so ten thousand trees
is 0.15 s paid once at materialisation. A million trees is 15 s and is never paid,
because a million trees are never materialised at once.

It also settles §5.10's open compaction question, in the negative: averaging a
history away destroys exactly the ordering that was worth tens of percent, so
compaction must coarsen *time resolution* while preserving order, or delete an
event once nothing can still be derived from it.

Two known defects will bite during this work and are scheduled rather than
discovered:

- **Tier is cached and never revisited.** `plant`, `emplace` and growth all change
  a node's size without updating its tier, so a node can be two tiers from what
  its radius says. An avatar walking across patches, and a patch refining under
  it, are both size changes. This must be fixed in Phase 1, not deferred.
- **A node cannot split when its contents spread out.** The spread measurement it
  needs is the same one D6 needs for patch handoff and `BACKLOG.md`'s fragment
  entry needs for promote-on-leaving. Build it once. *(Phase 1 built the
  measurement; Phase 3 connected it — `Tree::resolve_extent`, `split_off` and
  `merge`.)*
- **The sampler inflates anything bound by chemistry by 4.3×10⁵.** Found while
  building D3's exchange pass, and it is a third defect in the same family:
  `sampler::sample`'s relaxation loop fixes an over-bound configuration by
  making it bigger, which releases a *gravitational* binding and does nothing at
  all to a cohesive one. For a granite block it runs all 32 iterations, gives
  up, and leaves the inflation in place. Nothing geometric works at Continuum
  tier until this is fixed, which is why the exchange pass is demonstrated at
  Planetary. Measured, with the options, in `BACKLOG.md`.

---

## 7. The order of work

**The first goal is a published set of videos** about how this was made, ending on a
world the engine formed (*the owner, 2026-12-31; it "does not have to be cooled
fully"*). `docs/VIDEOS.md` says what that takes, which is Phase 6's items 14 to 16
and 20 and something to film them with, and what can wait. Where machines or
hands are short, that goes first.

Each phase ends with a test that fails today. A phase is not done because its
code exists.

**Reordered by §2A.** Two phases are inserted, and everything below them keeps
its order and its content. The reason is dependency rather than preference: a
node boundary is what Ground tiles and hands off at, what Water needs for
"boundary conditions against arbitrary geometry", what Bodies stands on, and
what Making builds against. It was scheduled nowhere.

**Phase 0 — Probes.** *Done.*

**Phase 1 — The primitives.** *Done.* `EntityId` and the side-table rekey (D2);
`Neighbourhood`, boundary exchange and contact (D3); the promoted child made
authoritative and force-bearing (D4); tier revisited on size change; the spread
measurement; `PaceMode::Fixed` as what a world is; `G_EARTH` deleted; §3.3's
state-aware dispatch and §3.7's reported resolution floor. Its done-when list is
five tests and a suite of 349 passing.

---

**Phase 2 — Things.** *Done.* *A thing has a shape and is made of something, and
neither answer depends on how it was made.* D13, D14, D15, D17, D18, D19.

Its done-when is six measurements and a suite of 398 passing:

```text
a box is one node        6 parts, 664 B of recipe persisted, 151.2 kg, one node
it responds as one box   six filled slabs, 8 spheres each, cavity empty
a part put in at 45 deg  its piece reaches 0.848 m along x, the square floor 0.600
struck at 20 m/s         utilisation 0.50, nothing comes off
struck at 700 m/s        utilisation 607, two panels become nodes
the seam decides         mortar 49.5 against cellulose 1.15 on the same box, 43x
nobody watching          1512 B of detail -> 664 B, regenerated at 0.0 m
a rock no Program made   rebounds at 0.0502 where a frame gives 0.0215
```

**One decision inside it was the owner's rather than this document's, and it
is recorded here because it changes what D11 means.** The plan called for "a
wooden box that is one node with a recipe describing six walls" and no
`Program` variant describes a box, while D11 forbids a seventh. The answer is
that a composite's recipe is **generated**, not selected: a wooden box is a
tree, cut into pieces, carved, and attached together, and the engine assesses
what that produced and writes down a recipe for resampling it. `Program`
survives as *provenance* — what the material is, so a box of oak planks weighs
and burns like oak — and stops being the answer to what shape a thing is.
D11's remaining work is unchanged; this is one more column off it rather than
a new argument.

**Entry criterion, before any of it:** a measured narrow-phase row in
`PERFORMANCE.md`, which has no row for contact at all. The narrow phase has
already changed once from subtracting two radii to a GJK over small point sets,
and D18 changes it again; a baseline taken afterwards is not a baseline.

1. **The two rigid-body defects** of §2A: `spin_rate` re-derived from
   `matter.spin` after a solve rather than only at birth, and shape composed
   with `motion.orientation`. Cheap, and the rigid-body story is untrue until
   they are done.
2. **Split `binding_energy`** into gravitational and non-gravitational, before
   D17 and not after. The sampler's relaxation loop inflates anything bound by
   chemistry by up to 4.3x10^5 — measured, a granite block's contents land at
   4.396x10^5 radii — and D17 is what turns that from three scenarios into every
   solid in the world. Rides the same format change.
3. **`Mixture` onto `Matter`** (D17), carried by `sample` and `summarise`. This
   comes first of the representational items because D13's material and D14's
   cohesive energy both stand on it, and because **solidity falls out of it** —
   phase against melting point, read rather than invented. `FORMAT_VERSION`
   moves; the `mixtures` side table goes away; `MIXTURE_SLOTS` is sized, because
   eight substances stops being an opt-in the moment every node has a mixture.
4. **Material measured**, per surface primitive rather than per node — D11's
   material columns, pulled forward from Ground because a rock needs a material
   as much as a wall does — with strength by D14's Griffith law, whose flaw scale
   is *derived from formation conditions* and never tabulated. `rupture` is
   deleted rather than kept as a reference, and the test is that the ordering of
   the eight materials survives without their old values ever being shown to it.
5. **The recipe emits a surface** (D18): a union of **solid** convex primitives,
   never a shell, derived once and *stored*, invalidated on `epoch`. Not a
   post-processing pass over a member list. GJK is the narrow phase and is
   already built. The surface materials must **partition the node's solid
   pools**, asserted rather than assumed — two answers to "what is it made of"
   that nothing reconciles is how the bulk and the surface drift apart.
6. **Joining and breaking as one transform** (D15): a composite is one node with
   a recipe, a part is promoted only when it **detaches**, and it collapses back
   into the recipe afterwards. Substructuring stays in Bodies.
7. **A change is an edit** (D19): §5.7's structure end, pulled forward from
   Making, and pinning split into recipe-expressible and not. Without it the
   struck box persists a body list and the done-when's "~100 bytes" is
   unreachable.
8. **Collision runs against the surface**, at the level of detail the distance
   deserves.
9. **An equation of state applied outside its validity says so**, in `Stats`,
   following §3.7's precedent that a node crossed by its ensemble reports it
   rather than doing it quietly. A `Continuum` node whose bodies are all stand-ins
   for promoted children is priced as a hot dense gas and detonates — measured at
   roughly x3 per frame with zero collisions, against a control of exactly
   5.3572 m/s with the root not advanced. Phase 2 makes it visible; **Water**
   fixes it with a real liquid and solid equation of state.

*Done when:* **a wooden box is one node** whose recipe describes six walls of
stated materials. Struck, it responds as one box. Struck hard enough, one wall
comes away and becomes a node *at that moment*, and the recipe now describes
five walls plus the break. With nothing watching it returns to a recipe and
regenerates identically. **And** a rock that no `Program` made falls and bounces
off a boulder, with the restitution coming from what they are made of.

**The recipe's size, restated from the measurement.** This clause said
"~100 bytes", which was an estimate made before a recipe existed and is not
what one costs. A six-panel box persists as a header plus one entry per part,
and the entry has to carry a position, an orientation, an extent, a mass, a
substance and a join. **The target is the ratio, not the absolute**: a recipe
against the detail it stands in for, and against the same parts held as
promoted nodes. Measured at the end of Phase 2 and restated here so nothing
downstream is sized against a number that was never reachable — see
`PERFORMANCE.md` for the table, and note that the figure to quote is the
*persisted* one, since an in-memory recipe carries regenerable fields that the
wire format does not write.

---

**Phase 3 — Crossings.** *Done.* *A boundary is an event.* D16.

Inward, a crossing generates the detail about to be met. Outward, it re-homes to
the node above. Into a sibling, it re-homes sideways with the parent arbitrating.
The same measurement drives **node splitting**, which Phase 1 measured and never
connected.

Its done-when is the rocket, and what it measured:

```text
leaves the forest      t = 0.150 s, 1.1 km up, re-homed to the planet
gravity there          9.815337 m/s2 against a closed form of 9.815335
reaches the star       t = 154002 s, 1.5088e9 m out — the planet's Hill radius
gravity there          5.95e-3 m/s2, the star's field at 1 AU, 34x the planet's
a limb shed by a tree  alive false, 3 live nodes not 4, energy moved 1e-16
a save taken mid-solve 1.52e-8 -> 4.3e-12 of the world's energy
a cloud in two minds   48.58 / 48.42, two nodes, energy moved 1.5e-16
a planet, 64 bodies    9 components, largest 86.5%, stays one node
the crossing pass      268 us for 8193 nodes, half a per cent of a frame
```

**What a node owns is not simply its radius**, and that was the decision the
plan did not answer. A geometric reading ejects anything standing on a planet:
a surface is exactly where a sphere's boundary is, so the rocket re-homes to the
planet at 1.1 km, is immediately outside a planet claiming 6371 km, and reaches
the star while a kilometre above the ground — and `gravity_at` walks ancestors,
so the planet becomes a sibling and its gravity disappears. So a node also owns
its **Hill radius** about its parent, `d·(m/3M)^(1/3)`, derived from two masses
and a separation with nothing supplied. The atmosphere was considered first and
is inverted for this purpose: scale height is `kT/(μg)`, so a 500 m asteroid's
is 430,000 of its own radii and Earth's is 0.13% of one, which hands the large
multiple to the wrong body. The Hill radius gives 495 radii to the asteroid and
235 to Earth, and stays out of the way where it must — 24.3 m for a 1 km forest
patch — so D6's walk-off-a-patch is decided by geometry exactly as D6 says. An
atmosphere needs no term of its own: an envelope a planet holds is matter in the
node, and `matter.radius` grows with it.

**And a third length**, because `matter.radius` is the *equivalent uniform
sphere*: a centrally concentrated draw legitimately reaches past it. Measured on
the ladder `drill_to` builds — seven promoted parcels at 1.0 to 3.6 of their
parent's radius and at 0.28 to 0.93 of what the parent's other contents reach.
The first implementation re-homed all seven and the ladder came apart in four
frames. A node has left when it is beyond *everything else its parent holds*.

**The split's gate was the other decision.** Connected components alone is a
property of the sample count rather than of the node: the linking length is the
mean spacing, a concentrated profile's outskirts are sparser than the mean, and
isolated bodies fall out of every node in the engine — three new nodes in ten
frames on a planet nobody had touched. The rule is that **one component holding
the bulk means one region**, applied twice, because no majority also describes a
node that has come apart into *many* rather than two. One holds the majority,
one region; two hold it between them, two regions; neither, one region that has
spread, and the radius follows it.

Two corrections landed with it, and a third the phase found:

1. **The orphan.** Promote a limb out of a tree, damage the tree, and the limb
   was still `alive` with `parent` pointing at the tree while the tree's
   `children` array was empty — unreachable, never freed, still scheduled.
   `Tree::shed_children` folds each one back the way `coarsen` does, and every
   path that discards a body list goes through it, `refine` included: the wire
   format writes `children` and no bodies, so a reloaded node came back
   unmaterialised *with* children and the next refinement wiped them.

2. **A save summarises before it writes.** `Tree::settle` is `coarsen` without
   the destruction and `World::view` takes `&mut self`, which makes it
   impossible to obtain a `WorldView` of a world whose matter is out of step
   with its own detail.

3. **Chasing that found two older defects the 2.35x10^-8 was hiding.**
   `Tree::sum_conserved` dropped `external_potential`, `cohesive_binding` and
   `chemical_energy` for every *materialised* node, so a node's energy changed
   the moment it materialised — on the reference galaxy that is the dark halo's
   -3.861x10^48 J, which is the entire 2.35x10^-8. The real staleness is
   10^-11. And **a stand-in `Body` cannot carry what its child is holding**: a
   parent summarised from a body list read high by the child's binding, and its
   own stand-in carried the inflated figure one level further up. Both fixed;
   `Tree::unrepresented` is the second.

**Scheduled out of this phase rather than left**, each with its measurement:

- **A 52/45 separation stays one node.** The majority rule's boundary sits
  inside the working range — halves of a real draw land anywhere from 50/50 to
  70/30 — so a cloud in two clumps at 52.4/45.0 is still one region until the
  shares cross or one clump leaves the other's volume and the crossing takes it.
  The alternative measured cleanly (the second component is at least half the
  first: 0.86 and 0.98 for two real bimodal clouds against 0.047 and below for
  every fresh draw, a factor of eighteen) and was declined because it is a ratio
  the plan does not state. Revisit when something built on the split needs the
  uneven case.
- **Sideways lands in Ground, as D16 says.** The mechanism is built and tested —
  a crossing into a place that is still one of its parent's bodies promotes that
  body to receive it — but nothing tiles a surface yet, so the case that
  exercises it in anger is Phase 4's.

**Phase 4 — Ground.** *Was Phase 2.* Cubed-sphere parameterisation, patches as
`Program::Terrain` nodes, refinement and coarsening on approach, **sideways**
handoff by `reparent` (the trigger now being Phase 3's), planetary gravity, and
terrain as an editable deviation over a derived base (§4.3) along with §5's decay
machinery.

**D11's remaining columns land here, and "remaining" now means all of them.**
Phase 2's item 4 said the material columns were pulled forward, and what
actually landed is a *measured path that takes precedence with the tabulated
column as fallback*: `Material::measured` reads a node's mixture and
`Morphology::density` measures an assembly's parts, but `density`,
`energy_density`, `substrate`, `material` and `maintenance` are all still on
`Program`, one value per variant. Nothing was removed. That is the honest state
and this is where it is fixed, for the reason the phase already gave: a derived
erosion rate cannot coexist with a tabulated one, and `maintenance` is the
tabulated per-species decay rate §5.2 says must be derived.

**Two measurements from Phase 2 land here too**, because bedrock and terrain
are what make them bite:

1. **Griffith on a grain is not Griffith on the worst flaw** — bedrock comes out
   77x low. The flaw scale is solved from the formation conditions and gives
   the *typical* grain, where a real rock fails at its worst joint, and the
   worst flaw in a large piece is much larger than the typical one. It needs a
   flaw-size *distribution* and a weakest-link argument over the piece's
   volume rather than a single length — which is a `PHYSICS.md`-weight decision
   and is why it is scheduled rather than done. Terrain is the first thing
   whose strength has to be right at more than one size.

2. **Flatness, on a generated surface.** `Hull::slab` closed the assembled half
   in Phase 2 — an assembled part states its half-extents and presents a filled
   box, flat to 10^-12 m across a 1.2 m panel. A grown or coursed structure
   still emits one capsule per member, so a masonry wall is a row of beads with
   a 0.169 m scallop between them. D18 says a generator never infers a
   decomposition, which rules out a grouping pass over an existing member list:
   the answer is for the generators that lay down flat things — `Wall`,
   `Tower`, `Terrain` — to emit slabs directly, the way an assembly does.
   Terrain is where it is first load-bearing rather than cosmetic, because
   something has to *stand* on it.

*Done when:* an observer descends from orbit to a square metre of any planet in
any scenario, travels ten kilometres across patch boundaries, and the terrain
behind them regenerates bit-identically. **And:** a mark drawn in a surface is
gone once the flux over it has had time to take it, while a cut that carried
material away is still there a year later, with neither having been tagged as
important when it was made — *erosion-driven rather than tide-driven, because
water is not here yet; the tidal version is Phase 5's.* **And:** a loose ball of
suitable matter, put in orbit around a star and left alone, ends up a planet,
and the run can be watched as it happens rather than only asserted about.
**And:** `morph::Program` carries no column that is a property of a material or
a measured environment; a boulder and a cliff face of the same rock have
strengths that differ by size the way real ones do; and something stands on a
coursed wall without sinking into the gaps between its blocks.

**Three of those four clauses are met and the fourth is not, and the phase was
closed with it unmet by the owner's decision rather than by it being finished.**
Recorded here because a done-when reported met with a caveat attached is exactly
the quiet deferral `CLAUDE.md` names, and this is the alternative to it.

```text
descend, ten kilometres, regenerate identically     met
a mark goes and a cut stays, nothing tagged         met as written
a loose ball becomes a planet, watchable            met
Program carries no material or environment column   NOT MET
  a boulder and a cliff face differ by size           met
  something stands on a coursed wall                  met
  the columns themselves                              fails
```

**And the fourth clause was not reachable in this phase**, which is why it is
recorded rather than rescheduled. `design_flow` is the only one of the five
that is unblocked — it is a six-variant table of a fluid density and a gust
speed, which is precisely "a measured environment", and the measurement now
exists on `Environment` and is simply not wired to the one consumer that reads
the table. The other four each want a law the engine does not have, listed
below. Wiring `design_flow` alone would not have closed the clause.

**Left open by the same decision**, and not to be read as forgotten:

- `tests/accretion.rs` runs at a frame budget where the scheduler starves, so
  the planet it derives differs between runs — frame 76, 86 and 87 across three,
  with the radius moving 5% and the temperature 9.7%. It is reproducible to the
  bit at a budget where nothing is deferred. Its assertions are loose enough to
  pass either way, so it is green while the figure it prints is a property of
  the machine.
- The same test prints a size taken from the measured spread beside a density
  and a surface gravity taken from `matter.radius` — 6.7810e6 m and
  1743 kg/m^3 in one sentence, which for 6x10^24 kg cannot both be true.
- A body leaves the sampler with a temperature and an internal energy that
  disagree. See `BACKLOG.md`; the convention was single-sourced into
  `state::temperature_of` and the behavioural half was measured, found to move
  the reference world's root energy by 16x, and backed out.

**Four of those clauses were the owner's rather than this document's**, and
they are recorded here because they change what the phase is. The terrain
morphology is *a generated program* rather than a `Program::Terrain` variant
with geometry on it; the flaw population is intragranular, bounded below by the
critical nucleus; the erosion clause replaces the tidal one, which moves to
Phase 5; the accretion clause is new, and so is the requirement that it be
watchable. Two more arrived while the phase ran: a floor plate belongs in the
general solver with a generated program rather than in a `Tower` type, and
**there are to be no hardcoded plans** — an actor designs and places outputs,
the engine assesses what that produced and writes a program for it, and the
program is *a function of the current and historical data* derived from the
axioms rather than engineered.

---

### What Phase 4 measured

```text
a vector between frames    9.8200 m/s2 along the node's own -z, oriented
a test that is watched     a cloud of 256 bodies covers 0.02-0.90 of the frame,
                           where the old path covered 0.000
flatness, generated        a 2.172 m wall's rest height varies 0.0000 m against
                           0.2991 m as capsules; a patch's columns cover 1.0000
                           of their cell against 0.2848
Griffith on the worst flaw bedrock 0.91 of the retired table, not 77x low; all
                           eight presets within 2.7x with no exception by name
a program is generated     five habits, sized as they state: tree 1.44x, coral
                           1.53x, tower 0.89x, wall 0.76x, settlement 0.95x out
                           before, 1.000x after
ground                     a whole planet's surface is 296 B of rule and 0 B of
                           detail; orbit to 0.55 m in 9 levels; 9.7055 m/s2 at
                           0.092 degrees off its own down; ten kilometres of
                           walking crosses 41 patches and stays within 2.1 m of
                           6.4098e6 m; look away and back, worst displacement
                           0.0e0 m
a planet from origin       a ball of 6.000e24 kg and 2.0000e7 m fell in for
                           1.000e5 s and became a planet at frame 86: 6.7810e6 m,
                           1743 kg/m^3, 4.564 m/s^2 at its surface — filmed
a layout derived           molten silicate froze through 1845 K at t = 3420 s
                           and laid down 1.662e-2 m grains; a 0.25 m ball
                           4.53e-3 m, a 4 m ball 6.09e-2 m; a rock that was
                           never molten gets no layout at all
forgetting is a decay      a 0.10 m mark 2 cm deep, 6.0000e1 /s, half-life
                           0.0116 s, gone; a channel that took 34.6 kg still
                           0.3000 m deep after a year of the same flux
one column retired         `substrate` measured off the node's own feedstock
```

**Three of Phase 2's measurements moved**, and the reason is a defect this
phase found rather than a change of mind: packing was being measured against a
node's bounding sphere, and a slab much wider than it is deep is nothing like
its own sphere — a patch of ground presented rock at 60 kg/m^3. Measuring a
formation against the volume the recipe states fixed it and moved the box:

```text
struck at 20 m/s      utilisation 0.50 -> 0.07, nothing comes off
struck at 700 m/s     utilisation 607  -> 80.87, two panels become nodes
the seam decides      mortar 49.5/cellulose 1.15 -> 6.60/0.23, 43x -> 29x
```

**What the phase could not finish, each measured rather than asserted.** None
of these is a coefficient waiting to be picked; each is a law the plan names and
does not supply.

- **An uncemented aggregate has no derived strength.** §5.2 promises wet sand
  in hours as well as granite in millennia from one expression. Granite it
  gives; sand it does not, and the expression is not why: a poured pile of dry
  silica comes out of `Material::measured` at 3.26e7 Pa in tension, against the
  4.5e3 Pa water at 3 m/s can press with and the 3.8e2 Pa of air at 25 m/s.
  Every solid the engine measures is a bonded one and `Formation::Deposited`
  scales strength by the packing squared, which is Gibson and Ashby's cellular
  solid and assumes the cell walls are joined. What is needed is a tensile
  strength for a granular aggregate — zero at zero cementation, rising from the
  jamming point `RANDOM_LOOSE_PACKING` already names — and that is
  `PHYSICS.md`-weight.
- **`maintenance` has no law.** Both of the engine's candidates were run against
  it. Erosion gives exactly zero for a tree in wind (5.16e7 Pa against 245 Pa).
  Thermal degradation, attempt frequency from the lattice against the cohesive
  energy per atom, gives cellulose 1.6e-46 /yr against the column's 0.02 /yr —
  forty-four orders out, and no attempt frequency closes that. A tree's upkeep
  is metabolic, which is a property of being alive rather than of cellulose.
- **`energy_density`** is blocked on formation enthalpies, as `morph.rs` already
  recorded: it measures how far uphill the making pushed the material against
  its feedstock, and the engine has cohesive energies and nothing to difference
  them against.
- **`density`** is not recoverable: a deposited solid's porosity cannot be read
  back from a node's bulk density once the node contains void, and sizing a
  recipe from a density that the recipe's own size determines is circular.
- **`material`** is already a fallback — `Material::measured` takes precedence
  everywhere — and what is left is the answer for a node whose mixture nobody
  has stated. Removing it means such a node has no material and therefore no
  recipe, which is the second axiom applied honestly but is a change to what
  planting means rather than a column deletion.
- **A planet stops at random loose packing**, 1743 kg/m^3 rather than Earth's
  5514, because what compacts a planet past the packing its own grains jam at is
  an equation of state for a solid, which is Phase 5's and is scheduled there.
- **Sideways handoff across a patch edge** was not exercised in anger. The
  mechanism is Phase 3's and the tiling is now here, so what is missing is the
  scenario rather than either piece.

**Phase 5 — Water.** *Was Phase 3.* The five pieces §4.3 names, in dependency
order: a free surface; a liquid equation of state, so `pressure()` stops
returning 4x10^8 Pa for a bucket of water; weakly-compressible SPH; boundary
conditions against arbitrary geometry — **much cheaper now that geometry
exists**; and multi-resolution transport.

**Thermal conductivity lands here too.** D3 names the law and supplies no
coefficient, and its trigger — two touching things reaching the same temperature
— is this phase's free surface. D17 unblocks the choice: the
Einstein-Cahill-Pohl minimum conductivity needs a number density and a sound
speed, which `Matter` already has, and with a mixture on every node the
coefficient can differ by *phase* rather than being one guess across solid,
liquid and gas.

*Done when:* **the beach test passes.** **And** the tidal half of Phase 4's
deviation clause, which moved here because it needs water: a squiggle drawn in
sand is gone by the next tide while a channel that redirects drainage is still
there a year later. Phase 4 built the mechanism and the conservation criterion
that separates the two; what this phase supplies is the tide, and the granular
strength that lets sand be sand.

*Decided by the owner — a node turns by an offset from its parent's.* Ground
is pieces held by gravity against stiffness (the owner's decision for this
phase), and making them hold showed that the engine read a node's turning as
its angular momentum over `0.4 m r^2`, a uniform sphere of its radius. A face of
a turning Earth is a slab: promotion gave it 23x the planet's rate from its
stand-in's radius, the sampler drew its pieces at 0.63x, and they slipped over
the turning ground at 5.6 to 8.2 km/s. `Motion::compose` had always declared a
node's facing and turning as offsets from its parent's; nothing used it for
turning. Asked, the owner chose the offset: `Tree::facing` and
`Tree::angular_velocity` compose up the whole chain, root included; a part of a
structure is promoted with no turning of its own; a structure is drawn at its
turning and placed at the turn it has reached (`Tree::drawn_turn`); and angular
momentum that arrives turns a node by `dL / I` (`Tree::turn_by`) — the one place
the sphere's inertia is still used, and an approximation there for anything not
round. Measured after: a redrawn face is 1.5e-8 rad from where the ground
turned it after six hours and its pieces slip at 2.6e-4 m/s; a face solved
under air rings at 8.1 m/s after a day, once its pieces pull each other exactly
rather than through a Barnes-Hut tree whose error forced the ringing to 22.8.

The same work found the composition order reversed in `Tree::axes_from`,
`Motion::compose` and `Tiled::render_on_sphere` — `a.then(b)` applies `b` first
— with the recipe's error cancelling `axes_from`'s, which is why ground was
right; each is now right on its own. A child's `spin_rate` changed meaning, so
`FORMAT_VERSION` is 22.

*Decided by the owner — ground carries its weight as a stress between
neighbours, along the pieces' current line.* With the world's books
counting a promoted child's motion, a turning Earth with one face promoted
moved its angular momentum by 4e-7 in six hours, because each piece's support
was a fixed force. The owner chose a stress between neighbours
(`ground::stress`): what holds the whole comes off as one rigid acceleration,
and the rest — no net force, no net torque — is a tension or compression on
each spring, solved by least squares, which the springs carry to 1.3e-16 of
the need on the Earth and 6.5e-17 on a face. Shear diagonals were added to a
patch's lattice (`recipe::Touch::Across`). Building it found five more
things, each fixed with its measurement: a held patch's pieces sloshed against
the patch (2.5 m/s, then 3e29 kg m^2/s of twist) until what holds them is what
keeps their centre of mass and their turning with it (`Ground::held`); a held
ground passes a push on to what holds it (`take_reaction`); a planet's ground takes
a push with the turn it makes about its bodies' centre of mass; the fluid's
reaction is to the whole real force on what it holds, weight included, because
gravity is a field and pulls nothing back; and `Tree::place` now adds what it
places to the mass of everything holding it.

Which line the stress acts along was the owner's too, and the answer was the
pieces' current line — central, so exact — with the buckling it brought
found and removed rather than traded away. Each cause was measured with the
face's full Jacobian, finite-differenced from the solver itself:

- the least-norm stress spread each cell's weight sideways and put the
  face's surface into compression: **least strain energy** instead
  (Menabrea), solved exactly by its dual, because conjugate gradients let in
  self-stress at 2000 times what a spring carries;
- one substrate body under a face left its corner cells resting along a
  line mostly across the face: **a column under each cell**
  (`Tiled::render_on_sphere`), with **shear diagonals** between the two
  layers sized `G A / L` over the face they shear across;
- the floor rested on nothing: **each floor piece bears its stack**, and
  **rests on a foundation**, the rest of its planet (`Ground::foundation`);
- the pieces of a patch pulled each other as points, a cell and the column
  under it with the cell's whole weight: **a patch's pieces pull smoothly**,
  as its loose contents did; a ball keeps exact pairwise pull;
- the patch's pieces were weighed by flat area where they cover solid angle:
  **every piece weighs its shell** (`Tiled::volume`), which also took the
  observer at the bottom of Phase 4's descent from 9.7055 m/s^2 at 0.092 deg
  to 9.8138 at 0.001 against a closed form of 9.8200;
- the support was turned to where the planet had been solved to rather than
  where the patch's contents were (`Tree::drawn_turn_at`);
- the air's push on its planet was kept on the face, whose carry turned it
  with the planet: it goes to the planet's own bodies.

Measured after: a turning Earth with one face promoted holds its angular
momentum to 1.8e-15 over six hours; the face, solved every frame under air
for a day, slips over its ground at 2.4e-3 m/s at worst, and the world's
angular momentum moves 1.3e-8 and its momentum 1.8e-4 of the air's.
`FORMAT_VERSION` is 23, for the patch layout.

*Decided by the owner — what crosses between the coarse ocean and water drawn
as parcels is one derived wave train.* The ocean holds its sea as an energy
and a heading, so what a patch of shore meets at its edge is the one wave that
state says (`ocean::Train`): height `H_s / sqrt 2`, which carries the sea's
energy exactly; length from the ocean's limiting steepness; period from the
gravity-capillary dispersion relation; Airy's kinematics; shoaling by energy
flux to McCowan's limit. The edge itself (`open_edge`) is where the region's
floor ends, measured off the floor, and three things cross it: the sea's push,
as parcels of the sea beyond the edge that the region's parcels feel and that
feel nothing back (`hydro::Ghosts`); water leaving, over a column the floor does
not cover; and water arriving, at an empty site just inside the edge under the
sea's surface. Building it found two older defects in how water meets a
floor, both fixed with their measurements: a floor of generated ground is
thousands of columns, and **each wall was counted as a whole plane** in a
parcel's density and its spring — twenty floors' worth under a parcel on
ground, a parcel flung at 1.2e5 m/s in the first substep, where now one face is
counted once and more than one is integrated over the solid itself
(`hydro::inside_walls`); and **a wall's dashpot took momentum nothing
reported**, so the momentum a node's contents gain from outside is now in
`SolveReport::outside`, and with the edge off a patch of shore's world
momentum moves by exactly it, to 4e-5 kg m/s.

*Decided by the owner — the ocean becomes a child node of its planet.* The
edge's books would not close against the planet: an Earth's bodies are
7.5e23 kg moving at km/s, so a 3 kg parcel and a 50 kg m/s push round to
nothing in them — measured, the planet's free bodies took exactly zero of what
crossed, and the world's books drifted by all of it. Asked, the owner chose a
ledger on the condition that **the ocean is treated as a normal node: there
are no objects other than nodes and bodies**, and then chose that the ocean
becomes a child node of the planet — a shell whose `Matter` is the sea's
water, with the cell grid as its description — so that water crossing into a
patch of shore moves between two nodes like any other transfer, and the
ledger is the ocean node's own matter.

Built, the node's matter could not be the ledger either: an Earth's sea is
1.4e21 kg, which moves in steps of 2.6e5 kg, and its heat in steps of 2e11 J.
So the sea node carries its own books beside its matter (`ocean::Account`,
counted by `Tree::total_conserved`), which is the ledger the owner allowed,
held by a node. What it gives and takes goes there: water across a patch's
edge, the sea's push along it, and the wind's stress, which used to go into
the planet's bodies. Measured over ten solves of a patch of shore: 105 parcels
in and 78 out, the water +90 kg and the sea's account -90 kg exactly, and the
momentum across the edge (300 kg m/s) held by the account to 8.7e-13, with the
world's momentum moving by the outside push alone to 8.2e-13. Four rulings
inside the decision:

- **A sea is assessed only over ground** — once the planet's surface or its
  frozen layout is written — because a surface written afterwards redraws the
  planet's bodies under a sea already taken out of them.
- **It is never drawn as bodies** (`Tree::refine`); its cells are what it
  holds. A redraw of its planet (a reload) keeps its slot and takes its water
  back out of the fresh draw.
- **Its planet's solve leaves it out**, and it shares the pushes its planet's
  contents take: solved as the point mass its stand-in is, an Earth's sea was
  thrown 2.8e7 m out by eight lumps moving at 5 km/s and left its planet.
- **It does not radiate apart from its planet**, whose surface is its own.

A planet with a sea is therefore never collapsed: a node holding a child
cannot be. `FORMAT_VERSION` is 24, for the account.

*Decided by the owner — water over a patch of shore is nested shallow
water, not SPH.* With the sea's books closed, the SPH edge itself would not
behave: under a still sea a patch of shore churned (79 parcels out and 45 in
within 0.08 s, parcels at 4 m/s) and its water surged to twice its depth and
out again within half a second, because an open boundary in weakly
compressible SPH has nothing to absorb what the region sends back; and 450
parcels at 12.6 cm cost 0.5 s of computing for 0.02 s of world, where the
beach wants 1e5 parcels at 1 to 5 cm. Asked, the owner chose a height field:
the water over a patch of ground is the same shallow-water equations the
ocean uses, at the patch's own resolution, on the patch's own columns, coupled
to the ocean cell by what crosses the edge. SPH stays for water that is not a
sheet — a bucket, a splash. Plain shallow water does not disperse short
waves; a Boussinesq term that would is a further decision, put to the owner
with this phase's close.

Built (`shallow.rs`), the sheet is a node like the sea: a child of its patch
whose matter is exactly its water, never drawn as bodies and left out of its
patch's solve. Its bed is the patch's floor measured column by column down
the field at the floor's own resolution (`shallow::Floor`) — for ground, its
own columns — so a channel carved into the ground is a change in the bed and
nothing else. The scheme is first-order finite volumes with hydrostatic
reconstruction and HLL fluxes, which is well-balanced and keeps every depth
non-negative, with the log-law drag against the ground's own grain; the edge
is a characteristic boundary, the sheet's outgoing invariant against the sea's
incoming one, so what the patch sends back leaves and the sea's train comes
in. A patch that stands in a sea is laid a sheet the first time it is solved
after it changes (`World::assess_sheet`), and the water is the sea's, lent
through its account (`World::lend`). Measured:

- still water over two blocks, 1681 columns, 5 s: fastest 8.0e-16 m/s, mass
  exact;
- a dam of 0.4 m let go: 0.2816, 0.1818 and 0.0992 m at -0.4, 0 and +0.4 m
  after 0.4 s, against Ritter's 0.2788, 0.1778 and 0.0994;
- a 0.1 m swell through the edge of a flat patch half a metre deep: 0.0978 m
  high in its middle against the train's 0.1023, period 2.532 s against 2.531;
- on a patch of generated ground a third of a metre under an Earth's sea, 54
  by 54 columns: 903 kg laid, 976.247251 kg held a second later and exactly
  that lent, the sea's account off the sheet's momentum by 1.3e-13 and the
  world's momentum off the outside push by the same; the sea's 0.3 m sea
  arriving over the middle at 1.160 s against its 1.159, 0.152 m high against
  0.127.

The sheet's books close on mass and momentum; a first-order scheme carries
neither angular momentum nor the energy a bore dissipates exactly, and the
bed's drag is the only heat it books. The SPH open edge of item 5b was
removed with it. `FORMAT_VERSION` is 25, for the sheet.

*Decided by the owner — members of one structure are not tested for contact
with each other, and heat between them moves on the structure's own
conduction time.* The beach asks for real time, and a patch of shore cost
2.2 s of computing for 1 s of world, the sheet itself 1.6 ms of each 40 ms
solve. Measured, the rest was mostly one thing the question did not name:
the sheet's stand-in, as wide as its patch, made the neighbourhood index's
cells the patch's size, so finding neighbours among the patch's 2500 columns
took 16 to 18 ms twice a solve. A sea or a sheet is now left out of the index
(`Tree::neighbourhood`). Of what remained, skipping contact between joined
members saves about 6 ms a solve and the heat cadence (`L^2 rho c / k` across
the members' spacing, hours for sand) about 4 ms. A patch of shore under an
Earth's sea now takes 0.52 s of computing for 1 s of world.

Left open by it, to be put to the owner: heat between the sheet and the
ground under it. Pairwise, as a sphere, it was never right, and it now does
not happen at all; column by column in the sheet's own step is where it
belongs.

*Decided by the owner — everything is a node or a body*, now an axiom in
`CLAUDE.md`: no side table standing in for a region, no description of one
region living on another, no specialty node. Asked what that meant for the
sea's grid and the sheet's columns, the owner chose **nodes are just nodes**:
a node carries whatever description its fluid needs, and none is a different
kind of node. It follows, and the owner asked for both: **a planet's
atmosphere is its child node**, as its sea is, rather than a profile read off
the planet's gas pool; and **the method is not the sea's alone** — any body of
fluid is a node, and water standing on ground that no sea lends it, a lake or
a pond, is a sheet fed by the ground's own water. And **sand collapses where
nothing holds it up**: a cut in dry or drowned sand is steeper than the angle
its own grains rest at, and slumps.

*Decided by the owner — the beach is the Earth's own ground.* The beach test
had stood its sand on a patch placed at the sea's level as a node of its own,
with nothing under it; solved as part of its Earth, the sea buoyed it (800 kg
over its 0.6 m equivalent sphere is 884 kg/m^3) at 12 m/s^2 and the next solve
threw it 1,060 km down, turning or not. Asked, the owner chose the Earth's own
ground: a patch of it reached by `World::approach` under an observer at the
water's edge, held and turned as ground is, with the sheet on it. **Down is
relative to the parent**, the owner's statement of how the turn is handled: a
child's frame is its parent's, so a thing standing on a turning planet goes
round with it and nothing turns it by hand; a camera is linked to a node, and
an actor has a node the camera links to. **A body of liquid is a sheet where
shallow water is valid** — lying on a node's floor, and shallow against its
width — and particles otherwise, which is the criterion lakes take.

*Decided by the owner — a child's position is in its parent's axes.* Run at a
tide's pace, 300 s a frame, a patch of an Earth's ground 2.8 cm to a cell
cannot be stepped — its stable step is 1e-5 s — and a node nobody solves is
carried along a straight line at its last velocity: the beach was 2.4 km
underground after two and a half hours, and at five the chain tore and a
crossing re-homed it 169,000 km out. Asked how far "down is relative to the
parent" goes, the owner chose the whole of it: **every child's position and
velocity are stated in its parent's own turning axes**, so anything held
still in something turning goes round with it without being solved, and the
solvers of a turning node's contents answer to the frame's turning. The tree's
position arithmetic, gravity, crossings and the save all move with it.

Building it found five defects in how an Earth's ground is drawn, each of
which the eight-cell ground of Phase 4 was too coarse to show, and each fixed
with its measurement in its commit: the centre of mass of a patch integrated
by eight midpoints a side, 2e-4 out over a face and 1,377 m at the beach; the
radial centre of a thin shell a difference of fourth powers, 0.1 m out for a
shell 4.8 mm thick at an Earth's radius; cells drawn the face's mean width, so
the middle of a face was a lattice of slabs with gaps that the sampler filled
by making each 1.9 times as deep; the column under a cell fixed at the cell's
rest depth, so that a cut lowered the cell into its column and the surface did
not move; and a direction up taken from the patch's frame where the cell's
position is in its planet's, a quarter turn out on four of the six faces. The
stress solve went from dense to banded in a sweep order, 330 s to 2 s for a
patch 54 cells a side.

Three calls made inside the item, stated here rather than left in the code:
ground, and anything else that neither grew nor was built, is not proportioned
by the fully-stressed optimiser (`Morphology::proportions_itself`); a sheet is
laid only on a patch narrower than the ocean cell it stands in, because wider
than that the ocean's grid already describes the water; and the pieces of a
patch of ground are members joined by their rock, so they meet each other
neither in contact nor in the per-solve heat exchange, as a structure's
members already do.

*Decided by the owner — what does not turn with its planet is not its
child.* With a child's place in its parent's axes, a thing inside a spinning
planet's node that is not going round with it — a parcel of gas far out at
rest in space, a satellite, a rocket that has left the air — is carried
correctly, along its straight line in space, but it is stated in axes that
turn under it, and it is a child of a node whose frame it does not share. The
owner's rule: **a thing not turning with its planet is a child of a
non-turning node the planet shares with it**, and the split is what puts it
there. Asked what decides it, the owner chose **motion**, and the four calls
beneath that:

- **Motion is its own question and the majority gate does not apply to it.**
  `resolve_extent` separates a node only when no one component holds the bulk
  of its mass, because every draw sheds stray bodies at its edges — nine
  components on a 64-body planet. A lone parcel moving differently is a tiny
  component beside a planet holding nearly all the mass, so under that gate it
  never leaves. In a node that turns, anything whose motion is not the
  frame's leaves for the system node however small it is.
- **The frame's own speed is the scale.** Something moves with the frame when
  its velocity against the frame is under half the frame's speed where it is,
  `|omega x r|`: 465 m/s at an Earth's equator, so a thrown ball stays, a
  rocket at 11 km/s leaves, and a parcel at rest in space is off by exactly
  `omega x r` and leaves. One half is the point where it is nearer not turning
  than turning.
- **Only a node with a turn of its own asks it** — a spinning planet, not a
  patch of its ground, which turns only because its parent does. A ball thrown
  over the beach stays the beach's.
- **And only where that turn is a frame: the node is held by its own gravity
  into turning as one** — the owner's answer when building it found that every
  drawn node carries some turn, from whatever angular momentum its draw
  happened to hold: a galaxy at 1.3e-16 rad/s, the clouds down a ladder at
  1e-18 to 5e-4. Against a turn that small nothing moves with the frame, and
  asked of every such node, 19 nodes of the ladder `drill_to` builds left their
  parents in 25 frames and 12 system nodes were made. Measured as V/sigma over
  the node's own contents: the rms speed its turn gives them against the rms
  speed they have against it, a frame where the first is the larger
  (`World::turns_as_frame`). A cloud's turn is a statistic of its draw; a
  planet's ground goes round with it.
- **The system node is made on the first split**, between the planet and its
  parent, holding the planet and what left it, and it is folded back when it
  holds the planet alone again, as `merge` inverts `split_off`. Its mass is
  the planet's to within what left, at the planet's centre, so anything beside
  the planet in it feels the planet through its ancestor as the Phase 3 rocket
  did, with nothing changed in `gravity_at`.

*Decided by the owner — where rivers, runoff and rain go.* The play space has
named them since §4.3 and no phase scheduled any of them. **Runoff rides with
lakes in this phase**: it is the sheet on ground fed by water arriving on it
rather than by a sea at its edge, which is what lakes already generalise.
**Rivers go with the sideways hand-off across patch edges**, in Phase 9,
whose quadruped is that mechanism's first scenario; a river is the sheet
running downhill across many patches, and at a planet's scale it also needs a
coarse account of where the water drains, which §5.3 names and nothing yet
represents. **Rain is a phase of its own after Bodies**, Phase 10 — Weather:
vapour carried in an atmosphere node, condensation into drops that fall, the
drops reaching the ground under the air, and water entering sand.

*The tidal done-when, measured (`tests/tidal_beach.rs`, a year, filmable).*
A beach under a tide for 365 days: the day's drift is 0.41 m and the year
raises no crossing. **A channel that redirects drainage is still there a year
later**: the 5 cm cut slumps to its angle of repose when it is made (owner's
call: keep 5 cm and let it slump), 19.8 kg stays out, and the marks that
remain do not move. **The squiggle clause is unmet, reported as such at the
owner's direction.** A squiggle is 15% of its amplitude (1.5 mm) after one
tide and gone within the year, but not by the next tide: bed flows of 0.3 to
0.5 m/s are below the grain threshold, the waves break at depth so a stated
wind does not change it, and what would erase it is swash on the beach face,
a law the engine does not have. **Swash goes on the plan for a later phase**
as the owner directed, **in Phase 10 — Weather**, the first phase to put water
on a slope from above.

Found and fixed on the way, each a mixed-instant or frame defect: the sea
cell read 14,400 s of turning away from the beach (`sea_around` took place and
facing at different instants); a ladder's field was taken with a chain
evaluated at one instant and offsets at another (`field_within_all`); a ground
piece's own pull did not turn with it; a child's mass growing 1% by the tide
sheet made a kid accelerate (`regrip` re-derives support from stress); and
ground held by nodes came out of a solve with a speed and ran away to 935 m/s
(owner's rule: held ground stays put).

*Open, not decided:* the beach wanders 89.6 m over its sea across the year
because the 7-piece Earth's ground flexes under the moon (the real solid tide
is 0.3 m); loose air in a lagging face gains about 2 m/s and leaves its face
within 41 days (the test takes the air away after the tide; the sideways
hand-off is Phase 9). Whether these go on the plan is the owner's call.

*Decided by the owner — stable things are clocked slowly, and an event wakes
what it concerns.* Asked how a lake could settle at one second per second when
its patch's ground rings at 1.6e-7 s (2.8 mm pieces), and so its clock crept
1.6e-6 s a frame, the owner stated the rule: **what is not moving and not acted
on needs no update, and something happening in a neighbouring node — a meteor,
an earthquake — brings it forward ahead of its queue**, which is a necessary
optimisation at a planet's scale, let alone a galaxy's. And **at rest means no
motion relative to its parent**. `World::at_rest` is that, measured: held
ground, balanced at its last solve (`Node::unrest` zero), nothing in it and
the node against its parent, turning included, moving a thousandth of its
smallest piece in the span, no sea acting on it, and nothing standing on it or
held in it but its own pieces. Such a node is carried to the world's clock and
not integrated, with the foundation's reaction still booked from a probe step.
`World::wake_around` marks what is at rest, and what is beside it and in it,
not yet measured, at an event; the next solve takes one step and measures it.
The first version of the rule broke five tests and each was a real condition
it had skipped (recorded in the commit): a bucket's water is not a lake; a
planet turns against its parent; a sea acting on a patch is an interaction;
what a node holds must be quiet; a woken node is not at rest. A lone Earth's
solve cadence measures 1.35e16 s, which is never, with its clock equal to the
world's every frame.

**Lakes and runoff, built.** Water standing on ground no sea reaches is a
sheet on the patch's own floor with a wall at its edge. `Interaction::Pour`
puts liquid on a node and everything above it; what stands is *measured* as the
liquid beyond what the ground's pores hold at its packing
(`World::standing_water`, the damp-against-drowned criterion that was already
there), and it is laid as a film over every column (`Sheet::arrive`), which the
slope runs downhill. `tests/lake.rs`: 382 kg poured on a basin in a 1.7 t
patch, 367 kg soaked in, 14.8 kg stood; the film that landed on 2,969 columns
ran into 1,303 of them, flat to 4.3e-7 m, volume 0.00895 m^3 for 14.80 kg,
unchanged a year on, with a film of it in `PHYS_FILM`. Rivers wait for Phase
9's sideways hand-off and rain for Phase 10, as decided above.

**Phase 5 is closed, with the beach test and the channel clause met and the
squiggle clause unmet by the owner's decision**, and swash scheduled in Phase
9. Two findings were left, **and went in `docs/BACKLOG.md` at the owner's call**
with their numbers and triggers: the beach moves 209.4 m over its sea in the
year (it was 89.6 m before the at-rest rule; both are the 7-piece Earth's
ground flexing under the moon, where a real solid tide is 0.3 m), and loose
air in a lagging face leaves it within about 41 days.

**Phase 6 — Chemistry.** *Inserted by the owner during the program phase, and
ahead of it: the program moved to Phase 7 and every phase after it down by
one.* What a substance is — its density, the temperatures at which it boils
and melts, its dipole, how it expands — derived from what it is made of, and
right before anything is drawn from it. The program's first item was the
chemistry its picture stands on, and that item grew from fixing one density
into deriving a substance from its electrons (E1 to E12 below), which every
later phase stands on. So it is a phase of its own; the program's decisions
are unchanged and wait for it.

*What it covers:* items 1 to 9 and 11 to 13 below, and the electronic-structure route the
owner chose for deriving them. The optics law (item 10) stays with the
program, which is where light is modelled; it will draw on this phase's
in-molecule polarisabilities (E6).

*Done when:* the owner's to state. The natural one is E8's: the 45 molecules'
densities and boiling points reproduced without a coefficient fitted to them,
which retires the fitted laws of items 1 and 2, with items 3 to 9 each met or
decided.

**It began as the program's first item, by the owner's
decision.** Drawing a thing as it looks needs what it is made of to be right
first, and measuring the optics law (below) found that it was not: water
derived at 1653 kg/m^3. The owner ordered the density fixed first, then the
boiling point, and then had **everything found on the way scheduled here, at
the start of the phase, ahead of the renderer**. In order:

1. **Density of a molecular substance — done.** The molecular branch of
   `analyse` multiplied the *uncorrected* sum of van der Waals spheres by
   0.62. It now removes each bond's overlapping caps (Bondi, bond length the
   sum of covalent radii) and divides by a packing. Against 45 molecules of
   measured density: 62% mean error and 134% worst before, 6.6% and 25% now;
   water 1653 -> 990 (real 998). `Properties::density_at(T)` and a stored
   `expansion` carry it across temperature (a liquid by the packing's slope, a
   crystal by Gruneisen), and every consumer prices a pool at its matter's own
   temperature. **But the packing has two fitted coefficients** (0.0425 per
   O-H, 0.222 per unit of `T/T_b`) and so carries the same objection as item 2.
2. **Boiling point — fitted, and the owner has flagged that as a deviation
   from the axioms.** `T_b = 139.7 sqrt(N) + 79.0 H_O + 25.6 H_N + 54.4 P +
   42.2 W/N`, five coefficients fitted to the same 45 molecules: 6.1% mean,
   25% worst in-sample, 7.1% and 27% left-one-out, against the previous law's
   35% and 112%. **Investigated; the derivation is proposed below and the
   choice is the owner's.**

   *Why the boiling points were wrong.* Thermodynamics fixes the structure:
   a liquid boils where its vapour pressure is one atmosphere, so
   `T_b = dH_vap(T_b) / dS_vap(T_b)`, and any law has to supply both. Split
   with the measured `dH_vap` of the 45 molecules, **90% of the original law's
   (squared log) error is in the enthalpy** (biased +45%) and 10% in the
   entropy: Trouton's constant alone is within 4.2% for the non-associated
   molecules. The enthalpy was wrong for four reasons, each visible in the
   residuals: dispersion was priced by *mass* (carbon tetrachloride +163%,
   chloroform +113% — chlorine is heavy and not correspondingly
   polarisable); hydrogen bonds were counted per *donor*, but a bond needs an
   acceptor, and nitrogen has one lone pair for three N-H (ammonia +141%,
   the amines +86 to +100%); the dipole term used a derived dipole that is
   itself wrong (item 6); and `dH_vap` was treated as a constant, where it
   falls as the liquid expands towards its boiling point. The fitted law
   that replaced it has the same structure with coefficients set against
   the answers, which is why it is accurate and why it is not derived.

   *What a derivation is, tested at four levels, no constant fitted in any:*

   ```text
   dU_vap derived / measured                           hydrocarbons   CCl4      carbonyls
   continuum of atoms beyond vdW contact (analytic)    4.2 - 6.7x     1.16x     2.5 - 3.3x
   whole molecules as spheres (analytic)               0.56 - 1.30x   0.31x     0.45 - 0.52x
   liquid sampled (Monte Carlo, engine's conformers),
     free-atom London C6, contact at vdW radii         4.2 - 4.9x     0.90x     -
   the same, atoms scaled by the share of their vdW
     sphere not buried in bonded neighbours            2.1 - 3.3x     0.65x     0.93 - 1.13x
   ```

   The two analytic routes bracket the truth from opposite sides, which says
   the *shape* of the molecules and the *structure* of the liquid matter and
   cannot be had in closed form; sampling the liquid is the right machinery.
   What sampling cannot fix is the input: an atom's polarisability, its
   dispersion coefficient and its size **inside its molecule**. Free atoms
   overbind hydrocarbons fivefold while getting carbon tetrachloride right,
   because a bonded hydrogen loses most of its polarisability and a bonded
   chlorine almost none; methane's measured polarisability is 2.59 A^3
   against 4.43 summed over its free atoms, and its measured C6 77 eV A^6
   against 186. A purely geometric correction halves the error and no more.
   Those numbers are properties of the molecule's **electron density**, and
   an element table cannot supply them to better than a factor of two to
   three.

   *The derivation proposed.* Once per substance, when it is interned:
   (1) the molecule's electron density from an electronic-structure
   calculation (Hartree-Fock or density functional, minimal basis is enough
   for this purpose); (2) that density partitioned among the atoms
   (Hirshfeld), giving each atom's in-molecule volume, hence its
   polarisability, C6 and radius (Tkatchenko-Scheffler), and its charge and
   higher moments (so hydrogen bonds and dipoles come out of electrostatics
   rather than being counted); (3) the liquid and its vapour sampled with that
   site-site potential, liquid-vapour coexistence giving the vapour-pressure
   curve, hence `T_b`, `dH_vap`, the density at every temperature and the
   expansion, all from one derivation and stored as the substance's
   shortcut. This would retire the fitted density packing of item 1 as well
   as the fitted boiling law, and items 3, 4 and 6 fall out of the same
   calculation (a solid is the same potential sampled colder; the dipole is
   a moment of the same density). It needs an electronic-structure solver,
   which the engine does not have (`solvers/quantum.rs` covers measurement,
   tunnelling and radiation, not bound electrons in molecules) — a
   `PHYSICS.md`-weight addition. Published force fields derived this way
   reach about 5-10% in `dH_vap` and a few per cent in density; that figure is
   from the literature and has not been reproduced here.

   **The owner chose the electronic-structure route**, and with it:
   **density-functional theory with a non-empirical functional** (PBE: built
   from exact constraints, not fitted to molecules); **a basis the engine
   derives itself**, by optimising an even-tempered Gaussian set against the
   free atom's energy, once per element, rather than a published table;
   **run in the core crate when a substance is interned**, stored on the
   substance and persisted, so the crate stays dependency-free and wasm-built;
   and **every element the element table has**, to Z = 94.

   *Built in stages, each with its own measurement:*

   - **E1, the numerics.** Dense symmetric eigensolver and generalised
     eigenproblem; Gaussian integrals of any angular momentum (overlap,
     kinetic, nuclear attraction, electron repulsion; McMurchie-Davidson);
     the Boys function. Done when the integrals reproduce closed forms (a
     single Gaussian on hydrogen, `E = -4/(3 pi)` Ha at its optimum) and are
     invariant under rotation.
   - **E2, the grid.** Atom-centred quadrature (Becke's partition, radial
     and angular rules generated rather than tabulated) for the
     exchange-correlation integral. Done when it integrates a molecule's
     electron count to 1e-6.
   - **E3, Kohn-Sham.** Self-consistent field with LDA, then PBE, with
     convergence acceleration. Done when free-atom total energies match
     published reference values for the same functional to 1e-4 Ha
     across H to Ar.
     *Status:* the self-consistent field, LDA and PBE, spin-polarised, agrees
     with an independent implementation (PySCF with libxc) on the *same* basis
     to 1e-8 Ha for H, He, Be, N and Ne and to 4e-7 for water. The clause
     against published basis-limit energies is checked at E4, since it is a
     property of the basis. **Found:** water takes 13-38 s, nearly all of it
     the exchange-correlation grid rebuilt every iteration (310 000 points at
     full accuracy); molecules of the 45-substance set's size need screening,
     pruned grids and density fitting before they are practical, and the
     test suite's cost has to be watched as this grows.
   - **E4, the derived basis.** Per element, even-tempered exponents optimised
     variationally on the free atom and stored. Done when the atoms' energies
     converge as the set grows, and a molecule's energy is within a stated
     margin of the basis-set limit.
     *Status, met:* H to Ar each derive their basis from the free atom and
     reach the basis-limit PBE energy to 1.7e-5 Ha (references: PySCF with
     large even-tempered sets), with every ground-state spin Hund's and the
     shell structure (s to Be, s+p after) discovered rather than stated.
     Polarisation functions come from the atom's response to a field (dipole)
     and to a field gradient (quadrupole). Occupied shells are contracted into
     the atom's own orbitals, with diffuse primitives freed until the ions
     (+-1/2 e) agree to 1e-4 Ha; contracting the polarisation sets too cost
     0.8 mHa at a 1% tolerance and nothing at 0.1%, so they stay free. Density
     fitting with an auxiliary set derived from the exponents' products,
     capped at the molecule's highest angular momentum, is 1.8e-7 Ha from
     exact Coulomb. **Margin:** at least published quadruple-zeta quality —
     H2 -1.16654368 against aug-cc-pVQZ -1.16654088 and aug-cc-pV5Z
     -1.16667410; water -76.38748642 against -76.38610 and -76.38791. Water
     went from 709 s to about 70 s on the way (screened and batched
     exchange-correlation, core-pruned grid, convergence on the commutator).
   - **E5, molecules.** Analytic gradients and geometry optimisation, which
     replaces `embed` (open rings, short bonds). Done when bond lengths of
     the 45-molecule set match experiment to a stated tolerance.
     *Status:* forces are analytic and every term was checked against its
     own energy; `electrons::molecule` assembles a molecule from its elements'
     derived bases with a starting density made of the free atoms', and
     `relax` follows the forces (BFGS, trust 0.3 bohr). Water started at
     r(OH) 1.05 and 0.90 A, 115 deg, and relaxed in 7 gradient evaluations to
     0.9702 / 0.9700 A, 104.13 deg. PBE at aug-cc-pVQZ (PySCF, pyberny) puts
     it at 0.9691 A, 104.20 deg, and experiment at 0.9572 A, 104.52 deg — so
     the engine is 0.001 A and 0.07 deg from its own functional's answer,
     and the functional is 0.013 A from experiment. **Not met:** the
     tolerance is not stated (PBE's own error against experiment is larger
     than the engine's against PBE, so it decides what "match" can mean),
     and the cost is 1080 s for water with a second job sharing the machine;
     the 45-molecule set at that cost per atom is hours to days.
     *Where the error is:* at PySCF's geometry the engine's force is 1.0e-3
     Ha/bohr whether the grid is 70/16 pruned or 100/24 full, so it is not the
     grid. *Corrected:* this was first put down to both optimisers' stopping
     thresholds, which was wrong — with PySCF's thresholds at 1e-5 its
     optimum stays at 0.96912 A, and the engine stopped at a residual worth
     1e-4 A. PySCF given the engine's own derived basis computes -1.08e-3
     Ha/bohr there (the engine -1.01e-3); aug-cc-pVQZ -2.7e-5 and
     aug-cc-pV5Z +1.2e-4. So the engine's PBE is right and **its derived
     basis puts the bond 0.10% long**: an energy between quadruple and
     quintuple zeta (-76.387738 against -76.386477 and -76.388278, exact
     Coulomb), but a force 40x further from zero than quadruple zeta's,
     because the basis was derived on the free atom's energy and that does
     not converge a bond. PBE's own basis convergence (PySCF, water, r A /
     angle): cc-pVDZ 0.97701 / 101.67, aug-cc-pVDZ 0.97321 / 103.81, cc-pVTZ
     0.96970 / 103.53, aug-cc-pVTZ 0.97027 / 104.16, cc-pVQZ 0.96873 /
     103.91, aug-cc-pVQZ 0.96912 / 104.19. Against
     experiment the functional dominates, measured in PySCF on the same
     water (r A, angle deg): PBE 0.9691, 104.20; PBE0 0.9578, 104.79; SCAN
     0.9585, 104.92; CCSD(T)/aug-cc-pVTZ frozen core 0.9616, 104.18;
     experiment 0.9572, 104.52. *Where the time is:* one step on an idle
     4-core machine is 135 s — the SCF 49 s (13 s building the fitted
     three-index integrals, 34 s exchange-correlation over 9 iterations) and
     the gradient 86 s. PySCF does the same step, density-fitted, in 4.6 + 2.3
     s on the same machine, so the gap is the implementation (about 20x), not
     the hardware.
     **The owner's decisions after this measurement:** speed first, because
     the 45 molecules would time out otherwise; **PBE** for the small
     molecules; **a tolerance of 0.1%** on bond lengths, to be verified
     against the boiling points it produces; and lattices and larger
     molecules later, scheduled after the small-molecule set rather than
     dropped. **Open, the owner's:** PBE is 1.24% long on water's O-H against
     experiment, so 0.1% against experiment is not reachable with PBE;
     against PBE's own converged answer it is (the engine is 0.11% off with
     the present stopping threshold).
   - **E5a, speed.** One water step measured by part (75 s in the run that
     was profiled): the fitted Coulomb force's three-centre derivatives 34 s,
     a second fit inside the force 7 s, exchange-correlation over nine
     iterations 20 s, the three-centre setup 7 s, the rest 5 s.
     *Status:* about 10 s a step (SCF about 7, forces about 3; this machine
     varies by 20% run to run), with the energy and forces unchanged except
     where a defect was found. Each change is in its commit with its number:
     three-centre integrals summed once per auxiliary component and shared
     across the bra (34 s -> 3 s in the force); the solve's fit handed to the
     force; exchange-correlation batches spread across threads interleaved,
     closed shells done once, products in a blocked kernel at the vector
     width's peak (bit-identical to the plain loop), and batches made by
     bisection (17,136 batches of 4.3 points -> 1,024 of 71); the metric
     factorised by pivoted Cholesky (3.1 s -> 0.3 s); same-atom force
     quartets skipped, since they cancel exactly.
     **Found on the way, and fixed because the force test failed on it:** the
     fitted Coulomb energy, written `1/2 b.c`, scattered by 2.2e-7 Ha at a
     fixed density, which was the "energy noise" recorded at E3/E5. The
     robust form `b.c - 1/2 c.V.c` scatters by 1e-12, the force was always
     its derivative, and the force test is now held at 1e-6 with a 1e-4 step
     rather than 1e-5 with a 1e-2 step. The cut on the metric moved the
     energy 6e-8 (a better fit, which in the Coulomb metric can only raise
     it). *Read as in scope:* the 45 molecules, which reach octane (26
     atoms) and chlorine; "larger molecules" as those beyond the set.
     *Measured after:* water relaxes in 67 s (was 1080), seven steps, the
     same shape. One step on ethanol (9 atoms, 602 functions, 2811
     auxiliary) is 326 s and on benzene (12 atoms, 840 and 4254) 1116 s, of
     which exchange-correlation is about half and the dense algebra on the
     auxiliary and orbital matrices most of the rest. The derived sets are
     54 functions for H, 86 for C and 106 for O, larger than aug-cc-pVQZ's
     (46, 80, 80): at ten to twenty steps a relaxation, benzene is hours and
     octane far more. **Decided, the owner's:** what a basis is derived
     against — see E5b.
   - **E5b, a basis chosen for the molecule.** *The owner's decision:* the
     functions a molecule's electrons are expanded in are chosen for that
     molecule, not per element. E4's per-element derivation was a
     convention carried over from software that publishes one set per
     element for reuse on molecules nobody has seen; here each substance is
     derived once and stored, so the question is what this molecule needs.
     Derived on the free atom's energy, the set is larger than a bond needs
     (benzene 840 functions) and still leaves water's bond 0.10% long.
     The method: start from a modest set on each atom; estimate cheaply,
     without solving again, how much each candidate function would change
     the answer where it would sit; add the ones that matter; solve; stop
     when no remaining candidate moves a bond length by more than a small
     fraction of the 0.1% tolerance. The functions still sit on atoms; which
     and how many is the molecule's. Each stored substance carries its own
     measured convergence.
     **Done when:** the cheap estimate is compared against the full check —
     solving again with the candidates added — for all 45 substances in
     `tests/liquids.rs`, and the estimate is shown to be trustworthy there;
     and water's bond lands on PBE's converged length.
     *Prototype, in PySCF on water (exact Coulomb, PBE):* seeded with each
     atom's own contracted orbitals (41 functions, r 1.001 A), candidates an
     even-tempered pool per angular momentum, ranked by a second-order energy
     estimate from one Fock build with the current density. Grown by energy,
     the set reached r 0.97025 A at 104 functions (what the free-atom set
     gives at 214), 0.96912 A at 207 (PBE's converged length), and stopped at
     214 functions with an energy of -76.388607 — 0.87 mHa below the
     free-atom set of the same size and below aug-cc-pV5Z (287, -76.388278).
     **But energy is the wrong thing to rank by:** the bond's last 0.0011 A
     came between 176 and 207 functions, while the energy moved 1.6e-4 Ha. So
     the estimate is being changed to predict each candidate's move of the
     bond lengths (its estimated gain at the bond stretched and compressed,
     over the bond's stiffness), with the full relaxation alongside for the
     comparison. Found on the way: PySCF orders an atom's shells by angular
     momentum, which the first version of the prototype did not expect.
     *Ranked by predicted bond move* (each round: relax, then each candidate's
     estimated gain at the O-H bond +-0.005 A over the bond's stiffness),
     water, functions / r A / angle deg, with the move the estimate predicted
     for what was added against the move the relaxation then made:
     41 / 1.00102 / 102.45; 57 / 0.97739 / 104.13 (predicted -0.052,
     made -0.024); 84 / 0.97019 / 104.18 (-0.0113, -0.0072); 122 / 0.96916 /
     104.10 (-0.0014, -0.0010); 145 / 0.96887 / 104.19 (-0.00043,
     -0.00029); 175 / 0.96904, 0.96900 / 104.21. PBE's limit is about 0.9690
     (aug-cc-pVQZ 0.96912, aug-cc-pV5Z's force putting its minimum near
     0.9690). So **122 functions put the bond within 0.03% of the limit**,
     where ranking by energy needed 207 and the free-atom set of 214 is 0.10%
     off. The estimate points the right way every round and overstates by
     1.4-2.2x, because candidates are summed as if independent while
     neighbouring functions share their work. Past 145 functions the picks
     turned to very diffuse functions with large estimates and broke the
     molecule's symmetry by 4e-5 A — below the tolerance, stopped there. The
     angle is not in the criterion and wandered 104.10-104.21 against a
     converged 104.19.
     *In the engine (`electrons::grow`), water, first run (rounds 0-6; the
     container restarted before it finished):* functions / r A / angle deg,
     then predicted against made for what that round added —
     41 / 1.00103 / 102.45, -0.0417 against -0.0238 A, +2.01 against +1.91
     deg; 55 / 0.97724 / 104.35, -0.0043 against -0.0037, -0.31 against
     -0.08; 77 / 0.97355 / 104.28, -0.0049 against -0.0032, -0.00 against
     +0.09; 128 / 0.97033 / 104.37, -0.0019 against -0.0010, -0.67 against
     -0.31; 160 / 0.96937 / 104.06, +0.0004 against +0.0003, +0.25 against
     +0.16; 176 / 0.96968 / 104.22, -0.0008 against -0.0006, +0.01 against
     +0.03; 212 / 0.96913 / 104.25. Every prediction had the right sign
     except one angle of a hundredth of a degree; lengths overstated by
     1.2-2x, angles by 1.6-4x. Found on the way and fixed, each with a test
     that fails without it: a candidate cut at 1% of its norm made the
     estimate depend on which way the molecule faced (0.5% when turned 30
     deg), which read as a pull on one O-H bond and not the other; and
     partners matched by equal predictions split water's hydrogens, so
     they are now classed by geometry.
     *Paused for the move to the owner's machine* after round 4 (160
     functions, 0.96937 A, 104.06 deg), and carried on there.
     *A correction to the record:* the commit that closed rings and stopped
     chains folding (`embed`) said no derived property moved because only
     persistence reads the dipole. That was wrong — `analyse` passes the
     dipole to `polarity_of`, so 13 of 49 substances changed polarity
     (formic acid +1.72, glycerol +1.29, ethyl acetate -0.83, **cellulose
     -0.61**, benzene -0.52, toluene -0.42, and seven smaller), which moves
     what dissolves in what in the world. Against measured dipoles the change
     is mixed (benzene now right at zero; glycerol, phenol, aniline further
     off): the dipole model is item 6's and E6 replaces it. **The owner kept
     the fix.** A failure of `budget.rs frames_stay_within_budget` was first
     bisected to it, also wrongly, from single runs of a test that schedules
     by wall clock: measured ten times each, it fails 7 of 10 before the fix
     and 4 of 10 after, on this machine.
     **Water settled, on the owner's machine:** rounds 5-9, functions / r A /
     angle deg / seconds — 176 / 0.96968 / 104.217 / 273; 212 / 0.96913 /
     104.250 / 696; 254 / 0.96908 / 104.215 / 1275; 302 / 0.96895 / 104.223 /
     2216; 404 / 0.96891 / 104.211 / 5332, where nothing was added: the last
     three steps inside every tolerance (8 -> 9: -0.004%, -0.012 deg) and the
     predicted remainder 0.29 (it ran 5.84, 3.38, 1.96, 1.26). Rounds 5 and 6
     reproduce the container's to every digit it recorded. Against PBE's
     converged answer (aug-cc-pVQZ 0.96912 / 104.19, aug-cc-pV5Z's force
     putting the length near 0.9690) the bond is within about 0.01% and the
     angle 0.02 deg — **the done-when's clause on water is met**; the
     45-substance comparison is not yet run. E = -76.38868429.
     *Round to round, length then angle:* -2.377%, +1.906 deg; -0.377%,
     -0.075; -0.331%, +0.086; -0.098%, -0.308; +0.031%, +0.160; -0.057%,
     +0.033; -0.005%, -0.035; -0.013%, +0.008; -0.004%, -0.012. The angle
     alternated in sign from rounds 1 to 5, which is the oscillation the
     stopping rule's three-round swing exists for.
     *Found on the way, each in its commit:* `embed` now closes rings (benzene
     5.1 A open, 0.52 D; now 1e-6 and 2.4e-4 D) and no longer folds chains
     into themselves (octane put two atoms 0.17 A apart), the prerequisite
     above. Round 9 at first ran over two hours on one core. That was put
     down to the per-candidate loop, which was wrong: measured at round 9's
     basis (404 functions, 130 candidates, a union of 2049), an estimate was
     382 s, of it one_electron over the union 152 s on one thread, Coulomb
     164 s, exchange-correlation 61 s and the candidates 4 s. Threading
     one_electron (and building its nuclear table once per primitive pair,
     not per component pair) and not building the blocks between two
     candidates, which only ever meet zero coefficients, took it to 158 s,
     bit-identical. A solve there is about 305 s: three-centre fitting
     integrals over 5566 auxiliary functions 152 s, exchange-correlation
     107 s, the metric's pivoted Cholesky 28 s on one thread. Round 9's
     relaxation took 2372 s of its 5332 on about 1.4 cores.
     **The owner's ruling on speed:** no speed-up that changes the numbers,
     at this time. Screening the three-centre integrals or a smaller
     auxiliary set would save the most and each moves the energy, so neither
     is taken; threading that keeps every result bit-identical is, proved
     with a checksum of the outputs before and after. Taken that way, at
     round 9's basis: a solve about 330 s -> 58 s, an estimate 382 -> 70, a
     gradient about 47 -> 35. Most of it was the allocator: the integrals
     made a few small allocations per call, millions of calls a solve, and
     on Windows the threads queued on it (a probe: arithmetic 10.0x on
     twelve threads, an allocating job 0.5x), so a twelve-thread machine ran
     the three-centre setup on about 1.4 cores. Each worker now keeps its
     working space. Left measured and not taken, at the owner's direction to
     move to the boiling points instead: the gradient's two single-threaded
     parts, the one-electron derivative 16.6 s and the auxiliary metric's
     15.7 s a relaxation step.
     **Reordered by the owner:** the 45-substance comparison, E5b's first
     done-when clause, moves to the end of Phase 6. Next is the route to a
     derived boiling point, so that the tolerance is judged by what it does
     to the boiling points as decided above: a looser tolerance that leaves
     them unchanged means fewer rounds for every substance, which the owner
     judged the largest saving there is.
     **The owner's ruling on the GPU, clarified:** physics on the CPU is
     for the main simulation; one-off derivations like a molecule's
     electronic structure may run on the GPU. Not yet started, and depends
     on the card: the grid work (exchange-correlation) and the three-centre
     integrals are GPU-shaped, but they run in double precision, which a
     consumer card does at 1/32 to 1/64 of its single-precision rate, and
     wgpu's shading language has no portable double precision. Order agreed
     to propose: the CPU bottlenecks first (the per-candidate estimate runs
     on one core; the predicted moves cost two solves per coordinate), then
     a measurement on the owner's machine, then a GPU trial on the grid work
     in double and, where the measured error allows, single precision. GPU
     code cannot live in the core crate (no dependencies, builds for wasm32).
     **Molecules meeting, the owner's answer:** compare the two ways of
     getting what holds a liquid together and measure what the cheaper one
     misses — (A) the interaction built from pairs and threes of molecules,
     each group with functions chosen for it, then used as a law; and (B) a
     molecule worked out directly inside a shell of its neighbours. The same
     rule chooses the functions for a group, with the interaction energy as
     the quantity that must stop changing — which is what removes the
     borrowing error (a molecule using its neighbour's functions to patch
     its own cloud, which reads as attraction). Order: E5b on one molecule;
     the rule on groups; A against B on water; and the 45-substance check
     at the end of the phase, by the owner's reorder above.
     Chosen within the item, and the owner's to overrule: clusters are
     relaxed ones until E8 can draw arrangements from a simulated liquid,
     and the comparison is redone on those then; water first, since a
     non-polar liquid is barely held together by PBE and its comparison
     waits on E7.
     **Dissolved compounds, raised by the owner:** salt water is not
     molecules meeting molecules but charged ions among them, and three
     things change. The pull is stronger and reaches further (a charge's
     field falls off as 1/r, a neutral molecule's much faster), so a shell of
     neighbours is not the whole story: the water beyond it still screens the
     charge. The crowd effects that A approximates are larger around an ion,
     which polarises its shell hard. And an anion's cloud is loose (chloride
     holds its extra electron weakly), so it needs functions reaching far out,
     which the per-molecule rule will find for itself. The A-against-B
     comparison therefore includes an ion in water (Na+ and Cl-) as well as
     pure water. **The owner's answer:** larger clusters, extrapolated in
     size; each cluster **in the solution's own ratio** of its components and
     **solved with all of them** — for salt water, the water, sodium and
     chloride together, not a single ion in water. Mixtures fall under the
     backlog's thorough-derivation-behind-a-quick-one. **And the ratio is
     bucketed, experimentally:** a property is derived at a set of ratios,
     and how far apart those must be is measured — the bucket is as wide as
     the ratio can move without the derived behaviour changing by more than
     the tolerance — so that a world does not hold a derivation for every
     ratio when neighbouring ones are indistinguishable. Done for salt in
     water over its range, and for mixtures of the 45 substances.
     **Scale, measured against what the engine does now:** seawater is about
     one NaCl to 93 waters (35 g/kg), so the smallest cluster in seawater's
     ratio holding one of each ion is about 190 molecules and 560 atoms — on
     the order of 20,000 functions at water's present 122, where benzene's
     840 take 19 minutes a step. A near-saturated brine (about 1 to 9) is a
     30-atom cluster. **The owner's answer for dilute solutions:** the ions
     and their nearest shells solved in full, the rest of the cluster — still
     present, still in the solution's ratio — through the pair-and-three law
     derived by A, and checked against fully solved clusters at the
     concentrated ratios where those are affordable. Methods that scale to
     the full cluster (fragment-based, or linear in size) are the thorough
     step in `BACKLOG.md`. **Buckets:** measured first on representative
     mixtures, not only pairs — three or more components in some.
     **The owner's answers (after the prototype below):** bond angles count
     as well as lengths — 0.1% on a length and 0.1 deg on an angle. **The
     tolerance is on the next step, not on a reference:** nothing is told
     the answer, so a stage is done when one more step (one more round of
     functions) moves every length by less than 0.1% and every angle by less
     than 0.1 deg — with care for a result that oscillates rather than
     settles, which a single small step would mistake for convergence.
     Whether 0.1% / 0.1 deg is enough or more than is needed is to be
     settled by what it does to the melting and boiling points of the 45
     substances, once E8 can derive them: converge them at the tolerance and
     at a looser one, and the tolerance is enough when tightening it no
     longer moves those. A thorough derivation running behind a quick one,
     with the substance updated when it completes, is in `BACKLOG.md` at the
     owner's call.
   - **E6, properties.** Dipole, Hirshfeld partition (in-molecule volumes,
     charges), polarisability. Done when dipoles match experiment.
   - **E7, dispersion.** PBE has none at long range. Every common correction
     (TS, XDM, VV10, MBD) carries a fitted damping parameter; the
     non-empirical options are a non-local functional (vdW-DF1) or the
     random-phase approximation, both expensive.
     **The owner's decision: vdW-DF.** Its non-local kernel is non-empirical
     in every variant (a plasmon model of the electron gas, its one constant
     `Z_ab = -0.8491` from the gradient expansion), and the engine computes
     it by numerical integration, once, and stores it, rather than reading a
     published table. The empiricism is in the exchange it is paired with:
     published vdW-DF1 is revPBE exchange (one constant, kappa = 1.245,
     fitted to atomic exchange energies) with LDA correlation; PBE exchange
     fits nothing and is expected to overbind; the more accurate published
     partners (vdW-DF2's rPW86, vdW-DF-cx's LV-PW86r) carry more. Asked which
     is most accurate and most in line with the axioms, the answer is that no
     one form is both, and **the owner chose to measure it:** the kernel is
     built once with the exchange partner a swappable piece; the
     implementation is validated against published vdW-DF1 first, since
     without a published form there is nothing to check it against; then the
     unfitted PBE-exchange form is run alongside on the water dimer and on
     the boiling points, and the owner chooses on those numbers. Nothing
     fitted is adopted without that.
     *Built and validated* (`electrons::vdw`, `tests/vdw.rs`): the kernel
     from Dion's formula, converged, on its analytic asymptote and
     integrating to zero over a uniform gas; `q0` and `C6` against the
     published vdW-DF values for both vdW-DF1's and vdW-DF2's `Z_ab` (within
     3-12%, high by about the same for both, which is PBE's diffuse density
     against the hybrid density the published ones used — a wrong `q0` is out
     by 1e6 or more); the double sum against its own asymptote between two
     neon atoms (1e-6); and the exchange partners against their published
     forms. **The water dimer** (S22 geometry, counterpoise corrected, the
     non-local term on the converged density), binding in kcal/mol against
     CCSD(T)/CBS 5.02: rPW86 with vdW-DF2's kernel **4.832** against Vydrov
     and Van Voorhis's 4.78 in a Gaussian basis — the implementation check,
     within 0.05; published vdW-DF1 (revPBE) 3.988, underbound by 1.03; **the
     unfitted form (PBE exchange) 5.550, overbound by 0.53**; PBE alone
     4.936. The non-local part is a third of the binding (1.62-1.63). Over
     the whole S22 set Klimes, Bowler and Michaelides (2010) found the same
     pattern — revPBE-vdW 65 meV mean absolute error, 106 on hydrogen bonds;
     PBE-vdW 54 and 33, overbinding the dispersion-bound.
     *Self-consistent:* the non-local term solved inside the field moves the
     water dimer's vdW-DF2 binding from 4.832 to 4.836 (0.2 meV; Klimes et
     al. found at most 1.5 over S22). *Its grid does not converge quickly*
     — the kernel depends on `|r - r'|`, which has a kink where the two
     points meet — and its cost goes as the square of the points: the
     dimer's non-local binding is 1.181, 1.082, 1.037, 1.017, 0.993 kcal/mol
     at grids (20,6) to (75,18), 8.6k to 289k points, still falling, and a
     (75,18) evaluation takes minutes. Dropping points whose weighted density
     is below 1e-8 moves it 0.00001 and saves about 40% of the work.
     **The owner's decision:** coarse in the loop, fine at the end — the
     field is solved with a coarse non-local grid, since self-consistency
     itself barely moves the binding, and the final non-local energy is
     evaluated once on a fine grid, with the floor at 1e-8 throughout; forces
     come from the coarse grid, and what that does to a cluster's geometry is
     measured. **And the fine grid's tolerance is set by the boiling points**,
     as the basis tolerance is: measured at a loose and a tight setting, and
     the loosest kept that leaves them unchanged.
     *Built:* solved with (20, 6) in the field and finished on (50, 12), the
     water dimer's vdW-DF2 binding is 4.8364 against 4.836 solved on (50, 12)
     throughout, in 211 s against 2140; a counterpoise partner now starts
     with only its own electrons (9 iterations, not 24). **Forces** through
     the non-local term — basis functions, points and partition moving with
     their atoms, and the points moving apart, which the semilocal term does
     not have — agree with finite differences of their energy to 2e-8 and of
     the whole self-consistent energy to 4e-7. **What E7 still owes:** the
     choice between the unfitted and the fitted exchange partner, and the
     final grid's tolerance — both by the owner's decision from the boiling
     points, so both wait for E8.
     *A single-precision GPU option, built by the owner's decision, its
     precision to be tested after E8:* the double sum's rows sit behind
     `vdw::RowEngine`, the CPU's (`CpuRows`, double precision, unchanged to
     the last digit) the default; `gpu/` (`phys-gpu`, wgpu, Kahan-summed rows
     in single precision, the columns sliced so no dispatch nears Windows'
     two-second limit) installs itself with `phys_gpu::install`. On the RTX
     2060 via Vulkan, water at (50, 12): 0.33 s against 10.6 s on the CPU,
     32x; E_nl 4.4e-5 relative from the CPU's and the core rows 1.2e-4 —
     single precision's own (each kernel value is good to about 3e-7, and a
     row's terms add to ten-odd while the row is a few hundredths, the kernel
     integrating to zero), not the summation (Kahan off moves it 2e-12) or the
     positions. Whether that matters for interaction energies, where the
     dimer and its partners share their core rows, is the test after E8.
   - **E8, the liquid.** The intermolecular law, liquid-vapour coexistence
     sampled, giving `T_b`, `dH_vap`, the density at every temperature and
     the expansion. Done when the 45 molecules are reproduced without any
     coefficient fitted to them; this retires the fitted laws of items 1 and
     2. **The owner's decision on the law: build both and compare** — (A)
     the interaction from pairs and threes of molecules, each group with its
     own grown basis, and the E6 site-site potential (each atom's in-molecule
     charge, volume and polarisability from the partitioned density) — on
     water, before one is chosen for the 45. **And the first boiling-point
     test is several substances at once**, not water alone, so that the
     tolerance's verdict does not rest on one molecule.
     **The owner's decisions at the start of E8:**
     - *The substances:* water, methanol, ammonia and methane — strong
       hydrogen bonds, a mixed case, weak ones, and dispersion alone (373,
       338, 240 and 112 K).
     - *Rigid molecules* at their E5 shapes; flexibility waits for the larger
       molecules of the 45.
     - *Coexistence by molecular dynamics:* a liquid slab in contact with its
       vapour, simulated in time; the boiling point where the vapour's
       pressure reaches one atmosphere.
     - *Route A's law is a site-site form fitted to the engine's own dimer and
       trimer energies*, asked whether fitting aligns with the axioms. The
       answer given: fitting to *measurements* is the deviation (the fitted
       boiling law); fitting to the engine's own derivations is a stored
       shortcut, as PW92 is a fit to Ceperley and Alder's simulation and E4's
       exponents to the engine's atomic energies — but the *form* is a choice,
       and an inadequate one would hide a modelling error. So four conditions:
       only engine-computed energies go in, never a measured property; every
       term is a physical mechanism (electrostatics, exchange repulsion,
       dispersion, induction), not a flexible curve; the residual is measured
       on configurations the fit never saw and reported as the law's error; and
       what the form misses is measured against E6's site-site potential, which
       fits nothing, and against molecules computed directly in a shell (B).
     *The build, in order:* the rule on groups (functions grown for a pair
     with its interaction energy as what must stop changing) on the water
     dimer, which says whether the partners' own grown sets suffice for the
     hundreds of pair calculations; E5b growth for methanol, ammonia and
     methane; pair and three-body energies over sampled geometries; the law
     and its residual; E6's site-site potential; rigid-body dynamics of a slab
     against its vapour, with periodic boundaries; and the four boiling
     points, at both exchange partners and two tolerances.
     *Does route A's pair data need a grown basis? Measured, the S22 water
     dimer, counterpoise corrected, PBE exchange with the non-local term, in
     kcal/mol:* the per-element basis (428 functions) 5.5554; water's round-4
     grown basis on each monomer (320 functions, the first 18 chosen rungs)
     **5.5671** — 0.012 apart, 0.2%, under the 0.05 the fit needs and well
     under the 0.5 the exchange partner moves it. So the cheap basis stands
     for this geometry (the equilibrium dimer; the repulsive wall and the far
     tail, and the other three molecules, are not yet measured). The fully
     grown 808-function dimer was started as the exact answer, found to hold a
     29 GB table on a 16 GB machine, and is not needed for the decision.
     *The GPU for the pairs, checked on ten (the owner's condition: use it
     only if the interaction energies differ by far less than 0.05
     kcal/mol):* the same ten water pairs with the final fine-grid non-local
     energy on the GPU in single precision and everything else on the CPU in
     double. GPU minus CPU: +0.0025 to +0.0042 kcal/mol, mean +0.0036, spread
     0.0006, the same for both exchange partners (so it is the non-local term
     alone), on interaction energies from -2.37 to +1.85. More than ten times
     under the bound, and one-signed: a small systematic shift, not noise.
     For scale, the non-local grid's own error is larger: the dimer's
     non-local binding moves 0.024 kcal/mol from (50, 12) to (75, 18). The
     final non-local step takes 13-17 s on the GPU against 76-161 s on the
     CPU in the same run, a pair 302-397 s against 371-502 s with three jobs
     sharing the machine. **The owner's rule was met, so the pair data is
     taken on the GPU** (`phys-pairs-gpu`, `pairs-<name>-gpu.txt`); the
     fields stay on the CPU. The full precision test is still after E8.
     *Where a pair's time goes, measured and one hypothesis disproved:* a
     428-function field (one of a pair's three) takes 43 s with the table
     shared (9 iterations; integrals and fit 0.5 s once the table is shared,
     8.1 s when built), of which the exchange-correlation step is 26-28 s and
     the in-loop non-local term about 6 s. The exchange-correlation step is
     compute-bound: summed over its threads, the dense products `V = Phi^T A`
     take 124 thread-seconds, `X = Phi D` 79, the per-point loop 17 and the
     density gather 25, at about 9.5 cores. **Caching each batch's basis
     values and gradients at its points (bit-identical, tested) was built
     on the guess that their evaluation was the cost, and gave nothing: 25.9 s
     against 27.8. It was reverted.** The remaining levers all change numbers
     (a coarser exchange-correlation grid, looser screening, a looser
     convergence), and the owner's rule is that speed-ups do not, at this time.
     *Route A's first fit, 124 water pairs (the first 124, drawn uniformly
     over 4-15 bohr; 100 fitted, 24 held out), and what the form is short
     of:* the isotropic site-site form (charges on atoms, exponential
     repulsion, damped dispersion; 13 parameters) leaves **0.44 kcal/mol
     RMS on pairs it never saw, and 0.27 Boltzmann-weighted at 373 K**, on
     energies of 1.4 RMS. The error is at short range: inside 7 bohr 0.84
     (unseen) against 0.04-0.08 beyond 10. A first run left both charges at
     exactly 0.0 (the energy is stationary there) and fitted a law with no
     hydrogen bond; fixed. **Adding charge penetration and first-order
     induction from atomic polarisabilities changes nothing**: eight starting
     points per form all reach the same cost (1.38e-6) and the
     polarisabilities fit to 0.00. **An off-atom charge site on the
     bisector (TIP4P-like) cuts the fitted cost twelve-fold** (1.2e-7;
     0.29 unseen, 0.13 Boltzmann-weighted), but with an unphysical solution
     (-12.8 at 0.054 bohr from an oxygen of +11.7, hydrogens +0.59: the
     optimiser builds an effective negative charge slightly off the atom
     out of two huge opposite ones); two tetrahedral lone-pair sites as
     VSEPR places them did not help in the same optimiser (the sites ran
     off to infinity), which is inconclusive and not a result. So the
     limit is directional electrostatics, not the terms that were added;
     what the physics wants is the molecule's own charge distribution, which
     is what E6's partition measures, and the first step now is to repeat
     this with pairs drawn where a liquid's neighbours sit (4.2-11 bohr:
     only 21 of the training pairs lie inside 7 bohr). Judged against
     0.05 kcal/mol none of these is there; what error the boiling point can
     bear is for E8 to show.
     *The pair data had a hole, found by running the liquid.* The first
     end-to-end test of route A (`phys-bulk`: 216 water molecules, 298 K,
     1 g/cm3, the bisector-site law fitted to 224 pairs, the molecular
     virial for pressure, long-range electrostatics cut off with the switch,
     not summed): **heat of vaporisation 15.3 kcal/mol against 10.5
     measured, pressure -6,549 bar against about 1**, temperatures held. The
     law overbinds the liquid by about 5 kcal/mol a molecule. Two causes were
     found and one ruled out. (1) **The sampler had excluded the hydrogen
     bond:** pairs with two atoms closer than 0.75 of their van der Waals
     contact were refused, and for O...H that is 2.04 A while a real bond is
     1.8-2.0 (the dimer's minimum 1.95); at the S22 dimer the fitted law gives
     -0.97 kcal/mol where DFT gives -5.56, its hydrogen bond sitting about
     0.2 A too far out. Pairs from 250 use 0.64. (2) **A fit to random pairs
     says little about the pairs a liquid has.** The pairs of the simulated
     liquid itself are now computed (`phys-pairs-liquid-gpu`,
     `phys::pairs::run_snapshot`: 2,919 candidate neighbour pairs in the
     snapshot) and are the check on the law where it matters, and then part of
     its fit, which the plan already anticipated (arrangements drawn from a
     simulated liquid). **Ruled out: dispersion.** The fitted O-O C6 was 316
     against the engine's own derived 17.5 (E7's kernel split by E6's
     partition: O-O 17.5, O-H 6.3, H-H 2.4, summing to the molecule's 52.3);
     fixing C6 at the derived values fits the data as well (cost 5.18e-7
     against 5.34e-7) and **leaves the liquid unchanged** (15.5 kcal/mol,
     -6,888 bar): the fit moves the same attraction into C8 (1.5e4). The
     physics that should constrain C8 is not yet derived.
     *The refit on all 340 pairs, and the liquid again.* The pair data is
     complete for water: 300 random pairs (every one reproducible from its
     index; a random 20 solved again from their recorded geometry agree with
     the record to the 5 decimals printed, `phys-recheck-gpu`) and 40 taken
     from the simulated liquid. The random draw's range boundary is pair 126,
     not the 124 the analysis was made on (two pairs were in flight when the
     binary changed); the constant now reproduces every line on file.
     `phys-fit` gained `--bisector` (a charge-only site on the bisector,
     its distance searched) and `--c6` (hold given dispersion coefficients),
     and the fitter `Held`. With PBE exchange, one fifth of the pairs held out:

     ```text
     law                         fitted    unseen     liquid, 298 K, 1 g/cm3
     atom sites only             0.773     0.634      (not run)
     + bisector site (0.325)     0.380     0.319      14.7 kcal/mol, -6,427 bar
     + bisector, C6 derived      0.384     0.321      14.2 kcal/mol, -5,842 bar
     (before: 224 pairs)         -         -          15.5 kcal/mol, -6,888 bar
     ```

     The bisector site halves the error on unseen pairs, and holding C6 at
     the derived values costs nothing (0.321 against 0.319), so dispersion is
     again not the question. **The liquid is still overbound by 3.7-4.2
     kcal/mol a molecule against 10.5 and the pressure is still -5.8 to -6.4
     kbar, while the law's error on a pair is 0.3 kcal/mol.** A pair error
     that small, summed over a molecule's neighbours, cannot make 4
     kcal/mol, so the cause is not in how well the law reproduces the pairs
     it was given. What is left, none of it measured yet: many-body
     non-additivity (a pair law fitted to dimers carries the dimer's
     polarisation and the liquid has more than two bodies), the cut-off
     electrostatics (switched at 14-16 bohr on the molecular centre, no
     Ewald), and what rigid classical molecules leave out. The test that
     separates the first from the rest is a DFT energy of a cluster cut from
     the liquid snapshot against the law's pair sum over the same cluster.
     *Ten trimers, and a correction to the paragraph above.* A trimer is the
     centre molecule and its two nearest, cut from the 298 K snapshot about ten
     centres spread over it (`phys-cluster-gpu`, 642 functions, each pair and
     field counterpoise corrected, the files `cluster-water-3-c<N>.txt`):

     ```text
     three-body term, cluster minus its three DFT pairs (kcal/mol)
       PBE exchange     mean +0.137   sd 0.369   s.e. 0.117   (-0.52 to +0.78)
       revPBE exchange  mean +0.026   sd 0.280   s.e. 0.089   (-0.51 to +0.37)
     the bisector law (C6 derived) minus DFT on these trimers' 30 pairs, which
     were in no fit:  mean -0.283   sd 0.528   rms 0.591
       O...O under 5.5 bohr  n=8   mean -0.700   (DFT pair mean -1.08)
       O...O 5.5-6.5 bohr    n=15  mean -0.206   (DFT pair mean -2.11)
       O...O beyond 8 bohr   n=6   mean -0.002
     ```

     **Non-additivity is not the explanation.** The three-body term of the
     compact triples is consistent with zero (a standard error of 0.09-0.12 on
     a mean of 0.03-0.14), and where it is not zero it is repulsive, which
     would make a pair sum overbind by that much, not enough for 4 kcal/mol.
     **The paragraph above overreached about the pair error.** It said a pair
     error of 0.3 kcal/mol cannot make 4. That 0.3 is the rms over a random
     draw of pairs, most of them far apart; the pairs a liquid is made of are
     the close ones, and on those the law's rms is 0.59 and its bias is
     overbinding, 0.7 kcal/mol on the nearest contacts, where the DFT pair is
     worth only 1.1. Ten pairs' worth of a molecule's neighbours at 0.3-0.7
     each is of the order of the 4 kcal/mol, not a rounding error. This is
     one sample of 30 pairs chosen as "a molecule's nearest", not the liquid's
     distribution of pairs, so it says where to look and not how much. What it
     points at is the law's form at contact, and the fit's weighting of it;
     the test is a refit with these 30 close pairs and the liquid pairs given
     weight, and the bulk run again.
     *The refit with the close pairs, and the exchange partner decides it.*
     The 29 distinct pairs of the ten trimers (`pairs-water-trimer.txt`) went
     into the fit with the 300 random and 40 liquid pairs (369 in all), the
     bisector site and C6 held at the derived values, weighted at 300 K and at
     500 K. The bulk box (216 molecules, 298 K, 1 g/cm3, 48 ps):

     ```text
                              unseen pairs   heat of vaporisation   pressure
     PBE exchange, 500 K      0.247          14.3 kcal/mol          -6,595 bar
     PBE exchange, 300 K      0.328          14.9                   -7,369
     revPBE exchange, 500 K   0.263          9.6                    -1,070
     revPBE exchange, 300 K   0.318          10.1                   -1,790
     measured                                10.5                   about 1
     ```

     **The refit with the close pairs did not move the PBE liquid** (14.2
     before, 14.3 and 14.9 now) although the law's error on pairs fell, so the
     close pairs' overbinding found above is real but not what overbinds the
     liquid. **What does is the exchange form.** The same pair energies with
     revPBE exchange swapped in on the same density (the published vdW-DF1,
     as Klimes et al. did) give **9.6 and 10.1 kcal/mol against 10.5**, and the
     pressure falls from -6.6 kbar to -1.1 to -1.8. The unfitted PBE-exchange
     form is too attractive between waters by about 4 kcal/mol a molecule.
     That is the evidence the plan said the exchange-partner choice would wait
     for; it is the owner's to take. The pressure is still negative at 1
     g/cm3, which says the liquid at this law wants to be denser than 1; the
     density is what a constant-pressure or coexistence run derives, and not
     yet run. Both revPBE-exchange figures are within 8% of measured with a
     fit that used no measured number.
     *What the literature says about PBE exchange here, and a correction to
     the revPBE result above.* (Gillan, Alfe & Michaelides, *Perspective: how
     good is DFT for water?*, J. Chem. Phys. 144, 130901 (2016), arXiv
     1603.01990; Klimes, Bowler & Michaelides, arXiv 0910.0438.) Our PBE-exchange
     form with the vdW-DF1 kernel is what they call PBE-DRSLL, and its faults
     are known: (1) PBE's exchange enhancement factor is too weakly repulsive
     at large reduced gradient, where the monomers' tails overlap, so it
     mimics some of the missing dispersion; plain PBE gets the dimer about
     right (220 meV against about 218) by that cancellation, and **adding
     non-local correlation on top counts dispersion twice**: PBE-DRSLL binds
     the water dimer at 245 meV (+12%; the engine's S22 dimer, 5.56 kcal/mol, is
     241 meV) and is overbound most strongly at O...O of 3.0-4.0 A. (2) That
     overbinding raises the liquid's equilibrium density, by about 13% for
     PBE-DRSLL, which is what our -6.6 kbar at 1 g/cm3 says. (3) revPBE (the
     original vdW-DF1) is the other way: dimer 183 meV (-16%), the liquid's
     g(OO) wrong, with a spurious peak where the first minimum should be.
     (4) Functionals with an exchange between the two (optB88-, optPBE-DRSLL,
     rPW86-DF2) give dimers of 212-217 meV and the best liquids.
     **Correction.** I called the revPBE-exchange heat of vaporisation, 9.6-10.1
     against 10.5, agreement. It is not like for like. Rigid classical
     molecules have no zero-point energy, and the measured heat of
     vaporisation includes its loss: for ice the experimental sublimation energy
     without zero-point energy is 610 meV and the zero-point part is 120 meV
     (Whalley, quoted in the review), 2.8 kcal/mol. A classical potential that
     was exactly right would give a heat of vaporisation above 10.5 by roughly
     that (the figure for the liquid is my extrapolation from ice, not a
     quoted one), say 12.5-13.5. Against that PBE exchange is over by about
     1-2 kcal/mol (the dimer's +12% is of that order) and revPBE exchange under
     by about 3, which is what the literature says of each. The truth lies
     between them, which is where the tuned exchange functionals sit. Two
     things to measure before reading either as the answer: the liquid's
     g(OO), which separates PBE-DRSLL's overstructure from revPBE-DRSLL's
     spurious peak, and the density, which needs the coexistence or a
     constant-pressure run. On the many-body question the review says the same
     exchange factor that is too weakly repulsive in the dimer gives a
     spurious 3-body *repulsion*; ours is +0.14 with PBE and +0.03 with revPBE
     exchange, the same sign and order.
     *The liquid's structure, measured: g(OO) says neither law builds water.*
     `phys-bulk` now accumulates the radial distribution of the oxygens over the
     48 ps and writes it (`gOO-water-298-*-T500.txt`). Measured water at 298 K
     has a first peak of 2.57-2.75 at 2.80 A, a first minimum of 0.84 near 3.4
     A, a second shell at about 4.5 A, and about 4.3 neighbours in the first:

     ```text
                         PBE exchange     revPBE exchange   measured
     first peak          3.4 at 2.95 A    2.58 at 3.15 A    2.57-2.75 at 2.80 A
     g at 4.3 A          0.61 (minimum)   0.72 (minimum)    second shell, 1.1 at 4.5 A
     second shell        1.37 at 5.7 A    1.2 at 6.1 A      4.5 A
     neighbours < 3.3 A  6.3              4.2
     neighbours < 3.5 A  8.0              6.1               about 4.3-4.5
     ```

     Both are the wrong kind of liquid: the first shell is 0.15-0.35 A too far
     out and over-populated (8 neighbours inside 3.5 A for PBE exchange), and
     there is no second shell at 4.5 A where a tetrahedral network puts one;
     the next one is at 5.7 A, the packing of a dense simple liquid. The PBE
     law is also much more structured (3.4) than the same functional in
     ab initio dynamics (the review gives about 2.6). So the revPBE heat of
     vaporisation of 9.6-10.1 is not evidence of a right liquid: it is a
     number from a liquid with the wrong structure. Three things the
     literature and these figures point at, none measured as the cause: the
     non-local correlation overbinds the two-body energy at O...O of 3.0-4.0 A
     (the review's finding for DRSLL-type functionals, which is exactly the
     range that is over-populated here); a pair-additive law has no cooperativity
     (the review gives 4-8% enhancement of the H-bond energy in the trimer and
     45-55% in the pentamer, so the three-body term of 0.03-0.14 kcal/mol we
     measured on compact triples says nothing about the larger clusters a liquid
     is made of); and no polarisation: the fitted laws' dipoles are 1.6-1.75 D
     (gas 1.85 D) where water in the liquid has about 2.5-3.
     *Memory and disk, found on the way:* the Coulomb fit's three-centre
     table now stores only what half the free RAM allows, spills the rest to
     the disk `PHYS_SPILL_DIR` names (at most `PHYS_SPILL_MAX_GB`, 40 by
     default; a full or unwritable disk falls back to rebuilding, said aloud),
     and the three solves of a counterpoise correction share one table and
     one factorised metric. Every path is bit-identical, tested on checksums.
     The owner chose the SATA SSD (H:) for the spill. Measured with the
     other jobs running: H: writes 0.16 and reads 0.41 GB/s, the NVMe (C:)
     0.26-0.48 and 0.85; on the 320-function dimer's table one visit takes
     23.1 s rebuilt against 2.0 s from H: and 1.2 s from C: (the table is
     small enough that the second read was probably cached).
     *Probing by symmetry, allowed by the owner:* growth probed every internal
     coordinate twice, and methane's tenth-of-the-way rounds were taking two
     hours. A coordinate that a symmetry of the molecule (a permutation of its
     atoms keeping every distance) carries from an earlier one is no longer
     probed: its prediction for a candidate on an atom is the earlier one's for
     the same rung on that atom's image. Equivalent coordinates agree only to
     the molecule's residual asymmetry, so this changes results at that level,
     which the owner accepted once measured — on methane at its seed basis,
     2.3e-3 of a tolerance at worst against predictions up to 8.2, the first
     eight groups picked the same, 208 s against 40; on water 5.6e-3 and the
     same picks. Methane's first five rounds were grown probing everything.
   - **E8a, a reference without a functional.** *The owner's decision, after
     the liquid's g(OO) and a review of the literature (below).* The functional
     is not what is being derived; its error is what the first liquid measured.
     The literature has no functional right for every molecule: the best
     overall (omegaB97M-V) is fitted and costs a hybrid, the constraint-based
     ones (SCAN, r2SCAN, with rVV10) still over-structure water, vdW-DF-cx is
     weaker on hydrogen bonds, and the exchange tuned to dimers (optB88,
     optPBE) is tuned to benchmark numbers the engine did not compute. And
     water's local structure is set by two- *and* three-body energies (three-body
     about 15-20% of the interaction energy in cyclic clusters), which a
     pair-additive law cannot carry whatever it is fitted to. So the reference
     moves from a functional to **wavefunction theory from the same
     ingredients**: Hartree-Fock and second-order perturbation theory (RI-MP2)
     on the density-fitted table the Kohn-Sham solver already builds
     (`src/electrons/hf.rs`), with nothing fitted and nothing chosen but a basis
     and an auxiliary basis, both of which the engine derives. Spin-component
     scaled MP2 molecular dynamics of liquid water (aug-cc-pVDZ, embedded
     fragments) gets 4.4-4.7 neighbours against 4.3-4.5 measured. Its known
     fault is dispersion between large polarisable molecules (benzene dimers),
     which wants the next term in the series; the stages say where that is
     looked for. The stages, each with the measurement that settles it:
     1. *Water dimer* against CCSD(T)/CBS (5.02 kcal/mol, S22).
     2. *Dispersion and the other hydrogen bonds:* ammonia, methane, the ethene
        complexes, formic acid (S22).
     3. *The ten trimers already computed with DFT*, at MP2: is the three-body
        term attractive, as the review says it should be, and how big?
     4. *A law with two- and three-body terms and induction* fitted to MP2
        energies, the liquid's g(OO) the check: about 4.4 neighbours inside
        3.5 A and a second shell at 4.5 A.
     5. *The basis*, if stage 1 shows it matters, derived by what lowers the
        correlation energy and not tabulated.
     **Measured so far (stages 1 and 2, the S22 geometries, counterpoise
     corrected, the engine's cheap basis, frozen cores):**

     ```text
                      HF       MP2 corr    total     CCSD(T)/CBS   error
     water dimer     -3.574    -1.204     -4.778     -5.020        -4.8%
     ammonia dimer   -1.401    -1.647     -3.048     -3.171        -3.9%
     methane dimer   +0.367    -0.841     -0.475     -0.530       -10.5%
     ```

     Every one is under-bound by 4-10%, which is a basis that has not
     converged and not a method that has failed (a counterpoise-corrected
     energy approaches its limit from below). The basis is O: 5 s, 7 p, 5 d,
     5 f; H: 6 s, 4 p, 6 d: no g on oxygen and no f on hydrogen, where the
     quadruple-zeta sets have them. The code checks: fitted Hartree-Fock equals
     the four-index one (He 9e-12, H2 7e-8 Ha), RI-MP2 equals the four-index
     transformation on the same orbitals (He 1e-7, H2 2.9e-5 Ha, 0.09%), He's
     Hartree-Fock is -2.86167 (the limit is -2.86168), `tests/hf.rs`. A dimer
     takes about two minutes; Hartree-Fock is the cost, the MP2 step a few
     seconds.
     **Stage 3, the ten trimers at Hartree-Fock + MP2** (the same trimers and
     the same 29 pairs as the DFT ones, counterpoise, frozen cores, the cheap
     basis; `cluster-mp2-water-3-c<N>.txt`; about 17 minutes a trimer on the
     CPU):

     ```text
                     pair sums of the trimer (3 pairs)         three-body term
     centre   PBE exchange  revPBE exchange   MP2      PBE-x   revPBE-x   MP2
         0       -4.06         -1.17         -1.37     +0.359   +0.251   +0.014
        20       -4.86         -3.00         -3.15     -0.044   -0.029   -0.033
        45       -4.90         -0.53         -2.03     +0.370   +0.072   -0.204
        70       +1.86         +6.90         +4.91     +0.776   +0.371   +0.061
        95       -5.37         -2.22         -3.52     +0.123   +0.126   +0.052
       120       -3.07         -0.49         -0.98     +0.391   +0.352   +0.300
       145       -6.90         -4.12         -5.10     -0.518   -0.514   -0.520
       170       -8.10         -3.57         -5.33     +0.134   -0.160   -0.465
       195       -1.45         +1.15         +0.61     +0.065   +0.060   +0.020
       210       -6.54         -4.62         -4.90     -0.290   -0.273   -0.269
     mean over ten:                          -2.09     +0.137   +0.026   -0.104
     (standard error of the three-body means)           0.117    0.089    0.081
     ```

     **On the pairs a liquid is made of, MP2 sits between the two exchange
     forms.** PBE exchange is more attractive than MP2 by 2.25 kcal/mol a
     trimer (three pairs, 0.75 a pair; MP2's own pair sum averages -2.09, so
     PBE exchange binds these pairs about twice as strongly) and revPBE
     exchange less attractive by 0.92 (0.31 a pair, 44% under). That is the
     literature's PBE-DRSLL overbinding and revPBE-DRSLL underbinding
     measured on the engine's own liquid neighbours, with an independent
     reference, and it is the size of the error the first liquid had. MP2's own
     basis shortfall is about 5% in the dimers (stage 1), a small part of it.
     **The three-body term at MP2 is attractive on average (-0.104 +- 0.081)
     where PBE exchange's is repulsive (+0.137 +- 0.117)**, the sign the
     literature gives for each, though for compact triples it is small and
     scattered either way (the spread is 0.26 kcal/mol, and four trimers,
     0, 45, 70 and 170, carry nearly all the difference from PBE
     exchange; at 145 and 210 all three agree). It is mostly the Hartree-Fock
     part (induction and exchange); the correlation part is a few hundredths.
     MP2 pair energies of the 40 liquid pairs and the first 150 random ones are
     being computed (`phys-pairs water 150 --mp2`, `phys-pairs-liquid-gpu water
     bulk-water-298.snap 40 --mp2`, files `pairs-water-mp2.txt`,
     `pairs-water-liq-gpu-mp2.txt`; about 105 s a pair) for stage 4.
     **Stage 4, first half: a pair-additive law fitted to MP2.** The 40 liquid,
     150 random and 29 trimer pairs at Hartree-Fock + MP2 (219; `pairs-water-
     mp2.txt`, `-liq-gpu-mp2`, `-trimer-mp2`; about 105 s a pair on the CPU) fitted
     with the bisector site and C6 free, weighted at 500 K: 0.288 kcal/mol on
     the pairs fitted, 0.268 on the fifth held out (0.165 over the strongly
     bound ones), site 0.49 bohr out, charges +0.18 (O), +0.60 (H), -1.37 (the
     site). The bulk box (216 molecules, 298 K, 1 g/cm3, 48 ps):

     ```text
                         MP2 law    PBE-x law   revPBE-x law   measured
     heat of vaporis.     8.55       14.3         9.6          10.5 (about 12.5-13.5 classical)
     pressure            -976 bar   -6,595       -1,070       about 1
     first peak          2.55 at 3.05 A   3.4 at 2.95   2.58 at 3.15   2.57-2.75 at 2.80 A
     neighbours < 3.3 A  4.57        6.3           4.2          about 4.3-4.5
     neighbours < 3.5 A  6.07        8.0           6.1
     g at 4.1-4.8 A      0.78-0.80   0.61 (minimum)  0.69-0.72    second shell, 1.1 at 4.5 A
     ```

     **The pair-additive MP2 law has the same structure as the revPBE one and
     it is not water's:** the first shell 0.25 A too far out, 6 neighbours inside
     3.5 A where water has 4.4, no second shell at 4.5 A (g is flat at 0.8 from 4.1
     to 4.8 and peaks at 5.65). Its heat of vaporisation is low against the
     classical target for the reasons already given: no cooperativity (the MP2
     three-body term of a compact triple is -0.10 +- 0.08, but a liquid's
     molecules sit in chains and rings where the review puts the enhancement of an
     H-bond at 4-8% in the trimer and 45-55% in the pentamer), a basis 5%
     short in the dimer, and the monomer held rigid. **What the pair reference
     changed is the pair energy, not the liquid:** the structure did not move
     when the functional was replaced by perturbation theory, which says the
     missing physics is in the law, not the reference. The next piece is the
     law's non-additivity, and what it should be is the owner's decision, recorded here once taken.
   - **E8a, induction, the S22 set and the GPU stack (measured since the
     MP2 law).** *Polarisabilities are the engine's own:* the finite-field
     response of the molecule's Hartree-Fock and MP2 energies (19 solves,
     `phys-polar`) gives 8.68 and 9.908 bohr^3 for water; split to sites by the
     fit, O 9.2585 and H 0.7018. *The induction model* (`src/induction.rs`)
     puts a polarisable site on each atom with Gaussian-smeared dipoles
     (sigma = (sqrt(2/pi) alpha/3)^(1/3), so the damping is the size of the
     charge cloud and not a constant), solves the dipoles by conjugate
     gradients with a warm start, and its energy, forces and torques are
     checked against finite differences to 2e-9. The law refitted to the MP2
     pairs with induction explicit has an unseen-pair error of 0.306 kcal/mol.
     **The liquid it makes (298 K, 216 molecules, 1 g/cm3, 48 ps): U/N -8.889
     +- 0.009, heat of vaporisation 9.48 kcal/mol, pressure -650 +- 29 bar, first
     peak of g(OO) 2.62 at 2.95 A, first minimum 0.84 at 4.35 A, coordination to
     the minimum 10.7.** The pressure came up from -976 bar (pair law), but the
     structure is still not water's: a first shell of 10-11 neighbours and no
     tetrahedral gap. Induction was the hypothesis for the missing cooperativity
     and it is not sufficient; what is next (a three-body term, the basis
     shortfall, the monomer held rigid) is the owner's decision.
     *S22, counterpoise, Hartree-Fock + RI-MP2 on the engine's table, against
     CCSD(T)/CBS:* water dimer -4.778 (-4.8%), ammonia dimer -3.048, methane
     dimer -0.475, ethene-ethyne -1.599 (+5.9%), ethene dimer -1.495 (-0.2%),
     formic acid dimer -17.816 against -18.799 (-5.2%, 812 functions, 4460 s on
     the CPU). The shortfall is the basis: the derived one has no g on oxygen or
     f on hydrogen, and adding g(O) at 2.0 and f(H) at 1.6 takes the water dimer
     from -4.778 to -4.826. Completing the basis is a stage of its own.
     *The GPU stack.* Single precision is wrong for Hartree-Fock (exchange in
     f32 did not converge; the whitened integrals stored in f32 gave -164 Ha) and
     right for MP2's products (1.2e-3 kcal/mol on a pair). Double precision in
     WGSL works (`SHADER_F64`, `lf` literals) and the card's 1/32 rate is not
     the limit: the CPU spent its time re-whitening the table every iteration.
     `gpu/src/fock.rs` whitens once and keeps B[mn][k]: an iteration is 0.25 s of
     table work against 1.7 s on the 428-function dimer, 2.7x on the whole
     iteration (diagonalisation is now the larger part), agreeing with the CPU
     to 6e-12 Ha. *Three tiers* hold B when it is larger than the card: fixed
     256 MB segments, the card's memory first, system memory next (through a
     two-buffer ring), then a file, read by a thread that runs ahead; the
     segments are visited in index order whatever the split, so **the same
     bits come out of every split** (asserted in `gpu/tests/fock.rs`: the dimer
     all on the card, 4+9 and 4+3+6 gives HF -152.137433037466 and MP2
     -0.553504030616 each time, at 62, 84 and 93 s with the CPU busy). The
     density fit rides on the first orbital block's pass, and the raw table is
     released once the engine has its own copy. At the hexamer's 37 GB the
     bound is the exchange product, about 1e13 double-precision operations an
     iteration, not the passes (3 s each over PCIe); an estimate, to be
     measured on the Z440. *Duplicate jobs:* a restarted waiter was not killed
     first and two S22 jobs ran at once, doubling CPU load for a while; the
     timings of that period are inflated.
   - **E8b, a general intermolecular model: the investigation log.** *Started
     2026-10-08 on the owner's instruction (free rein to try options, record
     what worked and what did not). Nothing here replaces a decided method;
     it is evidence for the owner's decision on the model.*
     **Diagnosis, measured.** (1) *The simulator is sound:* a TIP4P/2005-like
     law (charges 0.5564 / -1.1128, an exp-6 fitted to its Lennard-Jones) run in
     `phys-bulk` gives a first g(OO) peak of 3.12 at 2.75 A, a minimum 0.63 at
     3.35 A, a second shell at 4.35 A and coordination 4.25 - water. (Its energy,
     -12.6 kcal/mol a molecule, is deeper than TIP4P/2005's because the exp-6 is
     only an approximation of the Lennard-Jones, so only its structure is a
     control.) The induction law's 10.7 neighbours are the law's, not the
     simulator's. (2) *The law's error by oxygen-oxygen distance* (`phys-diag`,
     MP2 total): 2.5-2.8 A mean -0.76, RMS 1.09 kcal/mol; 2.8-3.1 A -0.24 /
     0.33; 3.1-4.4 A about 0.0 / 0.24-0.27; beyond 4.4 A under 0.08. (3) *The
     training data is thin exactly there:* 10 of 219 pairs lie inside 2.8 A,
     because pairs were drawn at random orientation and almost none is
     hydrogen bonded. `phys-pairs --bias law.txt kT` now draws pairs where a law
     puts a liquid's neighbours (accepted with exp(-(E+6)/kT), induction
     included); 400 draws spread 7 / 38 / 85 / 77 / 97 / 96 over the shells
     below 2.5, 2.5-2.8, 2.8-3.1, 3.1-3.4, 3.4-3.8, 3.8-4.4 A. Computed at MP2
     on the GPU, about 80 s a pair with the CPU shared; `pairs-water-gpu-bias-mp2.txt`.
     **Literature (web, checked; an earlier survey from memory was partly
     confirmed).** *HIPPO* (Ponder group, JCTC 17, 7056, 2021): charge-penetration
     damping `1 - (1 + zeta r/2) exp(-zeta r)` on the permanent electrostatics,
     anisotropic multipolar Pauli repulsion `~ S^2/R` from orbital overlap,
     damped dispersion, induced dipoles; 27 SAPT dimers for its first stage and
     liquid properties after (density 996.5, dHvap 43.81 kJ/mol, g(OO) first peak
     2.785 A at about 3.0, minimum near 3.3 A); 37 parameters, the last two stages
     fitted to *measured liquid properties*, which the engine does not do.
     *MEDFF* (JCTC 2017, doi 10.1021/acs.jctc.6b00969): pair-additive, every term
     from the monomers' electron densities (SAPT-shaped), exactly one linear
     parameter each for exchange-repulsion, dispersion and induction, close to
     universal across S66x8. *AVDO* (arXiv 2510.25629): exchange-repulsion
     `K * integral(rho_A rho_B)` over the *valence* densities, one universal
     K (~41 bohr^2), trained on S66, 0.5 kcal/mol at equilibrium, 3.6 on the
     repulsive wall, dimers only. *DensIP* (arXiv 2608.20753): electrostatics
     exact from the densities (penetration included), AVDO repulsion (2
     parameters), Gaussian induced dipoles, many-body dispersion; 4 universal
     parameters; 0.7 kcal/mol on unseen molecules; no liquid reported.
     *Van Vleet et al.* (JCTC 2016, arXiv 1606.00734): a Slater-ISA overlap
     repulsion beats Born-Mayer over a broad range. *MB-pol:* 42,508 dimers and
     12,347 trimers (CCSD(T)); fitted, not derived. *Point multipoles
     underestimate the near-field potential* (Piquemal, Cisneros): penetration
     is the standard remedy. **What this says for the engine:** the field has
     converged on the architecture the axioms ask for - terms derived from the
     monomer's own density with one or a few universal scale parameters - and no
     published liquid-water result exists for the fully derived members of it
     (MEDFF, DensIP), only for HIPPO, which is tuned to the liquid.
     **Tried, E8b.** (a) *Free charge widths fitted to the pair energies*
     (`phys-fit --sigma`): fitted RMS 0.277 but unseen 0.564 against 0.306, and
     unphysical charges (+9.5 on oxygen, -10.9 on the extra site) - the pair
     energies cannot fix a width; it has to come from the density. Did not
     work. (b) *Charges from the density, no pair energy* (`phys-esp`):
     Hartree-Fock potential on Merz-Kollman shells; the engine's charges come
     out hydrogen +0.56, extra site -1.11 at 0.42 bohr, oxygen about 0 - TIP4P's
     - with a dipole of 2.007 D (Hartree-Fock's overestimate) and a potential
     RMS of 1.0e-3 hartree/e, nearly independent of where the site is.
     (c) *Gaussian charges fitted to the near-field potential too* (shells 1.0
     to 2.2 times the van der Waals radius, `phys-esp --gauss`): potential RMS
     1.6e-3 against 4.3e-3 for the best point charges on the same points, 2.6x;
     widths O 1.70, H 0.50, extra site 1.85 bohr. Penetration is real in the
     density; the point-charge law has none.
     (d) *Fitting the repulsion and dispersion around the density's
     electrostatics* (`phys-fit --esp`, charges and Gaussian widths held, the
     dipole scaled to MP2's: the field derivative of the MP2 energy gives
     1.865 D against 1.855 measured, Hartree-Fock's density 1.995 D, a scale
     of 0.9348 - `phys-esp --gauss --mp2-dipole`): beyond 5.5 A the law is
     within 0.009 kcal/mol of MP2 with nothing fitted in its electrostatics and
     C6 from the E6 kernel, against 0.022 for the freely fitted charges; but
     the unseen RMS is 0.52 against 0.31, and by shell the law is 0.2-0.25
     kcal/mol too repulsive from 3.1 to 4.4 A in the MP2 column and not in the
     Hartree-Fock one (bias +0.03 to +0.05), so the missing attraction is the
     correlation energy's, and 1.2-1.3 kcal/mol too attractive from 2.5 to 2.8
     A in both: the isotropic atom-atom Born-Mayer cannot make the
     hydrogen-bond contact hard enough. **Both are model-form errors of the
     repulsion/dispersion, not of the electrostatics.** *A defect found on
     the way:* `SiteSite::to_text` did not write the charge widths (a
     replacement that silently did not apply), so every law written by the
     first `--sigma`/`--esp` fits carried none and was read back as point
     charges; `phys-diag` and `phys-bulk` evaluated those laws wrongly, and the
     first diagnostics of the Gaussian laws and the first liquid run with one
     are void. Fixed, with the widths also used for the field the charges make
     on the induced dipoles (`Charge::sigma`; the finite-difference force test
     now has a smeared charge in it).
     (e) *Two stages* (`phys-fit --two-stage`: Hartree-Fock's energies fit
     the repulsion with no dispersion in the law, then the total energy fits
     the dispersion and its own damping exponent around that repulsion): the
     3.1-4.4 A shell improves (bias +0.05 to +0.11, RMS 0.18-0.23, against
     +0.2 to +0.25 and 0.32-0.35 with C6 held at the E6 values in one stage, and
     0.24-0.27 for freely fitted charges), but the fit takes the damping
     exponents to 770, 3571 and 4.5e25 - a step, not a damping - and O-H
     dispersion with C6 = 0 and a C8; it is using the terms as a cutoff. The
     unseen RMS is 0.50, no better. Model-form, again. The 2.5-3.1 A error
     (-1.3 and -0.3) is untouched, as it is in the Hartree-Fock column.
     (f) *Liquid with the density-derived electrostatics and E6's C6, one
     stage:* U/N about -8.0 kcal/mol, pressure +2200 bar after settling (run
     stopped for CPU), the opposite sign from every earlier law: underbound
     and over-repulsive, as the 0.2-0.3 kcal/mol too repulsive mid-range shell
     predicts across ten neighbours. (The run before it used a law that had
     lost its widths; void.) (g) *Sites where the localised orbitals put the
     lone pairs* (`electrons::localise::boys`, `phys-esp --sites`): Boys
     localisation of water's valence orbitals gives two bond centroids 0.984
     bohr from oxygen and two lone pairs 0.564 bohr from it, +-0.499 bohr out of
     the plane and 0.214 bohr back along each bond's side of the bisector,
     with the density unchanged to 1e-10 (`tests/localise.rs`). Charges and
     widths fitted on those positions (oxygen -2.75, lone pairs +0.83, widths
     1.65 / 0.44 / 0.42 bohr) reproduce the potential worse than Gaussian
     charges on the atoms and a bisector site (4.3e-3 against 1.5e-3
     hartree/e): the centroid is too close to the oxygen to add anything the
     oxygen's own broad Gaussian does not already say. Did not help.
     *Where this leaves it:* the electrostatics are derived and their
     long-range error is 0.009 kcal/mol; the open problem is the
     hydrogen-bond contact (2.5-3.1 A) and the 3-4.4 A shell, where the
     isotropic atom-atom repulsion and dispersion are wrong by 0.2-1.3
     kcal/mol, and where the training data was thin. The biased pairs are
     the data for that; the next step is to refit on them (and to judge the
     repulsion form against the literature's anisotropic overlap models) before
     adding any more structure to the law.
     **Result (2026-10-08): the first law whose liquid is water-like in
     density and first shell** (`law-water-mp2-derived-esp.txt`,
     `gOO-water-298-mp2-derived-esp.txt`). Its electrostatics are the
     monomer's own (Gaussian charges fitted to the Hartree-Fock potential,
     scaled to the MP2 dipole, `esp-water-gauss-mp2.txt`, nothing fitted to a
     pair energy), its dispersion coefficients the E6 kernel's (C6, no C8), its
     induction the engine's polarisabilities with the charge clouds' widths in
     the field; only the Born-Mayer repulsion of the three atom pairs was
     fitted, to 380 MP2 pairs weighted at 1000 K (`phys-fit --bisector --esp
     --no-c8 --c6`). Pair error: 0.434 kcal/mol unseen in the total, 0.352 in
     Hartree-Fock's column (0.495 and 0.448 at 300 K weights). **The liquid, 298
     K, 216 molecules, 1 g/cm3, 48 ps: U/N -9.228 +- 0.016 kcal/mol, heat of
     vaporisation 9.82, pressure -41 +- 44 bar, g(OO) first peak 2.88 at 2.85
     A, coordination 4.63 inside 3.3 A (5.57 inside 3.5, 2.87 inside 3.0).**
     Against the induction law that preceded it (U/N -8.9, -650 bar, first peak
     2.62 at 2.95 A, 10.7 inside the minimum at 4.35 A) the density is right
     with no tuning to it, and the first shell has water's four to five
     neighbours. **Not yet water:** past 3.3 A g(OO) is flat at 0.90-1.00 to 6 A,
     with no first minimum below 0.9 and no second shell at 4.5 A (experiment:
     0.8 at 3.4 A, 1.15 at 4.5 A); the tetrahedral correlation between a
     molecule's neighbours is absent. Pair-additive laws are known not to give
     it (the three-body energy is 10-20% of the binding), and the
     hydrogen-bond contact (2.5-3.1 A) is still 0.5-0.6 kcal/mol too
     attractive in the pair fit. The heat of vaporisation is low against the
     classical target of 12.5-13.5 (the zero-point correction above). *Tried
     and not working, same session:* repulsion sites at the localised-orbital
     lone pairs (`phys-fit --lp`) - the fit stalls in poor minima (RMS 1.6
     unseen at 1000 K weights; a free C8 with weak damping first put a spurious
     long-range term in); the weight floor and the logarithmic parameters make
     those pairs hard to find from a plain start.
     **Later the same day: where the pair law is wrong, measured, and a
     better one.** (h) *The 5% stand-in for a complete basis* (pair energies
     scaled by 1.05, refitted): U/N -9.70, heat of vaporisation 10.30, pressure
     -613 bar, first peak 3.01, 4.71 inside 3.3 A and still no second shell
     (g = 0.89-0.91 from 3.5 to 4.5 A): **the basis shortfall is not why the
     second shell is missing.** (i) *Tetrahedrality, measured on the snapshots*
     (`scratchpad/tetra.py`: the order parameter q of each molecule's four
     nearest neighbours, and hydrogen bonds by O-O < 3.5 A and H-O...O < 30
     degrees): TIP4P-like control q 0.72, 3.78 hydrogen bonds a molecule; the
     density-derived law q 0.58, 3.26; with pair energies scaled 5% up, q 0.51,
     3.15 - stronger isotropic attraction compacts without orienting. (j)
     *Pair error by how nearly the contact is a hydrogen bond*
     (`phys-diag`, inside 3.3 A): straight bonds are fitted to 0.23 kcal/mol
     RMS, bent contacts to 0.7: the law lacks orientation dependence, not
     strength. (k) *The exact first-order electrostatics* (`phys-es-gpu`: the
     two monomers' Hartree-Fock densities in the pair's basis, nuclei and
     electrons, through the same fit; 71 pairs, about 45 s each): the Gaussian
     charges fitted to the potential outside the molecule are 1.1 / 2.0 / 4.0
     kcal/mol too weak at 2.8-3.1 / 2.5-2.8 / below 2.5 A of oxygen separation,
     most for straight hydrogen bonds (1.5-1.8 for bonds within 50 degrees, 0.5
     for 50-80). A potential fit outside the van der Waals surface does not see
     penetration. (l) *Cores and clouds* (`phys-esp --cloud`): the oxygen and
     hydrogen nuclei, less their 1s electrons, as points (+6, +1), and the
     eight valence electrons as Gaussian clouds on the oxygen, each hydrogen
     and the bisector; fitted to the potential it overshoots (-6.3 / -3.3 /
     -1.7 kcal/mol), fitted to the exact electrostatic energies themselves (half
     the pairs held out, the dipole held to MP2's 1.865 D) it gives **0.26 RMS on
     the fitted pairs and 0.41 on the held-out, against 1.9 before**: the
     oxygen's valence cloud 5.44 electrons, 0.76 bohr wide; the bisector
     cloud 1.65 electrons, 1.92 bohr, 0.303 bohr from the oxygen; each hydrogen
     0.45 electrons, 0.32 bohr - a net point charge of about +0.55 on each
     hydrogen, which is what the point-charge models arrive at by fitting. The
     reference is a monomer property, not a supermolecular energy.
     (m) *Repulsion as the overlap of those same clouds* (`SiteSite::overlap`,
     `phys-fit --overlap`: `K exp(-r^2 / (s_a^2 + s_b^2))` between clouds,
     which is what a repulsion proportional to the overlap of valence
     densities - AVDO, DensIP - comes to for Gaussian clouds; no per-atom
     Born-Mayer at all; six strengths, three of which the data determines): 380
     MP2 pairs at 1000 K weights, **0.236 kcal/mol fitted, 0.454 unseen** (with
     Born-Mayer on the cores: 0.52 and 0.64), by shell 0.60 / 0.34 / 0.22 /
     0.13 / 0.09 from 2.5-2.8 to 3.8-4.4 A against 1.17 / 0.57 / 0.30 / 0.28 /
     0.18, and bent contacts 0.3-0.5 against 0.9-1.4. **The liquid it makes is
     not better:** U/N -10.36, heat of vaporisation 10.96 (the classical target
     is 12.5-13.5, the measured 10.5), pressure -1956 +- 98 bar, first peak 2.38
     at 2.75 A (low and broad), 4.45 neighbours inside 3.3 A, g(OO) flat at
     0.92-0.99 beyond 3.4 A, q 0.56, 3.45 hydrogen bonds a molecule. A pair law
     good to 0.1-0.3 kcal/mol is not good enough for a liquid's pressure: the
     virial is a sum of slopes over a dozen neighbours, and the fit constrains
     energies. The slopes of the repulsive wall are what pressure and the first
     peak's width answer to, and MP2 gradients (the engine has energies only)
     would constrain them directly. Files: `law-water-mp2-cloud-overlap.txt`,
     `gOO-water-298-mp2-cloud-overlap.txt`, `esp-water-cloud-mp2dip.txt`,
     `es-water.txt` (the exact electrostatic energies).
     **Pressure is the force, and the force was off in the middle
     distances (2026-10-09).** Both final overlap laws (400 biased pairs,
     weights at 1000 K and 3000 K) gave the same liquid: pressure -1701 / -1436
     bar, heat of vaporisation 10.90 / 10.73, first peak 2.36 / 2.35 at 2.75 A,
     3.53 / 3.32 hydrogen bonds a molecule: the weights do not matter. So the
     slope of the pair energy along the line between the centres of mass
     (orientations fixed), which for rigid molecules is minus the force on the
     centres and is what enters the virial, was computed by MP2 for pairs by
     moving the second molecule 0.1 bohr either way (`phys-es-gpu --deriv`,
     two counterpoise energies a pair, about 2.3 min a pair; 98 of about 110
     pairs when this was written, `deriv-water.txt`). **The law's slopes
     against MP2's** (`phys-diag --slopes`, kcal/mol per bohr; law minus MP2):
     inside 2.8 A +0.97 (rms 1.48), 2.8-3.1 A +0.23, 3.1-3.4 +0.04, 3.4-3.8
     +0.04 (rms 0.12) and 3.8-4.7 +0.04, where MP2's own slopes are 0.19-0.23:
     **the law pulls 20-25% too hard at 3.4-4.7 A.** A bias of 0.045 kcal/mol
     per bohr over the 16 neighbours there is, as a virial, about 2000 bar (the
     arithmetic: 16 x 1/2 x 7.5 bohr x 0.045 / (3 x 202 bohr^3 per molecule)),
     which is the pressure error. A pair law that reproduces energies to 0.1-0.3
     kcal/mol can be wrong in its mid-range force by a quarter. Fitting the
     slopes (60 of them, weight 3) with the repulsion free changed nothing in
     the liquid (-1856 bar): the error is in the dispersion, which was held at
     E6's C6 (O-O 17.48, O-H 6.33, H-H 2.38 hartree bohr^6; 52 in all). **With
     the C6 free and the slopes in the fit** the pair error is the same (0.246
     fitted, 0.334 unseen) and the dispersion is O-H 8.86 and nothing else, 35
     in all: a third less than the kernel's. **The liquid:** U/N -10.35 +- 0.03,
     heat of vaporisation 10.94 against 10.5 measured, **pressure -448 +- 63 bar
     (from -1701)**, first peak 2.53 at 2.75 A, 4.44 inside 3.3 A, a faint second
     shell (1.06 at 4.75 A), tetrahedral q 0.61 (TIP4P-like control 0.72, the
     earlier derived laws 0.51-0.58), 3.54 hydrogen bonds a molecule (3.78 for
     the control). The best so far on every measure, with nothing in its
     electrostatics, induction or repulsion's sizes tuned to a liquid; the
     dispersion is the one place pair data decided a number the engine had
     derived, and it was decided by slopes MP2 computes. Files:
     `law-water-mp2-cloud-slopes.txt`, `gOO-water-298-mp2-cloud-slopes.txt`,
     `deriv-water.txt`, `tetra.py`. *Open:* the pressure is still -450 bar, the
     first peak still low, the second shell weak; the dispersion split between
     atom pairs is degenerate (all on O-H); a hexamer at MP2 would test
     four-body and higher terms.
   - **E8c, a molecule that moves: water three ways, and the comparison.**
     *The owner's decision, 2026-10-09, after asking whether the force and
     torque data would also need the molecules' own wiggle and flex: all
     three treatments are to be built for water and their liquids compared.*
     Every law above is for a rigid molecule at the shape `phys-grow` relaxed
     it to (O-H 0.9689 A, H-O-H 104.21 degrees: PBE's equilibrium in the
     engine's basis, 0.011 A longer than MP2 at the basis limit, and close to
     the measured ground-state average of 0.9724 A / 104.5, which is a
     coincidence of two errors and not a derivation). *(1) Rigid, at a
     derived vibrationally averaged shape:* the monomer's MP2 energy over the
     internal coordinates (r1, r2, theta) gives the potential, the ground
     state's averages of r and theta follow from it, and the pair data, slopes
     and torques are recomputed at that shape. *(2) Rigid where it is stiff,
     flexible where it is soft:* for water there is no torsion, so the
     hybrid is the bonds held at length and the bend free - H-O-H as a degree
     of freedom with its derived bending potential, the two O-H bonds
     constrained; for a chain (methanol's methyl rotor first) the same idea
     is rigid segments joined by torsions. This is the owner's option, read for
     water by the engine's author as stated; if the intention was something
     else for a molecule with no torsion, it is to be said. *(3) Fully
     flexible:* all three internal coordinates move, on the monomer's derived
     potential, with the intermolecular law's parameters following the geometry
     (the cloud model refitted over the same grid, so the dipole rises as the
     bonds lengthen), an atomistic integrator beside the rigid-body one
     (`liquid.rs` carries rigid bodies and their torques; the small time step
     and the missing zero-point motion of a classical flexible model are the
     known costs). **What all three share and must be built first:** the
     monomer's potential energy surface at MP2 in the engine's own basis on a
     grid of (r1, r2, theta) (about 200 energies of a 214-function molecule,
     minutes each at worst), checked against the measured fundamentals (3657,
     3756 and 1595 per cm) before anything depends on it; and the pair data of
     the later stages, sampled at the shapes the molecule takes, not at one.
     **Done when:** the same liquid (298 K, 1 g/cm3, at least 100 ps, the
     tetrahedral order and hydrogen-bond counts of `scratchpad/tetra.py`) is run
     for the rigid law above and the three, and one table gives U/N, heat of
     vaporisation, pressure, g(OO)'s first peak, minimum and second shell, q,
     hydrogen bonds a molecule and the liquid's mean dipole for each, with the
     monomer's frequencies beside the measured ones. *Order:* the surface, then
     (1), then (2), then (3); each is reported before the next is begun.
     *Not yet decided, and not mine:* how far chains are taken (methanol's rotor
     is the first test of (2)), and whether (3) is the general method the
     engine keeps or one of the three the comparison removes.
     **E8c, the surface (2026-10-09).** `phys-pes` computed water's Hartree-Fock
     + RI-MP2 energy (frozen core, the default basis, the method the pair
     energies use) over 252 points of (r1 >= r2, theta): r from 0.86 to 1.16 A,
     theta from 88 to 124 degrees, 4-7 s a point; `pes-water.txt`. `phys-vib`
     fits it (a quartic in the two bond displacements and the angle's, the data
     mirrored for the hydrogens: 35 terms to 448 points, **rms 3.1 cm^-1**), and
     from it: **minimum r_OH 0.96154 A, theta 104.145 degrees** (the pair data's
     shape so far, PBE's: 0.9689 A, 104.21; MP2 at the basis limit, 0.9575;
     measured equilibrium 0.9572, 104.52); **harmonic frequencies 1626, 3847 and
     3973 cm^-1 against the measured harmonics 1649, 3832 and 3943** (1.4%, 0.4%,
     0.8%: the surface is good, the first check the plan asked for passes), the
     six others under 3 cm^-1; zero-point energy 4724 cm^-1 (measured 4638). The
     **ground-state average shape**, from the normal coordinates' means moved by
     the cubic terms and their Gaussian spreads, sampled with the curvature of
     the coordinates in it: **<r_OH> 0.97894 A, <theta> 104.078 degrees**
     (<1/r> gives 0.97425 A; the choice of average is the first treatment's
     one open judgement - r_OH alone differs by 0.005 A between them). Neither
     is the 0.9689 the rigid law was built on, which sits between the minimum
     and the average.
     **E8c, the pair data for a molecule that moves (2026-10-10, the owner's
     decision).** The pair data of the flexible treatments is not taken at a
     few chosen shapes, which for water would have been symmetric stretches and
     bends only and could not have represented one hydrogen moving and not the
     other - the common case in a longer chain. *Each molecule of each pair is
     drawn separately from the monomer's own energy surface* (`pairs::FlexDraw`,
     `--flex surface.txt [T]`): `exp(-E/kT)` over every internal coordinate, at
     a sampling temperature of 1500 K by default (wider than the 298 K liquid,
     so the law is anchored beyond the shapes the liquid reaches; the 1500 is
     the engine's author's choice and is a parameter), confined to the region
     the surface was fitted over. Measured on the draw: mean |r1 - r2| 0.106
     bohr (0.056 A), so asymmetric stretches are the rule. One dataset serves
     options 2 and 3. Water's surface is the only one that exists; a molecule
     with more coordinates needs its own `phys-pes` surface before `--flex`
     will draw it (it refuses rather than use water's). Run as 100 uniform and
     300 biased pairs (more than the rigid law's 60 and 200, for six more
     coordinates), `scripts/e8c-flex-data.sh`. *Found while building it:* the
     biased draw ignored a cloud law's `site` lines, so its pairs were
     unneutral (thousands of kcal/mol at any separation) and it never accepted
     one; it spun on pair 0 for 37 minutes. Fixed, and the draw is unchanged
     for the earlier data (pairs 0 and 1 at 4.60 and 6.16 bohr as before).
     **Still to do, and the part the plan did not specify:** *a law whose
     numbers follow the geometry* (charges, widths, sizes of the sites; the
     polarisabilities; the dispersion and overlap terms), fitted to that
     dataset, with `phys-es-gpu`'s exact first-order electrostatics and slopes
     taken at each pair's own shapes. The form of the dependence is the open
     choice - polynomial in (r1, r2, theta) about the averaged shape, or a
     per-molecule fit of the cloud model to its own electrons at each drawn
     shape - and is the owner's to take when the data exists to compare them.
     **E8c, a cloud refit that cannot be started from the potential fit
     (2026-10-10).** `scripts/water-shape.sh` started the refit to the exact
     electrostatic energies from `phys-esp --gauss --cloud --mp2-dipole`'s
     output, which overshoots (see (l) above) and is degenerate: charges
     -6.40 / -1.93 / +0.165, widths of 1e-15 and 1.6e15 bohr. From it the
     refit on the averaged shape's 66 exact energies *stayed* degenerate -
     charges -80.6 / +72.3, a width of 1.1e14, **7.3 kcal/mol rms fitted and
     8.4 held out, a dipole of 4.92 D** - and finished without an error. The
     shape was not the cause: the same stage on the original shape gives the
     same degenerate start (potential RMS 1.63e-2, hydrogen width 1.2e15).
     Started instead from the cloud fitted earlier (`esp-water-cloud-mp2dip.txt`,
     the hydrogen sites moved to the new bond length), the same data give
     **0.39 fitted, 0.36 held out, a dipole of 1.873 D** (MP2: 1.865), widths
     1.80 / 1.15 / 1.19 bohr. The script now does this. **To check on every
     later run:** `cloudfit.log`'s "after" line should read under about 1
     kcal/mol rms with a dipole near 1.87 D and no charge of tens of electrons;
     the refit reports a bad fit as a result and not as a failure, so nothing
     stops a run on it. A second shape, or a molecule with no earlier cloud to
     start from, has no sound start yet: that is what the fit needs next.
     **E8c, treatment (1) done: the rigid law at the averaged shape (r_OH
     0.97894 A, 104.078 degrees; 2026-10-11).** The whole pipeline
     (`scripts/water-shape.sh`: 60 uniform and 200 biased MP2 pairs, exact
     electrostatics, cloud refit, slopes, torques, fit, 100 ps liquid), in
     `runs/e8c/avg/`. Cloud refit 0.39 fitted / 0.36 held out kcal/mol, dipole
     1.873 D; the law 0.256 fitted / 0.178 unseen (PBE exchange partner),
     with 66 slopes and 135 turns. **The liquid** (298 K, 216 molecules, 1
     g/cm3, 80 ps sampled): U/N -11.13 +- 0.02 kcal/mol, heat of vaporisation
     11.72, **pressure -1007 +- 116 bar** (the rigid law at the old shape:
     -1956), g(OO) first peak 2.73 at 2.75 A (was 2.38), first minimum 0.88 at
     3.95 A, second peak 1.09 at 4.85 A, 7.49 neighbours to the minimum,
     tetrahedral q 0.614 (was 0.56), 3.56 hydrogen bonds a molecule (was
     3.45). Every number moved toward the measured liquid; none is there, and
     the first minimum is shallow and far out (measured ~0.8 at ~3.3 A). The
     mean dipole is not reported by `phys-bulk`.
     **The measured case for a law that follows the geometry (2026-10-11).**
     Option 1's law, its sites moved with the atoms and its numbers unchanged,
     evaluated on the flex pairs against MP2: **0.26 kcal/mol on its own
     rigid pairs, 0.28 on the flex uniform pairs (mostly far apart), 0.91 on
     the flex biased pairs**, rising with how unequal the two bonds are
     (0.47 / 0.79 / 1.27 kcal/mol over thirds of bond difference). The sites
     moving is not enough; the law's numbers have to follow the shape.
     **Option 2's choices (the owner authorised going straight on, 2026-10-10;
     all inside the item):** bonds held at the ground-state average 0.97894 A
     (not the surface minimum 0.96154), angle free on the monomer's surface at
     that bond length; its own pair data, `--flex ... --bonds-at 0.97894`
     (`scripts/e8c-bend-data.sh`: 60 uniform, 250 biased, fewer than the
     flexible-all set because one coordinate moves), so the bend-dependent law
     is fitted to a bend and not to stretches it will never meet.
     **E8c, a maybe-check (the owner, 2026-10-11): the force on each atom
     from a change of geometry, measured directly.** The pair data are
     static energies, and the slopes and turns move the pair as a whole; how
     the interaction responds when a molecule's own atoms move (the jostling
     the flexible treatments exist to capture) is inferred from the fitted
     law's dependence on shape, never measured. A direct MP2 measure - the
     pair energy at a displaced atom, the difference over the displacement,
     compared with the law's force on that atom - would test it where it
     matters. Not scheduled; to be done if the flexible liquids disagree with
     the rigid ones in a way the law's fit does not explain, or on request.
     **E8c, where the pair data should be drawn from (the owner agreed,
     2026-10-11; to be taken up at the option 3 check-in, option 2's data is
     unchanged).** The 1500 K draw of `--flex` is a weight for choosing the
     shapes of one isolated molecule, not a simulated temperature: nothing
     boils. It is the engine's author's first guess, between the classical
     298 K spread and the zero-point-equivalent temperatures of the bend
     (about 1150 K) and the O-H stretch (about 2700 K, so the stretch is
     under-covered). The most accurate data for a *classical* flexible liquid
     is drawn from what that liquid visits, with its neighbours: **self-
     consistent sampling**, i.e. run the liquid on the current law, take pairs
     (and clusters) from its snapshots at their actual geometries
     (`pairs::run_snapshot` already does this for the rigid work), compute MP2
     there, refit, and repeat until the visited geometries stop changing. The
     wide draw stays as the first round and as the anchor in the tails, since
     a law fitted only to the distribution it makes is unconstrained just
     outside it. For *real* water the nuclei are quantum, and the correct
     distribution comes from path-integral sampling, which the plan's
     classical treatments do not do; the known cost of a classical flexible
     model is recorded under (3) above.
     **E8c, treatment (3): the form of the geometry-following law (the owner,
     2026-10-11).** A polynomial in water's (r1, r2, theta) would be a solution
     for water only (a larger molecule has 3N-6 coordinates and periodic
     torsions), and the engine's method is to be general. So **a hybrid**:
     (i) the terms that are *properties of the monomer* - the cloud charges and
     widths, the dipole, the polarisabilities - are **derived from the
     monomer's electrons at each geometry** (the cloud refit takes 1.7 s) and
     stored, then interpolated, the geometry described by *local, atom-based*
     quantities (each bond's length, the angles at an atom) and not by a
     molecule-specific coordinate list, so the description transfers between
     molecules; (ii) the terms fitted to *pair* energies - the cloud-overlap
     repulsion and the dispersion - are already site-to-site and follow the
     atoms' positions, and are first tested for whether they need any further
     geometry dependence at all. **Part of option 3, a measurement before the
     form is fixed:** fit the geometry-following law twice on the flexible pair
     data - with only (i) moving, and with (ii) moving as well - and report how
     much each is worth, against the fixed-number law's 0.91 kcal/mol on the
     flex biased pairs. *Still open:* the interpolation scheme for (i), and what
     the cloud refit starts from at an arbitrary geometry (it needs a sound
     start; see the degenerate-start entry above).
     **E8c, a wider second set of flexible pair data (the owner, 2026-10-11:
     "collect more first, and if the GPU is idle run the wider data too").**
     The same draw at a sampling temperature of 2700 K (the O-H stretch's
     zero-point-equivalent; the first set's 1500 K under-covers it), 100
     uniform and 300 biased pairs, in `runs/e8c/flexwide/`, by
     `scripts/e8c-flexwide-data.sh`, which runs only while no other GPU program
     is running (it waits before each chunk of five pairs), so it fills the gaps
     a liquid or a fit leaves and does not slow another stage. The draw stays
     inside the surface's fitted region (bonds 0.86-1.16 A, angle 88-124
     degrees), which is the most it can reach until `phys-pes` is run over a
     wider one. Whether the fit needs it, and whether to add the
     self-consistent rounds, is read from the hybrid fit's two-fit measurement.
     **E8c, quantum nuclei (the owner, 2026-10-11).** The flexible liquids
     move their nuclei classically, so a classical hydrogen has no zero-point
     motion, its O-H bond is stiffer than real water's, and a classical
     flexible model on an accurate surface tends to over-structure the liquid
     (sharper peaks, more hydrogen bonding). **Treatment (3) is run classically
     and the table states this as its limit** - options 2 and 3 may read worse
     than option 1 for this reason alone, and are to be judged against each
     other with that in mind. **A step after option 3, for comparison against
     that stated limit: the same liquid by path-integral molecular dynamics**,
     each molecule a ring of 16 to 32 copies (the number to be set by
     convergence of the O-H bond length and the energy), on option 3's law, so
     the difference between the two runs is the zero-point effect alone. It
     costs 16 to 32 times the force evaluations of one classical run - a day
     or more of CPU for 100 ps - and is the correct distribution for real
     water's nuclei, which the sampling-temperature draw of the pair data only
     approximates (see the entry on where the pair data should come from).
     The cheaper approximation (a quantum thermal bath) is not planned.
     **E8c, the cost of an all-atom liquid, and the GPU (the owner,
     2026-10-11).** The O-H stretch's 9 fs period needs a step of about 0.5 fs,
     so 100 ps is about 200,000 steps, each with the induced-dipole solve for
     216 molecules; the liquid code (`liquid.rs`, `induction.rs`, `flex.rs`) is
     CPU only and one flexible liquid is expected to take several times option
     1's 1.3 hours. **Part of option 3:** (i) *time* a flexible run (the option 2
     liquid is the first, bonds held, and gives the integrator's cost) and
     report steps per second and where the time goes; (ii) *port to the GPU
     the parts of the liquid that would benefit, and test the benefit* - the
     pair-force and induced-dipole loops first, the solve's iterations kept on
     the card, and written for a batch of replicas from the start, because the
     path-integral step's 16-32 beads are independent copies of one system and
     are where a GPU pays most; (iii) **double precision on the GPU, kept**:
     the 1/32 rate of this card's `f64` is no longer a concern, so the port
     does not drop to `f32` and should agree with the CPU run to the tolerance
     the solve already holds (the chunked, fixed-order sums of
     `induction::solve` are the model for a deterministic reduction on the
     card). Engineering time is explicitly acceptable in exchange for shorter
     computation. The multiple-time-step integrator is a further option if the
     measurement calls for it.
     **E8c, generality (the owner, 2026-10-11).** *The method is proven on
     water first and generalised after; the general solution is the end this
     work is for.* So option 3 is built for water, and the work of making it
     general - a monomer energy surface from `phys-pes` for any molecule (only
     water has one), torsions and rigid segments for chains (methanol's methyl
     rotor first, as the test of treatment (2)), and the flexible integrator,
     law and GPU code written for any molecule - follows once the comparison
     shows what is kept. **Constraint while building for water:** nothing is
     chosen that cannot generalise - the hybrid law describes a geometry by
     *local, atom-based quantities* and not water's (r1, r2, theta); the
     integrator takes atoms and constraints and not a three-atom molecule; the
     GPU port is batched and carries no assumption of three atoms; and a place
     that is water-only says so, as `--flex` does ("needs its own surface")
     rather than quietly using water's.
     **E8c, the flexible liquid timed (2026-10-11).** `phys-flexbulk`
     (`src/bin/flexbulk.rs`) runs the flexible liquid with `phys-bulk`'s
     protocol and measurements, plus the molecules' own energy, the mean bond
     and angle, and a heat of vaporisation that uses the classical gas
     molecule's mean internal energy by quadrature over the surface. Timed on
     option 1's law, 216 molecules, 12 threads, with the CPU shared with the
     pair-data jobs: **bonds held, 40 au (0.97 fs): 69 ms a step, 100 ps in
     2.0 h; fully free, 20 au (0.48 fs): 75 ms a step, 100 ps in 4.3 h** - far
     short of the "day or more" feared; the held-bond run costs what the rigid
     one does. **Where the time goes:** with the induced dipoles left out a step
     is 24 ms, so **the induced-dipole solve is about two thirds of a step** and
     the pair loops and the integrator one third. Both are candidates for the
     GPU port; the solve, the larger share, first.
     **E8c, inside the induced-dipole solve (2026-10-11), measured with
     timers in `induction::solve`:** for 216 molecules, 8,780 links, 79,000
     dipole-dipole couplings and 369,000 charge-dipole terms, a solve took
     about 27 ms of a 48 ms step: building the screened tensors 7 ms (the
     erf-heavy part), **the conjugate-gradient iterations 17 ms (12 iterations
     of a matrix-vector product, about 1.4 ms each, each spawning its threads
     afresh)**, the forces 3 ms. The other 21 ms is the pair loops, the
     surface and the integrator. The GPU port is therefore planned as: the
     term construction (independent, erf-heavy), the whole CG loop kept on the
     card (the per-iteration cost on the CPU is thread start-up and
     allocation, and on a GPU would be launch latency, so the loop stays
     resident), the forces, and the pair loops, in `f64`, deterministic
     (gather by site, fixed order, no atomics), and checked against
     `induction::solve` to the solve's tolerance.
     **E8c, the GPU induced-dipole solve built and tested (2026-10-11).**
     `phys-gpu`'s `GpuInduction` (`gpu/src/induction.rs`, `induction.wgsl`
     generated from `induction.wgsl.tpl` by `gen_induction.py`) implements the
     core's new `induction::InductionEngine` seam; the reference is kept as
     `induction::solve_reference` and is what `solve` falls back to. **In
     double precision** (WGSL has no `f64` exp; `gexp` is built in the shader):
     on 216 molecules (648 dipole sites, 8,640 links) it agrees with the
     reference to **1.3e-14 in energy, 1.3e-15 in the virial, 1.6e-16 in the
     largest force (against 0.2) and 6.6e-15 in the dipoles**, and two calls give
     the same bits (`gpu/tests/induction.rs`). **Benefit, measured with the card
     otherwise idle:** the solve takes 8.8 ms on the card (9.3 ms with the
     upload and readback) against about 27 ms on the CPU; a flexible-liquid step
     falls from 46.6 ms to 28.4 ms, **100 ps from 2.7 h to 1.6 h**
     (`phys-flexbulk-gpu`, with `--cpu` for the reference). *Sharing the card
     with the MP2 pair work doubles the solve's time*, the two taking turns.
     *The first version was slower than the CPU* (34.6 ms a call): one thread a
     site left the card idle, per-call allocation cost 15 ms, and a
     per-iteration convergence kernel doubled the dispatches; per-site
     workgroups, fused convergence, kept buffers and a cheaper exponential
     (reciprocal tables, exp(-x^2) cut at x^2 = 40) took it to 8.8 ms.
     **What is left in the step:** about 19 ms, the pair loops and the integrator
     on the CPU, which is where the next port goes; on the card the erf-heavy
     terms are 3.2 ms and the twelve CG iterations about 3.5 ms.
     **E8c, option 2's law: the cloud follows the angle (2026-10-11), and a
     test that tested nothing.** *Form (the engine's author's choice inside the
     item; the general form is option 3's, still open):* the core-and-cloud
     model's six numbers - the three clouds' ln widths, the bisector cloud's
     distance, the bisector and oxygen populations - are each **a quadratic in
     the H-O-H angle** about the averaged shape's (`phys::geolaw::GeoCloud`,
     `geo` and `geopoly` lines in a law's text); sites are on the atoms, which at
     a held bond length is exactly where the frame sites put them; the
     repulsion's overlap form keeps the *base* widths and the polarisabilities
     are the atoms', so what is fitted afterwards does not depend on the cloud.
     *Fitting:* `phys-geofit` fits the 18 coefficients to the exact
     electrostatic energies of the bend pairs (each molecule at its own angle,
     half held out, a ridge on slopes and curvatures), the model's dipole held
     to the MP2 dipole at the angles `scripts/e8c-monomer-props.sh` computed
     (`runs/e8c/monomer-bend`); `phys-fit --geo-correct` then takes off every
     pair, slope and turn the part of electrostatics and induction that the
     angles change (the same function, the angle-following cloud less the
     reference one), so the existing fit finds the repulsion and dispersion for
     what is left. *Forces:* the angle enters the energy through the atoms'
     positions, through each charge and width, and through the bisector cloud's
     distance; the parameters' part is `dE/dq` and `dE/dsigma` for every site
     (the pair loop, `SiteSite::site_pair_with`; the induction, by
     Hellmann-Feynman, `induction::charge_gradients`) times the parameters'
     slopes in the angle, acting along `grad theta`. **Checked against the
     energy's gradient** (`tests/flex.rs`, atoms of ten molecules of 27, 1e-8
     of the force) and **the angle's terms change the largest force by 4.4e-2
     against a worst error of 3e-9**, so the test can tell. *Found while
     building it:* `tests/flex.rs`'s original force test used eight molecules
     11 bohr apart with a cut-off of 10.5, so **no two molecules interacted and
     the test checked only each molecule's own surface**; it could not fail on
     the law's forces, the induction or the virtual site. It now has 27
     molecules inside the cut-off (energy -0.049 hartree against 0.000), and
     the older force and energy-conservation checks pass on it too.
     **E8c, the pair loop on the GPU too (2026-10-11).** `GpuPairs`
     (`gpu/src/sitepair.rs`, `sitepair.wgsl`, the core's `liquid::PairEngine`
     seam) does `Flex::forces`' site-site loop in double precision: a thread a
     link for the 25 site-site terms (screened Coulomb with each site's own
     charge and width, overlap repulsion, Born-Mayer, Tang-Toennies dispersion),
     a workgroup a site to gather them in a fixed order, the charge and width
     derivatives the angle-following cloud needs included. With the solve it
     gives, against the CPU's forces on 216 molecules, **relative energy 6e-12
     (2e-12 with the angle-following cloud), virial 2e-13, forces to 5e-15
     against 0.2**, bit-for-bit the same twice (`gpu/tests/induction.rs`).
     **The flexible liquid, 216 molecules, card otherwise idle:** a step
     (0.48 fs, fully flexible) takes **22.3 ms against 46.6 ms for the CPU when it
     had the machine to itself and 273 ms when the CPU jobs were running**;
     100 ps in **1.3 h**, and at the bond-held step (0.97 fs) about 0.65 h.
     On the card the solve is 9.9 ms and the pair loop 8.7 ms of that step,
     so the kernels are now the step; the pair loop in particular is
     latency-bound (a thread a link, read-modify-write of the per-site sums)
     and has room: a thread a (link, site) with the sums gathered would cut it
     several-fold. Not done yet; the liquid is fast enough to proceed.
     **E8c, the monomer-property grid (2026-10-11), the evidence for the
     interpolation scheme.** The MP2 dipole and polarisability tensor of water at
     60 geometries drawn from the flexible pair data (`runs/e8c/monomer/props.txt`,
     bonds 0.86-1.16 A, angle 88-124 degrees, the two bonds independent) and at
     8 angles at the averaged bond length (`monomer-bend`). Least-squares fits
     in the *symmetric* internal coordinates `s = (r1 + r2)/2 - r0`, `u = theta -
     theta0` and the asymmetric one `(r1 - r2)^2`: **dipole** spread 0.0455 au,
     residual rms 0.0031 for a plane in (s, u), **0.0012 with s^2, u^2, su, and
     0.00033 (0.05%) with (r1 - r2)^2 as well**; **mean polarisability** spread
     0.55 bohr^3, residual 0.023 for a plane, 0.0073 with the quadratics, 0.0012
     with the asymmetry. Sensitivities: the dipole falls 0.029 au for 5 degrees
     of opening and rises 0.002 au for 0.01 A of mean bond; the asymmetric
     stretch moves it 0.002 au at (0.1 A)^2; the polarisability rises 1.4% for
     0.01 A of mean bond and 0.5% for 5 degrees. *So the monomer-derived terms
     are smooth and low order: a quadratic in the symmetrised local
     coordinates reproduces them to 0.05-0.2%, and an asymmetric stretch is a
     second-order effect that the (r1 - r2)^2 term carries.* Two findings on the
     way: `phys-polar`'s last step (the fit of atomic polarisabilities by symmetry
     class) does not terminate for a molecule whose two hydrogens differ (40
     minutes at r1 2.01, r2 1.70 bohr) though the tensor is printed before it, so
     the grid cuts it off; and the grid's geometry list, written by Python on
     Windows, ended its lines in CR LF, so the last number of each line of
     `props.txt` carried a stray CR; Python's text mode reads a lone CR as a line
     break, which made 48 of the 60 lines *look* as if they had lost their
     geometry. They had not (the file was whole, `awk` and the Rust readers saw
     60 complete lines, and a rebuild from the logs gave the same values); the
     script now strips the CR and the reader takes only LF as a line end.
     **E8c, decision: the interpolation scheme (the owner, 2026-10-11).** *A
     quadratic in local, atom-based coordinates* - each bond length (symmetrised
     over equivalent bonds, as their mean and the square of their difference),
     each angle at an atom (likewise), and the cross terms - is the form of the
     monomer-derived terms of the geometry-following law, for option 3 and for
     the general method. Option 2's quadratic in the angle is its first case.
     The **cloud refit at an arbitrary geometry starts from the nearest
     already-fitted geometry's cloud and steps outward** (continuation), never
     from the potential fit, whose output is degenerate (see the entry on the
     degenerate start). Settled; this closes the last open decision on option 3's
     law. What remains for option 3 is the work: the data (the flexible and wider
     sets), the fit in the coordinates above, and the all-atom liquid.
     **E8c, option 2's first law collapsed, and why (2026-10-11).** The chain
     (`scripts/e8c-bend-fit.sh`) fitted the cloud's 18 numbers freely to the 83
     exact electrostatic energies (42 of them fitted): train 0.22, **held-out
     0.71 kcal/mol, no better than before the angle was allowed in (0.75)**, and
     the cloud at the reference angle itself moved (bisector population 1.10 ->
     0.61, width 1.80 -> 2.13). The law fitted on it (0.41 / 0.35 kcal/mol on the
     pairs, dispersion C6 O-H 12.2 and H-H 0.83 against option 1's 2.7 and 3.8)
     **collapsed in the liquid**: in the rigid liquid (`phys-bulk`) as well as the
     flexible one, in the settling stage (U/N -91 to -592 kcal/mol, then NaN), and
     the same on the CPU and the GPU, so the code was not the cause. *The fix is
     the plan's own continuation rule:* `phys-geofit --hold-c0` keeps the cloud
     at the reference angle as the already-fitted, already-tried one (option 1's)
     and fits only the slopes and curvatures (12 numbers); the pair fit then starts
     from option 1's law. ES train 0.29, held-out 0.67; the dipole follows MP2's
     to 0.002 au at all eight angles; the pair fit is **0.255 fitted, 0.296 unseen
     kcal/mol** (it was 0.41 / 0.35), C6 O-H 2.6 and H-H 4.7. A 2 ps run of the
     flexible liquid with it: U/N -11.72, mean H-O-H 105.4 degrees, its own energy
     0.647 against a classical gas molecule's 0.638, g(OO) first peak 2.82 at
     2.75 A, first minimum 0.85 at 3.45 A, **4.91 neighbours to the minimum (option
     1: 7.49)**. *Option 1's law in the flexible integrator, bonds held, angle
     free, collapses the angle to 95 degrees* (pressure -3641 bar), which is the
     measured case for the angle-following cloud.
     **A weakness of both laws, found by the scan:** 400,000 random dimers with no
     atom nearer than 0.64 A to another find energies of **-577 kcal/mol (option 1)
     and -649 (option 2)** at O-O 1.59 A: neither law has a repulsive core, the
     pair table's Born-Mayer strengths are zero and the only wall is the clouds'
     overlap. The liquid does not visit those places at 298 K, and a hot or
     compressed one can (this is how the unregularised law fell in). The pair data
     stop at 2.2 A of oxygen separation and do not constrain it. *Proposed, for the
     owner:* a close-contact set of MP2 pairs (the repulsive side, which MP2 does
     well) and atom-pair Born-Mayer terms fitted to it (`phys-fit --bm`), before
     option 3 and before E11 builds on this law.
     **Scheduled (the owner, 2026-10-11): the repulsive checks.** (1) *Data:*
     `phys-pairs-gpu ... --wall LO HI` draws pairs whose nearest atoms are LO to HI
     angstrom apart (1.0 to 2.3), the centres 2.4 to 5.6 bohr apart, each molecule's
     angle from the monomer's surface at the held bond length (so the averaged
     angle and the bend are both covered); 150 MP2 pairs by
     `scripts/e8c-wall-data.sh` into `runs/e8c/wall/`, which waits until no other
     GPU program is running and is resumable. (2) *Fit:* the wall pairs go in the
     pair fit with the atom-pair Born-Mayer terms freed (`phys-fit --bm`); the
     fit's weights are Boltzmann with a floor of 1e-3, so a repulsive pair counts
     at the floor and a misfit of 50 kcal/mol on one costs about 30 times a typical
     0.3 kcal/mol miss, which is what a wall needs. (3) *The check it must pass,
     for option 1's law as well as option 2's:* the random-dimer scan (400,000
     dimers, no atom nearer than 0.64 A) finds no energy below the dimer's
     binding energy; the liquid is stable through the hot, compressed settling
     stage that the unregularised law fell in at; the fits' errors on the ordinary
     pairs do not get worse. (4) *Then* option 2's and option 1's liquids are
     rerun, since a repulsive wall may move their pressures and the tables report
     both. Waits for option 2's 100 ps liquid, which is running.
     **E8c, the two laws with the repulsive wall in the fit, 100 ps each
     (2026-10-12).** Both laws refitted with the close-contact MP2 pairs (option
     2: 150 at 1.0-2.3 A and 100 at 0.6-1.0 A, angles from the surface; option 1:
     150 at 1.0-2.3 A at the averaged shape), the Born-Mayer terms freed, the wall
     weighed by its relative error (`phys-fit --soft-wall 30 --soft-weight`, 0.05
     for option 1 and 0.002 for option 2, the larger one having spoiled the
     ordinary pairs: 0.98 / 1.17 against 0.36 / 0.53 kcal/mol within 3 kcal/mol of
     the lowest). Fit errors near the binding energy: option 2 **0.36 fitted /
     0.53 unseen**, option 1 **0.29 / 0.24** kcal/mol. The wall against MP2, the
     law's error relative to the energy: option 1 9-20% from 1.0 A out; option 2
     14-32%, and 36% / 68% inside 1.0 A, where its mean energy is 204 and 116
     kcal/mol against MP2's 225 and 303 (too soft, but repulsive). **The scan of
     400,000 random dimers still finds holes inside 1.0 A** (option 2: -202 at 0.6-
     0.8 A, -31 at 0.8-1.0 A; option 1: -298 and -89), and none from 1.0 A out:
     the check as written (no bin below ordinary binding) is **met outside 1.0 A
     and not inside it**. Both liquids are stable through the hot settling stage.
     A proper fix would be a short-range core term the law does not have; stated
     here as a limit, not chased.
     | 298 K, 216 molecules, 1 g/cm3, 80 ps sampled | option 1 rigid | option 1, wall in | option 2 flexible angle | option 2, wall in |
     |---|---|---|---|---|
     | U/N (kcal/mol) | -11.13 | -11.18 | -11.95 | -11.34 |
     | heat of vaporisation | 11.72 | 11.77 | 12.54 | 11.90 |
     | pressure (bar) | -1007 | -1872 +- 73 | -2146 | -2868 +- 65 |
     | g(OO) first peak | 2.73 at 2.75 A | 2.83 at 2.85 | 2.93 at 2.75 | 2.84 at 2.85 |
     | g(OO) first minimum | 0.88 at 3.95 A | 0.88 at 4.15 | 0.84 at 3.25 | 0.85 at 4.15 |
     | neighbours to the minimum | 7.49 | 8.99 | 4.08 | 9.02 |
     | tetrahedral q | 0.614 | 0.558 | 0.663 | 0.505 |
     | hydrogen bonds a molecule | 3.56 | 3.43 | 3.78 | 3.38 |
     | mean H-O-H | 104.08 fixed | 104.08 fixed | 105.45 | 105.36 |
     | molecule's own energy | n/a | n/a | 0.639 | 0.663 (gas 0.638) |
     **What it says, honestly:** with the wall in the fit, *both* laws give a
     less structured liquid than either did without it (first minimum out at
     4.15 A with 9 neighbours, q 0.5-0.56 against 0.6-0.66), and a pressure of
     -1.9 and -2.9 kbar: the liquid at 1 g/cm3 wants to contract. The sharper
     structure that option 2's unwalled law gave (3.25 A, 4.08 neighbours) was
     bought largely by the missing wall, and is not to be counted as an
     improvement. The wall and the liquid's well cannot both be fitted by this
     functional form to the accuracy a liquid's pressure needs (the same
     conclusion E8b reached about a pair law good to 0.1-0.3 kcal/mol, here with
     the wall as the new constraint). The angle-following cloud is still what
     gives the right angle (105.4 degrees against option 1's law with a free
     angle, which collapses it to 95), and the flexible liquid costs 80 minutes
     on the GPU. *Not done, for the owner:* what to do about the pressure and the
     structure - a three-body or many-body term, a fit weighted toward the
     liquid's pressure (the slopes did this in E8b), or accepting these as the
     comparison's numbers. The 4-hourly reports ended here.
   - **E8d, where the liquid's pressure comes from: the many-body probe, the
     pressure budget, the cut-off, and Ewald (2026-10-14 to 16; the owner asked
     for a 3-to-10-molecule probe, then the pressure cross-check, then Ewald).**
     *Detail, tables and the run log: `docs/E8D.md`. What follows is what was
     measured and what it supports; the Ewald dynamics of the second law (the
     no-wall one) were still running when this was written and their numbers are
     in `docs/E8D.md`.* The E8c question
     was whether a many-body term, a pressure-weighted fit, or acceptance was the
     way out of the -1.9 / -2.9 kbar pressure. None of the three was the finding.
     - **The many-body probe.** Clusters of the N nearest molecules cut from the
       298 K liquid, Hartree-Fock pairs and triples (`phys-cluster-gpu --manybody
       --method hf`; a direct 4-molecule field alone was 2348 s and spilled to
       disk, so the three-body expansion was the route), ten centres to 6
       molecules and one to 10, against the law's induction on the same triples
       (`phys-manybody`). Three-body energy, kcal/mol: n = 3 -0.12 +- 0.08, 4
       -0.13 +- 0.06, 5 -0.09 +- 0.13, 6 -0.35 +- 0.18 (ten centres); the one
       centre taken to 10 goes -0.16, +0.19, +0.33, +1.11 at 7, 8, 9, 10. A
       few per cent of the pair sum, no steady trend. Over 300 triples the law's
       induction tracks the reference (correlation 0.75, slope 0.64: it is
       about 1.5 times too strong per triple) and triples whose closest O-O
       is over 3.06 A carry nothing (means -0.002 and +0.003 kcal/mol); a
       three-body exchange form (a product of pair overlaps) fitted to them has
       R^2 0.01-0.05 and the attractive sign. No repulsive
       core is in the data. The direct three-body virial (finite difference of
       the HF triples under scaling of the centres, one 5-molecule cluster):
       -144 bar, the law's induction on the same triples +819 bar.
     - **The pressure is a small residual of terms of order 10^4 bar.**
       `phys-virial` (pair virial term by term, plus the many-body induction by
       finite difference of the dipole solve) reproduces the E8c run: -1766 bar
       for its last frame against -1872 +- 73, and U/N -11.09 against -11.18. For
       the wall-fit law: kinetic +1375, repulsion +118,233, electrostatics
       -64,994, dispersion -27,595, pair induction -14,847, **many-body induction
       beyond the pairs -13,939** bar. Each 5% of polarisability is about 1,100
       bar (alpha x 0.95 -706, x 0.90 +431, x 0.80 +2,937 on that frame), and the
       law's own molecular polarisability is right to 1.4% (10.05 against MP2's
       9.908 bohr^3). The three-body triples prefer alpha x 0.70, the pressure
       x 0.92, the pair data have no preference (held-out 0.164-0.166 at every
       scale, the repulsion absorbs it). Non-additive induction is -2.43
       kcal/mol a molecule in the liquid, 22% of U/N, and about zero in a
       10-molecule cluster: a compact cluster cannot sample it.
     - **Why the wall data moved the pressure.** The repulsion of these laws is
       entirely the Gaussian cloud overlap, its widths fixed by the electrostatic
       clouds (every Born-Mayer amplitude is 1e-300 in the file). One shape cannot
       serve the wall (0.6-2.3 A) and the contact shell (2.8-3.1 A); the wall fit
       costs the first shell 0.27 kcal/mol/bohr of slope, about 2,300 bar by E8b's
       arithmetic, the size of the -1007 -> -1872 move. `phys-fit --bm` (already
       there, off in E8c) gives the repulsion a second shape: held-out error
       0.166-0.170 (E8c 0.304), the first-shell slope error cut to a third
       (-0.32 to -0.11) and the inner one from -0.99 to +0.10, a
       dispersion of C6 48-51 hartree bohr^6 with nothing pinned (E6 derived 52.3),
       and **no holes in 400,000 random dimers** (lowest energy at 0.6-0.8 A +33
       to +35 kcal/mol, against -298; the deepest dimer -4.65 to -4.72 at 2.92 A).
       That meets E8c's "holes inside 1.0 A" limit. Its truncated liquid is more
       collapsed, -2,500 to -3,100 bar, so it is a hole fix and not a pressure fix.
     - **The cut-off.** `phys-bulk` truncates every pair term at 16 bohr with a
       switch on the centres and has no long-range sum (its own header says so;
       the E8b list named it and noted it unmeasured). On one configuration with
       the law fixed the pressure, with the dispersion tail (-214 bar, from the
       law's C6 and the switch), reads -1,980 (16 bohr), +499 (17.5), +778 (20),
       +460 (24), -1,167 (28), -424 (32; the configuration repeated 2x2x2): it
       oscillates by 1-2 kbar and is still doing so at 32. A second law and
       configuration does the same (-2,583 at 16, then +1,419, +634, -722, -57).
       But truncated *dynamics* is self-consistent at each cut-off: at 17.5 bohr
       the E8c law re-equilibrates to -1,667 +- 67 bar and the same 9.0
       neighbours as at 16.
     - **Ewald** (`src/ewald.rs`, `induction::solve_ewald`, `liquid::EwaldLaw`,
       `PHYS_EWALD=<s' bohr>` in `phys-bulk`, `phys-ewald`, `tests/ewald.rs`).
       Every charge and dipole is a Gaussian of width w and any two interact
       through derivatives of erf(r/s)/r, s^2 = w_a^2 + w_b^2, so one common
       s' >= s for all pairs splits each into [kernel(s) - kernel(s')] in real
       space (the engine's own tensors, differenced) and kernel(s') in reciprocal
       space for point multipoles; self terms and same-molecule terms are taken off,
       the virial is the derivative of E_rec under rigid scaling. Checked: the
       energy per molecule is -10.5170 (s' 3.4), -10.5170 (3.8), -10.5175 (4.2)
       kcal/mol; forces and torques equal finite differences of the re-minimised
       energy to ~1e-8; the virial equals -dU/d ln(lambda) to 0.0 bar. On the
       final frames of the truncated runs the Ewald pressure is +170 bar (E8c
       wall-fit law, truncated -1,782) and +510 (no-wall law, truncated -2,481);
       U/N is 0.6 kcal/mol less bound. **Ewald dynamics**, E8c wall-fit law, 216
       molecules, 1 g/cm3, 298 K, s' 4.2, 30 ps (24 sampled): **pressure -701
       bar, -916 with the dispersion tail** (truncated -1,872 +- 73; the 5-block
       standard error printed is 20 bar but successive samples scatter by about
       1,000 bar, so take +- 200), U/N -10.43 (truncated -11.18), heat of
       vaporisation 11.0 (11.8), g(OO) first peak 2.68 at 2.85 A (2.83), first
       minimum 0.86 at 4.15 A (0.88 at 4.15), **9.07 neighbours inside it
       (8.99)**, tetrahedral q 0.541 (0.558; 0.547 with a 17.5-bohr cut-off),
       hydrogen bonds 3.45 a molecule (3.43; 3.50). **So the truncation cost
       the pressure about 1.2 kbar and the binding energy 0.75 kcal/mol a
       molecule, and cost the structure nothing: the 9-neighbour, q 0.54
       liquid is the law's, not the cut-off's** - which is what the pressure
       budget and the literature's collapse of pair-based ab initio water say.
       What is left, -0.7 to -0.9 kbar, is within the sensitivity found above (an
       8% polarisability). The no-wall law under Ewald: -21 +- 98 bar (-138 with
       the tail; truncated -1,007), U/N -10.30 (-11.13), 8.12 neighbours inside the
       minimum (7.49), q 0.60, 3.57 hydrogen bonds: the pressure goes to zero and
       the structure does not become water's. **Out of sample** (83 MP2 radial
       slopes on pairs drawn from the liquid, in no fit): the 3.8-4.7 A shell is
       right for every law (the +0.04 suspected from 11 in-sample pairs was
       noise); the wall-fit law's contact shell (2.8-3.1 A) is off by -0.335
       kcal/mol/bohr and the Born-Mayer laws' is +0.05 to +0.08; all four laws
       are too attractive by 0.07-0.22 at 3.1-3.8 A, about -1.3 kbar by the
       virial arithmetic, and a refit with half the liquid slopes does not remove
       it from the withheld half.
     - **The owner's simpler method: ball-and-stick molecules, atom-atom forces
       by brute force** (`phys-sticks`, `runs/e8d/sticks/`; docs/E8D.md section 8).
       Springs from the Hessian of the engine's monomer surface (it reproduces the
       engine's harmonic frequencies, 1626, 3847, 3973 cm^-1), every intermolecular
       atom pair summed, charges by Ewald, Langevin dynamics, about 16 ms a step
       for 64 molecules (roughly 7 times cheaper a picosecond than the rigid liquid
       with induction, though the flexible hydrogens need a step half as long).
       The atom-atom law is point charges, an exponential repulsion and a damped
       C6 per atom-pair type, fitted to the engine's 410 MP2 pair energies, with
       no clouds, no extra site and no induction. Where it falls short, so far: the
       pair error is 0.72-0.74 kcal/mol held out against 0.24-0.30 for the cloud +
       induction law; with the dispersion free the fit takes the molecule-to-
       molecule C6 to about 160 hartree bohr^6 (about 50 physical) and one atom-pair
       C6 negative, so dispersion is standing in for what pair additivity and point
       charges cannot do; a 64-molecule 3 ps test collapses to 12.8 neighbours
       inside the first minimum with P about -2.8 kbar. The 216-molecule 20 ps
       runs, 20 ps: dispersion held at the engine's derived C6 gives +379 +- 147 bar
       (+143 with the tail) with 12.0 neighbours, q 0.48, 2.7 hydrogen bonds and a
       heat of vaporisation of 7.4 (measured 10.5); the free-C6 gas-charge fit
       gives -4,777 bar (-5,495), 12.2 neighbours, q 0.50, 9.9 (10.2 with the
       tail). A near-zero pressure is not evidence that the liquid is water. The
       fitted-charge variant was still running when this was written.
     - **Looking for a better law (the owner: "the best solution, even a novel
       one"), and what it showed.** Tried against the engine's own reference
       before any liquid was run, mostly negative: widening the induced dipoles
       (with the site polarisabilities refitted to the same MP2 tensor, so the
       gas-phase value is kept) makes the 300 Hartree-Fock triples fit worse,
       0.115 -> 0.134 -> 0.161 -> 0.281 kcal/mol at width scale 1.0, 1.2, 1.4,
       1.6; holding the Born-Mayer exponent at the density tail's 2 sqrt(2 IP),
       about 2 per bohr (`phys-fit --bm-exponent`), costs pair accuracy and leaves
       the shell error; zero-charge lone-pair repulsion sites are driven to zero
       strength by the fit; a population-weighted fit leaves the 3.1-3.4 A energy
       bias at -0.2 kcal/mol. The 3.1-3.8 A error all laws share is on bent H..O
       contacts (95-125 degrees) and is a repulsion the isotropic form lacks
       (`phys-slopeparts`). **What worked**: the no-wall law has the best Ewald
       liquid and holes inside 1 A (-577 kcal/mol at 0.6-0.8 A); a steep Born-Mayer
       core on O-H alone (exponent 7, amplitude fitted to what the law leaves on the
       wall pairs, the rest held; `runs/e8d/core/make_core.py`) removes every hole
       (+33.5, +20.6, +10.2, +2.6 kcal/mol at 0.6-1.4 A; deepest dimer -4.63 at
       2.92 A) and leaves the liquid range unchanged. Its Ewald liquid: -88 +- 97
       bar (-204 with the tail), U/N -10.21, heat of vaporisation 10.8, g(OO) first
       peak 2.57 at 2.85 A (measured 2.57-2.75 at 2.80), 7.56 neighbours inside
       3.95 A, q 0.57, 3.61 hydrogen bonds: the best combination so far, still with
       no first-shell gap. The Ewald force evaluation was also made 1.6 times
       cheaper on a quiet machine (117 -> 72 ms: analytic reciprocal virial,
       coincident charges merged), with identical results.
     - **The hole-free law's density scan under Ewald** (0.95 / 1.0 / 1.05 g/cm3,
       30 ps each): pressure (with the tail) -1,151 / -204 / +1,172 bar; neighbours
       inside the first g(OO) minimum 4.65 (minimum at 3.45 A) / 7.56 (3.95 A) / 8.70
       (4.05 A); q 0.634 / 0.572 / 0.566; hydrogen bonds 3.50 / 3.61 / 3.58; heat of
       vaporisation 10.7 / 10.8 / 10.9 (measured 10.5). **Equilibrium density 1.003
       to 1.007 g/cm3 (measured 0.997) and kappa_T 4.3e-5 per bar (measured 4.5e-5):
       the law's bulk thermodynamics are right.** Its structure is the same at fixed density from
       either start: a hysteresis test (0.95 compressed to 1.0, and 1.0 expanded to
       0.95, 30 ps each) gives g(OO) agreeing to about 0.03 at every radius, so
       there is no second structure, and the earlier 4.65 against 7.56 "neighbours
       inside the first minimum" was an artefact of locating a very shallow minimum
       (g about 0.9-1.0, measured about 0.8). At fixed radius the first shell is
       close to measured (4.5 inside 3.3 A at 1.0 against about 4.2); what the law
       lacks is the gap after it (g(3.4) 0.98 against 0.8) and the second shell
       (g(4.4) 0.98 against 1.1). The pressure is history-dependent only through
       sampling noise: -171 +- 75 from the open start, -928 +- 115 from the dense
       one, energies within 0.06-0.09 kcal/mol.
     - **A longer run of the hole-free law at 1.0 g/cm3** (60 ps, 48 ps sampled):
       -72 +- 89 bar (-189 with the tail), U/N -10.23, heat of vaporisation 10.82,
       g(OO) first peak 2.55 at 2.85 A. The pressure's instantaneous scatter is
       about +-600 bar, so doubling the length left the error where it was (97 to
       89): the pressure is consistent with zero to 2 sigma, not pinned down.
     - **A direction-dependent repulsion was tested before being built, and the
       data does not support it** (the owner's idea: an antenna-style strength map
       on the repulsion; tests allowed, a law needs the owner's say). On 47
       liquid-sampled pairs (O-O 2.7-4.3 A) the hole-free law's energy error is
       0.18 kcal/mol rms against 2.12 of pair energy, and correlates 0.00 with the
       O-H..O angle and 0.02 with the side the hydrogen approaches (`aniso_test.py`).
       The slope error that drives the shells, over 32 pairs at 3.0-3.9 A, is
       +0.17 (bent, 90-115 deg, n 7), +0.11 (115-135, n 10) and +0.12 (135-180,
       n 15) kcal/mol per bohr with spreads of 0.13-0.17: a nearly constant radial
       offset, not an angular pattern (correlation with angle -0.20). Nothing was
       fitted or added. What is left as candidates for the missing shell gap:
       induction strength, liquid effects beyond three bodies, and nuclear quantum
       effects (being investigated).
     - **A second molecule: methane.** The same recipe - the dispersion derived
       from the engine's electrons (`phys-c6`: C-C 20.17, C-H 7.85, H-H 3.12,
       molecule-molecule 132.9 hartree bohr^6, measured ~130), a site-site law fitted
       to 80 MP2 pair energies (held-out 0.057 kcal/mol), 216 molecules at 111 K and
       0.4226 g/cm3: heat of vaporisation 2.01 (2.13 with the tail) against 1.96
       measured, g(C-C) first peak 2.59 at 4.05 A (measured ~2.5 at ~4.1), 12.4
       neighbours inside the first minimum (measured ~12), pressure -222 bar (-357
       with the tail), i.e. the liquid wants to be about 9% denser. With the
       dispersion left to the fit it came out a quarter of the physical value and the
       liquid 14% under-bound with a pressure near zero for the wrong reason. The
       recipe holds where the many-body physics is small; water, where it is not,
       is the case it does not.
     - **Open, the owner's.** (1) What puts nine neighbours inside 4.15 A
       when water has four to five: not the truncation (above) and not a
       three-body repulsion (no such term is in the Hartree-Fock triples); the
       pair law's contact and mid-range force and the induction's strength at
       contacts are what the budget says it is sensitive to, and the
       reference (MP2 in a basis 5% short in the dimer) may itself sit denser than
       water; (2) the polarisability / induction at liquid contacts (the triples
       say weaker, the pressure a little weaker, exchange-induction quenching is
       the physics a point-dipole model lacks) - a law-level addition the plan
       does not name; (3) the Born-Mayer second repulsion shape as the E8c refit
       (closes the holes; its Ewald liquid is untried); (4) a long-range sum and
       the dispersion tail (-117 to -214 bar) as part of every liquid run, now
       that they exist; (5) a second molecule, since only water has pair data.
       Not measured: Ewald dynamics for more than one law, runs longer than 30
       ps, the effect of the tin-foil boundary, any molecule but water.
   - **E8e, liquid solutions: the water-law checklist and the plan for a
     general solution (the owner, 2026-10-18; a plan, nothing in it run).**
     *The owner asked for: the literature's list of what sets inter- and
     intramolecular forces in a liquid recorded as a checklist for the water
     law; `PLAY.md` reviewed; a general solution for liquid solutions designed;
     the phase diagram of each solution derived from that law; and tests against
     water, methane, ammonia, alcohol and a 1 % (by mass) sodium chloride
     solution. Recorded in full in `docs/SOLUTIONS.md` so that a power or session
     loss costs nothing; this entry is the summary and the stage list.*
     - **The checklist** (SOLUTIONS.md §2): 38 rows over intermolecular forces
       (repulsion and its anisotropy, permanent electrostatics and penetration,
       long-range sums, induction and its damping, quenching and non-additivity,
       charge transfer, dispersion C6, C8, tail and many-body, hydrogen-bond
       cooperativity, higher-body terms), intramolecular (stretch, bend,
       anharmonicity, geometry change in the liquid, dipole enhancement), condensed
       phase (state point, sampling, nuclear quantum effects, screening, finite
       size, dynamics) and method (reference basis and MP2, fit weighting,
       conditioning, wall holes, simulator, like-for-like heat of vaporisation).
       Each row says what the law has now, its status (derived, fitted to the
       engine's own energies, partial, absent, unmeasured), the evidence already in
       E8b-E8d, and what would settle it. **Rows 7/10, 18, 23, 29, 12, 28 and 11 are
       the ones the project's own evidence ranks first.** No row adds a term to the
       law; that is `PHYSICS.md`-weight and the owner's.
     - **The general solution** (§4): a solution is the same law with every term a
       function of two sites' derived records and no mixing rule typed in. Each
       species supplies a monomer record derived once (geometry, cloud, polarisability,
       dispersion blocks, energy surface); cross electrostatics, induction and
       dispersion follow from the two records; the repulsion strengths are the one
       fitted place, from the engine's MP2 energies of unlike pairs. **Transferability
       is measured, not assumed:** the law formed from the pure components, with no
       unlike data, is run against 40 MP2 pairs of each unlike combination, and three
       outcomes (within 1.5x, 1.5-4x, worse) are defined before the result is known;
       the third goes to the owner before anything is fitted. Ions are the same record
       with a net charge and a grown diffuse basis, with their data from MP2 ion-water
       pairs, trimers and shells.
     - **The phase diagram** (§5): pure liquid-vapour by `phys-coexist` (with a
       slab-appropriate Ewald boundary and an inhomogeneous dispersion tail),
       solid-liquid and sublimation by crystal free energies on E11's order, and
       solutions by chemical potentials (thermodynamic integration, the vapour by
       second virial coefficients) so that composition does not drift as it does in a
       mixed slab, with Gibbs-Duhem, the pure limit and one direct mixed-slab
       composition as the checks on the machinery; miscibility from the Gibbs energy
       of mixing; the freezing curve from the solvent's activity against the ice's
       chemical potential.
     - **The saline case** (§5.6): 1 % by mass is one NaCl to 321.2 waters, so the
       smallest exact box is 321 H2O + Na+ + Cl- (1.0006 %), and the pair is
       dominated by finite size in it (ion separation about 19 A against a 22 A box),
       so the run is 321/642/1284 waters with 1/2/4 pairs, extrapolated. The solvent's
       chemical potential moves only about 0.003 kcal/mol, below what sampling
       resolves, so the solute's excess chemical potential is integrated and the
       solvent's activity follows by Gibbs-Duhem; boiling elevation (about 0.16 K) and
       freezing depression (about 0.6 K) come from that, structure, density and the
       apparent molar volume are sampled directly, and each result is quoted with its
       resolution.
     - **Stages** (§7): S0 close the cheap checklist rows (mean dipole, dielectric
       constant, quadrupole, polarisability anisotropy); S1 the four boiling points of
       E8 by coexistence, which have not been run with the working law; S2 cross terms
       and the transferability test; S3 chemical potentials checked against
       coexistence; S4 binary liquid-vapour and liquid-liquid (water + methanol,
       ammonia, methane); S5 ions; S6 the 1 % saline solution; S7 solid phases and the
       full diagram on E11's order; S9 hydrates and clathrates after S7; S8 ratio buckets and the stored rule with a quick
       derivation in front of the thorough one.
     - **Decided (the owner, 2026-10-18): the alcohol is methanol first, ethanol
       after**, ethanol tested at the azeotrope and at two other ratios (the author's
       choice, the owner's to overrule: mole fraction of ethanol 0.10 and 0.50).
     - **Decided (the owner, 2026-10-18): the binaries in scope are the three water
       binaries (methanol, ammonia, methane), plus water + ethanol and the saline
       solution.** Methanol + methane and ammonia + methane are to be tested in due
       course.
     - **Decided (the owner, 2026-10-18): the solid phases stay last (S7), and how a
       derived diagram interacts with the rest of the engine waits until E11.**
     - **Decided (the owner, 2026-10-18): hydrates and clathrates (methane clathrate,
       the ammonia hydrates, hydrohalite) are included, as S9, after S7.**
     - **Decided (the owner, 2026-10-18): ice's proton disorder is sampled** (several
       arrangements obeying the ice rules, their spread part of the melting point's error).
     - **Decided (the owner, 2026-10-18): if the transferability test fails, one
       candidate term at a time may be tried, each reported, none adopted without the
       owner's say-so,** the candidates drawn first from the checklist's absent rows.
     - **Decided (the owner, 2026-10-18): tolerance.** Convergence by the plan's rule
       (enough when tightening no longer moves the diagram beyond sampling error);
       accuracy against experiment reported as a table with no pass/fail bound until
       the first results exist, then fixed by the owner.
     - **Decided (the owner, 2026-10-18): pressure.** First derivation at 1 atm, then
       extended to the pressures a stage needs, each shortcut carrying its range.
     - **Decided (the owner, 2026-10-18): quantum nuclei.** Classical and labelled
       first, then a zero-point correction from the engine's own frequencies. The
       path-integral check runs on pure water, methane and ammonia, water + methanol and
       water + methane (saline if affordable). Torsions (methanol, ethanol) are treated as
       hindered rotors from the isolated molecule's torsional levels, not harmonically;
       water + methanol is the only check on that.
     - **Decided (the owner, 2026-10-18): the Ewald reciprocal sum is ported to the
       GPU now, in double precision, checked against the CPU path; and a standing rule:
       always check whether a process would be faster on the GPU.** All ten decisions in
       `docs/SOLUTIONS.md` §8 are now taken.
     - **No earlier law is trusted (the owner, 2026-10-18).** The methane law and the
       earlier water laws are not inputs to this item; each substance's law is rebuilt
       under the E8 conditions in S1, the cross terms in S2. An old law may stand in only
       where the number measured does not depend on its values (a timing), and says so.
     - **Ewald reciprocal sums on the GPU, built (2026-10-18)**, in double precision, agreeing with
       the CPU to 3e-15 relative: a step of 216 molecules went from 99-108 ms to 86-88 ms, not the
       estimated 50, because a card given a sub-millisecond kernel every few milliseconds stays at
       540 of 2145 MHz. The gain is whole-step residency (the real-space solve and pair loop on the
       card too, about 20 ms by the flexible ports), which awaits the owner's decision.
       `docs/SOLUTIONS.md` 9.2.
     - **The whole Ewald step on the GPU, built and kept (2026-10-18; the owner: port anything to the GPU
       to see if it is faster, and keep it if it is):** the induced-dipole solve with the reciprocal
       response in its conjugate-gradient loop, the reciprocal forces, and the rigid liquid's pair
       loop. Forces, torques, virial and energy equal the CPU's at every printed digit on a
       216-molecule snapshot; a force evaluation went from 99-108 ms to 31 ms (3.2x).
       `docs/SOLUTIONS.md` 9.2a.
     - **Keep the CPU and GPU busy (the owner, 2026-10-18):** independent work (basis growth for
       ammonia, methanol, ethanol and methane is running; pair and cluster calculations as their
       prerequisites are met) is started early. `docs/SOLUTIONS.md` 9.3 lists what waits on what.
     - **An extension (the owner, 2026-10-19): calcium carbonate in water**, as S10, after the 1 % saline
       solution and outside S0-S6: polyatomic and multiply charged ions. First test: whether an isolated
       carbonate dianion is stable enough to be a reference at all. Flexible and non-planar polyatomic ions are to
       be considered as well as rigid ones; rigid first as a baseline (S10a), then flexible (S10b), the owner's
       order, 2026-10-19. `docs/SOLUTIONS.md` section 8, item 11.
     - **Cost, estimated and so flagged** (§9): about 40 hours a nanosecond of the
       rigid Ewald liquid on the present code, so thermodynamic integration is weeks
       until the reciprocal sum is on the card.
   - **E8z, remove what was not chosen.** *Planned by the owner, to be done
     once the method above is validated and the owner confirms it; nothing is
     removed before that.* Every method the engine carries and the decision
     does not use is a thing to keep tested for no result. The candidates are:
     the swappable exchange partners (`Functional::PbeXLdaC`,
     `RevPbeXLdaC`, `Rpw86XLdaC`) and the exchange swap in `pairs.rs`; the
     vdW-DF non-local correlation (`electrons/vdw.rs`, its kernel table,
     `NonlocalSpec`, the fifth gradient part) and the fine-grid energy; the
     single-precision GPU row engine and its binaries (`gpu/`, which exists
     for that sum); the DFT pair data, pair-fit law and DFT trimer files, with
     `phys-pairs`, `phys-fit`'s DFT inputs and `phys-cluster`'s DFT fields; and
     whatever of the E6 partition of the kernel is no longer wanted. What
     stays is Kohn-Sham PBE (what E1-E5 derive their shapes, dipoles and
     polarities with), the density-fitting table and its spill, the queue and
     the cluster-run machinery (nothing in them is DFT), the liquid
     simulator, `phys-bulk`'s g(r), and the recheck tool. Before anything is
     deleted the lessons go into `docs/PHYSICS.md` (or here) so they outlive
     the code, and what has to be recorded is at least:
     - PBE exchange with vdW-DF non-local correlation counts dispersion
       twice: the dimer 12% over, the liquid 4 kcal/mol a molecule over and
       too dense, 8 neighbours inside 3.5 A; revPBE the other way, under in
       the dimer by 16%, with a spurious peak in g(OO).
     - A heat of vaporisation of a rigid classical liquid is not comparable
       with the measured one without the intermolecular zero-point energy
       (about 2.8 kcal/mol in ice); agreement with 10.5 is not evidence.
     - The mean error of a pair fit over a random draw of pairs hides the
       error on the close pairs a liquid is made of (0.3 against 0.6, and
       -0.7 on the nearest contacts).
     - Three-body terms of compact triples are small and uncertain
       (+0.14 +- 0.12 kcal/mol, PBE exchange); the cooperativity that matters
       is in larger clusters.
     - A fitted law's molecular dipole (1.6-1.75 D) is not constrained by
       its pair fit, and a pair-additive law builds a dense simple liquid.
     - A long-lived process leaks (about 25 MB a pair, cause not found), the
       GPU's single precision was good enough for the data (repeats agree to
       the printed digits), the table spill is bit-identical, and a queue
       with leases loses nothing to a machine that vanishes.
     - Counterpoise-corrected interaction energies converge from below, so a
       basis shortfall always looks like under-binding.
   - **E9, into the registry.** At intern, memoised by the arrangement's
     fingerprint so a test suite or a world pays once per substance, persisted.
   - **E10, heavy elements.** Beyond about Z = 36 a scalar-relativistic
     treatment is needed for the answer to be right. **Decided by the owner, 30 December 2026, and built, switched off until the
     functional is changed** (below). *Checks begun, 2026-12-29, at the owner's
     word* (copper and tin are wanted for Phase 12): relativity in single atoms on
     branch `claude/heavy-relativity`, heavy atoms and metals through the solver on
     `claude/heavy-solver`; their reports will be in `runs/e8f/heavy/`. *Measured the same day
     (`relativity.md`):* the free atoms the engine derived were wrong for iron, nickel, silver and tin before any
     relativity, and are mended; relativity matters from iron on and not from Z = 36 (iron's ionisation energy
     1.5%, copper's 3%, silver's 8%; 0.2 kcal/mol of a bond at oxygen; 0.003 to 0.006 between two waters). Four treatments with nothing fitted were held against the
     Dirac equation: the exact two-component operator decoupled in each free atom is within 0.002 mHa of it, the
     others within 0.4 to 0.6. **Put to the owner:** that one, for every element; when to switch it
     on, since it changes every stored answer (water's binding by 0.23 kcal/mol); no relativistic exchange; a nucleus of its measured size.
     *And a metal through the solver (`solver.md`, 30 December):* levels filled in part and waves of any length
     (`Settings::smearing`, `Settings::waves`, both off by default; not on the card). Copper with PBE and no relativity
     has a lattice constant of 3.670 A and a bulk modulus of 126.5 GPa, where an all-electron calculation published without
     relativity has 3.663 and 127 (read through search excerpts only); that paper's relativity takes off 0.040 A and adds
     15 GPa. Copper wants a finer grid than water. A solve of 32 atoms of the liquid is reckoned at about an hour on the
     owner's PC, so a liquid metal needs a derived law and not dynamics from the solver. **Put to the owner:** relativity in
     this solver first, then small cells (4 to 16 atoms) of copper and tin to derive that law from; not done: magnetic
     metals (iron, nickel), and a curve for tin or bronze.
     *Decided and built (30 December, `relativity.md` section 8):* the owner took the exact two-component operator without
     spin, for every element, with a nucleus of its measured size and no relativistic exchange. It is in every solver, with forces, isolated and in a box
     (`src/electrons/dressed.rs`), and **off** (`dressed::BY_DEFAULT`); off, every answer checked is the same to the bit. On, copper goes from 3.670 A and
     126.5 GPa to 3.631 A and 140.9 GPa: a change of -0.039 A and +14.4 GPa where the published one is -0.040 and +15. Water's binding
     changes by 0.25 kcal/mol and two waters' by about 0.01. A copper solve takes about a tenth longer, eight waters about half as long again. Not done: spin-orbit coupling, and
     any metal but copper. *Wanted of it as well (the owner, 30 December): how each metal conducts heat, item 12 below.* When the functional is changed it is switched on and everything stored is made again.
   - **E12, magnetic metals: iron.** *The owner, 2026-12-30: "Add the magnetic
     metals solver for iron to phase 6."* (Numbered after E11 and put here, for it
     goes on from E10's solver.) *Why:* iron's electrons do not pair off: about two
     an atom more point one way than the other, and that is part of what holds its
     crystal open, decides which crystal it is, and scatters its electrons. The
     solver for metals (`Settings::smearing`) has both spins alike, so iron asked
     of it comes out as another metal. The free atom is solved with its spins
     apart already (E1).
     *What it takes* (`runs/e8f/heavy/solver.md`, section 8): two densities, up and
     down, with one Fermi level over both, through every part of `smeared.rs`, the
     forces and the grids of waves with it; the functional told the two apart, which
     for a metal is PBE by E11's decision; relativity on, which iron needs; and a
     start with the spins set one way, the other way about in turn, and not at all,
     the lowest kept, since a solve started unmagnetised may stay so.
     *What to hold it against:* copper and every closed molecule the same to the
     bit with the two spins alike; one iron atom in a large box against E1's; and
     then the body-centred crystal's moment, lattice constant and bulk modulus
     against published PBE ones, with it lower than the same crystal unmagnetised
     and than the close-packed one.
     *What stands on it:* iron's melting and boiling points and its strength (E11),
     its conduction of heat (item 12), its second crystal and the rest of Phase
     12's list of iron, nickel after it, and a planet's core. *Order:* after the
     small cells of copper and tin, which do not need it and which Phase 12 works
     first. *Not in it:* spins that lean at an angle to each other, and spin-orbit
     coupling. Whether hot iron, whose spins are in disorder above some 1,040 K and
     are still there, can be had from cells with the spins up and down at random is
     to be measured when it is reached.
   - **E14, how strongly molecules hold each other is worked out, and no functional
     is chosen for it.** *The owner, 2026-12-31: "go ahead through those 3 steps, and
     use methanol for the new substance. The definition of 'cheating' you gave is
     accurate too. And within 3K across the different compounds is a good target."*
     *Why:* two functionals that boil water alike (392 and 393 K, measured 373)
     freeze it 120 K apart, and choosing the one that lands right is being told the
     answer. The report is `runs/e8f/hogg/blind-match.md`: a trial that chose blind
     foretold 395 K for water and 251 for ammonia (measured 373 and 240), and found
     that all seven functionals make a molecule too cheap to stretch, by the same
     amount, which comparing them can never show.
     *What it is:* a functional only moves the molecules; the hold is put on the
     finished boxes in four parts by methods with no constant fitted: the molecule
     itself, two at a time, what many do together, and the dispersion of three.
     *Not allowed, and settled:* a measured property of anything, or a constant
     fitted to molecules, used to choose, weigh or tune; constants of exact theory
     are allowed (the report's section 1).
     *The three stages:* water and ammonia, no longer blind; ice, and ammonia's
     crystal; then **methanol, blind**: its rule, settings and answer are pushed
     before anybody opens a table. *Done when:* the compounds boil within 3 K, with
     the error stated beforehand holding the truth. One degree stays the aim. What
     comes after, a tenfold speed-up first of all, is decided on how methanol comes
     out. *Not in it:* metals, which have no molecules to take apart (E11, E12).
     *Stage 1, counted 1 January 2027:* water 358.8 +- 16.7 K and ammonia 235.4 +-
     18.8 (measured 373.1, 239.8), by a rule mended after its first count was seen to
     be too high: the truth is in the stated error, and 3 K is not reached. *Next, the
     owner's word the same day* ("Yes, coordinate with December, but the orbital sim is
     the most importantly one at the moment"): some 100 hours more of four processors
     with the programs there are, near pairs and threes with every orbital, more
     functions (to some 11 and 14 K), **after what the young star's disc needs**, and from the 6th.
     *Written up and not decided:* an exact solver past CCSD(T)
     (`runs/e8f/hogg/exact-solver.md`), and the electrons' crease in the functions
     (`crease.md` beside it).
   - **E13, which crystal a substance takes, found and not given.** *The owner,
     2026-12-31: "We should try to figure out the crystals structure ourselves."*
     (Numbered after E12 and put before E11, which stands on it.) *Why:* a crystal's
     free energy is derived (`src/learned/crystal.rs`, `freezing.rs`), but the
     crystal it is derived for is typed in (`runs/substances/water/crystals`), and
     so is in how many ways its molecules can lie in it (`WAYS`, 1.5 for ice). That
     is being told, and it cannot be done for the other molecules.
     *What it is to give,* from what a substance is made of and nothing else: the
     crystals that hold and lie lowest at a temperature and pressure, how many
     molecules repeat and how they lie, and the count of ways; one method for atoms
     (copper, tin), molecules and later oxides, the settings the same for all. Which
     of them is met at each temperature and pressure is then the free energy's to
     say, and what comes out is locked as E11 has it.
     *What it meets:* a box here has three square corners (`Arrangement::sides`),
     and many crystals have slanted ones; and a network taught on the liquid alone
     was 1.6 kcal/mol wrong on ice, so what is found has to be asked of the
     electrons and taught, and looked for again.
     *What to hold it against, after it has chosen:* copper, tin's white and grey,
     ice and ammonia, whose crystals are known; it must be shown to find them from
     random starts, more than once. *Who:* Bell, Plumb and Pebble settle it among
     themselves, by the owner's word. *Until it is there* the crystals given by hand
     stand in, said to be so.
   - **E11, condensed matter that is not molecular: oxide melts, metals, and
     the melting and boiling points a planet needs.** *Put on the plan by the
     owner, 2026-10-11: a final goal of the project is simulating a planet from
     its formation to a more present state, which needs the melting and boiling
     points (and what the liquids and solids are like around them) of every
     planetary component, at the pressures it meets.* **Where the method stands:**
     E8-E8c build the molecular liquid - a law derived from MP2 pair energies of
     identical, weakly bound molecules, induction on top, a flexible molecule on
     its own energy surface, all on the GPU - and it cannot be applied as it is to
     what a planet is mostly made of. *Lava* (molten silicate) has no molecules:
     a network of Si-O-Si bonds that break and re-form, with charges that depend
     on how many neighbours an atom has. *Molten iron-nickel (steel)* is metallic:
     its cohesion is many-body (an atom's binding depends on the density its
     neighbours make), which no pair law represents, MP2 is unreliable for metals,
     and the engine's electronic structure has isolated clusters and no periodic
     or k-point calculation. *The ices and volatiles* (water, ammonia, methane,
     carbon dioxide) are molecular, and E8-E8c apply to them, but a melting point
     is not a liquid property: it needs the solid, its structure and a
     solid-liquid coexistence or free-energy calculation, which E8 (liquid-vapour
     coexistence) does not do. **What carries over:** the architecture (derive
     the interaction from the electrons once, store it, evaluate it fast), the
     GPU pair loop and induction solve, the geometry-following parameters and the
     decision above (monomer-derived terms as quadratics in local atom-based
     coordinates). **What is needed, by class, as a sketch and not a decision:**
     (a) *oxide and silicate melts and salts* are the nearest: a polarisable-ion
     model has charges, smeared induced dipoles, overlap repulsion and damped
     dispersion - what is built - with ion sizes and charges that depend on the
     local environment (the angle-following cloud generalised from one molecule's
     angle to an atom's neighbours), an all-atom liquid with no fixed molecules
     (option 3's integrator, with the molecule's own surface replaced by
     environment-dependent terms), and a reference from Kohn-Sham PBE on clusters;
     (b) *metals and alloys* need an embedding energy of the local electron
     density, derived from periodic DFT, which is a new component (k points in
     `electrons/`); (c) *melting points* need the crystal and a coexistence or
     free-energy method for every class; (d) *pressure*: a planet's interior is
     tens to hundreds of gigapascals, where phases and coordination change, so
     the laws are fitted over a pressure range and not at one. **Measured today,
     against this:** melting point is `0.6 T_b` (item 3 below; the ratio runs 0.45
     to 0.81), a metal's cohesive energy is 2.3x low (item 8; iron's expansion is
     3x off), and the boiling points are right to 25% (item 9). **Decided (the owner,
     2026-10-11), the choices inside it the engine's author's:**
     *Pressure range:* **not fixed in advance - the simulation determines it.**
     Every stored shortcut carries the pressure and temperature range it was
     derived over, a node that leaves it is told so (the mechanism an equation of
     state already has: it says it is outside its validity, in `Stats`), the
     shortcut is used flagged as extrapolated meanwhile, and the derivation is
     extended over the range the world reached, queued like the other long
     computations, and stored. *Order (the author's, the owner not minding):*
     (1) the molecular ices and liquids first, since only the solid and a
     coexistence method are new for them; (2) oxide and silicate melts and salts;
     (3) metals and alloys, last because they need the new component. *Reference
     method for metals (the author's):* **periodic Kohn-Sham with PBE**, the
     functional the engine already derives with (no new functional), with
     Fermi-Dirac smearing, first as gamma-point supercells and then with k-point
     sampling, built into `electrons/`; the metal's many-body law (an embedded-atom
     form, the embedding energy a function of the local density, with an angular
     term if the data ask for one) is **fitted by force matching to snapshots** of
     the crystal and the liquid at the supercell's DFT forces. PBE's known errors
     for metals (cohesive energies and lattice constants a few per cent) are
     measured against the elements' known values and PBEsol held as the
     alternative if they matter; the Earth's core is an iron-nickel alloy with a
     light element (sulphur, oxygen, silicon), so alloys are part of the target. **Copper and tin
     are on the list too** (*the owner, 2026-12-29*), and bronze, the two together:
     Phase 12 works them before iron. Wanted of them: melting and boiling points,
     strength, and what tin does to both in copper. Neither is in the engine yet. The heaviest
     atom a basis has been grown for is chlorine (17 electrons); copper has 29 and tin 50, whose
     inner ones are fast enough for relativity to count, which `electrons/` does not have.
     **The plan for copper, tin and bronze is agreed to** (*the owner, 2026-12-31:
     "Metal plans are ok, as long as 1. Follows the axioms, 2. Once the temperature
     parameters are defined, they are locked in, so experiments are repeatable"*).
     The plan is `runs/e8f/heavy/plan.md`, with its seven recommendations. *What
     the first asks of them, as read by the orchestrator:* the settings and the
     rules are the same for every metal, set by the engine's own convergence;
     **the crystal is found** (E13), and until it can be, one list is tried for
     every element and not a metal's own handed to it, the lowest free energy
     choosing; **no measured value chooses
     anything**, so PBE is not changed for tin because tin melts wrong, only by a
     rule that never saw the answer; what tin does to strength is worked out from
     elasticity with no number fitted; spin-orbit coupling is a rule for every atom
     and not for tin; and measured values are for the report alone. *What the
     second asks:* a substance's stored rules (still functions of temperature,
     pressure and share) are derived once, written with the settings, seeds, version
     of the code and range they came from, and from then on read and never derived
     again in place. A better derivation, or a wider range, is a new version beside
     the old; a world says which version it runs on and keeps it, **until an admin
     moves it to a newer one by hand** (*the owner, 2026-12-31: "I should be able to
     admin override the parameters if new better ones become available, but we
     should refrain from doing that too often, to not hamper the societal
     development of npcs in the simulation"*). So nothing moves a world by itself;
     a move is one event at one moment of the world's time, written down as what an
     admin authors is (`Interaction::Author`, the one audited way a value is set by
     hand), and a run repeated with the same moves at the same moments comes out the
     same. It says beforehand what would change and by how much, since what the
     people of a world have learned (at what heat bronze pours) is true only of the
     version they learned it in. *Built the same day, for what "repeatable" asks of
     the engine itself:* an experiment (`World::experiment`; "Yes, add the
     experiment mode"), which does the same work each frame on any machine. *To be settled when it is built:* what becomes of
     the energy in a substance whose rule changes under it, which has to stay in the
     books.
     **A metal's own resistance is derived and no share of its stiffness** (*the
     owner, 2026-12-31: "the strength should be axiom derived, whereas that 1/100th
     is an approximation that needs to be overridden"*). `Material::yield_stress`
     says `G/100` for every metal. The engine's own slip box, one half of the
     crystal slid over the other, says it for each, and takes the place of the
     share as each metal's box is solved: copper and bronze first, iron with E12.
     What still stands on `G/100` till then is an approximation to be got rid of,
     and not a law. How many slip lines hammering has made is Phase 12's.
     **Where two grains meet is part of the metals' strength** (*the owner to Bell,
     2026-12-31: "For metals, a simple repeating box may be insufficient. We may
     need to figure out how the forces work where two grains meet, so we may need a
     few different options in the repeating boxes, to simulate a seam", and of the
     boxes then laid out: "Add those to the metal strength step"*): pure copper,
     pure tin, copper with tin in it, a seam of copper and copper, and the same seam
     with tin in it, the grains' angles drawn and not picked. After the crystals are
     found (E13). It bears on strength, and in part on conduction; not on melting or
     boiling.
     **And the crystals copper and tin make together are in** (*the owner to Bell,
     2026-12-31: "Make sure the mixed ones are on the list, along with those brittle
     crystals too, as that affects the final values for solid bronze"*), in place of
     the plan's fifth recommendation, which left them out: found by the search at
     each simple proportion, how much of each there is, their strength, and their
     seams with copper's crystal. One is said to repeat only after some 400 atoms,
     which random starts will not find; if what is tried first fails the owner is
     asked.
     *What is stored:* **the melting and boiling points as formulas per compound,
     which the world uses without ever running the molecular simulation** - the
     'derive once, store the shortcut' axiom, at intern and memoised by the
     arrangement's fingerprint as E9 has it. A stored rule stays a function of its
     conditions: `T_melt(P)` and `T_boil(P)` are built from the quantities the
     simulation measures - the heats of fusion and vaporisation and the volume
     changes - and integrated by the Clapeyron relation, so the two curves are
     consistent with the liquid's, the solid's and the vapour's equations of state
     and not fitted separately; a mixture's depression and elevation follow from
     the pure compounds' rules. The simulation is what *makes* the shortcut, once
     per compound and pressure range, and is never in the frame loop. 
     **Sublimation and its reverse (the owner, 2026-10-11), designed in from
     the start, for substances like dry ice.** A compound's stored rule is its
     whole *phase diagram* and not two curves: the **melting curve**, the
     **vaporisation (boiling) curve** ending at the critical point, and the
     **sublimation curve** below the **triple point**, where the melting and
     vaporisation curves meet and the solid goes straight to vapour. Deposition
     (frost, snow from vapour) is the same curve crossed the other way, so one
     rule serves both. Nothing in it is typed in: the triple point is where the
     derived melting and vaporisation curves intersect; the sublimation curve is
     integrated from it by the Clapeyron relation with the heat of sublimation as
     the heat of fusion plus the heat of vaporisation (Hess), so the three curves
     are consistent where they meet; and at a given temperature and pressure the
     stable phase is read off the three. What the simulation measures is the
     solid's free energy, which gives its vapour pressure against the vapour's
     (the lattice energy plus thermal and zero-point corrections is the heat of
     sublimation), so nothing beyond the melting calculation's crystal is new.
     The world tracks what it holds (`Phase`) and the *rate* at which a solid and
     its vapour exchange mass at a surface - the transition's kinetics, which the
     rule does not give - is a separate law, wanted for dry ice in a warm room and
     for frost, and is flagged here and not yet designed. **The check, not an
     input:** carbon dioxide's known triple point (216.6 K, 5.18 bar) and its
     sublimation at 194.7 K under one atmosphere, and the same for nitrogen on
     Pluto, ammonia and water ice at low pressure, are what the derived curves
     are compared to once they exist.

   *Prerequisites found on the way:* `chem::geometry::embed` does not close
   rings (benzene's atoms 1 and 2, bonded, sit 5.1 A apart, which is likely
   item 6's 0.52 D for benzene) and its bonds are short (water's O-H 0.86 A
   against 0.96), and every derivation above is evaluated on its conformers.
3. **Melting point is `0.6 T_b`.** Water melts at 229 K (real 273), so a lake
   freezes 44 K too cold. The ratio really runs 0.45 to 0.81.
4. **Ice and liquid water share one density law.** Extrapolated, ice comes
   out about 1030 kg/m^3 where it is 917 and floats; a molecular solid's
   packing and the jump at melting are not modelled.
5. **A dissolved solute carries no volume.** `Eos::of_mixture` skips
   `Phase::Dissolved`, so brine rests at pure water's density — seawater
   about 3% light. Read from the code, not yet measured.
6. **The derived dipole is poor**: acetonitrile 0.46 D (real 3.9), ethylene
   glycol 0.00 (2.3), benzene 0.52 (0). Per-bond ionicity takes no account of
   bond order, and the conformer is not symmetric where it should be.
7. **Water expands about half as fast as an ordinary liquid** (its network
   collapses as it warms); derived, it loses 8% of its density from 293 to
   373 K where it really loses 4%, and the maximum at 277 K is absent.
8. **A crystal's expansion inherits the stiffness's error**: iron 1.1e-4 /K
   against 3.5e-5, calcite 3.8e-5 against 1.4e-5, because a metal's cohesive
   energy is 2.3x low (`substances::iron`). Quartz is right.
9. **Three tests fail and each wants the owner's decision.**
   `chem.rs boiling_points_are_right_to_about_a_quarter` — methane +25.07%
   against a 25% bound. `fragments.rs a_branch_lands_on_the_next_tree`,
   Phase 1's done-when — falling limbs now load the struck tree to 0.72 of
   failure and break nothing, because wood is derived 27% stiffer (packing
   0.37 -> 0.42 against cellulose; real wood about 0.40).
   `lake.rs rain_on_a_basin_stands_as_a_lake` — over a year with no light the
   ground patch radiates to 2.7 K while still booking its pore water as
   liquid; priced at that temperature the pores hold all of it and the lake
   spreads to every column. Bisected over the ten temperature-aware sites:
   only `standing_water`'s pricing of the liquid does it. The question is a
   heat source for the scenario or phases that follow temperature.
   *The owner, 2026-10-11: leave all three until the liquid changes under way
   (E8c and what follows it) have landed, which will update the boiling points;
   they were failing before E8c began, are not caused by it, and are not to be
   touched or loosened meanwhile.*
10. **An optics law** — with the program, in Phase 7.
11. **What it takes to warm a thing comes from what it is made of.** *The owner,
   2026-12-30: "Put the heat capacity fix on the plan."* Everything is warmed
   as a gas of single atoms is, `1.5 k_B` a particle of its *composition*,
   whether it is one or not: `Matter::heat_capacity` and `thermal_energy`, both
   `add_heat`s, `state::temperature_of`, the sampler's equipartition,
   `solvers::hydro`'s heating and cooling, and `transport.rs`. Found by the
   planet-formation experiment (`docs/experiments/planet-collapse.md` on
   `claude/planet-collapse-experiment`): a body of silica whose composition is
   the primordial gas's wants some 10,000 J/kg/K, by arithmetic, where
   `Material::specific_heat` has 1245 for the same silica, so a blow warms it
   about eight times too little.

   *What is wanted:* a thing's heat capacity by its **mixture and the phase of
   each pool in it**, one law read by every place above, energy conserved
   through it and a save and a coarsen leaving the temperature where it was. A
   gas keeps its own law; a solid has `3 k_B` an atom, which is derived and is
   already `Material`'s; what has no mixture stays as it is.

   *All of it at once, or not at all:* a body warmed by one law and read by
   another has a temperature and an energy that part company. They already do in
   one place (`BACKLOG.md`, "A body leaves the sampler with a temperature and
   an energy that disagree"), where the narrow repair moved the reference
   world's root energy sixteenfold and failed five tests; that entry is taken
   up with this item.

   *The owner's to decide when it is begun,* because no law here answers it:
   - **Which is the authority, the temperature or the energy,** where the two
     disagree. A `PHYSICS.md` decision, open since Phase 4. At Stellar and
     Galactic a temperature is a spread of speeds, and this law is not for it.
   - **A cold solid.** `3 k_B` is what a warm one comes to: silica really has
     about 740 J/kg/K at 300 K, and ice half of what the law says. Debye's law
     follows from the stiffness, the density and the spacing of the atoms, all
     of which `Material` has; whether it goes in with this or after.
   - **A melt,** for which nothing is derived; `3 k_B` is the usual stand-in. The
     liquids Phase 6 runs have theirs from the runs (`learned::boiling`).
   - **Melting and boiling under way.** The heat they take is Richard's rule and
     Trouton's, and Richard's is used two ways: a mole of *formula units* in
     `chem::react`, a mole of *atoms* in `material.rs`, three times as much
     for silica. One of them is to stand.
12. **A blow heats where it lands.** *The owner, 2026-12-30: "Yes, put the impact
   heating on the plan", having asked whether only the colliding surface heats,
   and whether a thing should be subdivided until its heat is even again.*
   After item 11, which it needs: a hot spot is a temperature, and the
   temperature a blow gives is wrong until then.

   *What is there.* `neighbourhood::contact` finds how much of a blow became
   heat, and shares it between the two **by heat capacity over the whole of
   each**; `apply_contact` hands a child its share as one sum. A struck rock
   warms a little all through and never has a hot spot. Parcels of one node
   that run into each other do heat where they meet (`solvers::hydro`).
   Conduction is there, for whatever is resolved (`src/transport.rs`, since
   Phase 5; D3 above and the text of that phase were written before it).

   *What is wanted:*
   - **The heat at the contact, as deep as the blow puts it.** A slow blow is
     over before heat has gone anywhere, and warms a skin. One near the speed of
     sound in the material or above it drives a shock, which heats as it goes,
     and most of the way through where two planets meet.
   - **Only what is near the contact subdivided,** and only where the heat is
     enough to tell from none.
   - **Simplified again when a rule can say what is left, not when the heat is
     even.** Evening out takes a time that goes as the square of the size:
     minutes for a centimetre of rock, some 30,000 years for a kilometre, longer
     than the universe has had for a planet. What is kept is a function (how hot,
     how deep, since when) that conduction and radiation run down, and the
     region is drawn again from it, hot face and all: D19's rule for a break,
     and `erode.rs`'s for a mark, which is gone when it could not be observed.
   - Energy conserved through all of it, and a save and a coarsen leaving the
     pattern where it was. What melts at the contact is item 11's phase change.

   *Phase 12 stands on it:* a blade is hot at one end and quenched from the
   outside in.

   *What to hold it against:* `examples/planet_hit.rs` on
   `claude/planet-disc-experiment`, two rocks as particles, where heat comes up
   where the shock and the shearing are. Measured there (`planet-disc.md`, "How
   deep a hit's heat goes", 5577e463), equal rocks of silica head on, the depth
   holding half and nine tenths of the heat in radii of the rock: 0.30 and 0.65
   at 1 km/s, 0.44 and 1.00 at 3, 0.65 and 1.22 at 6, 0.72 and 1.36 at 12, with
   1 m and 50 km alike. So a hit well under the speed of sound (8.3 km/s) already
   heats deep, by crushing and shearing and not by a shock, and the depth goes
   by the speed over that of sound. Below some 0.3 km/s the depth is that run's
   own coarseness and an upper bound. (*Wanted, the owner, 2026-12-31: to be looked into.* Run again the same day to the end of the hit, which a slow one reaches only after some radii over its speed: half and nine tenths of the heat within 0.2 to 0.3 and 0.8 to 0.9 radii at 0.1 km/s, 0.36 and 0.93 at 0.3, 0.4 and 1.0 at 1, 0.5 and 1.1 at 3. **These take the place of the slow rows above.** They hardly move with fineness or damping. How much of the motion is lost was mostly the arithmetic's damping, 0.5 to 0.8 of it. *With the damping let go but in a shock, and pores that take work to close* (agreed to by the owner; `crushed-rock.md`, `planet_hit`), it is less: 0.2 to 0.5 at 0.3 to 3 km/s, a range and not a figure, for it still falls as the bits get finer. The damping is held to two slabs that meet, whose heat behind the shock is known by hand (Rankine and Hugoniot): at 12 km/s 0.96 of what must be gained, 1.02 of the heat. The first build of it gave 0.73 of the heat there and was caught by that. Two numbers in the damping are chosen, by the slabs alone. The pores hardly counted in one hit, and that is to be judged again.) Of two unequal rocks, 1 to 4 in radius, the
   small one took 24% of the heat with 1/65 of the mass, so sharing it by heat
   capacity is wrong too. (Two faults in those runs' gravity were mended
   later; it was off in these, and the four at 1 m run again came out the same.) A thing to check a law with, not to fit one to.

   *Decided by the owner, 2026-12-30:*
   - **The law is derived from first principles,** by the axioms: no depth, share
     or coefficient fitted to a run or taken from a table, the experiment's own
     included. What there is to derive it from: mass, momentum and energy across
     a shock, with the material's own equation of state and the heat pressure
     that follows from its stiffness; the work of crushing and shearing what the
     blow loads past its strength (`Material::strength_of`); and conduction
     afterwards. The friction of 0.192 and the viscosities the experiment runs
     with are not derived, and do not come with its figures.
   - **What is left is kept in the program of the thing's node,** and not the
     heat alone. *The owner: "The engine needs to be able to record things like
     the distribution of heat, merged rocks, etc, so that when the node is
     coarsened the detail is not lost."* So a thing's generated program
     (`recipe::Recipe`, with `Morphology::field` and `events` beside it; not a
     variant of `morph::Program`, which D11 closed) says how it is put together
     **and what has happened to it**, and a node with no program is given one by
     the first event that leaves something to say. Today a rock has none: a blow's
     heat is one number, and two rocks that `Tree::merge` made one are pinned, so
     nothing is lost and nothing is ever released either, every body of both
     held and saved for good. Wanted of it: two rocks joined come
     back as the two of them with the face between; heat, melt and crushing come
     back where they were; what decays runs down by its own physics and is
     dropped when nothing could observe it; the size stays small whatever has
     happened, many small events becoming one description as footprints do
     (D19, section 5); and it is saved.
   - **How a metal conducts heat is worked out in this phase,** with this item.
     `transport.rs` prices a metal as an insulator, and is low by an order. What
     it lacks is what its electrons carry: the levels about the Fermi energy and
     how the atoms' vibrations scatter them, which the solver for metals is there
     to ask (E10: levels filled in part, waves of any length), and from which
     the electrical resistivity follows as well, stated today and then derived.
     An alloy's atoms out of place scatter too, which is most of it for bronze.
     *It waits on E10's small cells for copper and tin; iron waits on a solver
     that holds a magnetic metal,* which is E12.
13. **A solid under a long load gives way slowly.** *The owner, 2026-12-30, asked by
   the planet-formation session whether a law for how rock creeps goes on the plan
   before the story planet: "That should be part of the logic that goes in the
   description for the node".* So it is no solver of its own and no case for
   planets and moons: it is a rule in the thing's generated program, beside what a
   blow leaves (item 12).

   *What is there:* nothing. `Material` breaks a solid or holds it for ever.

   *What is wanted:* how fast a solid gives by its temperature, its pressure, how
   hard it is pressed and for how long, as a function kept and never an outcome, so
   that a node asked after an age answers with how far it has crept, and one
   squeezed again and again with how much of each squeeze it lost as heat (a moon's
   slow tides ask for that, over hours to weeks). Derived, as every law here: from
   what it takes an atom to leave its place and to move on, which the electrons
   say. The energy lost is found again as heat.

   *What stands on it:* moons that tides warm, a planet that rounds itself and
   turns over within, ice that flows. Hot metal under a hammer gives way by the same
   means and much faster, which is on Phase 12's list.

   *The owner's to decide when it is begun:* which way of giving is derived first,
   atoms wandering through and round the grains, or planes slipping; and whether the
   grain's size, on which the first hangs strongly, is what the thing froze with
   (`recipe::Granular` has it from the cooling) or grows with time as well.

14. **Bodies round one that outweighs them go by the orbit solver.** *The owner,
   2026-12-31: "Once pebbles orbital solver is feature complete, we can switch
   over to it."* `src/solvers/orbits.rs` is built and tested and not chosen by
   anything. *What it lacks of what the step in its place has:* the first
   relativistic corrections, and that a pull is late by the time light takes. When
   it has both, the engine chooses it for such nodes, with the whole suite run on
   the change. *Found on the way, 2026-12-31, and mended with it at the owner's
   word:* the step in its place has its relativity wrong. A part of a pull's
   lateness is kept that general relativity has not, and gives Mercury 9.1e-5 of
   its orbit's energy every turn; and the correction that turns an orbit has its
   sign the wrong way about and wants a term (14 arc seconds a century for 43). That step is
   mended (Mercury 42.98 of 42.98), and what this is held to is the textbook and
   Mercury. And a planet
   whose star has more to do than a frame holds is carried for the whole frame and
   pulled for the part that was solved, and leaves its orbit: it must not.

15. **A disc of rocks is a node of smaller nodes, each looked at when something in
   it is due.** *The owner, 2026-12-31: "The disc should be made of sub nodes, and
   processed optimally through that. We should be able to calculate within the node
   the next expected internal reaction, and when it gets close enough to another
   node to affect each other. We already have code to handle objects leaving a
   node, so that should help too".* *Why:* the discs of the planet runs are one
   list of rocks. In 102 s of computing 100 rocks went 8,227 years, 300 went 202 and
   1,000 went 4. Not on hits, as was first thought: with none worked out 300 rocks
   go no faster, for the zones in which a close pair takes small steps are so wide at
   a step of four days that they chain, and all of them go at the quickest pair's.
   *What it is:* each node says when the next thing in it is due (two of its rocks
   near enough to matter) and when it will itself be near enough to another node
   for either to feel it; until then it is carried in closed form, and nothing is
   spent on it. The rule is Phase 5's, that what is stable is clocked slowly and an
   event wakes what it concerns (`World::at_rest`, `wake_around`), with the time of
   the event foretold; a rock that leaves its node is a crossing (D16), and nodes
   split and merge as they do now.
   *What it has to get right:* the foretelling holds only while the orbits do, and
   the slow pull of everything else bends them, so it carries how long it is good
   for and is made again; what a node does to a far one is its mass as a whole; and
   rocks at different distances from their star go round at different speeds, so a
   clump of them is drawn out along its orbit within some turns: which rocks belong
   together (a clump, or a band round the star) is to be measured and not assumed.
   *What to hold it against:* the same disc done rock by rock, in how many bodies
   are left, their masses and orbits and the energy's drift, over several draws,
   since no two runs of a disc agree rock by rock; and the years a second at 100,
   300 and 1,000 rocks.
   *Measured first* (the planet session, the same day, 2.5 Earths between 0.7 and
   1.0 AU): **a foretold meeting stays true for about a year**, for rocks so heavy
   bend each other's orbits by a pair's own hold within one to three; so what is
   due is foretold anew every long step, and lighter rocks should hold longer. And
   **who belongs together is a band round the star** past some years, nine tenths of
   the pairs that met having begun within 6 to 10 holds of each other in distance
   and anywhere in angle; within a year it is neighbours. *The order from that:* the
   solver picks its long step by what it costs (five times faster at 300 already);
   each close pair at its own pace; bands as nodes; and a close group as a node for
   as long as it is one.
   *As it is to be built* (2026-12-31, the planet session's design): each rock has a
   clock of its own, a power of two of the disc's shortest step, by its own years a
   turn, and two of different clocks pull at the quicker one's moments. Reckoned for
   1,000 rocks: nothing gained between 0.7 and 1.0 AU, 2 to 3 times from 0.3 to 3, 8
   to 24 from 0.3 to 30. *The tree of it* (the owner, the same day: "Everything is a
   node, based on the axioms I believe, so the big rocks must be in a sub node under
   the solar system one correct?" and "would it not be better to have the sub nodes as
   sectors of the ring, that are moving similarly"):
   - **The solar system is a node, and what it holds are nodes:** the star, each world,
     each rock large enough to matter to its neighbours, followed by itself, and the
     parts of the disc. The star is one of them and not what holds the others.
   - **What is a place in the world is a node, and is saved as one** (*the owner to
     Pebble, the same day: "Make sure those regions are synonymous with nodes. They
     need to use the same object structure, for the eventual back end databases"*): one
     record for all, and nothing beside the tree with a store of its own. A ring's or a
     sector's gas and dust are part of its node's record, as a sea and an air are.
   - **However small it is, it can go round something** (*the owner, the same: "Please ensure
     that small objects can be allowed to orbit, as things like cubesats are quite
     small"*). A node that holds a heavy thing and a light one is never measured smaller
     than what is in it, or the light one is dropped from its orbit, as a rock of 20 m was.
   - **The disc's parts are sectors of rings.** A sector goes round with its ring, so
     what it holds moves alike and it is about as long as it is wide: a ball round it
     is mostly full, where one round a ring is hollow, and what the engine asks of
     every node by its ball it can ask of it. It holds its gas (item 20) and the dust
     and small stones too many to follow. Rings turn at their own speeds, the inner
     faster, so sectors slide past the next ring's, at a rate known beforehand; a
     sector as wide as a tenth of its distance would else be drawn out by its own
     length within a turn or so.
   - **As fine as it need be:** where nothing sets one part of a ring apart from the
     rest one description serves all of it, and a ring is cut into sectors where
     something does, a world going through it or a clump gathering, as a planet's
     ground is cut where somebody stands.
   A large rock is not put in a sector: on a stretched orbit it would change sectors
   many times a turn, for nothing; it asks the one it is passing through for its drag.

16. **Each rock of a disc is made of what condensed where it formed.** *The owner to
   the planet session, 2026-12-31: "can they have different compositions, like a
   real stellar disc? The earth is not 100% silica after all"; put on the plan at
   the owner's word the same day.* *What it is:* a rock carries its mixture (D17),
   and a merger adds them. What it begins with follows from how hot the disc was at
   its distance, by what is solid there, and not from a list of what rocks are like.
   The solver for hits takes a material for each of its pieces, so that iron sinks
   through melted rock by its own weight and a core forms with no rule for one.
   *What it needs:* iron (E12); a magnesium silicate, which the engine has not (it
   has iron, silica, calcium carbonate, water and cellulose), with its melting and
   boiling (E11's oxides); and when each substance goes from vapour to solid at a
   disc's thin pressures, which is E11's sublimation curve. *Order:* before the
   planet run that is meant to be kept.

17. **Ores.** *The owner to the planet session, 2026-12-31: "Also need to figure out
   things like ore veins etc, during the planets formation"; put on the plan with
   item 16.* Most of an ore is made after its planet: melt that sets one mineral
   at a time as it cools, and hot water through cracks that takes metal up in one
   place and drops it in another. *What it is:* the planet keeps how much of each
   element it has and where (core, mantle, crust), which item 16 gives it; those two
   laws move them; and what is left is in the node's description (item 12), so that
   a vein is there when somebody digs and is the same vein each time. *What is
   there:* what dissolves in what (`chem`), conduction, and breaking. *What is
   not:* flow through cracks, and settling out of a melt. No table of where ores
   are found. *Order:* after items 11 to 13. Phase 12's smiths need copper, tin and
   iron to be somewhere.

18. **The light that reaches a thing: its star's, by the distance and through the
   air.** *The owner, 2026-12-31: "remove the sunlight cap, as it should be based on
   the star and the distance, plus atmospheric scattering".*
   *Done the same day:* no cap. There was one at the Earth's 1,400 W/m^2, so nothing
   nearer its star than the Earth was any warmer. A bare rock now comes to 502 K at
   0.31 AU, 447 at 0.39, 327 at 0.72, 278 at 1 and 122 at 5.2, as `T sqrt(R / 2d)` has
   it to a tenth of a kelvin (`tests/light.rs`); and the heat balance ends a frame at
   the temperature it radiates at, for in strong light it overshot thirtyfold.
   *Done the same day too* (`World::starlight`, `src/air.rs`, `tests/light.rs`): **the star's
   light on a planet's ground.** A node was lit by its parent, so a patch of ground had
   its planet's own glow and not the star. Every star further up counts now, by how
   high it stands over the ground: that is day and night, and the seasons (at 50
   degrees north 17 hours of light in summer and 7 in winter).
   **What the air takes from it.** Each gas scatters as Rayleigh's law has it, from
   the polarisability of its molecules, which the electrons say (`electrons::hf`'s
   finite fields; derived once for each gas and stored), by how many of them stand
   over the ground (`World::atmosphere_of`) and the star's own spectrum; what is
   scattered goes half back out and half on down, as light from the whole sky. No
   constant fitted. Nitrogen, hydrogen, water, ammonia, carbon dioxide and methane are
   there; oxygen is not, whose electrons are not all paired, and is counted as not
   known. A sky's colour comes out of the same numbers for Phase 7.
   *Not in it, and part of the optics law (Phase 7):* what a gas takes up, which is
   what keeps the Earth some 30 K warmer than its light alone would; clouds and
   dust; and what the ground sends back.

19. **The reference world is a solar system the engine made.** *The owner,
   2026-12-31: "We can use a mercury and earth standin for checks, but the simulated
   reference world must be a fully generated solar system, from initial stellar
   conditions. I can accept starting post star formation, just to speed things along,
   and ensure a world actually forms though in the goldilocks zone of the star. It
   doesn't have to be exactly our sun, but it does need to be a stable star."*
   *So:* a stated Earth or Mercury stays what a test is held against, and is never the
   world that is lived in. That one begins with a young star that has formed and the
   disc round it, of what condensed at each distance (item 16), and everything after
   is worked out: who meets, what sticks, what melts and sinks, what is left.
   *The star* holds itself up and burns steadily for as long as a world needs,
   billions of years, by the engine's own burning and not by being told; which rules
   out the heaviest.
   *A world where water can lie:* made sure of by **running discs until one has it, and
   never by helping one along**. Discs differ by their draw and by how heavy they are;
   the first that ends with a world whose own light, air and weight let water lie on
   its ground is kept, with its seed, and how many were tried is said. A disc is
   dropped early when it can no longer have one.
   *What it stands on:* items 14 to 17 (orbits, the disc's nodes, what rocks are made
   of, ores), item 12's law of hits, iron (E12), a magnesium silicate and the
   sublimation curves (E11), and what an air takes up of light, which is the optics
   law's and in Phase 7: without it a world like the Earth comes out some 30 K too
   cold, frozen where it should not be. Once kept it is locked, as E11 has it, and
   lived in from there. The rehearsals of the planet session are practice.
   *What it costs today* (the planet session, the same day): a disc of 100 rocks
   between 0.7 and 1.0 AU goes 0.2 to 0.6 million years an hour, and rocky worlds are
   put at 30 to 100 million, so days to weeks for one; a whole system has more
   bodies, a shorter innermost orbit and far more years to go at its edge. So item 15
   comes first, each band going at a step of its own; and running disc after disc
   waits for it.
   *With its gas from the start* (*the owner, 2026-12-31: "Simulate the gas from the
   start. It's a lot of work now, but then we won't have planets popping in adjusting
   things later"*): item 20. So what is stated is the star, how much gas goes round
   it, how far out and of what, with its dust still mixed in it; and no rock.

20. **The gas of a young star's disc.** *The owner, 2026-12-31, as in item 19.* What
   the engine has not, in the order it is wanted; each is a law, and one with a choice
   in it comes to the owner before it is built:
   - **The gas itself:** bands round the star, nodes like any others (item 15's), each
     with how much it holds, how warm the star's light and its own rubbing make it,
     and how thick it lies by its weight against its warmth (as `World::atmosphere_of`
     does it for a planet).
   - **How it drifts in and spreads,** which goes by how it is stirred. The number
     others put there is fitted (Shakura and Sunyaev's alpha); that is not allowed
     here, so what stirs it is to be found: *the hardest of these, and the owner's.*
   - **What condenses where,** as it cools: E11's sublimation curves at thin pressures,
     and item 16.
   - **Dust to rocks:** grains that stick, grow, drift in through the gas by its drag,
     and gather where they outweigh it, till they hold themselves together.
   - **Drag on rocks, and the pull of the waves they raise** in the gas, which moves
     whole worlds inward or out.
   - **Gas gathering on a core** as fast as it can cool: giants. It asks what gas takes
     up of light, the optics law, which is in Phase 7 and is wanted here.
   - **Its end:** what the star takes and what its light drives off.
   *What a region says of its gas and dust is a function over it, and not one number*
   (*the owner to Pebble, 2026-12-31: "could it be stored as a continuous function of
   density across the regions volume? Should be more accurate than just a simple count,
   and local relative velocity could be stored that way too"*): a level and its slopes
   outward and round for the density of the gas and of each size of grain, and for how each
   goes against a round orbit, the whole kept exactly and none below nothing. Up and
   down follows from settling. One speed at a place is right for grains the gas holds;
   where streams cross, things are followed as bodies.
   *Decided* (*the owner, 2026-12-31, on `docs/GAS.md`*):
   - **The magnetism is derived too** ("Yes to the magnetism"), after the plain gas
     works: the field that threads the disc is stated at the start as the gas's mass
     is, and what it does follows. No number for the stirring is stated.
   - **Drag on rocks larger than some 10 cm** goes by the measured number, 0.44, "for now,
     until we replace it". The engine's own flow past a ball is to replace it.
   - **How warm the gas is** goes by a grain's own shadow, a stand-in for the optics
     law, which is to replace it.
   - **Neither of those two may stand in the final planet**: "note that as a limit before
     we can publish the final planet". Both are replaced, and the world made again
     with what replaces them, before the last video goes out. What is run till then
     says on it that they are in it.
   *Held against:* closed forms where there are any (a layer's thickness, a grain's
   drift, a ring that spreads), and then real young discs: how long their gas lasts and
   how it thins with distance. *Order:* after items 14 and 15, whose nodes it lives in.
   *Until then* the disc runs of rocks alone are practice.

21. **One law for a gas, at every size.** *The owner, 2026-12-31: "These gas rules
   should be fairly universal, so I'm not sure why it works in one frame of reference
   and not another."* It did not: the engine chooses what it works out by how large a
   region is (`solvers::for_tier`). Up to 10 km gas has its pressure and not its own
   weight; from there to a planet's orbit it had its weight and no pressure, though
   `PHYSICS.md`'s table says both; and a gas cut into pieces gave them all its heat as
   motion, which was then all that held it up. *Measured:* a ball of gas of 1e27 kg and
   2e8 m that should stand still was 3.2 times its size in eight of its own times as
   64 pieces and 5.9 times as 512.
   *To be:* what presses is decided by what a thing is, heat and room, and not by the
   size of the node it is in; the pieces keep their heat as heat; weight and pressure are stepped
   together. *Held against:* a ball that should stand still stands, pressure that pushes
   out no more than it is given, one gas in a small node and a large one answering alike.
   *Order:* now, by December; giants (item 20) stand on it.
   *Done the same day* (`solvers::gas`, `Matter::is_pressing_gas`, `sampler::parcels_press`,
   `tests/gas.rs`): the ball stands, 0.66 to 0.97 of its size over the run with its energy
   kept to some 0.3 per cent; the same gas in a node of 5 km and one of 15 answers alike to
   1 per cent. What nobody described counts as a gas, so rock that is meant as rock is to
   say so. The rocket's test passes on however little of a frame it is given.

22. **What makes a kind of plant: its DNA.** *The owner to the video session, 2026-12-31:*
   "Essentially we need something like dna that controls how a plant behaves. Obviously we
   cannot simulate the dna of every plant and animal in a galaxy, but a simplified
   instruction set should suffice, with a random seed stored within each promoted tree to
   give it distinctiveness. This random seed would interact with the 'dna' in the Program to
   give the plant a fixed outcome." And: "I think broad concepts apply to every plant, such
   as a leaf cell, and a trunk cell, but the way each type of plant grows would depend on a
   set of rules about where leaves grow and when etc. leaves would need to be on the tree as
   it grows"; "the surrounding also have an effect. The values that are derived already, I.e.
   lean, twist etc, should be values that are output by the dna from the single random value.
   So only a single random value is required to be stored"; "write the DNA by hand for now".
   *So:* the kind's DNA, once for the kind; one random value, kept with each plant (and not
   worked out again from its address, which changes when it moves); and what it stands in and
   has been through. The three together are the plant, the same every time, and a drought or
   a shade still reaches it. A kind is data and no new variant of `Program` (D11). That a kind's
   DNA is written by hand is the owner's exception to "derived, never tabulated", **for now**.
   *The first version, for the video of the tree:* one kind of tree. Its DNA says how a
   shoot forks, how much thinner and shorter what comes of it is, how it is turned from the one before,
   between which bounds lean, twist, spread and slenderness are drawn from the one value,
   and where leaves stand: on the outermost shoots at every age, so that wood they
   have grown past is bare, how many to a shoot, how each is turned from the last, how long and
   how wide. The eight numbers kept with a tree today go. A leaf goes with its limb. Seen from
   far off, fewer and larger leaves of the same area stand for those not drawn.
   *Not yet:* what leaves weigh, the light and wind they take, and seasons ("Grow and break
   only for this video").
   *Built, 1 January 2027* (`src/dna.rs`, `Morphology::seed`, `tests/dna.rs`): the first version as
   above. Leaves are not bodies and are not kept, but come of the shoots there are each time they are
   asked for. A thirty-year tree adds some 380 bytes to a save. A tree has forked as often as it ever will, eight
   times, by the time it weighs two kilograms, so that wood it has grown past is bare in its
   first year only.

*The owner, 2027-01-01, on four faults found in the night's work: "Put the four on the plan."*

23. **What grows stands where it was planted.** A structure is drawn about its centre of mass and its
   node is that centre, so as a tree grows taller its foot goes down into the ground, and when it
   loses its top what is left jumps. The pages put it right for themselves (`solvers::fall::foot_of`);
   the program does not. *To be:* the foot stays and the node moves, whenever what it holds is drawn
   otherwise than before: growing, breaking, being cut. *Held against:* a tree grown forty years and
   then broken, whose foot has not moved; its weight, its motion and a save as they were. *Order:*
   first of the four, before trees are filmed on the planet.
   *Done 1 January 2027* (`Morphology::foot`, `Tree::stand`; `tests/fragments.rs`): the foot is kept with
   what stands, and its node is moved whenever it is drawn otherwise. What it is built for is the field at
   its foot, which does not move with it, so that it comes out of a save as it was to the last bit. 12 bytes
   more in a save; format 36.

24. **The wind on what stands is less near the ground.** A standing tree is pushed as hard at its foot as at
   its top, and a piece of it that has fallen is not: that goes by the log-law the sea and the seabed
   have (`ocean.rs`). One law for both. *It will change* in what wind a tree breaks, and where: the
   push is higher up. *Order:* after 23.

25. **What stops a log.** Nothing takes anything from a thing that rolls, so a round log on level
   ground goes on for ever; one that has crept for five seconds is taken to lie still
   (`fall::CREEP_SECONDS`), which is a rule and not a law. *What it is:* the ground gives under it and is
   pushed up before it, by how hard the ground is and how heavy the log. The law is brought to the
   owner before it is built. *Order:* after 24.

26. **What holds a solid of molecules is what is between them.** `Material::of` counts all the bonds of a
   substance as holding its solid, those inside each molecule too: ice comes out at 144 GPa and
   2.6 J/m^2, where measured ice is some 9 and 0.1. Found by Pebble. *To be:* the energy it takes to part
   the molecules from each other, for what is made of molecules; for quartz, iron and a salt, which
   are bonds throughout, nothing changes. *Held against:* ice, and then what else of molecules has been
   measured. *Order:* before the grains of the disc are icy (item 20).

Four test scenarios were recalibrated because they named a water *mass* where
they meant a *volume* (bucket 250 -> 150 kg and 600 -> 360, a pour 382 ->
229), and one tree node was given room (900 -> 1100 kg); each is in its commit.

**Phase 7 — The program.** *Inserted by the owner during Phase 5, as Phase 6;
moved behind Chemistry by the owner during it.* The whole
system simulated and watched on the owner's own PC as a native executable —
the owner's requirement, on the grounds that a web renderer's overhead would
keep it from running at speed. Decided with it:

- **Its own phase, straight after Water** — not folded into Phase 5, and not
  left to Sessions.
- **Rendering first.** A native window drawing the world on the GPU: bodies,
  structures, ground, and what is described rather than drawn, such as an
  ocean's height and sea. The physics stays on the CPU, which remains the
  bit-exact reference; the compute path `docs/GPU.md` designs is a later,
  separate step, validated against it.
- **wgpu**, which runs on Vulkan, DirectX 12 or Metal, and whose compute
  shaders fit `GPU.md`'s WGSL sketches.
- **On D10's seam.** The program is a server and a client in one process,
  talking through the same encode and decode; the renderer draws what the
  client receives and never reaches into the `World`. The physics must not
  depend on the renderer (`GPU.md`, "What is not planned"), and this keeps it
  so.

*Decided by the owner — it draws any scenario it is loaded into, as a
realistic visualisation.* No scenario is special to the renderer: whatever
world the program is given, whether a lake, a beach under a tide, a planet
from origin or one nobody has built yet, it is drawn from what the world
holds, as it would look, and a new scenario is not a new case in the renderer.
That is the axioms applied to a picture. Nothing is told to it what a thing is
(`if is_lake` is as wrong here as anywhere): how a thing looks is measured off
its matter — what it is made of, its phase, its temperature, what light does
at its surface — and a sheet of water is drawn as a surface at its level and
not as the ball it is stood in for. **Not yet stated, and the owner's to
state when the phase starts:** the done-when, and what "realistic" is measured
against, which is a `PHYSICS.md`-weight choice about how light is modelled
(what is derived from a material and what is a stored shortcut, as everywhere
else).

*Done when, stated by the owner at the start of the phase:* one program draws
**three scenarios** — a lake, the beach under a tide, and a planet from origin —
through **one code path**, with no scenario-specific case in the renderer, from
**decoded bytes alone** (D10's seam; the renderer never holds a `World`). The
frame rate it must hold is **not yet stated**. It is verified here by rendering
offscreen on a software adapter (llvmpipe, Vulkan) and asserting on pixels,
because the build container has no display; the window itself is compiled and
checked but only the owner's PC runs it.

*Light, decided by the owner:* how a thing looks is **derived from matter, with no
stored table**, and a constant is derived once per substance and stored, as
everywhere else.

*The seam is widened, append-only, by the owner's decision.* `Scene` did not
carry what a renderer needs — a node's mixture and phase, a body's orientation
and half-extents, a sheet's level, a sea's description — so they are added to
the wire format (`FORMAT_VERSION` bumped, variants appended), and the renderer
stays on decoded bytes.

*The program is its own crate* (`program/`, a workspace member), so that the
core crate keeps no dependencies and its wasm32 build.

*Asked for by the owner on 28 December 2026, ahead of the chemistry:* a real-time
camera that moves around, from the continuum scale up, with tests such as the
lake watchable through it, even slower than real time; the first version may
approximate colours, and the intent stays that they are derived. **Built:**
`phys-view`, whose design, commands and choices are in `docs/VIEWING.md`. The
three scenarios are drawn through one path from decoded bytes and asserted on by
their pixels in `program/tests/watched.rs`. *Asked for the same day:* the window on
one machine and the simulation on another, over the owner's VPN. **Built:**
`phys-view ... --serve ADDRESS` and `phys-view connect ADDRESS`
(`docs/VIEWING.md`, "From another machine"). What is left of the phase is the
optics law below, and the frame rate it must hold, which is still not stated.

**What the viewer found in the engine, put on the plan by the owner on 28
December 2026.** None of it was caused by the viewer; watching is what showed
it. Each is written with what was measured, what finishing takes, and which part
is the owner's to decide. They are items of this phase, because a picture of any
of these is a picture of something that is not there.

1. **A ground patch advanced by hand flies apart.** In `tests/beach.rs`
   (`waves_flow_through_a_channel_carved_in_the_sand`) `advance_node(patch, 0.05)`
   leaves the sand pieces at 899 m/s after two steps, 90 m away after three and
   1.6e79 m away by the eleventh, and reports the whole 0.05 s as covered. The
   test passes because its water never reads the pieces. `step_frame` does not
   show it, because ground at rest is carried and not integrated. The cause is
   **not measured**. *Finishing it:* find which solver runs away and why it
   reports the span as covered, then a test that the pieces stay where the
   recipe puts them.
2. **Matter stated without its own gravity is heated by it at the first sum.**
   `Matter::neutral` states a gravitational binding of zero. The first time a
   planet's detail is summed, which includes a save, the binding is measured,
   the total is conserved, and the heat pays for the difference:

   ```text
                            before     after one save   binding found
     Earth, sea on it       290 K      40,220 K         -1.488e32 J
     Earth, dry, disturbed  290 K      40,265 K         -1.488e32 J
     Earth, dry, untouched  290 K         290 K         (the early return)
     moon, dry, disturbed   250 K       2,053 K         -8.252e28 J
     Earth, sea, -1.488e32 J stated to begin with: 290 K -> 278 K
   ```

   So a stated binding removes the jump, but for what the drawing's own
   potential differs by, which is the open entry in `BACKLOG.md` ("A body leaves
   the sampler with a temperature and an energy that disagree") and wants the
   same decision. *The owner's:* whether a planet's binding is derived from its
   mass and radius when its matter is stated, and which account wins when a
   drawing disagrees. The viewer keeps its Earth's moon a body to avoid it.
3. **The sampler enlarges a drawing to relieve a deficit that enlarging makes
   worse.** `sampler.rs`, step 3: while `U + B - phi <= 0` the positions are
   scaled by 1.5, up to 32 times. `phi` is negative and goes to zero as the
   drawing grows, so each turn takes from the budget it means to fill. The
   "Rocky planet" of `phys::scenario` is drawn with half its 2000 pieces beyond
   1.5e5 of its radii and one at 1.4e6, moving at 6.7e8 m/s, which is 2.2 times
   the speed of light; 1.5^32 is 4.3e5. It happens at 1000 pieces and above and
   not at 512 and below, on every seed tried; without the stated binding, or
   with a uniform profile, the drawing is sound. *The owner's:* what a drawing
   does when its matter's energy cannot hold it, since making it bigger is not
   an answer. *Finishing it:* that, and a test over every scenario that nothing
   is drawn far outside its node or faster than light. Then the planet goes
   among the viewer's worlds.
4. **The ball in `a_ball_loose_in_a_box` is drawn far from itself.** Its eight
   pieces reach 2.5e4 m from a ball 0.4 m in radius, at 1.3e13 m/s, so the
   viewer shows a box with no proper ball in it. The test reads the node's
   motion and not its pieces, so it passes. The same ball stated by itself is
   drawn inside 0.36 m, so it comes of how the scene is put together. Whether it
   is item 3's loop is **not measured**; `SampleReport::relaxations` will say.
5. **The lake, a year on**, is Phase 6's item 9 and stays there. Measured again
   while watching it: 8.58 kg of water lying flat for the first ten minutes,
   25.8 kg after a year. The owner's word on 28 December is to leave it for now.
6. **Six tests fail for want of what they are run with**, apart from the three
   under Phase 6. `zz_scan` and `zz_wallcheck` panic unless their environment
   variables are set. On the software graphics driver,
   `the_gpu_solve_is_the_reference_and_is_repeatable` gives an energy that does
   not repeat, and `ions_bind_a_water_molecule_with_about_the_right_energy`
   stops at a wgpu validation error; both did so before this work. Both tests of
   `gpu/tests/fock.rs` stop at the same kind of error. Not tried on
   the owner's card. They belong to the electron work.

*Found the same way and already fixed:* ground at rest on a turning planet was
being stepped as if it were moving (`tests/turning.rs`).

**A sky kept from picture to picture**, the owner's proposal: what is far enough off
is drawn once into a box round the camera and looked up after that, since far stars do
not change from one frame to the next, and what they did would be years in arriving.
Not built. What was measured, after the crowds were given an octree
(`docs/VIEWING.md`, "How much is drawn"):

- In a galaxy it is most of what is left. Among its clusters a picture 1600 by 1000
  takes 9 ms on the processor and has the card fill 718 million pixels, nearly all of
  it the galaxy's soft light, and does so again when nothing but the camera's
  heading has changed. A kept sky needs neither.
- How far is far is not a number to choose: a thing stays in the sky while the camera
  has moved less than a pixel's worth of the way to it since the sky was drawn, 1/1500
  of its distance on that screen. Standing on a planet that is always. Flying among the
  clusters it is not, and how often it would be drawn again was not measured.
- It saves nothing over the Earth as it is, whose world has a sun and a moon and no
  stars.
- To be as sharp as the screen, six faces of 2400 pixels square are 276 MB on the card.
  Less is softer.

*Open:* what a kept sky is where things are seen by the light that has arrived, which
is the next item: every place then has its own.

**Things where they are, or where the light arriving shows them**, the owner's proposal
of 28 December: *"Can the viewer have two modes: real position, and light delayed
position? The final version should also take into account any space time effects on the
light delay (warping etc)"*. The two modes are built (`docs/VIEWING.md`, "Two ways to
see"), in flat space. What the final version still needs, none of it done:

**Settled by the owner, 28 December:** *"final version should handle light in any valid
space time situation."* So it is to be right beside a black hole as well as past a sun,
and a rule for small bends is not enough.

1. **Light bent and held up by mass, and its colour and strength changed on the way.**
   What does all of it at once, in any spacetime, is to follow each ray back from the
   camera along the path light takes there. Where it goes, how long it was on the way
   and how its colour and strength changed all come of the one path, and so do the
   cases a rule for each would miss: one thing seen twice or as a ring, light that goes
   round before it gets away, light that never does.
   *What it is checked by:* formulas. Far from a mass, the bend `4GM/(c^2 b)`, the delay
   that goes as the logarithm of it, the ratio of the two places' clocks, and
   `coords::doppler` for a source that moves; past our sun that is 1.75 seconds of arc, a
   hundredth of a pixel here. Close to one, the edge of a black hole's shadow at `3
   sqrt(3) GM/c^2`, and the turned one's formulas beside it.
   *What the engine does not have:* a spacetime to follow a ray through. It has a
   potential and what clocks do in it (`(1/γ) · √(1+2Φ/c²) · bubble`), which says nothing
   of how space is curved, and is the wrong law close to a black hole. One mass by
   itself has an exact answer, turning or not (Schwarzschild's and Kerr's), out of the
   mass and spin a node already holds. *Open:* what holds for several at once, where
   there is no exact answer: a sum of weak ones is right far from all of them, and two
   black holes close together is a calculation of its own.
   *Not measured:* what it costs. Every pixel has a path of its own near such a mass,
   where now a thing is put in one place and drawn there; far from one a straight line is
   right to under a pixel, and which it is follows from the bend and not from a setting.
2. **What a time bubble does to light.** `Node::bubble` slows what is in it by decree
   and has no metric, so nothing says whether light crossing one is held up, bent or
   changed in colour. What is seen of a thing inside is already slowed, since what is
   kept is what it did by the world's clock. *The owner's:* whether a bubble counts as a
   valid spacetime, and if it does, what its metric is.
3. **The light on things.** A picture has one light, as strong as the camera sees it to
   be. When a star goes out, a planet it lit goes dark with it on the screen, though the
   last light still has to go by way of the planet: early by as much longer as that way
   is. It wants the strength of the light to be worked out for each thing it falls on.
4. **What happened before the viewer came.** The past is kept by the viewer, so one that
   connects after a star has gone out does not see it shine on. The engine keeps a past
   (`World::histories`), for nodes at `Residency::Causal` and as many frames as
   `history_depth`: at real time, seconds, where the sun's light needs 499 s. The rule
   the viewer keeps its own by (`program/src/past.rs`) would do there, and it would
   have to be sent.
5. **A change in a body that is not a node** is seen when light from the nearest edge of
   its node comes, and not its own. Where it is seen is by its own light.

*Found on the way, in the engine:* **`World::look` and `World::measure` say things are
where they are not** wherever the observer is linked to another node than the target's
parent. The target's kept past is measured from its own parent's centre, the observer's
offset from the node it is linked to, and one is taken from the other (`engine.rs`, both
calls of `History::retarded`). Measured: two planets under one star, looked at from one
to the other, 6.0002e11 m apart, are said to be 3.0002e11 m apart, with half the delay
and everything a reading takes from them. *Finishing it:* the past put into one frame
with the observer, as `Known::then` does here, and a test with a formula like those of
`program/tests/light.rs`. The viewer does not use either call.

**What is seen through clear things**, put on the plan by the owner on 28 December, who
had asked that the viewer *"draw stuff behind translucent things, as that is still
'visible'"*. Liquid does (`docs/VIEWING.md`, "What was decided in the building"): water from both sides of its
surface, and drops. What is left, none of it done:

1. **Clear solids: ice and glass.** Drawn as solid. One crystal of ice is clear and snow
   is white, of the same substance: which it is comes of how light scatters at the edges
   of its grains and bubbles. *What it needs:* the optics law below, for how much each
   substance bends and takes light; and the size and spacing of what scatters in it, which
   the engine has where a layout was derived (`Recipe::Granular`) and has not for bubbles.
   *What it is checked by:* a stone behind a pane of one crystal is seen, and behind the
   same depth of fine grains is not. Drawing it is the lesser part: a drop is a ball, and
   a box or a slab wants the way through it worked out as well.
2. **What the bend would bring onto the screen from off it.** Light is bent both ways by a
   water surface and by drops, by Snell's law, and each ray is followed over the picture
   already drawn straight on. What is not in that is not seen: off the edge of the screen,
   and behind something nearer. Most of what a real drop shows is off the screen.

*Already built, asked for by the owner on 28 December:* the bend on the way into water and
through a drop, which was the second item here. What was written of it was wrong in one
thing: into water light was bent already, by a rule of thumb that was out by up to 0.16
radians.

For 2 the general answer is the one the item above needs for mass, each ray followed
along the way it goes, with a surface as one more thing that turns it: what is built for
the one should serve the other. *Not measured:* what following rays costs.

**An optics law**, moved here from the chemistry (it was item 10 there) —
the owner's answer is that the law to use is whichever gives the most accurate
result per material and surface, computed thoroughly once and stored as that
material's shortcut when the material comes into existence.

**Open, and the owner's: an optics law.** Nothing in the engine says how a
material reflects, refracts or absorbs light — only black-body emission, with
emissivity fixed at one (`neighbourhood.rs`). "Derived from matter" needs one,
and the owner chose to plan it as its own item *before* any colour is drawn.
Three candidates were measured against the refractive indices of six
substances, using only what `chem` already derives (valence electron density
from the arrangement and the engine's own density, bond lengths from covalent
radii, cohesive energy per atom). **None is usable** (the rock-salt and
diamond rows were computed from wrongly-stated unit cells, so those two are
the probe's error as well as the law's):

```text
                 n measured   Penn, gap = cohesive/atom   Phillips homopolar gap   Lorentz-Lorenz, vdW sphere
water            1.333        8.23                        1.08                     diverges
quartz           1.544        4.37                        2.25                     diverges
calcite          1.59         4.51                        2.79                     diverges
cellulose        1.47         6.04                        1.19                     diverges
rock salt        1.544        6.79                        6.51                     diverges
diamond          2.417        8.75                        1.49                     5.50
```

Penn with the cohesive gap is 2 to 6 times too high for every dielectric. The
Phillips homopolar gap carries two fitted constants (39.74 and 2.48), so it is
not derived, and it still misses water by 20% and rock salt by a factor of four
because it has no ionic term. A conducting sphere of the van der Waals radius is
a metal's polarisability and fills the whole cell, so Lorentz-Lorenz has no
solution for anything but diamond. Separately, the engine's own derived
densities enter every one of these, and water's was 1653 against 1000 when
this was measured (item 1 above), so part of each error is not optics. What is left
unmeasured is the reflectance of a metal (Drude gives a plasma energy of
18.7 eV for iron, so it reflects across the visible, which is right, and
nothing about its colour), and absorption, which needs a band gap the engine
does not derive. The owner has since answered all three: the density first (item 1), and
then whichever law is most accurate per material, computed once and stored.

**Phase 8 — Test speed.** *Inserted by the owner during Phase 5, on Claude's
proposal, as Phase 7.* The suite took 7 m 14 s of wall clock and 7 m 57 s of processor on a
four-core machine: cargo runs the test binaries one after another, so the
suite is as slow as the sum of its slowest tests, and eight tests were five of
those minutes. Measured, each alone:

```text
water::one_ball_floats_half_under_and_one_sinks_to_the_floor   132 s  (35.8 s
      before Phase 5's wall work; a regression, fixed in Phase 5: 40 s for
      the whole binary)
scenarios::stepping_does_not_heat_a_node                         62 s  every
      scenario, built and stepped for six frames
adjacency::a_ball_loose_in_a_box_conserves_momentum...           41 s  4800
      frames of a ball in a box
simultaneity::touched_detail_is_not_regenerated                  25 s  a galaxy
      ladder advanced to a deep node
reparent::identity_does_not_depend_on_how_fast_the_machine_is    22 s  frames
      against 5 ms, 0.2 ms and 1 us budgets, three times over
accretion::a_loose_ball_of_matter_in_orbit_becomes_a_planet      19 s
adjacency::a_hot_node_beside_a_cold_one_equilibrates             13 s
beach, tide, waves                                           12-14 s each
```

What the phase is for: **the suite as fast as its claims allow, with nothing
weakened.** Run the binaries in parallel, so the floor is the longest single
test rather than the sum; profile each long test and take out what it spends
on anything other than what it asserts — a scenario built for every test that
only needs one, frames stepped past the point the measurement settles —
keeping every assertion and every printed number; and split a fast tier, run
on every commit, from a full tier holding the long physics runs, with both
named in the commands above. No test is skipped, disabled or loosened to get
there (`CLAUDE.md`, "Whose decision it is").

*Done when:* the owner's to state when the phase starts; the natural one is
the full suite under a stated wall time on the owner's machine with every
assertion intact.

*Also scheduled here by the owner, from Phase 6:* **the regression tests go in
a bucket of their own.** The tests written to pin a bug that was found and fixed
(the ones whose doc comments say what the defect measured) are separated from the
rest, so that the smaller batch runs on every change and the larger batch, with
the regressions included, runs less often. That makes three things this phase
has to decide with the owner rather than assume: how a test is marked as a
regression (a directory, a naming rule or a feature), how the slow-tier water
dimer and the long physics runs sit against it (a regression can be slow and a
fast test is not necessarily a regression), and how often "less often" is. No
regression test is dropped, loosened or left out of the larger batch.

*Scheduled into this phase by the owner, from Phase 6:* the water-dimer
validation of E7 — the S22 water dimer, counterpoise corrected, with refit
PW86 exchange and vdW-DF2's kernel against Vydrov and Van Voorhis's 4.78
kcal/mol (the engine gives 4.832) — goes into the suite's slow tier. It is
the one check of the whole non-local chain against a published binding
energy, and at about five minutes it waits for the tier this phase makes.

*Also scheduled here by the owner, from Phase 6:* `budget.rs
frames_stay_within_budget` is flaky on the owner's machine — 7 of 10 runs
failed at the commit before Phase 6's chemistry work, 4 of 10 after. Measured
frame by frame: the planetary step (node 6) is planned at 162-180 ms and takes
126-136, about 30% over-predicted every time, while the continuum step is
right (77 against 77); a single spike frame (174 ms against 34 planned) raises
the calibration fast (35% of an overrun a frame) and it decays slowly (5%),
so later plans stay inflated; and the test compares a median of plans with a
median of actuals, each sorted on its own, which can come from different kinds
of frame. Fixing the cost model, and the comparison if it is wrong, is this
phase's.
**Done in Phase 6** (*the owner, 2026-12-31: "You guys can review the [frame]
timing if you have downtime"*). What each sort of work costs is learned from that
work and not from whole frames, what a frame does beside its tasks is learned
apart, one slow time is believed no further than twofold, and the test holds each
frame to its own plan. The spike was a crossing that had to draw the node it came
into, 88 ms for 4,000 bodies, which no plan had in it. A frame is off its plan by
3 to 12% as a rule, where 124 ms was planned of 75. *Left as found:* that drawing
is up to 24 rounds of pushing overlapping bodies apart (`push_apart`), 3.5 ms
each, where the cost model prices the whole at 1.4 ms.

**Phase 9 — Bodies.** *Was Phase 8, Phase 7 before that, and Phase 6 before
that.* D11's habit refactor; substructuring (D5);
the creature genome; the actuation mechanism; derived-and-cached gait and grasp.
Standing is contact against a surface that now exists.

*Done when:* a quadruped and a biped grown from two genomes both walk, on two
planets with different g, with no per-morphology code and no enum variant naming
either of them.

**And rivers**, by the owner's placement during Phase 5: the sheet of water
running downhill across patch edges is the same sideways hand-off the
quadruped walks across, and it arrives with it.

**Phase 10 — Weather.** *Inserted by the owner during Phase 5, as Phase 9.*
Rain: vapour carried in an atmosphere node, condensation into drops that fall, the drops
reaching the ground under the air, and water entering sand. **Swash** — the
water running up and back down a beach face, which is what erases a mark
above the waterline by the next tide (the tidal done-when's squiggle clause,
unmet in Phase 5) — goes here by the owner's decision. Each is a law and
not a table, and the first two carry `PHYSICS.md`-weight choices that are the
owner's when the phase starts. §5.4's rule stands: a storm is a thing the air
is doing, not a system.

*Done when:* the owner's to state when the phase starts.

**Phase 11 — Minds.** *Was Phase 10, Phase 9 before that, and Phase 8 before
that.* Unchanged.

**Phase 12 — Making things.** *Was Phase 11, and Phase 10 before that.*
Unchanged in content, and now standing on D15: a player-built thing is a recipe that grows as it is built,
rather than a pile of placed nodes.

**Blacksmithing.** *Added by the owner, 2026-12-29: "blacksmithing will matter, as one of the goals would be to allow for civilisations to develop within
this engine, and blacksmithing is important for civilisation."* What the engine has of it: iron is one pure substance, `Material::steel` is that iron
cooled slowly, and its yield is `G/100` and a grain's part, 288 MPa and 0.6 (`Material::yield_stress`), so how fast it was cooled barely shows. What a
smith's work rests on, each a law the engine lacks: **carbon in iron**, how much it holds and how fast carbon moves through it hot; **iron's other crystal**, which it
has when hot and which holds far more carbon, and the hard one it is caught in when quenched; **tempering**, the carbon coming out again as it is warmed;
**hot metal giving way**, strength falling with temperature and a shape that flows and stays; and **working it cold**, which D14 says
it does not model. Smelting ore with charcoal comes before all of them and has not been tried. It stands on Phase 6's metals
and alloys, which are to give iron its melting point and its strength. *Moved here from the wishlist by the owner, the same day.*

**Copper and bronze come first, then iron** (*the owner, 2026-12-29*). Copper melts at 1,358 K and bronze lower still, where iron wants 1,811; neither
needs iron's second crystal or its trapped carbon. What they need of the list above: smelting ore with charcoal, casting, hot metal giving way, and **working it
cold**, which is how a bronze edge is hardened and so comes before iron's laws and not after. One law is theirs and not yet named: **what tin does in copper**, which
makes it melt lower and hold harder than either by itself.

**Hammering is lines in the crystal, and they are to be counted here** (*the owner, 2026-12-31: "Add those hammered slip lines over with the blacksmithing, it
shouldn't matter much until then"*). A metal gives way along lines where one half of a crystal has slid a step over the other; working it cold makes more of them, they
stand in one another's way, and it is harder; warming it lets them go. The engine keeps no number for how many there are. Till this phase E11's strength law
takes the least there can be, one line across a grain.

*Done when*, for the smith's part: the owner's to state when the phase starts.

**Phase 13 — Sessions.** *Was Phase 12, and Phase 11 before that.* Unchanged,
apart from standing on the program Phase 7 builds, which is already a server and a client in one process.

**Wishlist, after Phase 13.** Wanted and not scheduled, in no order.

- **Seeds of a solid, and a liquid that stays liquid below its freezing point.** *The owner, 2026-12-29: "put the seed formation on the
  wishlist much later in the plan. It will probably not come up for ice during the simulation."* What freezes does so at
  its melting point (`chem::react`); real liquids wait for a seed, which is why very pure water stays liquid far below freezing until it is
  knocked. It wants the energy of the face between solid and liquid, which `material::grain_scale` takes from Turnbull's relation and nothing computes, and
  what a wall, dust or a knock takes off the barrier. The other half is already there: the same nucleation sets a frozen solid's grain by how
  fast it cooled (D14), with seeds of its own only and none on walls or impurities.

---

### What was deliberately not reordered

Water stays ahead of Bodies for the reason Phase 3 originally gave — a beach, a
river and rain are most of what makes a planet feel like a place, and designing
water against a surface that exists is the whole argument for the position.
Nothing below Ground moved relative to anything else; the insertions are at the
top because that is where the dependency is.

## 8. The axioms, re-checked

Nothing above is worth building if it breaks the five things `CLAUDE.md` says
are not preferences.

- **Only physical law is axiom-side.** No decision here adds a named entity to
  the engine. A creature is a genome, a gait is an optimisation, a building is a
  log of placements, a biome is already a consequence. The one place a table was
  tempting — block types — was refused in D9, and the one place behaviour was
  tempting to make engine-side — authored devices — was refused in D8.
- **Measure, never be told.** D8 is this axiom applied to minds: a wolf learns
  what it can lift by trying and being told the fraction that got through.
  Ground contact is measured from geometry rather than from a grounded flag.
- **Derived, with shortcuts stored.** This axiom was *extended* by D12 rather
  than merely obeyed by it: a shortcut may now hold a rule and not only a
  constant, derived once for a kind and run for each individual of it. D7's
  cached gait, D7's cached grasp and D12's morphology response are three
  instances of the one pattern. The second clause is the one that bites — a
  stored rule stays a function of its conditions, so a regional drought reaches
  every tree it touches; a response surface that a drought cannot move is a
  snapshot, and D12's whole argument fails if it becomes one.
- **Detail exists where something is happening.** D6 generates a planet's surface
  only where somebody is standing, and D1's replay respects the same thing —
  which is exactly why an unobserved replay is a fresh draw and an observed one
  is exact.
- **No special cases.** D3 is the load-bearing one: contact, conduction,
  diffusion, radiation and debris landing become one primitive rather than five.
  If a later change needs a sixth mechanism to make one of them work, that is
  the signal the primitive was wrong.

### And re-checked again, for D13 to D16

§2A found the engine failing three of the five, so this is not a formality.

- **Only physical law is axiom-side.** D14 is the test. Strength could have been
  a table of eight numbers somebody chose, and Griffith reduces it to one
  *length* with physical meaning, from which strength derives. It is not zero
  stored data and does not pretend to be — what matters is that `a` is a
  measurable property with a route to being derived from an object's history,
  where a tabulated rupture stress has none.
- **Measure, never be told.** D13 is this axiom applied to the thing that was
  telling: `surface_of` asked *what made this* where it should have asked *what
  is this*. The measured question is solidity, and a gas parcel answering "no"
  is the law working rather than a special case.
- **Derived, with shortcuts stored.** D13's second half. The engine applies this
  axiom enthusiastically to developmental state — a 160-year-old tree in ~100
  bytes — and had never applied it to shape at all. A boundary derived every
  frame and stored nowhere is the derivation without the shortcut.
- **Detail exists where something is happening.** D15 is the sharpest statement
  of it yet: a part is promoted when something happens *to that part*, and
  collapses back into the recipe when it stops. A house is one node until a door
  comes off, and one node again once it is rehung. D16 supplies the trigger in
  both directions.
- **No special cases.** D15 is the load-bearing one here, in D3's manner: weld,
  glue and grown-together are not three mechanisms but one transform at three
  strengths. If an articulated join later needs a fourth, that is the signal —
  and D15 says so in advance rather than being surprised by it.
