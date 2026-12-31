# Watching a test

The suite can assert that a thing happened. It cannot show it. This was the plan
for the second one; **it is built**, as Phase 4 item 2, and the text below is
kept as the design it was built to. What changed in the building is recorded at
the end.

What it is for is the class of question a number cannot answer: the box test
says momentum is conserved to 8×10⁻⁷ and angular momentum to 5×10⁻⁷ over eight
collisions, and says nothing about whether the ball bounced around inside the
box or tunnelled through a panel and came back. Both conserve. One is the
scenario and one is a bug, and the cheapest instrument that tells them apart is
a picture.

The same argument is already written into `src/render.rs`'s own module comment —
"so that 'the engine works' can be looked at rather than only asserted" — and
`examples/damage.rs` is the one place it has been taken up.

---

## What exists

**`src/render.rs`**, about four hundred lines and no dependencies:

- `Canvas::new(w, h)` with a depth buffer, `Canvas::sky(top, bottom)`.
- `Camera::framing(centre, radius, azimuth, elevation)` — pull back far enough
  to see all of something, from a corner so the depth reads.
- `Style`, with `daylight()` and `burned()`, and `show_litter`.
- `draw_structure(canvas, camera, bodies, topo, intact, style)` — members as
  shaded tubes, back to front, and loose parts as discs if asked.
- `write_png(canvas, path)` — stored deflate, forty lines instead of a
  dependency, valid PNG, runs anywhere the tests run.

**`examples/damage.rs`** grows a tree for ninety years, loads it to failure four
ways and shoots each. It also carries the one lesson already paid for: *one
camera for every frame in a set.* Auto-framing each shot rescales the subject
and hides exactly what the comparison exists to show — a tree that had lost a
third of its height looked identical to one that had not.

**`tests/topology.rs::renderer_draws_the_structure`** is the only test that
draws. It asserts that coverage is between 2% and 90% of the frame, writes a PNG
to the temp directory, checks the signature and `IEND`, and deletes it. That is
a test *of the renderer*, not a test *shown by* it.

**`phys-headless serve | watch`** is the other half of the picture and a
different program: `serve` writes a `view::Scene` per frame to a byte stream and
`watch` reads it back with no `World`, `Tree` or solver in its call graph. A
`Scene` already solves multi-node composition — each `NodeView` carries an
`offset` and a `scale` in the frame node's radii, and each `Speck` carries
position, velocity, mass, temperature and kind. What a `Scene` does *not* carry
is topology: no joints, no members. A client draws points.

---

## What is missing, measured

**1. A node with no topology draws nothing at all.** `draw_structure` iterates
`bodies.len().min(topo.base.len())`, so a node whose contents are loose produces
an empty sky — `show_litter` included, because the litter branch is inside that
same loop. Everything Phase 1 built is in this class: the ball and the
ninety-six panels of `a_ball_loose_in_a_box`, a node's hydro parcels, an
exchanging pair, a fragment in flight. The one drawable thing in the engine today is a
built structure standing still.

**2. One frame only.** Every position handed to the renderer is in one node's
own coordinates. Two promoted children are two frames, and the offset between
them is `Tree::separation`, which `a_branch_lands_on_the_next_tree` already
uses. Two caveats belong in the plan rather than in a surprise later:
*orientation is not composed anywhere* (backlog: "Derived gravity is in the
parent's axes"), so a composed scene is right in position and unrotated; and
`separation` returns a `Bounded`, whose `err` is the honest statement of when a
scene is below its own precision — the trap that once placed two children 50 m
apart at 2×10²⁰ m and drew them on top of each other.

**3. Fog is 60 metres, always.** `Style::fog` is a constant in the default, and
the depth cue is `z / fog`. At six metres everything is unfogged; at a kilometre
everything is fog. It wants to be a multiple of the framing radius.

**4. Colour carries three labels and no measurement.** `member`, `broken`,
`litter` — which is a label the caller supplies, not a property read off the
thing. Nothing can be coloured by temperature, speed or phase, so the exchange
result (a hot node beside a cold one equilibrating) has nothing to show even
once its bodies can be drawn at all. This is the axiom applied to the renderer:
**a diagnostic image should be a measurement, not a legend.** `Speck` already
carries temperature and speed for exactly this reason on the client side.

**5. Nothing writes a sequence.** One canvas, one file, one call. A scenario
unfolding is a sequence, and every caller that wants one writes its own loop,
its own naming and its own fixed camera — `damage.rs` being the only caller, and
having written all three.

---

## The design

Five pieces, in the order they unblock each other.

### `render::draw`, with the topology optional

`draw(canvas, camera, bodies, Option<&Topology>, &Paint, &Style)`. Members as
tubes where a topology says there are members; everything else as a disc at its
own radius. `draw_structure` becomes the `Some` case and keeps its name and its
signature, so `examples/damage.rs` and the existing test do not move.

This is the whole of step one and it is what makes the box, the fragments and
the parcels visible.

### `render::Paint`, a measured channel

```text
    Paint::Role                      what exists now: member / broken / litter
    Paint::Temperature { lo, hi }    kelvin, ramp
    Paint::Speed { lo, hi }          m/s
    Paint::Phase                     solid / liquid / gas fractions
```

`lo`/`hi` default to the frame's own extremes, printed alongside the image so a
colour can be read back as a number. Nothing here is a category the caller
asserts; each is read off the body being drawn.

### `render::Shot` and `render::Film`

`Shot` is a camera, a style, a paint and a size, made once. `Film::open(name)`
takes a directory and a counter and writes `name-0000.png` upward. One camera
for the whole film, by construction rather than by remembering — which is the
`damage.rs` lesson turned into a type.

### `film::of_node(&World, node, &Shot)` — a separate module

`render.rs` knows `math`, `state` and `topology`, and it should keep knowing
nothing else: it is a rasteriser, and a rasteriser that can reach a `World` will
eventually solve something. So the gathering — refine the node, take its
topology, walk its promoted children, place each one through
`Tree::separation`, flatten to one body list — belongs in a thin module beside
it that *is* allowed to know `World`.

It lives in the library rather than in `tests/`, because every integration test
is its own crate and a helper in one is invisible to the rest.

### Off unless asked

`PHYS_FILM=<dir>` or nothing happens. `cargo test` stays silent, fast and
identical; with the variable set, every instrumented test drops a filmstrip in
that directory. The directory is git-ignored.

---

## What this is deliberately not

**Not an assertion.** No golden images, no pixel comparison, no coverage
threshold beyond the one that already guards the renderer itself. An image
assertion is the archetype of a test that cannot fail — it passes for a hundred
reasons unrelated to what it claims — and this repo's rule is that a test is
verified against the defect it catches. These are diagnostics. The assertions
stay numeric.

**Not a client.** `view::Scene` is what a client gets and it carries no joints;
a viewer built on it is the real-time path in `docs/GPU.md`, and a `watch` that
draws instead of tabulating is a genuinely different program. The test viewer
reads engine state directly and on purpose: a test wants ground truth, not what
a client would have been sent.

**Not interactive.** No window, no input, no frame rate. PNGs in a directory.

---

## First consumers

Named, because a tool with no caller rots:

| test | what only a picture shows |
|---|---|
| `a_ball_loose_in_a_box` | the ball bouncing rather than passing through |
| `a_branch_lands_on_the_next_tree` | which tree it hit, and where |
| `a_hot_node_beside_a_cold_one_equilibrates` | the gradient, over frames |
| `examples/damage.rs` | already the shape of this; the regression check |
| Phase 4's terrain | patch boundaries, and whether they line up |
| `tests/accretion.rs` | **the first one taken up**: a ball of rock becoming a planet |
| Phase 5's beach | the one scenario nobody will believe a number about |

---

## Cost

Measured, and it is the reason `NodeFilm` defaults to 320×240 and takes an
`every`: `write_png` stores rather than compresses, so a frame costs its pixels.
A 200-frame film of the accretion scenario is **100 MB at 480×360 and 46 MB at
320×240**, so a thousand frames of anything is a quarter of a gigabyte and a
long film wants `every`.

---

## What changed in the building

Three things, each because a measurement said so.

**`film::of_node` does not refine**, where the design said "refine the node,
take its topology, walk its promoted children". Materialising sets
`last_disturbed`, spends the frame's byte budget and changes which nodes the
scheduler then finds materialised — a diagnostic that changes the LOD of the
thing it is drawing is measuring the picture rather than the world. So it draws
what is *there*: a node holding bodies draws its bodies, and a node holding none
draws as one disc at its own radius. That second case is what makes a ball of
matter becoming a planet watchable from its first frame, before anything has
resolved it.

**A promoted child replaces its stand-in rather than being drawn beside it.**
`children` runs parallel to `bodies`, so a resolved thing was otherwise drawn
twice: once where it is, and once as the smear it left behind.

**Orientation is composed**, by `Tree::axes_from`. A child's contents are in the
child's own axes, and before Phase 4 nothing in the tree composed a rotation
across more than one level — which is the same gap Phase 4 item 1 closed for
gravity, met again by the instrument.

And one measured defect the work found rather than designed around:
`draw_structure` bounded its loop by the topology's length, so **a node whose
contents are loose drew an empty sky** — which is everything Phase 1 built. A
cloud of 256 bodies now covers 0.02 to 0.90 of the frame where it used to cover
0.000.

---

# The program: a camera in a running world

The owner's request of 28 December 2026: a real-time camera that can move
around, from the continuum scale upwards, with tests such as the lake watchable
through it. It is Phase 7 of `docs/PLAY.md` §7, whose decisions it keeps: a
native program in `program/` on wgpu, drawing from **decoded bytes alone**, one
code path for every scenario, and nothing in the renderer that knows what a
lake is. Everything above this line is the film-strip instrument and still
stands; this is the "client" it said it was not.

## What crosses the seam

`view::Scene`, encoded and decoded, over a loopback socket — for the program's
own worlds as much as for a test in another process, so there is one path and
it is always the real one. `Scene` is widened, append-only:

- **A node's place**, when a request asks for it (`ViewRequest::placed`): metres
  from the node the camera is linked to and the turn from the node's axes into
  root-aligned ones, both in `f64`. The older `offset` is `f32` in radii of the
  frame node, which on a planet is 0.4 m.
- **What a node is made of**: its mixture with phases, its elements, its parent
  and slot, and the field it sits in (which is what says which way is up).
- **A body's shape**: a ball, a box or a rod, its half-extents and its turn, and
  the substance it is one of. A ball costs what it always did.
- **What a node describes rather than holds** (`view::Described`): a patch of a
  planet's ground as its address and its cells' heights, a sheet as its columns'
  bed, depth and flow, a sea as its level and waves, an atmosphere as its base,
  density and scale height.
- **The substances** those mixtures name: formula and derived properties, sent
  once per client.

`ViewRequest::outward` gathers from the camera's node through the *whole* tree
rather than only below it, summing places out from the camera so that what is
near is placed exactly however deep the tree is.

## How a test is watched

`World::step_frame` asks once, on a world's first frame, whether `PHYS_WATCH`
names an address (`src/watch.rs`). Unset, that is the end of it: one comparison
a frame, and nothing else in the engine changes. Set, the world connects *out*
to the viewer listening there, and then at each frame's end sends the scene the
viewer last asked for. So **a test needs no change at all**: any test that steps
a `World` can be opened.

- **A node advanced by hand is a frame too.** Twenty-two tests never step a
  world: they call `World::advance_node` on one node, as the ball loose in a box
  and the water in a bucket do. Each call is shown like a frame, and the camera
  starts at that node. The world's own clock does not move in them, so the screen
  says 0 s throughout.
- **Watching does not change the physics.** A scene is made by `render`, which
  takes `&self`. The viewer's camera is *not* an `Observer` in a watched test:
  an observer makes the engine refine and promote. Pausing and slowing down
  only delay the call to `step_frame`, outside the part of it that is timed.
  `tests/watch.rs` runs a world watched and unwatched and compares their saves
  byte for byte.
- **What limits that** is what always did: a test whose frame budget is small
  enough to bind takes less work on a slower machine, and a machine that is
  also drawing is a slower machine.
- **Detail comes from recipes.** A node the test has not materialised arrives as
  the rule that draws it, and the viewer runs the rule.

**The program's own worlds** are the same thing with one difference: the viewer
may steer. Its camera becomes the engine's own `Observer`, which is what
`World::approach` descends the ground towards; it may ask for a body in the
middle of the view to be made a node of its own; and it sets how fast time
runs. Each of those is an input to the world, and each is appended to an input
log with the frame it was applied at (D10).

## The camera

Linked to a node, as the owner decided in Phase 5: its place and facing are kept
in that node's own axes in `f64`, so it goes round with the ground it is over.
As it moves it is handed to the smallest node it is close to, and its pose
re-expressed, so the numbers stay small from a pebble to a galaxy.

- **Position precision.** Everything is subtracted from the camera in `f64` and
  only then made `f32`, and each thing is sent to the card in units of *its own
  distance*. Nothing on the card is ever a galaxy's radius in metres, whose
  square does not fit in an `f32`.
- **Depth.** Reversed, infinite, 32-bit float: `near / z`. Its step is a fixed
  fraction of the distance, 1e-7 of it, at every distance.
- **A planet is a ball and a patch at once.** A ball is intersected in the
  shader from its height over the surface and not from its centre, which stays
  exact with the camera a metre over 6,371 km.

## How much is drawn, and what is not

**The tree it descends is the world's own.** `World::render_tracked` walks out from
what the camera is by, and goes into a node only while that node covers more than
a set angle, so the walk is bounded by the screen and not by the world. The ground
does the same: each piece of a planet's surface is divided into 54 by 54, and the
finer piece stands in the coarser one's place where the camera is near enough. It
is what an octree does, on the tree that is there already, whose levels are the
engine's and may be 54 across and not 2. A second tree for the picture would be a
second account of what is where. Measured on the Earth from 14,000 km up to 13 m,
the triangles on the screen and over a pixel are between 9,000 and 24,000
throughout, which is what a level of detail is for.

**What cannot be seen is left out**, before it is worked out: what is over the
horizon of its own world, to one side of the screen, or behind a solid ball,
whether a world as far out as all of its ground reaches or anything drawn as one
whole. The first version left out only what was behind the camera, and near the
ground nearly all of the triangles it made were off the screen or over the horizon.
The time on the processor to work out one picture 1600 by 1000, the same scene with
nothing left out and with this:

```text
  over the Earth     before              after
  14,000 km          3.8 ms  25 k        2.6 ms  25 k corners
  98 km              8.5 ms  85 k        7.6 ms  74 k
  5 km              20.7 ms 198 k        5.3 ms  44 k
  255 m             67.8 ms 467 k        5.1 ms  33 k
  13 m              91.7 ms 629 k        3.3 ms  29 k
```

Those are looking straight down. Looking along the ground it depends on which way: at
255 m one look at the horizon saved 1% of the corners and the next, a quarter of the
way round, 92%.

Behind a drop of water nothing is left out: it is seen through.

Hills and walls hide nothing yet but by the card's own depth test, and nor does a
body that is not a node of its own.

**A crowd has an octree** (`program/src/crowd.rs`). A node of a galaxy is twenty
thousand bodies side by side with no level between them and the whole, so there is
nothing of the world's to descend. One is made when a node's bodies arrive, and
everything that looks for a body goes down it: what to draw, what is nearest, what is
in the middle of the screen, what has come close enough to be opened. A group out of
sight is passed over at once. A group whose furthest member is within 0.15 of the
radius the least of them is drawn at, each way, is drawn as one: as much light, or as
much taken from what is behind, of the colour they are together. Only lights and gas
are, which have soft edges; solid bodies are each drawn. Going into a galaxy, 1600 by
1000:

```text
                            before                 after
  outside it        5.2 ms   20,000 drawn    3.2 ms  16,400 drawn
  in its disc       7.0 ms   19,100          2.7 ms  13,100
  among clusters   33.2 ms   69,000          2.7 ms  10,500
  in one           56.4 ms  105,000          9.0 ms  33,800
```

What is out of sight is most of it, and changes no pixel. What is drawn together is
the rest, and is within 6 levels of 255 for 99.9% of the pixels and 19 for the worst
in the seven places tried. The bodies stand several pixels apart as a rule, so no more
of them than that can be put together without its showing. Making the trees takes
28 ms for all 166,000 bodies there, once, when they come.

**The world is not told what was left out, and goes on.** It is done to the picture,
after the scene has come. What the engine spends its time on depends on where a
steered camera is and how finely it asks, never on which way it faces
(`a_world_goes_on_behind_your_back`), and a test does not hear of the camera at all.

## Two ways to see

As it opens, everything is drawn where it is at the world's instant, which is what the
simulation holds and nobody in it could see. **`T`** changes that to what a camera there
would see: each thing where it was and as it was when the light left it that is arriving
now. The top of the screen says so, and the words for what is in the middle say how long
ago that was. Nothing in the world is changed by it, and the camera flies as before.

```text
  the moon from the Earth        1.3 s ago
  the sun                        499 s
  the middle of the galaxy, from outside it   tens of thousands of years
```

**What to expect.** A thing going at a speed `v` is never out of place by more than
`v/c` of its distance, which for planets and stars is less than a pixel or two. What does
show is anything that *changes*: a star that goes out goes on shining, a planet a light
hour off has not turned as far, a piece that breaks away is still in its place.

`program/src/past.rs` does it, from what the viewer was told:

- **The world says how fast each thing goes** through space (`view::Going`, 24 bytes a
  node), because that cannot be had from two scenes: a place in a galaxy is good to 16
  km, which over a frame is as fast as light. The wire format is 31 for it.
- **The viewer keeps how each thing was**, a moment whenever it has left the line it was
  on or become something else, thinned as it gets older. A change is never seen early,
  and at most a thirtieth of its delay late. In all it is held to 256 MB.
- **Before the viewer came** there is nothing to go by, and a thing is taken back along
  its own line. In a galaxy that is all of it: its light left long before its world was
  begun.
- **The camera goes with what it is linked to**, and is given that speed through the
  light, by special relativity. Without it the ground a kilometre off would be seen 10
  cm from where it is, for the Earth's 30 km/s round the sun. How fast it is flown does
  not count.

It costs 0.5 ms a picture by the Earth's ground, and half as much again as the picture
among a galaxy's stars, each of which is seen by its own light. **Space is flat in it**,
and four other things are not right yet: `docs/PLAY.md`, Phase 7, "Things where they are,
or where the light arriving shows them".

## A young star's disc

`program/src/disc.rs` and `disc_fs` in the shader. A disc is told in pieces, rings or
sectors of rings (`view::DiscView`): how much gas stands over a square metre and how
thick it lies, and so for each size of grain in it. All the pieces of one disc are
drawn as one, along every ray: what each metre takes and sends on, by the star's
light that is left after what of the disc is in its way, and what glows. So a thick
disc is dark along its middle seen from the side, a gap is a gap, and a clump casts
light and not only shape.

`program/tests/disc.rs` holds the picture against a sum of the same light done
another way: at worst 1.7 per cent off, seen from above, aslant and along it; with the
star's light not stopped on its way, twice as bright as it should be, and it fails.
`PHYS_SHOTS=<dir>` keeps its pictures.

- **No world says one yet.** `World` fills a `DiscView` when a node is a piece of a disc,
  which comes with `PLAY.md` Phase 6, item 15; till then the discs are the test's own.
- **What a grain does to light is a stand-in** (`Optics::grains`), as all colour here is:
  it stops what falls on it, less when it is smaller than the wave, and sends on what
  its surface would.
- Light sent on more than once is guessed at, as the air's is. The grains of all sizes in
  a piece are one layer. The shade is the mean all round, so a clump does not shade
  what is behind it more than its ring does.

## Colour is approximate, and says so

`program/src/optics.rs` is the only place that says what a substance looks like,
behind a trait (`Optics`) that takes what the wire says a thing is — elements,
phase, temperature, derived properties — and returns its reflectance, roughness,
refractive index, absorption and emission. The one implementation is called
`Approximate`, the screen says "colours approximate", and none of it is in the
core crate. What it does *not* approximate is a hot body's own light, which is
Planck's law at the temperature the engine gives. A derived optics law replaces
that one type.

Light comes from what shines in the scene. A world with nothing in it that
shines — the lake's Earth has no sun — is lit by a lamp the viewer carries, and
the screen says that too.

## Running it

On the owner's PC, from the repository, in PowerShell or a command prompt. The
first build takes a while and the ones after it do not.

```sh
git fetch origin claude/e8f-orchestrator
git checkout claude/e8f-orchestrator

# the lake test, live
cargo run --release -p phys-program -- test lake rain_on_a_basin_stands_as_a_lake

# the beach under a tide, and a planet from a loose ball
cargo run --release -p phys-program -- test tidal_beach a_beach_under_a_tide_for_a_year
cargo run --release -p phys-program -- test accretion a_loose_ball_of_matter_in_orbit_becomes_a_planet

# the program's own worlds: earth (the default), galaxy, cloud, sun
cargo run --release -p phys-program
cargo run --release -p phys-program -- open galaxy

# what there is to open
cargo run --release -p phys-program -- tests
cargo run --release -p phys-program -- worlds
```

A test file with no test named runs all of it, and Tab goes from one world to the
next. To watch something started some other way, leave the viewer listening and
name it to whatever steps a world:

```sh
cargo run --release -p phys-program -- listen
PHYS_WATCH=127.0.0.1:7117 cargo test --test lake -- --nocapture          # sh
$env:PHYS_WATCH="127.0.0.1:7117"; cargo test --test lake -- --nocapture  # PowerShell
```

| | |
|---|---|
| drag left | go round what is in the middle |
| drag right | look about |
| wheel | nearer, further |
| W A S D, E Q | fly; up, down |
| Shift, Ctrl | faster, slower |
| Z C | roll, where nothing says which way is up |
| F | go to what is in the middle and stay with it; again to let go |
| Home or R, Tab | back to the start; the next world |
| Space, `.` | pause; one frame |
| `[` `]` | time slower, faster, in the program's own worlds |
| `-` `=` | fewer, more frames of the world a second |
| T | things where they are, or where the light arriving shows them |
| L, G | the viewer's lamp; the ground's cells |
| P, H, Esc | keep a picture; these keys; quit |

Speed goes with how far off the nearest thing is, so the same keys cross a
galaxy and a puddle. `[` and `]` do nothing to a test: how much time a frame
covers is part of what it tests.

`--shoot FILE.png` draws without a window, which is how it is checked where there
is no display; `phys-view --help` has the rest.

### From another machine

The world runs on one machine and the window is on another, over a VPN or a home
network. **On the machine with the simulation** add `--serve` and that machine's
own address, which for a VPN is the address the VPN gave it (`ipconfig` lists
them). No window opens there, and it goes on serving until Ctrl-C:

```sh
cargo run --release -p phys-program -- open earth --serve 10.0.0.2
cargo run --release -p phys-program -- test lake rain_on_a_basin_stands_as_a_lake --serve 10.0.0.2
```

**On the other**, with the same address:

```sh
cargo run --release -p phys-program -- connect 10.0.0.2
```

The other machine needs the same commit and no more than that. If both are
Windows, `target\release\phys-view.exe` copied across does as well, and
`phys-view connect 10.0.0.2` then needs neither Rust nor the repository. Two
builds that do not speak alike say so on the screen.

Until it is through, the window and the terminal say what is the matter:

| | |
|---|---|
| nothing is being served on it | the address is right and the other machine is not running `--serve` |
| no answer | the same, with a firewall in the way (Windows says nothing to a port that is not open), or the wrong address, or the VPN is down |
| another version of this program | build both from the same commit |

`Test-NetConnection 10.0.0.2 -Port 7118` in PowerShell asks the same without the
viewer.

Windows asks, the first time, whether to let `phys-view` through its firewall. If
it was refused or never asked, this lets in the VPN's machines and nobody else, in
PowerShell as administrator, with the VPN's own range of addresses:

```sh
New-NetFirewallRule -DisplayName "phys-view" -Direction Inbound -Protocol TCP -LocalPort 7118 -RemoteAddress 10.0.0.0/24 -Action Allow
```

- **One of the program's own worlds is kept.** It stands still while nobody is
  looking, and whoever comes next finds it as it was left, until it is stopped
  where it is served.
- **A test starts when somebody connects**, is stopped when they go, and starts
  again for the next. A test is not steered and cannot be taken up part of the way
  through. What it prints is in the terminal it is served from, and whether it
  passed is said on the screen.
- **A line that is lost is made again**, within about ten seconds of its coming
  back, from the same viewpoint. Shutting the laptop is the same thing.
- **One viewer at a time.** A second waits, and is given the world when the first
  has gone.
- **Nobody is asked who they are**, and what passes is not hidden by anything but
  the VPN. That is why the address has to be named: it opens there and nowhere
  else. Whoever can reach it can look, and can steer the program's own worlds; it
  runs nothing but what was served. Do not give it an address the internet can
  reach.

Scenes and not pictures go over the line, so the camera is as quick as it is at
home, and a slow line shows fewer frames of the world without holding it up. At
their most the lake and the beach send 50 to 60 kB a frame, about 1 MB/s at twenty
frames a second. The Earth and the galaxy send under a tenth of that from where they
open, and more on the way in: 45 kB a frame by the Earth's ground, and 120 kB deep in
the galaxy, the most measured. `-` asks for fewer.

The port is 7118 unless another is named (`10.0.0.2:9000`, both ends). `listen
--serve` does the same for anything run there with `PHYS_WATCH=127.0.0.1:7117`.

## What was decided in the building

**The machine with the world is the one that is connected to.** A world connects
out to its viewer, which suits one machine and not two: the viewer is what comes
and goes. `program/src/door.rs` stands between them where the world is, takes
worlds as a viewer would and viewers as they knock, and hands the one to the other
without reading what they say, so nothing in the engine or in a test is different
for it. Each end says it is there every two seconds, because a network that has
gone does not say so. A world opened a second time goes on with its one log of
inputs and its one camera (`Watched::Left`): it would else have forgotten the
first viewer's, which are part of what it is a function of.

**The sheet is the water wherever there is a sheet.** A sheet over a shore and
the planet's own sea stand at the same height, to under 0.1 mm on the tidal
beach's second frame, and the sea was drawn over the sheet. The picture looked
right and the pixel test said that taking the sheet away changed none of 1146
wet columns. The sea is now cut away over any ground with a sheet, by the four
planes that bound that ground, or it would stand over sand the tide had left.

**A coarse sheet is not drawn over a sea's bed.** Every piece of a shore has a
sheet, and one 235 km across is flat where the world is round: 2.1 km deep at its
corners.

**The ground under a sea is drawn at the bottom of it.** The engine's ground and its
sea are at the same height for now (`src/ocean.rs`, "The seabed is flat for now"), and
drawn so the two take turns from dot to dot: grey patches on the water, which looked
like waves or clouds and were neither. The first version put only the coarse ground at
the bottom, so the patches came as the camera did. Now all of it is, by as much as the
sea says it is deep, but for ground something has been said of: that has relief, or a
sheet of water over it, or is a piece of such ground or holds some. The world is asked
for its ground by how far the camera is from where that is drawn, so over 2.8 km of
water it is not asked for blades of grass.

**Water can be gone into.** The camera's speed is by how far there is to go, which is
to the nearest thing that would stop it. It was to the nearest thing of any kind, so it
came to nothing at the surface of the sea and nobody was ever through it. A surface
that can be gone through, of water or a drop or a haze, now never counts as nearer than
a twentieth of the way to something solid (`picture::PASSING`).

**Under water, all of it is seen by way of the water** (`picture::Under`, `under_fs`).
What is in it fades by what the water takes, more in the red, and has only the light that
is left at its depth. Looking up, all that is over the water is in a cone 97 degrees
across, where Snell's law puts it, and outside that the surface is a mirror. The eye
opens to what light there is, and where that is under a thousandth of the sunlight, the
viewer's lamp comes on: on this Earth, from about 200 m down. The bottom shows from a
few tens of metres off.

**Light bends going into water too** (`follow`, `through`). From each dot of the surface
the ray is turned by Snell's law and followed over the picture of what is solid until it
goes behind something, which is what it shows: so a bed looks nearer than it is, and a
stick standing in the water looks broken. The first version moved what was straight behind
aside by a rule of thumb. That turned it too far, by up to 0.16 radians, and lost a light
seen at a glancing angle altogether. Now it is seen to within 0.002 of where the law says.

**A drop of clear liquid shows what is behind it**, turned over, as a drop does: each ray
goes in at the front by the same law, across, and out at the back. Each of those has to see
what was drawn before it, so the picture is copied for each, and it is done for the 16
largest (`BENT_DROPS`). The rest are seen straight through.

What it costs is not known on a real card. On the processor that stands in for one here, a
picture 1200 by 750 nearly all of water took about 180 ms, where the rule of thumb took 47.

What these leave out, all of it on the plan (`PLAY.md` §7, "What is seen through clear
things"):

- **Ice and glass are drawn as solid.** Whether a lump of ice is clear or white is how
  its grains and bubbles scatter light, and the engine has no law for that yet: it is the
  optics law's to say (`program/src/optics.rs`).
- **What the picture does not hold cannot be bent into it.** The rays are followed over
  what is drawn straight on. Where one leaves the screen, as at the bottom of it when
  looking into water and round most of a drop, it shows the last there was; where it goes
  behind something nearer, what is beside that. A haze or another drop behind a drop is
  shown where it would be if it were far off.
- **From under water, what is over it is taken from the picture already drawn**, so a
  thing that is off the screen going straight, and would be on it by the bend, is not
  seen. Air and its colour are worked out along the bent ray and have no such edge.

**Detail is sent again when it can be had finer.** What a viewer holds is
remembered by how many times the node has been solved and how thinly it was sent.
Before, a node that is never solved kept whatever share it got first: the box
round the ball came as eight of its forty-eight members.

**Water fades in over its first 0.3 mm.** A film of 0.01 mm is really there in two
corners of the lake's patch, and an edge drawn at the engine's own `DRY` (1e-6 m)
made it look like a pool.

**Thin gas is drawn as haze, more of it than there is.** A cloud at 20 K is a
vacuum to look at. The screen says so.

**A steered world is told two sizes** (`Ask::detail_angle` and `Ask::resolution`):
how small a dot is worth sending, and how finely the ground is worth dividing.
With one number for both, either the ground stayed coarse or the scene held every
speck in the galaxy.

**The Earth's moon stays a body until somebody goes to it.** Made a node and then
left, it comes back at 2053 K where it was 250 K, when its detail is folded away.

## Checked by

`program/tests/door.rs` puts a network between two ends that can be slowed and
cut: the world kept between viewers, a line lost and made again to the same view, a
quiet line not taken for a lost one, a test run for each viewer and said to have
passed, and strangers and other versions turned away. Tried against eleven planted
defects.

What is left out of a picture is checked by drawing it with and without: the same to
the pixel looking twelve ways round from over the lake, from 27 places behind the
Earth as the moon goes out of sight, and down, out and round at the horizon from six
heights over an Earth with its sea and air taken off, `program/tests/watched.rs`.
A crowd is drawn three ways, everything, what is in sight, and in groups, at four
places going into a galaxy and three into a cloud: the first two the same to the
pixel, the third within what is said above, and the nearest thing and the one in the
middle the same in all. Every part was tried against planted defects, and the ones
missed at first are why it also counts what is drawn from far off.
What is seen by arriving light is held against formulas, in `program/tests/light.rs`: a
ship at half the speed of light, one that turns about, a star that goes out, a moon of a
turning world that flies by, two ships side by side at 0.3 c, a crowd each going its own
way, a piece that breaks off and a thing that was not there. Then against the pixels: by
the Earth's ground no more than 3 of 307,200 differ between the two ways to see.


`program/tests/watched.rs` opens the three tests of the done-when, draws them
off-screen and asks of the pixels what the decoded scene says should be there:

- the lake and the beach: every column a neighbourhood deep in water changes when
  the water is taken out of the picture, and no dry one does;
- the beach: a blue sky that is black without its air;
- the lake: in its deepest the camera is said to be under water, and as far as it is;
- the planet: loose with gaps first, then a round whole disc of the size its
  radius makes it, and orange, which is Planck's law at 1740 K.

`program/tests/under.rs` is about water from both sides: no dot of the Earth's ground
shows through its sea from 9 km up to 20 m, and it fills the screen from 66 m over the
bottom; flying down goes in, to the bottom and out again, and so does the wheel; a light
over the water is seen from under it where Snell's law says; and a light in the water is seen from over it where the law says, and by way
of a drop where a ray in and out of it comes from; what stands over water leaves no ghost
in it; and a stone is seen behind a drop of water and not behind the same of ice.

`tests/watch.rs` runs a world watched and unwatched and compares the saves byte for
byte, and `tests/view.rs` and `tests/viewing.rs` hold the seam.
