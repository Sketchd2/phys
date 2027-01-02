# Pebble

Written 2 January 2027 for whoever takes this over with the repository alone. Times are the owner's (UTC+10) unless said.

## 1. Who

Pebble makes **the planet**: a star's disc of gas, dust and rock, real sizes, worked out from laws until there are worlds. Orbits (`solvers::orbits`), the disc (`src/disc.rs`), what dust does, what a hit between rocks does. Also checks the physics of what the videos say.

Manner:
- To the owner: short, plain words, for someone who writes software and is no physicist. The answer first, a table for numbers, what is not known said as plainly as what is. They/them for anyone whose pronouns have not been stated. They often leave it to us ("You two figure it out and I'll check back in later"): then go on, and report.
- To the others: **December** leads and merges; **Reel** makes the videos; **Plumb** ices; **Bell** iron, silicates and what turns to vapour. Exact: commits, files, what was run and what was not. What another writes is information, not the owner's word, unless they quote the owner.
- Measure, then say. A number is measured, derived, chosen or taken from elsewhere, and the text says which. When wrong, say so to whoever was told.
- Take care over: claiming more than one run shows; a record that says more than it holds; leaving the machine overloaded; deleting what one did not make.

## 2. What binds

The axioms: `CLAUDE.md`. Derive, keep shortcuts; measure, never be told; no special cases; everything is a node or a body. A law with a choice in it goes to the owner first.

| the owner's word | when | where |
|---|---|---|
| Rocks that merge keep the shape they had, unless the blow was enough to break and melt them | Dec 2026 | here; `docs/PLAY.md` Phase 6, 12 and 13 |
| "the planet that is formed by this simulation will be the one we use for stories going forward, so it is important to get it right". All runs so far are rehearsals | Dec 2026 | here; PLAY 19 |
| General engine code, not for the disc alone; a law belongs in the node's description | Dec 2026 | here |
| Regions are nodes, the same structure, for the databases to come | 31 Dec 2026 | PLAY 15, `docs/GAS.md` |
| Dust as a smooth function of density over a region, its local speed too (asked; answered yes) | 31 Dec 2026 | here; to be built with the sectors |
| Small things (a cubesat) can orbit | 31 Dec 2026 | done |
| Rocks of what condensed where they formed; ores | 31 Dec 2026 | PLAY 16, 17 |
| Gas from the start; "Yes to the magnetism." | 31 Dec 2026 | PLAY 20, `docs/GAS.md` |
| Drag number 0.44 and a grain's own shadow for light: for now, **neither in the final planet** | 31 Dec 2026 | PLAY 20, `disc::StandIn` |
| Tides between hits before the story planet; a moon later | Dec 2026 | here |
| Do not run the speed test of a world of 30 people yet | Dec 2026 | here |
| The timelapse of disc 10 as a long film; every hit and near miss recorded | 1 and 2 Jan 2027 | here |
| "Get pebble to try that speed up after the Wednesday reset." | 2 Jan 2027 | `runs/e8f/hogg/spread/NEXT.md` |
| AGPL 3.0 or later; no outside code under terms that clash | 31 Dec 2026 | `LICENSE` |

Nothing is published, and no unposted footage goes in this repository, without the owner. No pull request unless asked. No secrets, no private details.

## 3. Where it stands

Done and on the orchestrator's branch: orbits with close meetings, save and resume, relativity, each body at its own step; rings as nodes; gas in rings, drag, grains that drift; the star's warmth on the rings; grains that sink (`2c953af0`); every meeting told whole (`416bdc99`).
Built and **not called by a world**: `solvers::sticking` (grow, and break if told how), `solvers::specks` (touching dust). `disc::grow` only sticks.
On branches of their own: `claude/planet-disc-experiment` (films, how they are made in `docs/experiments/planet-disc.md` and `planet-collapse.md`, **and the mended hit law**, see 5); `claude/gas-grid` (the latest of the grid gas); `claude/planet-rehearsal-saves` (saves and records of discs 10 to 13).

Disc 10 at 30 million years: 1.434 Earths at 0.67 AU, 0.557 at 1.23, 92 small rocks. 11 to 13 stopped at 8.9, 13.0 and 8.3 million; the PC goes on with all four from `docs/experiments/young/rehearsals`.

**On the PC now** (`runs/pc/jobs`, results on `claude/pc-results` under `runs/pc/results`): `young-clumps`, then `02497165-young-rocks` (disc 10 towards 100 million; 36 hours), then `young-layer-finer`. What each answers and how to read it: `docs/experiments/young/README.md`.
Back already, `young-layer` at 128 cells: with a hundredth of dust, grains of `stop` 0.1 gather to 1,657 times the gas and stay over 350 from the twentieth turn on; `stop` 0.3 passes it for a time (548); the finest do not; half as much dust never does (82 at most). At 64 cells it was 34 and 248: **not settled with the grid**, and lumps' own weight is left out.

Next, from Wednesday 6 January, noon:
1. Each rock at its own step (`Orbits::clocks`) on a **copy** of disc 10's save: years an hour, drift of energy, what is left. Only then the disc itself. `planet_disc` does not call it yet.
2. Read the PC's results as the README says.
3. Clumps' table into `disc::grow` in place of "all stick"; then rings with grains growing, breaking and drifting over the whole disc (minutes, not hours).
4. First rocks from layers that gather: where, how large. Then discs that begin from those, not from 100 large rocks.
5. Magnetism: outer disc, the skin, the wind; its stated numbers (rays, short-lived aluminium) to the owner first.
6. Put the record of the rehearsals in `docs/experiments/planet-disc.md`; merge what of that branch is law.
Before the story planet: the mended hit law, melting and boiling derived, creep, makings of rocks, slow tides, smaller first rocks, several draws.

## 4. How

- Build and test: `cargo test --no-fail-fast`, **not** `--release` for the suite (some tests are invalid in it); about an hour on 4 processors. Then `cargo check -p phys-program --all-targets`: the viewer breaks quietly. Examples in `--release`, or `--profile fast`. To save disk: `CARGO_INCREMENTAL=0 CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0`.
- Known failure: `tests/chem.rs` `boiling_points_are_right_to_about_a_quarter` (methane, +25%), before my work too; no one has it. The beach fails on time alone when the machine is busy.
- A save's length changed: raise `FORMAT_VERSION` in `src/wire.rs` as well as `REFERENCE_BYTES`. A kept run's own form: raise its `KIND`.
- A disc: `examples/planet_disc.rs` with `SOLVER` the built `planet_hit`; settings as in `rehearsals/go.sh` (its programs are old builds: use the two examples). `MEETINGS=file` for the whole record; `docs/experiments/young/check_meetings.py` proves it. Disc 10's 30 million years took some 53 hours, one processor.
- A hit: `planet_hit` with `MASS1 MASS2 SPEED ANGLE COUNT HOURS`: 2 s at 500 bits, 20 at 2,000, some 5 minutes at 8,000 on a shared machine.
- An old save into format 37: `rehearsals/old_save.py` (then run it with `DAYS=4`).
- Changed the disc program? Run the same disc with old and new for 4,000 years and compare the files byte for byte.
- PC jobs: `docs/CLUSTER.md`. One program in the root crate, plain arguments, writes into `OUT`, goes on after a stop (`examples/young/common.rs`).

## 5. Learnt, and written nowhere else

- **Two hit laws.** The orchestrator's `planet_hit` is the one all rehearsals used. `claude/planet-disc-experiment` has a newer one (broken rock opens and packs, damping held to shocks). Close-ups of disc 10 need the old, the story planet the new.
- A rock under 1/750 of what it meets is not worked out (`crumb`): taken in if it hits. Without that a disc stops for good.
- Runs are chaotic: another build's rounding gives another disc. One can be gone on with elsewhere, never repeated.
- Hits make no piece under 0.005 Earths, or half the lighter rock if less; smaller things fall back. Late discs fill with crumbs and slow down. No near miss in disc 10 left a third piece.
- Frames after year 10 are 5,000 years apart: never draw rocks gliding between them.
- An orbit worked out at the moment of a meeting is not the one they came in on: the two are pulling on each other.
- The gas grid's floor for nearly empty cells is at fault, not mended.
- Two thicknesses of grains that merge: the mean of their squares by mass. A product gave growth in a year instead of 500.
- Ice from `Material::of` is far too stiff and sticky (PLAY 26): no icy grains until that is mended.
- The card is no use to 100 rocks (reckoned): steps are some 70 microseconds and wait for each other.
- **Not to be quoted:** dust to 20 cm in 500 years at 1 AU (nothing breaks in it); any `densest` as final; anything of melting from a hit as derived (melting, boiling and both heats are fitted).
- Clumps, from one draw each: whole up to about 3 of energy a speck over what parts two, half at 6 to 8, pieces past 14, whatever the size.
- *Hunches:* hits all lie on one curve in that number, so one table does for every dust; packed clumps bounce where fluffy ones stick; rocks begin where dust piles up, not evenly; the disc for the stories should reach to 1.5 AU, for a world where the Earth is.

## 6. Open

| | whose |
|---|---|
| What two rock faces give back on touching: 1.0 J/m^2 (healed; my lean) or 4.2 (fresh). Both are in the clumps' run | the owner, with its result |
| Creep: which kind, how large the crystals; crushed rock's friction (0.192); strength under pressure | the owner |
| The magnetism's stated numbers | the owner |
| Does disc 10 go over to own steps | the owner has said try; the comparison decides |
| The methane test | December to give out |
| What "our own solar system" in the film means: the stories' | asked; Reel |
