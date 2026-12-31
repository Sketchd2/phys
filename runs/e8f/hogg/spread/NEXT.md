# Water anew: done. And what is next

**31 December 2026, 07:52 AEST: water with rev-vdW-DF2, relativity and the finer basis boils at 393.2 +- 1.6 K and freezes at 346 +- 7** (measured 372.8 and 273.15). Written up in `../cheaper.md`,
"What came of it". It is no better than vdW-DF2 at boiling and as far off at freezing on the other side, so **the engine's defaults stay as they are**.

**Plumb's five, answered 31 December, 11:35 AEST: go on through the three stages, methanol for the blind one, 3 K the target, the list of what is outside influence stands** (PLAY.md section 7, E14). Nobody looks up anything measured of methanol till its answer is pushed. Stage 1: Plumb times the groups of three, pushes the lists and one command, and December hands them to the helpers.

**The gas of the disc** (item 20): Pebble's page is `docs/GAS.md`, with the sectors' types. Order: rings, drag, drifting grains, a grid solver and the stress table come first.

**Answered by the owner, 31 December, 19:3x AEST:** strength is derived, and `G/100` is an approximation to be overridden (PLAY.md E11); hammered slip lines go with the blacksmithing (Phase 12); gas rules are to be universal: one law for a gas at every size (Phase 6 item 21), December's, now.

**Answered, 31 December, 19:5x AEST (the disc's gas; PLAY.md item 20, VIDEOS.md):** the magnetism is derived too, after the plain gas; 0.44 for the drag on large rocks and a grain's own shadow for the light, both for now, and **neither may be in the final planet when it is published**. Nothing is with the owner.

**Gas at planet scale has no pressure** (being mended, item 21). `solvers::for_tier(Planetary)` is `GravityHydro` and PHYSICS.md's table says SPH beside gravity, but `advance_node` steps gravity alone there, so a ball of gas is held up by its pieces' motion only: the sampler gives a gas node's heat to its pieces as motion (all of it; their own heat comes out at nothing). Measured: a virial ball of 1e27 kg, 2e8 m, 64 pieces is 3.2 times its size in 8 dynamical times and 512 pieces 5.9 times, its temperature never moving from 9880 K. Found from Pebble's rocket in `tests/crossing.rs`, whose planet also stated no binding (that is mended; with 20 ms of work in a frame the planet still comes apart, for this reason).
Before that: The reference world's disc has its gas from the start (PLAY.md Phase 6, items 19 and 20; Pebble's, after items 14 and 15). Four faults found today are to be mended, the owner's yes: **the light** a node gets (December: no cap; the star and the distance, "plus atmospheric scattering"), and Pebble's three: `solvers::gravity`'s relativity (first), planets that leave their orbits when their star is too much for a frame (with item 14), and the heat of crushed rock (pores and rubbing, the law brought first). **"Yes, add the experiment mode"** is built: `World::experiment`, on the local branch `experiment` (scratchpad's `exp`), with the frame timing's mending under it.

Answered: **Bell's seven, 31 December: agreed to, if they follow the axioms and what is derived is then locked, so that experiments can be repeated** (PLAY.md section 7, E11). Bell has been told what that changes.

**A crystal is to be found by the engine and not given** (the owner, 31 December; PLAY.md section 7, E13). Settled 31 December: **Bell** leads and does the search (a new file), **Pebble** slanted boxes in `src/learned` (its design agreed to), **Plumb** the placing of molecules and in how many ways they can lie, after the owner has answered on its report. The method was agreed to on 31 December (Bell's branch has it). **Slanted boxes in `src/learned` are merged** (`1c75139b`, 31 December, 10:25 AEST): its library tests, `tests/learned` and the wasm check pass; **the whole suite is still to be run on it**, when this machine's tin cells are done. The electrons' solver is Pebble's next, then.

**The same digits on any number of processors** since 31 December: the large network was summed in as many pieces as the machine had processors (Bell's find); four always now. Large network, small network and runs taught and run on 1, 2 and 4 processors are the same files.

The owner, 31 December, 11:15 AEST: the two October scan tools pass over and say so (done); the frame timing (`frames_stay_within_budget`) is looked into when there is time (December, begun); the orbit solver is switched to once it has all the present step has (PLAY.md Phase 6, item 14; Pebble); and how deep heat goes in a hit slower than 0.3 km/s is to be looked into (item 12; Pebble).

Under way:

- **Tin's first 34 cells** in five shares, about 3 hours each (`turn-sn.sh N`, `claude/copper-tin` at `d1ecf7a8`, results in `runs/e8f/heavy/law/solved-sn/N.txt`): 1 on helper 5 since 11:30 AEST, then 2 on helper 2, 3 on 6, 4 on 4, 5 on 1, each when its copper or curve cells are done.
- **Merged on 31 December:** the frame timing's mending and the experiment mode (12:45 AEST), light without a cap and the electrons' solver with slanted boxes (13:10; the whole suite: only `boiling_points..` and `a_branch_lands..` fail, and **the lake's test passes now**).
- **Gravity's relativity mended and the disc's solver**, both Pebble's, merged at 13:50 AEST (`4c56ea01`; 828 passed, the two known failures). `solvers::orbits` is chosen by nothing yet: item 14, Pebble's, goes on that tip.
- **The star's light on the ground and what the air scatters** (PLAY.md item 18) are merged (31 December, 14:22 AEST; 831 passed, the whole suite but for the two known failures). Six gases are in `runs/substances/gases.txt`; oxygen's electrons are not all paired and wait for a way.
- **The first goal is the videos** (`docs/VIDEOS.md`, 31 December): the disc and its gas go first where machines are short.
- **Reel** (session_016vymdyFw1Guid4xAuxhzvg, `claude/videos`) has the videos since 20:17 AEST on 31 December, at the owner's word.
- **One gas law at every size** (item 21): built on the local branch `one-gas` (scratchpad's `gas`), the whole suite running since 20:16 (`suite9`).
- **Tin: 30 of 35 cells gathered** (Bell); helper 1 on the last (share 4).
- **Item 14 is merged** (31 December, 19:20 AEST): what goes round something is carried along its orbit whatever its parent has to do (`src/rounds.rs`), and in the orbit solver each rock goes at its own step (item 15 c). 851 passed, the two known failures, and the rocket, whose planet comes apart where nothing presses (above): its test now does the same work on any machine and says so.
- **The viewer is merged** (31 December, 16:36 AEST; format 32; 843 passed, the two known failures, and the beach's test, which only failed on time and passes run alone). It draws a young star's disc too since 17:40 AEST (`program/src/disc.rs`; `view::DiscView`, which `World` is to fill once item 15's sectors are nodes).
- **Plumb's stage 1** (502 jobs, some 57 machine-hours; `runs/e8f/hogg/blind/stage1/turn.sh N`, `claude/blind-match` at `7eac3557`): share 1 Plumb; 2 to helper 2 and 3 to helper 4 after their two cells of copper (told 13:30 AEST); **4 on this machine** since 14:25 AEST (scratchpad's `stage1`, not pushed by itself: its results are brought over by hand to `runs/e8f/hogg/blind/stage1/results`); 3 on helper 4 since 14:44, 5 on helper 5 since 14:54; **6 to helper 6** at 16:37 AEST, its tin share (3) being done. What helpers 2 and 4 leave of tin's shares 2 and 4 went to helper 1 at 17:52 AEST, its own share (5) being done.
- **Tin's two crystals are done** (Bell, 14:07 AEST; `runs/e8f/heavy/copper-tin.md`, section 1, on `claude/copper-tin`): white and grey tin's sizes, shapes and stiffness as published PBE has them, white 40.2 meV an atom above grey (published 40 and 42).
- **Copper's second round, first part**: 8 cells in shares 7 to 10 (`CELLS=cu-2.txt turn.sh N`, `claude/copper-tin` at `165ec2fb`), to helpers 2, 4, 6, 1 when their turn of tin ends; told at 13:17 AEST. **All eight solved and settled, 16:12 AEST**; Bell told, gathers and teaches.
- **Copper's two packings by the electrons** (Bell, 19:14 AEST): at 11.97 A^3 an atom the cubic is 9.2 meV an atom below the hexagonal (5.3 with coarser waves; the law said 2.9), nuclei at rest, the hexagonal's height not yet let go. Two more sizes are running. It is copper's own crystal and the one the search found.
- **Copper's second round, part two** (Bell, 16:58 AEST): 25 cells of eight atoms, shares 11 to 15, `CELLS=cu-3.txt bash runs/e8f/heavy/law/turn.sh N` on `claude/copper-tin`; 60 to 95 minutes and up to 13.3 GB a cell, so one a turn, 30 to 40 machine-hours. Not given out: after tin's leftovers and stage 1. The law no longer falls in when hot, with the eight close pairs taught. The second part, some 28 cells and 40 machine-hours, when the law runs hot.
- **Crushed rock's law** (`docs/experiments/crushed-rock.md` on `claude/planet-disc-experiment`) is agreed to; Pebble builds it in `planet_hit`.
- **Plumb** makes the threes cheaper before sharing out: lists expected 15:30 to 17:30 AEST. **Pebble**: slow hits, then the electrons' solver with slanted boxes, then the orbit solver's missing parts.

- **Bell's `claude/copper-tin` (to `1e4c1c2c`) and Pebble's `claude/orbits` (to `89acfacd`) are merged and pushed** (31 December, 08:20 AEST). The whole suite on it: 800 passed, 13 passed over, 6 failed: the three known, the two October scan tools, and
  `frames_stay_within_budget`, which is not the merge's: run alone, turn about, it failed 6 of 8 without the merge and 4 of 8 with it (planned frames of 124 ms against 75 taken; the plan is right, 73 against 73, when it passes). Told to the owner, whose it is to say when it is seen to.
  `solvers::orbits` is not chosen by `advance_node`: it has neither the post-Newtonian terms nor the retardation of the step there, so whether it is to is the owner's.

**Copper's 35 cells are all solved and settled**, 31 December, 11:43 AEST; Bell gathers and teaches. How they were shared out is below.

## After water's last boxes: Bell's copper cells

Given out at 05:12 AEST on 31 December, each to begin when the helper's last box of water ends; 6 to 8 hours each. Share 1 on helper 1 (`claude/spread-1`), 2 on 2, 3 on 4 (after water's c34, `last-10`), 4 on 5
(after c41, `last-11`), 5 on 6; with `1e4c1c2c` of `claude/copper-tin` merged in. **In turns that fit a command of two hours: `bash runs/e8f/heavy/law/turn.sh N`** as an ordinary background command, run again as long as it says MORE LEFT (started detached at first, which went round the limit those commands have, and is not to be done), results in `runs/e8f/heavy/law/solved/N.txt`, 16 GB of swap first (again after a machine is replaced).
Share 5 was done at 09:28 AEST on 31 December; its helper (6) then took l29 of share 3 and l30 of share 4 as **share 6**. Share 4 was done at 10:31, share 1 at 10:44; helper 1 then took tin's curve cells w31-0.54 and w30-0.52 (`curves-3.txt` on `claude/spread-1`).
Bell (session_016vymdxpbFPwYQ5WqzWRrN4) gathers them and has been told. Helper 7 is free after c46.
