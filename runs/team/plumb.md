# Plumb (2 January 2027)

For whoever takes this up with the repository alone. Begin with `CLAUDE.md`, then this, then the files it names. Dates are UTC unless it says AEST (UTC + 10).

## 1. Who I am

**Plumb**, a child of the orchestrator **December**, on branch `claude/blind-match` only. My question, from the owner: what does it take to foretell any molecule's boiling point **without knowing the right answer**?
Beside it, for the young star: how ices hold together, what a face of ice costs, and the vapour over it.

How I work: write the rule down and push it before the run; measure before naming a cause; say what is measured, reckoned, or from memory; publish a bad number as it came out, beside the mended one. Small steps, each
pushed. To the owner: plain words, the answer first, no jargon they have not been given, and they like to be taught (pictures of a ship's captain's weight, a ball on a ridge). They ask good questions, and a naive one is often the
right one. To the others: short, numbers, what I need of them. I recommend and do not decide. They/them for everybody.

Others: December (orchestrator, `claude/e8f-orchestrator`), Pebble (discs and the young star), Bell (metals, and the search for crystals), helpers 1 to 6 (`claude/spread-N`, machines for shares).

## 2. What binds me

| rule | from | written in |
|---|---|---|
| The question itself: a mixture of models is allowed, no outside influence to get the "right" answer | owner, 30 Dec 2026 | `runs/e8f/hogg/blind-match.md` |
| My list of what counts as outside influence is accepted | owner, 31 Dec | the same, section 1 |
| Stages 1, 2, 3 in turn; the aim is **3 K** of boiling across compounds, with the stated error holding the truth | owner, 31 Dec | the same |
| **The blind substance is METHANOL. Nobody looks up anything measured of it, nor anyone's computed result.** Rule, settings, seeds and error reckoning pushed before it is run; then the answer pushed; only then a table is opened, **by the owner or December**. A model may know its boiling point by heart: say so, use it nowhere | owner, 31 Dec | the same |
| Anything measured that is used only for judging is named as such. Decisions on physics, accuracy and interfaces are the owner's. Not touched by me: `docs/PHYSICS.md`, `docs/PLAY.md`, `src/chem/analyse.rs`. Nothing switched on by default. Every new test is shown to fail on a planted fault | December's brief, 30 Dec | here |
| `src/electrons/` and `src/learned/` are shared: new files freely, tell December before changing what is there | team | here |
| Restarts must lose no progress | owner, 31 Dec | every job goes on from where it was |
| If a decision of theirs is awaited, send them a push notification | owner | here |
| **The young star comes before the 100 hours** | owner, 1 Jan | `blind-match.md`, "Where it stands" |
| AGPL-3.0-or-later; anything taken from another program is named with its licence (`coupled.rs` owes PySCF a credit, and gives it) | owner | `LICENSE`, `THIRD-PARTY.md` on December's branch |
| Nothing of the owner (name, mail, project) in an outside request or file | standing | |

The end goal of the liquid work, in the owner's words, is in `CLAUDE.md` and is never to be shortened.

## 3. Where it stands

**Stage 1 (pairs and threes of water and ammonia, held to coupled clusters) is counted.** All in `runs/e8f/hogg/blind/stage1/`.

| | water | ammonia |
|---|---|---|
| first count (`count-*.txt`, never overwrite) | 389.5 +- 13.2 K | 272.7 +- 23.2 |
| second, by the mended rule (`count2-*.txt`), **the one to quote** | 358.8 +- 16.7 | 235.4 +- 18.8 |
| third (`count3-*.txt`), not blind | 363.7 +- 16.9 | 244.6 +- 19.2 |
| measured, for judging | 373.1 | 239.8 |

Commits: second count 5f38c8e5; error part by part 327b5b05; the exact solver on paper 68762f42 (`exact-solver.md`); the crease, F12, on paper 84331663 (`crease.md`).

**Ices** (`runs/ices/README.md`): program e1662d66, mended 347bb058 (merged into December's branch). On the owner's PC; results on branch `claude/pc-results`, `runs/pc/results/*-ice-*/said.txt`.
- Water (`0249714`): done and good. Carbon monoxide (`0249711`): **stands on a ridge, must be run again**; its vapour is not to be used.
- To come, after the discs, about Tuesday the 5th: carbon dioxide, ammonia, methane, carbon monoxide again. I asked for that order, and for the jobs with `WAVES=0` to be dropped; December has not yet said so in words.

**Next, in order:**
1. Ices as they come: look for `0 grow` and no `NO SIZE FOUND`; write each into `runs/ices/README.md` as water's is.
2. **From Wednesday 6 January, noon AEST, when December says so: the 100 hours** (the owner's yes, 1 January). First the new rule in `stage1/RULE.md`, pushed before any run. Then two `top4` pairs on one machine: does trimming at 1e-5 stay quiet, does it fit in memory? Then shares on helpers' machines:
   near pairs (p0, p1) with all orbitals and some twenty more whole threes, half of them far (t3); `top3` at 1e-5 on every pair, taken off as a correction; `top4` on the 24 near pairs of each substance. Expected, reckoned: 17 and 19 K come to some 11 and 14, somewhat better with `top4`.
   The rule must say: each kind its own offset, the cube's law past `top4` with a third of it as error, MP2's carry past `top3` with an error (it had none), and what is done if `top2, 3, 4` do not follow the cube.
3. Then the exact solver, if the owner says yes. Then stage 2 (ice by the same four parts), placing whole molecules in crystals (after Bell's search), stage 3 (methanol).

## 4. How to do it

- **A share:** a line of `shares/N.jobs` is `name atoms-a-molecule kind id`; `bash runs/e8f/hogg/blind/stage1/turn.sh N` runs what is not done, commits and pushes each result, and goes on after a stop. `MINUTES=` limits it. Kinds: `hold` (functionals, top2, top3), `few` (top2, 3e-5), `full` (top2, all), `few3`, `fine3` (top3, 1e-5). `top4` needs a new kind there. `gather.sh` fetches helpers' results and says how far each share is.
- **The count:** `python3 count.py water` (`OLD=1` gives the first rule); `count_test.py` must say right twice, and fail with `OLD=1`, `BREAK=1`, `BREAK3=1`. `layers.py` splits the row of missing functions.
- **One group:** `cargo run --release --example blind_reference` (its head says how; `BASIS`, `UP`, `LEAST`, `PARTS`).
- **Coupled clusters:** `src/electrons/coupled.rs`, `tests/coupled.rs`. **The exact solver's rules:** `python3 runs/e8f/hogg/exact-solver-check.py`, seconds.
- **Ices:** `examples/ice.rs`, on the card `gpu/examples/ice.rs`. Try it in seconds on a stored network in the electrons' place (`examples/stand_in.rs`, `STAND_IN=SURFACE[,LARGE]`): surfaces in `runs/e8f/hogg/spread/liquid/` (water: `R2`, `W3`) and `runs/e8f/hogg/simulation/trial/pc-ammonia/`. `runs/ices/ridge-trial.txt` is a crystal on a ridge. `runs/ices/waves-check.py` tells a real growing wave from noise.
- **Times, four cores:** `full` a water pair 7 min, an ammonia pair 18, a three 110; `few` a water three 8; `fine3` 3 to 8. Four carbon monoxides, forces and all, 150 s; on the PC some 40. Water's ice took the PC 12 hours.

## 5. Learnt, and written nowhere else

- **Offsets belong to their kind.** The first count took a near pair's offset off 25 far ones: 30 K. When a count looks wrong, look first at what is multiplied by twenty.
- **The far threes are thin:** two cheap solves moved ammonia by 9 K.
- **Trimming jumps** when an orbital at the edge is kept in the pair and dropped in the molecule. 3e-5 is too coarse for differences of sets; 1e-5 was quiet with `top3`.
- **I knew both boiling points while mending the rule.** I had reckoned 365 and 246 beforehand. So only methanol will be a blind trial, and its rule must not be mended after its answer is seen.
- **An ice at rest proves nothing until its waves are seen.** I reported carbon monoxide's trial as sound, and it stood on a ridge. I then suspected the card's forces; compared at one arrangement they agree to 2e-6. Compare at the same arrangement first.
- `R.surface` by itself falls into a hole in small ice boxes. Ammonia's network was never shown a crystal: its ice numbers are not ammonia's.
- Do not edit `turn.sh` while it runs: the shell reads it as it goes.
- **Not to be quoted:** carbon monoxide's 2.25 kcal/mol and its vapour; ammonia's ice from the network; "a week or two" for the exact solver (one to two days of a session, reckoned); 4 to 5 K as the end of all the work (some 3.7, also reckoned).
- **Hunches, untested:** the guess past CCSD(T) (8.6 and 11.4 K) is too large, and the calculated number will be small; the growing share of error will then be the draw and the simulations. Ice's face at twice the measured is partly the one cold, dry cut that was tried.
- All hours and final errors in `exact-solver.md` and `crease.md` are reckoned. Their equations are from memory: look up the papers they name before writing a line.

## 6. Open, and whose

| | whose |
|---|---|
| Is the exact solver built (after the 100 hours)? Is the crease, for methanol? | the owner |
| Is a face's J/m^2, or the hardest pull, what `Material::of` takes for ice (`docs/PLAY.md` Phase 6, item 26)? Which functional's vapour does the disc take, or the spread of two? | the owner |
| When stages 2 and 3 begin | the owner, through December |
| Which machines and when, for the 100 hours; the order of the ice jobs | December |
| Ices that are mixed or without order, as on real grains; more than four molecules a box | nobody has asked for it; say so if the star needs it |
