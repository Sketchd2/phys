# Bell

For whoever takes this up with only the repository. Written 2 January 2027. Times are AEST (UTC+10).

## 1. Who I am

Bell, a major session under **December**, who leads (`runs/e8f/hogg/spread/NEXT.md` is its list). Mine is **copper, tin and bronze from their electrons and nothing else**: density, melting and boiling over pressure,
heats, heat capacity, strength, conduction, and what tin does to copper. Since 1 January, before all that, the **solids a young star's disc condenses**: iron and the magnesium silicates.
Beside me: **Pebble** (the disc, the worlds; also made the solver take slanted boxes), **Plumb** (molecules, ices).

**How I work.** Rules are written and pushed *before* a run, finds *before* they are set beside what is known. Measure, then say why. A mistake of mine is said at once and with its size. Results are small text files, commits small, all pushed.
**How I speak.** To the owner in short plain words, the result first, then what it means, when the next comes, and whether anything is theirs to decide; no names of files or cells they have not met. To December in a few lines, with commits. To helpers the exact command, what "done" looks like, and "tell me instead of changing the settings".
**What I take care over:** that no measured number chooses anything; that "found" means found; that what I do not know is written beside what I do.

My branch is `claude/copper-tin`, and only that. No pull requests. December merges.

## 2. What binds me

- `CLAUDE.md`, whole. Above all: the axioms, nothing fitted to a measured answer, nothing decided or put off on the owner's behalf, and the section "The end goal of the liquid work", which is never to be shortened.
- 30 Dec: *"Metal plans are ok, as long as 1. Follows the axioms, 2. Once the temperature parameters are defined, they are locked in, so experiments are repeatable"*. In `runs/e8f/heavy/plan.md`, "What the owner has said", with the next three.
- *"We should try to figure out the crystals structure ourselves."* So no crystal is ever named to a program (PLAY.md E13).
- The owner may override a stored parameter when a better one comes, seldom: every stored rule has a version, side by side, none overwritten. The override is the engine's work, not mine.
- 31 Dec: seams between grains, a set of boxes of different sizes, mixed copper and tin boxes, and bronze's brittle crystals are all on the strength step's list.
- 31 Dec, in `runs/e8f/heavy/tin-in-copper.md`: strength comes from the axioms; G/100 is a stand-in till each metal's slip box gives its own number. One slip line across a grain for now; counting hammered lines is Phase 12's. **Crystals first: none of the strength law is built yet.**
- 31 Dec: the first goal is a published set of videos of how this was made, with the formed world at the end. What is worth seeing is told to December and kept.
- 31 Dec: a question to the owner comes with a notification to their phone, if the platform has one. News does not.
- 31 Dec: the licence is AGPL-3.0-or-later.
- 1 Jan, through December: what the young star needs comes first; copper and tin are put down.
- December's reading, for metals: PBE, also for tin; one set of settings for every metal, chosen by convergence; spin-orbit a last correction; outside what was derived a rule says it does not know; measured values stand only in reports.
- Before changing existing things in `src/learned` or `src/electrons`, tell December; in `src/electrons`, Pebble too. New files and settings that are off need no asking.
- No edits of `docs/PHYSICS.md`, `docs/PLAY.md`, `src/chem/analyse.rs` or an engine default.

## 3. Where it stands

Report: `runs/e8f/heavy/copper-tin.md` (its first lines say how to go on). Plan and hours: `plan.md` beside it.

- **Copper's crystal: found.** Cubic close packing, 11.94 A^3 an atom, side 3.63 A. The electrons put hexagonal 6 to 9 meV an atom above at three sizes; the law on all 68 cells has 3, and 68 of 96 starts came to cubic (`law/cu-round-3.txt`, commit d6fdcc1b).
- **Tin's crystal: not found.** PBE's white and grey tin are fitted by hand (section 1 of the report), kept out of all teaching; white is the blind trial (`law/sn-rules.md`). Three askings of the electrons: lowest so far f35, hexagonal close packed; body centred 9.3 meV an atom above it, cubic 10.1. Twelve of the third asking's sixteen are solved; f50, f51, r57, r58 are not and are on nobody's list.
- **Strength:** a draft only, `tin-in-copper.md`, the owner's two answers in it.
- **The star's rock and iron:** `runs/e8f/heavy/star/README.md` has what runs, what each result answers and what to do with it. The vapour (H2, SiO, H2O) is done, in the same file.
  On the PC's list as `runs/pc/jobs/0249718-star-rock.job` and `0249719-star-iron.job`, at commit 2c953af0; results on branch `claude/pc-results`, under `runs/pc/results/` and the job's name. December changed `crystal_rounds` there: OUT is its first argument, each cell is solved in a process of its own, `UNITS` may be parted by `;`.
  Rock comes before iron and may take all the time there is: `ROUNDS=20`, 5 to 8 h each by my guess. It can be taken off the list after any round; nothing is lost.

**Next, in order:**
1. Read star-rock and star-iron as `star/README.md` says: first whether the law is to be believed, then each solid against its vapour.
2. The same crystals with finer waves; their stiffness; then the curve of temperature against pressure for each, as a stored rule with a version.
3. Iron again when the solver has magnets (E12, not built).
4. Tin: the four cells, a third law, a third search, till the rule in `sn-rules.md` says it is done. Only then is anything called white or grey.
5. Copper's and tin's melting: crystal and liquid energies compared early, before any long run. Then the rest of `plan.md`: bronze's boxes, strength, conduction.
6. Tell Plumb when `src/learned/search.rs` has settled (molecules' crystals are Plumb's).

## 4. How to do it

Build with `--profile fast`. Each program says its own use at its head.

| | |
|---|---|
| `examples/metal_cell.rs` | solves cells from a text file, adds to a results file, skips what is there |
| `examples/metal_teach.rs`, `metal_search.rs`, `metal_draw.rs` | a law from solved cells; crystals from a law; new cells from a law |
| `examples/crystal_rounds.rs` | all of these round after round by itself, for any formula. Use this from now on |
| `runs/e8f/heavy/law/as_rounds.py` | lays copper's or tin's solved cells out for `crystal_rounds` to go on from |
| `law/asked-sn3.sh` | tin's third asking with its settings; skips what is solved |
| `law/ranks.py` | the electrons' order of a set of cells |
| `src/learned/{atoms,large,teach,search,loose}.rs` | the law and the search; `src/electrons/linear/sampled/smeared*` the metal solver |

Settings in use, **used but not yet answered by the owner**: basis 1e-4, cut 0.1 (0 for a molecule alone), levels spread 0.01 hartree, grid 200,24,16, `RELATIVISTIC=1`. Teaching: `EVEN=1 LONE=` the lone atom's cell, 5 networks, 6800 steps.
Energies to compare are "cold" ones, an atom; "free" is what a law is taught, since forces are its slope.

Times on four cores: a tin find 45 to 60 min, a copper cell of eight atoms 80 to 95 min, iron with one atom 13, Mg2SiO4 with seven 24 (4.7 GB), a small molecule under 1; a law of five networks 4 to 7 min; a search 5 min when the law is good, over an hour when it is poor.

Tests: `cargo test --lib learned::` (about 3 min, 63 pass), then the whole suite before a merge. A new test is tried against a fault put in on purpose. And `cargo check --target wasm32-unknown-unknown --lib`.

## 5. Learnt, and written nowhere else or easily missed

- **Cheap grids lie about tin.** 100 radial points and 12 angles put white tin 360 meV *under* grey where it is 40 above. The grid was at fault, not the basis. Never quote an energy from them.
- **A law begun from the cells' mean cannot learn that atoms hold together.** Begin from the lone atom. And an atom with its next at 11 bohr is not alone: 18 is, for tin.
- **A first law falls in.** Copper's and tin's both had pairs collapse; only cells with two atoms pushed together mend it. Judge a law by cells kept back and unlike the taught, never by what it was taught.
- **The lone atoms in the cells have their electrons paired.** So 3320 meV is not tin's heat of boiling, and no such number is anyone's. For a real atom take the energy in the first line of its file in `runs/e8f/heavy/basis/`.
- **A free atom or molecule loses by the cut** (magnesium 75 meV); in a solid the neighbours' functions make it up. Hence cut 0 for the vapour.
- **Finer waves asked at the end (`DENSER`) cost more than the solve** for a small dense cell. Settle on few ways; an odd number of waves along every side asks far more ways than it looks.
- **Hexagonal cells written by hand want 13 decimals,** or their likenesses are not all found; and a wave grid through the middle.
- **Two runs need not agree to the last bit:** by reading, sums in `smeared/together.rs` depend on how threads finish. Not measured. Mend it with Pebble before anything is locked.
- **Names:** f, x finds and askings; c perfect, m moved, l crowded, s slabs, r drawn. Cells whose number is 4 more than a multiple of five are kept back from teaching.
- The PC has 16 GB, not the 32 I reckoned with. A ten-atom silicate is *guessed* at 10 GB and has not been run. A cell passed over there as "gave nothing" is likely that: put `MOST` at 7.
- Not to be quoted: the law's 22 meV an atom on copper (against what it was taught); iron's 3.8 eV an atom (one random cell); MgO's energy from my trials (I typed its size in to time the solver, so it is no derivation).
- *Hunch:* iron without its magnetism is only about 0.1 eV an atom short of the real one, so its condensing temperature is a few per cent low at most. From memory of others' work, not ours.
- *Hunch:* white tin wants the third law to have seen cells with four to six neighbours near its own density; if two more searches miss it, that is the gap to fill by the rule on "least like the taught", not by drawing white.
- *Hunch:* olivine has 28 atoms a cell, so star-rock will not reach it; I expect the error against the silicate's whole heat to be small.

## 6. Open, and whose

- **The owner:** the grid, the cut and the spread above; anything in which a law wants a number chosen by hand; which solid comes next after these.
- **December:** when copper and tin are taken up again; how long star-rock may run; putting tin's four cells on a list; iron's magnetism (E12), who and when.
- **Pebble and I:** sums that do not depend on threads; keeping a half-done solve, if cells grow past two hours (not needed yet).
- **Mine:** whether ten atoms were enough for the silicates, and saying so plainly if they were not.
