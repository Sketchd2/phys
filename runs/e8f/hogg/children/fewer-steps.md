# Fewer steps (2026-12-26)

Branch `claude/e8f-orchestrator-fewer-steps`. Boxes of `surface/hundred/`: w37 (liquid), w29 (squeezed), w22 (thin), w33 (ice), and one that is
not water, four CO2 in 12.6 bohr (`c4`, in `fewer-steps-boxes.txt`). `partner/df2`, `TOL=1e-7`, four cores, no card.

**In short: a box of eight waters takes 10 to 13 coarse steps where it took 22 or 23, and four CO2 take 10 where they took 27, to the same energies. Three full visits as
before (one box in five made a fourth). One visit fewer is possible and is a proposal, off: it moves energies by up to 7e-7 Ha and leaves the forces as they were.**

## Before and after

One solve at a time on this machine, both arms on the code as it was when the session began. **Dispersion's grid is 10 by 5 in every run here**
(`NL=10,5`): at its own size it takes minutes a visit without a card. A visit is therefore cheaper here than it would be, and the steps and visits carry over
to another machine where the seconds do not.

| box | coarse steps before | after | visits before | after | solve before, s | after, s |
|---|---|---|---|---|---|---|
| w37 | 23 | 13 | 3 | **4** | 390 | 354 |
| w29 | 23 | 11 | 3 | 3 | 399 | 315 |
| w33 | 23 | 11 | 3 | 3 | 417 | 305 |
| w22 | 22 | 10 | 3 | 3 | 223 | 170 |
| c4 | 27 | 10 | 3 | 3 | 118 | 87 |

After merging the other sessions' work:

| box | coarse steps, old start | molecules | visits | solve, s, old start | molecules |
|---|---|---|---|---|---|
| w37 | 20 | 13 | 4 and 4 | 347 | 277 |
| w33 | 19 | 11 | 3 and 3 | 353 | 228 |

(Here the old start has item 4 below, which is why it takes 19 and 20 and not 23. A coarse step is about 7 s, so eight fewer are worth some 55 s of w33's 125: the rest is the machine's
speed wandering. Trust the counts.)

**w37 is the exception.** It sits on the edge of the tolerance: over seven variants of this work, old start and new, its third visit said between 9.4e-8 and 1.19e-7 was
left where 1e-7 was asked for, in no order with how far the coarse steps went. The old code fell on the near side and stopped, 4.9e-8 Ha from the 1e-9 answer; the new
one makes a fourth visit and is 7.7e-9 from it. On the PC, where a visit is worth nine coarse steps, such a box gains nothing or loses a little.

## The second round: the step's own cost

On the PC (0148) the counts carried over and the seconds did not: the new step's `purification` was 2 to 5 s where the plain step's is 0.3. **It was not the whole diagonalisation**, or
only its smaller part: all of one, with its orbitals, is 0.5 s on the PC (0145), and was 0.2 of the step's 0.95 s here. Each lone molecule had been given **the card**
for its own matrices, so each step made some 40 round trips there, one molecule after another, for fields that are ten milliseconds' work. This container has no card, so it never
showed here. That the card is where the PC's seconds went is what is left after the diagonalisation, not something I could time.

- **The molecules' fields stay on the processor**, a molecule to a thread and not every thread to each molecule in turn (`linalg::alone`).
- **The occupied orbitals are followed**, as in the plain step. The mixing of empty orbitals is by the levels of the last whole diagonalisation: one a solve.
- The lone molecules' first solves are 0.4 s here where they were 3 (4 to 5 s on the PC).

| here | step's matrices before, s | after | of that, orbitals | molecules' fields | coarse steps | visits |
|---|---|---|---|---|---|---|
| w37 | 0.9 to 1.0 | 0.5 to 1.0 | | | 13, as before | 3 (4 before) |
| w29 | not timed | 0.6 to 0.9 | 0.12 (0.37 the first) | 0.35 to 0.65 | 11, as before | 3 |
| c4 | 0.5 to 0.8 | 0.4 to 0.6 | | | 10, as before | 3 |

(The machine ran a fifth to a third slower in the later runs, by the Coulomb lines, which nothing here touched.) Energies: c4 3e-11 Ha from before, w29 7e-9, w37 2.6e-8, which stopped a visit sooner. c4's forces are 4.3e-6 from before, within
what `TOL=1e-7` leaves. `PHYS_PROFILE` now says each step's two parts, so the PC's next log answers the question above. **The gain on the PC is not measured.**

## What was wrong

- **The first steps built the molecules.** From the free atoms' densities the first commutator is 0.9 and takes eight steps to reach 1e-3. The
  same molecules stand in every box, and each alone costs hundredths of a second a step.
- **The going the wrong way was the same thing again.** A plain step fills the levels of the field from before the electrons moved, and
  overshoots. Nearly all of that answer is inside a molecule.
- **DIIS weighed the wrong thing.** A commutator's size is mostly orbitals at hundreds of hartree, which hardly mix.

## What was done

1. **Start from the lone molecules** (`Settings::start = Start::Molecules`, `src/electrons/linear/fragments.rs`). Two atoms are one molecule where Pauling's bond order
   from their covalent radii is a half or more, and an odd-electron piece joins its nearest until even. No substance is named. Their
   orbitals are made orthonormal together. All eight waters' solves take 3 s.
2. **Each step lets every molecule's own field follow its own electrons.** The fixed point is the plain step's.
3. **DIIS errors are changes of density**, not commutators, where there are molecules.
4. **The coarse steps go as far as the visits show is useful:** to 4e-3 before the first (was 1e-3), and to a tenth of a visit's
   commutator after it (was 0.03).
5. **`Finish::Settled`, off:** the proposal below.

**`Settings::default()` still starts the old way**; `examples/surface_box.rs`, which the PC's boxes run through, asks for the molecules (`ATOMS=1` for the old start). Item 4 reaches every solve:
from the old start c4 takes 23 coarse steps instead of 27 and w22 19 instead of 22, with 3 visits as before and energies within 1e-9 Ha.

Where there is one molecule, unpaired spins, a charge or no coarse grid, the old path is taken. It says so by leaving out the line "molecules by themselves".

## How the answers compare

- **Energy, both to 1e-7:** old and new differ by 4.1e-8 Ha on w37, 4e-9 on w29, and 1.3e-9 or less on the rest. w37 is over the brief's 1e-8: it is the
  extra visit, and the new one is the nearer to the 1e-9 answer.
- **Forces, both to 1e-7: the brief's 1e-7 Ha/bohr is not met, nor could it be by any change of path.** A solve stopped at 1e-7 has forces that are not
  settled to that: the old code's own are up to 5.2e-5 from the 1e-9 solve's. The new one's are nearer or level:

| worst force, Ha/bohr, from the 1e-9 solve | w37 | w29 | w33 | w22 | c4 |
|---|---|---|---|---|---|
| before | 5.2e-5 | 4.7e-5 | 3.1e-5 | 4.9e-6 | 1.3e-5 |
| after | 8.8e-6 | 3.8e-5 | 3.5e-5 | 4.6e-6 | 1.5e-5 |

  (w37's were computed. The other four are the forces of the `Settled` solve, which stops at the density that the default's last visit is made to.)
- **Both solved to 1e-9**, which is the test of the same fixed point: energies within 9e-12 Ha (w22) and 4.1e-11 (c4), worst forces 3.1e-7 and 1.7e-6. That is still the tolerance and
  not the path, I think: I did not go tighter to show it.

**This matters beyond this session: at `TOL=1e-7` the forces are good to about 5e-5 Ha/bohr, whichever start.** If the surface's training needs better, the
tolerance is what to change.

## Proposal, off by default: stop at the coarse steps' own answer (`Finish::Settled`, `SETTLED=1`)

After a visit the coarse steps say what is left. This takes their density and energy without the visit that would confirm it.

| `SETTLED=1 TOL=1e-6` | visits | coarse | solve, s | energy, Ha, from 1e-9 | what it estimated | worst force |
|---|---|---|---|---|---|---|
| w37 | 2 | 10 | 237 | -7.0e-7 | 4.5e-7 | 4.8e-5 |
| w29 | 2 | 9 | 248 | -4.3e-9 | 3.3e-7 | 3.8e-5 |
| w33 | 2 | 9 | 249 | 5.4e-7 | 4.6e-7 | 3.5e-5 |
| w22 | 2 | 8 | 142 | 3.6e-8 | 6.1e-8 | 4.6e-6 |
| c4 | 2 | 8 | 82 | -2.2e-7 | 6.7e-8 | 1.5e-5 |

- **The forces are no worse than the old code's, and but for w37 (whose default makes a fourth visit) the same as the default's.** The energy is worse, by up to 7e-7 Ha: 2e-5 eV for the box, 8e-7 eV an atom, against the 3.2 meV an atom the energies are settled to.
- **It saves one visit**, 45 to 50 s of the PC's 419 on w37 by the orchestrator's figures, and two on a box like w37 that would make a fourth.
- **Its estimate is not a bound:** low by 1.6 times on w37 and 3.3 on c4.
- At `TOL=1e-7` w29 and w33 make the third visit anyway and end 3e-8 to 5e-8 off, worse than the visit's own energy. There is no reason to use it so.

Why it cannot do better: what is left is measured along the matrices, and at the third visits of w37, w29 and w33 it was 7e-8, 4.6e-8 and 3.1e-8 from what the fourth then found. That
falls in proportion to the step and not to its square, which is what a grid's energy that is not quite the integral of its own matrix would do. I have not tested that directly.

**Question for the owner: may the boxes for the surface be solved with `SETTLED=1 TOL=1e-6`?** I would say yes.

## Tried, and what did not help

- **The plain sum of the molecules' densities:** first commutator 3.2e-2 on c4 against 4.6e-3 for the orthonormal orbitals.
- **A molecule's share as its block of the density:** ran away; nearly dependent functions make blocks that are large numbers. Now each takes the turn nearest its own orbitals.
- **Every function a molecule has:** four waters in 9.5 bohr (`cw4`) ran away, diffuse functions overlapping their own images. Directions under 1e-2 are left out; 1e-3 wandered.
- **The neighbours' electrostatic answer in the inner rounds:** no fewer steps on c4 or cw4. Removed.
- **Commutators in the orthonormal basis:** no better than before.
- **Not tried:** ADIIS, EDIIS and a level shift. The steps they would mend are gone. **Not finished:** remembering ten steps instead of six.

## What is left, and what it would be worth

- **The PC.** Not measured. From 5.5 s a coarse step, seven or so fewer is about 40 s of 419, and `Settled` another 45 to 50.
- **The inner rounds** are now most of the step, 4 to 6 of about 0.1 s here. Stopping them at a third of the first change and not a tenth might save two; whether it costs coarse steps I have not measured.
- **A resumed `Settled` solve** may make one visit more: the last visit's figure is not in the breakpoint. The energy's parts in a `Settled` solution are the visit's, and only the total has the correction.
- **Open shells and charged boxes** take the old path.

## Tests

On the merged code, in release, all passing: `linear` 23, `box_coulomb` 4 (10 slow ones not run), `vdw` 11, `box_vdw` 7, `electrons` 25, the library's
electrons 34, `linear_slow` 1; the wasm check. **The card's tests did not run:** there is no adapter here, so `gpu`'s suite stopped at its first test that wants one. Its examples compile. The
molecules' start has not been run on a card. The whole repository's suite was not run.

After the second round: the same suites again and `molecule_engine` (new, 1), all passing, and the library's electrons 35. `gpu` compiles with its tests; they were not run.

**Planted defects, each caught:** a lone molecule given the engine (`the_lone_molecules_keep_off_the_engine`); odd pieces not joined and molecules not put back together across a face (`the_molecules_are_read_off_the_arrangement`); the molecules' answer with its sign
turned (75 coarse steps for 6) and what is left missing from a `Settled` energy (`starting_from_the_molecules_is_the_same_answer_sooner`). The last got past the test as first
written, which had 3e-10 Ha left to miss; it now has 1.6e-5.

## Files touched outside my own

`linalg.rs` (`workers`, `alone`), and its count of threads used in `scf.rs`, `xc.rs` and `eigen.rs`; `occupied.rs` (`mixing`, `in_functions`); `PointMatrix` and `PointForces` are now `Send`. `examples/surface_box.rs` (`ATOMS`, `SETTLED`, `NL`, and the count of coarse steps in its file). A breakpoint's key names the start and the finish, so a box half done by the old code begins again.
