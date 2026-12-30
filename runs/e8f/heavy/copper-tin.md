# Copper, tin and bronze from their electrons

Started 30 December 2026, branch `claude/copper-tin`. PBE, relativity on (the exact two-component operator, asked for here; the engine's defaults are
untouched). Cells are solved by `examples/metal_cell.rs`, a cell a block of a text file.

**Next step:** tin's two crystals by grids of waves, `tin/waves.sh`, running since 30 December (goes on where it stopped). No tin curve exists yet.

**Settings used and not yet answered by the owner** (`solver.md`, section 9): 200 radial points at 2 bohr, 24 angles and lmax 16 off the crystal
(16 and 12 in a perfect one), diffuse primitives cut at 0.1, levels filled over 0.01 hartree with the cold energy.

## 1. Tin as a metal

White tin (a square post, `a, a, c`) and grey tin (diamond's arrangement) are one family: the same four places in the post, with `c/a` near 0.54 and
`2^(1/2)`. So one program and one kind of cell serve both (`tin/cells.py`).

What published PBE says, **read through search excerpts only** (arxiv.org cannot be reached from here):

| | a, A | c/a | bulk modulus, GPa | source |
|---|---|---|---|---|
| white | 5.97 | 0.539 | | OpenMX, companion data of Tatsumi and others 2026 |
| white | 5.939 (the excerpt's row has no headings) | 0.542 | | arXiv:2601.11177 |
| grey | | | 35.8 | arXiv:2601.11177 |
| white above grey | 40 and 42 meV an atom | | | arXiv:2010.07168, arXiv:2607.25978 |

## 2. What the solver was given for this

A metal needs many waves, and each wave of a cell of four tin atoms costs memory and time of its own (12 kinds of wave: 2.7 GB and 496 s in a cheap
basis, on a machine doing other work too), so a grid of a hundred cannot be settled here. Three additions, all off by default:

- **`Settings::denser`**: the potential is settled with few waves, then the levels of many are asked for in it once. The error is of second order in
  what the density would still have changed. Lithium, from 2,2,2 to 4,2,2: few -14.9723404, asked -14.9607582, solved in full -14.9607622 hartree.
  A crystal's own symmetries are found and each kind of wave is asked for once; the same as the whole grid to 1e-9.
- **`Settings::together`**: all waves' densities and matrices in one pass over large pieces of the grid. The same as one by one to 1e-11 hartree in the
  energy and 9e-15 in the forces (lithium). Five planted
  defects were all caught by its test. **It gains little at two waves**: white tin, cheap basis, 77 s against 88 s, the same answer to 1e-10. Half of what
  is left of a step on the grid is working out functions, half arithmetic; the set-up (6 s a wave) and the levels (6 s a wave) are now as large. More waves
  should gain more, the images being shared; not measured.
- **`learned::atoms`**: teaches the large network cells of loose atoms. A test's made-up law is learned; no copper has been solved for it yet.

Forces with waves of any length were there already: on lithium they agree with a doubled cell to 3.9e-10, and with the free energy's slope
(0.009454 against 0.009451). On copper this is still to be checked.

**Nothing that was there has moved.** `dressed_unmoved` (a water by two solvers, in a repeating box, turning, in waves with levels filled in part, and
eight waters with forces) built from the commit this branch began at and from now: every energy and force the same to the last bit. With
relativity on as well: one water by the linear solver alone, in a box, turning and in waves (four answers, the same to the last bit). The whole suite has not been run on this branch.
