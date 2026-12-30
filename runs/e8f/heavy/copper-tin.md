# Copper, tin and bronze from their electrons

Started 30 December 2026, branch `claude/copper-tin`. PBE, relativity on (the exact two-component operator, asked for here; the engine's defaults are
untouched). Cells are solved by `examples/metal_cell.rs`, a cell a block of a text file.

**Next step:** tin's two crystals, `tin/waves.sh` running (goes on where it stopped).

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
