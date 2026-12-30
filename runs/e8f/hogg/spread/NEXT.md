# Water anew: where it stands and what is next

The owner, 30 December: "Try the rev-vdW-DF2 with relativity and the finer basis." What was measured is in `../cheaper.md`; who does what in `SHARES.md`
and `runs/TEAM.md`. The engine's defaults stay until it is seen what comes of it.

- [x] 168 boxes of eight waters and two of sixteen, liquid and ice. 133 taught, 37 kept back (`rev-kept.txt`).
- [x] The molecule's own energy and charges: `liquid/R.surface`.
- [x] Large networks: five starts; 3 and 5 chosen (`liquid/R-3.large`, `R-5.large`), their mean teaches.
- [x] The small network, `liquid/R1.surface`, taught by the mean of 3 and 5 on 9,727 arrangements in 30 minutes: 29 meV/A and 0.57 meV an atom off its teachers;
  against the electrons' own boxes no kind of box is off by more than 0.05 kcal/mol a molecule, ice among them.
- [x] R1's runs (`liquid/r1/`): a third of the hot states lost, so not used but to teach from.
- [x] **The second small network, `liquid/R2.surface`**, on from R1 with 379 glimpses of its breaks and 1,279 arrangements of its own runs, 26 minutes: on the glimpses the worst atom is 480 meV/A off its teachers
  (half of them under 172) where R1 was 2,490; on the electrons' boxes as good as before, no kind of box off by more than 0.05 kcal/mol a molecule.
- [x] The liquid on R2 (`liquid/r2/`, 22 runs, 2 states lost of 218, both at 1000 K and 1.05 g/cm3): **boils at 393.3 +- 1.4 K** at 1 bar, 474 at 10, 667 at 200, before the last correction; 1.036 g/cm3 at 315 K.
- [x] Ice on R2 at 230, 265 and 300 K (`liquid/r2-heard.txt`): **the crystal is still the better at 300 K**, by 0.303 kcal/mol (0.638 at 230, 0.488 at 265), so it melts past where it was heard, near 345 K by eye.
- [x] Ice at 335 and 365 K too: **freezes at 349 +- 5 K** at 1 bar (measured 273), 348.7 at 200 and 345.6 at 1000, melting taking 2.38 +- 0.07 kcal/mol there (measured 1.44 at 273), ice 0.971 g/cm3; the hottest three alone say 349.3. Before the last correction.
- [ ] **The last boxes** (`last-boxes.txt`, 48 of the liquid and gas, one a state and two where it boils and freezes; `last-ice.txt`, 12 of ice swung at 230, 265 and 300 K): drawn from R2's own runs of eight waters
  (every bead, scratchpad `rev/beads`, 37 states, none lost). `run.sh last-N` on helper N, `last-8` here; results in `results-last-N/boxes`. Some 24 minutes a box, nine each.
  **The twelve of ice were drawn wrongly and are drawn again** (`last-ice2.txt`, 05:40 AEST): waves swung along straight lines stretch O-H far too often (`e00`: a hydrogen halfway between two oxygens, 6 kcal/mol
  off every network), where rings of ice at 350 K on R2 have one bead in 2,400 past 1.25 A and what the network is asked about none. As the liquid's, they come from a run now: `run.sh last-ice-N` on helpers 4, 5, 7 and here (8), before copper.
  Then the last correction: `phys-properties R2.surface 1,.. RUNS.. -- R-3.large,R-5.large BEADS -- SOLVED=last-boxes.txt last.conditions`, and the crystal's as a line `moved` in `r2-heard.txt`.
- [ ] Boiling and freezing at 1 to 200 bar: `CRYSTAL=r2-heard.txt phys-properties ..`. Then tell the owner, with a push notification.
- [ ] Then ammonia, if water bears the forecast out: some 389 K where 373.1 is measured; vdW-DF2 froze at 227 +- 10 K, measured 273.15. *Boiling did (393); freezing did not get better but went over to the other side: 349.*
- To put to the owner with water's result: a crystal and its count of ways (1.5 for ice) are given by hand; no way yet to find them for the other 50.
- **To be merged when these runs are done, together, with the whole suite run on the merge:** Bell's `claude/copper-tin` (nothing old moved, with relativity on and off) and Pebble's `claude/orbits`
  (solvers for bodies round one that outweighs them, a long run saved and gone on with; `engine.rs` untouched: `advance_node` does not choose it, for it has neither the post-Newtonian terms nor the retardation of the step there, so whether it is to is the owner's).

## After water's last boxes: Bell's copper cells

Given out at 05:12 AEST on 31 December, each to begin when the helper's last box of water ends; 6 to 8 hours each. Share 1 on helper 1 (`claude/spread-1`), 2 on 2, 3 on 4 (after water's c34, `last-10`), 4 on 5
(after c41, `last-11`), 5 on 6; with `1e4c1c2c` of `claude/copper-tin` merged in. **In turns that fit a command of two hours: `bash runs/e8f/heavy/law/turn.sh N`** as an ordinary background command, run again as long as it says MORE LEFT (started detached at first, which went round the limit those commands have, and is not to be done), results in `runs/e8f/heavy/law/solved/N.txt`, 16 GB of swap first (again after a machine is replaced).
Bell (session_016vymdxpbFPwYQ5WqzWRrN4) gathers them and has been told. Helper 7 is free after c46.
