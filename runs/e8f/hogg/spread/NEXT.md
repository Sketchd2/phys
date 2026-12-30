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
- [ ] The liquid on R2, on the helpers since 00:23 AEST on 31 December (`liquid.sh R2.surface r2 ..`): 1 all:5001 cold:5101 cold:5107; 2 all:5002 cold:5102 cold:5108; 4 all:5003 cold:5103 cold:5109; 5 all:5004 cold:5104 cold:5110; 6 cold:5105 cold:5111 cold:5113 cold:5114 cold:5115; 7 cold:5106 cold:5112 cold:5116 cold:5117 cold:5118. If states are still lost, `gather.sh` and teach again.
- [ ] Ice on R2: `phys-crystal hear liquid/R2.surface runs/substances/water/crystals/ice-64.txt liquid/r2-heard.txt 1.5 230,265,300` (R1's was stopped; both have to be on one surface).
- [ ] **The last boxes** (`last-boxes.txt`, 48 of the liquid and gas, one a state and two where it boils and freezes; `last-ice.txt`, 12 of ice swung at 230, 265 and 300 K): drawn from R2's own runs of eight waters
  (every bead, scratchpad `rev/beads`, 37 states, none lost). `run.sh last-N` on helper N, `last-8` here; results in `results-last-N/boxes`. Some 24 minutes a box, nine each.
  Then the last correction: `phys-properties R2.surface 1,.. RUNS.. -- R-3.large,R-5.large BEADS -- SOLVED=last-boxes.txt last.conditions`, and the crystal's as a line `moved` in `r2-heard.txt`.
- [ ] Boiling and freezing at 1 to 200 bar: `CRYSTAL=r2-heard.txt phys-properties ..`. Then tell the owner, with a push notification.
- [ ] Then ammonia, if water bears the forecast out: some 389 K where 373.1 is measured; vdW-DF2 froze at 227 +- 10 K, measured 273.15.
- To put to the owner with water's result: a crystal and its count of ways (1.5 for ice) are given by hand; no way yet to find them for the other 50.
- **To be merged when these runs are done, together, with the whole suite run on the merge:** Bell's `claude/copper-tin` (nothing old moved, with relativity on and off) and Pebble's `claude/orbits`
  (solvers for bodies round one that outweighs them, a long run saved and gone on with; `engine.rs` untouched: `advance_node` does not choose it, for it has neither the post-Newtonian terms nor the retardation of the step there, so whether it is to is the owner's).
