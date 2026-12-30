# Water anew: where it stands and what is next

The owner, 30 December: "Try the rev-vdW-DF2 with relativity and the finer basis." What was measured is in `../cheaper.md`; who does what in `SHARES.md`
and `runs/TEAM.md`. The engine's defaults stay until it is seen what comes of it.

- [x] 168 boxes of eight waters and two of sixteen, liquid and ice. 133 taught, 37 kept back (`rev-kept.txt`).
- [x] The molecule's own energy and charges: `liquid/R.surface`.
- [x] Large networks: five starts; 3 and 5 chosen (`liquid/R-3.large`, `R-5.large`), their mean teaches.
- [x] The small network, `liquid/R1.surface`, taught by the mean of 3 and 5 on 9,727 arrangements in 30 minutes: 29 meV/A and 0.57 meV an atom off its teachers;
  against the electrons' own boxes no kind of box is off by more than 0.05 kcal/mol a molecule, ice among them.
- [ ] The liquid, on the helpers since 23:23 AEST on 30 December: `liquid.sh R1.surface r1 ..`, results in `liquid/r1/` on each branch.
  1: all:4001 cold:4101 cold:4107; 2: all:4002 cold:4102 cold:4108; 4: all:4003 cold:4103 cold:4109; 5: all:4004 cold:4104 cold:4110;
  6: cold:4105 cold:4111 cold:4113 cold:4114 cold:4115; 7: cold:4106 cold:4112 cold:4116 cold:4117 cold:4118.
- [ ] Ice, by the parent since 23:23 AEST: `phys-crystal hear liquid/R1.surface runs/substances/water/crystals/ice-64.txt liquid/r1-heard.txt 1.5 230,265,300`; goes on where it left off.
- [ ] Boxes drawn from the new runs, liquid and ice, solved (`run.sh`), for the last correction of both; the crystal's as a line `moved` in the heard file.
- [ ] Boiling and freezing at 1 to 200 bar: `CRYSTAL=r1-heard.txt phys-properties ..`. Then tell the owner, with a push notification.
- [ ] Then ammonia, if water bears the forecast out: some 389 K where 373.1 is measured; vdW-DF2 froze at 227 +- 10 K, measured 273.15.
- To put to the owner with water's result: a crystal and its count of ways (1.5 for ice) are given by hand; no way yet to find them for the other 50.
- Bell's branch (`claude/copper-tin`) waits to be merged until these runs are done, with the whole suite run on the merge.
