# Water anew: where it stands and what is next

The owner, 30 December: "Try the rev-vdW-DF2 with relativity and the finer basis." What was measured is in `../cheaper.md`; who does what in `SHARES.md`
and `runs/TEAM.md`. The engine's defaults stay until it is seen what comes of it.

- [x] 168 boxes of eight waters and two of sixteen, liquid and ice. 133 taught, 37 kept back (`rev-kept.txt`).
- [x] The molecule's own energy and charges: `liquid/R.surface`.
- [x] Large networks: five starts; 3 and 5 chosen (`liquid/R-3.large`, `R-5.large`), their mean teaches.
- [ ] The small network, `liquid/R1.surface`: taught by the parent from 22:49 AEST on 30 December (scratchpad `rev/small.log`, `rev/R1.surface`), 9,727 arrangements
  of liquid and gas and of ice swung on network 5.
- [ ] The liquid: the 32 states four times and the cold ones, `liquid.sh R1.surface r1 all:SEED cold:SEED` on the children.
- [ ] Ice: `phys-crystal hear R1.surface ICE64 r1-heard.txt 1.5 230,265,300` (64 waters).
- [ ] Boxes drawn from the new runs, liquid and ice, solved (`run.sh`), for the last correction of both; the crystal's as a line `moved` in the heard file.
- [ ] Boiling and freezing at 1 to 200 bar: `CRYSTAL=r1-heard.txt phys-properties ..`. Then tell the owner, with a push notification.
- [ ] Then ammonia, if water bears the forecast out: some 389 K where 373.1 is measured; vdW-DF2 froze at 227 +- 10 K, measured 273.15.
- To put to the owner with water's result: a crystal and its count of ways (1.5 for ice) are given by hand; no way yet to find them for the other 50.
- Bell's branch (`claude/copper-tin`) waits to be merged until these runs are done, with the whole suite run on the merge.
