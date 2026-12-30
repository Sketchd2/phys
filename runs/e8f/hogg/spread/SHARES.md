# Who solves what: water with rev-vdW-DF2, relativity and the finer basis

`run.sh rev-NN` works down `rev-NN.jobs`; results in `results-rev-NN/boxes`. 18 to 26 minutes a box of eight waters.

| child | session | branch | shares, in order |
|---|---|---|---|
| 1 | session_016vymdwUcS5aVKSAF3WcTqF | claude/spread-1 | 12, 13 |
| 2 | session_016vymdw69aRGzPzidT1qHLd | claude/spread-2 | 04, 05 |
| 3 | archived, its results merged | claude/spread-3 | 06, 07, 14 (done) |
| 4 | session_016vymdzCtj3yfNjh2MQ1Wzz | claude/spread-4 | 08, 09 |
| 5 | session_016vyme11dpuyNpKuHikVjg5 | claude/spread-5 | 00, 02, 16, 17 |
| 6 | session_016vymdzusJiHH7gmW8ESsrm | claude/spread-6 | 01, 03 |
| 7 | archived 31 December, its results merged | claude/spread-7 | 10, 11 |
| the parent | here | claude/e8f-orchestrator | ice of sixteen (`rev-ice16`), then 15 |

**All 168 solved and merged, 30 December, 22:41 AEST**, each kept once; and the two of sixteen waters. What is below is how it was done.

- The solver takes names **by their beginning**: `ib` asks for every `ib…`. Three ice boxes were solved twice before it was
  seen. When the branches are merged, a box solved in two shares is kept once, or the network would count it twice:
  `iat100g0` (04 and 08), `ibt100g0` (00 and 01), and whatever else the check below shows.
- Solved twice: `ls results-rev-*/boxes | grep txt | sort | uniq -d`.
- Whoever is finished gets the last boxes of the share furthest behind, moved from one list to another here, and told to both.

## The major sessions

Named on 30 December, each by its own choice, at the owner's wish.

| name | session | what |
|---|---|---|
| December | session_016vymdxfdzvx2ja3iagBT42 | the orchestrator |
| Plumb | session_016vymdwP8YP4s65FGxa6V3b, claude/blind-match | matching any molecule without its answer |
| Pebble | session_016vymdx4C2kPZ3NVFEjWvH5, claude/planet-disc-experiment | planets forming; not a child of December's |
| Bell | session_016vymdxpbFPwYQ5WqzWRrN4, claude/copper-tin | copper, tin and bronze, at the owner's word. Started at 21:44 AEST on 30 December; reports in `runs/e8f/heavy/copper-tin.md` |
