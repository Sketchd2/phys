# Who solves what: water with rev-vdW-DF2, relativity and the finer basis

`run.sh rev-NN` works down `rev-NN.jobs`; results in `results-rev-NN/boxes`. 18 to 26 minutes a box of eight waters.

| child | session | branch | shares, in order |
|---|---|---|---|
| 1 | session_016vymdwUcS5aVKSAF3WcTqF | claude/spread-1 | 12, 13 |
| 2 | session_016vymdw69aRGzPzidT1qHLd | claude/spread-2 | 04, 05 |
| 3 | session_016vyme17qQ3JwRowmp1PRDK | claude/spread-3 | 06, 07, 14 |
| 4 | session_016vymdzCtj3yfNjh2MQ1Wzz | claude/spread-4 | 08, 09 |
| 5 | session_016vyme11dpuyNpKuHikVjg5 | claude/spread-5 | 00, 02, 16 |
| 6 | session_016vymdzusJiHH7gmW8ESsrm | claude/spread-6 | 01, 03 |
| 7 | session_016vymdwF5MbXXMGLYy75xS2 | claude/spread-7 | 10, 11 |
| the parent | here | claude/e8f-orchestrator | ice of sixteen (`rev-ice16`), then 15 |

168 boxes in all. On 30 December at 18:10 AEST 95 were solved.

- The solver takes names **by their beginning**: `ib` asks for every `ib…`. Three ice boxes were solved twice before it was
  seen. When the branches are merged, a box solved in two shares is kept once, or the network would count it twice:
  `iat100g0` (04 and 08), `ibt100g0` (00 and 01), and whatever else the check below shows.
- Solved twice: `ls results-rev-*/boxes | grep txt | sort | uniq -d`.
- Whoever is finished gets the last boxes of the share furthest behind, moved from one list to another here, and told to both.
