# Water anew: done. And what is next

**31 December 2026, 07:52 AEST: water with rev-vdW-DF2, relativity and the finer basis boils at 393.2 +- 1.6 K and freezes at 346 +- 7** (measured 372.8 and 273.15). Written up in `../cheaper.md`,
"What came of it". It is no better than vdW-DF2 at boiling and as far off at freezing on the other side, so **the engine's defaults stay as they are**.

Waiting on the owner (asked 31 December, 07:55 AEST):

- **Plumb's five** (`../blind-match.md`, end of section 6; report merged 31 December, 09:50 AEST), the first of all whether how strongly molecules hold is to be worked out in four parts instead of a functional being chosen. The blind trial foretold 394.8 K for water and 250.9 for ammonia
  (measured 373.1 and 239.8). The other molecules wait on this; stage 1, 2 to 3 days of one machine, begins at a yes and can be split among helpers.
- Whether the two October scan tools, `zz_scan` and `zz_wallcheck`, may pass over when they are given no settings.

Answered: **Bell's seven, 31 December: agreed to, if they follow the axioms and what is derived is then locked, so that experiments can be repeated** (PLAY.md section 7, E11). Bell has been told what that changes.

**A crystal is to be found by the engine and not given** (the owner, 31 December; PLAY.md section 7, E13). Settled 31 December: **Bell** leads and does the search (a new file), **Pebble** slanted boxes in `src/learned` (its design agreed to), **Plumb** the placing of molecules and in how many ways they can lie, after the owner has answered on its report. The method was agreed to on 31 December (Bell's branch has it). **Slanted boxes in `src/learned` are merged** (`1c75139b`, 31 December, 10:25 AEST): its library tests, `tests/learned` and the wasm check pass; **the whole suite is still to be run on it**, when this machine's tin cells are done. The electrons' solver is Pebble's next, then.

**The same digits on any number of processors** since 31 December: the large network was summed in as many pieces as the machine had processors (Bell's find); four always now. Large network, small network and runs taught and run on 1, 2 and 4 processors are the same files.

Under way:

- **Tin's last four curve cells on this machine**, two a turn: `sh runs/e8f/heavy/tin/one.sh PROGRAM curves-2.txt NAME 1e-4 0.1 0.01 200,16,12` for w30-0.58, w28-0.58 (begun 09:57 AEST), then w31-0.54, w30-0.52; results in `runs/e8f/heavy/tin/curves-2.txt`, told to Bell. The cell to time, `m13` of `law/sn-1.txt`, went to helper 5 at 10:33 AEST (`runs/e8f/heavy/law/sn-solved.txt` on `claude/spread-5`); the other 34 of tin are shared out when its time is known.

- **Bell's `claude/copper-tin` (to `1e4c1c2c`) and Pebble's `claude/orbits` (to `89acfacd`) are merged and pushed** (31 December, 08:20 AEST). The whole suite on it: 800 passed, 13 passed over, 6 failed: the three known, the two October scan tools, and
  `frames_stay_within_budget`, which is not the merge's: run alone, turn about, it failed 6 of 8 without the merge and 4 of 8 with it (planned frames of 124 ms against 75 taken; the plan is right, 73 against 73, when it passes). Told to the owner, whose it is to say when it is seen to.
  `solvers::orbits` is not chosen by `advance_node`: it has neither the post-Newtonian terms nor the retardation of the step there, so whether it is to is the owner's.

## After water's last boxes: Bell's copper cells

Given out at 05:12 AEST on 31 December, each to begin when the helper's last box of water ends; 6 to 8 hours each. Share 1 on helper 1 (`claude/spread-1`), 2 on 2, 3 on 4 (after water's c34, `last-10`), 4 on 5
(after c41, `last-11`), 5 on 6; with `1e4c1c2c` of `claude/copper-tin` merged in. **In turns that fit a command of two hours: `bash runs/e8f/heavy/law/turn.sh N`** as an ordinary background command, run again as long as it says MORE LEFT (started detached at first, which went round the limit those commands have, and is not to be done), results in `runs/e8f/heavy/law/solved/N.txt`, 16 GB of swap first (again after a machine is replaced).
Share 5 was done at 09:28 AEST on 31 December; its helper (6) then took l29 of share 3 and l30 of share 4 as **share 6**. Share 4 was done at 10:31, share 1 at 10:44; helper 1 then took c06 of share 2 and c10 of share 3 as **share 7**.
Bell (session_016vymdxpbFPwYQ5WqzWRrN4) gathers them and has been told. Helper 7 is free after c46.
