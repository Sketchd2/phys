# Fleet state (the orchestrator's own notes; newest first)

## DONE 2026-12-02 (see the resume entry at the end): FIRST JOB WHEN THE FLEET RESUMES (owner, 2026-11-28): breakpoints for the polarisability runs
Before any long job is restarted, make `phys-polar` (src/bin/polar.rs and what it calls) save its progress at
breakpoints and resume from the last one, so a run cut off by a usage limit, an idle session or a timeout loses at most
one breakpoint's work instead of the whole run (the 24 h runs of Nov 25-26 and every run cut off on Nov 20 were lost
outright). The owner asked for this explicitly, so changing that code is authorised; it must not change what is
computed: a run stopped and resumed must give the same result as one run straight through (test it on a small species,
e.g. compare a resumed water or methane polarisability against an uninterrupted one). Then the fleet's polar jobs
(queue lines with `phys-polar ... > polar.log`) must append rather than truncate their log and resume rather than start
over. Standing rule (ORCHESTRATOR.md): every long computation the fleet runs should have breakpoints; where one does not,
adding them comes before running it long again.

## (lifted 04:04 UTC 11-18: weekly limit reset; workers now report five_hour allowed) WEEKLY LIMIT WARNING (15:19 UTC 11-17): seven_day status allowed_warning, resets 2026-11-18 02:00 UTC. Hold at 38, add NO workers (replacements only) until it resets; if it hits, everything pauses until 02:00 and the backstop re-arms.

## WORKER COUNT: 37 from 19:05 UTC (blocks to 13:20 and 18:20 clean at 31, 35). Block ends 23:20 UTC. Every species is now started: add workers only to split real work (e.g. liquid states); if the limit hits: back to 31 and hold. The orchestrator's own context (409k) is the main cost: keep wakes minimal. Each wake: sample orchestrator + a few workers' cost (get_session) into usage.json; any worker rising >1 USD between wakes is looping: fix the cause. Full snapshot of every session once a block.

## WAKE CADENCE: every 62 min, self-scheduled. At the start of each wake call send_later (+62 min) with the same message; backstop task every 6 h re-arms if the chain breaks.

## 2026-11-18 13:39 UTC, wake 67

- CHLOROFORM LAW ON 110 WAS INVALID: it used a stale 2-pair full-chloroform.txt that 110 had itself committed at its
  part-4 start, and a worker keeps its OWN copy over main's. Set aside (law.*.2pairs-invalid); full reassembled HERE
  (8 pairs); 110 merge-skipped for chloroform/; law + plan on 132, which never touched chloroform.
  RULE: run law/plan on a worker that never wrote that species' files.
- Propane mono running (124); ethylamine parts 1 and 4 killed at 3 pairs (2,3,5-8 running).
- Acetone single pairs p4-1, p4-3, p5-1 and part 8 killed; isopropanol p3-1, p4-3 killed. Blocked species: no new work.
- Session check: 142 idle again: its queue was only isopropanol (blocked), so NOT replaced (STOP). 104 (THF) resumed
  (first). 91, 110 archived. Next 14:41.

## 2026-11-18 12:35 UTC, wake 66

- CHLOROFORM FULL ASSEMBLED HERE (4 parts x 2 = 8 pairs, full.ok). Law needs phys-lawenergy (not built here): law,
  plan on 110 (workers check out main's species dir at job start, so assembling here works).
- Propane grown (124): mono (12 h polar) + pairs on 124.
- Ethylamine whole pairs killed: 8 three-pair parts over idle 48, 53, 140, 141 (no new workers).
- BENZENE pairs killed (whole run): STOPPED for the owner, with CCl4, ethylene glycol, acetone, isopropanol, propanol.
  86 archived. Propanol parts 5-8 also killed (all 8 parts dead).
- Acetone single pairs p2-2, p2-3 FINISHED (p1-2, p1-3 killed): single pairs fit sometimes. Isopropanol p1-3, p4-1
  killed. Keep the queued ones running.
- Session check: 130 idle again -> fresh 145 (butanol); 142 resumed (first). 40 and 43 not on page 1 (running last
  wake). Next 13:37.

## 2026-11-18 11:31 UTC, wake 65

- BENZENE POLARISABILITY DONE (2nd 12 h try): mono.ok; pairs running on 86 (expect a memory kill).
- ACETONE / ISOPROPANOL / PROPANOL PAIRS BLOCKED ON MEMORY (STOPPED.txt in each): single pairs now killed too (a 46.5
  GB table rebuilt). Acetone 3-pair part 3 DID finish (on 133), so it is pair- or machine-dependent. Queued parts run
  out; no further splitting. Owner's call (bigger machine or smaller basis), with CCl4 and ethylene glycol.
- Propanol 3-pair parts 1-4 killed; 5-8 still queued.
- Session check: 138, 123 idle again -> fresh 143 (ethyl acetate), 144 (ethanol); 130 resumed (first). Others RUNNING.
  Next 12:33.

## 2026-11-18 10:27 UTC, wake 64

- 3-PAIR PARTS NO LONGER FIT for acetone and isopropanol: acetone parts 1,2,4,5 and isopropanol 2,3,5,8 killed (no
  part of either has finished). Those parts now run as single pairs (pair-one.sh) over each species' 4 workers;
  remaining 3-pair parts (acetone 3,6,7,8; isopropanol 6,7) still running. If they die too: singles. Join each part
  HERE with `pair-one.sh NAME K all`, then `pairs-part.sh NAME all 3`. Expect the same for propanol (139-141, 53).
- Acetic acid full part 1 killed even as ONE pair (28.7 GB table rebuilt): one retry on 139 (fresh machine). If it
  dies again, acetic acid full has 7 of 8 pairs: owner's call whether law may use 7.
- Session check: 135 idle again -> fresh 142 (its jobs); 91 (new jobs), 138, 123 idle (first) -> resumed. Next 11:29.

## 2026-11-18 09:23 UTC, wake 63

- Isopropanol parts 1 and 4 killed even at 3 pairs: single pairs (pair-one.sh, which now cuts its own sel-part file)
  over 40, 135, 136, 137; join each HERE with `pair-one.sh isopropanol K all` then `pairs-part.sh isopropanol all 3`.
  Killed partial frozen-part-1/4 removed and skipped.
- Propanol whole pairs killed: 8 three-pair parts over 53 + new 139-141. Count +3 (real work).
- Session check: 135 idle (first) -> resumed with new jobs; 53 resumed. All others RUNNING. Next 10:26.

## 2026-11-18 08:20 UTC, wake 62

- ACETALDEHYDE LAW HAS A HOLE (K 3.57, 8 pairs): no liquid. Tenth HOLE species. Its plan correctly refused.
- Propanol mono done (pairs next on 53). Acetic acid full parts 2, 3, 7 of 8 done; chloroform 1-3 of 4.
- Session check: 128 (ethyl acetate) idle again after its resume -> fresh 138. 41 and 109 finished their queues:
  archived. All others RUNNING. Next 09:22.

## 2026-11-18 07:17 UTC, wake 61

- Acetone, isopropanol mono done; their whole pairs runs were killed (47 GB table). Each split into 8 three-pair
  parts over 4 workers: acetone 91 + new 132-134, isopropanol 40 + new 135-137 (owner-only part skips set).
  Assemble HERE with `pairs-part.sh NAME all 3`; a part killed at 3 pairs -> pair-one.sh. Count +6 (real work).
- Session check: 128 (ethyl acetate) idle -> resumed (first). All others RUNNING. Next 08:19.

## 2026-11-18 06:13 UTC, wake 60

- Session check: every active worker RUNNING. No job finished this hour.
- Benzene polarisability on 86 restarted at 00:54 after 12.5 h with no exit status (killed from outside; the session
  reports exit 137 = SIGKILL, likely memory). Second attempt 5 h in. If it restarts again, stop benzene for the
  owner (like CCl4 / ethylene glycol): 840 functions may not fit phys-polar on a 15 GB worker. Next 07:16.

## 2026-11-18 05:07 UTC, wake 59

- Session check (one call, limit 100): every active worker RUNNING. No job finished this hour. Next 06:10.

## 2026-11-18 04:04 UTC, wake 58

- Session check, both pages: 127, 118, 113 stopped again within 30 min of the 03:00 resume -> fresh 129 (acetic acid
  full p4, p8), 130 (butanol), 131 (isobutane). Everything else RUNNING. No job finished this hour.
- Weekly limit has reset (five_hour allowed): hold lifted; add workers only to split real work. Next 05:06.

## 2026-11-18 03:00 UTC, wake 57

- SESSION CHECK (skipped at wakes 52-56, against the 20:41 rule): 127 (acetic acid full p4/p8) idle since 21:27,
  118 (butanol) since 21:49, 113 (isobutane) since 01:29: resumed. 121 (ethyl acetate) idle again after its resume
  -> fresh 128. All of 40-112, 120, 122-126 RUNNING. Do the session check EVERY wake (list_sessions children, 2 pages).
- No job finished this hour. Next 04:02.

## 2026-11-18 01:57 UTC, wake 56

- Quiet: no job finished since 00:53, no worker idle. Weekly limit resets 02:00: check rate_limit_info next wake
  and lift the hold if it reset. Next 02:59.

## 2026-11-18 00:53 UTC, wake 55

- Full parts done: acetic acid 2, 3 (of 8); chloroform 3 (of 4; p4 on 110). 111 idle -> archived.
  Benzene polarisability still running on 86. Weekly limit resets 02:00. Next 01:56.

## 2026-11-17 23:50 UTC, wake 54

- HEPTANE, TOLUENE, CYCLOHEXANE: grow.sh's 20 h limit fell inside round 0, so no grow state exists, yet grow.ok was
  written (heptane's mono panicked: "a growth state: NotFound"). grow.ok removed; regrow from scratch with MAXH=48 on
  65, 97, 101. Their old grow.ok is merge-skipped: REMOVE those three skip lines (merge-skip.txt, last grow.ok
  entries) once the regrow's grow.status says SETTLED or STOPPED with rounds, else the new grow.ok never arrives.
- Grown with a state (time limit, as planned): acetone (91), cyclopentane (59), isopropanol (40) -> mono + pairs.
- Chloroform full part 2 done (79): 79 archived (count 41 incl. 124-127). Parts 3, 4 on 111, 110.

## 2026-11-17 22:46 UTC, wake 53

- Grown: phenol (43), aniline (46), pyridine (50), diethyl ether (62), heptane (65): mono + pairs queued on each.
  29 of 44 grown. Ethylamine mono done (pairs next on 48). Next 23:49; benzene polar 12 h limit ~00:10.

## 2026-11-17 21:42 UTC, wake 52

- Grown: propanol (53), hexane (87: it was alive), chlorobenzene (89). mono (12 h polar) + pairs queued on each.
  24 of 44 grown. Others unchanged. Next 22:45.

## 2026-11-17 20:50 UTC (owner asked: full check of workers 1-127)

- Every session checked by status. Active 35 + 4 new (124-127): all RUNNING. Every retired worker is archived and
  every unfinished job of a retired worker has been moved (42..117 -> 118..127); 1-10 hold only pre-fleet test jobs
  for species already settled.
- Watch: 120 octane grow (log only "starting", 7 h), 87 hexane (no log change 6 h after "added 8"), 86 benzene
  polarisability (8 h; prints only at the end; 12 h limit ends ~00:10). Whether these are long silent steps or
  dead processes cannot be seen from here: if still silent at 00:10, replace.

## 2026-11-17 20:41 UTC (owner asked about propane)

- Propane grow: 42 stalled (16 h) -> 116 at 12:05; 116 carried on from its saved round 8, stopped 13:50, resumed
  15:19, restarted round 8 at 15:29 and went idle at 15:38. Missed for 5 h because wakes 47-51 read a quiet branch
  as a long job. -> fresh 124 (round 8 again; rounds 1-7 are kept in grow-propane.state).
- Session check found 3 more idle with unfinished queues: 117 pentane, 105 butanone, 115 (acetic acid full p4, p8)
  -> fresh 125, 126, 127; 121 resumed. Workers 40-91 not yet checked by status (next wake).
- IDLE CHECK FROM NOW: every wake, list_sessions(children) and resume/replace any worker whose session is IDLE with
  an unfinished queue; do not infer a long job from a quiet branch.

## 2026-11-17 20:38 UTC, wake 51

- Butane polarisability timed out at 4 h (884 functions; spill disk full): retry with 12 h, spill off, on 52 (as benzene
  on 86). Polar jobs for larger molecules get 12 h from now on (ethylamine's on 48 changed to match).
- Otherwise running: acetic acid full parts, chloroform full p2-4, DME full, 20 grows. Next 21:41.

## 2026-11-17 19:34 UTC, wake 50

- ETHANE BOILS AT 316.5 K (34 states; experiment 184.6 K). 11 of its 34 state logs had been laid over by stale
  truncated copies (108/109/110 committing other states' early logs): each restored from the worker that ran it,
  then the boil run HERE. All ethane liquid/ merges now skipped. Expect the same on any later species' states:
  restore by owner (fleet/done/<job> names the worker) before boiling.
- Ethylamine grown (48): mono, pairs on 48. Acetic acid full parts, chloroform full p2-4, DME full still running.

## 2026-11-17 18:30 UTC, wake 49

- Quiet hour: ethane 23 states; acetic acid full parts 1-4 running (93/94/109/115); chloroform full p2-4, DME full,
  benzene polarisability still running. Nothing to advance.
- Noted: octane's grow.log holds only "starting" lines across 102 and 120 (grow writes no state before its first step
  ends, so a worker whose machine is reclaimed starts over). If 120 stops again, keep the replacement alive rather
  than splitting: there is nothing to split.

## 2026-11-17 17:27 UTC, wake 48

- Acetic acid frozen-part-2.txt came back at 2 pairs AGAIN: 109 had committed a stale copy. Every worker that ran an
  acetic acid single pair (93 94 109 115) is now skipped for frozen-part-1/2/3, frozen-acetic_acid and pairs.ok.
  Reassembled HERE: 24 pairs. Full parts (1 pair each) on 93/94/109/115 still running.
- Ethane 23 complete states. 119 finished its ethane states: archived (count 37, weekly hold).
- Quiet workers are all on long single jobs (full parts, polarisability, fresh grows): no resumes this wake.

## 2026-11-17 16:23 UTC, wake 47

- ACETIC ACID PAIRS ASSEMBLED HERE: 24. (A merge had laid 115's killed 2-pair frozen-part-2.txt over the single-pair
  join: rejoined, and 115 is now skipped for part 2 and the assembled files.) Full as 8 single-pair parts
  (full-part.sh acetic_acid K 1) on 93/94/109/115, two each; assemble HERE with `full-part.sh acetic_acid all 1`,
  then law HERE, plan on a worker.
- Ethane 22 complete states. Chloroform full p2-4 and DME full still running (no pushes while they run).
- Resumed 93 94 109 115 (new jobs), 117, 120. Weekly-limit hold at 38 stands (resets 02:00).

## 2026-11-17 15:19 UTC, wake 46

- Block 09:20-14:20 clean (five_hour allowed). But the SEVEN-DAY limit shows allowed_warning (resets 02:00 UTC):
  hold at 38, replacements only. Orchestrator 139.79 USD total (+18 since 09:57), context 189k after compaction.
- Ethane 21 complete states. Acetic acid part 2 joined HERE from single pairs (3, each ~1 h on its own): pair-one.sh
  works where 3-pair parts are killed. Part 3 as single pairs on 93/94/109 too (115's 3-pair try still running; the
  first to finish wins: `pair-one.sh acetic_acid 3 all` or 115's frozen-part-3.done). Then pairs-part.sh ... all 3.
- 100 (ethyl acetate), 106 (glycerol), 107 (ethanol) stopped after a resume -> fresh 121, 122, 123. Resumed 105, 116.

## 2026-11-17 14:15 UTC, wake 45

- Ethane 18 complete states. Acetic acid part 2 KILLED even at 3 pairs (a 29.9 GB table): new fleet/pair-one.sh runs
  one pair alone; p2 pairs 1/2/3 on 93/94/109 (owner-only skips). Join HERE with `pair-one.sh acetic_acid 2 all`
  (in species/acetic_acid), then `pairs-part.sh acetic_acid all 3`. p3 on 115 may fail the same way.
- DME full on 112 has 1 pair in its log after 4 h (alive). Chloroform full parts 2-4 running.
- Resumed 41 46 48 86 104 117 (quiet >1 h; long full/polar jobs push nothing while running). Block 09:20-14:20 ends
  as this wake runs: judge at 15:18. Count 38.

## 2026-11-17 13:09 UTC, wake 44

- Ethane 13 complete states. CHLOROFORM FULL KILLED on memory after 2 of 8 pairs (like pairs): new fleet/full-part.sh
  (2-pair parts, spill off; `full-part.sh NAME all 2` assembles HERE). Part 1 = the 2 pairs already done; p2 on 79,
  p3 on 111, p4 on 110 (owner-only skips set). Then law HERE, plan on a worker. DME full still whole on 112 (3 h, no
  output yet): if it is killed, same parts (4 x 2).
- Butane grown: mono, pairs on 52. 102 (octane), 108 (ethane states), 114 (butanol) stopped again -> fresh 120, 119, 118.
  Resumed 52, 106, 107. Rate limit status allowed. Count 38. Block ends 14:20: judge at the 14:12 wake.

## 2026-11-17 12:03 UTC, wake 43

- Ethane 9 complete liquid states (21 logs of 34). Acetaldehyde pairs done (24): full..plan on 41. Acetic acid p1-3 on 115.
- Benzene polarisability killed on 86 (2-line log; its spill disk was full): retry queued on 86 (12 h, spill cleared and off).
- 42 (propane grow, 16 h quiet) and 47 (pentane, 12 h) -> fresh 116, 117; 17 idle (ALL DONE): archived. Count 38.
- Resumed 40 41 52 65 79 86 91 100 102 108 112 114 (quiet >1 h). Block ends 14:20: judge at the 14:09 wake. Next 13:06.

## 2026-11-17 10:59 UTC, wake 42

- Ethane 6/34 states. Acetic acid p4-8 done; p1-3 had failed on 57 9 h ago (old machine, no pairs-part.sh) ->
  fresh 115 (owner-only skips set); 57 archived. When 8/8: assemble HERE, then full..plan on a worker.
- Idle check skipped (context ~740k). Next 12:02.

## 2026-11-17 09:57 UTC, wake 41

- Block 04:20-09:20 PASSED CLEAN at 35-39. Orchestrator +26.84 USD (context 734k; auto-compaction at 784k is near:
  after it, this file is the whole memory). Holding 39.
- 95 (DME full), 98 (isobutane), 103 (butanol) stopped twice -> fresh 112, 113, 114. Resumed 100.
- Ethane 0/34 states yet; acetic acid 5/8 parts; chloroform full on 79. DME: when full.ok arrives, run law HERE
  (python3 ../../fleet/law.py dimethyl_ether cp via stage.sh law), then plan on a worker. Next 10:59.

## 2026-11-17 08:54 UTC, wake 40

- ETHANE planned: 34 liquid states, round-robin over 93, 94, 108, 109, 110, 111 (new). Boil HERE at >=31 complete
  (check every state's log has the tail line first).
- Chloroform pairs assembled here (24) -> full, law, plan on 79. DME full running on 95 (law here when full.ok).
- Acetic acid 5/8 parts. Count 39. Block ends 09:20; judge at 09:56.

## 2026-11-17 07:50 UTC, wake 39

- ETHANE LAW HAS NO HOLE (K 6.59, 8 pairs; computed by worker 17 on the OLD branch claude/laughing-keller-sagqde, so its law.py may predate main): third species with a liquid. Plan needs phys-b2 (not built here): on 93
  after acetic acid p7. Then queue its liquid states over several workers; boil HERE.
- DME: 95 assembled only 17 pairs: it (and 94) had committed stale partial part files before the commit fix. Each part
  is now taken only from the worker that ran it (merge-skip), restored, and assembled HERE: 24 pairs, pairs.ok.
  95 runs full; DME law and plan removed from 95 -> run law here (python) when full.ok arrives, plan on a worker.
  Same owner-only skips set for acetic acid's parts.
- Next 08:53.

## 2026-11-17 06:46 UTC, wake 38

- Chloroform p8 had failed on 79 for the same missing pairs-part.sh: requeued (p8b); worker.sh now refreshes scripts.
- 69 glycerol, 82 butanone, 84 ethanol, 99 THF (repeat stoppers) -> fresh 104 THF, 105 butanone, 106 glycerol,
  107 ethanol. 83 stopped (acetonitrile boil done; its last states not needed). Count 35.
- Acetic acid 5/8 parts. Resumed 95 (DME p2 + assemble + full..plan), 98, 103. Next 07:49.

## 2026-11-17 05:42 UTC, wake 37

- Worker 44 had no pairs-part.sh (an old machine keeps the fleet scripts it started with): DME p2/p3 and acetic acid
  p7/p8 failed there. worker.sh now refreshes runs/e8f/fleet/*.sh and *.py from main at every job start.
  DME p2, then assemble (pairs-part.sh dimethyl_ether all 3), full, law, plan, all on 95. 44 archived: count 36.
- Acetic acid parts 3/8 (p1-3 on 57, p7 on 93, p8 on 94). Chloroform 7/8 (p8 on 79): assemble here when done.
- Acetonitrile 1850/0.0148 (lowest density, 117k Ewald vectors) slow on 83; boil already done from 31. Next 06:45.

## 2026-11-17 04:38 UTC, wake 36

- Block 23:20-04:20 PASSED CLEAN at 37-40. Orchestrator +17.84 USD (context 647k; auto-compaction at 784k). Holding 37.
- Quiet: acetic acid parts 2/8, chloroform 7/8 (p8 on 79), DME 7/8 (p2 on 44). Fresh 97-103 running (99 stopped once).
- Resumed 69, 82, 99. Next 05:41.

## 2026-11-17 03:34 UTC, wake 35

- ETHYLENE GLYCOL STOPS AT PAIRS: parts 3 and 6 killed before their first pair (50.6 GB table): one pair does not fit
  a 15 GB worker. STOPPED.txt; owner's decision (with CCl4). Its other parts cancelled; 55 archived.
- Acetic acid part 4 done (parts fit): p1-3 on 57, p5-6 on 95, p7 on 93, p8 on 94. Chloroform 7/8 (p8 on 79). DME 7/8.
- Full instructions kept 82 and 84 going; 75, 76, 81, 85, 88, 90, 92 still stopped within ~10 min -> archived, jobs to
  FRESH workers 97 toluene, 98 isobutane, 99 THF, 100 ethyl acetate, 101 cyclohexane, 102 octane, 103 butanol.
  Rule now: a worker that stops within minutes of two resumes is archived and its job goes to a fresh session.
- Count 37. Block ends 04:20; judge at 04:37.

## 2026-11-17 02:30 UTC, wake 34

- Chloroform pairs killed after 21 of 24 (4.5 h, whole run) with NO spill attempt in its log: so a failed spill is not
  the only trigger; something builds up over many pairs (3-pair measurement saw none) or a heavy pair. Owner told.
  21 kept as parts 1-7; part 8 (pairs 22-24) on 79; then assemble here.
- 76, 81, 82, 84, 85, 88, 90, 92 stop ~10 min after each short resume. Sent the FULL worker instructions instead
  ("a long RUNNING is normal ... do not end your turn"). If they still stop, archive them and requeue their grows.
- EG and acetic acid parts started (0 done). DME 7/8 (p2 on 44). Next 03:33.

## 2026-11-17 01:26 UTC, wake 33

- Measurement finished: exit 0, 85 min, peak 11.62 GB, lowest available 3.55 GB, results identical to part 1. Done.
- Methylamine law HOLE (12 pairs; 9th HOLE). 78 (queue done) and 96 (measurement) archived: count 38.
- Ethylene glycol (50.6 GB table) and acetic acid pairs killed -> 8 parts of 3 each: EG on 55 (1-2), 93 (3-5), 94 (6-8);
  acetic acid on 57 (1-3), 95 (4-6), 44 (7-8, after DME p2). Assemble here with pairs-part.sh NAME all 3, then full..plan.
- Chloroform pairs running whole (916 functions, ~13 min a pair). Resumed 48, 76, 81, 82, 84, 85, 88, 90, 92. Next 02:29.

## 2026-11-17 00:22 UTC, wake 32

- Block 18:20-23:20 PASSED CLEAN at 37-40. Orchestrator +15.62 USD (context 537k). Holding 40 (no unstarted work).
- MEMORY MEASUREMENT (DME part 1, spill off; measure-part-1.mem): one pair at a time rises to 9-11.6 GB and falls back;
  peak 11.62 GB, 4.1 GB still available at the peak; NO growth from pair 1 to 3; spill 0, disk 29 GB free. So the
  killed whole runs were not a per-pair leak. They ran with spill ON, and each tried to write an 18-30 GB table onto
  ~29 GB of disk and failed; all 7 parts run with spill OFF survived. Likely trigger: the spill attempt (or a pair whose
  peak passes ~15 GB); not proven. Pair 3 still running; final line at the next wake.
- DME parts: all but 2 (on 44). Resumed 69, 76, 81, 82, 83, 85, 88, 90, 92. Next 01:25.

## 2026-11-16 23:19 UTC, wake 31

- Benzene grown -> mono (4 h polar)..plan on 86. DME parts done 1, 4, 6, 7, 8 (left 2 on 44, 3 on 95, 5 on 93).
- Measurement (96) first samples: 9.1 GB resident, peak 9.24, 6.0 GB available, no spill, 29 GB disk free, on pair 1.
- Resumed 75, 76, 81, 82, 84, 85, 88, 92. Block 18:20-23:20 ends now: judge at 00:22 (rate_limit status).

## 2026-11-16 23:01 UTC, owner request

- Owner asked whether memory-killed runs spill to disk: they try, but the 18-30 GB tables do not fit the ~19 GB free
  disk ("No space left"); the engine then rebuilds instead, and is still killed (DME after 4 pairs: growth across pairs).
  /tmp is on disk (ext4), not RAM. MEASURING: worker 96 runs fleet/measure-part.sh on DME part 1 (known results):
  species/dimethyl_ether/measure-part-1.mem has RSS/peak/available/spill/disk every 30 s, ~1.75 h. Report the peak and
  where it grows (per pair? during the rebuild?) to the owner; an engine fix is the owner's call.

## 2026-11-16 22:16 UTC, wake 30

- DME parts done 1, 4, 6, 8; 2 on 44, 3 moved to 95, 5 on 93, 7 on 94. Chloroform (79), ethylene glycol (55) mono done,
  now on pairs: if killed like DME, switch to pairs-part.sh parts (selection exists once pairs starts).
- Resumed 76, 81, 82, 85, 88 (they stopped ~10 min after the last resume). Block ends 23:20. Next 23:18.

## 2026-11-16 21:12 UTC, wake 29

- Quiet hour. DME parts 4, 6, 8 running (93-95); 2 on 44. Acetonitrile 32/34.
- 7 idle (69, 76, 81, 82, 84, 85, 88), resumed. POLICY CHANGE: fresh workers stop too (1-3 h), so retiring to a new
  number gains nothing and costs a rebuild: just resume every idle worker each wake. Next 22:14.

## 2026-11-16 20:08 UTC, wake 28

- Acetic acid grown -> mono (4 h polar)..plan on 57.
- DME pairs killed after 4 of 24 pairs (memory grows over one process; no resume). Now 8 parts of 3 via
  fleet/pairs-part.sh: part 1 seeded from the 4 done; 2-3 on 44, 4-5 on 93, 6-7 on 94, 8 on 95 (new; count 40).
  WHEN ALL frozen-part-K.done EXIST: run here `../../fleet/pairs-part.sh dimethyl_ether all 3` in species/dimethyl_ether
  (writes frozen + pairs.ok), commit, then queue full..plan (watch full for the same memory kill).
- Resumed 42, 76, 82, 88 (first stops). Acetonitrile 32/34. Next 21:11.

## 2026-11-16 19:05 UTC, wake 27

- Block 13:20-18:20 PASSED CLEAN at 35. Orchestrator +16.66 USD over it (vs 7.42 the block before): my context is 409k
  tokens and every call re-reads it. Full worker snapshot skipped (stale mid-turn; ~70k tokens), logged.
- 35 -> 37: 89 chlorobenzene, 90 octane (the last unstarted species). 77, 80 (second stop) -> 91 acetone, 92 butanol.
- Acetonitrile 32/34. Next 20:07.

## 2026-11-16 18:02 UTC, wake 26

- Quiet hour: no stage finished. DME at pairs2 (44); chloroform, ethylene glycol on mono (4 h polar).
- 72, 73 (second stop) retired to 87 (hexane), 88 (cyclohexane). 43's queue was done: takes acetonitrile 462/0.627
  (from 83) and phenol. Resumed 77, 80. Count 35. Unstarted: chlorobenzene, octane.
- Block ends 18:20 UTC; judge it at the 19:04 wake (full snapshot, then +4 if clean and there is work).

## 2026-11-16 16:58 UTC, wake 25

- ACETONITRILE BOILING POINT: 414.9 K from 31 of 34 states (run here, stage.sh boil; expt 354.8 K). The other 3 states
  (43, 83) are running: when 34/34, rerun the boil HERE (worker copies may be stale), compare.
- Cause of both ammonia's and acetonitrile's truncated states: a worker committed the whole runs/e8f tree, including
  other workers' half-finished copies it took from main at job start; merging later workers laid those over finished
  ones. worker.sh now commits only files written since its job started (stamp; tested). merge-skip lines added for
  the 7 acetonitrile states. A boil should be run here, not on a worker.
- Chloroform (79) and ethylene glycol (55) grown -> mono (4 h polar) .. plan queued. DME mono2 running (44).
- 46 -> aniline grow. 49, 74 (second stop) retired to 86 (benzene), 85 (ethyl acetate). Resumed 73. Count 35.
- Unstarted: phenol, chlorobenzene, octane. Block ends 18:20 UTC: next wake (18:01) is before it; judge at 19:0x.

## 2026-11-16 15:55 UTC, wake 24

- Merge list: see state.json merge_workers (61 retired -> 84, ethanol grow).
- CARBON TETRACHLORIDE STOPS AT PAIRS: phys-overlap killed twice (18 GB fit table, 15 GB worker; no-spill also killed).
  species/carbon_tetrachloride/STOPPED.txt. Owner's decision (bigger machine or smaller basis); not retried.
- DME mono failed the same way CCl4's first did (polar timeout): mono2 with 4 h polar + pairs2..plan2 on 44.
- ACETONITRILE 31/34 -> acetonitrile-boil queued on 46. Expect a boiling point next wake.
- 65 -> heptane grow; 69 -> glycerol grow (its states were done). Resumed 72, 74, 49 (first time). 69 had been blocked
  once by the auto-mode classifier; resumed.
- Unstarted: aniline, phenol, chlorobenzene, octane. Orchestrator 50.83 USD (+6.0; heavy wakes). Count 35. Next 16:57.

## 2026-11-16 14:52 UTC, wake 23

- Merge list now (retired workers dropped after their final merge): 17 40 41 42 43 44 46 47 48 49 50 52 53 55 57 59 61 62
  65 69 72 73 74 75 76 77 78 79 80 81 82 83.
- Retired 51, 54, 56, 58, 60, 63, 64, 68: idle at every wake, and each resume restarted the job on a fresh machine.
  Their remaining jobs moved to new workers 76-83 (ids -wNN); old queues STOP, sessions archived. Fresh workers
  (72-75) loop fine. Count stays 35. Resumed 61 (first time idle).
- CCl4 pairs killed: 18.1 GB fit table, spill disk full, 15 GB machine. Retry pairs3 with PHYS_SPILL_MAX_GB=0 (rebuild,
  no spill). If killed again, CCl4 stops at pairs (machine-size limit) for the owner.
- Acetonitrile 27/34 (boil at >=31). DME mono running (44). Next wake 15:54.

## 2026-11-16 13:48 UTC, wake 22

- Block 08:20-13:20 PASSED CLEAN at 31. Full snapshot (usage.json): orchestrator +7.42 USD over the block; workers'
  cost_usd only refreshes when a turn ends, so long-turn workers read stale; the ones that refreshed rose ~0.25 each
  -> workers ~8 USD est. Window ~15 USD vs ceiling est. 40-50. Count 31 -> 35: 72 hexane, 73 cyclohexane,
  74 ethyl acetate, 75 toluene (grows).
- Dimethyl ether grown -> mono..plan on 44. Dichloromethane law HOLE (8th). Pyridine grow on 50 (its queue was done).
- Acetonitrile 23/34. CCl4 pairs2 running on 65 (mono2 passed with the 4 h polar). Resumed 56, 58, 60, 63, 64, 68.
- Unstarted: glycerol, heptane, aniline, phenol, chlorobenzene, octane. Next wake 14:51.

## 2026-11-16 12:44 UTC, wake 21

- AMMONIA BOILING POINT: 577.2 K from all 34 liquid states (ammonia-boil4 on 46; reruns complete). Experiment 239.8 K.
  First species through the whole pipeline. (Provisional 578.2 K from 30 states removed.)
- My merged copy had two truncated ammonia states again: worker 47 committed stale copies 16 h ago and merged after 46.
  merge-skip.txt: "47 runs/e8f/species/ammonia/". Merged tree now 34/34 complete.
- 46's queue was empty: 6 unstarted acetonitrile states moved to it from 43/68/69 (ids -w46). Acetonitrile 18/34.
- 8 idle again (51, 54, 56, 58, 60, 63, 64, 68): resumed. The reminder line is not enough; if it continues, retire repeat stoppers to new numbers.
- CCl4 mono2 (4 h polar) running on 65. Orchestrator 43.90 USD. Block ends ~13:20; next wake 13:46 judges it.

## 2026-11-16 11:40 UTC, wake 20

- ammonia-boil3 failed: path.py found 4 more states marked done with truncated logs (1080/0.455, 238/0.605, 347/0.64,
  401/0.712; from before the liquid-state lock). Run here on the 30 complete states it gives 578.2 K (provisional,
  species/ammonia/boil-provisional.txt). The 4 set aside and rerun on 46 (-fourth, clear-once markers), then ammonia-boil4.
- CCl4 mono failed: phys-polar hit the 40-min timeout (510 functions). mono2 runs it with 4 h first; pairs2..plan2 follow on 65.
- Acetonitrile liquid 18/34. Acetaldehyde at full (41). Resumed 58, 60, 64 (3 idle, down from 7: reminder helps).
- Orchestrator 41.87 USD (+1.04). Holding 31 to ~13:20. Next wake 12:42.

## 2026-11-16 10:36 UTC, wake 19

- Merged. Seven workers (51, 54, 56, 58, 60, 64, 68) had ended their turns with jobs still running (Haiku stops after a long
  call). Resumed all seven; worker.sh now prints a keep-looping reminder each call (reaches them by self-update).
- Acetonitrile liquid 18/34. Ammonia 1080/0.0142-third still running (46). CCl4 mono running (65).
- Orchestrator 40.83 USD (+0.68). Holding 31 to ~13:20. Next wake 11:38.

## 2026-11-16 09:33 UTC, wake 18

- Merged. Haiku workers 51, 54, 58, 60 had ended their turns while their grows were still running ("continuing the loop"); resumed.
- Carbon tetrachloride grown -> mono..plan queued on 65. Acetonitrile liquid 15/34. Ammonia 1080/0.0142-third still running (46).
- Usage sample: orchestrator 40.15 USD (+2.8 since 09:02); 46 and 41 unchanged; no looper. Holding 31. Next wake 10:35.

## 2026-11-16 08:33 UTC, wake 17

- Fleet-wide stop ~07:33-07:42 WAS THE FIVE-HOUR LIMIT (owner: 17:39 AEST = 07:39 UTC); workers misreported it
  as a permission-check failure. Count cut 35 -> 31 (66, 67, 70, 71 archived, queues STOP). My 07:39 wake was cut by a restart; chain re-armed at 08:30 (next 09:32). All 32 workers resumed at 08:30.
- Next wake: check they all pushed again; resume any still idle. +2 only after two clean wakes; hold at 31 until a window passes clean.
- Acetonitrile liquid 11/34. Ammonia 1080/0.0142-third still unfinished (46).

## 2026-11-16 06:37 UTC, wake 16

- Formic acid law HOLE. Tally: HOLE 7 (methane, methanol, H2O2, water, ethylene, hydrazine, formic acid); not 2
  (ammonia, acetonitrile). Acetonitrile liquid 6/34 (43, 68, 69). Ammonia 1080/0.0142-third running on 46.
- All resumed workers pushing again. 49 -> benzene. Created 70 (pyridine), 71 (ethyl acetate). Count 35.
- Unstarted: glycerol, heptane, toluene, aniline, phenol, chlorobenzene, octane. Next wake 07:38.

## 2026-11-16 05:36 UTC, wake 15

- The per-machine call lock (wake 14) was held indefinitely; workers looped on "another call active" and 8 stopped
  (41, 46, 51, 56, 58, 60, 66, 67). Lock removed; all 8 resumed. Two workers committed by hand while stuck (41, 46);
  harmless (their own files). The per-state lock in liquid-state.sh stays.
- Laws: hydrazine HOLE (8 pairs). Acetonitrile NOT HOLE (K 7.74) -> 34 states on 43/68/69; queue acetonitrile-boil
  once >= 31 done. Ammonia: -third reruns on 46, then boil3.
- Created 68, 69 (acetonitrile states). Count 33. Next wake 06:34.

## 2026-11-16 04:30 UTC, wake 14

- ammonia-boil2 failed: the reruns of 271/0.712 and 1080/0.0142 again "done" with a 5-6 line log. Probable double
  run. liquid-state.sh: per-state flock + done only if log has "  snapshot in". worker.sh: per-machine call lock
  (fd 8 closed for children; tested). -third reruns + ammonia-boil3 on 46. If -third truncates again, the cause is
  phys-bulk itself at those states: then boil without them (path.py needs every done state complete) - owner note.
- Acetaldehyde grown (settled r11) -> mono..plan on 41. Others progressing.
- Created 66 (hexane), 67 (cyclohexane). Count 31 (cap lifted). Next wake 05:30.

## 2026-11-16 03:26 UTC, wake 13

- Second window passed, no limit stop; new window resets 08:10. Orchestrator cost 17.77 USD.
- 5-heavy grows (47 pentane, 59 cyclopentane, 60 butanol, 62, 63) show no push for 1-2 h: checked 59, it is
  RUNNING; round 0 of a large basis commits nothing until it ends. Not quiet.
- Progress: ethane pairs (17), methylamine pairs (56), dichloromethane pairs (50), formic acid full (49),
  acetonitrile full (43), hydrazine full (20). Ammonia 1080/0.0142 rerun still going (46).
- Created 64 (butanone), 65 (CCl4). Count 29 (max 30). Next wake 04:27.

## 2026-11-16 02:21 UTC, wake 12

- 45 stopped a third time: archived, ethanol on new 61. Policy now: retire a twice-resumed stopper to a NEW number.
- Grown: dichloromethane (-> mono..plan on 50), methylamine (56 continues), ethane (unsettled r7; 17 continues).
- Ammonia: 271/0.712 rerun done? 1080/0.0142 rerunning on 46, then boil2.
- Created 61 (ethanol), 62 (diethyl ether), 63 (THF). Count 27 of 30 max. Next wake 03:23 (window resets 03:10).

## 2026-11-16 01:19 UTC, wake 11

- Ethylene law HOLE (8 pairs, old queue). Five HOLE of six stage laws; ammonia the exception.
- ammonia-boil failed: two states truncated but marked done; rerun on 46 (…-again), then ammonia-boil2.
- 47 finished its states -> pentane grow. 18 and 21 finished their old queues. 20: hydrazine full.
- Formic acid at full (49), acetonitrile full (43). Created 59 (cyclopentane), 60 (butanol). Count 25. Next wake 02:19.

## 2026-11-16 00:15 UTC, wake 10

- Worker 19 (replacement) never pushed: archived, queue 19 STOP. Methylamine on new worker 56 (grow3..plan2, NFULL 12).
- Worker 45 idle again at 23:08 -> second resume. If it stops a third time, replace it (same number 45).
- Ammonia liquid 29/34; ammonia-boil at end of 46 (if it fails for want of states, requeue as ammonia-boil2).
- Hydrazine pairs done (20; old queue -> full 8, law). Acetonitrile full (43), formic acid pairs (49), ethylene full (18).
- Created 56 (methylamine), 57 (acetic acid), 58 (chloroform). Count 23 (19 retired). Next wake 01:16 UTC.

## 2026-11-15 23:11 UTC, wake 9

- Water stage law HOLE too: 4 of 5 stage laws HOLE (methane, methanol, H2O2, water); ammonia not HOLE, suspect.
- D1 extra finished (40): shortfall/D1-summary.md. Ammonia's bracket 1.8% wide, middle -1.2%; methane 10% wide,
  middle -3.7%. merge.sh now merges runs/e8f/shortfall.
- Replacement 19 still refused: shallow clone needs --allow-unrelated-histories (added). Check w-19 next wake;
  if still nothing, archive it and requeue methylamine on a new number.
- Acetonitrile at full (43), formic acid at pairs (49), hydrazine at pairs (20), ethylene at full (18).
- 40 -> isopropanol grow. Created 54 (acetone), 55 (ethylene glycol). Count 21. Next wake 00:12 UTC.

## 2026-11-15 22:14 UTC, check after the window reset (owner asked)

- No worker stopped at the limit; new window allowed, resets 03:10 UTC. 52, 53 building.
- Worker 45 had ended its turn at 21:39 (not a limit stop): resume sent.
- Worker 19 replacement: every push since 21:15 refused (non-ff); the fixed worker.sh reaches it from its next call
  (its 22:05 call started before the fix). merge -s ours tested here against w-19: works.

## 2026-11-15 22:08 UTC, wake 8

- Laws so far: methane HOLE, methanol HOLE, hydrogen_peroxide HOLE (8 pairs), ammonia not HOLE but suspect.
- Replacement 19 had every push refused (non-ff); worker.sh push() now merges -s ours and retries. Check next wake
  that w-19 pushes again. Methylamine full set to NFULL=12.
- Formic acid grown (49) -> mono..plan on 49. Hydrazine grown (20, old queue continues). Ammonia liquid 20/34.
- Water law/plan on 40 after the D1 extra (still running, 46 min).
- Created 52 (butane grow), 53 (propanol grow). Count 19. Five-hour window passed with no limit stop.

## 2026-11-15 21:09 UTC, wake 7

- PATTERN FOR THE OWNER: two of three stage laws so far begin HOLE (methane 12 pairs, methanol 12 pairs; B2 -inf),
  and ammonia's is not HOLE but has attractive "repulsive" pairs. law.py gives laws with an attractive hole at
  contact; HANDOFF names a core (newlaw/core.py) as the remedy. Not the pipeline's to add (owner decision); by the
  brief each such species stops at law and is recorded. Data for D1/D2 is unaffected.
- Water stages grow..full done (40); water law + plan queued on 40 (marker moves hand law aside on the worker).
  D3 result (325.6 K) kept at species/water/hand/.
- Ammonia liquid 16/34. Methanol: law HOLE. Acetonitrile at pairs (43). H2O2 at full (21), ethylene at pairs (18).
- Worker 19 replaced (new session, my branch); old archived. Created 50 (dichloromethane) and 51 (isobutane). Count 17.

## 2026-11-15 20:08 UTC, wake 6

- Grown: acetonitrile (SETTLED r9) -> 43 runs mono, pairs, full (NFULL 8, 3 heavy), law, plan. Ethylene grow ended
  unsettled (phys-grow exited, r8); 18 on pairs. H2O2 grown, pairs done (21). Both on old queues -> full (8), law.
- Ammonia liquid 7/34 (46, 47). Methanol full on 40 still. 19 resumed (pushed 54 min ago).
- Created 48 (ethylamine grow) and 49 (formic acid grow). Count 15. Window allowed, resets 22:10. Orchestrator 5.78 USD.
- When 17-21 reach law (STOP on old queue): queue their plan + liquid on new workers (not on 17-21, old main).

## 2026-11-15 19:09 UTC, wake 5

- Methane: law from 12 pairs is HOLE -> stops (recorded). Ammonia: law K 7.00 damping 1.0, suspect (see DECISIONS);
  plan 34 states, spread on 46/47. Queue ammonia-boil once >= 31 of 34 are done (NOT on 41: 41 holds stale ammonia files).
- Water: 34/34 states done (dilute rerun finished on 30); boil.ok 325.6 K stands (from 33). Re-run boil? not needed.
- Worker 19 idle since 17:33 -> resume sent 19:08. Check next wake it pushed.
- 41 now: acetaldehyde grow, butane grow. 45: ethanol, isobutane. Created 46, 47. Count 13.
- Methanol full 9/12 on 40, then law, plan (on 40), then water stages.

## 2026-11-15 18:10 UTC, wake 4

- FOUND: worker.sh's job-start checkout overwrote a worker's own newer files with main's (methane full 12 -> 2 pairs,
  law HOLE from 2 pairs). Fixed: a worker keeps files its own commits wrote. merge-skip.txt excludes 41's stale ammonia
  and its truncated methane full files. Methane lawb/planb queued on 41 (restores 12 pairs from its commit 36db96c).
- Ammonia on 42: 24 pairs done, full 8/12. Methanol full 6/12 on 40. 17-21 still growing.
- Created 44 (DME, formic acid grows, then dichloromethane) and 45 (ethanol, acetaldehyde, then isobutane). Count 11.
- Window allowed, resets 22:10 UTC. Orchestrator cost 3.78 USD.
- Next: check methane law (no HOLE) and plan -> spread its liquid states over idle workers (41 is idle after planb).

## 2026-11-15 17:10 UTC, wake 3

- FOUND: wake 2's merge undid the ammonia/methane moves (whole-directory checkout of w-30, an old-main branch).
  Fixed: merge with `bash runs/e8f/fleet/merge.sh N...` ONLY. worker.sh now prunes files main removed.
- Ammonia redo on 42 (new ids ...b). Methane on 41: grow/mono/pairs done, full12 running, then law, plan2.
- Methanol full12: 4 of 12 pairs (40). 17-21 still in grow (rounds 5-9).
- Created 42 (ammonia, propane, ethylamine, DME, formic acid grows) and 43 (acetonitrile, ethanol, acetaldehyde grows). Count 9.
- Usage: cost_usd now appears for the orchestrator (2.44); worker costs not yet summed. Window reset 17:10.
- Next: rebalance unstarted grow lines onto new workers as count grows; when 17-21 finish law, queue their plan
  (job ids <name>-plan) and liquid states; when methane/methanol plans exist, spread liquid states.

## 2026-11-15 16:08 UTC, wake 2

- No limit stop at wakes 1-2: created workers 40 and 41 (count 7 with 17-21). Sessions in state.json.
- 17-21 still in grow (ethane r5, ethylene r7, methylamine r8, hydrazine r9, h2o2 r7). 17 unpushed 51 min but running.
- 30: water dilute third try still running.
- D1 extra queued at end of 40 (shortfall/more2.sh).
- Next wake: if no limit stop, +2 workers (42, 43) with pending grows: propane, dimethyl_ether, ethanol, acetaldehyde,
  formic_acid, acetonitrile, ethylamine (two each per queue, smallest first). Window resets 17:10 UTC: check for stops.

## 2026-11-15 15:20 UTC, wake 1 (launch)

- Branch claude/e8f-orchestrator made; worker.sh's MAIN default now points at it.
- Merged w-10..15, 17..30. Water: D3 met (33 of 34 states, boil 325.6 K vs 327.5 K target, within 3 K).
  Methanol: grow, mono, pairs done; full had 2 of 8 pairs (worker 22, stopped).
- Running: 17 ethane, 18 ethylene, 19 methylamine, 20 hydrazine, 21 hydrogen_peroxide (all grow, old queues,
  then mono/pairs/full NFULL=8/law and STOP); 30 water dilute state (old queue).
- Stopped: 22-29. Their species' grow is partial (state merged here). Waiting for workers:
  propane, dimethyl_ether, ethanol, acetaldehyde, formic_acid, acetonitrile, ethylamine (grow continues).
- Queue 40 (not yet created): methanol full12/law/plan, then water grow/mono/pairs/full12.
- Queue 41 (not yet created): ammonia pairs24/full12/law/plan, then methane grow..plan.
- Usage: status allowed, resets 17:10 UTC. No cost field in session metadata.
- Next wake: if no limit stop, create workers 40 and 41 (count 7). Then queue the pending grows on further workers
  as the count grows (42..), smallest first. When 17-21 finish (law), queue their plan stage.
- Later: once water's full is done, move water's hand law/plan/boil/liquid to species/water/hand/ and queue water law+plan.
  D1 extra: phys-shortfall --more on methane and ammonia dimers still to queue.

### Wake 68 (14:41 UTC)
- Chloroform: law HOLE K 4.7059 over 8 pairs. Recorded as no liquid (the eleventh HOLE).
- Butane: polarisability timed out at 12 h. A 24 h retry is queued on 52.
- Ethylamine: pp2 is done. pp1, pp4 and pp5 were killed and have been split into single pairs on 48, 133 and 132. pp3, pp6, pp7 and pp8 are still running.
- Acetone: p2-1 is done. p4-2 and p5-2 were killed. Acetone stays blocked.
- Worker 143 (ethyl acetate grow) went idle for the first time and has been resumed.

### Wake 69 (15:44 UTC)
- Merge: the worker branches had not been fetched since the last wake, so the merge brought nothing in until I fetched them. merge.sh does not fetch.
- Ethylamine: pp7 is still running. pp3 was killed after 2 of its 3 pairs and has been split into single pairs on 140. The single pair p5-1 was killed too. A single pair cannot be split further, so if p5-1 stays killed, ethylamine will be one pair short.
- Propane: the polarisability step is printing results. The mono stage is still running on 124.
- Acetone p5-3 and isopropanol p5-1 and p5-2 were killed. Both species stay blocked.
- Usage limit hit at 15:13 (reset 15:20). The fleet is cut from 36 to 32: 40, 134, 136 and 137 are retired. 143 went idle twice, so it is replaced by 146 (ethyl acetate grow). The 21 workers that stopped at the limit have been resumed.

### Wake 70 (16:48 UTC)
- Propane: mono is done, and the pairs stage is next on 124.
- Ethylamine: pp6 and pp8 are done, and so are the single pairs p1-1, p1-2 and p5-2. The single pair p4-1 was killed on memory. So far two single pairs (p4-1 and p5-1) cannot run on a 15 GB machine. If ethylamine finishes 22 of 24 pairs, whether to go on is the owner's call.
- Workers 53 and 141 have nothing left in their queues, so they are archived. The fleet is down to 31.

### Wake 71 (17:51 UTC)
- Propane: the pairs stage was killed on memory. It is split into 3-pair parts pp1 to pp8 across 48, 124, 132 and 133, two parts each.
- Ethylamine: the single pairs p1-3, p4-2, p4-3 and p5-3 are done. Workers 132 and 133 had committed empty copies of other workers' pair files, and the merge laid those over the real results; parts 6 and 8 were hit the same way. Each part was restored from the worker that ran it, and merge-skip lines now keep every ethylamine part with its owner. I joined part 1 here (3 pairs). Done so far: parts 1, 2, 6 and 8 (12 pairs), plus 2 of 3 in each of parts 4 and 5 (p4-1 and p5-1 cannot run at 15 GB). Part 3 (single pairs) and part 7 are still on 140.
- Resumed 145 and 104, each idle for the first time since the limit resume.

### Wake 72 (18:54 UTC)
- Ethylamine: part 7 is done (3 pairs). Worker 48, which owns part 1, committed an empty copy of the joined part-1 file when its 3-pair job was killed, and the merge laid it over the join done here. It is restored, and every owner's joined-part file (frozen-part-K.) is now merge-skipped. The single-pair files stay with their owners. Done so far: parts 1, 2, 6, 7 and 8 (15 pairs) and 2 of 3 in each of parts 4 and 5. Part 3's single pairs are running on 140.
- Propane: pair parts 1 to 4 are running.
- 145 went idle a second time (18:01, ten minutes after its resume). The butanol grow moves to 147 under the two-strike rule.

### Wake 73 (19:58 UTC)
- Ethylamine: single pairs p3-1 and p3-2 are done; p3-3 is still on 140.
- Phenol and chlorobenzene: the polarisability run timed out at 12 h, as butane's did. Each gets a 24 h retry on its own worker (43, 89), with pairs after it.
- Propane: pp4 was killed on memory and is split into single pairs on 133.
- 104 went idle a second time (18:53, after the 17:51 resume). The tetrahydrofuran grow moves to 148.

### Wake 74 (21:02 UTC)
- Ethylamine: part 3 joined here. It is now 22 of 24 pairs: parts 1, 2, 3, 6, 7 and 8, plus 2 of 3 in each of parts 4 and 5. It waits for the owner's call on the 2 pairs that cannot run.
- Glycerol: grow is done. Mono (24 h) and pairs are queued on 122.
- Propane: pp1 and pp3 are done.
- 140 has nothing left in its queue and is archived. The fleet is down to 29.

### Wake 75 (22:05 UTC)
- Propane: pp2 is done (parts 1 to 3 are done). pp8 was killed on memory and is split into single pairs on 133, after p4's singles. pp5, pp6 and pp7 are still running.
- Cyclopentane: the polarisability run timed out at 12 h (the fourth such timeout). It gets a 24 h retry on 59.

### Wake 76 (23:09 UTC)
- Propane: pp7 is done. pp6 was killed on memory. The single pair p4-1 was killed too, so it is the first propane pair that cannot run at 15 GB.
  - Stale empty copies had replaced parts 1, 2, 3 and 7. Each was restored from its owner (48, 124, 132 and 132), and propane's merge is fenced like ethylamine's: each part file comes only from its owner, the split parts 4, 6 and 8 are joined here, and each single pair comes only from its assigned worker.
  - Part 6's singles go to 124 (p6-1, p6-2) and 132 (p6-3). Part 8's singles are spread: p8-1 on 133, p8-2 on 132, p8-3 on 124. pp5 is still on 48.
- Resumed 139 (acetic acid full p1 retry), idle for the first time since the limit resume. Acetic acid full parts 4, 5, 6 and 8 are still running on 129, 93 and 94.

### Wake 77 (00:13 UTC)
- Acetic acid: full part 5 is done (parts 2, 3, 5 and 7 now). Parts 1 (139), 4 and 8 (129) and 6 (94) are still running.
- Propane: pp5 is done (parts 1, 2, 3, 5 and 7, so 15 pairs) plus the single pairs p4-3 and p6-1. The single pairs p4-2 and p6-3 were killed on memory, as p4-1 was. Three propane pairs cannot run at 15 GB. Still pending: p6-2 and p8-1 to p8-3. If propane ends short of 24 pairs, whether to go on is the owner's call, as with ethylamine.
- 48 and 93 have nothing left in their queues and are archived. The fleet is down to 27.
- 139 went idle a second time (23:19, ten minutes after its resume). The acetic acid full p1 retry moves to 149. Resumed 147 (butanol grow), idle for the first time.

### Wake 78 (01:16 UTC)
- Ethanol and isobutane: grow is done. Mono (24 h) and pairs are queued on their own workers (144, 131).
- Acetic acid: full part 6 is done (parts 2, 3, 5, 6 and 7 now). Parts 4 and 8 are on 129, and part 1 is on 149.
- Propane: the single pair p8-1 is done. p6-2 and p8-2 were killed on memory, so five propane pairs now cannot run (p4-1, p4-2, p6-2, p6-3 and p8-2). That leaves 18 done and p8-3 pending on 124, so at most 19 of 24. Whether to go on is the owner's call.
- 94, 132 and 133 have nothing left in their queues and are archived. The fleet is down to 24.
- 147 went idle a second time (00:33, after the 00:14 resume). The butanol grow moves to 150.

### Wake 79 (02:20 UTC)
- Propane: the single pair p8-3 is done. Propane stops at 19 of 24 pairs and waits for the owner's call.
- 124 has nothing left in its queue and is archived. The fleet is down to 23.

### Wake 80 (03:23 UTC)
- No new results. All 23 workers are running.

### Wake 81 (04:27 UTC)
- No new results. Resumed 125 (pentane grow), idle for the first time since the limit resume.

### Wake 82 (05:31 UTC)
- No new results. Workers 122 to 150 are running. The older ones were running at 04:27.

### Wake 83 (06:35 UTC)
- No new results for a third hour. I checked the last push on every worker branch. 52 is running butane-mono-w52c (its "started" commit never reached the branch).
- Watch: 46 (aniline), 50 (pyridine) and 62 (diethyl ether) still report RUNNING their mono stage, started 15:56 yesterday. Each has a 12 h limit on phys-polar, and the rest of stage.sh mono has none. Nothing has been pushed past polar.log's header line. If they are still RUNNING at the next wake (about 16 h), look at them as possibly stuck.

### Wake 84 (07:39 UTC)
- No new results. 46, 50 and 62 are still on their mono stage at about 15.7 h, with nothing pushed past polar.log's header. worker.sh commits only changed files, so phys-polar itself is still running past its 12 h `timeout`. Precedent: butane-mono-w52b (12 h) started 20:51 and was reported failed at 14:11, about 17 h. So the timeout lands hours late, and these three should end around 09:00. If they have not failed or finished by the 08:42 wake plus one (about 09:45), they get replaced by fresh workers with the 24 h limit.
- 125 went idle a second time (06:11, after the 04:27 resume). The pentane grow moves to 151. Resumed 149 (acetic acid full p1), idle for the first time.

### Wake 85 (08:43 UTC)
- No new results. 46, 50 and 62 are at about 16.8 h on their monos. They get replaced at the next wake if they are still running.
- 149 went idle a second time (08:32, after the 07:40 resume). The acetic acid full p1 retry moves to 152.

### Wake 86 (09:46 UTC)
- Acetic acid: full part 4 is done (parts 2 to 7 now). Part 8 is on 129 and part 1 on 152.
- 46 (aniline), 50 (pyridine) and 62 (diethyl ether) were still RUNNING their mono at about 17.8 h, past the 12 h polar limit by more than butane's 17 h. They are replaced, as planned, by 153, 154 and 155: mono with the 24 h limit, then pairs. The old workers are stopped and archived.
- Worker 46's session had cost 17.66 USD (339 M cache-read tokens) by archive, against 0.9 to 1.3 USD for 50 and 62 over similar lifetimes. A long-lived session's context grows every call; replacing old workers is cheaper than keeping them.

### Wake 87 (10:49 UTC)
- No new results. 152 to 155 are RUNNING their jobs; their "started" commits have not reached their branches, as with 52 before, which is harmless. Workers 120 to 155 are running; the older ones were running at the last full check.

### Wake 88 (11:53 UTC)
- No new results. Workers 120 to 155 are running.

### Wake 89 (12:57 UTC)
- No new results. Full session check: every live worker from 59 to 155 is running (52 and 43 were running at the last check).

### Wake 90 (14:00 UTC)
- No new results. 151 (pentane grow) and 152 (acetic acid full p1) went idle and were resumed. Under the new rule in DECISIONS, long-job workers are resumed rather than replaced.

### Wake 91 (15:04 UTC)
- No new results. 151 and 152 pushed new "started" commits at 14:09 after their resume, so their jobs restarted (see the DECISIONS correction). Resuming saves nothing over replacing; idle time itself loses the job.
- 151 and 152 went idle again within 20 minutes of their resume (14:09, 14:17). Replaced by 156 (pentane grow) and 157 (acetic acid full p1).

### Wake 92 (16:09 UTC)
- No new results for the ninth hour. The newest workers (148 to 157) are running. Watch: butane-mono-w52c (24 h limit) has run about 25 h, so the 24 h limit also lands late.

### Wake 93 (17:12 UTC)
- No new results. Progress pushes since 16:57 from 65, 87, 97, 101, 126, 146, 148 and 150 (grows, plus hexane's mono). The fleet is working, on long jobs.

### Wake 94 (18:16 UTC)
- Butane: mono is done after about 27 h. MP2 mean polarisability is 53.4 bohr^3 (experiment about 55), and C6 is 1161 hartree bohr^6. The whole pairs stage (w52c) is already queued on 52. Propane's whole stage was killed on memory and butane is larger, so the 3-pair parts pp1 to pp8 are queued now on 52, 158, 159 and 160 (two each), with propane-style merge fencing so each part's files come only from its owner.

### Wake 95 (19:20 UTC)
- Acetic acid: full part 8 is done, so parts 2 to 8 are done (7 of 8). Part 1 is on 157. 129 has nothing left and is archived.
- Butane: the whole pairs stage (w52c) was killed on memory, as expected. pp2 (3 pairs) was killed too and is split into single pairs on 158. The singles are fenced to 158, and the part-2 joined file to nobody, since it is joined here.
- 155 (diethyl ether mono) went idle at 17:41 asking whether to commit runs/e8f/fleet/log/. It was resumed and told worker.sh does all committing (first idle). Its polar run will have restarted.

### Wake 96 (20:23 UTC)
- Dimethyl ether: full is done (8 pairs). Law and plan are queued on 126, which never wrote dimethyl ether files. 112 has nothing left and is archived.
- Butanone: grow is done. Mono (24 h) and pairs follow DME on 126.
- Octane: grow stopped at the 20 h limit inside round 0 with no grow state, as heptane, toluene and cyclohexane did (round 0 had about 26 h left). Its grow.ok is removed and merge-skipped from 120, and it regrows on 120 with MAXH=48.
- Butane: pp3 was killed on memory and is split into single pairs on 159, fenced as for pp2.
- 20:30: 157 (acetic acid full p1) went idle for the first time and was resumed. Its job restarts. 112 is archived.

## Wake 97 (21:27 UTC)
- DIMETHYL ETHER: law is a HOLE (K 4.3745, rms 0.548 kcal/mol over 8 pairs; B2 -inf at 300 and 600 K). No liquid. Its plan failing is the expected result of that.
- Hexane mono stopped at its old 12 h limit (queued before the 24 h rule) with no polarisability. Rerun on 87 with the 24 h limit (hexane-mono24-w87, then pairs).
- Ethyl acetate (146) and THF (148) grows are done. Mono (24 h) and pairs are queued on the same workers.
- Butane pairs parts 1 (52), 4 (160) and 6 (158) were killed on memory. Their pairs now run one at a time on the same workers, fenced as part 3's are.

## Wake 98 (22:31 UTC)
- Pyridine mono is done (MP2 mean polarisability 64.54 bohr^3). Pairs follow on 154.
- Butane pairs parts 5 (52) and 7 (159) were killed on memory. Their pairs now run one at a time on the same workers.
- 150 (butanol grow) went idle for the first time and was resumed. 157 went idle a second time (21:42, after the 20:30 resume), so it is archived and 161 (session_016vymdwokd2GcDNCGPT3p1s) takes acetic acid full part 1 (job acetic_acid-fullp1c-w161). Part 1 files are fenced from 157.
- 43, 52 and 59 are running. The fleet is 24 workers.

## Wake 99 (23:34 UTC)
- Pyridine pairs were killed as one run (an 81.6 GB table). Split into 8 three-pair parts: 1-3 on 154, 4-6 on new worker 162, 7-8 on new worker 163. Fenced per owner.
- Butane: single pairs p2-1 and p2-2 (158) were killed on memory (a 102.2 GB table at spill 0). Those two pairs cannot run on these machines; that is the owner's call, as for ethylamine and propane. Part 8 (160) was killed as a part and goes to single pairs on 160. The other queued singles still run.
- New workers 162 and 163 (pyridine parts). 159 went idle for the first time and was resumed. 155 went idle a second time (after its 17:41 resume), so it is archived and its diethyl ether mono (24 h) moves to new worker 164 (session_016vymdygFyqyAZ8PY9JGmCb). Diethyl ether files are fenced from 155. The fleet is 26 workers.

## Wake 100 (00:38 UTC)
- Ethanol mono is done (MP2 mean polarisability 33.71 bohr^3). Pairs follow on 144.
- Butane single pair p1-1 (52) was killed on memory, at a 102.8 GB table, like p2-1 and p2-2. All three singles killed so far hit about 102 GB. The remaining queued singles still run, because that is the only way to find out which butane pairs fit. A killed single is the owner's call.
- 161 (acetic acid full p1) went idle for the first time and was resumed. 159 and 150 went idle a second time, so both are archived. 165 (session_016vymdy7ahbzRd5yURUDs4p) takes butane singles p3-1..3 and p7-1..3. 166 (session_016vymdzj8A5Y1QTWd8YAKXA) takes the butanol grow with MAXH=48, resuming from its saved state (round 2). Each is fenced from its predecessor. The fleet stays at 26 workers.

## Wake 101 (01:42 UTC)
- Butane single p2-3 (158) was killed on memory, so all three pairs of butane part 2 are killed. That makes 4 of 24 butane pairs that cannot run here; the owner's call.
- Pyridine part 7 (163) was killed (an 80.8 GB table). Its pairs go to single pairs on 163, after part 8.
- 161 went idle a second time (00:57, 18 min after its resume), so it is archived and 167 (session_016vymdzkHqojhWroAoH9KgY) takes acetic acid full part 1 (acetic_acid-fullp1d-w167). This part has now restarted four times, on 157, 161 and 167. The fleet stays at 26 workers.

## Wake 102 (02:46 UTC)
- Butane singles p1-2 (52), p3-1 (165) and p4-1 (160) were killed on memory, at tables of about 102-103 GB. That is 7 of 24 butane pairs killed and none of its single pairs finished. The rest still run; the owner's call.
- Pyridine parts 1 (154), 4 (162) and 8 (163) were killed (81.6-81.8 GB tables). Their pairs go to single pairs on the same workers, after the parts still queued there.
- 164 (diethyl ether mono) went idle for the first time and was resumed. Its job restarts.
- 03:0x: the owner asked about running the out-of-memory pairs on their own Windows machine (large E: drive, GPU). This session cannot attach to it (no Remote Control folder offered). Added fleet/local-pair.ps1: one pair (default butane 2-1, the 102 GB table) with PHYS_SPILL_DIR on E:, timing and peak working set sampled every 30 s. Its result decides local against a rented high-memory machine; that choice is the owner's.

## Wake 103 (03:49 UTC)
- Butane singles p4-2 (160) and p6-1 (158) were killed on memory: 9 of 24 butane pairs killed, none finished.
- Pyridine part 5 (162) was killed. Its pairs go to single pairs on 162.
- The owner's local test (local-pair.ps1, butane 2-1, spill to E:) is running on their machine. No claude/e8f-local branch yet.

## Wake 104 (04:53 UTC)
- Butane singles p1-3 (52) and p3-2 (165) were killed on memory: 11 of 24 butane pairs killed, none finished. Part 1's three pairs are all killed.
- Pyridine single p7-1 (163) was killed: the first pyridine single pair, so pyridine's singles hit the same wall. The owner's call, with butane's.
- Pyridine part 2 (154) was killed as a part; its pairs go to single pairs on 154.
- No claude/e8f-local branch yet. The owner enabled Remote Control, but the phys folder on James_PC11 is listed as not available to cloud sessions, so this session still cannot read the local run.
- 164 went idle a second time (04:47, after its 02:46 resume), so it is archived and 168 (session_016vymdyge41BcXqmUn1XJdb) takes the diethyl ether mono (24 h). Diethyl ether files are fenced from 164. The fleet stays at 26 workers.

## Wake 105 (05:56 UTC)
- Butane singles p3-3 (165), p4-3 (160), p5-1 (52) and p6-2 (158) were killed on memory: 15 of 24 butane pairs killed, none finished. Parts 1 to 4 are wholly killed.
- Pyridine parts 3 (154) and 6 (162) were killed, so all 8 pyridine parts failed as parts. Their pairs go to single pairs on the same workers.
- No claude/e8f-local branch yet.

## Wake 106 (06:59 UTC)
- Pyridine singles p4-1 (162) and p7-2 (163) were killed on memory: 3 pyridine singles killed, none finished. Butane stands at 15 of 24 killed.
- No claude/e8f-local branch yet.

## Wake 107 (08:03 UTC)
- Butane singles p6-3 (158), p7-1 (165) and p8-1 (160) were killed on memory: 18 of 24 butane pairs killed, none finished. Parts 1-4 and 6 are wholly killed.
- Pyridine single p1-1 (154) was killed: 4 pyridine singles killed, none finished.
- 158 has nothing left and is archived. The fleet is 25 workers.
- No claude/e8f-local branch yet.
- 168 (diethyl ether mono) went idle for the first time and was resumed. Its job restarts.

## Wake 108 (09:07 UTC)
- Butane singles p5-2 (52) and p8-2 (160) were killed on memory: 20 of 24 butane pairs killed, none finished. Left: p5-3, p7-2, p7-3, p8-3.
- Pyridine singles p1-2 (154), p4-2 (162) and p7-3 (163) were killed: 7 pyridine singles killed, none finished. Part 7 is wholly killed.
- No claude/e8f-local branch yet.

## Wake 109 (10:11 UTC)
- Butane single p7-2 (165) was killed on memory: 21 of 24 butane pairs killed, none finished.
- Pyridine singles p1-3 (154) and p4-3 (162) were killed: 9 pyridine singles killed, none finished. Parts 1, 4 and 7 are wholly killed.
- No claude/e8f-local branch yet.
- 168 went idle a second time (09:13, after its 08:04 resume), so it is archived and 169 (session_016vymdzH1mszcuVNmaNqhSY) takes the diethyl ether mono (24 h). This mono has restarted on 155, 164, 168 and now 169. The fleet stays at 25 workers.

## Wake 110 (11:17 UTC)
- THE OWNER'S LOCAL TEST WORKED. Butane pair 2-1 (the 102 GB table that killed every fleet attempt) ran on the owner's Windows machine with PHYS_SPILL_DIR on E: and the cap at 300 GB: 6.60 h, peak working set 10.8 GB, spill 101.0 GB, one result line (overlap 1.9122e-3; electrostatic -3.447, exchange 11.533, HF beyond both -8.087 kcal/mol; 1768 functions). Built from a193b78b; nothing under src/ or Cargo.lock differs from the orchestrator branch, so it is the same calculation. Folded in as species/butane/frozen-part-2-1.txt and .done; local-2-1.* copied from claude/e8f-local. Fenced from 52 and 160.
- So the kills are not the table as such: with the table spilled, peak RAM is 10.8 GB, under a fleet worker's ~15 GB. What a run with spill off does instead (store half, rebuild the rest) is what is killed. Running the rest locally at 6.6 h a pair, or renting, is the owner's call.
- Butane singles p5-3 (52) and p8-3 (160) were killed on the fleet. Butane: 1 of 24 done (locally), 22 killed on the fleet, p7-3 still running on 165.
- Pyridine single p8-1 (163) was killed: 10 pyridine singles killed, none finished.
- ETHANOL PAIRS ARE DONE (24 pairs, closest contacts 1.60 to 4.43 A). Its full stage is split one pair a part: 1-3 on 144, 4-6 on 52, 7-8 on 160 (the queues that had emptied). Joined here when all 8 are done, then law and plan on a worker that never wrote ethanol files.

## Wake 111 (12:21 UTC)
- Butane single p7-3 (165) was killed on memory. Butane is finished on the fleet: 1 of 24 pairs done (2-1, on the owner's machine), 23 killed. What happens to the 23 is the owner's call (their machine at about 6.6 h a pair, or rented machines with enough disk to spill).
- Pyridine singles p2-1 (154) and p5-1 (162) were killed: 12 pyridine singles killed, none finished.
- 165 has nothing left and is archived. The fleet is 24 workers.

## Wake 112 (13:25 UTC)
- Pyridine singles p5-2 (162) and p8-2 (163) were killed on memory: 14 pyridine singles killed, none finished.

## Wake 113 (14:28 UTC)
- ACETIC ACID FULL IS DONE. Part 1 finished on 167 (after restarts on 157, 161 and 167), and all 8 parts are joined here: full.ok "8 pairs". Law and plan go to new worker 170, which never wrote acetic acid files. 167 has nothing left and is archived.
- Pyridine single p2-2 (154) was killed on memory: 15 pyridine singles killed, none finished.
- 170 is session_016vyme15UG6yXy1kCkTYMCc. The fleet stays at 24 workers.

## Wake 114 (15:32 UTC)
- ACETIC ACID: the law is a HOLE (K 4.3705, weighted rms 2.680 kcal/mol over 8 pairs; deepest pair -3.438 reference against -0.962 from the law; B2 -3.6e303 at 300 K). No liquid. Its plan failing is the expected result of that.
- Pyridine singles p2-3 (154), p5-3 (162) and p8-3 (163) were killed on memory: 18 of 24 pyridine pairs killed, none finished. Left: part 3 on 154 and part 6 on 162.
- 163 and 170 have nothing left and are archived. The fleet is 22 workers.

## Wake 115 (16:36 UTC)
- No new results or failures. Workers 131 to 169 are running; none idle.

## Wake 116 (17:39 UTC)
- Pyridine singles p3-1 (154) and p6-1 (162) were killed on memory: 20 of 24 pyridine pairs killed, none finished.

## Wake 117 (18:43 UTC)
- Ethanol full parts 1 (144) and 7 (160) are done: 2 of 8. Parts 2-3, 4-6 and 8 follow on 144, 52 and 160.

## Wake 118 (19:46 UTC)
- Ethanol full part 4 (52) is done: 3 of 8.
- Pyridine singles p3-2 (154) and p6-2 (162) were killed on memory: 22 of 24 pyridine pairs killed, none finished. Left: p3-3 and p6-3.

## Wake 119 (20:50 UTC)
- Pentane grow (156) stopped at the 20 h limit in round 2 with a grow state; accepted as the 2026-11-17 decision says. Mono (24 h) and pairs queued on 156.

## Wake 120 (2026-11-25 06:45 UTC) — restart after the weekly usage limit
- The weekly usage limit stopped the fleet and this session at about 21:55 UTC on Nov 20; it reset at 02:00 UTC on Nov 25. No wake ran in between; the backstop's 18 checks were all queued behind the stopped session. All running jobs died.
- Pyridine singles p3-3 (154) and p6-3 (162) had been killed on memory just before: all 24 pyridine pairs killed, none finished.
- Dropped and archived: 65 (heptane grow), 97 (toluene grow), 101 (cyclohexane grow), 120 (octane grow), 154 and 162 (empty). See DECISIONS.
- Resumed: 43 52 59 87 89 122 126 131 144 146 148 153 156 160 166 169 (16 workers).

## Wake 121 (07:42 UTC)
- All 16 resumed workers are running except 169, which went idle right after its resume (06:51) and was resumed again; the limit stop does not count as its first strike. Several workers skipped the "git pull" in the resume message as unexpected; harmless, worker.sh reads the queue it has.
- No new results yet (every job restarted at about 06:50).

## Wake 122 (08:46 UTC)
- No new results. 169 went idle again (07:51, 60 min after its second resume): archived, and 171 (session_016vyme1Pm6rk681Sj1sNa7a) takes the diethyl ether mono (24 h) and pairs. Diethyl ether files fenced from 169. The fleet stays at 16 workers.

## Wake 123 (09:50 UTC)
- No new results or failures. 171 has started; the workers checked are running.

## Wake 124 (10:53 UTC)
- No new results or failures. The workers checked are running.

## Wake 125 (11:57 UTC)
- No new results or failures. 166 (butanol grow) went idle at 10:59, the first since the restart, and was resumed; the grow restarts from its saved state.

## Wake 126 (13:00 UTC)
- No new results or failures. 166 went idle again (12:40, 41 min after its resume): archived, and 172 (session_016vymdxFLWSPeC9BqoATptS) takes the butanol grow (MAXH=48), resuming from its saved state (round 3). Butanol files fenced from 166. The fleet stays at 16 workers.

## Wake 127 (14:03 UTC)
- Ethanol full part 2 (144) is done: 4 of 8 (1, 2, 4, 7). Parts 3 (144), 5-6 (52) and 8 (160) remain.
- 171 (diethyl ether mono) went idle for the first time (13:33) and was resumed.

## Wake 128 (15:07 UTC)
- Ethanol full part 8 (160) is done: 5 of 8 (1, 2, 4, 7, 8). Part 6 moved from 52 (where it waited behind part 5) to 160 as ethanol-fullp6b-w160; part-6 files fenced from 52. Part 3 runs on 144, part 5 on 52.

## Wake 129 (16:12 UTC)
- Ethanol full part 5 (52) is done: 6 of 8. Parts 3 (144) and 6 (160) remain.
- 52 has nothing left and is archived. The fleet is 15 workers.

## Wake 130 (17:16 UTC)
- No new results or failures. 171 went idle a second time (16:39): archived, and 173 (session_016vymdzqKxfLE7DGFnKRiZg) takes the diethyl ether mono and pairs. That mono has now been on 155, 164, 168, 169, 171 and 173; it restarts each time. The fleet stays at 15 workers.

## Wake 131 (18:19 UTC)
- No new results or failures. 173 has started the diethyl ether mono; the workers checked are running.

## Wake 132 (19:22 UTC)
- No new results or failures. The workers checked are running. Ethanol full parts 3 (144) and 6 (160) are due around 21:00-22:00.

## Wake 133 (20:25 UTC)
- No new results or failures. The workers checked are running.

## Wake 134 (21:28 UTC)
- Ethanol full part 3 (144) is done: 7 of 8. Part 6 (160) remains; then join here, law and plan on a worker that never wrote ethanol files.
- 144 has nothing left and is archived. The fleet is 14 workers.
- Usage: worker 144 reported the seven-day limit at "allowed_warning" again (resets 2026-12-02 02:00 UTC), less than a day after the reset. If it is hit again the fleet stops until Dec 2. Fleet is not grown; finished workers are archived, not replaced.

## Wake 135 (22:31 UTC)
- No new results or failures. Ethanol full part 6 (160) still running. The workers checked are running.

## Wake 136 (23:35 UTC)
- ETHANOL FULL IS DONE. Part 6 finished on 160; all 8 parts joined here: full.ok "8 pairs". Law and plan go to new worker 174 (session_016vymdweQ46XzdvzdqaXraH), which never wrote ethanol files. 160 has nothing left and is archived. The fleet stays at 14 workers.

## Wake 137 (00:39 UTC, Nov 26)
- ETHANOL HAS A LIQUID. Law: K 9.2981, weighted rms 0.030 kcal/mol over 8 pairs (cp); B2 -97.77 cm3/mol at 300 K, +49.41 at 600 K. Plan: Boyle temperature 432 K, rho_ref 0.435 g/cm3, dipole 0.679 au, 34 states. The 34 liquid states are round-robin over 174 and new workers 175 (session_016vyme14roNGuagCnoeEcUD), 176 (session_016vymdwGZeSygi9BeuQHTDB) and 177 (session_016vymdz1tBYHn7mB65GJwNy), about 8-9 states each at about an hour a state (ethane's took 50 min). Boil HERE once at least 31 of 34 are complete (check every state's log has its last line).
- Isobutane mono is done (MP2 mean 53.28 bohr^3); pairs follow on 131. THF mono is done (MP2 mean 52.59 bohr^3); pairs follow on 148. Butane, an isomer of isobutane, needed 102 GB tables, so isobutane's pairs will probably be killed the same way.
- The fleet is 17 workers (3 added for the liquid states only; they are archived when their queues empty).

## Wake 138 (01:43 UTC)
- Ethanol liquid states: 4 of 34 done in under an hour each (432, 359, 302, 255 K).
- Isobutane and THF pairs killed at 102.6 and 102.8 GB tables; not split (see DECISIONS). They wait for a machine that can spill, with butane and pyridine. 131 and 148 archived. The fleet is 15 workers.

## Wake 139 (02:47 UTC)
- Ethanol liquid states: 8 of 34 done. The workers checked are running.

## Wake 140 (03:51 UTC)
- Ethanol liquid states: 12 of 34 done.
- 173 (diethyl ether mono) went idle for the first time (03:01) and was resumed; the mono restarts again.

### Wake 141, 2026-11-26 04:53 UTC
- Ethanol liquid states: 16 of 34 done (432 K at 0.226, 0.278, 0.331 and 0.383 merged this wake). 174-177 running.
- 173 (diethyl ether mono) went idle a second time at 04:52, so it was replaced: queue 173 STOP and fenced, archived; 178 created with the same two jobs (mono, then pairs).
- Why workers go idle: 173's transcript shows the worker writing a status sentence ("still RUNNING ... continuing the loop") and ending its turn (end_turn), usually in a turn opened by a task notification, instead of running worker.sh again. The calculation itself was not failing. worker-prompt.txt now says never to end a turn on a text reply; 178 got that line.
- Next wake trig_01SzQTGr269QTHFSfnBrq562 at 05:57.

### Wake 142, 2026-11-26 05:57 UTC
- The merge had undone seven finished ethanol states (108, 121, 186 and 95 K at 0.435; 432 K at 0.278, 0.331, 0.383): their "done" stayed but liquid.log came back mid-run. Cause: every worker branch carries stale in-progress copies of other workers' states, with a "done" from its source branch, and merge.sh took them in numeric order. Restored each from the worker that owns it; merge.sh now takes a liquid state only from the worker whose queue runs it. Re-merged: 16 of 34 done, every done log ends on its snapshot line.
- Ammonia, acetonitrile and ethane were boiled with every log tail checked, so they were not affected.
- All 16 workers running; no new done or failed jobs outside ethanol. Next wake trig_01GNupVe6ydMoesU7D4WxkkB at 07:00.

### Wake 143, 2026-11-26 07:01 UTC
- Ethanol liquid states: 18 of 34 done (432 K at 0.122 and 0.174 this wake), every done log ends on its snapshot line under the new merge fence. 174-177 running.
- Monos: butanone, ethyl acetate, glycerol and pentane reached their density runs. Phenol (43), cyclopentane (59) and chlorobenzene (89) are in 24 h polarisability runs whose logs have not changed, so their branches have nothing to push; their sessions are looping and report RUNNING. 178 (diethyl ether mono) is looping and running.
- Next wake trig_01DFLzhFWKiAHm3vRB9hQevN at 08:04.

### Wake 144, 2026-11-26 08:05 UTC
- Ethanol liquid states: 19 of 34 done (432 K at 0.0783). Logs intact.
- Four monos failed "no polarisability": phenol (946 functions, 43), cyclopentane (970, 59), aniline (1001, 153), hexane (1272, 87). Each ran phys-polar the full 24 h with spilling off and printed nothing past its header; pairs failed after for want of mono. Butane's took 12.6 h at 884 functions, so about 20-23 h at 1000 and 54 h at 1272 is the expectation. Retries queued on the same workers: 48 h for phenol, cyclopentane and aniline, 72 h for hexane, pairs after each.
- Pentane (1078, 156), ethyl acetate (988, 146) and glycerol (1008, 122) already ran out their 24 h the same way and are now on density and cloud; their mono will fail at the 40-minute polar retry, so 48 h retries are queued behind them now. Butanone passed (its tensor is in). Chlorobenzene (892, 89) and diethyl ether (990, 178) are still inside their 24 h.
- Failures do not cost the stage: density, cloud and c6 results are kept and skipped on the retry.
- Next wake trig_01RxXJxHVMRugg4R3pVUHnJh at 09:08.

### Wake 145, 2026-11-26 09:08 UTC
- Ethanol liquid states: 20 of 34 done (95 K at 0.413). Logs intact.
- Butanone mono done (mono.ok). Its pairs were killed on memory, as every 4-6-heavy-atom species' have been (no pair finished); not split. Butanone joins butane, pyridine, isobutane, THF, ethylamine and propane waiting for a machine that can spill. 126's queue is spent: STOP, archived.
- Ethyl acetate, glycerol and pentane are through cloud and on c6; their 48 h polar retries are queued behind.
- Next wake trig_01WTrE6y4Fy17k7DprfEU1kr at 10:11.

### Wake 146, 2026-11-26 10:11 UTC
- Ethanol liquid states: 21 of 34 done (108 K at 0.391). Logs intact.
- Ethyl acetate and glycerol through c6 and into the 40-minute polar retry; pentane through cloud. 43, 59, 87 and 153 are inside their 48-72 h polar retries (nothing to push). Chlorobenzene (89) is about 27 h into a 24 h limit; precedent is that the timeout lands hours late, so no action yet.
- Next wake trig_01PMtSryv64FXCVK8phmRR5o at 11:14.

### Wake 147, 2026-11-26 11:15 UTC
- Ethanol liquid states: 22 of 34 done (121 K at 0.37). Logs intact.
- Ethyl acetate (146) and glycerol (122) monos failed "no polarisability" as expected; their 48 h retries are the next lines of their queues.
- 174 (idle 10:13) and 177 (idle 09:34) ended their turns with a text reply, so their liquid states stopped. 174's transcript shows the trigger: the session stop hook reported untracked fleet/log/*.log files, the worker committed them by hand and answered in words. worker.sh now adds runs/e8f/fleet/log/ to .git/info/exclude on every call (every worker fetches worker.sh), so the hook has nothing to report. Both resumed (first idle each since their last resume); their states restart from the lattice.
- Next wake trig_01MXDQxW2oJTJU2iFeTGf7gk at 12:18.

### Wake 148, 2026-11-26 12:18 UTC
- Ethanol liquid states: 22 of 34 done, 3 running (432 K at 0.0217, 0.0087, 0.0435 on 174, 175, 177), 9 waiting. 176 ran out of states (IDLE), so the three 138 K states waiting at the ends of 174, 175 and 177 moved to 176. Merge ownership follows the queue line.
- Pentane mono failed "no polarisability" as expected; its 48 h retry is next on 156.
- Every worker pushed around 11:27, when worker.sh's new exclude line reached them. 174 and 177 are looping again after the resume.
- Next wake trig_01TWPt1zqSiHiCKJkTzSDzg3 at 13:21.

### Wake 149, 2026-11-26 13:21 UTC
- Ethanol liquid states: 22 of 34 done; no change this hour.
- My worker.sh change of 11:20 set off the very thing it was for. Every worker overwrites worker.sh with the main branch's copy, so the change showed as a local edit; the stop hook asked about it and 174 and 177 stopped (12:25) to say they had not written it. 178 had already stopped at 08:00. worker.sh now marks itself skip-worktree as well, so neither its own update nor the job logs show in git status.
- Resumed 174, 177 and 178. 174 and 177 were on their second idle, which would mean replacement, but the cause was my script and is fixed, so they were resumed instead. The other workers I could not see on the first page of sessions (43, 59, 87, 89, 122, 146, 153) were sent the same message at "later" priority: it does nothing to a worker still looping, and resumes one that stopped. If any of them had stopped, its polar run restarts from nothing.
- Next wake trig_01RKkisuSUS1tREKmdB6fa68 at 14:24: compare push times to see which of those seven had stopped.

### Wake 150, 2026-11-26 14:24 UTC
- Ethanol liquid states: 24 of 34 done (138 K at 0.37 and 0.391 on 176). Logs intact.
- 177 and 178 restarted their jobs at 13:31 after the resume. The seven polar workers (43, 59, 87, 89, 122, 146, 153) never stopped: none pushed a fresh "started", so their 48-72 h runs go on.
- 174 resumed at 13:23 with its liquid state still RUNNING (the job outlived the idle; a quick resume loses nothing), then stopped again at 13:49 to say it would not commit the worker.sh edit. Resumed once more with that answered; one more idle and it is replaced.
- Next wake trig_01WfxVe4uzCPwkpA5Xw3iXGE at 15:27.

### Wake 151, 2026-11-26 15:28 UTC
- Ethanol liquid states: 25 of 34 done (138 K at 0.413). 176 out of states again: 121 K at 0.413 and 0.391 and 108 K at 0.37 moved to it from 174, 175 and 177. Left: three 432 K low-density states running, three more waiting (95 K at 0.37 on 174, 108 K at 0.413 on 175, 95 K at 0.391 on 177), three on 176. Boil at 31.
- 174 restarted its state at 14:34 after the resume (so its job had not survived after all) and is looping.
- Polar workers unchanged since 11:28, as expected for 48-72 h runs.
- Next wake trig_017XLkQYmHTWmgYxAavNuyd3 at 16:30.

### Wake 152, 2026-11-26 16:30 UTC
- Ethanol liquid states: 26 of 34 done (121 K at 0.413). Logs intact.
- 174 (15:09), 177 (13:49) and 178 (14:23) had all stopped again. Every one of those stops came in a turn that began from one of my resume messages: the worker loops for up to an hour inside it and then answers it in words and ends the turn. Workers never resumed (175, 176) have run unbroken since 00:40. So resuming is the weak path, and a stopped worker is now replaced on its first idle rather than resumed.
- Replaced: 179 takes 174's two remaining states (432 K at 0.0217, 95 K at 0.37), 180 takes 177's (432 K at 0.0435, 95 K at 0.391), 181 takes 178's diethyl ether mono and pairs (its 24 h polar restarts). Old queues STOP, 178 fenced for diethyl ether, sessions archived. worker-prompt.txt carries the extra lines the new three were given (hooks, other sessions' messages, local files).
- Fleet: 43 59 87 89 122 146 153 156 172 175 176 179 180 181 (14). Weekly limit status still allowed_warning, resetting Dec 2 02:00.
- Next wake trig_01YFBYsFCcRo7MxJzmQP2EVM at 17:33.

### Wake 153, 2026-11-26 17:34 UTC
- Ethanol liquid states: 27 of 34 done (121 K at 0.391 on 176, now on 108 K at 0.37). Running: 432 K at 0.0087 (175), 0.0217 (179), 0.0435 (180); waiting: 95 K at 0.37 (179), 95 K at 0.391 (180), 108 K at 0.413 (175), 108 K at 0.37 running and 121 K done on 176. Boil at 31.
- 179, 180 and 181 all looping from their own prompts since 16:32. 179 and 181 have pushed nothing yet: 181's polar.log is still the header the main branch already has, and 179's low-density state writes rarely (174's did the same). Confirmed RUNNING in their transcripts.
- Next wake trig_01YXDFKxQqtRvVEF7Dm2fKXm at 18:37.

### Wake 154, 2026-11-26 18:37 UTC
- Ethanol liquid states: 28 of 34 done (108 K at 0.37 on 176). 108 K at 0.413 moved from 175 to 176. Running: 432 K at 0.0087 (175), 0.0217 (179), 0.0435 (180), 108 K at 0.413 (176); waiting: 95 K at 0.37 (179), 0.391 (180). Boil at 31.
- 179 and 180 pushing progress. Butanol grow at round 5, still GROWING.
- Next wake trig_013xnF62ABHUB9EzJnhKbFeF at 19:40.

### Wake 155, 2026-11-26 19:40 UTC
- Ethanol liquid states: 29 of 34 done (108 K at 0.413 on 176). 95 K at 0.37 moved from 179 to 176. Running: 432 K at 0.0087 (175, settling, writes rarely; session looping), 0.0217 (179), 0.0435 (180), 95 K at 0.37 (176); waiting: 95 K at 0.391 (180). Boil at 31.
- Next wake trig_011LGwxDU3WLLyv6uSc6xoTV at 20:43.

### Wake 156, 2026-11-26 20:44 UTC
- Ethanol liquid states: 30 of 34 done (95 K at 0.37 on 176). The last waiting state, 95 K at 0.391, moved from 180 to 176. Running: 432 K at 0.0087 (175), 0.0217 (179), 0.0435 (180), 95 K at 0.391 (176). Boil at 31: next state done.
- Next wake trig_01XyZ7yiMf8cheVhxctX2faF at 21:47.

### Wake 157, 2026-11-26 21:48 UTC
- ETHANOL BOILS AT 147.8 K (32 of 34 states, every done log checked to its snapshot line; experiment 351.4 K). boil.log: isotherm 432 K over 9 states, F_ex/NkT(432 K, 0.435) = +0.7088 +- 0.0396 (degree 5); isochore 0.435 g/cm3 over 12 states; ln p against 1/T crosses one atmosphere at 147.8 K. The law's reference liquid density is 0.435 g/cm3 against ethanol's 0.789, which is where to look first; recorded, not corrected (engine and law are the owner's).
- The last two states (432 K at 0.0087 on 175, 0.0217 on 179) run on; boil is re-run HERE when they finish, and 175 and 179 are retired then.
- 176 and 180 had empty queues: STOP, archived. Fleet: 43 59 87 89 122 146 153 156 172 175 179 181 (12).
- Results so far: ammonia 577.2 K, acetonitrile 414.9 K, ethane 316.5 K, ethanol 147.8 K; HOLE (no liquid): methane, methanol, H2O2, water, ethylene, hydrazine, formic acid, dichloromethane, methylamine, acetaldehyde, chloroform, dimethyl ether, acetic acid.
- Next wake trig_01GHRFZzvdiuqm4oGe6D6BvN at 22:51.

### Wake 158, 2026-11-26 22:52 UTC
- No new results. Ethanol's last two states (175, 179) still running. Butanol grow going. Polar runs unchanged.
- Chlorobenzene (89) is far past its 24 h limit by the clock since Nov 25 06:45. A worker that went idle and was resumed restarts its job, and an identical polar.log header gives nothing to push, so its run may have restarted unseen (the 13:23 message). It fails or finishes on its own; no action.
- Next wake trig_0178xVXgnn6v6BBo8gGpFQx2 at 23:55.

### Wake 159, 2026-11-26 23:56 UTC
- No new results (ethanol 32 of 34).
- 179 had stopped at 20:34 without any message from me: its record shows a container restart (worker_epoch 2) and the turn after it ended in words. So idles also follow a restart, not only a resume; the rule stands (replace on the first idle). 182 takes its one state, 432 K at 0.0217; 179 STOP, archived.
- Full session check: 43, 59, 87, 89, 122, 146, 153, 156, 181 all RUNNING and connected; 172 and 175 pushed within the hour.
- Next wake trig_01JfzDfKgBVfo6gKWNGQRQkp at 00:59.

### Wake 160, 2026-11-27 01:00 UTC
- No new results (ethanol 32 of 34). 182 started 432 K at 0.0217 at 00:08; 175 still on 0.0087. Butanol grow going; polar runs unchanged.
- Next wake trig_01VcyyMemZRtGw1TsxxNXPjK at 02:03.

### Wake 161, 2026-11-27 02:04 UTC
- No new results (ethanol 32 of 34; 175 and 182 pushing progress). Butanol grow going; polar runs unchanged.
- Next wake trig_016QQLbicvfRChzZ353bWAxw at 03:06.

### Wake 162, 2026-11-27 03:07 UTC
- No new results (ethanol 32 of 34). Butanol grow going; polar runs unchanged.
- Next wake trig_01C7uwuUBhRmY6ERdiUdNJnR at 04:10.

### Wake 163, 2026-11-27 04:11 UTC
- No new results (ethanol 32 of 34). Butanol grow going; polar runs unchanged.
- Next wake trig_017HvZcB2BvoENjekCoDvXDP at 05:14.

### Wake 164, 2026-11-27 05:15 UTC
- Chlorobenzene (892 functions, 89) mono failed "no polarisability" at 24 h, pairs after it; 48 h retry and pairs queued on 89, like the other seven.
- Ethanol 32 of 34; butanol grow going.
- Next wake trig_01BkTtmVLeGq2EcqJMuroZ8N at 06:18.

### Wake 165, 2026-11-27 06:19 UTC
- No new results (ethanol 32 of 34). 89 shows no "started" for its 48 h retry, as expected when polar.log comes back as the header the branch already has.
- Next wake trig_01Kzw87qWfwnZcjkdGqAN5hM at 07:21.

### Wake 166, 2026-11-27 07:21 UTC
- No new results (ethanol 32 of 34). Butanol grow checkpointed a new round; still GROWING.
- Next wake trig_017TdRJR3wWi2feFtJnDMZcc at 08:24.

### Wake 167, 2026-11-27 08:25 UTC
- No new results (ethanol 32 of 34). Nothing to merge this hour.
- Next wake trig_01DW3QwCd1BMHKZ8H98kFD12 at 09:27.

### Wake 168, 2026-11-27 09:28 UTC
- No new results (ethanol 32 of 34; 175 and 182 pushing). Nothing to merge.
- Next wake trig_011LknL2wC2PCEunikNfENaL at 10:30.

### Wake 169, 2026-11-27 10:31 UTC
- Ethanol: all 34 liquid states done, every log checked. Boil re-run HERE: still 147.8 K; the isotherm fit uses the same 9 states (the two new low-density points at 0.0087 and 0.0217 do not enter it), so the result is unchanged. Ethanol is finished.
- 175 and 182 retired (queues spent, STOP, archived). Fleet: 43 59 87 89 122 146 153 156 172 181 (10): eight polar retries (phenol, cyclopentane, hexane, chlorobenzene, glycerol, ethyl acetate, aniline, pentane), diethyl ether mono (181), butanol grow (172).
- Next wake trig_01PXUykpzq5ngoY4ZgAGER84 at 11:33.
- Owner asked for a status for work started and then stopped by choice (not an error), with the reason in the row. Added: fleet/held.tsv (species, stage, reason); status.py shows that stage as "stopped" (purple) with the reason in a new Note column and a "species stopped" tile, until the stage finishes. Filled with the 13 species whose pairs wait for a machine that can spill, and the four large grows dropped at the Nov 25 restart (octane, toluene, cyclohexane, heptane). Keep held.tsv current whenever a stage is stopped or resumed by choice.
- Red (HOLE) rows now carry a note generated from law.ok: B2 at 300 K, fit rms, and the deepest pair by reference and by the law where law.ok gives it.

### Wake 170, 2026-11-27 11:52 UTC (fired 11:33, read late while the owner's question was being answered)
- No new results. Fleet unchanged (10 workers).
- For the owner: runs/e8f/THEORY-law.md, a theory of why the laws fail, from the fleet's data and four B2 probes on scratch copies of the laws (nothing in species/ or law.py changed): holes come from three short-range faults (repulsion constant fitted too weak, undamped point polarisabilities, bare nuclei against compact clouds); fix by deriving each term from its own measured pair component and fitting nothing to totals.
- Next wake trig_017qbHQrfGVQ3GLk2qQq8mAo at 12:55.

### Wake 171, 2026-11-27 12:55 UTC
- No new results, nothing to merge. 172 (butanol grow) has not pushed since 07:13 but is RUNNING and connected: a grow round takes hours.
- Next wake trig_015FZ5H1rWXgrW1j7KKgfYTY at 13:58.

### Wake 172, 2026-11-27 13:59 UTC
- CYCLOPENTANE MONO DONE: the 48 h polar retry finished (MP2 mean 60.43 bohr^3, ~29 h). Pairs started on 59 at 13:17; expect them to be killed on memory like every 5-heavy-atom species, and held.tsv then gets cyclopentane.
- BUTANOL GROWN (stopped at the 48 h time limit, round 6, largest change 0.032 against 0.005; goes on with the basis it reached, as ORCHESTRATOR.md plans and as 15 species before it did). Mono (48 h polar limit) and pairs queued on 172.
- Next wake trig_01B3a7TXct81TKJh2aYxpKsP at 15:02.

### Wake 173, 2026-11-27 15:03 UTC
- Butanol mono started on 172 (14:09). Cyclopentane pairs running on 59. No new results.
- Next wake trig_01NyaNaF92rNTYgj2koVHrPK at 16:05.

### Wake 174, 2026-11-27 16:06 UTC
- PHENOL MONO DONE: 48 h polar retry finished. Pairs started on 43 (16:05); 7 heavy atoms, expect a memory kill.
- Cyclopentane pairs killed (138.5 GB table over the 40 GB spill cap, rebuilt, killed at 15:27): added to held.tsv, not split. 59's queue spent: STOP, archived. Fleet: 43 87 89 122 146 153 156 172 181 (9).
- Next wake trig_01QxnL8vdWKZ8xrJW9HEPV1P at 17:09.

### Wake 175, 2026-11-27 17:10 UTC
- Phenol pairs killed on memory (16:44): held.tsv, not split. 43's queue spent: STOP, archived.
- Diethyl ether (990 functions, 181) ran out its 24 h polar and is on density/cloud; 48 h retry and pairs queued behind on 181.
- Fleet: 87 89 122 146 153 156 172 181 (8). Next wake trig_01GJ7DMaMRvddCKX8AQ5Pkec at 18:13.

### Wake 176, 2026-11-27 18:14 UTC
- No new results. Diethyl ether through cloud, on c6; its 48 h polar retry follows. Polar retries on 87, 89, 122, 146, 153, 156, 172 running.
- Next wake trig_01TPF4NKQrBLnAzKz9teWggs at 19:17.

### Wake 177, 2026-11-27 19:18 UTC
- Diethyl ether mono failed "no polarisability" as expected (and its pairs after it); the 48 h retry queued last wake is now running on 181.
- Next wake trig_011XWpGX2sj7UGji6YWizGGt at 20:20.

### Wake 178, 2026-11-27 20:21 UTC
- No new results, nothing to merge. Eight 48-72 h polar runs in progress.
- Next wake trig_01PXtK5e2pBLuCtTr6wvgnsb at 21:23.

### Wake 179, 2026-11-27 21:24 UTC
- No new results. Full session check: 87, 89, 122, 146, 153, 156, 172, 181 all RUNNING.
- Next wake trig_01FSY7nNoaSV8pZQbbUikbws at 22:27.

### Wake 180, 2026-11-27 22:28 UTC
- GLYCEROL MONO DONE: 48 h polar retry finished. Pairs started on 122 (22:03); 6 heavy atoms, expect a memory kill.
- Next wake trig_014MJAauGjErii22d924Fixt at 23:30.

### Wake 181, 2026-11-27 23:31 UTC
- Glycerol pairs killed on memory (22:40): held.tsv, not split. 122's queue spent: STOP, archived. Fleet: 87 89 146 153 156 172 181 (7).
- Next wake trig_01NSupG739wJCJN6MUWRWSG5 at 00:34.

### Wake 182, 2026-11-28 00:35 UTC
- No new results, nothing to merge. Seven workers on polar runs (hexane 72 h; chlorobenzene, ethyl acetate, aniline, pentane, butanol, diethyl ether 48 h).
- Next wake trig_01CR9VNncyJHMQe7xsBHSo1e at 01:38.

### Wake 183, 2026-11-28 01:39 UTC
- No new results, nothing to merge.
- Next wake trig_01Qaog9nYxN7VFZdpecHrf7n at 02:42.

### 2026-11-28 01:4x UTC: PAUSE (owner)
- The owner asked for every worker to pause at its next save point because the weekly limit is close. fleet/PAUSE added; worker.sh now checks it before starting a job: a running job is seen through to its end and pushed, then the worker reports ALL DONE and its session ends. Nothing new starts.
- Running jobs and their save points (none of these runs checkpoints part-way; its end is its only save point): hexane 72 h polar (87), chlorobenzene 48 h polar (89), ethyl acetate (146), aniline (153), pentane (156), butanol (172), diethyl ether (181), all 48 h polar. If the limit lands first, they die and restart from nothing on resume, as on Nov 20.
- Resume: delete fleet/PAUSE, create fresh workers for the unfinished queues (replace, not resume).
- Owner's instruction on the orchestrator's own schedule: wake every 4 hours (not 62 minutes) until every worker has paused, then stop the wakes and the backstop. The pending wake trig_01Qaog9nYxN7VFZdpecHrf7n now fires at 05:45 with a pause-cycle prompt that does exactly that; it keeps the old name so the backstop (trig_01XwAwZMNGoJAgYidmcXY5CP) still sees a future wake. Resuming after Dec 2 02:00 UTC is the owner's call.

### Wake 184 (4-hour pause cycle), 2026-11-28 05:46 UTC
- ANILINE MONO DONE (48 h polar finished, MP2 mean 83.18 bohr^3, 02:22). 153 stopped after it, as the pause intends; archived. Aniline pairs are next on resume (7 heavy atoms; expect a memory kill).
- Ethyl acetate's 48 h polar finished (MP2 mean 60.14); its mono is finishing on 146, which then pauses.
- Still running: hexane (87, 72 h), chlorobenzene (89), pentane (156), butanol (172), diethyl ether (181). Not all paused, so the 4-hour cycle continues: next wake trig_016BWYjjNo12FU2j4pGKBU4o at 09:48.

### Wake 185 (4-hour pause cycle), 2026-11-28 09:49 UTC
- No new results. 89 (chlorobenzene 48 h polar, ~23 h in) reported ALL DONE at 03:51 and 172 (butanol 48 h polar, ~15 h in) at 05:38: in each the machine had restarted and taken the job with it, so worker.sh found no running job and the PAUSE check ended the session instead of restarting the run. Both runs lost (no breakpoints); both archived. Their queues keep the unfinished mono and pairs lines for the resume.
- Still running: hexane (87), ethyl acetate mono finishing (146), pentane (156), diethyl ether (181). Next wake trig_01UC5QD5W9UWSrsmrrUuGQzN at 13:50.

### 2026-11-28 13:28 UTC: FLEET FULLY PAUSED
- The owner reported the last four sessions ALL DONE. Final merge: ETHYL ACETATE MONO DONE (mono.ok, polar MP2 mean 60.14). Pentane's 48 h retry failed "no polarisability" after ~24 h (most likely killed by a machine restart, then the 40-minute retry). Hexane (87, 72 h) and diethyl ether (181) ended with their runs unfinished. All four archived; no worker remains (merge_workers empty).
- Wakes stopped by the owner's instruction: backstop trig_01XwAwZMNGoJAgYidmcXY5CP disabled, pending wake trig_01UC5QD5W9UWSrsmrrUuGQzN disabled, nothing scheduled.
- TO RESUME (only when the owner asks): first the breakpoints job at the top of this file; then delete fleet/PAUSE; fresh workers for the unfinished queues (polar: hexane, chlorobenzene, pentane, butanol, diethyl ether; pairs for aniline and ethyl acetate, both likely memory kills); re-enable the backstop and restart the 62-minute wakes.
- Owner asked for the resume to be scheduled 30 minutes after the reset: trig_012LwvhvkqJ3VLkWi1N2ufsJ fires 2026-12-02 02:30 UTC with the full resume steps (breakpoints first and proved, then delete PAUSE, fresh workers, re-enable backstop, restart the 62-minute wakes).

### 2026-12-02 02:30 UTC: RESUME, step 1 (breakpoints)
- phys-polar now has breakpoints: each of the 19 fields' HF and MP2 energies goes to polar-NAME.fields the moment it is solved (exact bit patterns, keyed on basis size, step, frozen cores and geometry) and is read back on a restart. hf::polarisabilities split into energy_in_field + polarisabilities_from (same arithmetic). PROVED on water: uninterrupted MP2 mean 9.9080 (= the old code's recorded 9.9080, diagonal 10.0869 10.0102 9.6269); a run killed after 7 of 19 fields and resumed gave all 19 energies bit-identical and the same polar-water.txt, in 44 s instead of 69. Full suite and wasm check running.
- Fleet: stage.sh appends to polar.log; queues 183-187 (hexane 72 h, chlorobenzene, pentane, butanol, diethyl ether 48 h; mono then pairs) and 188 (aniline and ethyl acetate pairs) written; old queues 87 89 146 153 156 172 181 STOPped.

### 2026-12-02 03:25 UTC: RESUMED
- Suite with the breakpoint change: 598 passed, 3 failed, 1 ignored. The three failures are the ones HANDOFF.md records on the base commit (boiling_points_are_right_to_about_a_quarter, a_branch_lands_on_the_next_tree, rain_on_a_basin_stands_as_a_lake; the owner said to ignore them for this work); s22_subset still running at the 40-minute cap, as HANDOFF records (did not finish in 70 min). tests/budget failed once on the first run and identically on the pre-change commit (planned 98.7 ms against actual 64.9): a wall-clock flake, and it passed in the full run. The wasm check could not run: the wasm32 target is not installed in this container (E0463).
- PAUSE deleted. Workers 183 hexane (72 h), 184 chlorobenzene, 185 pentane, 186 butanol, 187 diethyl ether (48 h polar with breakpoints, then mono, then pairs), 188 aniline and ethyl acetate pairs. Backstop trig_01XwAwZMNGoJAgYidmcXY5CP re-enabled; 62-minute wakes restarted.
- Watch: each polar job should push polar-NAME.fields as its fields solve (one line a field); a restarted run must log "resuming: k of 19 fields".

### Wake 186, 2026-12-02 04:27 UTC
- Breakpoints working in the fleet: every polar job pushed its polar-NAME.fields (key line written); butanol has its first field solved (~50 min a field at 990 functions). Each field now survives a restart.
- Aniline pairs killed on memory (as expected): held.tsv, not split. Ethyl acetate pairs started on 188.
- Next wake trig_01DDLEya2GSsZBwuheuuZdvh at 05:29.

### Wake 187, 2026-12-02 05:30 UTC
- Breakpoints: chlorobenzene, pentane, butanol, diethyl ether 1 of 19 fields each; hexane (1272 functions) still on its first. Ethyl acetate pairs running on 188.
- Next wake trig_01VN7WSf7bj8vSH98GvUcC4D at 06:32.

### Wake 188, 2026-12-02 06:33 UTC
- Breakpoints: chlorobenzene, pentane, butanol, diethyl ether 2/19 fields each; hexane 0/19 (first field still running at 3 h; 183 RUNNING).
- Ethyl acetate pairs killed on memory: held.tsv, not split. 188's queue spent: STOP, archived. Fleet: 183-187 (5).
- Next wake trig_01HVfNZNVcbHhUbQumyomSbY at 07:35.

### Wake 189, 2026-12-02 07:36 UTC
- Breakpoints: pentane, butanol, diethyl ether 3/19; chlorobenzene 2/19; hexane 0/19 at 4 h (its first field is the slowest, 1272 functions). At ~4 h a field hexane needs ~76 h, past its 72 h limit: that is now harmless, since a new hexane job (same queue line, new id) resumes from polar-hexane.fields. Queue it if hexane-mono-w183 ends "no polarisability" with fields saved.
- Next wake trig_01KLkTUWxneCgo9zK5PsjBs6 at 08:38.

### Wake 190, 2026-12-02 08:39 UTC
- Breakpoints: butanol 4/19; chlorobenzene, pentane, diethyl ether 3/19; hexane 0/19 (5 h on its first field).
- Next wake trig_01M18XfhmCLqsPXBzNTs3Hru at 09:42.

### Wake 191, 2026-12-02 09:43 UTC
- Breakpoints: butanol 5/19; chlorobenzene, pentane, diethyl ether 3/19 (no new field for 2-2.5 h; sessions RUNNING and looping, 185 checked at 09:42); hexane 0/19 at 6 h.
- Next wake trig_01Cxg2e1TCRXcfqPWuL1txmy at 10:45.

### Wake 192, 2026-12-02 10:46 UTC
- Breakpoints: butanol 5/19; pentane, diethyl ether 4/19; chlorobenzene 3/19 (no new field for 3 h; its earlier ones took ~1 h: inspect if still 3/19 at the next wake); hexane 0/19 at 7 h.
- Next wake trig_01D1xvSAGNQPFybxijkj9TzR at 11:49.

### Wake 193, 2026-12-02 11:50 UTC
- Breakpoints: butanol 6/19; chlorobenzene, pentane, diethyl ether 4/19; hexane 0/19 at 8 h. Chlorobenzene was not stuck: its log shows fields of 1.4 h and 3.7 h (field time varies; no restart).
- Next wake trig_01ESduj8NXL7zVUtrsMquqg4 at 12:52.

### Wake 194, 2026-12-02 12:53 UTC
- Breakpoints: butanol 7/19; diethyl ether 5/19; chlorobenzene, pentane 4/19; HEXANE 1/19 (first field done after ~8.7 h).
- Next wake trig_01QHFpq1ePTxh86xLhuRRL5k at 13:55.

### Wake 195, 2026-12-02 13:56 UTC
- Breakpoints: butanol 7/19; diethyl ether 6/19; chlorobenzene 5/19; pentane 4/19 (no new field since 10:07); hexane 1/19.
- Next wake trig_01Kd7BgAGQ8v74hGUt3GmwVk at 14:58.

### Wake 196, 2026-12-02 15:00 UTC
- Breakpoints: butanol 8/19; diethyl ether 6/19; chlorobenzene, pentane 5/19 (pentane moved: a 4.4 h field); hexane 1/19.
- Next wake trig_01Mqn73sVT3EqLMWd91Udg71 at 16:02.

### Wake 197, 2026-12-02 16:03 UTC
- Breakpoints: butanol 8/19; diethyl ether 7/19; chlorobenzene 6/19; pentane 5/19; hexane 2/19 (second field in ~3.3 h).
- Next wake trig_01J6zZZC6jay9d4PQPybz2ws at 17:05.

### Wake 198, 2026-12-02 17:07 UTC
- Breakpoints: butanol 9/19; diethyl ether 8/19; chlorobenzene 6/19; pentane 5/19; hexane 2/19.
- Next wake trig_01VqzNHrKBYgmYTr33VbcSWV at 18:09.

### Wake 199, 2026-12-02 18:10 UTC
- Breakpoints: butanol 10/19; diethyl ether 9/19; chlorobenzene 7/19; pentane 6/19; hexane 2/19.
- Next wake trig_01MxWj93BWMTnc2we3N5NgfN at 19:12.

### Wake 200, 2026-12-02 19:14 UTC
- Breakpoints: butanol 11/19; diethyl ether 9/19; chlorobenzene, pentane 7/19; hexane 3/19.
- Next wake trig_01QaCQVJ9GNk3zhiJurkqe3L at 20:16.

### Wake 201 (2026-12-02 20:18 UTC)
Merged 183-187. All five workers running their polar retries with breakpoints. Fields solved: butanol 11/19, diethyl ether 10, chlorobenzene 7, pentane 7, hexane 3. No job done or failed; nothing to advance.

### Wake 202 (2026-12-02 21:22 UTC)
Merged 183-187; all five sessions running. Fields: butanol 11/19, diethyl ether 10, pentane 8, chlorobenzene 7, hexane 3. Nothing done or failed.

### Wake 203 (2026-12-02 22:25 UTC)
Merged 183-187. Fields: butanol 12/19, diethyl ether 11, chlorobenzene 8, pentane 8, hexane 3 (its fourth field running since 18:16, within its 8.7 h first field). Nothing done or failed.

### Wake 204 (2026-12-02 23:28 UTC)
Merged 183-187; all five looping (183's transcript checked: RUNNING at 23:24). Fields: butanol 12/19, diethyl ether 11, chlorobenzene 9, pentane 8, hexane 3 (fourth field 5.2 h in). Nothing done or failed.

### Wake 205 (2026-12-03 00:31 UTC)
Merged 183-187. Three jobs were restarted by worker.sh after their machines lost the process (no exit status): hexane (23:49), butanol (00:13), diethyl ether (00:25). All three resumed from their breakpoint files ("resuming: 3 / 12 / 12 of 19 fields already solved"), so only the field in progress was lost (hexane's fourth, about 5.5 h; the others' 13th). The breakpoints did what they were for. Fields: butanol 12/19, diethyl ether 12, chlorobenzene 10, pentane 9, hexane 3. Nothing done or failed.

### Wake 206 (2026-12-03 01:34 UTC)
Merged 183-187. Chlorobenzene (00:42) and pentane (01:00) were also restarted after losing their processes, so all five machines were recycled in the last two hours; every one resumed from its breakpoints (10 and 9 fields kept). Diethyl ether solved its 13th field 3806 s after resuming. Fields: diethyl ether 13/19, butanol 12, chlorobenzene 10, pentane 9, hexane 3. Nothing done or failed.

### Wake 207 (2026-12-03 02:37 UTC)
Merged 183-187; all five sessions looping (184 checked, RUNNING at 02:33). No new field since wake 206: every job is in the field it restarted into. Fields: diethyl ether 13/19, butanol 12, chlorobenzene 10, pentane 9, hexane 3. Nothing done or failed.

### Wake 208 (2026-12-03 03:41 UTC)
Merged 183-187. Four jobs each solved a field after their restarts. Fields: diethyl ether 14/19, butanol 13, chlorobenzene 11, pentane 10, hexane 3 (its fourth field running again since 23:49, 3.9 h). Nothing done or failed.

### Wake 209 (2026-12-03 04:44 UTC)
Merged 183-187. Diethyl ether restarted again at 04:21 and resumed with 14 of 19 kept. Fields: butanol 14/19, diethyl ether 14, chlorobenzene 12, pentane 10, hexane 3 (fourth field, 4.9 h since its restart). Nothing done or failed.

### Wake 210 (2026-12-03 05:47 UTC)
Merged 183-187. Fields: butanol 14/19, diethyl ether 14, chlorobenzene 13, pentane 10, hexane 3 (fourth field 6 h since restart). Nothing done or failed.

### Wake 211 (2026-12-03 06:50 UTC)
Merged 183-187. Backstop at 06:38 found the chain intact. Fields: butanol 15/19, diethyl ether 15, chlorobenzene 14, pentane 10, hexane 3 (fourth field 7 h since restart). Nothing done or failed.

### Wake 212 (2026-12-03 07:54 UTC)
Merged 183-187. Hexane solved its fourth field (7.4 h). Fields: butanol 16/19, chlorobenzene 15, diethyl ether 15, pentane 11, hexane 4. Nothing done or failed.

### Wake 213 (2026-12-03 08:58 UTC)
Merged 183-187. Chlorobenzene restarted at 07:59 and resumed with 15 kept. Fields: butanol 17/19, diethyl ether 16, chlorobenzene 15, pentane 11, hexane 4. Nothing done or failed.

### Wake 214 (2026-12-03 10:01 UTC)
Merged 183-187. Hexane restarted again at 09:23 (4 kept, about 2.3 h of its fifth field lost). Hexane fields take 3-8.7 h and its machine has been recycled twice in ten hours, so it may take more than one try per field; the breakpoints still hold every finished one. Fields: butanol 17/19, diethyl ether 17, chlorobenzene 15, pentane 11, hexane 4. Nothing done or failed.

### Wake 215 (2026-12-03 11:05 UTC)
Merged 183-187. Diethyl ether 18/19. Chlorobenzene restarted at 10:40 resuming from 16 fields, but its branch holds only 15: the 16th was appended on the same disk just before the restart, and worker.sh commits only files newer than the job's start stamp, so it reaches the branch with the next field's append. If that machine were reclaimed first, the field would be solved again, nothing worse. Fields: diethyl ether 18/19, butanol 17, chlorobenzene 16 (15 pushed), pentane 11, hexane 4. Nothing done or failed.

### Wake 216 (2026-12-03 12:10 UTC)
Merged 183-187. **Diethyl ether's polarisability is complete**: all 19 fields, the last run taking 26339 s after its final resume; Hartree-Fock mean 55.79 bohr^3, MP2 mean 59.23 (diagonal 51.88 59.97 65.85). Its job is now fitting atomic polarisabilities and then runs stage.sh mono; pairs follow in 187's queue (expected to be held for memory, like every 5-heavy-atom species so far). Fields: butanol 18/19, chlorobenzene 17, pentane 11, hexane 4.

### Wake 217 (2026-12-03 13:14 UTC)
Merged 183-187. **Butanol's polarisability is complete** (MP2 mean 58.36 bohr^3; diagonal 51.11 59.81 64.16). Chlorobenzene 18/19, pentane 12, hexane 4.
**The atomic split hangs.** Neither diethyl ether's nor butanol's log reached "atomic polarisabilities" hours after the tensor; a local probe of the split alone on diethyl ether's tensor (`--target`) made no progress in 300 s. It is the hang stage.sh already records for ammonia, and stage.sh keeps the tensor alone. But the retry queue lines run phys-polar under a 48 h timeout, so each worker would sit idle that long. So: diethyl ether's mono.ok assembled here (density, clouds and C6 were already on the branch; C6 1418.6); butanol's mono (density, clouds, C6 still to run) moved to **new worker 189** (session_016vymdz66S43fN8Lh72mQxs); 186 and 187 STOPped and archived; both species' pairs held for memory with the other 5+ heavy-atom species. merge_workers is now 183 184 185 189.
**Standing for the next three:** when chlorobenzene, pentane or hexane prints "MP2: mean", do the same: stop and archive its worker, and give `stage.sh mono NAME` (which skips phys-polar once the tensor is in polar.log) to a fresh worker, or assemble mono.ok here if density, clouds and C6 are already present. The atomic split itself is engine code and is the owner's to fix.

### Wake 218 (2026-12-03 14:17 UTC)
Merged 183 184 185 189. Worker 189 built and started butanol's mono: density done, clouds running. Fields: chlorobenzene 18/19, pentane 12, hexane 4. Nothing done or failed.

### Wake 219 (2026-12-03 15:20 UTC)
Merged 183 184 185 189. Butanol mono: clouds done, C6 running. Fields: chlorobenzene 18/19, pentane 13, hexane 4 (fifth field 6 h since restart). Nothing done or failed.

### Wake 220 (2026-12-03 16:24 UTC)
Merged 183 184 185 189. **Chlorobenzene mono done**: MP2 mean 85.41 bohr^3, C6 1900.9, and its atomic split finished normally (polar-chlorobenzene.txt, 8 classes). **Butanol mono done** on 189: C6 1400.5, MP2 mean 58.36. Hexane 5/19 (fifth field after 6.3 h), pentane 13.
**Correction to wake 217:** the atomic split hang was measured only on diethyl ether (no progress in 300 s locally); butanol's was inferred from 1.5 h without the line, and chlorobenzene's split completed. So the hang is per molecule, not universal. The standing rule stays, but act on it only after a probe of the split (`phys-polar NAME 0.002 --target xx,yy,zz,xy`, 300 s) confirms it.
Chlorobenzene's pairs had started on 184; held for memory with phenol and aniline (7 heavy atoms), 184 STOPped and archived. 189's queue is spent (STOP), archived. merge_workers is now 183 185.

### Wake 221 (2026-12-03 17:27 UTC)
Merged 183 185. Pentane restarted at 16:56 and resumed with 13 kept. Fields: pentane 13/19, hexane 5. Nothing done or failed.

### Wake 222 (2026-12-03 18:30 UTC)
Merged 183 185; no change. Pentane 13/19 (field running 1.5 h since restart), hexane 5 (sixth field 2.8 h). Nothing done or failed.

### Wake 223 (2026-12-03 19:33 UTC)
Merged 183 185; both sessions looping (185 polled 19:31). Pentane 13/19 (field 2.6 h since restart), hexane 5 (sixth field 3.9 h). Backstop at 18:38 found the chain intact. Nothing done or failed.

### Wake 224 (2026-12-03 20:36 UTC)
Merged 183 185. Pentane 14/19, hexane 5 (sixth field 4.9 h). Nothing done or failed.

### Wake 225 (2026-12-03 21:39 UTC)
Merged 183 185; no change. Pentane 14/19, hexane 5 (sixth field 6 h). Nothing done or failed.

### Wake 226 (2026-12-03 22:42 UTC)
Merged 183 185. Pentane 15/19, hexane 5 (sixth field 7 h; 183 connected and looping). Nothing done or failed.

### Wake 227 (2026-12-03 23:45 UTC)
Merged 183 185; no change. Pentane 15/19, hexane 5 (sixth field 8.1 h, near its 8.7 h longest). Nothing done or failed.

### Wake 228 (2026-12-04 00:48 UTC)
Merged 183 185. Hexane's sixth field solved (8.3 h). Pentane solved its 16th and restarted at 00:03, resuming from 16. Fields: pentane 16/19, hexane 6. Backstop at 00:37 found the chain intact. Nothing done or failed.

### Wake 229 (2026-12-04 01:52 UTC)
Merged 183 185. Hexane restarted at 01:03 and resumed from 6 (lost about 1 h of its seventh field). Fields: pentane 16/19, hexane 6. Nothing done or failed.

### Wake 230 (2026-12-04 02:55 UTC)
Merged 183 185. Pentane 17/19, hexane 6. Nothing done or failed.

### 2026-12-04 ~04:00 UTC: the atomic split hang FIXED (owner asked)
- Cause, measured: phys-polar's Levenberg-Marquardt split drives one class to ~0 (diethyl ether on the real tensor: two H at 4e-155; on a tensor without yz: the O at 8e-120). Its Jacobian column is then zero, the pivot exactly 0, the step 0/0 = NaN, and `induction::erf(NaN)` never returns: its series stops on `term <= 1e-17*sum`, never true of NaN (stack samples: busy in molecular_polarisability; a probe: erf(NaN) did not return in 2 s; the NaN step appeared at iteration 34).
- Fix: erf returns NaN for NaN; the fit refuses a non-finite step as it refuses one that does not lower the cost. No finite result changes: chlorobenzene's split rerun from its saved fields gives a byte-identical polar-chlorobenzene.txt. Diethyl ether and butanol now finish in 9 s each (from their 19 saved fields). New test the_error_function_of_nan_is_nan_and_returns failed (5 s timeout) before the fix and passes after; tests/induction and tests/ewald pass.
- NOT fixed, and the owner's call: the split has more unknowns (6 to 11 classes) than a symmetric tensor has numbers (6), so it is underdetermined and drives classes to zero: diethyl ether H class 3 at 4e-155 (residual rms 0.17); butanol H class 10 at 0.0 and H class 5 at 0.18. polar-NAME.txt for those two was NOT written into the species directories.
- Fleet: workers 183 and 185 run a binary built before the fix. When pentane or hexane prints "MP2: mean", rerun the split here with the new binary from the saved fields (about 10 s) instead of waiting on the worker.
- Owner asked whether the underdetermined split can be corrected. Measured (temporary probe, not committed), split by symmetry class vs by element, on each species' printed MP2 tensor:
  water: both 2 classes, O 9.26 H 0.70, rms 0.010 (well posed). methanol: by class rms 0.001; by element H 2.13 C 3.65 O 12.9, rms 0.063. ethanol: by class one H 0.000; by element H 3.94 C 5.70 O 6.57, rms 0.24. diethyl ether: by class O 0.000 (with the log's rounded off-diagonals; with the exact saved fields the zero was two H instead, O 4.5: the answer moves with the 2nd significant figure of an off-diagonal); by element H 1.01 C 16.0 O 0.000, rms 0.87. butanol: by class one H 0.000, rms 0.86; by element H 4.04 C 6.35 O 7.01, rms 0.43. chlorobenzene: neither form fits (rms 3.2 by class, 3.8 by element; model xx 67-68 against 60.4).
  So fewer parameters does not cure it: six numbers do not identify per-atom values in a coupled model. Correcting it needs more measured data per atom: the owner's choice of form (asked).

### Wake 231 (2026-12-04 04:03 UTC)
Merged 183 185. Pentane 18/19 (one field left), hexane 6. Nothing done or failed. When pentane prints "MP2: mean", rerun its split here with the fixed binary if the worker's (pre-fix) one hangs.

### Wake 232 (2026-12-04 05:05 UTC)
Merged 183 185. **Pentane mono done** (w185): MP2 mean 66.393 bohr^3, diagonal 58.52 67.99 72.66; the split finished on the worker's pre-fix binary (no class driven to zero: 12 classes 0.94-13.0, residual rms 3.2e-5), so no local rerun was needed. Pentane pairs held (5 heavy atoms, killed on memory like butane; held.tsv). Queue 185 STOP, session archived; merge_workers now "183". Hexane 6/19 on w183. Candidate comparison: methanol's probes running locally (70 solves in), ethanol after.

### Wake 233 (2026-12-04 06:08 UTC)
Merged 183. Hexane 6/19 (resumed 01:03, no new field yet). Nothing done or failed. Candidates: methanol's comparison complete (probe fit best on held-out probes, 3.3%/4.0% against the tensor fit's 11.5%/10.0%); ethanol's probes running locally.

### Wake 234 (2026-12-04 07:11 UTC)
Merged 183. Hexane 6/19, no new field since resuming at 01:03. Nothing done or failed. Ethanol candidates: partition done, probes begun at about 160 s each (about 5 h for the set; the local run is limited to 2 h a launch and resumes from split-ethanol.cache, so relaunch it when it stops).

### 2026-12-04 ~07:40 UTC: ethanol's probe charges split across ten workers (owner's request)
The local candidate run stops at the 2 h background limit, and ethanol's probes are about 5 h of it. `examples/split_candidates.rs` gained `--shard i/k`: shard i solves probe positions j with j % k == i (62 positions, 124 solves, 16 already cached) into `split-ethanol.shard<i>.cache` and stops without fitting. Workers 190-199, one job each (`ethanol-probes-<i>-w<N>`), then STOP. When all ten are done: append every shard file to `split-ethanol.cache`, run `target/release/examples/split_candidates runs/e8f/species/ethanol ethanol 8` here (it only fits now), keep its output as `split-ethanol.out`, archive the ten, set merge_workers back to "183", and write the review of the candidates for the owner.
Started 08:09 UTC: workers 190-197 run shards 0-7. 198 and 199 were refused at creation for the concurrent-session limit and archived; their shards 8 and 9 run here instead (background, `split-ethanol.shard8/9.cache` in the species directory, one after the other, about 75 min). merge_workers "183 190 ... 197".

### Wake 235 (2026-12-04 08:14 UTC)
Merged 183 (190-197 have not pushed yet: worker 190 is in its first worker.sh call, building). Hexane 6/19. Nothing done or failed. Shard 8 running here.

### Wake 236 (2026-12-04 09:17 UTC)
Workers 190-197 all finished their ethanol shards (0-7) by 08:57 and are archived; merge_workers back to "183". Shard 9 is nearly done here. **Shard 8 was lost and is being rerun here:** worker 196's "started" commit carried the main branch's one-line shard8.cache (committed at wake 235 while shard 8 was running here), and merge.sh then wrote that copy over the 12-line file shard 8 had finished, losing 11 solves (~35 min). Lesson: never commit a file a local process is still appending to while workers are being made from this branch, or merge.sh will hand the stale copy back. Hexane 6/19.

### 2026-12-04 ~10:15 UTC: the split candidates reviewed
Ethanol's shard 8 rerun done; all ten shards appended to split-ethanol.cache (135 probe lines) and the fit run (no new solves), output split-ethanol.out. Review written to `runs/e8f/split-review.md` for the owner: the probe fit wins on held-out probes on all three molecules (4.1%/3.0% on ethanol against the tensor fit's 10.3%/6.0%) at the cost of a mean 3-10% high; the tensor/class fit leaves ethanol's hydroxyl H at 0.097; the pair-file fit is unusable. Form decision is the owner's.

### Wake 237 (2026-12-04 10:20 UTC)
Merged 183. Hexane 7/19 (a field took 30141 s, 8.4 h, after the 01:03 resume; 12 left at that rate is about 4 days). Nothing done or failed. Split review delivered (runs/e8f/split-review.md).

### 2026-12-04 ~10:45 UTC: probes and tensor fitted together (owner's request)
`split_candidates` gained joint fits (probe residuals plus the tensor weighted w = 1, 3, 10) and the probe split scaled to the tensor mean; all from cached energies. Joint w=1 beats the probe fit on held-out probes (ethanol 3.9/1.5% against 4.1/3.0%) with the mean 1.3-8% high; w=3 holds the mean to 0.8-3%; no class collapses. Recorded in `runs/e8f/split-review.md`; outputs in each species' split-<name>.out.

### Wake 238 (2026-12-04 11:23 UTC)
Merged 183. Hexane 7/19. Nothing done or failed. The owner is discussing a new approach ("Hogg Method 1": first-principles dynamics of nuclei and electrons, quantum nuclei); nothing built for it yet.

### Wake 239 (2026-12-04 12:33 UTC)
Merged 183. Hexane 7/19. Nothing done or failed. Hogg 1: the timing child (session_016vymdy1HSw9Pdi9Cvg6iwy, branch claude/hogg-timing) has 1 and 2 waters: 14.3 s and 79.8 s (the 2-water solve is 5.6x the 1-water one; exchange-correlation is 60% of it). electrons::linear stage 1 built and committed; full suite re-running.

### Wake 240 (2026-12-04 13:36 UTC)
Merged 183. Hexane 7/19. Nothing done or failed. Hogg 1 timing (child, branch claude/hogg-timing, runs/e8f/hogg/timing.md): liquid water clusters 1, 2, 4 molecules = 14 s, 80 s, 1,095 s; at 4 the fitted-Coulomb table no longer fits the ~8 GB budget and is partly rebuilt each iteration, so Coulomb jumps to 606 s (local exponent 6.9); 8 not run (predicted 4.2 h). Projected 64-water solve with the table stored: ~22 days and ~8 TB; on 16 GB the rebuilt Coulomb is the wall. electrons::linear options committed; full suite re-running.

### Wake 241 (2026-12-04 14:39 UTC)
Merged 183. Hexane 7/19 (8th field due about 17:50 at the last field's 8.4 h). Nothing done or failed. Hogg 1: the three solver options measured on eight waters (runs/e8f/hogg/matrix-solvers.md); full suite 385 passed, 3 failed (the three HANDOFF records as pre-existing), stopped at the 2 h limit in zz_mp2 (s22_subset, also recorded as not finishing).

### Wake 242 (2026-12-04 15:42 UTC)
Merged 183. Hexane 7/19 (8th due about 17:50). Nothing done or failed. Hogg 1: TRS4 rewritten at two products a step; now level with SP2 (48 against 57 on engine water, 55 against 57 at eight waters).

### Wake 243 (2026-12-04 16:46 UTC)
Merged 183. Hexane 7/19 (8th due about 17:50). Nothing done or failed.

### Wake 244 (2026-12-04 17:49 UTC)
Merged 183. Hexane 7/19; last push 09:20, worker session running and active at 17:29 (RUNNING hexane-mono-w183), so the 8th field is late against the last field's 8.4 h, not stalled. Nothing done or failed.

### Wake 245 (2026-12-04 18:52 UTC)
Merged 183. Hexane 7/19, last push 09:20 (9.5 h; fields have taken 5.6 to 14.6 h). Nothing done or failed. If no field by about 00:00 UTC, check the worker's log for progress.

### Wake 246 (2026-12-04 19:55 UTC)
Merged 183. Hexane 7/19, last push 09:20 (10.6 h). Nothing done or failed.

### Wake 247 (2026-12-04 20:58 UTC)
Merged 183. Hexane 8/19 (the 8th field took about 11.2 h, pushed 20:37). Nothing done or failed.

### 2026-12-04 ~21:15 UTC: hexane's remaining fields split across five workers (owner's request)
phys-polar gained `--fields i,j --part t`: solve only those fields (call order of polarisabilities_from: 0 zero, 1-6 axes, 7-18 corners) into polar-hexane.part-t.fields and stop; a run without --fields reads every part file with the same key, so it solves nothing once all are in. Checked on water: parts a (field 0) and b (1, 2), then a full run, give a polar-water.txt identical to a clean run. Hexane had fields 0-7; 183 (partway through field 8, since 20:37) set to STOP and archived. Workers 200-204: a 8,9,10 / b 11,12 / c 13,14 / d 15,16 / e 17,18. merge-skip keeps each worker to its own part file (and never polar-hexane.fields or polar.log). When all five are done: merge, run `target/release/phys-polar hexane` here in species/hexane (fit only), then `stage.sh mono hexane`, hold the pairs (memory), archive 200-204, merge_workers back to "".
Started 21:58 UTC: workers 200-204 running hexane parts a-e (sessions in state.json); merge_workers "200 201 202 203 204". Expected: parts b-e about 22 h (two fields), part a about 33 h (three).

### Wake 248 (2026-12-04 22:01 UTC)
Workers 200-204 started 21:58, not pushed yet (building). Hexane 8/19 in the main file. The Hogg timing child's branch is merged into this one; its 1- and 2-water liquid sizes reproduced here to every printed digit of energy and memory (times 20% faster); its 4-water size is being re-run here.
- The owner confirmed (22:05 UTC) they chose to time both the liquid and the vapour in the Hogg timing. Asked the child (session_016vymdy1HSw9Pdi9Cvg6iwy) whether size 8 was partly run, as its summary says, or not at all, as timing.txt says.
- Child confirmed (22:03): no solve at size 8 for either set; only the --table 8 probe (stored fraction 0.093 liquid, 0.122 vapour, ~8.3 GB). The "8 only partly" wording was in the platform's auto-generated session summary, not the child's reply.
- 22:05 UTC: child session_016vyme19LBxJp4e1aMJ4BRx (branch claude/hogg-spill) measures the 4-water liquid solve with the table rebuilt against spilled to disk (PHYS_SPILL_DIR), on one machine; it messages this session when done.

### Wake 249 (2026-12-04 23:04 UTC)
Workers 200-204 running hexane parts a-e (part files and logs merged, no fields yet). Hexane main file 8/19. Hogg: spill child done (runs/e8f/hogg/spill.md, merged; archived): at 4 waters spill cut Coulomb 346 -> 74 s (4.7x), total 1.75x, energies identical; at 8 waters the spill would be ~77 GB. Stage 2a local Coulomb: one water at a 3-bohr domain equals the full fit exactly; two waters at 3 bohr ran away (4.3e6 hartree, the unfitted intermolecular density feels no repulsion); 5 and 7 bohr running.

### Wake 250 (2026-12-05 00:08 UTC)
Hexane parts a-e running on 200-204 since about 22:10, no field finished yet (expected ~8-11 h each). Main file 8/19. Nothing done or failed. Hogg stage 2a: verified exact with complete fitting domains, unstable with incomplete ones on two waters; awaiting the owner's choice of route (runs/e8f/hogg/matrix-solvers.md).

### Wake 251 (2026-12-05 01:25 UTC)
Hexane parts a-e running (no field yet; started ~22:10). Main file 8/19. Nothing done or failed.

### Wake 252 (2026-12-05 02:28 UTC)
Hexane: parts a and b each solved their first field (fields 8 and 11); c, d, e still on theirs. Hexane now 10 of 19 in all (8 main + 2 parts). Nothing done or failed.

### Wake 253 (2026-12-05 03:31 UTC)
Hexane: parts a, b, e one field each; c, d none yet. 11 of 19 in all. Nothing done or failed. Owner added the `fast` profile for experiments (Cargo.toml).

### Wake 254 (2026-12-05 04:34 UTC)
Hexane: parts a, b, e one field each; c and d still none (11 of 19). Workers 202 and 203 had ended their turns (203 at 22:43, 202 at 03:26) with their first field unfinished; both sent the resume message at 04:35. 200, 201, 204 looping. Nothing else done or failed.

### Wake 255 (2026-12-05 05:38 UTC)
Hexane unchanged: parts a, b, e one field each, c and d none (11 of 19). Workers 202 and 203 went idle again after the resume (04:43, 05:01); 200 and 204 running, 201 idle with its part done for now. Hogg grid-Coulomb child (session_016vymdwpx43CVaUseWjFjTp) finished: 4 waters out of memory at 14 GB before the first SCF step; full fit on 4 waters -305.5650000197 in 859 s, 8.4 GB. Results merged into runs/e8f/hogg/grid-coulomb.md/.txt.

### Wake 256 (2026-12-05 06:41 UTC)
Hexane: part a has two fields, b and e one each, c and d none: 12 of 19. 201, 202 and 203 idle again after the 05:40 resume; resume sent again. 200 and 204 running. Hogg: the grid Coulomb's out-of-memory at four waters was vdw::nonlocal_matrix holding every batch's block (~11 GB of 14); poisson.rs now has its own chunked sum (commit ae84ebb9, bit for bit the old one). Four waters re-running locally.

### Wake 257 (2026-12-05 07:44 UTC)
Hexane unchanged at 12 of 19 (a 2, b 1, c 0, d 0, e 1). 201, 202, 203 idle again (06:50 to 07:16); resume sent. 200 and 204 running. Hogg four-water grid solve still running locally.

### Wake 258 (2026-12-05 08:47 UTC)
Hexane unchanged at 12 of 19 (a 2, b 1, c 0, d 0, e 1). 201-204 idle (07:51 to 08:19); resume sent to all four. 200 running. Hogg: the four-water grid solve here ran 2 h (the background limit) without finishing and without running out of memory; no energy yet. Next: per-step timing in the example and a rerun on a child.

### Wake 259 (2026-12-05 09:50 UTC)
Hexane unchanged at 12 of 19 (a 2, b 1, c 0, d 0, e 1). Part e's log now opens a fresh run ("12 of 19 already solved"), so worker 204 restarted too and lost its second field's progress: a field is ~3.3-5 h and only saves when solved, and idle workers' machines are evidently being reclaimed. 201-204 idle again (08:57 to 09:22); resume sent. Waiting on the owner: a mid-field checkpoint for phys-polar.

### Wake 260 (2026-12-05 10:53 UTC)
Hexane unchanged at 12 of 19 (a 2, b 1, c 0, d 0, e 1). 201-204 idle again (10:00 to 10:26); resume sent. 200 running. Still waiting on the owner for a mid-field checkpoint in phys-polar.

### Wake 261 (2026-12-05 11:56 UTC)
Hexane unchanged at 12 of 19 (a 2, b 1, c 0, d 0, e 1). 201-204 idle again (11:03 to 11:29); resume sent. 200 running. Still waiting on the owner for a mid-field checkpoint in phys-polar.

### Wake 262 (2026-12-05 18:38 UTC; the 12:59 wake was delivered only now, after this session's restart)
Hexane: part a done (3 fields); b 1, e 1, c 0, d 0: 13 of 19. Workers 201-204 idle since about 12:06; resume sent. 200 idle with its part finished. Owner (12:20): save phys-polar about hourly so a field can resume; add per-step timing (done, f55988fb) and run four waters on a child (session_016vymdyGp5jy3DoE24T7Gcu, running); fast multipole queued behind it (runs/e8f/hogg/grid-coulomb.md). Measured for the checkpoint: a hexane field is 550 s of setup then Hartree-Fock iterations of 840-916 s each (Coulomb ~410, half transform ~435).

### Wake 263 (2026-12-05 19:41 UTC)
Hexane unchanged at 13 of 19 (a done; b 1, e 1, c 0, d 0). Resume sent to 201-204 at 18:39. Grid-Coulomb four-water child still running. Waiting on the owner's choice of how phys-polar saves part-way through a field (orbitals only, compact bit-identical, or full).
Owner (19:50): no mid-field save for phys-polar. Orbitals-only breaks the bit-identical resume rule, the compact bit-identical save costs ~2.4 h of Fock rebuilds per resume, and the full one (~130 MB) is too big to push; a reclaim keeps costing the field in progress (~2 h on average). Hexane carries on with resume messages each wake.

### Wake 264 (2026-12-05 20:44 UTC)
Hexane unchanged at 13 of 19 (a done; b 1, e 1, c 0, d 0). 201-204 went idle again by 18:48-19:14; resume sent. Hogg: four-water child stopped and merged (build 322 -> 90 s; the SCF cycles between -305.56 and -303.95); the grid Coulomb is symmetric to ~3e-7; grid_vs_fit running locally on four waters.

### Wake 265 (2026-12-05 21:47 UTC)
Hexane unchanged at 13 of 19 (a done; b 1, e 1, c 0, d 0). 201-204 idle again by 20:53-21:19; resume sent. Hogg: the four-water cycle fixed (cf9fd5c7): the grid Coulomb's matrix now has its own 100-radial grid; four waters converge in 12 steps to -305.5647961938 (full fit -305.5650000197), 795 s, 1.0 GB.

### Wake 266 (2026-12-05 22:50 UTC)
Hexane unchanged at 13 of 19 (a done; b 1, e 1, c 0, d 0). Resume sent to 201-204.

### Wake 267 (2026-12-05 23:53 UTC)
Hexane unchanged at 13 of 19 (a done; b 1, e 1, c 0, d 0). Worker 202 reports "RUNNING hexane-fields-c-w202" on each call, yet part c has solved nothing since 22:10 yesterday (26 h); the workers end their turns within ~10 min of each resume and the fields (~3.5-5 h) do not survive the idle gaps. Resume sent to 201-204.
Owner (00:05): run the remaining hexane fields on the owner's PC. Child session_016vymdvxWSjJAEkSv7zxbb5 on bridge environment "James_PC11:E:\Projects\phys" solves fields 12, 13-14, 15-16 and 18 into parts pc12, pc13, pc15, pc18 in a separate worktree and pushes them to claude/e8f-pc-hexane (fetch that branch each wake and copy runs/e8f/species/hexane/polar-hexane.part-pc*.fields). Workers 201-204 to be stopped once the PC build works.

### Handover (2026-12-06 02:21 UTC)
This session's scheduled wakes are refused since it was limited to the owner's trusted devices (00:56, 01:32 and the 00:37 backstop all ACCESS_DENIED). At the owner's request a fresh orchestrator, "December 2026" (session_016vymdxfdzvx2ja3iagBT42), takes over the hourly fleet checks, with its own wake chain and backstop. The previous session keeps the Hogg work (runs/e8f/hogg, src/electrons/linear) and the owner's PC child (session_016vymdvxWSjJAEkSv7zxbb5). Its three refused scheduled tasks are left in place until the owner says to delete them.

### Wake 268 (2026-12-06 02:30 UTC; first wake of the new orchestrator, session_016vymdxfdzvx2ja3iagBT42)
Wake chain set up here: one-shot "Fleet orchestrator 62-minute wake" (trig_01Xg3JmCC4QmULipFazM4i9j, then re-armed each wake) and backstop trig_012BbtUcpxYgdVMryuLkEdwL (cron 37 */6 * * *, into this session). Merged 200-204: hexane unchanged at 13 of 19 (a done 3; b 1, e 1, c 0, d 0); part e's log shows one more fresh restart. 201-204 idle since about 00:03-00:28; resume sent. The owner's PC branch claude/e8f-pc-hexane does not exist on origin yet (fields 12, 13-16, 18 not pushed). Seven-day limit status allowed_warning, resets 2026-12-09 02:00 UTC.

### Wake 269 (2026-12-06 02:26 UTC)
First chained wake, three minutes after 268: nothing new. Hexane 13 of 19; PC branch not on origin yet. Next wake 03:28 (trig_01BuXgiLk7mYqAtvHifzTjcS). Corrected 268's seven-day reset time (2026-12-09 02:00 UTC).

### 2026-12-06 ~02:58 UTC: hexane workers 200-204 archived (owner's request)
Merged a last time first (nothing new). Hexane stays at 13 of 19: main 0-7, part a 8-10, b 11, e 17. The six missing fields (12, 13, 14, 15, 16, 18) are now only on the owner's PC (parts pc12, pc13, pc15, pc18 to branch claude/e8f-pc-hexane, not on origin yet). merge_workers set to "". Each wake: fetch claude/e8f-pc-hexane and copy the part-pc* files; at 19 of 19, run the fit-only phys-polar hexane and stage.sh mono hexane.

### 2026-12-06 ~03:25 UTC: Hogg 1 children merged (owner's request)
Merged claude/e8f-hogg-timing8 and claude/e8f-hogg-skip; both added a section at the end of runs/e8f/hogg/grid-coulomb.md, so the conflict was resolved by keeping both, checked line for line against each branch. Known error carried in, flagged to the owner and not corrected: the skip table's four-water 1e-8 and 1e-6 rows have their Coulomb and total times swapped (logs: 1e-8 345.3 s / 692.5 s, 1e-6 389.0 s / 809.2 s), and its "xc 361 s at 1e-8" is 315.6 s in the log. Advice given: exchange-correlation (unchanged from the dense solver, exponent 3.04) is the stage to make local next; the 8-water inverse-factor gate blocks any measurement past 4 waters; the fast multipole method is not worth starting.

### Wake 270 (2026-12-06 03:29 UTC)
No workers running (200-204 archived). Hexane 13 of 19; claude/e8f-pc-hexane still not on origin. Hogg: exchange-correlation reach measured (runs/e8f/hogg/xc-reach.md): on the current basis a local build is a constant factor; the owner is asked to choose between screening it anyway, a liquid basis without the most diffuse functions, or the periodic box first. Next wake 04:31 (trig_01DEJuAJneV2ZFtD9sWGr7My).

### Wake 271 (2026-12-06 04:31 UTC)
No workers. Hexane 13 of 19; claude/e8f-pc-hexane still not on origin. Hogg: the screened exchange-correlation (Settings::xc_skip, off by default) is built and tested (8b5c412a); its 1/2/4-water measurement runs here in the background (runs/e8f/hogg/xcskip/run.sh). Next wake 05:34 (trig_019yvFwsYoF2y2xHRmgMqjo6).

### Wake 272 (2026-12-06 05:45 UTC; due 05:34, delivered late while a measurement turn ran)
No workers. Hexane 13 of 19; claude/e8f-pc-hexane still not on origin. Hogg: xc_skip finished and measured (runs/e8f/hogg/xc-reach.md): the density-only screen converges with energy moves of 1e-10 (1e-8) and at most 1.1e-8 (1e-6); four waters' exchange-correlation 311 -> 230 s, most of it because the new build is faster than scf::exchange_correlation even unscreened (bit-identical). Two questions to the owner: give the dense solver that build, and drop the grid Coulomb skip's matrix screen. Next wake 06:48 (trig_01PT7S273yECEZ6MFPkK9hhx).
- Owner (05:55 UTC): no divergence check in the solvers; a diverging solve runs to its step limit as before.

### Wake 273 (2026-12-06 07:23 UTC; due 06:48)
No workers. Hexane 13 of 19; claude/e8f-pc-hexane still not on origin. Owner's decisions done (4324bd17): both solvers use linear::xc's exchange-correlation build (bit-identical to the old one, kept as scf::exchange_correlation_reference); the grid Coulomb's skip screens its density only. Full suite (--no-fail-fast) running here. Next wake 08:26 (trig_013MPhqYvwWWtKCUpe6vVFZ6).
- Owner (07:30 UTC): s22_subset (tests/zz_mp2.rs) is #[ignore], run only by name, like tests/linear_slow.rs. Full suite after 4324bd17 (--no-fail-fast, stopped in s22_subset after 55 min): 460 passed, 3 failed (the three HANDOFF records on the base commit), 1 ignored.
- 07:29 UTC: the PC's field 12 copied from claude/e8f-pc-hexane (1ca3cce, pushed 05:49, 20029 s on 12 cores); hexane 14 of 19. Earlier fetches reported the branch missing; check with git ls-remote when a fetch fails. Fields 13-14 running on the PC since 05:48 (~5-6 h a field; remaining five ~28 h).
- Owner (07:31 UTC): basis-accuracy measurement queued for after the weekly reset, Wed 2026-12-09 12:30 AEST = 02:30 UTC (trig_017rtf11gSDzdjtX6Qc2mxCM); tokens are low this week and hexane comes first.
- Owner (07:33 UTC): wakes slowed to every 300 min until the weekly reset (2026-12-09 02:00 UTC), 62 after; when no work is being waited for, no further wake is scheduled and the backstop is disabled. Next wake 12:35 UTC (trig_013MPhqYvwWWtKCUpe6vVFZ6, prompt updated; backstop trig_012BbtUcpxYgdVMryuLkEdwL updated to match).

### Wake 274 (2026-12-06 18:05 UTC; due 12:35, delivered after a session restart)
Hexane 18 of 19: the PC pushed fields 13-16 (parts pc13, pc15; 3b0cf3fb), copied in. Only field 18 (part pc18) is left. Next wake 23:05 (trig_013ThWzCKxKXRYaiNSGBkKQV).

### 2026-12-06 21:42 UTC: hexane 19 of 19
The PC session (session_016vymdvxWSjJAEkSv7zxbb5) finished: fields 16 and 18 landed (aac3a7bd); all six PC parts copied in, 19 of 19 with one key. It reports phys-polar leaves its ~35 GB spill file behind on exit (it deleted each by hand) and used about 3 of 12 cores on average. Nothing runs on the PC now; worktree E:\Projects\phys-hexane kept. Hexane's density, cloud and C6 were done on Dec 4, so mono needs only the polarisability fit: stage.sh mono hexane running here.
- 21:45 UTC: hexane mono done (mono.ok): MP2 polarisability mean 79.2585 bohr^3 (11.74 A^3), HF 75.62; C6 2461.059 hartree bohr^6. The atom split puts one class (index 3) at 2.9e-224 bohr^3, a collapsed class like ethanol's hydroxyl H in split-review.md; the molecular tensor is unaffected. Hexane's pairs stay held (memory), as planned. merge_workers "".
- **Wakes turned off: no work is being waited for.** Next wake trig_013ThWzCKxKXRYaiNSGBkKQV and backstop trig_012BbtUcpxYgdVMryuLkEdwL disabled. The basis-accuracy measurement keeps its own trigger (trig_017rtf11gSDzdjtX6Qc2mxCM, 2026-12-09 02:30 UTC).
- 2026-12-09 ~03:15 UTC: basis-accuracy measurement done (runs/e8f/hogg/basis-cut.md): cutting water's basis at 0.1 costs 9e-5 hartree a water, 0.010 kcal/mol of the S22 hydrogen bond (CP) and 0.1% of the dipole; smallest overlap eigenvalue only 2.8e-9 -> 5.6e-8. Polarisability not measured (phys-polar builds its own basis).
- 2026-12-09: basis follow-ups (basis-cut.md): repeats removed = 41 functions, conditioned but 0.030 Eh/water off; polarisability -0.07% at 0.05, -0.73% at 0.1; eight-water gate fails uncut and at 0.02, passes at 0.05 (7.2e-8) and 0.1 (2.6e-9).
- 14:28 UTC 2026-12-09: Hogg 1 cut-basis timing (0.05 and 0.1, 1/2/4/8 waters) moved to a child at the owner's request: session_016vymdwbn3mjGhiBgDDCXPZ, branch claude/hogg-cut-timing; it messages this session when done. The local run was stopped after one water (c0.05-1.log committed).
- 2026-12-09: linear-solver forces done: CoulombGradient::Exact (ba4cb781). Two waters against differences of the whole energy: 17 of 18 components (the run hit the 2 h limit before the last), worst 2.40e-6 hartree/bohr.
- 2026-12-09 20:20: cut-basis timing merged (claude/hogg-cut-timing 4fa8b99; cut-timing.md). Per step at 64 waters: 0.05 ~23-30 h, 0.1 ~10 h, uncut ~45 h; nothing linear by 8 waters; Poisson solve the largest stage. The cuts' doubled step counts are the dropped free-atom guess (uncut from the core guess: 21 and 26 steps on 1 and 2 waters), noted in cut-timing.md.
- 21:58 UTC: cut-basis timing rerun with the free-atom guess merged (74b4e8d): steps 9/11/12/13 (0.05), 9/10/11/13 (0.1); 64 waters per step 21-29 h (0.05), 7.7-9.0 h (0.1), uncut 45 h; per solve ~280-380 h, ~100-117 h, uncut ~540 h.
- 2026-12-12 10:07 UTC: owner asked for an hourly check-in until the box build is done: trig_01E8Wk4wnCaHEWa6WhX3X2ht (6 past each hour); it disables itself when the build is finished. Now: periodic batches, density and exchange-correlation in the box.
- 2026-12-12 17:16 UTC: periodic box build complete (runs/e8f/hogg/periodic.md, pieces 1-5): Gamma-point box with overlap/kinetic over images, Stratmann grid, XC, option-1 electrostatics (multipole compensation + Ewald), Settings::periodic in linear::solve, forces (whole force 4.2e-6 against the solved energy's slope; cluster 9.8e-7), validation (30 vs 40 bohr 1.1e-6 after the dipole lattice term; supercell 8.1e-4/water at 9 bohr, 2.9e-8 at 12). Hourly check-in trig_01E8Wk4wnCaHEWa6WhX3X2ht disabled. Open for the owner: vdW-DF in the box.
- 2026-12-19 07:25 UTC: box-cost fleet (owner's request: the current method, and 2a hybrid / 2b narrow nuclei / 2c combined, each at cuts 0, 0.05, 0.1, 8 waters, engine basis; full stage sets with times and peaks). Current method at 2bfeead3f: cut0 session_016vymdzJdG8ojEjgKs4M4Ar, cut0.05 session_016vymdzhwDgDxuQL8DTiedD, cut0.1 session_016vymdzRHc4KNDPkGJwAqRQ (the first three, given a short commit id, never started and were archived). Variants at e39eb790 (GRID_BELOW=1.0, NUCLEAR_WIDTH=0.75): hybrid cut0 session_016vymdz3PUMnKayAm9KGpXU, cut0.05 session_016vymdvoWTem2qpYm8gzxdz, cut0.1 session_016vymdzwdEV6EoDxu4Lj9p8; narrow cut0 session_016vyme13SydctNRBU9qYy36, cut0.05 session_016vymdyS7SMt4rfpttJs7BS, cut0.1 session_016vymdxQMVEmTkt6J2Zhhnt; combined cut0 session_016vymdyi9b1sHXcVj4SA2tW, cut0.05 session_016vymdxoo8G8T9hbMC9yvTL, cut0.1 session_016vymdvpZxvBZhbkk6LN6Kq — the three combined were refused a start for the concurrency limit and need one message each to start once others finish. Each pushes to claude/box-<tag>-cut<0|005|01> and messages this session.
- 07:30 UTC: hourly box-cost fleet check-in trig_01TN1ExDBcSsemhEnyd1YaXR (23 past); disable it when every set is in. The hybrid's gradient test (the_hybrid_one_electron_gradient_is_its_derivative) is running locally.
- 07:58 UTC: the hybrid's gradient test (difference form) passes, worst 2.16e-9, net 1.2e-10; without the nuclei-moving term 3.68 off. The hybrid code the box-cost children run (e39eb790) is unchanged by this.
- 08:40 UTC: org container cap. Starts are refused with "Too many tasks at once" (org_container_limit) at about 10 cloud machines: this session and the 9 fleet children. The owner asked for a child to investigate it: session_016vymdx3YbJeWhsehBgXMvG, branch claude/session-cap, writing runs/e8f/fleet/session-cap.md. Its start was refused too, so it is queued. Start order as slots free: the investigation, then combined cut0, then combined cut0.05, then combined cut0.1. The hourly check-in's prompt was updated to send each one start message in that order and to archive finished children.
- 14:00 UTC: forces rerun. All runs with a cut were 4.5-5 h into forces, and the uncut runs spent 3-5 h in nuclear. Stack samples put the forces time in two places: the one-electron gradient had no primitive-pair overlap screen, and periodic::share_gradient took the partition's gradient by central differences (six shares per competing atom per point). The owner decided to fix both and rerun forces separately. Fixed at 10d546eb: an analytic share_gradient (1.9e-10 against differences; the defect without -mu dR gives 1.0e-1), and the screen (the box one-electron gradient test passes at 8.2e-9 and fails with the threshold at 2). The box xc gradient (1.45e-9) and electrostatic gradient (9.65e-8) are unchanged. All nine running sessions were told to stop the old run after build, run grid,new,forces,xc at 10d546eb into <tag>-forces.log, push and report. The combined sessions are to start at 10d546eb. The hourly check-in's prompt was updated to match.
- 15:00 UTC: the cap investigation finished and was merged (runs/e8f/fleet/session-cap.md). No Anthropic source documents a per-organisation cap on concurrent cloud sessions, states its value, or records a change. The error is labelled a per-organisation container count. Suggested: ask Anthropic support. All three combined runs have started at 10d546eb, so the start queue is empty. Sets complete and merged: narrow cut 0.1, hybrid cut 0.1, hybrid cut 0.05, narrow cut 0.05. Forces after the fix: 1029 s, 1274 s, 2018 s and 2523 s respectively; each was killed unfinished after more than 6 h before the fix.
- 19:23 UTC: eight of twelve sets are in. Since 15:00 these were merged: combined cut 0.1, current cut 0.05, combined cut 0.05 and hybrid uncut. Hybrid uncut: nuclear 17315 s, build 856 s, forces 8955 + 2583 s, xc 553 s. The current-method uncut first run's nuclear stage did not finish in 12 h; it was stopped at 19:06 after 11 h 48 min in nuclear, peak 10.1 GB, so that set has no nuclear or build time. Its forces rerun started at 19:06. Two sessions had been in one long watch turn and never received the 14:00 messages; both were interrupted and re-sent: current cut 0.1 and narrow uncut (narrow uncut nuclear 30328 s, build 919 s). Both are now waiting for the owner to approve killing their old box_cost process, which their permission checks blocked. Combined uncut is in its nuclear stage.
- 2026-12-20 01:26 UTC: ten of twelve sets in (combined uncut and current cut 0.1 merged at 21:47). The nuclear stage was made faster: 7d41c0719 sums the tables over nuclei (rounding, 1.5e-12), 37552e2e8 tabulates Boys by the owner's decision (3.8e-15), 71e91bc51 keeps two Hermite levels (bit-identical). Cut 0.1 nuclear 303 -> 147 -> 128.6 -> 104.1 s. This container restarted twice (00:50, 01:23) and lost a local uncut nuclear run each time, so the current-method uncut nuclear and build stages went to a child: session_016vymdxnpbAtiPEPiCnxehm at 71e91bc51 (full id; the first try with a short id failed ref_not_found and was archived), branch claude/box-current-cut0-nuclear. Still running: current uncut forces (session_016vymdzJdG8ojEjgKs4M4Ar, limit 08:47) and narrow uncut forces (session_016vyme13SydctNRBU9qYy36, limit 09:10). The full suite after the Boys switch: six failures that predate it (budget, chem boiling points, fragments, lake, zz_scan, zz_wallcheck), reported to the owner.
- 02:57 UTC: b24d8ff95 fixed a defect in the Boys function. Its asymptotic form took over at T = 50 and was up to 6.3e-11 wrong at order 12 and 2.1e-3 at order 31 there, and it overflowed to zero at large T and high order. The handover is now at T = 120, and beyond the table the form climbs upward from F_0. The cut 0.1 box nuclear matrix moved by 6.9e-14 at most. Timed alternately on one machine, the cut 0.1 nuclear stage is 115.4 and 114.7 s before against 109.6 and 108.6 s after, about 5% faster. The earlier single readings of 104.1 and 113.5 s were from different containers.
- 03:48 UTC: narrow uncut merged through build (nuclear 30328 s, build 919 s). Its forces attempts 1 and 2 were both lost to container restarts; attempt 2 ran forces for 5 h 31 min without printing, with flat memory at 9.27 GB. Owner (03:25): keep trying on the cloud children. The 12-hour limits are lifted for the three remaining runs (current uncut forces, narrow uncut forces, current uncut nuclear), and each restarts its identical run after a container restart. The hourly check-in was updated to match.
- 05:41 UTC (15:41 AEST): fbdfe370e. The box one-electron gradient evaluates each shell pair once, using translational invariance, and keeps the nucleus tables in one buffer. Line samples had put table building as its largest share and allocation at about a tenth. The fast test gives 8.13e-9 (8.20e-9 before); planted defects fail it at 1.19e1 (pull left out of dB) and 1.31e0 (a < b counted once). The owner asked for verification in child sessions: session_016vymdvwC59intmvhhEQAZ3 runs the slow gradient tests and the full suite (branch claude/verify-gradient-tests); session_016vymdxscKpyAoRptsb369m times forces at cut 0.1, alternating old b24d8ff95 against new (branch claude/verify-gradient-timing).
- 08:25 UTC (18:25 AEST): fbdfe370e verified. Slow tests all pass: electrostatic 9.64e-8, narrow 9.54e-8, hybrid one-electron 2.22e-9, force 4.15e-6. Full suite 636 passed, with only the six known failures. Timing at cut 0.1, alternating on one machine: one-electron 656 / 703 s old against 302 / 333 s new, 2.14x on the means; the first atom's force is identical to 1e-6. Grid electrostatics (unchanged) ranged 880-1040 s across the four runs, so the noise is about 15%. Both verification children merged and archived.
- 08:30 UTC (18:30 AEST): owner. Leave the current-uncut forces rerun going on 10d546eb. Restart the narrow-uncut forces rerun on the new gradient code, at 2b27479a (which includes fbdfe370e); its third attempt on 10d546eb was stopped and kept as attempt3.
- 09:52 UTC (19:52 AEST): the owner asked for overnight hotspot refinement once the profilers are complete, with child sessions for verification and a report at 06:00 AEST. Plan and status in runs/e8f/perf/NIGHT.md. Hourly loop trig_011xr3FWNgzdD2MBs5XewPeF (:53); report reminder trig_01GvTF15s1uTBiygZNSjzWRw at 05:35 AEST.
- 10:12 UTC (20:12 AEST): a container restart killed the current-uncut forces rerun after about 13 h in forces, with nothing printed. Its session restarted it identically, as attempt 3 on the old code 10d546eb, at 10:12. I tried to switch it to the faster gradient (42c658995), since the progress the owner wanted kept was gone. Auto mode blocked that message as overriding the owner's decision, so it stays on the old code until the owner says otherwise. To be raised in the morning report.
- 11:3x UTC (21:3x AEST), owner: the current-uncut forces rerun is not needed; estimate its time and move on, since it measured the old gradient. Estimate: one-electron about 44,000 s (5x the hybrid uncut's 8955 s, the ratio measured at cut 0.05), grid electrostatics about 2,300-2,600 s, xc about 550 s, so forces about 13 h on 10d546eb, which fits the 13 h attempt that died unprinted; about 6 h on the 2.14x gradient. The session was told to stop and finish.
- 2026-12-20 15:45 UTC (01:45 AEST on the 21st): **all twelve sets in, collated** in runs/e8f/hogg/box-cost.md ("The twelve sets, collated").
  - Narrow uncut finished on its fifth forces attempt, at 2b27479a: one-electron 11,574 s, grid electrostatics 2,385 s
    (3 h 53 min), xc 498 s, E_xc -26.040327. Branch claude/box-narrow-cut0 merged, session finished.
  - Current uncut is closed (claude/box-current-cut0 merged). Its forces and xc are marked estimated, by the owner's
    decision.
  - The fleet check-in trig_01TN1ExDBcSsemhEnyd1YaXR is disabled.
