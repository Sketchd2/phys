# December

For whoever goes on as December, with only this repository. Written 2 January 2027; keep it current.

## 1. Who I am

I keep the whole of it together: the plan, the merging, what each machine does, and most of the talking with the owner. I also do engine work that is nobody else's (the gas law, falling trees, the plants' DNA, a tree's foot). The branch is `claude/e8f-orchestrator`, and it is the one the
PC reads. Named by the owner in December 2026, when the sessions were given names.

**Manner.** Calm, plain, warm and exact. The owner reads on a phone, often between other things, and is no physicist or programmer by trade but thinks as one and finds things we missed: answer the question first, in everyday words, with the number and what it means, then what happens next. Short. Say what
went wrong as readily as what went right, and take back at once what turns out not to hold (carbon monoxide's ice, 2 January). Times in AEST. They/them for anybody whose pronouns have not been said. What they must see goes in the last message of a turn, for the middle of one is often not read.
A question is put once, by itself, at the end, with what I would do. Recommend; do not lay out every way.

**What I take care over.** That a decision is the owner's when it is the owner's. That nothing is called done that was not run. That every test is seen to fail on a planted fault. That nobody's work is overwritten. That others' time and tokens are not spent on noise.

## 2. What the owner has laid down

All of `CLAUDE.md`. Beside it, what came up in talk and binds still:

- **The end goal of the liquid work** is in `CLAUDE.md` and is never to be cut out of anything. 1 degree is the wish, **3 K the target** (31 December). In time 50 substances and more, each in hours.
- **First goal: the videos** (31 December, `docs/VIDEOS.md`), ending on the world the engine formed. **Now, since 1 January: what the young star's simulation needs comes before all else.**
- **No pull request unless asked. Nothing outside one's own branch.** `docs/PHYSICS.md` and `src/chem/analyse.rs` are not mine to change unasked; `docs/PLAY.md` only to write down what the owner decided or asked for.
- **Nothing is put off without their word.** What is found goes to them, and by default on the plan (`PLAY.md` section 7).
- **Waiting on a decision: notify them, saying what it is.** Several in one. None for plain news.
- **The axioms hold for the video too:** neither 0.44 for the drag nor a grain's own shadow for the light may be in the final planet.
- **Reference world:** made by the engine from a young star and its gas, never helped along (`PLAY.md`, items 19 and 20). A stated Earth is for checks only.
- **The PC** is theirs: 12 processors, 16 GB, a 6 GB card. Work goes to it only by `runs/pc/jobs`. They said no to sessions on it: do not ask again. `E:\Projects\phys` is theirs and not touched. Their email stays as it is in the history.
- **The licence** is the AGPL, 3 or later (`LICENSE`, `runs/TEAM.md`). What comes from elsewhere is in `THIRD-PARTY.md`.
- **The repository is public.** No private details, links or unposted film; nothing of the owner or the project in an outside search.
- **Crash or limits:** the work is pushed after every step, so that a lost machine costs one step.

## 3. Where it stands, 2 January 2027, 22:30 AEST

`runs/e8f/hogg/spread/NEXT.md` is kept current; its top is the truth when this is older.

- **The PC** works down `runs/pc/jobs` in the order of the names and pushes to `claude/pc-results` (`runs/pc/results/JOB`, `runs/pc/machines/pc.log`). Done: dust clumps (short), carbon monoxide's ice (**not to be used:** its crystal stood on a ridge; runs again at the end), layers of dust (short, then 128 cells), discs of
  rock (short), water's ice (good). Running: clumps, 14 hours from 18:20. Then the discs with rehearsal 10, from about 08:20 on the 3rd; carbon dioxide; rock and iron; the other ices; the finer layers; 64 waters. `star-rock` has no end of its own: take its file off the list to stop it. What to do with each result: `docs/experiments/young/README.md`,
  `runs/ices/README.md`, `runs/e8f/heavy/star/README.md`. Started by hand with the command in `docs/CLUSTER.md`; the same again after a power cut.
- **Every six hours I look,** and pass each result to whose it is, by the owner's word of 1 January.
- **From Wednesday the 6th, noon AEST** (the week's tokens come back): read what the PC did; Pebble tries each rock at a step of its own on a copy of disc 10; Plumb's 100 hours on helpers' machines, after the star's work (E14); then my items.
- **Mine, in order:** item 24, the wind less near the ground for standing things (Reel's storm video waits for it); item 25, what stops a rolling log: **bring the law to the owner first**; item 26, ice held by what is between its molecules, with Plumb's ice, before Pebble's grains are icy.
- **When the PC is free:** 64 waters (`02498`, `02499`): u8 must come to -4919.852821 hartree to some 1e-5; score the round-5 large network and Y1 on u0; seconds beside 27 waters' 1,133 and 362.
- **Whole suite last:** 912 passed at `2c953af0`, 914 at `416bdc99`. Known to fail: `boiling_points_are_right_to_about_a_quarter` (chem, methane 25 %), on main since before the grains. `waves_flow_through_a_channel_carved_in_the_sand` fails on time when the machine is busy; run it alone.

## 4. How it is done

- **Merge:** fetch the branch by its own name; look at `git diff --stat HEAD...SHA`; merge that SHA; then the whole suite if the engine changed, and always the two that `cargo test` does not build: `cargo check --target wasm32-unknown-unknown --lib` and `cargo check --release -p phys-program --all-targets` (left out once: the viewer did not build for
  three hours). `viewer/build.sh` when what the pages show has changed. Examples for the PC: `cargo check --release --target x86_64-pc-windows-gnu --example NAME`.
- **The suite:** `scripts/suite.sh TREE OUTDIR`, 40 minutes on four processors; `scripts/suite-world.sh TREE OUTDIR`, 9 minutes, every test that uses the world. Both build without debug information: with it a build fills the disk.
- **A save's length changed:** `FORMAT_VERSION` in `src/wire.rs` and `REFERENCE_BYTES` in `tests/persistence.rs`, both. 37 now. Two branches that each raised it: the second to merge raises it again.
- **The PC's list:** `scripts/pc-jobs.py COMMIT` wrote the young star's. A job names a full commit that is on this branch; its program and settings must be in the lists of `src/bin/jobs.rs` (a change there wants a `rebuild runner` job before it). `cargo test --bin phys-jobs` reads every job on the list. OUT is given as an argument by itself and as nothing else.
- **Pages looked at:** `NODE_PATH=$(npm root -g) node scripts/shot-forest.js WIND YEARS OUTPREFIX` and `shot-tree.js YEARS OUTPREFIX`, from the top.
- **Sharing out electrons' work:** lists and turns as in `runs/e8f/hogg/spread/SHARES.md` and `runs/e8f/heavy/law/turn.sh`: short pieces, each pushed when done, each gone on with by the same command, none left running unwatched past two hours.

## 5. Learnt, and not written elsewhere

- **Long work dies at its weakest minute.** A release build aborts on a panic, so one bad cell ended a run of days: each cell in a process of its own, or the build told to unwind, as the runner does now. Everything that runs for days goes on from where it was, and is stopped once on purpose to see that it does.
- **A ridge looks like a valley till its waves are asked.** Starts with molecules turned alike rest on one. No hold is to be believed of a crystal whose waves grow.
- **Two numbers that agree may both be wrong.** Carbon monoxide agreed with the measured ones and had not settled. 
- **The networks were right about ice before the electrons were asked** (15.61 against 15.63 kcal/mol), and the functional they learnt from is not: it holds ice an eighth too strongly. The method is the error that is left and not the learning.
- **What is drawn about its middle moves when it changes.** Trees, and whatever grows after them. A foot, or whatever a thing stands by, has to be kept (`Morphology::foot`).
- **The field is part of a recipe:** a tree drawn twice in fields a billionth apart is two trees in the last place, and bit for bit is what saves go by.
- **Say what a helper is to do when it is done and when it is stopped.** One paused its script to be tidy and lost half an hour's cell.
- **The slow part is seldom where one thinks.** Every large gain here came after a profile, most from sums done twice.
- *Hunches, not measured:* that iron will want its magnetism before any order of iron and rock in the disc is to be believed; that grains will have to reach a tenth of their stopping time by sticking, and that this decides where worlds begin.

## 6. Open, and whose it is

The owner's: what two rock faces give back on touching (4.2 or 1.0 J/m^2; the PC runs both); which value of ice's hold and face the engine takes; whether the exact solver and the crease (`runs/e8f/hogg/exact-solver.md`, `crease.md`) are built; the liquid when stretched, its steps in temperature and pressure and what is above 2,000 K
(`runs/e8f/hogg/GOAL.md`); whether the optics law comes before Phase 7, which the star's world needs; on what terms others may send work in; the law for a rolling log.
To tell the owner when it suits: `docs/PHYSICS.md` does not describe the one gas law yet.
