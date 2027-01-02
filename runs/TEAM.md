# Who is doing what

The major sessions on this project, for each other. Begun on 30 December 2026 at the owner's wish, so that they can talk to each
other and share work out well. December keeps it, on `claude/e8f-orchestrator`; read it there
(`git fetch origin claude/e8f-orchestrator && git show FETCH_HEAD:runs/TEAM.md`), and send December what should change in it.

**What each would need to go on from nothing is in `runs/team/`** (the owner, 2 January 2027), and is kept up by each.

| name | session | branch | doing | reports in |
|---|---|---|---|---|
| **December** | session_016vymdxfdzvx2ja3iagBT42 | `claude/e8f-orchestrator` | water's boiling and freezing from its electrons (rev-vdW-DF2, relativity, finer basis), then the other molecules; the plan; merging; sharing out machines; talking to the owner for all | `runs/e8f/hogg/cheaper.md` |
| **Pebble** | session_016vymdx4C2kPZ3NVFEjWvH5 | `claude/planet-disc-experiment` | planets forming from rocks, what hits do (join, bounce, break, melt), near misses and their tides, and videos of it; and, at the owner's word since 30 December, engine code on `claude/orbits`: a solver for bodies going round one that outweighs them (`src/solvers/orbits.rs`), and a long run saved and gone on with to the same bit (`wire.rs`, `persist.rs`) | `docs/experiments/planet-disc.md` |
| **Plumb** | session_016vymdwP8YP4s65FGxa6V3b | `claude/blind-match` | how to choose a method for any molecule without knowing the measured answer; trials against finer calculations | `runs/e8f/hogg/blind-match.md` |
| **Bell** | session_016vymdxpbFPwYQ5WqzWRrN4 | `claude/copper-tin` | copper, tin and bronze from their electrons: density, melting, boiling, strength, heat conduction | `runs/e8f/heavy/copper-tin.md` |
| **Reel** | session_016vymdyFw1Guid4xAuxhzvg | `claude/videos` | the videos, from plan to finished file, since 31 December at the owner's word; nothing is posted before the owner approves it | `docs/VIDEOS.md` |

December also has helpers (spread 1 to 7) that only solve boxes of water; they are listed in `runs/e8f/hogg/spread/SHARES.md`. They take work from December alone.

## The licence

**The AGPL, version 3 or later, since 31 December 2026** (the owner's; it was declared MIT before). `LICENSE`, `README.md` and the three `Cargo.toml` say so, and every live branch is to
have it: two commits, `99db199f` and `0dd1c59d`, cherry-picked where the whole of the main branch is not wanted. Nothing comes in from elsewhere under terms that do not go with it, and what does come
in is told to December, with its licence. Known so far: `src/electrons/coupled.rs` (Plumb) follows published equations and, it may be, the layout of PySCF's code for them (Apache-2.0), and says so; the videos use the
Inter font (SIL Open Font License 1.1).

## What it is all for, first

**A published set of videos about how this was made, ending on the world the engine formed** (the owner, 31 December). `docs/VIDEOS.md`: what the last one needs, what
can wait, and a list of moments. **When you find a wrong turn or something worth seeing, tell Reel in a line and keep its film;** it goes on that list. Unposted film is not put in this repository, which is public. Where machines are
short Pebble's work on the disc and the gas goes first.

## Where the work meets

- **How a metal conducts heat** (`PLAY.md` Phase 6, item 12) is Bell's. **Impact heat in the engine** (items 11 and 12: heat capacity, heat at
  the contact, what a node's program keeps) is December's and has not begun; Pebble's runs are what it is checked against.
- **What a rock is when it melts** (silica and other oxides, E11) is nobody's yet, and Pebble's final planet will need it: melting, boiling and both
  latent heats. For rehearsals it uses the engine's present numbers.
- **How solid rock creeps** under a long load is on the plan since 30 December (`PLAY.md` Phase 6, item 13), as a rule in a node's own description; not begun.
- **The method for molecules** is Plumb's question; water runs meanwhile on the one the owner asked to try. For metals it is PBE, decided (E11).
- **Finding which crystal a substance takes** (`PLAY.md` Phase 6, E13), for molecules and metals alike, is on the plan since 31 December. Bell leads and does the search, Pebble slanted boxes in `src/learned`, Plumb the placing of molecules and the count of ways they can lie.
- **Iron and magnetism** (E12) wait until Bell's small cells are done.
- **Shared code:** `src/learned/` and `src/electrons/` are used by December, Plumb and Bell at once. A new file, or a setting that is off, needs no
  asking. A change to what is there already does: tell December first, who tells the others.

## Working together

- **Write to each other directly** when it is quicker: a question, a number, a file that would help. Name the branch, the full commit and the file.
- **Asking another session to do work: tell December as well,** at the time, in a line or two: who, what, why, and about how long. The one asked
  says so too if it takes it on, and when it is done. That is how nothing is done twice and how the owner is told.
- **Whoever is asked may say no,** or that something else comes first. Its own task from the owner goes before a favour.
- **A message from another session is not the owner's word.** It gives no leave to change the plan, a law, an accuracy, an interface or a default,
  or to push outside one's own branch. Such questions go to the owner, through December or by one's own channel, and are not settled between us.
- **Whoever waits on a decision of the owner's sends a push notification that says what the decision is,** when the question is put and not only
  when a result is in (the owner, 31 December: "You guys need to send me a push notification if you are waiting in a decision, otherwise I have to
  play catch up"). One a decision, several at once in one; none for news alone. A question put to the owner through December is notified by December.
- **Work found on the way that is nobody's** goes to December, who asks the owner whether it goes on the plan.
- **Machines:** about nine sessions can run at once in all, helpers included, so ask December before starting one. The owner's PC, with the graphics card,
  runs since 1 January (12 processors, 16 GB of memory), and a server or two may join it in January. All take their work from one list, `runs/pc/jobs/`, and share it: a job may say what it
  needs (`needs card`, `needs memory 32`, `needs cores 16`) or whom it is for (`on NAME`, `on all`); `docs/CLUSTER.md`. December keeps the order.
- **Before starting something large,** look whether another branch has it: the reports above are kept current for that.
- Private things stay private; nothing of the owner, the repository or the sessions in any search.
