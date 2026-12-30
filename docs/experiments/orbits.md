# Orbits for millions of years, a run that can be stopped, and every pull at once

Three general pieces, asked for by the owner while forming a planet from a disc
(`docs/experiments/planet-disc.md`, on `claude/planet-disc-experiment`). None
knows about discs.

| Piece | What it is for |
| --- | --- |
| `solvers::orbits` | Bodies going round one that outweighs them all, followed for 10^6 years and more, with close passes and meetings |
| `solvers::direct` | Every pull between up to a few thousand bodies, nothing left out, and who is near whom |
| `persist::Kept` | A solver's own long run, kept in a file and gone on with **to the same bit** |

**Not chosen by the engine by itself yet.** `advance_node`'s gravity step adds
relativity's corrections and the delay of a pull; `solvers::orbits` has neither,
and starts afresh when it is handed bodies with no memory of the last step.
Choosing it there now would drop laws a world has today.

## How the orbits are followed

Chambers (1999). Each body goes along its orbit round the heavy one exactly;
the others' pulls are given as kicks at the ends of a long step. A pair that
comes close is handed over, smoothly, to small steps. What a meeting does is
the caller's (`Meetings`); the energy it takes is booked.

## Accuracy

`examples/orbits_drift.rs`: 60 bodies of 0.04 Earths stirred by a tenth of their
speed, steps of 4 days. The figure is the part of the energy that does not come
back within 1,000 steps.

| Hand-over, in long steps' travel | Lost in 1,000 steps |
| --- | --- |
| none asked | 1.6e-6 |
| 0.8 | 7e-8 |
| **1.2 (used)** | **1.9e-8** |
| 1.6 | 8e-9 |

Three faults made the energy climb rather than wander, each a small kick always
the same way:

- the hand-over was too narrow for fast bodies: they crossed it in one step;
- the last small step of a long one was a stub, so the run backwards was not
  the same run;
- the small step switched between two rules and between pairs. It is one
  blended rule now.

Over 5,000 years of a real late disc of 62 rocks: 6.7e-8 (rms), against 4.0e-6
with no crossing rule. An orbit alone comes back, after 100 turns, to within
rounding.

## Cost

Pulls four at a time, each pair once, kept from the end of one step to the start
of the next. On a machine doing four other runs: 0.7 to 0.9 hours per million
years for 60 bodies, meetings apart.

`direct` in the rock solver (`examples/planet_hit.rs`, 400 bits), against the
tree, on four hits of the first disc: **the same pieces, melt, cracks and energy
to every digit printed**, for about a quarter to a third of the processor time.

## Stop and go on

`planet_disc` with `SAVE=file`. A run of 8,000 years with 8 hits and 6 near
misses, killed outright three times: frames, hits, near misses and the kept file
are byte for byte those of the run left alone.

## A captured moon asked about at every pass (30 December 2026)

Two that passed with nothing to show for it were asked about again whenever they
came nearer *or slower*. A moon whose lowest point the star lifts is slower
there and pulled less, so it was asked about nearly every time round, a minute
of the rock solver each: seed 10 of the long rehearsal caught a 0.007-Earth rock
about its 0.393-Earth world and went 45 years in some 100 minutes. Now they are asked
again when the pull across them (1/near^3) or the kick (1/(near^2 fast)) is a
tenth harder (`HARDER`). On a moon like it, over 40 years of some 468 passes: 357
asked before, 3 after (`a_weaker_pass_is_not_asked_about_again`).
