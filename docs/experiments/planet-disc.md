# Experiment: a disc of rocks round a star, and what a hit does

Rehearsal code, kept for reference. Two standalone examples; no engine source
is changed for them.

## `examples/planet_disc.rs`: the disc

Rocks at their real sizes. Big steps along exact orbits, small ones for rocks
that are close (Chambers 1999). Without `SOLVER` every meeting is a merger.
`HITS` writes each one: year, both masses (Earths), speed, escape speed (m/s),
angle (degrees).

    cargo build --profile fast --example planet_disc
    COUNT=100 EARTHS=2.5 INNER=0.7 OUTER=1.0 SEED=10 YEARS=3e6 \
      OUT=d.bin HITS=d.csv target/fast/examples/planet_disc

| rocks | AU | seed | years | left | biggest (Earths) | hits | energy drift |
|---|---|---|---|---|---|---|---|
| 100 | 0.7-1.0 | 10 | 3,000,000 | 29 | 0.875 | 71 | -3.5e-3 |
| 100 | 0.7-1.5 | 8 | 3,000,000 | 45 | 0.675 | 55 | -8.5e-4 |
| 100 | 0.7-1.5 | 7 | 3,000,000 | 46 | 0.350 | 54 | -1.2e-3 |
| 200 | 0.7-1.5 | 9 | 920,038 | 119 | 0.150 | 81 | -1.7e-4 |

Of the 261 hits, 146 were over 1.1 times the escape speed. The energy drift is
too large for a final run.

Those four took every meeting as a merger. With `SOLVER` set to the built
`planet_hit`, each meeting is worked out there and its pieces carry on in the
disc; `HITS` then also gives pieces, the two biggest (Earths), the part that
flew free as fine rock, and the part melted.

| rocks | AU | seed | years | left | biggest (Earths) | hits | joined | energy drift |
|---|---|---|---|---|---|---|---|---|
| 100 | 0.7-1.0 | 10 | 1,174,052 | 66 | 0.300, 0.252 | 76 | 44 | -2.9e-4 |
| 100 | 0.7-1.0 | 11 | 733,714 | 64 | 0.303, 0.228 | 78 | 47 | -1.3e-5 |

**All six runs above had a stepping fault** (up to commit 27f6e544): the small
steps rounded a stretched orbit into a circle within some 30 years. Both runs
with worked-out hits stalled following a small rock in a round orbit about the
biggest or second world. **Those two moons are not to be believed**: the
rounding also lifts an orbit's lowest point, which can keep a rock from falling
back. The steps now come out the same backwards (`a_moon_keeps_its_orbit`
checks it), and a tight pair with nobody near follows its exact orbit, so a real
moon would not stall a run.

Reruns with the steps mended, 100 rocks at 0.7-1.0 AU, stopped by the clock at
112 minutes or at 3,000,000 years:

| hits | seed | years | left | biggest (Earths) | hits | joined | energy drift |
|---|---|---|---|---|---|---|---|
| always merge | 10 | 3,000,000 | 28 | 0.800, 0.525 | 72 | 72 | -4.6e-4 |
| always merge | 11 | 3,000,000 | 33 | 0.750, 0.250 | 67 | 67 | -6.6e-4 |
| worked out | 10 | 1,559,564 | 59 | 0.434, 0.200 | 83 | 51 | -6.2e-4 |
| worked out | 11 | 1,308,679 | 62 | 0.560, 0.339 | 102 | 63 | -2.2e-4 |

The same runs at the same year (rocks left; two biggest):

| year | 10, merge | 10, worked out | 11, merge | 11, worked out |
|---|---|---|---|---|
| 300,000 | 58; 0.375, 0.225 | 64; 0.200, 0.165 | 66; 0.250, 0.100 | 70; 0.243, 0.100 |
| 900,000 | 47; 0.425, 0.325 | 60; 0.234, 0.200 | 45; 0.575, 0.125 | 63; 0.290, 0.243 |
| 1,300,000 | 41; 0.550, 0.325 | 58; 0.434, 0.200 | 39; 0.575, 0.250 | 62; 0.560, 0.339 |

- With hits worked out more rocks are left at every year looked at, for both
  seeds: about two in five hits do not join. The biggest world is behind for
  most of the run, but by 1,300,000 years seed 11's was level. Two seeds are too
  few to say how much slower a world grows.
- Nothing is lost from the disc: what flies off a hit too fine to follow is
  gathered into rocks, and too little to make one goes back to the biggest.
- **The worked-out runs had the two solver faults told under Near misses, and no
  near misses.** Four of seed 11's hits redone on the mended solver at 2,000
  pieces came out alike (one body; two; shattered; one body), with melt
  0.09, 0.04, 0.56 and 0.50 against 0.12, 0.05, 0.46 and 0.57.
- Runs with near misses included are under way (seeds 10 to 13).

### The film

`planet-disc-film.py` (its head says how) made the low-resolution rehearsal from
seed 11, worked out, with lines 2, 23, 81 and 97 of its `HITS` redone at 2,000
pieces and `FRAMES=220 HOURS=8`. Captions: `captions_h11.py`; `limits_h11.py` was
`LIM={23:2.6,81:1.3}` and `WIDE={2:1.2,23:1.15,81:1.7,97:1.1}`.

## `examples/planet_hit.rs`: one hit

Particles (SPH) with strength, cracks, friction, heat and melting. The head of
the file says what is derived, what is **fitted for rehearsal only** (melting,
boiling, latent heats) and what was **chosen and not decided by the owner**.

    MASS1=2.3e-7 MASS2=2.3e-7 SHAPE=1.5,1,0.7 COUNT=1600 SPEED=62 ANGLE=30 \
      HOURS=1.5 FRAMES=150 OUT=soft.bin target/fast/examples/planet_hit
    python3 docs/experiments/planet-hit-draw.py sheet.png "soft.bin|gentle|330"

**Corrected.** Up to commit 8b3b04bf the rocks began a little apart at the speed
meant for contact, so gravity made them meet too fast (some 7% for the big pair
below at 1,200 pieces). They now begin where the pair's own path had them. The
big pair was reported as scraping past, parting and falling back; at the right
speed it joins without parting.

| rocks | speed, angle | what happened |
|---|---|---|
| 49 km, lopsided | 62 m/s, 30 | joined in a two-lobed rock, nothing melted (before the correction; the start is the same after it) |
| 49 km, lopsided | 1,000 m/s, 30 | torn apart, did not return; biggest piece 0.21 of the mass at 1,600 pieces and 0.22 at 6,400 (the correction is negligible here) |
| 49 km, lopsided | 6,000 m/s, 30 | shattered; 6% melted, 1% at boiling |
| 1,889 km | 2,442 m/s, 45 | joined; 5% melted |

Detail: two rocks of 0.025 Earths at 3,000 m/s give the same outcome at 400, 800
and 1,600 pieces: one body at 20, 40 and 50 degrees, two at 65. Melt differs by
up to a fifth between 400 and 1,600, and by half at 65 degrees.

### Cooling is a stand-in

`COOL` draws heat off everywhere over some hours in place of the wait between
hits. It is not a law. With the engine's own
conductivity (`transport::conductivity`: 5.1 W/m/K solid, 1.3 melted; a lower
bound, low by a few times for a crystalline rock) a crust is 0.4 m thick after
8 hours and 2.8 km after 50,000 years, so nothing sets while a hit lasts.
Melt that has set is whole rock in the shape it had come to. The disc does not
use this: its rocks meet cold and round.

### How deep a hit's heat goes

`WEIGHT=0 DEPTH=1`, spheres, no gravity, read 6 radii over the sound speed
(8,270 m/s, bulk) after they meet. Depth is from the contact plane, in the
rock's own radius (bit spacing: in the smaller one's), by where the matter was before. Energy held to 1e-11.

| radius | km/s | speed / sound | angle | bits | motion lost | heat, of what was lost | rock 1: half | 90% | rock 2: half | 90% | rock 2's share | bit spacing |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 m | 6.0 | 0.73 | 0 | 3002 | 0.443 | 0.81 | 0.68 | 1.25 | 0.61 | 1.18 | 0.491 | 0.141 |
| 1 m | 12.0 | 1.45 | 0 | 3002 | 0.258 | 0.70 | 0.68 | 1.39 | 0.75 | 1.32 | 0.503 | 0.141 |
| 1 m | 6.0 | 0.73 | 45 | 3002 | 0.097 | 0.86 | 0.36 | 0.86 | 0.34 | 0.84 | 0.499 | 0.141 |
| 50 km | 6.0 | 0.73 | 0 | 3002 | 0.443 | 0.81 | 0.68 | 1.25 | 0.61 | 1.18 | 0.491 | 0.141 |
| 50 km | 12.0 | 1.45 | 0 | 3002 | 0.258 | 0.70 | 0.68 | 1.39 | 0.75 | 1.32 | 0.503 | 0.141 |
| 50 km | 6.0 | 0.73 | 45 | 3002 | 0.096 | 0.86 | 0.36 | 0.86 | 0.34 | 0.84 | 0.499 | 0.141 |
| 50 km | 12.0 | 1.45 | 0 | 24014 | 0.199 | 0.76 | 0.70 | 1.33 | 0.74 | 1.37 | 0.500 | 0.070 |
| 50 : 12.5 km | 6.0 | 0.73 | 0 | 24010 | 0.634 | 0.89 | 0.20 | 0.65 | 0.61 | 1.28 | 0.244 | 0.225 |

- **Size does not matter:** 1 m and 50 km agree.
- At 12 km/s, eight times the bits moves the depths by 0.05 at most, but the
  motion lost by a quarter, so take that column as rough.
- **Unequal rocks do not share by heat capacity:** the small one has 1/65 of the
  mass and takes 24% of the heat.
- No vapour, so 12 km/s is the least sure.

**Slower hits, run to their end.** Six radii over the sound speed is too soon for
them: at 0.1 km/s the two were still closing at more than 0.8 of the speed they met at. The rows that
stood here for 3 km/s and less are taken out. Head on, 1 m, read at 12 radii over
the sound speed (3 km/s), 20 (1), 60 to 80 (0.3) and 250 (0.1); `DAMP` is the artificial damping
against the solver's own; "still closing" is of the speed they met at.

| km/s | bits | damping | motion lost | heat, of what was lost | rock 1: half | 90% | rock 2: half | 90% | damping's part of the heat | still closing |
|---|---|---|---|---|---|---|---|---|---|---|
| 3 | 3002 | 1 | 0.652 | 0.95 | 0.54 | 1.11 | 0.47 | 1.18 | 0.971 | +0.0117 |
| 3 | 3002 | 0.3 | 0.441 | 0.96 | 0.54 | 1.11 | 0.47 | 1.18 | 0.808 | +0.0229 |
| 3 | 24014 | 1 | 0.531 | 0.95 | 0.49 | 1.12 | 0.52 | 1.16 | 0.904 | +0.0540 |
| 3 | 24014 | 0.3 | 0.343 | 0.97 | 0.49 | 1.12 | 0.52 | 1.16 | 0.664 | +0.0782 |
| 1 | 3002 | 1 | 0.799 | 0.99 | 0.40 | 0.96 | 0.47 | 1.04 | 0.952 | +0.1016 |
| 1 | 3002 | 0.3 | 0.632 | 0.99 | 0.40 | 1.11 | 0.47 | 1.04 | 0.851 | +0.1641 |
| 1 | 24014 | 1 | 0.692 | 0.99 | 0.42 | 0.98 | 0.45 | 1.02 | 0.925 | +0.2069 |
| 1 | 24014 | 0.3 | 0.476 | 0.99 | 0.42 | 0.98 | 0.38 | 1.02 | 0.753 | +0.2592 |
| 0.3 | 3002 | 1 | 0.824 | 1.00 | 0.40 | 0.96 | 0.33 | 0.89 | 0.966 | +0.0831 |
| 0.3 | 3002 | 0.3 | 0.802 | 1.00 | 0.40 | 0.96 | 0.47 | 1.04 | 0.937 | +0.1020 |
| 0.3 | 24014 | 1 | 0.802 | 1.00 | 0.35 | 0.91 | 0.38 | 0.95 | 0.963 | +0.1524 |
| 0.3 | 24014 | 0.3 | 0.669 | 1.00 | 0.42 | 0.98 | 0.38 | 0.95 | 0.906 | +0.2547 |
| 0.1 | 3002 | 1 | 0.830 | 0.99 | 0.26 | 0.82 | 0.19 | 0.75 | 0.980 | +0.0879 |
| 0.1 | 3002 | 0.3 | 0.859 | 1.00 | 0.26 | 0.82 | 0.33 | 0.89 | 0.960 | +0.0622 |

- **Depths hold:** half the heat lies within 0.2 to 0.5 radii and nine tenths
  within 0.75 to 1.2, whatever the damping and the bits. At 0.1 and 0.3 km/s that is
  about twice what stood here.
- **Motion lost does not:** it falls with the bits and with the damping at every
  speed where both were tried, 0.3 km/s too. Use none of that column.
- **Most of the heat is the artificial damping's**, which is no rock's own way of losing motion. Above
  the sound speed a shock sets the heat whatever does the damping; below it nothing here does. A rock
  loses it by grains rubbing, by new surface, and by crushed gaps closing; the
  last is not in the solver at all. Open.

## Near misses

A near miss is not a new rule. It goes to the same solver as a hit: every piece
pulls on every piece, so the near side of a rock is pulled harder, and what that
does is read off afterwards. `planet_hit` takes `NEAR` (closest point, in
touching distances) and `FROM` (how far back to begin); `PASSES` in the disc
writes each one down.

| rocks (Earths) | speed / escape | closest (touching = 1) | orbit's energy, of v^2/2 | heated, kJ/kg |
|---|---|---|---|---|
| 0.05 + 0.05 | 1.05 | 1.05 | 0.0930 -> 0.0264 | 112 |
| | | 1.2 | -> 0.0678 (0.0679 at 800 pieces) | 40 (37) |
| | | 1.4 | -> 0.0907 (0.0915) | 6.8 (3.9) |
| | | 1.7 | -> 0.0936 | 0.9 |
| | | 2.2, 3 | -> 0.0936 | 0.4, 0.3 |
| 0.05 + 0.05 | 1.5 | 1.05 | 0.5556 -> 0.5307 | 90 |
| | | 1.2 | -> 0.5502 | 20 |
| | | 1.4 | -> 0.5551 | 4.9 |
| | | 1.7 | -> 0.5560 | 0.7 |
| 0.2 + 0.025 | 1.05 | 1.2 | 0.0930 -> 0.0638 | 30 |
| | | 1.6 | -> 0.0908 | 3.3 |
| | | 2.2, 2.8 | -> 0.0930, 0.0932 | 1.2, 1.1 |

- The energy the orbit loses is the heat the rocks gain: 116 against 112 kJ/kg at
  1.05, 38 against 40 at 1.2. The orbit's own error is about 6e-4.
- **How near is near enough** is worked out for each pair from what crushed rock
  bears (`marks_within`): 1.98 touching distances for equal rocks, 2.64 for the
  unequal pair. Every mark seen was inside it. The form is an estimate, with a
  factor to be safe, and it rests on the 0.192 friction the owner has not decided
  for crushed rock.
- A pair found to leave no mark is not asked about again unless nearer or slower.
- Two faults came out of this and are mended: rocks weighed up to 1.5% too little,
  and a shortcut in the gravity pulled the two unequally. Both changed orbits as
  much as a tide does. **Hits worked out with
  gravity before this had both.** The heating-depth runs have none: four of them,
  repeated, came out the same to every digit.

## Known problems

- Cooling is a stand-in, and the disc forgets heat, shape and spin between hits.
- 49 km rocks crack right through while settling under their own weight, at 8,000
  pieces as at 1,200. So it is not coarseness; how the start-up shakes them is
  not ruled out.
- No vapour, no change of melting with pressure, silica only.
- **No slow tides.** Near misses are worked out (above), but a moon going round
  for years is not slowed or drawn in. That needs how fast rock creeps when
  pressed for a long time, and the engine has no law for it yet.
  The owner, 30 December: "That should be part of the logic that goes in the
  description for the node". The star's pull across a rock is left out too.
- Near misses still find each rock cold, round and not spinning, so a hot or
  melted one stretches less here than it should.
- To settle here when the disc carries rocks from hit to hit: what a merged rock
  must keep (what it was made of, where it is hot, melted and crushed) and what
  can be dropped. The engine will need the same answer.

## Near misses included (four runs, 114 minutes each)

COUNT 100, EARTHS 2.5, 0.7 to 1.0 AU, BITS 400, HITHOURS 8, on the solver before
`claude/orbits`. "Left a mark" is a near miss whose worked-out end differed
enough from two points passing to be carried on.

| Seed | Years | Rocks | Biggest (Earths) | Hits | Near misses (left a mark) | Energy |
| --- | --- | --- | --- | --- | --- | --- |
| 10 | 643,024 | 64 | 0.281 | 62 | 115 (41) | -1.2e-4 |
| 11 | 692,737 | 67 | 0.175 | 50 | 101 (39) | -1.2e-4 |
| 12 | 633,593 | 70 | 0.315 | 68 | 95 (27) | -1.2e-4 |
| 13 | about 744,000, stopped by a time limit | 55 at 740,010 | 0.306, 0.367 after its last hit | 88 | not totalled | +5.2e-5 at 600,000 |

Three near misses ended with the pair joined, all bound already by a scrape just
before. A fourth (seed 12, year 370,436) was wrong: a rock of 0.004 Earths flew
past at 8 km/s, was under the smallest rock kept, and was counted as crumbs
fallen on the other. Mended on `claude/orbits` after these runs; in all runs
before that, rocks under a fifth of a starting rock could be swallowed so.
 The film is of seed 13 (`captions_n13.py`, `limits_n13.py`),
keys `59,67,p74,82`, up to year 740,010. At 2,000 bits all four came out as in
the run, except that the break-up left four pieces, not three.
