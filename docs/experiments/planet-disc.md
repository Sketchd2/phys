# Experiment: a disc of rocks round a star, and what a hit does

Rehearsal code, kept for reference. Two standalone examples; no engine source
is changed for them. They are not connected to each other yet.

## `examples/planet_disc.rs`: the disc

Rocks at their real sizes. Big steps along exact orbits, small ones for rocks
that are close (Chambers 1999). **Every meeting is still taken as a merger.**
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

## `examples/planet_hit.rs`: one hit

Particles (SPH) with strength, cracks, friction, heat and melting. The head of
the file says what is derived, what is **fitted for rehearsal only** (melting,
boiling, latent heats) and what was **chosen and not decided by the owner**.

    MASS1=2.3e-7 MASS2=2.3e-7 SHAPE=1.5,1,0.7 COUNT=1600 SPEED=62 ANGLE=30 \
      HOURS=1.5 FRAMES=150 OUT=soft.bin target/fast/examples/planet_hit
    python3 docs/experiments/planet-hit-draw.py sheet.png "soft.bin|gentle|330"

| rocks | speed, angle | what happened |
|---|---|---|
| 49 km, lopsided | 62 m/s, 30 | joined in a two-lobed rock, nothing melted |
| 49 km, lopsided | 1,000 m/s, 30 | torn apart, did not return; biggest piece 0.21 of the mass |
| 49 km, lopsided | 6,000 m/s, 30 | shattered; 6% melted, 1% at boiling |
| 1,889 km | 2,442 m/s, 45 | scraped past, separated, fell back, joined by 6.4 h |

Checks: a rock left alone stays at 300 K and keeps its shape; energy held to
1e-4 or better in the small hits, up to 6e-3 in the large one (1,200 pieces).

## Known problems

- No cooling, so melt never sets again.
- Coarse: 1,200 to 1,600 pieces. How results change with more is not measured.
- 49 km rocks crack right through while settling under their own weight. Not
  known whether that is real or comes of the coarseness.
- No vapour, no change of melting with pressure, silica only.
