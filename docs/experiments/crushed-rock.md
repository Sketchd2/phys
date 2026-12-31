# Crushed rock: where a slow hit's motion goes

Proposed 2026-12-31 and built the same day in `examples/planet_hit.rs`; the results
are at the end. Before it, in that solver 66 to 98% of the heat of a hit of 3 km/s or less was made by its
artificial damping, and the motion lost
fell as that is made less and the bits finer (`planet-disc.md`).

## 1. Pores

Broken rock already opens freely: it cannot be pulled, so it parts. It also closes
freely, which is wrong: grains that have come apart do not fall back into place, and
to press the holes out they must flow. `D` is how much of the space is rock, `Y` the grains' own
yield stress (`Material::yield_stress`, less by heat as it is now). Closing asks the
smaller of two pressures:

| | pressure | where from |
|---|---|---|
| grains that touch | 3 Y D² (D − D₀)/(1 − D₀) | each contact flattens at the hardness, 3 Y, which `friction` already uses; contacts grow with D |
| holes left between them | ⅔ Y ln(1/(1 − D)) | a hollow ball that yields through (Hill) |

They cross at D = 0.85 by themselves. Below D₀, balls thrown together and not
touching all round, nothing resists. Opening again gives nothing back, so all of
the work is heat. Y is 8.4 × 10⁸ Pa for silica here, so closing costs, a kilogram:

| opened to D | J/kg | a head-on hit of two alike with as much, km/s |
|---|---|---|
| 0.99 | 9 × 10³ | 0.3 |
| 0.95 | 4 × 10⁴ | 0.6 |
| 0.90 | 7 × 10⁴ | 0.8 |
| 0.64 | 1.6 × 10⁵ | 1.1 |

So it decides just the speeds that are not settled. Melt has no Y and closes freely.

*Not derived:* D₀ = 0.64 is how balls pack at random, a fact of geometry, but
measured and not worked out here; and broken grains are not balls. The first
row's form (Helle, Easterling and Ashby 1985) is as two of us remember it: **a
search found the paper and not its equations, so it is not checked.**

## 2. Rubbing

As it is: friction times the pressure, 0.192, up to Y. Not touched. That grains must
climb over each other to slide, and so open under pressure too, is left out:
I know no derivation of how much.

## 3. Damping only in a shock

What says so is the bits themselves. Each has the gradient of the flow about it. From
the difference in speed of two bits, take what their two gradients say it should be; what is
left is a **jump**, which the flow between them does not explain. The damping acts on the
jump alone. In a wave that the bits resolve the jump is nought and falls with their
spacing; in a shock, thinner than any spacing, it is the whole difference. No
threshold, no number.

Its size comes from the rock: a shock's pressure is ρ c Δv + ρ S Δv², with S = (n + 1)/4
from how the rock stiffens (n, `Condensed::stiffening`), in place of the 1 and 2 chosen now.

## What would show it wrong

1. Rock that bears anything (`WHOLE=1`) at 0.1 km/s must bounce, and lose only
   what is left ringing in it. Today: not measured to the end.
2. The damping's part of the heat at 1 km/s and less must fall as the bits get finer.
3. The motion lost must come to rest with the bits: 3,002, 8,000 and 24,014.
4. Above the speed of sound (12 km/s) heat and depth must stay as they are, within what
   the bits already move them.
5. Energy held to 1e-10, as now.

## What came of it

Head on, 1 m rocks, no gravity, `JUMP=2`. Motion lost, and in brackets the damping's part of
the heat; "before" is the old damping at its full strength.

| km/s | before, 3,002 | before, 24,014 | now, 3,002 | 8,000 | 24,014 | where a line through these comes to |
|---|---|---|---|---|---|---|
| 0.3 | 0.82 | 0.80 | 0.52 (0.80) | 0.44 (0.73) | 0.37 (0.64) | 0.2 |
| 1 | 0.80 | 0.69 | 0.41 (0.68) | 0.35 (0.59) | 0.31 (0.49) | 0.2 |
| 3 | 0.65 | 0.53 | 0.33 (0.67) | 0.29 (0.56) | 0.25 (0.45) | 0.2 |
| 12 | 0.26 | 0.20 | 0.12 | 0.12 | 0.11 | 0.08 |

(3,002 at 12 km/s is from a run with the same time and laws made beside these.)

1. **Rock that bears anything bounces:** at 0.3 km/s it comes away at 0.90, 0.93 and
   0.97 of the speed it met at with 1,000, 3,000 and 8,000 bits. Held. At 0.1 not run.
2. **The damping's part falls with the bits.** Held.
3. **The motion lost comes to rest: not yet.** It falls in a straight line with the bits'
   spacing, to about 0.2 at 0.3 to 3 km/s, 4 times less than the old figures. That is a
   line drawn on, not a run.
4. **12 km/s stays as it was: no.** It loses half as much. The old figure was itself
   falling (0.26, 0.23, 0.20) and the new hardly moves, so I take the new
   for the better; no shock worked out by hand has been held against it.
5. Energy: 1e-12 or better without gravity.

Rock that never breaks is the same as before to every printed digit, with the damping
as it was.

**Pores hardly matter in one hit:** with and without them the motion lost is the same to
0.01. The rock is crushed as it flies apart, and little of it is pressed shut
again; `D0` at 0.55 and 0.70 gives the same three digits. They are for what comes after: a heap that
is hit again, or that lies under its own weight. Neither is tried.

Depths: half the heat within 0.3 to 0.45 radii at 3 km/s and less, nine tenths within 0.8 to
1.05: a little less than in `planet-disc.md`'s table, which is of the old laws.

The rehearsal discs run on the old laws, so their slow hits lose too much motion and merge too
readily. How much that changes a planet is not known.

## Corrected the same day: the damping above fails a shock worked out by hand

The table above was made with a damping that **cut too much**, and its point 4 is wrong. Two
flat slabs face to face (`SLABS=16`) must each gain half the square of the speed they lose,
whatever the bits. Read in the middle, 16 bits thick, before the edges are heard of; "gained"
and "heat" are over what the hand gives, "left moving" is speed left where there should be none:

| km/s | damping | gained | heat | left moving |
|---|---|---|---|---|
| 12 | old | 1.01 | 1.12 | 0.054 |
| 12 | as in the table above | 0.81 | 0.73 | 0.132 |
| 12 | mended | 0.96 | 1.02 | 0.054 |
| 3 | old | 1.10 | 2.0 | 0.044 |
| 3 | mended | 0.99 | 1.33 | 0.057 |
| 1 | old | 1.15 | 5.1 | 0.037 |
| 1 | as in the table above | 1.01 | 2.0 | 0.101 |
| 1 | mended | 1.04 | 2.8 | 0.061 |

The hand's *heat* leaves out what the rock's own yielding makes, so at 1 and 3 km/s more than
1 is to be expected, how much is not worked out; what is *gained* has no such excuse.
**Mended:** twice the sound's part (`LIN=2`), and no trust in the flow between bits pressed closer
than they lie at rest (`CLOSE=1`). Two numbers chosen, and judged by this table alone.

Motion lost, head on, with it (damping's part of the heat in brackets):

| km/s | 3,002 | 8,000 |
|---|---|---|
| 1 | 0.57 (0.84) | 0.49 (0.78) |
| 3 | 0.43 (0.84) | 0.37 (0.75) |
| 12 | 0.17 | 0.14 |

So it lies between the old law and the table above, still falls with the bits, and a line drawn
on comes to 0.2 to 0.3 at 1 and 3 km/s and 0.09 at 12. Unbroken rock at 0.3 km/s comes away at 0.89 of its
speed (3,000 bits). **Motion lost is not settled**, and 24,000 bits have not been run with this.
