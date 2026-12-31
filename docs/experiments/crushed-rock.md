# Crushed rock: where a slow hit's motion goes

A proposal of 2026-12-31, not built. In `examples/planet_hit.rs` 66 to 98% of the heat
of a hit of 3 km/s or less is made by the solver's artificial damping, and the motion lost
falls as that is made less and the bits finer (`planet-disc.md`).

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
row's form (Helle, Easterling and Ashby) is from memory and is to be checked
against its source before it is built.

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
