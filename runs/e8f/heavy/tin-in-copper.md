# How tin strengthens copper: a draft, for December and the owner

31 December 2026. **Nothing here is built.** It is the law proposed for step 6 of `plan.md`, sent before building (December has read it; its four remarks are in; the owner has answered its two questions, at the end) because `PHYSICS.md` is the owner's. It covers tin dissolved in a grain. Seams, and the crystals copper and tin make together, are step 6's
other boxes. What is said of published work is from memory and not checked.

## What happens

Copper gives way when a *dislocation*, a line where one half of a crystal has slid a step `b` over the other, moves. Round the line the crystal is squeezed on one side and stretched on the other. A tin atom is too big for copper's place, so it pulls towards the stretched side and is pushed from the squeezed. With tin scattered at random some
stretches of the line's way have by chance more of it on the good side than others. The line bends to lie in those, and has to be pulled out: that pull is the added strength. No tin atom holds the line alone.

## The law, in four steps

1. **One atom and the line.** A straight edge line's pressure in an elastic crystal, at height `y` over the slip plane and `x` along it:
   `p = -G b (1 + n) / (3 pi (1 - n)) * y / (x^2 + y^2)`, `G` the shear stiffness, `n` Poisson's ratio. A tin atom that adds a volume `V` to the crystal there has energy `U = p V`. The line is not a point: it is spread along the plane, and `p` is summed over that spread.
2. **Many at random.** Let a length `z` of the line move by `w`. By chance alone the energy changes by about `sqrt(c z / s) D(w)`, where `D(w)^2` is the sum over the places in the crystal of `(U(x - w, y) - U(x, y))^2`, `c` the share of tin and `s` the places' step along the line.
3. **Bending costs.** A line has an energy a length, `T`; to bend by `w` over `z` costs `T w^2 / (2 z)`. The line takes the `z` and the `w` that make the whole lowest. That gives how deep it lies, `E`, and the pull that frees it with no help of heat, `t0`. In copper
   the line is two part lines with a fault between them, and `D(w)` then has two hollows, one near a part's own spread and one near the parts' distance: **every `w` is looked at for the lowest**, and not the first hollow taken.
4. **Heat helps.** `t = t0 (1 - (k T ln(r0 / r) / E)^(2/3))` for a rate of straining `r`; the power is that of any smooth hollow near its edge.

From steps 1 to 3 alone, `t0` goes as `G^(4/3)`-like in the stiffnesses and as `(c V^2 / b^6)^(2/3)`, and `E` as `(c V^2 / b^6)^(1/3)`. So twice the tin gives 1.6 times the strength added.

## Where each number comes from

| number | from | fitted? |
|---|---|---|
| `b` | copper's crystal, found | no |
| `G`, `n` with `c` tin | the crystal strained six ways, on the law, checked on the electrons | no |
| `V` | how the crystal's room changes with tin's share | no |
| the line's spread | **the slip box** (one half slid over the other): the push at each slip against the stiffness, solved for the shape (Peierls and Nabarro) | no |
| `T` | the elastic energy of a bent line, which holds the logarithm of `z` over the spread; solved together with `z` | no |
| the places' sum `D(w)` | summed over the crystal, not taken from a table | no |
| `r0` | how often a length `z` tries, by the crystal's own waves, times how much line there is | one line across a grain, the least there can be (question 2) |
| from one plane to a solid of many grains | the mean over grains turned at random, copper's twelve ways of slipping | no |

A published law of this same shape carries numbers of its own (a line's energy of about `0.12 G b^2`, taken from runs of fitted atoms, and `r0` of about 10^4 a second, by habit). **Those are what is not to be copied**: they are where this draft puts a sum or a box of ours instead.

## How it is checked, before it is believed

- The sum in step 2 on made-up numbers against a line moved through scattered atoms directly.
- **On the law itself:** a box of some thousands of copper and tin atoms with a line in it, pulled until it moves. It uses none of steps 1 to 4, and so is the real test. At a few kelvin the pull should be `t0` and not less. Several draws of tin, and two lengths of line at the least: a short line cannot bend and comes out too strong.
- **What the box and the sum differ by is reported**, and never taken up into a factor.
- Measured bronze only in the report, last, and it changes nothing.

## Where it does not hold

- Tin so plentiful that its atoms sit in one another's reach, or not at random. The changing of places in step 5 says when.
- Where tin gathers at the line itself, given time and warmth: then strength depends on how long the metal lay. Left out, and it should be said by the rule.
- A tin atom is also softer or stiffer than the copper it replaces, which pulls on the line in second order on whichever side it lies. Step 1 leaves that out; the box above has it in, and says how much it is.
- Screw lines, which squeeze nothing in this first order. In copper a line splits in two, each part an edge, so they are held too, but less. The slip box says how far apart the parts lie.

## Two questions, answered by the owner (31 December, through December)

1. **What it is added to.** `Material::yield_stress` gives a metal `G / 100` for its lattice, a share said there to be the same for every metal, and a term for the grains. Pure copper's own lattice resistance comes out of the slip box and would be far less than `G / 100`, for soft copper is soft. **Answer:** *"Yes the strength should be axiom derived, whereas that 1/100th is an approximation that needs to be overridden."* So the slip box's own number takes the place of
   `G / 100`, and that is the rule for every metal, not a thing for two: copper and bronze first, each other metal when its box is solved. Until then `G / 100` stands for it, as an approximation still to be replaced.
2. **How much line there is.** Strength grows with the lines a metal already holds: that is why hammered bronze is harder than cast. The engine keeps no such number. It enters here only inside a logarithm, but in work hardening it is the whole matter. **Answer:** *"Add those hammered slip lines over with the blacksmithing, it shouldn't matter much until then."* So this law takes one line across a grain, said to be a floor, and
   counting the lines is `PLAY.md`'s Phase 12.
