# The gas of a young star's disc: what can be derived, what others fit, what it costs

*For item 20 of `PLAY.md`, 31 December 2026. **Built so far** (`src/disc.rs`, `tests/disc.rs`, `tests/disc_world.rs`): rings as nodes beside the star,
their thickness, headwind and slow-grain drag, grains drifting with the gas taking their turning, their weight on what goes round, saving, and what the viewer is sent.
Built since: what warms it (`disc::warm`), and drag on rocks. and grains settling (`disc::settle`). Not built: what stirs the gas, sectors, grains sticking. Numbers marked (r) are reckoned by
`docs/experiments/disc-gas.py`, not simulated: a sun's mass and light, 0.07 suns of gas spread as 1/r out to 60 AU.*

## Two things to know first

**1. Nothing we have stirs the gas where the worlds form.** Gas moves inward only if something carries its turning away.
Without a magnetic field the known means are the gas's own weight, a slow overturning fed by the disc being warmer inside than out, and
the wakes of worlds.

- *Its own weight* works while the disc is very heavy: a measure Q has to be under about 1.5. Here it is 39 at 1 AU and 3.4 at 30 (r). So only at the
  very start, and far out.
- *The overturning* needs gas that sheds its heat in under a few hundredths of the time it takes to turn through one radian. At 1 AU it takes 12 such times with millimetre
  dust and thousands with fine dust; at 30 AU, 0.09 to 0.5 against 0.065 (r). So it is off near the star and comes near to starting far out. The paper that found the rule
  ([Lin and Youdin 2015](https://arxiv.org/abs/1505.02163)) says the same: best from 5 to 50 AU, put out in the thick inner disc.
- *Rubbing of the molecules themselves* is a hundred million times too weak (r).

Real discs lose their gas in some millions of years. To do that in three million, the stirring would have to be 1e-4 at 1 AU and 2e-3 at 30, on
the scale others call alpha (r). Most who work on it now think a magnetic field does it, by a wind that lifts gas off the disc
and takes its turning along ([a review](https://arxiv.org/abs/2203.09821)). The engine has no moving magnetic gas.

**2. The star's own surface does not clear it either.** What strips a disc is light hard enough to break hydrogen apart. A 5,800 K surface gives 3e36 such
photons a second, which takes off 8e-13 suns a year: a hundred billion years for this disc (r). Gas falling on to the star makes spots of about 12,000 K, which gives
1e-10 a year, and that fades as the gas does. The rest comes in nature from the star's hot outer air, which its magnetism heats.

**So without magnetism the gas stays far too long.** Worlds that stand in gas for a hundred million years drift into the star, or gather it and become giants. That is the
owner's decision, below.

## The laws, one by one

| law | derived how | what others fit | in place of the fit |
|---|---|---|---|
| warmth | the star's light on the slope of the disc, and what it gives off again | dust's opacity tables | dust's shadow for grains larger than the light's wave; below that the optics law. Until then `min(1, 2 pi a / wave)`, **labelled a stand-in** |
| thickness | its weight against its warmth, closed form | nothing | |
| drift and spreading | turning is kept: a ring gives its neighbour what a stress carries | **alpha** | the stress is *measured* in a small piece of the gas, solved (below) |
| wind and its end | light that breaks hydrogen, and gas leaving faster than it is held | a rate and a lifetime | same, and the owner's decision |
| what is solid where | sublimation curves (E11) | condensation tables | |
| grains sticking | the pull between two surfaces against the speed they meet at | a speed at which they break, 1 or 10 m/s | the surface pull from the substance's own cohesion (`chem`) |
| grains drifting in | drag, closed form | nothing | |
| clumping into rocks | a small piece with its grains, solved | a threshold ([0.4 % of dust at best](https://arxiv.org/abs/2105.06042), many times that for small grains) and a size | same solve; the first sizes come from it |
| drag on rocks | kinetic theory where the gas is thin; the solved flow where it is thick | a drag number of 0.44 | said to be measured, until a flow past a ball is solved |
| wakes that move worlds | the gas's own linear equations, solved for a ring's slope and thickness | a formula fitted to runs | the solve, stored |
| gas on a core | layers holding each other up, cooling through their own opacity | opacity tables | the optics law |

"Solved, and stored" is what the engine does elsewhere: the full equations once for each set of conditions, and a table of the answers.

## The stress, measured and not stated

A piece of the disc a few thicknesses across, cut through its height, is given its real slope of warmth and its real time to cool, and left alone. If it
stirs, the stress is read off; if not, it is nought. No one says which way of stirring there is.

- **A new solver.** The engine's gas is particles (`solvers/hydro.rs`), whose own false friction is about a hundredth to a tenth on alpha's scale: a
  hundred times what is looked for. It wants gas on a grid. Magnetism would go into the same solver as more terms.
- **Cost, estimated:** 25,000 cells, 100,000 steps, about a quarter of an hour on one processor for each set of conditions; 75 sets is most of a day on one, a night on four.
  Some ways of stirring exist only in all three directions: sixty times that each, so a few only, as a check. That is work for the graphics card.
- **Held against:** a sound wave, a shock tube, a layer that must stay still and does, and the published onset of the overturning.

## Rings, sectors and rocks

As the plan has it: the solar system is a node; the star, each world and each large rock are nodes in it; the disc's parts are sectors of rings.

```rust
/// Where a node lies when it is a piece of a disc. Goes round with its ring.
pub struct Sector {
    pub inner: f64, pub outer: f64,   // m from the middle
    pub from: f64, pub span: f64,     // radians; span = 2 pi for a ring not cut
}

/// What a sector holds that is too small or too many to follow.
pub struct DiscGas {
    pub gas: f64,                     // kg/m^2 seen from above; warmth and makings are the node's own Matter and mixture
    pub inward: f64, pub around: f64, // m/s, against a round orbit
    pub thickness: f64,               // m, derived and kept
    pub stress: f64,                  // measured, from the store; Pa m
    pub grains: Vec<Grains>,
}

/// Grains of one size: twenty or so sizes, each twice or thrice the last.
pub struct Grains {
    pub size: f64,                    // m
    pub mass: f64,                    // kg/m^2 seen from above
    pub settled: f64,                 // m, how thick a layer they lie in
    pub inward: f64, pub around: f64,
    pub mixture: Mixture,             // what they are made of
}
```

**For a viewer:** gas is a smooth layer, `gas` thick to look through and `thickness` high, falling off as `exp(-z^2 / 2 h^2)`; what is *seen* is mostly the grains.

- **Uncut, it is cheap.** Forty-five rings from 0.3 to 30 AU cost nothing beside the rocks. They exchange gas and turning over their edges, what one loses the other gains, so mass
  and turning are kept to rounding.
- **All cut is about 3,000 sectors** of a tenth of the distance. The time step, with the known sliding taken out, is about half a turn at each ring: estimated 30 years a second, a
  few times faster than a thousand rocks go now (10).
- **But sectors that size cannot show a world's wake.** The gas is 0.02 to 0.06 of its distance thick, and a wake is finer still. So the wake's pull is the linear solve's, and cutting finer
  is for a world heavy enough to clear its ring.
- **Sliding edges:** a sector's edge meets a changing neighbour. Each gives over its share by the length of edge they share at that moment, so nothing is lost.
- **When to cut:** when one part of the ring differs from the rest by more than the ring differs from its neighbours. Whole again when it does not. Both are measured; between them a margin, so that it does not go to and fro.

## What could wait, and be said to be left out

The three-directional ways of stirring; a disc that is tilted or oval; light scattered by dust; stars passing by; gas still falling on to the disc.

## One warning about the start

With the star's light alone, 1 AU is at **138 K** (r), and ice is solid there. Real rock of the Earth's kind is held to have formed from a disc once much hotter, from its own rubbing while gas poured through it. If the start is
a quiet disc, worlds at 1 AU will be made half of ice. So the start has to be early, heavy and hot, and what heats it is again the stirring.

## For the owner to decide

**Decided, 31 December 2026: A.** ("Yes to the magnetism.") With it, 0.44 for the drag on large rocks and a grain's own shadow for the light, both until they are replaced, and neither in the final planet when it is published (`PLAY.md` item 20).

**What moves the gas?**

- **A. Derive the magnetism too** *(what I would do, after the plain gas works)*. The field that threads the disc is stated at the start as the gas's mass is, and everything after follows. It is the largest single piece of work in
  item 20: it wants the field in the grid solver, how many charges the gas has (heat near the star, which can be derived; rays from space farther out, a stated thing like the star's own light), and the wind.
- **B. No magnetism.** Sooner, and nothing stated. The gas probably stays far too long and the system would likely be giants and lost worlds; we would find out.
- **C. State one number for the stirring,** as everybody else does. Against the axioms; listed so that it is seen to have been looked at.

**Shadows, settled 31 December 2026 as far as we can reach.** Reckoned with light going only up and down, a disc falls into humps that shade what is behind them and walk inward for good. With light going every way it
does not: `docs/experiments/gaslit`. Tried with the gas flowing over 1 to 4 AU, and with it only rising and sinking over 1 to 12. `disc::warm` therefore cuts the rings into cells by height and lets light go every way. It holds for grains of a
micrometre at a hundredth of the gas, mixed through it, and a star as bright as the Sun; settled or larger grains have not been tried.

**Where warmth alone can stir it, reckoned 31 December 2026** (`docs/experiments/disc-stirs-where.py`, a published rule that our own runs in `docs/experiments/gasstir` agree with as to where stirring starts). A ripple stirs only if it loses its heat in a small
part of a turn. In the middle plane, with micrometre grains, the longest that does is 0.003 of the gas's thickness at 1 AU, 0.1 at 10 and 0.5 at 30: **where rock planets form the layer as a whole cannot stir itself.** Three thicknesses up it can
from about 3 AU out. Grains all of a millimetre or more are too few to let the heat go, and it stirs nowhere. How hard it stirs, which our runs have not settled, therefore matters only far out and high up; near the star it is for the magnetism.
And what size the grains are decides it as much as anything: grains that stick are wanted before a stress table is.

**Where a field can grip it, reckoned the same day** (`docs/experiments/disc-field-grips-where.py`). A field stirs gas only where enough of it is charged. With all the potassium in the gas, the usual rays from space and grains as they
are, the middle at 1 AU falls short of the least that is held to be needed by 100,000 times with micrometre grains and by 150 with centimetre ones. Heat would do it only above 1,000 K, and it is at 138. The middle is gripped from about 5 to 10 AU
outward; at 1 AU at most a skin some four thicknesses up. **So where rock planets form the middle of the gas is still, by warmth and by field both**, while the star alone warms it. The approved field is still wanted: for the outer disc, for the skin, and for the wind
off it, which may be what brings the inner gas in. But a slice in the grid solver would show nothing at 1 AU, and all round the star alike a field there cannot keep itself up, so its strength needs all three directions.

What follows for the order: in still gas grains sink to the middle and stick, and their size decides both reckonings. **Grains settling and sticking come first, then the field.**

**Grains settling, built 31 December 2026** (`disc::settle`). Each size has a thickness of its own, kept as a share of the gas's. It sinks as grains followed one at a time do (to 0.1 % in `tests/disc.rs`): a micrometre grain at 1 AU takes 660,000 years to come
down to a quarter, a millimetre one a thousandth of that. In still gas nothing would hold a layer but molecules' knocks, two kilometres thick. Before that its own slide against the headwind turns it over (Richardson's number at a quarter, a theorem and not a
fit; taken as if the layer did not go round, which is not shown to be harmless): it stays about 0.014 of the gas's thickness at 1 AU, with about as much dust in it as gas. The light, the drift and the saves all go by it. Not counted: other ways a layer
of grains stirs itself (the streaming one, for centimetre grains and up), which want a small piece solved.

**Grains sticking, begun 1 January 2027; not in a world yet** (`disc::grow`, `solvers::sticking`, `solvers::specks`). Two clumps of 128 micrometre specks each, held only by what their faces pull, stay whole to 2-4 m/s, keep about half at 6 and are in pieces at 8
(`examples/clump_hit`), and letting a face roll ten times as far before it lets go changes that little. In one ring at 1 AU specks that all stick below 4 m/s take some 500 years to reach decimetres (`examples/disc_grow`), and about as much dust as gas then lies in the middle.
**Not to be quoted beyond that:** what breaks is not made into smaller grains yet, so they grow on to the largest size there is room for; grains of one size are taken to meet at no speed but their warmth's; each size lies as a bell in height, where meeting
really empties the middle first (to be held against a column cut by height); and grains that size fall toward the star at some 11 m/s, which one ring does not show.

**What runs on the PC for this from 1 January 2027, and how to read it:** `docs/experiments/young`.

**An order that waits for no decision:** rings with warmth, thickness and drag; grains that drift; the grid solver, plain; the stress table; then the decision, with our own measurement of how little stirs.
