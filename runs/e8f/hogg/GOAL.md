# The end goal, in the owner's words (2026-12-24)

**Not to be compressed out of any summary or handoff (the owner's instruction). Also in `CLAUDE.md`.**

> The end goal is using the N molecules, periodically tiled, where N is the number of molecules determined to tile
> appropriately, running a simulation to determine the properties of that solution, under liquid and gaseous states of
> matter, from temperatures of 1 kelvin to 5000 kelvin (appropriate steps tbd) and pressures of -20 bar to 1000 bar
> (steps tbd). These properties are then stored for the main simulation to on to use as shortcuts, instead of running
> molecular/nuclear dynamics for all materials.
>
> The properties just need to work across that range, we don't have to simulate the entire range if it is not necessary.

Said before it, and still standing:
- "The end goal of this part of the simulation is to determine the coefficients of heat capacity, boiling point, etc
  that can be determined from the intermolecular forces."
- "Let's keep the hydrogen p, as we are making a general solution, not just one for water."

Left open by the owner: the steps in temperature, the steps in pressure, and N (to be determined, not assumed).

## Decided by the owner, 2026-12-24

> And for the hot end, we will eventually need this to work with mixtures of materials (eg. carbon dioxide dissolved in
> water) so getting it generalised now for multiple components is good.
>
> For the solids, we only need to determine when it becomes a solid, for the heat of fusion, and the temp/pressure of
> freezing. After it is a solid, other calculations for material strength would take over.

What follows from that:
- **The stored thing is a function of composition as well as of temperature and density**, from the start. A pure
  substance is one composition. Where molecules come apart, what is there is a mixture like any other.
- **The solid is wanted for its edge only:** the freezing curve in temperature and pressure and the heat of fusion.
  Both need the solid's free energy *at* that edge, so its energy and structure there; nothing colder. The cold end of
  the range is then "solid" wherever the freezing curve says so.

## The target, set by the owner, 2026-12-25

> Whatever to get these results, following the axioms, with a target of under 8 hours for water on my pc (GPU allowed).
> If we reach that goal, we can go ahead with the other 50+ molecules that are in this project.

> That 8 hour limit is the target for the goal in GOAL.md btw

What follows from that:
- **The 8 hours cover the whole of the goal above for water:** every electron solve, the learning, the simulation at
  every temperature and pressure, the corrections, and the stored liquid, gas and freezing properties, on the owner's PC
  with its RTX 2060. Not one box or one temperature.
- **Nothing chosen by hand for water to get there.** The same run has to serve the next substance.
- **The other 50+ molecules in the project wait** until water meets it.
- Working out *how* may take longer than 8 hours: the first 100 boxes of 8 waters are some 30 hours on the PC, and are
  there to show how few are needed. The finished method is what is held to the 8.
- Dispersion for these is vdW-DF2 (the owner's go-ahead, the same day).

## The accuracy, set by the owner, 2026-12-29

> Ideally we get within 1 degree of the boiling/freezing points across the range of pressures described in the goals. But
> that is a trade off with simulation time, which we are also hoping to minimise, especially for the more complex molecules.

What stands between the method and that, for water, as measured so far (`cheaper.md`):
- **The learning, the runs and the corrections: about 1.2 K** on the boiling point at 1 atm, 1.7 to 2.4 K at 10 bar. More time buys this down.
- **The electrons' functional, vdW-DF2: 19 K** (392 K for 373.1). No time spent on boxes or runs touches it: it wants another functional, or a
  last correction by something better than one.
  The owner, the same day: "queue the other functionals behind ammonia to get to that 1 degree of 'correct' threshold." They are asked of one set of solves (`cheaper.md`, "The other functionals"). Which
  one is taken is the owner's to say from the numbers, and it is to be right for more than water: ammonia is the second judge.
- **Freezing has begun** with ordinary ice, its hydrogens in no order (the owner's choice, 29 December; `cheaper.md`, "Ice"). A degree of freezing is 0.005 kcal/mol, eight times finer than the liquid's free energy is known.
- **Boiling is read at any pressure now** (`src/learned/boiling.rs`): 5 to 6% too hot from 1 to 200 bar, the functional's error all along; close under the critical point the small boxes are not to be trusted.

## Still open

- **Negative pressure.** Only a liquid can be under it, and only until it cavitates. Is a stretched liquid wanted
  where it is metastable? (Asked 2026-12-24, not answered.)
- The steps in temperature and pressure.
- N: not 8 (its pressure is thousands of bar off), and 27 agrees with 64, on the stand-in's liquid at 300 K
  (`faster.md`, 5). To be asked again hot and of the real electrons. A 27-water solve is an estimated hour and a quarter
  on the cloud machine (`forces-time.md`).
