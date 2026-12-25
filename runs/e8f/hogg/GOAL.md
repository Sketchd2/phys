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

## Still open

- **Negative pressure.** Only a liquid can be under it, and only until it cavitates. Is a stretched liquid wanted
  where it is metastable? (Asked 2026-12-24, not answered.)
- The steps in temperature and pressure.
- N: not 8 (its pressure is thousands of bar off), and 27 agrees with 64, on the stand-in's liquid at 300 K
  (`faster.md`, 5). To be asked again hot and of the real electrons. A 27-water solve is an estimated hour and a quarter
  on the cloud machine (`forces-time.md`).
