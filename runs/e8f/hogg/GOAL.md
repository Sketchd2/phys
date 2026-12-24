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

## Questions the goal raises, for the owner

Not decided here; each is the owner's.

1. **Where a substance is neither liquid nor gas.** At 1 K nearly everything is solid. Is the liquid followed down as a
   supercooled one as far as it can be, or does the store say "solid" and stop?
2. **Where molecules come apart.** Water is largely broken up well before 5000 K at ordinary pressure, so what is there
   is a mixture of its fragments. Does the store then hold that mixture's properties (the engine's reaction equilibrium
   with each fragment's own gas), or stop at the molecule's limit?
3. **Negative pressure.** Only a liquid can be under it, and only until it cavitates. Is a stretched liquid wanted
   where it is metastable?
