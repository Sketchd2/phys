# One bead or more, with real electrons

The check `../../beads.md` ends on. Sixteen snapshots (`r00` to `r15`) of a hydrogen-bonded pair of waters whose nuclei
are rings of 32 beads, from the stand-in's quantum liquid at 300 K (`../rings.py`), in the 11.75 bohr box. Of each: the
32 beads (`q32`), and the same ring contracted to 5, 3 and 1 (`q05`, `q03`, `q01`): 41 solves, energies only.
`alone.txt` is each molecule of each by itself.

What is asked: the mean over the 32 of (pair less the two alone), against the same mean over the contracted beads. The
stand-in gives +0.005, +0.010 and +0.008 kcal/mol a pair for 1, 3 and 5, scattering by 0.05, 0.04 and 0.02.

    ENERGY=1 target/release/examples/surface_box runs/e8f/hogg/beads/real/rings.txt runs/e8f/hogg/beads/real/results r00 r01

Finished ones are skipped, so the same command carries on after a stop. The PC works from `r00` up on the branch
`claude/beads-pc`; the lone molecules (`alone/`) are solved in the cloud.
