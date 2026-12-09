# What leaving the diffuse functions out of water's basis costs (2026-12-09)

Measurement only, at the owner's request of 2026-12-06: which basis the liquid uses is the owner's decision.
`examples/basis_cut.rs` cuts the engine's water basis (`Molecule::problem`, PBE) at an exponent `a`: every
primitive below `a` is dropped from every shell, what is left of each contraction is renormalised
(`Shell::contracted`), and a shell left empty is dropped. The auxiliary set stays the uncut one, so only
the orbital basis changes. Each system is solved by the dense solver (`scf::solve`) from the core
Hamiltonian. Binding is raw and counterpoise-corrected (each water again in the dimer's whole basis, the
partner's nuclei ghosts). Raw lines in `basis-cut/`.

Two dimers: the S22 water dimer (hydrogen-bonded; CCSD(T) reference -5.0203 kcal/mol, the geometry in
`tests/zz_mp2.rs`), and the nearest pair in the liquid snapshot (`runs/e8d/ewald/core_B7/bulk-water-298.snap`,
cluster 0), which binds weakly.

## S22 water dimer

| cut | functions per water | smallest overlap eigenvalue (dimer) | dense solver kept | E(water A) | change | binding, CP (kcal/mol) | raw | dipole A (D) |
|---|---|---|---|---|---|---|---|---|
| none | 214 | 2.84e-9 | 424 of 428 | -76.3877297421 | 0 | -4.9364 | -4.9512 | 1.7990 |
| 0.02 | 202 | 2.81e-9 | 400 of 404 | -76.3877295167 | +2.3e-7 | -4.9364 | -4.9512 | 1.7990 |
| 0.05 | 165 | 4.26e-9 | 326 of 330 | -76.3877258145 | +3.9e-6 | -4.9361 | -4.9521 | 1.7992 |
| 0.1 | 137 | 5.65e-8 | 274 of 274 | -76.3876381985 | +9.2e-5 | -4.9269 | -4.9850 | 1.7972 |

## Snapshot pair

| cut | E(water A) | change | binding, CP (kcal/mol) | raw | dipole (D) |
|---|---|---|---|---|---|
| none | -76.3877865294 | 0 | -1.1370 | -1.1423 | 1.8087 |
| 0.02 | -76.3877863629 | +1.7e-7 | -1.1370 | -1.1423 | 1.8087 |
| 0.05 | -76.3877833182 | +3.2e-6 | -1.1370 | -1.1430 | 1.8089 |
| 0.1 | -76.3876945828 | +9.2e-5 | -1.1376 | -1.1784 | 1.8070 |

## What it shows

- **The diffuse functions buy almost nothing these properties can see.** Cut at 0.05 (165 functions
  per water instead of 214): each water's energy rises 4e-6 hartree, the counterpoise-corrected binding
  moves 0.0003 kcal/mol, the dipole 0.0002 D. Cut at 0.1 (137): 9e-5 hartree, 0.010 kcal/mol (0.2% of
  the hydrogen bond), 0.002 D (0.1%). The raw binding moves more at 0.1 (-4.985 against -4.951)
  because the superposition error grows from 0.015 to 0.058 kcal/mol; with the correction it is
  -4.927 against -4.936.
- **The near-dependence is not mainly theirs.** The overlap's smallest eigenvalue goes from 2.8e-9 to
  4.3e-9 at 0.05 and 5.6e-8 at 0.1: twenty times better conditioned at 0.1, still far from well
  conditioned. The dense solver's canonical orthogonalisation (threshold 1e-8) drops four functions
  from the uncut dimer, and none from the 0.1 cut. Whether the 0.1 cut gets eight waters past the
  linear solver's gate (`Z^T S Z` within 1e-6 of the identity; 2.5e-6 measured on the uncut basis)
  was not tested.
- **The saving.** From `xc-reach.md` and `basis-cut/reach-0.02.txt`, exchange-correlation work at 16
  waters and a 1e-8 screen: 5,881 (uncut), 5,030 at 0.02 (14% less), 2,745 at 0.05 (53% less), 1,225 at
  0.1 (79% less), in units of 1e9. On the reach estimate the 0.1 cut also grows 5.0x from 8 to 16 waters
  rather than 6.8x. The dense solves above took 267 s uncut and 96 s at 0.1 on two waters.

## Not measured, and why it matters

- **The polarisability**, the property diffuse functions are usually kept for, and the one the liquid's
  induction depends on. `phys-polar` builds its own basis from `Molecule`, so measuring it in a cut basis
  needs a change to that program. The dipole, its first-order relative, moved 0.1% at the 0.1 cut.
- Larger clusters, and the dimer at other separations: two dimers is a small sample of a liquid's
  configurations.
- Exchange-correlation reach at 0.05 and 0.1 is the estimate of `xc-reach.md` (primitives left out of
  the bound), not a measurement on the cut, renormalised basis.
