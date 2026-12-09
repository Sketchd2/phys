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

- ~~The polarisability~~: measured since, in follow-up 2 below.
- Larger clusters, and the dimer at other separations: two dimers is a small sample of a liquid's
  configurations.
- Exchange-correlation reach at 0.05 and 0.1 is the estimate of `xc-reach.md` (primitives left out of
  the bound), not a measurement on the cut, renormalised basis.

## Three follow-ups (2026-12-09, owner's request)

### 1. Do the repeated exponents cause the near-dependence?

`DEDUP=1 basis_cut s22 ...`: every single-primitive shell whose exponent already appears in a contracted
shell of the same atom and `l` is dropped (`Basis::without_repeats`). Almost all of them do, so what is
left is the contracted shells alone: **41 functions per water instead of 214.**

| basis | functions | smallest eigenvalue (dimer) | E(water A) change | binding CP | raw | dipole A |
|---|---|---|---|---|---|---|
| uncut | 214 | 2.84e-9 | 0 | -4.9364 | -4.9512 | 1.7990 |
| repeats removed | 41 | 9.25e-4 | +2.96e-2 | -5.1337 | -11.1269 | 1.7239 |
| repeats removed, cut 0.05 | 41 | 7.90e-4 | +2.98e-2 | -4.9803 | -10.2916 | 1.7159 |
| repeats removed, cut 0.1 | 41 | 5.64e-3 | +2.68e-2 | -4.8627 | -8.7661 | 1.7089 |

The repeats are what make one water's basis nearly dependent (the eigenvalue rises 300,000-fold
without them), and they are also its flexibility: without them each water's energy is 0.030 hartree
higher, the superposition error is 6 kcal/mol, and the dipole falls 4%. Not a candidate as it stands; a
basis between the two is a design question.

### 2. The polarisability

`phys-polar water` with `PHYS_BASIS_CUT` / `PHYS_BASIS_DEDUP` (new, off by default), each in its own
directory; the uncut run reproduces the stored 9.9080 bohr^3 to every digit. Logs `basis-cut/polar-water-*.log`.

| basis | functions | MP2 mean (bohr^3) | change | Hartree-Fock mean |
|---|---|---|---|---|
| uncut | 214 | 9.9080 | 0 | 8.6796 |
| cut 0.02 | 202 | 9.9077 | -0.003% | 8.6796 |
| cut 0.05 | 165 | 9.9011 | -0.07% | 8.6780 |
| cut 0.1 | 137 | 9.8361 | -0.73% | 8.6507 |
| repeats removed | 41 | 9.7172 | -1.9% | 8.4216 |

The diffuse functions are worth 0.07% of the polarisability down to 0.05, and 0.7% at 0.1.

### 3. Eight waters: the linear solver's gate

`examples/setup_check.rs`: the linear solver's setup only, eight waters from the snapshot, default
inverse factor (Newton-Schulz). Logs `basis-cut/setup8-*.txt`.

| basis | functions | smallest eigenvalue | max abs(Z^T S Z - I) | gate (1e-6) |
|---|---|---|---|---|
| uncut | 1,712 | 4.61e-11 | 2.5e-6 | fails |
| cut 0.02 | 1,616 | 7.02e-11 | 1.9e-6 | fails |
| cut 0.05 | 1,320 | 3.80e-9 | 7.23e-8 | passes |
| cut 0.1 | 1,096 | 5.18e-8 | 2.57e-9 | passes |
| repeats removed | 328 | 3.22e-4 | 7.10e-11 | passes |

The uncut basis's smallest eigenvalue falls from 3e-9 on one water to 4.6e-11 on eight: the functions
between exponents 0.02 and 0.05 (oxygen p 0.025, d and f 0.033; hydrogen p 0.033, d 0.028) make
neighbouring waters' functions nearly dependent on each other, and that is what grows with the cluster.
From 0.05 up, eight waters are as well conditioned as one.

### Together

A cut at 0.05 costs 4e-6 hartree a water, 0.0003 kcal/mol of the hydrogen bond, 0.0002 D of the dipole and
0.07% of the polarisability; it passes the eight-water gate with a factor of 14 to spare and does 53% less
exchange-correlation work at 16 waters (reach estimate). A cut at 0.1 costs 10 to 30 times more on these
measures (still under 1% of each), and does 79% less. Which, if either, the liquid uses is the owner's decision.
