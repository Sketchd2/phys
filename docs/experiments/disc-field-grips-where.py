#!/usr/bin/env python3
"""Where does a disc's gas carry charge enough for a magnetic field to stir it?

A field slips through gas at eta = m_e n <s v> / (mu0 e^2 n_e), electrons being stopped by hitting hydrogen, <s v> = 8.28e-16 sqrt(T) m^3/s.
Stirring by it needs R = (warmth's speed) (thickness) / eta above some 100 with a field standing through the disc, and some 10,000
without one (Fleming, Stone and Hawley 2000; about 3,000 in later work). Printed: log10 R. In the middle **at most**, for there everything errs toward charge:
  heat   Saha's law for potassium, all of it in the gas, 2.4e-7 for each hydrogen molecule, 4.34 eV; no grain takes any up
  rays   from space, 1e-17 a second for each molecule, by exp(-weight above / 960 kg/m^2) from each face (STATED, not derived)
  aluminium-26, 7e-19 a second, as in our own young disc (STATED), where rays do not reach
  loss   electron meets molecule-ion, 3e-12 / sqrt(T) m^3/s; and on grains, which charge until they take ions and electrons alike
Slipping by ions through thin gas (it matters far out and high up) is left out, and would lower R there.
The star's X-rays are left out too: they charge the faces and not the middle, so high up R may be more than this.
Rays from space may be ten times fewer or worse (Cleeves, Adams and Bergin 2013: a star's wind keeps them out).
The disc is that of disc-stirs-where.py.
"""
from math import pi, sqrt, exp, log10, erfc
AU, GM, KB, U = 1.496e11, 6.6743e-11 * 1.989e30, 1.380649e-23, 1.6605e-27
M, ME, E, MU0, HP = 2.34 * U, 9.109e-31, 1.602e-19, 1.2566e-6, 6.626e-34

def grips(r, size, up, T=None, share=0.01, rays=1e-17):
    T = T or 138 * r ** (-3 / 7)
    c, w = sqrt(KB * T / M), sqrt(GM / (r * AU) ** 3)
    H, S = c / w, 17000 / r
    n = S / (sqrt(2 * pi) * H) * exp(-up * up / 2) / M
    over = S / 2 * erfc(up / sqrt(2))
    makes = n * (rays / 2 * (exp(-over / 960) + exp(-(S - over) / 960)) + 7e-19)
    grains = share * n * M / (4 / 3 * pi * size ** 3 * 2600)
    # Ions, 29 of hydrogen's weight, on a grain that has charged to 3.6 k T: 1 + 3.6 times its own face.
    a, b = 3e-12 / sqrt(T), grains * pi * size ** 2 * sqrt(8 * KB * T / (pi * 29 * U)) * 4.6
    cold = 2 * makes / (b + sqrt(b * b + 4 * a * makes))
    K = 2.4e-7 * n
    s = (2 * pi * ME * KB * T / HP ** 2) ** 1.5 * exp(-4.34 * E / (KB * T))
    hot = 2 * K * s / (s + sqrt(s * s + 4 * s * K)) if s > 0 else 0.0
    ne = cold + hot
    return log10(c * H / (ME * n * 8.28e-16 * sqrt(T) / (MU0 * E * E * ne)))

R = (0.1, 0.3, 1, 3, 5, 10, 30, 60)
for up in (0, 2, 4):
    print(f"\nlog10 R, {up} thicknesses up (2: with a field through it; 4: without)\ngrain   " + "".join(f"{r:>7} AU" for r in R))
    for size, name in ((1e-6, "1 um"), (1e-4, "0.1 mm"), (1e-2, "1 cm")):
        print(f"{name:<8}" + "".join(f"{grips(r, size, up):>10.1f}" for r in R))
print("\nand without rays from space, in the middle:\n1 um    " + "".join(f"{grips(r, 1e-6, 0, rays=0):>10.1f}" for r in R))
print("\nby heat, at 1 AU in the middle, 1 um: " + ", ".join(f"{T} K {grips(1, 1e-6, 0, T):.1f}" for T in (600, 700, 800, 900, 1000, 1200, 1400)))
