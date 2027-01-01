#!/usr/bin/env python3
"""Where can a disc's gas stir itself by its own slope of warmth?

It can where a ripple loses its heat within h |q| / (gamma - 1) of a radian's turning (Lin and Youdin 2015; our own runs in
docs/experiments/gasstir start between 0.05 and 0.15 where this says 0.125). A ripple of wave L loses it in
    cv / (16 K sigma T^3) * (1 + 3 (K rho L / 2 pi)^2),
K being what a kilogram of gas with its grains stops: straight out if thin, from grain to grain if thick.
So for each place there is a longest ripple that is quick enough. Printed over the gas's thickness H, in the middle plane
and three thicknesses up. Far below 1, the layer as a whole cannot stir; nought, nothing can.
17,000 kg/m^2 at 1 AU falling as 1/r, 138 K r^(-3/7), a hundredth of the gas in grains of one size, 2600 kg/m^3,
which stop min(1, 2 pi a / wave) of what falls on them (the stand-in law).
"""
from math import pi, sqrt, exp
AU, GM, KB, M, SB = 1.496e11, 6.6743e-11 * 1.989e30, 1.380649e-23, 2.34 * 1.6605e-27, 5.670374e-8
Q, GAMMA = 3 / 7, 1.4

def longest(r, size, up, share=0.01):
    T = 138 * r ** -Q
    w, c = sqrt(GM / (r * AU) ** 3), sqrt(KB * T / M)
    H = c / w
    rho = 17000 / r / (sqrt(2 * pi) * H) * exp(-up * up / 2)
    K = 0.75 * share / (2600 * size) * min(1, 2 * pi * size * T / 2.89777e-3)
    allowed = H / (r * AU) * Q / (GAMMA - 1) / w
    thin = KB / M / (GAMMA - 1) / (16 * K * SB * T ** 3)
    return 0.0 if thin >= allowed else 2 * pi * sqrt((allowed / thin - 1) / 3) / (K * rho) / H

for up in (0, 3):
    print(f"longest ripple that cools in time, in thicknesses; {up} thicknesses up")
    print("grain      " + "".join(f"{r:>9} AU" for r in (0.3, 1, 3, 5, 10, 20, 30, 60)))
    for size, name in ((1e-6, "1 um"), (1e-5, "10 um"), (1e-4, "0.1 mm"), (1e-3, "1 mm"), (1e-2, "1 cm")):
        print(f"{name:<11}" + "".join(f"{longest(r, size, up):>12.2g}" for r in (0.3, 1, 3, 5, 10, 20, 30, 60)))
