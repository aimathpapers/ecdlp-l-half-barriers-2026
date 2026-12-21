#!/usr/bin/env python3
"""
ccz_gadget.py -- a ONE-coordinate quadratic-phase gadget for the CCZ (3-bit AND)
phase, found by gadget_search.py.

Identity (verified below for all x in {0,1}^3):
    sum_{y=0}^{3} exp(2 pi i q(y,x)/8) = 2 exp(i pi/4) * (-1)^{x1 x2 x3},
where
    q(y,x) = y^2 + y*(3 x1 + 4 x2 + 4 x3) + 7 x1 + 4 x2 + 4 x3 + 6 x1 x2 + 6 x1 x3  (mod 8).

This replaces the Bu-Koh 7-segment-variable gadget for one CCZ by a single
4-valued coordinate plus the three Boolean inputs.  It is a genuine cubic
phase from a quadratic phase over a box of side 4.
"""

import cmath, math, itertools

def q(y, x):
    x1, x2, x3 = x
    return (y*y + y*(3*x1 + 4*x2 + 4*x3) + 7*x1 + 4*x2 + 4*x3
            + 6*x1*x2 + 6*x1*x3) % 8

def main():
    print("Check sum_{y=0}^3 e(q(y,x)/8) = 2 e^{i pi/4} (-1)^{x1 x2 x3}")
    c = 2 * cmath.exp(1j * math.pi / 4)
    worst = 0.0
    for x in itertools.product((0, 1), repeat=3):
        s = sum(cmath.exp(2j * math.pi * q(y, x) / 8) for y in range(4))
        target = c * ((-1) ** (x[0] * x[1] * x[2]))
        worst = max(worst, abs(s - target))
        print(f"x={x}: sum={s:.12f}, target={target:.12f}, |diff|={abs(s-target):.2e}")
    print("max |diff| =", worst)
    print()
    print("Values of q(y,x) for y=0..3, x=000 and x=111:")
    for x in [(0,0,0),(1,1,1)]:
        print(x, [q(y,x) for y in range(4)])
    print()
    print("Contrast: the 3-bit cubic phase itself is NOT a quadratic phase on 3 bits")
    print("(a quadratic polynomial on 3 bits vanishing on 7 cube points is zero).")

if __name__ == "__main__":
    main()
