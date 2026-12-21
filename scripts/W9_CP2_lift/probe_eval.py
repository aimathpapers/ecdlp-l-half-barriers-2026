import cp2_bounded as cb
import numpy as np, cmath, math, random, time
P = cb.P
N = 1120
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
# convert mod P coefficients to centered integers (assume true integer coeffs small enough? coefficients can be huge > P/2; need exact integer coefficients!)
# Problem: mod P coefficients lose the true integers. For evaluation at |q|~0.04, high-order coefficients matter little, but low-order coefficients may be huge; mod P loses them.
# We need exact integer coefficients for x_c and j up to some order where q^n is non-negligible. With |q|=0.04, q^n ~ 1e-100 for n~70; coefficients grow ~1e20 for n~70, so need exact integers up to n~80.
print("Need exact integer coefficients: build via Fraction recurrence up to n~80.")
