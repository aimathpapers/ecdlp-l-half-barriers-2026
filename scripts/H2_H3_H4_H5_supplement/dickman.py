#!/usr/bin/env python3
"""Dickman rho(u) by the delay ODE  u*rho'(u) = -rho(u-1), rho = 1 on [0,1].
Trapezoid rule; rho(u_i - 1) is read off the same grid (shift = 1 exactly)."""
import math

def dickman_table(umax=10.0, h=1e-4):
    N = int(round(umax / h))
    rho = [1.0] * (N + 1)
    shift = int(round(1.0 / h))
    for i in range(shift + 1, N + 1):
        u0 = (i - 1) * h
        u1 = i * h
        f0 = rho[i - 1 - shift] / u0
        f1 = rho[i - shift] / u1
        rho[i] = rho[i - 1] - 0.5 * h * (f0 + f1)
    return lambda u: rho[min(N, max(0, int(round(u / h))))]

rho = dickman_table(10.0, 1e-4)
print("Dickman rho:")
for u in (1.5, 2, 3, 4, 1/0.255, 5, 6, 6.25, 1/0.16, 7, 8, 9):
    print(f"  rho({u:.4f}) = {rho(u):.6e}")
