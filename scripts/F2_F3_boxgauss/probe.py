#!/usr/bin/env python3
"""F2 probes (part 1): identity checks and finite-size arithmetic for report.md.

Run:  python3 probe.py
"""
import itertools
import math

import mpmath as mp

mp.mp.dps = 50


# ---------------------------------------------------------------- P1: the box "doubling" identity fails
def P1_doubling_fails():
    """The rank-doubling identity used for complete Gauss sums would need
       sum_{y in box} w(y) e(-2 x.y) = c * 1_{x = 0}.
    For w(y) = exp(-pi|y|^2) and box = {0,1}^d it does not hold: the values at
    different x are different and nonzero.  (For the complete sum over (Z/N)^d
    the analogue sum_y e(-2x.y/N) = N^d 1_{2x=0} is exact.)"""
    rows = []
    for d in (1, 2, 3):
        vals = {}
        for x in itertools.product((0, 1), repeat=d):
            s = 0
            for y in itertools.product((0, 1), repeat=d):
                s += mp.exp(-mp.pi * sum(y)) * mp.e ** (-2j * mp.pi * sum(x[i] * y[i] for i in range(d)))
            vals[x] = complex(s)
        # c would be the x=0 value
        c = vals[(0,) * d]
        dev = max(abs(vals[x] - (c if x == (0,) * d else 0)) for x in vals)
        rows.append((d, round(c.real, 6), round(dev, 6), round(abs(dev / c), 6)))
    return rows


# ---------------------------------------------------------------- P2: kernel partition constant
def P2_kernel():
    """sup_t sum_m |k(t-m)|^d for k = sinc^2 (the 'gamma_d' of the smoothing
    estimate).  gamma_d <= 1 because sum_m k(t-m) = 1 and k <= 1."""
    rows = []
    for d in (1, 2, 4, 8, 16):
        best = 0.0
        for j in range(1, 3000):
            t = j / 3000.0
            s = 0.0
            for m in range(-25, 26):
                u = t - m
                s += 1.0 if u == 0 else abs(math.sin(math.pi * u) / (math.pi * u)) ** (2 * d)
            best = max(best, s)
        rows.append((d, best))
    return rows


# ---------------------------------------------------------------- P3: naive IBP endpoint bound
def P3_naive_IBP():
    """For F(x) = e(-b x^2/2) (b = 1/10), box [0,L): compare |S| with the
    'telescoping to the boundary' prediction bL and with sqrt(L/b)."""
    rows = []
    b = math.sqrt(2) / 10          # irrational, so no small-denominator resonance
    for L in (10, 100, 1000, 10000):
        S = sum(mp.e ** (-1j * mp.pi * b * x * x) for x in range(L))
        rows.append((L, mp.nstr(abs(S), 6), round(b * L, 2), round(math.sqrt(L), 2)))
    return rows


# ---------------------------------------------------------------- P4: rank-2d form positivity
def P4_rank2d():
    """The rank-2d form K = [[2I, R],[R^T, 2I]] (from the (x,y) parametrisation
    of a complete quadratic Gauss sum) is positive definite; report
    det(K)^{1/(2d)}, the effective volume of the dual lattice."""
    import numpy as np
    rows = []
    rng = np.random.default_rng(0)
    for d in (2, 4, 8):
        R = rng.normal(size=(d, d)) / (4 * math.sqrt(d))   # ||R|| < 2
        R = (R + R.T) / 2
        K = np.block([[2 * np.eye(d), R], [R.T, 2 * np.eye(d)]])
        ev = np.linalg.eigvalsh(K)
        rows.append((d, round(float(ev.min()), 3), round(float(ev.max()), 3),
                     round(float(np.linalg.det(K) ** (1.0 / (2 * d))), 3)))
    return rows


# ---------------------------------------------------------------- P5: complete vs incomplete
def P5_complete_vs_incomplete():
    """Exact check that the complete quadratic sum over (Z/N)^d is a product of
    1-D Gauss sums (poly-time computable), while the box sum is not a product:
    for Q(x)=x^T A x / N with A the all-ones matrix, d=2, N=5: compare
    sum over (Z/N)^2 (complete) with sum over {0,1}^2 (incomplete)."""
    rows = []
    N = 5
    for d in (2, 3):
        A = [[1 if i == j or True else 0 for j in range(d)] for i in range(d)]  # all ones
        tot = 0
        for x in itertools.product(range(N), repeat=d):
            q = sum(A[i][j] * x[i] * x[j] for i in range(d) for j in range(d))
            tot += mp.e ** (2j * mp.pi * q / N)
        box = 0
        for x in itertools.product((0, 1), repeat=d):
            q = sum(A[i][j] * x[i] * x[j] for i in range(d) for j in range(d))
            box += mp.e ** (2j * mp.pi * q / N)
        rows.append((d, N, mp.nstr(tot, 6), mp.nstr(box, 6)))
    return rows


if __name__ == "__main__":
    print("P1 box 'doubling' identity: d, value at x=0, max deviation, rel. deviation")
    for r in P1_doubling_fails():
        print("   d=%d  c=%s  dev=%s  rel=%s" % r)
    print("P2 sup_t sum_m |sinc^2(t-m)|^d  (<=1):")
    for r in P2_kernel():
        print("   d=%2d  %.6f" % r)
    print("P3 naive IBP: L, |S|, bL, sqrt(L/b):")
    for r in P3_naive_IBP():
        print("   ", r)
    print("P4 rank-2d form: d, min eig, max eig, det^(1/2d):")
    for r in P4_rank2d():
        print("   ", r)
    print("P5 complete vs box sum (all-ones A, N=5):")
    for r in P5_complete_vs_incomplete():
        print("   ", r)
