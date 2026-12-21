#!/usr/bin/env python3
"""
medians_2b.py -- generic medians of |det(2B)| = 2^m |det B| for the two
generic integer-quadratic-form models (uncentered and centered), at
m = 8, 12, 16, 22, 32, 48.

Model ('same marginals' of an integer quadratic form Q(x) = sum_{i<=j} q_ij x_i x_j):
  uncentered:  B_ii = q_ii/N in [0,1),  B_ij = q_ij/N in [0,1/2)
  centered:    the same entries shifted to  [-1/2,1/2)  and  [-1/4,1/4)

The one-step Poisson/Hiary ratio is |det(2B)| = 2^m |det B| (BG-S1 correction).

Run:  python3 medians_2b.py            (about 1-2 min)
"""
import math
import random

import numpy as np

M = 1 << 19


def med_2b(m, trials, centered, rng):
    vals = []
    for _ in range(trials):
        A = np.zeros((m, m))
        for i in range(m):
            if centered:
                A[i, i] = 2 * rng.randrange(M) - M          # even, in [-M, M)
                for j in range(i + 1, m):
                    A[i, j] = A[j, i] = rng.randrange(M) - M // 2
            else:
                A[i, i] = 2 * rng.randrange(M)               # even, in [0, 2M)
                for j in range(i + 1, m):
                    A[i, j] = A[j, i] = rng.randrange(M)
        with np.errstate(all="ignore"):
            vals.append(abs(np.linalg.det(2.0 * A / (2.0 * M))))
    vals.sort()
    return vals[len(vals) // 2]


if __name__ == "__main__":
    rng = random.Random(11)
    print("median |det(2B)| = 2^m |det B|, %d draws, M = 2^19" % 100)
    print("%-4s %-16s %-16s %-16s" % ("m", "uncentered", "centered", "(m/12e)^{m/2} * 2^m"))
    for m in (8, 12, 16, 22, 32, 48):
        u = med_2b(m, 100, False, rng)
        c = med_2b(m, 100, True, rng)
        print("%-4d %-16.3e %-16.3e %-16.3e" % (m, u, c, 2.0 ** m * (m / (12 * math.e)) ** (m / 2)))
