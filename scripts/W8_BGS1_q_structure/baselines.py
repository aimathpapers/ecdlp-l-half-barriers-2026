#!/usr/bin/env python3
"""
baselines.py -- the null models for |det B|, at the requested m = 8,12,16,22
(and 32, 48), and the marginals question.

Two symmetric-integer-matrix models:
  'F2'   : S' uniform mod 2M in every entry (F2 probe2.py P11: A uniform mod N,
           B = A/N).  This is the family of quadratic forms with *even*
           off-diagonal coefficients: Q(x) = x^T A x / N.
  'same' : the marginals of an actual integer quadratic form
           Q(x) = sum_{i<=j} q_ij x_i x_j, q_ij uniform mod N:  S'_ii uniform
           even in [0,2M)  (B_ii in [0,1)),  S'_ij uniform in [0,M)
           (B_ij in [0,1/2)).

Run:  python3 baselines.py
"""
import math
import random

import numpy as np

import kiltz_phase as K


def med_det(m, trials, kind, M, rng):
    vals = []
    for _ in range(trials):
        A = np.zeros((m, m))
        for i in range(m):
            if kind == "same":
                A[i, i] = 2 * rng.randrange(M)
                for j in range(i + 1, m):
                    A[i, j] = A[j, i] = rng.randrange(M)
            else:
                for j in range(i, m):
                    A[i, j] = A[j, i] = rng.randrange(2 * M)
        with np.errstate(all="ignore"):
            vals.append(abs(np.linalg.det(A / (2.0 * M))))
    vals.sort()
    return vals[len(vals) // 2]


if __name__ == "__main__":
    M = 1 << 19
    rng = random.Random(5)
    print("median |det B| over 40 draws, M = 2^19:")
    print("%-4s %-14s %-14s %-14s" %
          ("m", "F2 (even cross)", "same marginals", "(m/12e)^{m/2}"))
    for m in (8, 12, 16, 22, 32, 48):
        a = med_det(m, 40, "f2", M, rng)
        b = med_det(m, 40, "same", M, rng)
        print("%-4d %-14.3e %-14.3e %-14.3e" %
              (m, a, b, (m / (12 * math.e)) ** (m / 2)))
