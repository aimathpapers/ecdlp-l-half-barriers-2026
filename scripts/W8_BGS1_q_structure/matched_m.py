#!/usr/bin/env python3
"""
matched_m.py -- at the requested m = 8,12,16,22: Kiltz's structured matrix
(place values, random h) against the two null models of baselines.py.

Run:  python3 matched_m.py
"""
import random

import kiltz_phase as K
import det_scan as D


def same_marginal(m, M, rng):
    S = [[0] * m for _ in range(m)]
    for i in range(m):
        S[i][i] = 2 * rng.randrange(M)
        for j in range(i + 1, m):
            S[i][j] = S[j][i] = rng.randrange(M)
    return S


def f2_model(m, M, rng):
    S = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            S[i][j] = S[j][i] = rng.randrange(2 * M)
    return S


if __name__ == "__main__":
    M = 1 << 19
    rng = random.Random(17)
    print("median |det B|, 400 draws, M = 2^19")
    print("%-4s %-13s %-13s %-13s %-10s %-10s" %
          ("m", "structured", "same-marg", "F2 model", "struct/same", "struct/F2"))
    for m in (8, 12, 16, 22):
        inst = None
        for d in range(1, 8):
            for g in range(1, 6):
                cand = D.instance(d, g, 2)
                if cand["m"] >= m:
                    inst = cand
                    break
            if inst:
                break
        cs = inst["cs"][:m]
        a = sorted(K.detB(K.build_Sprime_random_h(cs, M, rng), M) for _ in range(400))
        b = sorted(K.detB(same_marginal(m, M, rng), M) for _ in range(400))
        c = sorted(K.detB(f2_model(m, M, rng), M) for _ in range(400))
        am, bm, cm = a[200], b[200], c[200]
        print("%-4d %-13.3e %-13.3e %-13.3e %-10.2f %-10.3f" %
              (m, am, bm, cm, am / bm, am / cm))
