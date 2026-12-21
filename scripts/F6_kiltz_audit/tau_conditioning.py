#!/usr/bin/env python3
"""
tau_conditioning.py -- why the audit evaluates the complete sum at tau = 0.2 i.

At tau = i the values of S_V at the torsion points z/r are of order
q^{k0} with q = exp(-pi) = 0.0432 and k0 ~ 0.87 l, while the terms of the sum
are O(1); 50-digit arithmetic then cannot separate zeros from nonzeros for
l >= 37.  At tau = 0.2 i (q = 0.533) the separation is 40+ orders.
Prints, for each (l, X, r=5), the largest |S_V| at a predicted zero, the
smallest and largest |S_V| at a predicted nonzero, and their ratio.

Usage: python3 tau_conditioning.py
"""
import itertools
import os
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import audit as A


def run(l, X, r, t, dps=50):
    mp.mp.dps = dps
    a0, b0 = A.kiltz_a0b0(l)
    r16 = A.lemma161(l, X, a0, b0)
    M = r16["M"]
    Vvecs = A.plane_vectors(l, X, a0, b0)
    tm = A.ThetaModel(l, r, t=t)
    zgrid = list(itertools.product(range(r), repeat=4))
    vals = tm.SV_grid(Vvecs, zgrid)
    pred = [any(sum(a * b for a, b in zip(m, z)) % r == 0 for m in M)
            for z in zgrid]
    zs = [abs(v) for v, p in zip(vals, pred) if p]
    nz = [abs(v) for v, p in zip(vals, pred) if not p]
    print(f"l={l:3d} X={X} r={r} t={t:4.1f} dps={dps}: "
          f"zeros max={mp.nstr(max(zs), 4):>10s}  "
          f"nonzero min={mp.nstr(min(nz), 4):>10s} "
          f"max={mp.nstr(max(nz), 4):>10s}  "
          f"sep={mp.nstr(max(zs) / min(nz), 3):>9s}")


if __name__ == "__main__":
    print("|S_V| on the r-torsion grid for several tau = i t "
          "(values of S_V at the torsion points)")
    print()
    for (l, X) in [(13, 3), (17, 2), (29, 4), (37, 5), (41, 2)]:
        for t in (1.0, 0.3, 0.2):
            t0 = time.time()
            run(l, X, 5, t)
            print(f"        ({time.time() - t0:.1f} s)")
        print()
