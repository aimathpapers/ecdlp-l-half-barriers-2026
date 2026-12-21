#!/usr/bin/env python3
"""
r_scan.py -- kappa_grid(c=lt, r) for r = 5, 7, 11 at l = 13 (and r=7 at l=17),
to see how the optimal precision depends on the torsion prime r.

Usage: python3 r_scan.py
"""
import sys
import numpy as np
import mpmath as mp

sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "F6_kiltz_audit"))
import audit as A
import grid_stats as G


def theta_mp(y, t, dps):
    mp.mp.dps = dps
    N = max(15, int(mp.sqrt(1.5 * dps * mp.log(10) / (mp.pi * t))) + 5)
    s = mp.mpc(0)
    for n in range(-N, N + 1):
        s += ((-1) ** n) * mp.exp(-mp.pi * t * (n + mp.mpf(1) / 2) ** 2
                                  + mp.pi * 1j * (2 * n + 1) * y)
    return s


def one(l, r, c, X=2):
    t = c / l
    d = G.grid_eval(l, X, r, t)
    aS = np.abs(d["S"])
    pred = d["pred"]
    mp.mp.dps = 60
    th = abs(theta_mp(mp.mpf(1) / r, l * t, 60))
    Gex = float(l * l * th ** 4)
    max_ab = float(np.max(d["abssum"]))
    max_ab_zero = float(np.max(d["abssum"][pred]))
    min_nz = float(np.min(aS[~pred]))
    max_nz = float(np.max(aS[~pred]))
    return dict(kappa=float(np.log2(max_ab / Gex)),
                kappa_zero=float(np.log2(max_ab_zero / Gex)),
                H=max_ab / (l * l), H_zero=max_ab_zero / (l * l),
                G=Gex / (l * l), min_nz=min_nz, max_nz=max_nz,
                sep_rel=min_nz / max_nz)


if __name__ == "__main__":
    print("r-dependence of kappa_grid at c = l t (X=2)")
    print(f"{'r':>3} {'l':>3} " + " ".join(f"{'c='+str(c):>8}" for c in
                                           (0.3, 0.4, 0.5, 0.6, 0.7, 0.9)))
    for (r, l) in [(5, 13), (7, 13), (11, 13), (7, 17)]:
        vals = []
        valsz = []
        for c in (0.3, 0.4, 0.5, 0.6, 0.7, 0.9):
            d = one(l, r, c)
            vals.append(d["kappa"])
            valsz.append(d["kappa_zero"])
        print(f"{r:3d} {l:3d} " + " ".join(f"{v:8.2f}" for v in vals), flush=True)
        print(f"     zero " + " ".join(f"{v:8.2f}" for v in valsz), flush=True)
    print()
    # relative separation min/max from the product formula at c=0.5
    print("relative separation min_nonzero/max_nonzero (product formula, c=0.5):")
    for r in (5, 7, 11, 13):
        l = 13
        t = 0.5 / l
        mp.mp.dps = 60
        a = abs(theta_mp(mp.mpf(1) / r, l * t, 60))
        b = abs(theta_mp(mp.mpf(r - 1) / (2 * r), l * t, 60))
        sep = float((a / b) ** 4)
        sinsep = float((mp.sin(mp.pi / r) / mp.cos(mp.pi / (2 * r))) ** 4)
        print(f"  r={r:2d}: measured={sep:.6f}  (sin(pi/r)/cos(pi/2r))^4={sinsep:.6f}")
