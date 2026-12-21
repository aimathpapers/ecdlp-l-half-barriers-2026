#!/usr/bin/env python3
"""
c_scan.py -- kappa_grid as a function of c = l*t at fixed r=5.

Empirically (VERIFIED in grid_stats.py) both
    min_nonzero |S_V| = l^2 G(c,r),   G = |theta_1(1/r | i c)|^4
    max_z sum_w |T_w(z)| = l^2 H(c,r)
are proportional to l^2 at fixed c = l*t, so kappa_grid = log2(H/G) is a
function of c and r only.  This script computes it on the whole grid for
l = 17 (625 grid points), and checks l = 29 at a few c.

Usage: python3 c_scan.py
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


def one(l, c, r=5, X=2, t_scale=None):
    t = c / l
    d = G.grid_eval(l, X, r, t)
    aS = np.abs(d["S"])
    pred = d["pred"]
    min_nz_grid = float(np.min(aS[~pred]))
    # exact product formula
    mp.mp.dps = 60
    th = abs(theta_mp(mp.mpf(1) / r, l * t, 60))
    Gex = float(l * l * th ** 4)
    max_ab = float(np.max(d["abssum"]))
    max_ab_zero = float(np.max(d["abssum"][pred]))
    max_ab_nz = float(np.max(d["abssum"][~pred]))
    kappa = float(np.log2(max_ab / Gex))
    kappa_zero = float(np.log2(max_ab_zero / Gex))
    return dict(l=l, c=c, t=t, min_nz_grid=min_nz_grid, Gex=Gex,
                max_ab=max_ab, H=max_ab / (l * l), kappa=kappa,
                kappa_zero=kappa_zero, H_zero=max_ab_zero / (l * l),
                sep_rel=float(np.min(aS[~pred]) / np.max(aS[~pred])))


if __name__ == "__main__":
    print("c-scan (r=5, X=2): kappa_grid = log2(max_z sum|T| / min_nonzero)")
    print(f"{'c':>6} {'l=17 kappa':>11} {'kappa_zero':>11} {'l=29 kappa':>11} "
          f"{'l=29 kzero':>11} {'l=41 kzero':>11} {'H(c)':>8} {'G(c)':>10}")
    for c in (0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6,
              0.7, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0):
        try:
            d17 = one(17, c)
            d29 = one(29, c)
            kz41 = one(41, c)["kappa_zero"] if c in (0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7) else float("nan")
            print(f"{c:6.2f} {d17['kappa']:11.2f} {d17['kappa_zero']:11.2f} "
                  f"{d29['kappa']:11.2f} {d29['kappa_zero']:11.2f} "
                  f"{kz41:11.2f} {d17['H']:8.3f} {d17['Gex']/(17*17):10.3e}",
                  flush=True)
        except Exception as e:
            print(f"{c:6.2f} ERROR {e}", flush=True)
