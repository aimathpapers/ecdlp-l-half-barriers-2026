#!/usr/bin/env python3
"""
grid_stats.py -- whole-grid statistics on the r-torsion grid (r=5):
  * zero criterion check,
  * min nonzero |S_V|, max |S_V| at predicted zeros (noise floor),
  * max over z of sum_w |T_w(z)|  (the relevant error scale),
  * kappa_grid = log2(max_z sum|T| / min_nonzero),
  * simulated p-bit evaluation: perturb the theta table by relative 2^{-p}
    and count misclassifications of the zero test with threshold min_nz/2.

Usage: python3 grid_stats.py
"""
import itertools
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "F6_kiltz_audit"))
import audit as A


def inv_mod(a, m):
    return pow(a % m, -1, m)


def mat_inv_mod(M, r):
    n = 4
    B = [[M[i][j] % r for j in range(n)] + [1 if i == j else 0 for j in range(n)]
         for i in range(n)]
    for c in range(n):
        piv = next(i for i in range(c, n) if B[i][c] % r)
        B[c], B[piv] = B[piv], B[c]
        iv = inv_mod(B[c][c], r)
        B[c] = [(x * iv) % r for x in B[c]]
        for i in range(n):
            if i != c and B[i][c]:
                f = B[i][c]
                B[i] = [(B[i][j] - f * B[c][j]) % r for j in range(2 * n)]
    return [row[n:] for row in B]


def theta_mp(y, t, dps):
    mp.mp.dps = dps
    N = max(15, int(mp.sqrt(1.5 * dps * mp.log(10) / (mp.pi * t))) + 5)
    s = mp.mpc(0)
    for n in range(-N, N + 1):
        s += ((-1) ** n) * mp.exp(-mp.pi * t * (n + mp.mpf(1) / 2) ** 2
                                  + mp.pi * 1j * (2 * n + 1) * y)
    return s


def tab_complex(l, r, t):
    dps = max(40, int(1.5 * 4.532 * t * l / 3.3219) + 30)
    mp.mp.dps = dps
    mod = 2 * r * l
    tab = np.zeros(mod, dtype=np.complex128)
    for c in range(mod):
        tab[c] = complex(theta_mp(mp.mpf(c) / (r * l), t, dps))
    return tab


def grid_eval(l, X, r, t, tab=None):
    a0, b0 = A.kiltz_a0b0(l)
    r16 = A.lemma161(l, X, a0, b0)
    M = r16["M"]
    U, V = A.plane_basis(l, X, a0, b0)
    U = np.array(U, dtype=np.int64)
    V = np.array(V, dtype=np.int64)
    if tab is None:
        tab = tab_complex(l, r, t)
    mod = 2 * r * l
    l2 = l * l
    zgrid = np.array(list(itertools.product(range(r), repeat=4)), dtype=np.int64)
    b = np.arange(l, dtype=np.int64)
    W = np.concatenate([(a * U[None, :] + b[:, None] * V[None, :]) % l
                        for a in range(l)])          # (l^2, 4)
    # sign (-1)^{sum w_i} of A^w Sigma
    Wsign = np.where(W.sum(axis=1) % 2 == 0, 1.0, -1.0)
    nz = len(zgrid)
    S = np.zeros(nz, dtype=np.complex128)
    abssum = np.zeros(nz, dtype=np.float64)
    # chunk over w to bound memory
    chunk = max(1, min(len(W), 4_000_000 // max(1, nz)))
    for s0 in range(0, len(W), chunk):
        Wc = W[s0:s0 + chunk]
        sc = Wsign[s0:s0 + chunk][:, None]
        prod = np.ones((len(Wc), nz), dtype=np.complex128)
        for i in range(4):
            idx = (l2 * zgrid[None, :, i] + r * Wc[:, i][:, None]) % mod
            prod *= tab[idx]
        S += (sc * prod).sum(axis=0)
        abssum += np.abs(prod).sum(axis=0)
    pred_zero = np.array([any(sum(a * b for a, b in zip(m, z)) % r == 0
                              for m in M) for z in zgrid])
    return dict(zgrid=zgrid, S=S, abssum=abssum, pred=pred_zero, M=M)


def main():
    print("grid statistics (r=5, X=2):  |S_V| on the whole grid")
    print(f"{'l':>3} {'t':>8} {'min_nz':>10} {'max_nz':>10} {'max_zero':>10} "
          f"{'max_absum':>10} {'kappa_grid':>10} {'sep_rel':>9}")
    cases = []
    for l in (13, 17, 29, 41):
        for t in (0.2, 0.5, 1.0, 0.1 / l, 0.2 / l, 0.5 / l):
            cases.append((l, t))
    for (l, t) in cases:
        d = grid_eval(l, 2, 5, t)
        aS = np.abs(d["S"])
        pred = d["pred"]
        nz = aS[~pred]
        zz = aS[pred]
        min_nz = float(np.min(nz))
        max_nz = float(np.max(nz))
        max_zero = float(np.max(zz)) if len(zz) else 0.0
        max_ab = float(np.max(d["abssum"]))
        kg = float(np.log2(max_ab / min_nz))
        print(f"{l:3d} {t:8.5f} {min_nz:10.3e} {max_nz:10.3e} {max_zero:10.3e} "
              f"{max_ab:10.3e} {kg:10.2f} {min_nz/max_nz:9.5f}")
    print()

    # simulated p-bit evaluation for l=41 at t=0.2/l and t=0.2
    print("simulated p-bit evaluation (l=41, r=5, X=2): misclassifications")
    for t in (0.2, 0.1 / 41, 0.2 / 41):
        tab = tab_complex(41, 5, t)
        d0 = grid_eval(41, 2, 5, t, tab)
        min_nz = float(np.min(np.abs(d0["S"][~d0["pred"]])))
        thr = min_nz / 2
        rng = np.random.default_rng(12345)
        line = []
        for p in (2, 4, 6, 8, 12, 16, 24, 40):
            errs = 0
            for trial in range(3):
                mag = 2.0 ** (-p)
                pert = 1 + mag * (rng.standard_normal(len(tab))
                                  + 1j * rng.standard_normal(len(tab)))
                d = grid_eval(41, 2, 5, t, tab * pert)
                aS = np.abs(d["S"])
                cls = aS < thr
                errs += int(np.sum(cls != d["pred"]))
            line.append(f"p={p}:{errs}")
        print(f"  t={t:.5f} (min_nz={min_nz:.2e}): " + "  ".join(line))


if __name__ == "__main__":
    main()
