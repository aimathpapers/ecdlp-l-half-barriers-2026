#!/usr/bin/env python3
"""
scan_full.py -- full scan of the S_V grid statistics as a function of l and tau.

For each (l, X, r=5, t = Im tau):
  * z_min = grid point with 4 l (M z)_i = 1 (mod r)
  * |S_V(z_min)| from the exact product formula  l^2 |theta_1(1/r | i l t)|^4
  * terms T_w = prod_i theta_1(l z_i/r + w_i/l | i t), w in V (l^2 terms)
  * absum = sum |T_w|, sumsq = sum |T_w|^2, maxt = max |T_w|, complex sum
  * kappa = log2(absum / |S_V|)              [precision needed, bits]
  * MC sample complexity: N = 4 l^4 Var(T) / |S_V|^2  (direct Monte Carlo)
    in bits: log2 N
  * relative spread min_nonzero / max_nonzero from the product formula

Writes rows to scan_full.csv.
"""
import argparse
import csv
import sys
import time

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


def tab_np(l, r, t):
    mod = 2 * r * l
    N = max(15, int(np.sqrt(24.0 / (np.pi * t))) + 5)
    c = np.arange(mod, dtype=np.float64)
    y = c / (r * l)
    n = np.arange(-N, N + 1, dtype=np.float64)
    coef = ((-1.0) ** n) * np.exp(-np.pi * t * (n + 0.5) ** 2)
    ph = np.exp(1j * np.pi * np.outer(2 * n + 1, y))
    th = coef @ ph
    return np.abs(th)


def run_one(l, X, r, t):
    a0, b0 = A.kiltz_a0b0(l)
    r16 = A.lemma161(l, X, a0, b0)
    M = r16["M"]
    U, V = A.plane_basis(l, X, a0, b0)
    U = np.array(U, dtype=np.int64)
    V = np.array(V, dtype=np.int64)
    Minv = mat_inv_mod(M, r)
    # min-nonzero point: l (M z)_i = 1 (mod r), since
    # |S_V(z/r)| = l^2 prod_i |theta_1(l (M z)_i / r | i l t)|
    c = inv_mod(l % r, r)
    target = (c, c, c, c)
    z = np.array([sum(Minv[i][j] * target[j] for j in range(4)) % r
                  for i in range(4)], dtype=np.int64)
    tab = tab_np(l, r, t)
    mod = 2 * r * l
    l2 = l * l
    b = np.arange(l, dtype=np.int64)
    absum = 0.0
    sumsq = 0.0
    maxt = 0.0
    re = 0.0
    im = 0.0
    # complex tab for the phase check
    for a in range(l):
        w = (a * U[None, :] + b[:, None] * V[None, :]) % l   # (l,4)
        idx = [(l2 * z[i] + r * w[:, i]) % mod for i in range(4)]
        T = tab[idx[0]] * tab[idx[1]] * tab[idx[2]] * tab[idx[3]]
        absum += float(np.sum(T))
        sumsq += float(np.sum(T * T))
        maxt = max(maxt, float(np.max(T)))
    n = l * l
    mean = absum / n
    # exact min and max nonzero (compute logs in mpmath: values underflow float)
    dps = max(30, int(1.35 * 4.532 * t * l / 3.3219) + 25)
    mp.mp.dps = dps
    thmin = abs(theta_mp(mp.mpf(1) / r, l * t, dps))
    thmax = abs(theta_mp(mp.mpf(r - 1) / (2 * r), l * t, dps))
    log2_Smin = float(mp.log(l * l * thmin ** 4, 2))
    log2_Smax = float(mp.log(l * l * thmax ** 4, 2))
    kappa = float(np.log2(absum)) - log2_Smin
    # complex variance of the terms at z_min: E|T|^2 - |E T|^2, E|T|^2 = sumsq/n,
    # |E T|^2 = |S_V|^2 / l^4  (negligible when the sum is cancellation-free)
    log2_Eabs2 = float(np.log2(sumsq / n))
    log2_mean2 = 2.0 * (log2_Smin - 2.0 * np.log2(l))
    frac = max(1e-300, 1.0 - 2.0 ** (log2_mean2 - log2_Eabs2))
    log2_var = log2_Eabs2 + float(np.log2(frac))
    std = float(2.0 ** (0.5 * log2_var))
    # MC: estimator Shat = (l^2/N) sum_{i=1}^N T_{w_i}; Var = l^4 Var(T)/N
    # need std < Smin/2  =>  N > 4 l^4 Var(T) / Smin^2
    log2Nmc = 2.0 + 4.0 * np.log2(l) + log2_var - 2.0 * log2_Smin
    out = dict(l=l, X=X, r=r, t=t, n=n,
               log2_Smin=log2_Smin, log2_Smax=log2_Smax,
               log2_absum=float(np.log2(absum)), log2_maxt=float(np.log2(maxt)),
               mean=mean, std=std, cv=float(std / mean) if mean > 0 else 0.0,
               kappa_bits=kappa, mc_bits=log2Nmc,
               sep_rel=float(2.0 ** (log2_Smin - log2_Smax)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="scan_full.csv")
    ap.add_argument("--maxl", type=int, default=1021)
    args = ap.parse_args()

    ls = [13, 17, 29, 37, 41, 53, 61, 73, 89, 101, 127, 151, 181, 211, 251,
          307, 401, 509, 641, 809, 1021]
    ls = [l for l in ls if l <= args.maxl]
    # fixed t values and t = c/l values
    ts_fixed = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]
    cs = [0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7,
          0.8, 0.9, 1.0, 1.2, 1.5]

    rows = []
    t0 = time.time()
    for l in ls:
        ts = sorted(set(ts_fixed + [round(c / l, 6) for c in cs]))
        for t in ts:
            try:
                d = run_one(l, 2, 5, t)
                rows.append(d)
                print(f"l={l:4d} t={t:8.5f} kappa={d['kappa_bits']:7.1f} "
                      f"mc={d['mc_bits']:8.1f} cv={d['cv']:8.3f} "
                      f"log2Smin={d['log2_Smin']:8.1f}", flush=True)
            except Exception as e:
                print(f"l={l} t={t} ERROR {e}", flush=True)
        print(f"  ... {time.time()-t0:.1f}s", flush=True)

    keys = list(rows[0].keys())
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"wrote {len(rows)} rows to {args.out}")


if __name__ == "__main__":
    main()
