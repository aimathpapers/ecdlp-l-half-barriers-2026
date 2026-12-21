#!/usr/bin/env python3
"""IX-1 exp3: the integer-squareness constraint and its Fourier cost.

We ask whether  sigma(e1,e2) = 1_{e1^2 - 4 e2 is an integer square}
on the lifted box 0<=e1<=2B, 0<=e2<=B^2  can be written as a short sum of
quadratic phases  e_q(k (e1^2-4e2)),  q > 8 B^2  (so n=e1^2-4e2 in
[-4B^2,4B^2] never wraps).

Such a representation is exactly the DFT of the 1-D square indicator
    g(n) = 1_{n = s^2, 0 <= s <= 2B},  n in Z/q.
This script measures:
  (1) the DFT coefficients |G(k)| (flatness, participation ratio);
  (2) the number of frequencies with |G(k)| >= alpha * max;
  (3) best-K-term approximation errors (l2 relative and l_inf) vs K/q;
  (4) the failure of the "one large-modulus character" trick:
      sum_{e1,e2,s} e_q(e1^2-4e2-s^2)  !=  q * #solutions;
  (5) verification that the Lagrange-multiplier sum over t=0..q-1
      does recover the count (and the phase is cubic in (t,e1,e2,s)).
"""
import numpy as np

import common as C


def square_indicator_1d(B, q):
    g = np.zeros(q, dtype=np.float64)
    for s in range(0, 2 * B + 1):
        g[(s * s) % q] = 1.0
    return g


print("== (1)-(3) DFT of the square indicator on Z/q, q = next power of 2 > 8B^2 ==")
for B in [8, 16, 32, 64, 128]:
    q = 1
    while q <= 8 * B * B:
        q *= 2
    g = square_indicator_1d(B, q)
    M = int(g.sum())
    G = np.fft.fft(g) / q          # G[k] = (1/q) sum_n g(n) e_q(-kn)
    mag = np.abs(G)
    mx = mag.max()
    energy = np.sum(mag ** 2)
    pr = energy ** 2 / np.sum(mag ** 4)
    frac_half = np.mean(mag >= 0.5 * mx)
    frac_tenth = np.mean(mag >= 0.1 * mx)
    # best-K approximation errors
    order = np.argsort(-(mag ** 2))
    Gs = G[order]
    # l2 relative error of top-K truncation: sum_{k not in K} |G|^2 / sum |G|^2
    cum = np.cumsum(mag[order] ** 2)
    # l_inf error for a few K: reconstruct g_K = sum_{k in K} G[k] e_q(kn)
    idx = np.arange(q)
    linf = {}
    for frac in [0.25, 0.5, 0.75, 0.9]:
        K = int(frac * q)
        # inverse DFT of truncated spectrum
        Gtr = np.zeros_like(G)
        Gtr[order[:K]] = G[order[:K]]
        gtr = np.fft.ifft(Gtr) * q    # inverse of our normalized transform
        err = np.max(np.abs(g - gtr))
        linf[frac] = err
    # K needed for l2 relative error 0.5 (squared error 0.25) and 0.1
    K25 = int(np.searchsorted(cum, 0.75 * energy)) + 1
    K90 = int(np.searchsorted(cum, 0.90 * energy)) + 1
    print(f"B={B:3d} q={q:6d} #squares={M:4d} max|G|={mx:.4e} "
          f"mean|G|={mag.mean():.4e} 1/sqrt(q)={1/np.sqrt(q):.4e} "
          f"PR={pr:8.1f} PR/q={pr/q:.4f} frac(|G|>=.5max)={frac_half:.3f} "
          f"frac(|G|>=.1max)={frac_tenth:.3f}")
    print(f"        K for 75% energy: {K25}/{q} = {K25/q:.3f}; "
          f"K for 90% energy: {K90}/{q} = {K90/q:.3f}; "
          f"l_inf errors at K/q=0.25,0.5,0.75,0.9: "
          f"{linf[0.25]:.3f}, {linf[0.5]:.3f}, {linf[0.75]:.3f}, {linf[0.9]:.3f}")
    # error restricted to n values actually attained in the lifted box
    if B <= 32:
        attained = set()
        for e1 in range(2 * B + 1):
            for e2 in range(B * B + 1):
                attained.add((e1 * e1 - 4 * e2) % q)
        att = np.array(sorted(attained))
        vals = []
        for frac in [0.25, 0.5, 0.75, 0.9]:
            K = int(frac * q)
            Gtr = np.zeros_like(G)
            Gtr[order[:K]] = G[order[:K]]
            gtr = np.fft.ifft(Gtr) * q
            vals.append(float(np.max(np.abs(g[att] - gtr[att]))))
        print(f"        box-attained n ({len(att)} values): l_inf errors at "
              f"K/q=.25,.5,.75,.9: {vals[0]:.3f}, {vals[1]:.3f}, "
              f"{vals[2]:.3f}, {vals[3]:.3f}")

print("\n== (4) 'one large-modulus character' does NOT count solutions ==")
for B in [4, 8, 16]:
    q = 1
    while q <= 8 * B * B:
        q *= 2
    # count triples (e1,e2,s) in [0,2B]x[0,B^2]x[0,2B] with e1^2-4e2-s^2=0
    cnt = 0
    for e1 in range(2 * B + 1):
        for s in range(2 * B + 1):
            n = e1 * e1 - s * s
            if n % 4 == 0:
                e2 = n // 4
                if 0 <= e2 <= B * B:
                    cnt += 1
    # S = sum_{e1,e2,s} e_q(e1^2 - 4e2 - s^2)
    e1v = np.arange(2 * B + 1)
    e2v = np.arange(B * B + 1)
    sv = np.arange(2 * B + 1)
    # factorised: (sum e_q(e1^2)) * (sum e_q(-4e2)) * (sum e_q(-s^2))
    a = np.sum(np.exp(2j * np.pi * (e1v ** 2) / q))
    b = np.sum(np.exp(2j * np.pi * (-4 * e2v) / q))
    c = np.sum(np.exp(2j * np.pi * (-(sv ** 2)) / q))
    S = a * b * c
    print(f"B={B:3d} q={q:6d}: #solutions={cnt:6d}  q*#sol={q*cnt:.6e}  "
          f"|S|={abs(S):.6e}  S/(q*#sol)={S/(q*cnt):.4f}  "
          f"(|S| is O(q^{1.5})={q**1.5:.3e})")

print("\n== (5) Lagrange-multiplier sum over t=0..q-1 recovers the count ==")
B = 4
q = 1
while q <= 8 * B * B:
    q *= 2
cnt = 0
for e1 in range(2 * B + 1):
    for s in range(2 * B + 1):
        n = e1 * e1 - s * s
        if n % 4 == 0 and 0 <= n // 4 <= B * B:
            cnt += 1
# sum_t sum_{box} e_q(t (e1^2-4e2-s^2)) / q
tot = 0.0 + 0.0j
e1v = np.arange(2 * B + 1)
e2v = np.arange(B * B + 1)
sv = np.arange(2 * B + 1)
P = None
# build P[e1,e2,s] = e1^2-4e2-s^2 mod q (small)
vals = ((e1v[:, None, None] ** 2 - 4 * e2v[None, :, None] - sv[None, None, :] ** 2) % q).astype(np.int64)
for t in range(q):
    tot += np.sum(np.exp(2j * np.pi * t * vals / q))
tot /= q
print(f"B={B} q={q}: (1/q) sum_t sum_box e_q(tP) = {tot.real:.3f} (imag {tot.imag:.2e}), "
      f"true count={cnt}  -> equal: {abs(tot - cnt) < 1e-6}")
print("phase t*P(t,e1,e2,s) = t*e1^2 - 4 t e2 - t s^2 is degree 3 in (t,e1,e2,s)")
