#!/usr/bin/env python3
"""IX-1 exp8: partial-frequency detection curve.

For each target x_R, the ordered-pair histogram gives
   S_K(x_R) = (1/p) sum_{t=0}^{K-1} T(t) = (1/p) sum_{pairs} D_K(S3(pair)),
where D_K(v) = sum_{t<K} e_p(t v) is the Dirichlet kernel (D_K(0)=K).
We measure AUC(N>0 vs N=0) and corr(Re S_K, N) as a function of K.

Model: T(t) = N_ord + noise (each zero pair contributes 1 to every T(t)),
noise magnitude ~ sqrt(M), so S_K = (K/p) N_ord + (M/p) + O(sqrt(K M)/p).
Detection needs K ~ M/N^2 ~ B^2/4; the exact count needs K ~ p.
"""
import numpy as np

import common as C


def auc(pos, neg):
    if len(pos) == 0 or len(neg) == 0:
        return float('nan')
    pos = np.asarray(pos)
    neg = np.asarray(neg)
    gt = np.sum(pos[:, None] > neg[None, :])
    eq = np.sum(pos[:, None] == neg[None, :])
    return (gt + 0.5 * eq) / (len(pos) * len(neg))


def run(p, Bbox, T, seed=1):
    A, Bc = 3, 5
    rng = np.random.default_rng(seed)
    xs = C.curve_xs(p, A, Bc)
    xs = [x for x in xs if C.f(x, A, Bc, p) != 0]
    targets = [xs[int(rng.integers(0, len(xs)))] for _ in range(T)]
    on = [C.on_curve(x, A, Bc, p) for x in range(Bbox + 1)]
    xsb = [x for x in range(Bbox + 1) if on[x]]
    # all ordered on-curve pairs in the box
    pairs = [(x1, x2) for x1 in xsb for x2 in xsb]
    M = len(pairs)
    Ns = []
    V = []
    for xR in targets:
        Ns.append(len(C.valid_pairs_bruteforce(p, A, Bc, Bbox, xR, curve_only=True)))
        V.append([C.S3(x1, x2, xR, A, Bc, p) for (x1, x2) in pairs])
    Ns = np.array(Ns)
    V = np.array(V, dtype=np.int64)  # T x M
    N_ord = 2 * Ns  # generic pairs come in both orders; diagonal negligible
    Ks = [1, Bbox * Bbox // 8, Bbox * Bbox // 4, Bbox * Bbox // 2, Bbox * Bbox,
          2 * Bbox * Bbox, 4 * Bbox * Bbox, 16 * Bbox * Bbox, p // 8, p // 4,
          p // 2, p - 1]
    print(f"p={p} B={Bbox} T={T} M={M} #(N>0)={np.sum(Ns>0)}")
    print("   K        K/p     K/B^2    AUC(Re S_K)  corr(Re S_K,N)")
    for K in Ks:
        if K >= p:
            K = p - 1
        # Dirichlet kernel D_K(v) = sum_{t=0}^{K-1} e_p(tv)
        ph = 2j * np.pi * V / p
        # v==0 -> K ; else (1 - e_p(Kv))/(1 - e_p(v))
        num = 1 - np.exp(K * ph)
        den = 1 - np.exp(ph)
        D = np.where(V == 0, K, num / np.where(V == 0, 1, den))
        S = D.sum(axis=1) / p
        pos = Ns > 0
        a = auc(S.real[pos], S.real[~pos])
        r = np.corrcoef(S.real, Ns)[0, 1]
        print(f"{K:7d}  {K/p:7.4f}  {K/(Bbox*Bbox):7.3f}   {a:8.3f}      {r:+.3f}")


if __name__ == "__main__":
    run(C.find_prime_3mod4(12), 16, 600, seed=3)
    run(C.find_prime_3mod4(15), 32, 400, seed=4)
