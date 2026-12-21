#!/usr/bin/env python3
"""BG-TN: exact Schmidt ranks / spectra of Kiltz's digit-chain tensors (toys).

(A) rank of the corrected KS-0 phase matrix U+U^T mod odd primes (cross-check).
(B) Schmidt rank of the chirp tensor  T(w) = exp(2 pi i * (w^T U w mod m)/m)
    on the box w in {0..R-1}^s, across the cut A = first k variables.
    Compare with the maximum  min(R^|A|, R^|B|).
(C) the same for a generic random symmetric matrix mod a large prime.
(D) flattening rank of the weight factors:
      - ball factor  c^{R_nu} 1[R_nu <= H_d],  R_nu = sum_i (v_i^2 + u_i^2)
      - linear-form factor F(j(w)) (j = sum c_i w_i)
Output: rank_toy.json + printed table.
"""
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def rank_mod(A, q):
    """rank of an integer matrix mod prime q (row reduction)."""
    M = [[x % q for x in row] for row in A]
    n = len(M)
    r = 0
    for c in range(len(M[0])):
        piv = None
        for i in range(r, n):
            if M[i][c] % q:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], q - 2, q)
        M[r] = [(x * inv) % q for x in M[r]]
        for i in range(n):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % q for a, b in zip(M[i], M[r])]
        r += 1
    return r


def chirp_tensor(U, m, R, s):
    """T[w] = exp(2 pi i (w^T U w mod m)/m) on w in {0..R-1}^s; shape (R,)*s."""
    w = np.indices((R,) * s).reshape(s, -1).T.astype(np.int64)   # (R^s, s)
    q = np.einsum("ij,jk,ik->i", w, np.array(U, dtype=np.int64), w) % m
    T = np.exp(2j * np.pi * q / m).reshape((R,) * s)
    return T


def schmidt(T, k):
    """flattening across first k axes | rest; returns rank, sigma ratio."""
    s = T.ndim
    M = T.reshape(T.shape[:k] + (-1,)) if k == 0 else T.reshape(
        int(np.prod(T.shape[:k])), int(np.prod(T.shape[k:])))
    sv = np.linalg.svd(M, compute_uv=False)
    tol = sv[0] * 1e-9
    r = int((sv > tol).sum())
    return r, float(sv[0]), float(sv[r - 1]), float(sv[0] / sv[r - 1])


def main():
    Q = json.load(open(os.path.join(HERE, "qmatrix.json")))
    out = {}
    # ---------- (A) ranks of U+U^T mod odd primes ----------
    print("== (A) rank of Usym mod odd primes (corrected KS-0 form) ==")
    ranks = {}
    for iid, rec in Q.items():
        m = rec["m"]
        fac = []
        mm = m
        d = 2
        while d * d <= mm:
            if mm % d == 0:
                fac.append(d)
                while mm % d == 0:
                    mm //= d
            d += 1
        if mm > 1:
            fac.append(mm)
        odd = [p for p in fac if p != 2]
        ranks[iid] = {str(p): rank_mod(rec["Usym"], p) for p in odd}
        print(iid, "m=", m, "odd primes", odd, "ranks", ranks[iid])
    out["ranks_mod"] = ranks

    # ---------- (B) Schmidt rank of the actual chirp, R = 2, 3 ----------
    print("\n== (B) Schmidt rank of T(w)=exp(2pi i w^T U w/m) on {0..R-1}^12 ==")
    resB = {}
    for iid in ["I0", "I2"]:
        U = Q[iid]["Usym"]
        m = Q[iid]["m"]
        s = len(U)
        for R in (2, 3):
            T = chirp_tensor(U, m, R, s)
            row = []
            for k in range(1, s):
                r, smax, smin, ratio = schmidt(T, k)
                row.append(dict(k=k, rank=r, max_rank=min(R ** k, R ** (s - k)),
                                sigma_max=smax, sigma_min=smin, ratio=ratio))
            resB[f"{iid}_R{R}"] = row
            print(f"{iid} R={R}: " + ", ".join(
                f"k={e['k']}: rank {e['rank']}/{e['max_rank']} ratio {e['ratio']:.2f}" for e in row))
    out["chirp_schmidt"] = resB

    # ---------- (C) generic random symmetric matrix, large prime ----------
    print("\n== (C) generic random symmetric U mod prime N=1000003, R=3 ==")
    rng = np.random.default_rng(7)
    s = 12
    N = 1000003
    G = rng.integers(0, N, size=(s, s))
    G = ((G + G.T) // 2) % N
    T = chirp_tensor(G, N, 3, s)
    resC = []
    for k in range(1, s):
        r, smax, smin, ratio = schmidt(T, k)
        resC.append(dict(k=k, rank=r, max_rank=min(3 ** k, 3 ** (s - k)),
                         sigma_max=smax, sigma_min=smin, ratio=ratio))
        print(f"k={k}: rank {r}/{min(3 ** k, 3 ** (s - k))} ratio {ratio:.2f}")
    out["generic_chirp"] = resC

    # ---------- (D) weight-factor flattening ranks, n=16 schedule ----------
    print("\n== (D) weight factors at n=16 (d=4, g=1, H_d=1541, C=14, Y=17) ==")
    Hd, d, C, Y = 1541, 4, 14, 17
    # ball factor: R = sum over 4 rows of (v^2+w^2); cut 2 rows | 2 rows
    lim = math.isqrt(Hd)
    pair = np.zeros(Hd + 1, dtype=np.int64)
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            r = v * v + w * w
            if r <= Hd:
                pair[r] += 1
    # #distinct values of a 2-row partial sum (<= Hd) and #configs of 2 rows
    partial2 = np.convolve(pair, pair)[: Hd + 1]
    nA_ball = int(partial2.sum())          # #(v,w) pairs for 2 rows with R_A <= Hd
    nvals = int((partial2 > 0).sum())      # #distinct values of R_A (<= Hd)
    print(f"ball factor: #2-row configs with R_A<=H_d = {nA_ball} (log2 {math.log2(nA_ball):.2f}),"
          f" #distinct R_A values = {nvals}, rank <= {nvals}")
    # linear-form factor: j = sum_i c_i w_i, place values of KS0, |w_i| <= 1
    PLACE = [1, 4, 17, 17, 68, 289, 289, 1156, 4913, 4913, 19652, 83521]
    # distinct values of the partial sum over the first 6 vars, w_i in {-1,0,1}
    vals = {0}
    for c in PLACE[:6]:
        vals = {v + c * e for v in vals for e in (-1, 0, 1)}
    print(f"linear-form factor (first 6 vars, w in {{-1,0,1}}): #distinct j_A = {len(vals)}"
          f" (max possible 3^6 = {3 ** 6})")
    out["weight_factors"] = dict(
        ball_nA_configs=nA_ball, ball_distinct_values=nvals,
        linform_distinct=len(vals), linform_max=3 ** 6)

    with open(os.path.join(HERE, "rank_toy.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("\nwrote rank_toy.json")


if __name__ == "__main__":
    main()
