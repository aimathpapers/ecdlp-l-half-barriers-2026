#!/usr/bin/env python3
"""Rigidity of the shell identity: rank of span{a_j} for B = A^2+1, various h.

a_j(z) = #{(v,w) in Z^{2h}: v + A w == z (mod B), ||v||^2+||w||^2 = j},  z in (Z/B)^h.
For fixed h and B the vectors a_j (j = 0..H_h) span V <= Q^{B^h}.
This script builds the matrix by convolving the one-coordinate tables
P_z(t) = sum_j #{(v,w) in Z^2 : v+Aw = z mod B, v^2+w^2 = j} t^j,
and computes rank(V) mod a large prime.
"""
import numpy as np

P = 1000003


def one_coord(B, A, H):
    r = int(H ** 0.5) + 1
    g = np.arange(-r, r + 1)
    V, W = np.meshgrid(g, g, indexing="ij")
    V = V.ravel(); W = W.ravel()
    z = (V + A * W) % B
    j = V * V + W * W
    ok = j <= H
    tab = np.zeros((B, H + 1), dtype=np.int64)
    for zi in range(B):
        m = ok & (z == zi)
        tab[zi] = np.bincount(j[m], minlength=H + 1)[:H + 1]
    return tab


def build(B, A, h):
    H = h * (4 * B) ** 2 // 12
    tab = one_coord(B, A, H)
    nz = B ** h
    # iterate over z in (Z/B)^h as base-B codes
    codes = np.arange(nz)
    digs = np.stack([(codes // (B ** i)) % B for i in range(h)], 1)
    M = np.zeros((H + 1, nz), dtype=np.int64)
    # accumulate h-fold convolution per z (only h<=4, B^h<=625 or 4913)
    for c in range(nz):
        p = tab[digs[c, 0]].astype(np.float64)
        for i in range(1, h):
            q = tab[digs[c, i]].astype(np.float64)
            p = np.convolve(p, q)[: H + 1]
        M[:, c] = np.rint(p).astype(np.int64)
    return M, H, nz


def rank_mod(M, p=P):
    A = (M % p).astype(np.int64).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        col = A[r:, c]
        nz = np.nonzero(col)[0]
        if len(nz) == 0:
            continue
        piv = r + int(nz[0])
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        f = A[r + 1:, c].reshape(-1, 1)
        if f.any():
            A[r + 1:] = (A[r + 1:] - f * A[r]) % p
        r += 1
        if r == rows:
            break
    return r


cases = [(5, 2, 2), (5, 2, 3), (5, 2, 4), (17, 4, 2), (17, 4, 3)]
for (B, A, h) in cases:
    M, H, nz = build(B, A, h)
    rk = rank_mod(M)
    one = np.ones((1, nz), dtype=np.int64)
    rk2 = rank_mod(np.vstack([M, one]))
    print(f"B={B:3d} A={A} h={h}: H_h={H:5d} B^h={nz:5d} rank={rk:4d} "
          f"(h+1={h+1})  all-ones in span: {rk2 == rk}  "
          f"min support >= {nz - rk}  rho >= {max(0,1 - rk/nz):.4f}")
