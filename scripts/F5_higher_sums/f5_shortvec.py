#!/usr/bin/env python3
"""
F5 part 2 -- the lattice lemma in dimension 2k = 4m.

For V a maximal isotropic subspace of F_l^(2k) with the standard dot product, put
   Lambda_V = {z in Z^(2k) : z mod l in V},   L_V = l^(-1/2) Lambda_V.
L_V is integral unimodular of rank 2k.  Kiltz Lemma 16.1 asserts L_V ~ Z^(2k)
(equivalently: an orthonormal basis exists, M M^T = l I).

This script decides L_V ~ Z^(2k) by a Fincke-Pohst short-vector census:
   is there a vector of norm^2 = 1 (i.e. norm^2 = l in Lambda), and if so do
   2k mutually orthogonal ones exist?
Facts used:  L_V is odd when l is odd (l e_1 in Lambda has norm^2 l);
             rank <= 7: Hermite gamma_n < 2 forces Z^n;
             rank 8: only Z^8 and E_8, and E_8 is even, so odd => Z^8;
             rank 12: odd unimodular lattices are Z^12 and Z^4 + E_8.
"""
import random, math
from math import isqrt
from fractions import Fraction
import sympy as sp
from sympy import Matrix
import f5_lattice as F

random.seed(5)

def gso(BL, g0):
    """Gram-Schmidt data of the LLL basis (rows): bstar norms and mu"""
    b = [[Fraction(int(BL.row(i)[t])) for t in range(g0)] for i in range(g0)]
    bstar, mu, nrm = [], [[Fraction(0)] * g0 for _ in range(g0)], []
    for i in range(g0):
        v = b[i][:]
        for j in range(i):
            mu[i][j] = sum(b[i][t] * bstar[j][t] for t in range(g0)) / nrm[j]
            v = [v[t] - mu[i][j] * bstar[j][t] for t in range(g0)]
        bstar.append(v)
        nrm.append(sum(x * x for x in v))
    return b, bstar, mu, nrm

def enum_short(BL, g0, target):
    """Fincke-Pohst (exact rational bounds): all integer c with ||sum c_i b_i||^2 <= target"""
    b, bstar, mu, nrm = gso(BL, g0)
    out = []
    target = Fraction(target)

    def rec(i, c, partial):
        # partial = sum_{j>i} (c_j + sum_{k>j} mu_jk c_k)^2 * nrm_j  already accumulated
        if i < 0:
            out.append(tuple(c))
            return
        # center: c_i + sum_{j>i} mu_{j,i} c_j   (b_j = b*_j + sum_{k<j} mu_{j,k} b*_k)
        center = sum(mu[j][i] * c[j] for j in range(i + 1, g0))
        rem = target - partial
        if rem < 0:
            return
        f = rem / nrm[i]
        r = isqrt(f.numerator * f.denominator) // f.denominator + 1
        fc = math.floor(center)
        for ci in range(-fc - r - 1, -fc + r + 2):
            add = (ci + center) ** 2 * nrm[i]
            if partial + add <= target:
                c[i] = ci
                rec(i - 1, c, partial + add)
        c[i] = 0

    rec(g0 - 1, [0] * g0, Fraction(0))
    # exact filter
    res = []
    for c in out:
        v = [sum(c[i] * int(BL.row(i)[t]) for i in range(g0)) for t in range(g0)]
        if sum(x * x for x in v) <= target:
            res.append(c)
    return res

def analyse(g0, l, family, xval, target_mult=1):
    e, d = F.hyperbolic_basis(l, g0)
    A0 = F.skew_invertible(g0 // 2, l) if family == 'graph' else None
    gen = (lambda X: F.block_plane(e, d, l, X)) if family == 'block' else (lambda X: F.graph_plane(e, d, l, A0, X))
    V = gen(xval)
    B = F.lattice_basis(V, l)
    BL = F.lll_basis(B)
    G = [[sum(int(BL.row(i)[t]) * int(BL.row(j)[t]) for t in range(g0)) for j in range(g0)] for i in range(g0)]
    cs1 = enum_short(BL, g0, l)          # vectors of norm^2 <= l  (scaled norm^2 <= 1)
    cs2 = enum_short(BL, g0, 2 * l)      # <= 2l
    n1 = [c for c in cs1 if sum(c[i] * G[i][j] * c[j] for i in range(g0) for j in range(g0)) == l]
    n2 = [c for c in cs2 if sum(c[i] * G[i][j] * c[j] for i in range(g0) for j in range(g0)) == 2 * l]
    # orthogonal basis of norm-1 vectors?
    chosen = []
    for c in n1:
        if all(sum(c[i] * G[i][j] * w[j] for i in range(g0) for j in range(g0)) == 0 for w in chosen):
            chosen.append(c)
            if len(chosen) == g0:
                break
    return dict(g0=g0, l=l, family=family, x=xval, diag=[G[i][i] for i in range(g0)],
                off0=all(G[i][j] == 0 for i in range(g0) for j in range(g0) if i != j),
                num_le1=len(cs1) - 1, num_norm1=len(n1), num_norm2=len(n2), n_orth=len(chosen))

if __name__ == '__main__':
    print("=== short-vector census of L_V = l^(-1/2) Lambda_V (scaled norm^2) ===")
    print("num_norm1 = # vectors of norm^2 1; n_orth = max mutually orthogonal such; rank 2k")
    for g0 in [4, 8, 12]:
        for fam in ['block', 'graph']:
            for l in [7, 13, 17]:
                r = analyse(g0, l, fam, 3)
                print(f"g0={g0:2d} {fam:5s} l={l:2d} x=3 | diag={r['diag']} off0={r['off0']} "
                      f"#<=1={r['num_le1']} #norm1={r['num_norm1']} #norm2={r['num_norm2']} orth={r['n_orth']}")
