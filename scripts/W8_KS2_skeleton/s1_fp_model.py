#!/usr/bin/env python3
"""
S1 -- exact finite-field model of the skeleton complete sum S_V(Z) on the
r-torsion grid, and test of the zero criterion (17.3) / hyperplane recovery
of Section 21 directly over F_p (no lift, no CRT, no nodal degeneration).

Model (Kiltz Section 20.1, 20.3).  On the torsion grid Z = z/r (z in F_r^4,
r | p-1, r != l) the theta value is
     theta(y) = sum_{n in Z} (-1)^n q^{(n+1/2)^2} e^{2 pi i (n+1/2) y},
with y = l Z_i + w_i/l and q = e^{i pi tau}.  Write q = Q, e^{2 pi i y} = W.
Reducing the *coefficients* of the theta series modulo p (q -> Q in F_p^*) and
taking W in mu_r * mu_l subset F_p^* (which exists since l, r | p-1) gives an
exact F_p model:

     theta_p(W) = sum_{n=-N}^{N} (-1)^n Q^{(n+1/2)^2} W^{2n+1}  in F_p,
     W = zeta_r^{l z_i} zeta_l^{w_i},

and S_V(Z) = sum_{w in V} (-1)^{1.w} prod_i theta_p(W_i)  in F_p.
Only the truncation N is a modelling choice; the truncation error in the
archimedean model is q^{(N+1/2)^2} and in F_p it is simply the tail.
"""

import itertools
import mpmath as mp

from lib_theta import FP, primitive_root, prime_factors, is_prime, primes_upto


def theta_poly_mod_p(Qh, W, p, l, N):
    """sum_{n=-N}^{N} (-1)^n Qh^{(2n+1)^2} W^{2n+1} mod p, with W in mu_l(F_p)."""
    tot = 0
    for n in range(-N, N + 1):
        e = (2 * n + 1) ** 2
        t = pow(Qh, e, p) * pow(W, (2 * n + 1) % l, p) % p
        tot = (tot - t) % p if (n & 1) else (tot + t) % p
    return tot


class FpModel:
    def __init__(self, p, l, r, N=24, qroot_seed=3):
        self.p, self.l, self.r = p, l, r
        self.N = N
        g = primitive_root(p)
        assert (p - 1) % l == 0 and (p - 1) % r == 0, (p, l, r)
        self.zeta_l = pow(g, (p - 1) // l, p)
        self.zeta_r = pow(g, (p - 1) // r, p)
        self.Qh = pow(g, qroot_seed, p)          # q^{1/4}
        self.Q = pow(self.Qh, 4, p)              # q
        # lookup table: tab[a][b] = theta at W = zeta_r^{l a} zeta_l^{b}
        self.tab = [[theta_poly_mod_p(self.Qh,
                                      pow(self.zeta_r, (l * a) % r, p)
                                      * pow(self.zeta_l, b % l, p) % p,
                                      p, l, N)
                     for b in range(l)] for a in range(r)]

    def SV(self, Vvecs, z):
        p = self.p
        tab = self.tab
        tot = 0
        for w in Vvecs:
            term = -1 if (sum(w) & 1) else 1
            t = term
            for i in range(4):
                t = t * tab[z[i]][w[i]] % p
            tot = (tot + t) % p
        return tot

    def grid(self, Vvecs):
        r = self.r
        zs = list(itertools.product(range(r), repeat=4))
        return zs, [self.SV(Vvecs, z) for z in zs]


def plane_vectors(l, X, a0, b0):
    """V_X = span{u(X), v(X)} of (16.1) over F_l."""
    inv2 = (l + 1) // 2
    e1 = (1, 0, a0 % l, b0 % l)
    e2 = (0, 1, (-b0) % l, a0 % l)
    d1 = (inv2 % l, 0, (-a0 * inv2) % l, (-b0 * inv2) % l)
    d2 = (0, inv2 % l, (b0 * inv2) % l, (-a0 * inv2) % l)
    u = tuple((e1[i] + X * d2[i]) % l for i in range(4))
    v = tuple((e2[i] - X * d1[i]) % l for i in range(4))
    V = sorted({tuple((a * u[i] + b * v[i]) % l for i in range(4))
                for a in range(l) for b in range(l)})
    return u, v, V


def find_M(l, Vvecs):
    """Lemma 16.1: a row basis M of Lambda = {z in Z^4 : z mod l in V} with
    M M^T = l I_4, found by enumerating all z in Z^4 of norm l with z mod l in V."""
    Vset = set(Vvecs)
    R = int(l ** 0.5) + 1
    cand = []
    for z in itertools.product(range(-R, R + 1), repeat=4):
        if sum(t * t for t in z) == l and tuple(t % l for t in z) in Vset:
            cand.append(z)
    cand = sorted(set(cand))
    for quad in itertools.combinations(cand, 4):
        if all(sum(quad[i][k] * quad[j][k] for k in range(4)) == 0
               for i in range(4) for j in range(i + 1, 4)):
            return [list(q) for q in quad]
    raise RuntimeError("no M found")


def test_zero_criterion(l, r, p, a0, b0, X, N=24):
    m = FpModel(p, l, r, N=N)
    u, v, V = plane_vectors(l, X, a0, b0)
    M = find_M(l, V)
    zs, vals = m.grid(V)
    zeros_pred = {z for z in zs
                  if any(sum(M[i][k] * z[k] for k in range(4)) % r == 0
                         for i in range(4))}
    zeros_fp = {z for z, val in zip(zs, vals) if val % p == 0}
    return dict(l=l, r=r, p=p, X=X, a0=a0, b0=b0,
                n_zero_pred=len(zeros_pred), n_zero_fp=len(zeros_fp),
                agree=(zeros_fp == zeros_pred),
                missed=len(zeros_pred - zeros_fp), extra=len(zeros_fp - zeros_pred),
                n_points=r ** 4, M=M, V=V, zeros_pred=zeros_pred, zeros_fp=zeros_fp)


def a0b0(l):
    for a in range(l):
        for b in range(l):
            if (a * a + b * b + 1) % l == 0:
                return a, b
    return None
