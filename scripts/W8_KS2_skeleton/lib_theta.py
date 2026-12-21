#!/usr/bin/env python3
"""
lib_theta.py -- finite-field (characteristic p) theta model of Kiltz's
complete sum S_V(Z), for the KS-2 skeleton study.

Definitions follow Kiltz 2612.03048v1 Section 20.1 and 20.3:
  - E: y^2 = x^3 + a x + b over F_p, p odd prime, l | p-1, l != p, l odd.
  - mu_l = <zeta> subset F_p^*, zeta = g^((p-1)/l), g a primitive root.
  - theta(y) = sum_{n in Z} (-1)^n q^{(n+1/2)^2} w^{2n+1},   q = e^{i pi tau}, w = e^{2 pi i y}
    truncated to |n| <= N.  In F_p: Q = iota(q) in F_p^*, W = iota(w) in mu_p (p-th root of
    unity in F_p^2 if p != 1 mod p ... we only use the *values* on the torsion grid, which
    are powers of a p-th root of unity; we keep them symbolically as exponents of a formal
    p-th root, i.e. the model is the ring Z[zeta_p] reduced modulo p -- see report.md
    section 2.2: the finite-field reduction is of the *coefficients* of the theta series
    in the torsion coordinates, so only Q = iota(q) and the character values in mu_l live
    in F_p; the w^{2n+1} are handled as characters on the l-torsion grid.)

Concretely, on the l-torsion grid Z in E[l]^4 (i.e. Z_i in (1/l)Z), write
    y = l Z = w.l.o.g. 1/l  ->  w^{2n+1} = zeta^{2n+1}
and on the r-torsion grid (r | p-1, r != l) with Z = z/r:
    y = l Z = l z / r  ->  w = zeta^{l z}  (zeta primitive l-th root).
The complete sum of Kiltz (17.2)/(20.1) is
    S_V(Z) = sum_{w in V} (-1)^{1.w} prod_i theta(l Z_i + w_i/l)        (20.1)/(K14)
with V = span{u, v} subset F_l^4 the isotropic plane of (16.1).

We evaluate S_V exactly in F_p (no floating point) and compare with the complex value
(mpmath) to confirm the model.
"""

import itertools
import mpmath as mp


# ---------------------------------------------------------------- finite field

class FP:
    """Prime field F_p with a chosen primitive root g and l-th root zeta."""

    def __init__(self, p, l, g=None):
        self.p, self.l = p, l
        if g is None:
            g = primitive_root(p)
        self.g = g
        assert (p - 1) % l == 0
        self.zeta = pow(g, (p - 1) // l, p)          # primitive l-th root of unity
        assert pow(self.zeta, l, p) == 1 and self.zeta != 1

    def add(self, a, b):
        return (a + b) % self.p

    def mul(self, a, b):
        return (a * b) % self.p

    def inv(self, a):
        return pow(a, self.p - 2, self.p)

    def pow(self, a, e):
        return pow(a, e % (self.p - 1), self.p)

    def neg(self, a):
        return (-a) % self.p


def primitive_root(p):
    if p == 2:
        return 1
    fac = prime_factors(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fac):
            return g
    raise RuntimeError("no primitive root")


def prime_factors(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def primes_upto(n):
    return [x for x in range(2, n + 1) if is_prime(x)]


# ---------------------------------------------------------------- finite-field theta

def theta_fp(field, Q, W, N):
    """theta(y) mod p = sum_{n=-N}^{N} (-1)^n Q^{(n+1/2)^2} W^{2n+1} mod p.

    Q = iota(q) in F_p^*, W = iota(w) in mu_l subset F_p^*.
    (n+1/2)^2 = (2n+1)^2/4; we need a square root of Q: Qh = iota(q^{1/2}).
    Pass Qh = iota(q^{1/4}) so that Q^{(n+1/2)^2} = Qh^{(2n+1)^2}.
    """
    p = field.p
    Qh = Q
    tot = 0
    for n in range(-N, N + 1):
        e = (2 * n + 1) ** 2
        term = pow(Qh, e, p) * pow(W, (2 * n + 1) % (field.l), p) % p
        if n % 2:
            tot -= term
        else:
            tot += term
    return tot % p


def theta_complex(y, tau, N=30):
    """theta(y) = sum_n (-1)^n exp(i pi tau (n+1/2)^2 + 2 pi i (n+1/2) y)."""
    s = mp.mpc(0)
    for n in range(-N, N + 1):
        s += ((-1) ** n) * mp.exp(1j * mp.pi * tau * (n + mp.mpf(1) / 2) ** 2
                                  + 2j * mp.pi * (n + mp.mpf(1) / 2) * y)
    return s
