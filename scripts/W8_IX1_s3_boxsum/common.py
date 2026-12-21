#!/usr/bin/env python3
"""Shared utilities for IX-1: S_3(e1,e2,x_R) box-sum experiments.

Conventions
-----------
E: y^2 = x^3 + A*x + B over F_p (B is the curve coefficient, called B_crv in
the report; the box bound is called `Bbox` here to avoid the clash).
All primes used for sqrt-heavy loops are p == 3 (mod 4), so sqrt(a) =
a^((p+1)/4) mod p.
"""
import math
import random

import sympy as sp


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(a, p):
    """Square root mod p (Tonelli-Shanks, any odd prime).  None if non-residue."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) // 2, p)
    while t != 1:
        i = 0
        tt = t
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        r = r * b % p
        c = b * b % p
        t = t * c % p
        m = i
    return r


def find_prime_3mod4(bits, offset=1):
    """Smallest prime p >= 2^bits + offset with p == 3 (mod 4)."""
    n = (1 << bits) + offset
    if n % 4 != 3:
        n += (3 - n % 4) % 4
    while True:
        if sp.isprime(n):
            return int(n)
        n += 4


def f(x, A, B, p):
    return (x * x % p * x + A * x + B) % p


def on_curve(x, A, B, p):
    """True iff x is the x-coordinate of an affine point on E (y=0 allowed)."""
    return legendre(f(x, A, B, p), p) >= 0


def is_qr_nonzero(x, A, B, p):
    return legendre(f(x, A, B, p), p) == 1


def S3(x1, x2, x3, A, B, p):
    """Semaev S_3(x1,x2,x3) mod p."""
    return (((x1 - x2) ** 2 % p * x3 % p * x3
             - 2 * (((x1 + x2) % p * ((x1 * x2 + A) % p) + 2 * B) % p) * x3
             + (x1 * x2 - A) ** 2 - 4 * B * (x1 + x2)) % p)


def S3_e(e1, e2, x3, A, B, p):
    """S_3 in elementary symmetric variables."""
    return (((e1 * e1 - 4 * e2) % p * x3 % p * x3
             - 2 * ((e1 * e2 + A * e1 + 2 * B) % p) * x3
             + (e2 - A) ** 2 - 4 * B * e1) % p)


def S3_u(e1, u, xR, A, B, p):
    """S_3 after u = xR*e1 - e2  (verified identity, exp1):
       S_3 = u^2 + (4 xR^2 + 2A) u - 4 f(xR) e1 + (A^2 - 4 B xR)."""
    fr = f(xR, A, B, p)
    return (u * u + (4 * xR * xR + 2 * A) * u - 4 * fr * e1 + (A * A - 4 * B * xR)) % p


def curve_xs(p, A, B):
    """List of x in [0,p) that are x-coordinates of affine points on E
    (including the 2-torsion roots f(x)=0)."""
    return [x for x in range(p) if legendre(f(x, A, B, p), p) >= 0]


def curve_points(p, A, B):
    """All affine points (x,y)."""
    pts = []
    for x in range(p):
        v = f(x, A, B, p)
        if v == 0:
            pts.append((x, 0))
        elif legendre(v, p) == 1:
            y = sqrt_mod(v, p)
            pts.append((x, y))
            pts.append((x, p - y))
    return pts


def ec_add(P, Q, A, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 == 0:
            return None
        lam = (3 * x1 * x1 + A) * pow(2 * y1, p - 2, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, p - 2, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def valid_pairs_bruteforce(p, A, B, Bbox, xR, curve_only=True):
    """All unordered pairs (x1,x2), 0<=x1<=x2<=Bbox, both on E, S3(x1,x2,xR)=0.

    Uses the quadratic in x2 for each x1 (O(Bbox) modular sqrts).
    Returns list of (x1,x2) with x1<=x2.
    """
    out = []
    on = [on_curve(x, A, B, p) for x in range(Bbox + 1)]
    xR2 = xR * xR % p
    for x1 in range(Bbox + 1):
        if curve_only and not on[x1]:
            continue
        # S3(x1,x2,xR) as quadratic in x2:
        # a*x2^2 + b*x2 + c
        a = (xR - x1) ** 2 % p
        b = (-2 * x1 * xR2 - 2 * xR * (x1 * x1 + A) - 2 * A * x1 - 4 * B) % p
        c = (x1 * x1 * xR2 - 2 * (A * x1 + 2 * B) * xR + A * A - 4 * B * x1) % p
        if a == 0:
            # degenerate: x1 == xR
            if b != 0:
                x2 = (-c * pow(b, p - 2, p)) % p
                if x2 <= Bbox and (not curve_only or on[x2]) and x2 >= x1:
                    out.append((x1, x2))
            else:
                if c == 0:
                    for x2 in range(x1, Bbox + 1):
                        if (not curve_only) or on[x2]:
                            out.append((x1, x2))
            continue
        disc = (b * b - 4 * a * c) % p
        s = sqrt_mod(disc, p)
        if s is None:
            continue
        inv2a = pow(2 * a, p - 2, p)
        for r in {(-b + s) * inv2a % p, (-b - s) * inv2a % p}:
            if r <= Bbox and r >= x1 and (not curve_only or on[r]):
                out.append((x1, r))
    return out


def count_all_box_pairs(p, A, B, Bbox, xR, e_box=False):
    """Count (e1,e2) in the lifted box [0,2Bbox]x[0,Bbox^2] with S3=0 mod p
    (no squareness / no curve membership), via the u-parametrisation.

    S3 = 0  <=>  e1 = (u^2 + c1 u + c0)/(4 f(xR))   (f(xR) != 0),
    e2 = xR e1 - u.
    Returns (count, list of (e1,e2)).
    """
    fr = f(xR, A, B, p)
    if fr == 0:
        raise ValueError("xR is a 2-torsion x-coordinate; f(xR)=0")
    inv4f = pow(4 * fr, p - 2, p)
    c1 = (4 * xR * xR + 2 * A) % p
    c0 = (A * A - 4 * B * xR) % p
    pts = []
    # e1 in [0, 2Bbox]: for each e1, solve u^2 + c1 u + c0 - 4 f e1 = 0
    for e1 in range(2 * Bbox + 1):
        cc = (c0 - 4 * fr * e1) % p
        disc = (c1 * c1 - 4 * cc) % p
        s = sqrt_mod(disc, p)
        if s is None:
            continue
        inv2 = (p + 1) // 2
        for u in {( -c1 + s) * inv2 % p, (-c1 - s) * inv2 % p}:
            e2 = (xR * e1 - u) % p
            if e2 <= Bbox * Bbox:
                pts.append((e1, e2))
    return len(pts), pts


def is_int_square(n):
    if n < 0:
        return False
    r = math.isqrt(n)
    return r * r == n


def fmt(x, nd=6):
    if isinstance(x, float):
        return f"{x:.{nd}g}"
    return str(x)
