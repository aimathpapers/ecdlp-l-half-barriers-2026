#!/usr/bin/env python3
"""Minimal short-Weierstrass EC arithmetic over F_p (affine), for KS-0."""


class Curve:
    def __init__(self, p, A, B):
        self.p = p
        self.A = A % p
        self.B = B % p
        self.N = None  # group order if known

    def on(self, P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x * x * x + self.A * x + self.B)) % self.p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.A) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k, P):
        if k < 0:
            return self.mul(-k, self.neg(P))
        R = None
        Q = P
        while k:
            if k & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            k >>= 1
        return R

    def points(self):
        pts = [None]
        for x in range(self.p):
            rhs = (x * x * x + self.A * x + self.B) % self.p
            if rhs == 0:
                pts.append((x, 0))
            elif pow(rhs, (self.p - 1) // 2, self.p) == 1:
                # sqrt via sympy-free Tonelli-Shanks
                y = sqrt_mod(rhs, self.p)
                pts.append((x, y))
                pts.append((x, (-y) % self.p))
        return pts


def sqrt_mod(a, p):
    """Tonelli-Shanks (p odd)."""
    a %= p
    if a == 0:
        return 0
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # factor p-1 = q*2^s
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def random_point(curve, rng):
    p = curve.p
    while True:
        x = rng.randrange(p)
        rhs = (x * x * x + curve.A * x + curve.B) % p
        if pow(rhs, (p - 1) // 2, p) == 1:
            y = sqrt_mod(rhs, p)
            return (x, y if rng.randrange(2) else (-y) % p)
