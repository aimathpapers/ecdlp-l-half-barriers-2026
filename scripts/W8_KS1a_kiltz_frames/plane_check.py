#!/usr/bin/env python3
"""Check Kiltz 2612.03048v1 Sec.23.1: deterministic a0^2+b0^2=-1 in F_l.

Reimplements the l=3 mod 4 doubling construction exactly as printed
(F_{l^2}=F_l[i], z=i, c=N(1+z), z <- (1+z)/sqrt(c) while c is a square,
then a0+b0 i = (1+z)/sqrt(-c)) and checks:
  (a) every step keeps N(z)=1 and squares to the previous z;
  (b) the loop terminates in <= log2(l+1) steps;
  (c) the output satisfies a0^2+b0^2=-1 mod l;
  (d) the l=1 mod 4 branch (b0=0, a0^2=-1) via Tonelli-Shanks.
Also checks the Sec.16 pairing identities e_i.d_i=1, all others 0,
and isotropy of V_X (used by 23.1/23.2).
"""
import json, sys

def is_prime(n):
    """Miller-Rabin, deterministic for n < 2^64 (bases 2,3,5,7,11,13,17)."""
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def is_sq(a, p):
    a %= p
    if a == 0: return True
    return pow(a, (p - 1) // 2, p) == 1

def sqrt_mod_p(a, p):
    """Tonelli-Shanks; deterministic for our tiny primes."""
    a %= p
    if a == 0: return 0
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while is_sq(z, p): z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r

class Fp2:
    """F_p[i]/(i^2+1); elements (a,b) = a+bi."""
    def __init__(self, p): self.p = p
    def mul(self, x, y):
        p = self.p
        return ((x[0]*y[0] - x[1]*y[1]) % p, (x[0]*y[1] + x[1]*y[0]) % p)
    def add(self, x, y): return ((x[0]+y[0]) % self.p, (x[1]+y[1]) % self.p)
    def conj(self, x): return (x[0], (-x[1]) % self.p)
    def norm(self, x): return (x[0]*x[0] + x[1]*x[1]) % self.p
    def inv(self, x):
        n = self.norm(x); return (x[0]*pow(n, -1, self.p) % self.p, (-x[1])*pow(n, -1, self.p) % self.p)

def plane_3mod4(l):
    F = Fp2(l)
    z = (0, 1)
    steps = 0
    trace = []
    while True:
        c = F.norm(F.add((1, 0), z))          # c = N(1+z)
        assert c != 0, "c=0"
        if is_sq(c, l):
            s = sqrt_mod_p(c, l)               # sqrt(c) in F_l
            znew = F.mul(F.add((1, 0), z), (pow(s, -1, l), 0))   # (1+z)/sqrt(c)
            assert F.norm(znew) == 1
            assert F.mul(znew, znew) == z
            z, steps = znew, steps + 1
            trace.append(("double", steps))
            if steps > 200: raise RuntimeError("no termination")
        else:
            mc = (-c) % l
            assert is_sq(mc, l), "-c not square"
            s = sqrt_mod_p(mc, l)
            a0b0 = F.mul(F.add((1, 0), z), (pow(s, -1, l), 0))  # (1+z)/sqrt(-c)
            a0, b0 = a0b0
            assert F.norm(a0b0) == l - 1
            assert (a0*a0 + b0*b0) % l == l - 1
            return a0, b0, steps, trace

def plane_1mod4(l):
    r = sqrt_mod_p(l - 1, l)
    assert r*r % l == l - 1
    return r, 0, 0, []

def pairings(l, a0, b0):
    """Sec.16 vectors; return the 4x4 Gram matrix mod l."""
    inv2 = pow(2, -1, l)
    e1 = (1, 0, a0, b0)
    e2 = (0, 1, -b0 % l, a0)
    d1 = (inv2, 0, (-a0) * inv2 % l, (-b0) * inv2 % l)
    d2 = (0, inv2, b0 * inv2 % l, (-a0) * inv2 % l)
    vs = [e1, e2, d1, d2]
    G = [[sum(x*y for x, y in zip(vs[i], vs[j])) % l for j in range(4)] for i in range(4)]
    return G, vs

def check_plane_isotropy(l, a0, b0, X):
    G, (e1, e2, d1, d2) = pairings(l, a0, b0)
    u = tuple((e1[k] + X * d2[k]) % l for k in range(4))
    v = tuple((e2[k] - X * d1[k]) % l for k in range(4))
    dot = lambda x, y: sum(a*b for a, b in zip(x, y)) % l
    return dict(uu=dot(u, u), uv=dot(u, v), vv=dot(v, v))

out = {"sec23_1": [], "pairing_matrix_sample": None, "isotropy_sample": None}
for l in [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131]:
    if l % 4 == 1:
        a0, b0, st, tr = plane_1mod4(l)
        out["sec23_1"].append(dict(l=l, case="1mod4", a0=a0, b0=b0, steps=st,
                                   check=(a0*a0 + b0*b0) % l == l - 1))
    else:
        a0, b0, st, tr = plane_3mod4(l)
        out["sec23_1"].append(dict(l=l, case="3mod4", a0=a0, b0=b0, steps=st,
                                   log2_l1=(l + 1).bit_length(),
                                   check=(a0*a0 + b0*b0) % l == l - 1))

# larger primes of both classes: just the 3 mod 4 branch termination bound
import random
random.seed(0)
big = []
for _ in range(40):
    l = random.getrandbits(60) | 1
    while not is_prime(l) or l % 4 != 3:
        l = random.getrandbits(60) | 1
    a0, b0, st, tr = plane_3mod4(l)
    big.append(dict(l_bits=l.bit_length(), steps=st, ok=(a0*a0 + b0*b0) % l == l - 1))
out["sec23_1_big_3mod4"] = big

l = 101
a0, b0, _, _ = plane_1mod4(l)
G, _ = pairings(l, a0, b0)
out["pairing_matrix_sample"] = dict(l=l, a0=a0, b0=b0, G=G)
out["isotropy_sample"] = {str(X): check_plane_isotropy(l, a0, b0, X) for X in [0, 1, 2, 5, 100]}

json.dump(out, open(__file__.rsplit("/", 1)[0] + "/plane_check.json", "w"), indent=1)
print(json.dumps({k: (v if k != "sec23_1_big_3mod4" else
                      dict(n=len(v), all_ok=all(r["ok"] for r in v),
                           max_steps_over_bits=max(r["steps"] / r["l_bits"] for r in v)))
                  for k, v in out.items()}, indent=1)[:3000])
