#!/usr/bin/env python3
"""Second pass: find h=1 curves for more 13-bit primes and h=2 curves for Q not in <P>."""
import json, sympy

def is_prime(n): return sympy.isprime(n)

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def count_points(A, B, p):
    tot = p + 1
    for x in range(p):
        tot += legendre((x*x*x + A*x + B) % p, p)
    return tot

def search(ell, h, width=0.08):
    center = h * ell
    lo = max(2**12 + 1, int(center * (1 - width)))
    hi = int(center * (1 + width))
    primes = [p for p in range(lo, hi + 1) if is_prime(p)]
    for p in primes:
        for A in range(-3, 4):
            for B in range(-3, 4):
                if (4*A**3 + 27*B**2) % p == 0: continue
                N = count_points(A, B, p)
                if N == h * ell:
                    return p, A, B, N
    return None

out = []
for ell in [8101, 8089, 8081, 8167, 8171]:
    r = search(ell, 1)
    print("h=1", ell, r)
    if r: out.append(dict(ell=ell, h=1, p=r[0], A=r[1], B=r[2], N=r[3], ell_mod4=ell%4))
for ell in [8191, 8161, 8179, 8101]:
    r = search(ell, 2, width=0.03)
    print("h=2", ell, r)
    if r: out.append(dict(ell=ell, h=2, p=r[0], A=r[1], B=r[2], N=r[3], ell_mod4=ell%4))
with open("instances_raw2.json", "w") as f: json.dump(out, f, indent=1)
print("saved", len(out))
