#!/usr/bin/env python3
"""Find 13-bit prime-order ECDLP instances for KS-0.

We search short Weierstrass curves y^2 = x^3 + A x + B over prime fields F_p
with p in [2^12, 2^13), small integer A,B, and #E(F_p) = h*ell with ell a
13-bit prime (2^12 < ell < 2^13) and h in {1,2,3,4}.  Instances with h=1 give
prime-order curves; instances with h>1 are used for the Q not in <P> test
(the subgroup of order ell is still prime-order).
"""
import json
import math
import random
import sympy


def is_prime(n):
    return sympy.isprime(n)


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def count_points(A, B, p):
    # #E = p + 1 + sum_x legendre(x^3+Ax+B, p)
    tot = p + 1
    for x in range(p):
        tot += legendre((x * x * x + A * x + B) % p, p)
    return tot


def find_curve_for_ell(ell, h_targets=(1, 2, 3), A_range=range(-4, 5), B_range=range(-4, 5)):
    # search p near ell such that #E = h*ell for some small h
    lo = max(2**12 + 1, int(ell / 1.05))
    hi = min(2**13 - 1, int(ell * 1.6))
    primes = [p for p in range(lo, hi) if is_prime(p)]
    for p in primes:
        for A in A_range:
            for B in B_range:
                if (4 * A**3 + 27 * B**2) % p == 0:
                    continue
                N = count_points(A, B, p)
                if N % ell == 0 and N // ell in h_targets:
                    return p, A, B, N, N // ell
    return None


def main():
    # 13-bit primes in (4096, 8192), both residues mod 4
    primes = [q for q in range(2**12 + 1, 2**13) if is_prime(q)]
    p1 = [q for q in primes if q % 4 == 1]
    p3 = [q for q in primes if q % 4 == 3]
    print("13-bit primes:", len(primes), "mod1:", len(p1), "mod3:", len(p3))
    print("largest mod1:", p1[-5:], "largest mod3:", p3[-5:])

    # choose target ell values: mix mod 4, prefer large
    targets = [8191, 8179, 8171, 8161, 8147]
    for t in targets:
        assert is_prime(t), t
    out = []
    for ell in targets:
        r = find_curve_for_ell(ell)
        if r is None:
            print("no curve for", ell)
            continue
        p, A, B, N, h = r
        print(f"ell={ell} ({ell%4} mod 4): p={p} A={A} B={B} #E={N} = {h}*ell")
        out.append(dict(ell=ell, ell_mod4=ell % 4, p=p, A=A, B=B, N=N, h=h))
    with open("instances_raw.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", len(out), "instances")


if __name__ == "__main__":
    main()
