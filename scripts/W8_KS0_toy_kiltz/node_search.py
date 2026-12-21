#!/usr/bin/env python3
"""Search for auxiliary node primes b where the same integer curve
E: y^2 = x^3 + A x + B has a point of order ell (13-bit).

These give genuine finite-field nodes of the Lemma 2.1 polynomial identity
with b != p, so the phase modulus is b-1 instead of p-1.
"""
import json
import random
import sympy

import ec


def has_ell_torsion(curve, ell, rng, trials=40):
    for _ in range(trials):
        R = ec.random_point(curve, rng)
        if R is not None and curve.mul(ell, R) is None:
            return R
    return None


def search_node(A, B, ell, lo, hi, max_hits=3):
    rng = random.Random(777 + ell + lo)
    hits = []
    for b in range(lo, hi):
        if not sympy.isprime(b):
            continue
        if b == ell:
            continue
        curve = ec.Curve(b, A, B)
        R = has_ell_torsion(curve, ell, rng, trials=60)
        if R is not None:
            # R has order ell (ell prime, R != O)
            assert curve.mul(ell, R) is None
            hits.append((b, R))
            print(f"  node b={b}: found point of order {ell}: R={R}", flush=True)
            if len(hits) >= max_hits:
                break
    return hits


if __name__ == "__main__":
    # I0: ell=8191, A=1, B=-3
    hits0 = search_node(1, -3, 8191, 50000, 120000, max_hits=2)
    print("I0 hits:", [(b, R) for b, R in hits0])
    # I1: ell=8161, A=-3, B=-1
    hits1 = search_node(-3, -1, 8161, 50000, 120000, max_hits=2)
    print("I1 hits:", [(b, R) for b, R in hits1])
    with open("node_primes.json", "w") as f:
        json.dump({"I0": [(b, R) for b, R in hits0], "I1": [(b, R) for b, R in hits1]}, f, indent=1)
