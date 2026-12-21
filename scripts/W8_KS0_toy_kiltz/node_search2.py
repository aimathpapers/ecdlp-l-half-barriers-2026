#!/usr/bin/env python3
"""More node primes for I0, I2, I4."""
import json, random, sympy
import ec

def search_node(A, B, ell, lo, hi, max_hits=2, trials=15):
    rng = random.Random(999 + ell + lo)
    hits = []
    for b in range(lo, hi):
        if not sympy.isprime(b) or b == ell:
            continue
        curve = ec.Curve(b, A, B)
        for _ in range(trials):
            R = ec.random_point(curve, rng)
            if R is not None and curve.mul(ell, R) is None:
                hits.append((b, R))
                print(f"  ell={ell} b={b} R={R}", flush=True)
                break
        if len(hits) >= max_hits:
            break
    return hits

out = {}
out["I0"] = search_node(1, -3, 8191, 120000, 260000, max_hits=2, trials=15)
out["I2"] = search_node(-3, -1, 8171, 120000, 260000, max_hits=2, trials=15)
out["I4"] = search_node(2, 3, 8179, 120000, 260000, max_hits=2, trials=15)
with open("node_primes2.json", "w") as f:
    json.dump(out, f, indent=1)
print("saved", {k: len(v) for k, v in out.items()})
