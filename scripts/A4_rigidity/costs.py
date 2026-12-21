#!/usr/bin/env python3
"""A4: exponent arithmetic for the L[1/2] baseline and the L[1/3] candidates.

Conventions (Zhang P3, Kiltz P5):
  n   = 3 + ceil(log2 q)          (bit length of the field / group order)
  X_n = sqrt(n * log2 n)          L_q[1/2,c] = 2^{(c+o(1)) X_n}
  Z_n = (n * (log2 n)^2)^{1/3}    L_q[1/3,c] = 2^{(c+o(1)) Z_n}
Checks: ln2*X_n ~ sqrt(ln q ln ln q); ln2*Z_n ~ (ln q)^{1/3}(ln ln q)^{2/3}.
"""
import math

def log2(x):
    return math.log(x, 2)

def X(n):
    return math.sqrt(n * log2(n))

def Z(n):
    return (n * log2(n) ** 2) ** (1 / 3)

print("=== 1. the two scales ===")
for b in (256, 384, 521):
    n = 3 + b
    print(f"b={b:4d} n={n:4d} X_n={X(n):7.2f} Z_n={Z(n):7.2f} | "
          f"2X_n={2*X(n):7.2f} sqrt12 X_n={math.sqrt(12)*X(n):7.2f} "
          f"| X_n/Z_n={X(n)/Z(n):5.2f}")

print()
print("=== 2. baseline: log2 T = kappa*u + (d/2)log2 n,  u=log2Y,  d*u = n ===")
print("   optimum u* = sqrt(n log2 n/(2 kappa)), value = 2 kappa u* = sqrt(2 kappa) X_n")
for b in (256, 384, 521):
    n = 3 + b
    for kappa in (2,):
        u = math.sqrt(n * log2(n) / (2 * kappa))
        val = 2 * kappa * u
        print(f" b={b} kappa={kappa}: u*={u:7.2f} d*={n/u:7.2f} "
              f"value={val:7.2f} = {val/X(n):5.3f} X_n")
    # Kiltz integer parametrisation: u=g*sqrt(n), d=sqrt(n)/g
    for g in (1, 2, 3):
        u = g * math.sqrt(n); d = math.sqrt(n) / g
        print(f"    g={g}: u={u:6.2f} d={d:6.2f} log2T={2*u + d/2*log2(n):7.2f}"
              f" ({(2*u + d/2*log2(n))/X(n):5.3f} X_n)")

print()
print("=== 3. constant of the AM-GM balance for various kappa ===")
for name, kappa in [("1-D digit alphabet (kappa=1, hypothetical)", 1),
                    ("Kiltz 1-D weights, kappa=2 (VERIFIED)", 2),
                    ("3-D digit alphabet, kappa=3", 3),
                    ("double/genus-2 theta, kappa=4", 4),
                    ("Zhang nodes x freqs, kappa=6 (VERIFIED)", 6)]:
    print(f"  {name:46s} constant {math.sqrt(2*kappa):6.3f} X_n")

print()
print("=== 4. mixed radix (two blocks, separate sums): sum_i sqrt(2 kappa n_i log2 n) ===")
for b in (256,):
    n = 3 + b
    for r in (1, 2, 3):
        eq = r * math.sqrt(2 * 2 * (n / r) * log2(n)) / X(n)
        print(f"  r={r}: equal split {eq:5.3f} X_n ; boundary (one block) "
              f"{math.sqrt(2*2*n*log2(n))/X(n):5.3f} X_n")
print("  (min of sum sqrt(n_i) s.t. sum n_i = n is at the boundary => no gain)")

print()
print("=== 5. 2-D chain: cost kappa(u1+u2) + (d1+d2)log2 n/2, d1 u1 + d2 u2 = n ===")
for b in (256,):
    n = 3 + b
    u = math.sqrt(n * log2(n) / 8)      # symmetric optimum, kappa=2
    d = n / (2 * u)
    val = 4 * u + d * log2(n)
    print(f"  symmetric: u={u:6.2f} d={d:6.2f} value={val:7.2f} = {val/X(n):5.3f} X_n"
          f"  (1-D baseline 2.000)")

print()
print("=== 6. 2-D box instead of the sphere (n=259) ===")
n = 259
a = math.sqrt(n)
box = (a + a) * log2(X(n))                        # a digit-box intervals + a chain intervals
sph1 = 2 * math.sqrt(n) + (a / 2) * log2(n)        # g=1 sphere: B^2 freq + a chain intervals
sphopt = 2 * X(n)
print(f"  box  = {box:7.2f} bits ({box/X(n):5.2f} X_n)")
print(f"  sphere g=1 = {sph1:7.2f} bits ({sph1/X(n):5.2f} X_n)")
print(f"  sphere opt = {sphopt:7.2f} bits (2.00 X_n)")

print()
print("=== 7. what an L[1/3] bound would need inside this cost form ===")
for b in (256, 384, 521):
    n = 3 + b
    for c in (1.0, 2.0):
        target = c * Z(n)
        umax = target / 2
        dmax = 2 * target / log2(n)
        cover = dmax * umax
        print(f" b={b} c={c}: need u<={umax:6.2f}, d<={dmax:6.2f} => d*u<={cover:8.1f} "
              f"vs n={n}  (shortfall factor {n/cover:6.2f})")

print()
print("=== 8. the AM-GM floor at n=259 (kappa=2) ===")
n = 259
for u in (5, 10, 16.1, 22.8, 32, 45, 64):
    d = n / u
    print(f"  u={u:6.1f} d={d:6.2f}  sum={2*u + d/2*log2(n):7.2f}  "
          f"max={max(2*u, d/2*log2(n)):7.2f}  X_n={X(n):5.2f}")
