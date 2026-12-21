#!/usr/bin/env python3
"""IX-1 exp7: 32-bit sanity checks, timings, scaling table."""
import math
import time

import numpy as np

import common as C
from exp5_detection import T1_sum, random_targets


def icbrt(n):
    x = int(round(n ** (1 / 3)))
    while (x + 1) ** 3 <= n:
        x += 1
    while x ** 3 > n:
        x -= 1
    return x


print("== identity at p ~ 2^32 (random points) ==")
p32 = C.find_prime_3mod4(32)
A, Bc = 3, 5
rng = np.random.default_rng(11)
ok1 = ok2 = 0
for _ in range(200):
    x1 = int(rng.integers(0, p32))
    x2 = int(rng.integers(0, p32))
    xR = int(rng.integers(0, p32))
    e1 = (x1 + x2) % p32
    e2 = (x1 * x2) % p32
    v1 = C.S3(x1, x2, xR, A, Bc, p32)
    v2 = C.S3_e(e1, e2, xR, A, Bc, p32)
    u = (xR * e1 - e2) % p32
    v3 = C.S3_u(e1, u, xR, A, Bc, p32)
    ok1 += (v1 == v2)
    ok2 += (v1 == v3)
print(f"p={p32}: S3==S3_e on {ok1}/200, S3==S3_u on {ok2}/200")

print("\n== 32-bit brute force at B = floor(p^(1/3)) ==")
B = icbrt(p32)
targets = random_targets(p32, A, Bc, 20, rng)
t0 = time.time()
Ns = [len(C.valid_pairs_bruteforce(p32, A, Bc, B, x, curve_only=True)) for x in targets]
dt = time.time() - t0
on_in_box = sum(1 for x in range(B + 1) if C.on_curve(x, A, Bc, p32))
print(f"p={p32} B={B} (B^3={B**3}, p/B^3={p32/B**3:.3f}) #on-curve x in [0,B]={on_in_box} "
      f"mean N over {len(targets)} targets={np.mean(Ns):.4f} "
      f"pred B^2/(2p)={B*B/(2*p32):.2e}  time={dt:.3f}s ({dt/len(targets)*1000:.2f} ms/target)")

print("\n== timings: brute force O(B) vs direct T1 box sum O(B^3) ==")
for bits in [12, 15, 18, 20]:
    p = C.find_prime_3mod4(bits)
    B = icbrt(p)
    tg = random_targets(p, A, Bc, 20, rng)
    t0 = time.time()
    for x in tg:
        C.valid_pairs_bruteforce(p, A, Bc, B, x, curve_only=True)
    tb = (time.time() - t0) / len(tg)
    nT = 20 if B <= 32 else (5 if B <= 64 else 2)
    t0 = time.time()
    for x in tg[:nT]:
        T1_sum(p, A, Bc, B, x)
    tt = (time.time() - t0) / nT
    print(f"bits={bits} p={p} B={B}: brute={tb*1000:.2f} ms/target  "
          f"T1_direct={tt*1000:.1f} ms/target  (box size 2B^3={2*B**3})")

print("\n== scaling table at B = floor(p^(1/3)) ==")
print("bits        p        B   log2B   q~8B^2  0.4q   p/B   box=2B^3  B^2")
for bits in [12, 15, 18, 20, 24, 28, 32]:
    p = C.find_prime_3mod4(bits)
    B = icbrt(p)
    q = 1
    while q <= 8 * B * B:
        q *= 2
    print(f"{bits:4d} {p:10d} {B:5d} {math.log2(B):7.2f} {q:9d} {0.4*q:7.0f} "
          f"{p/B:7.1f} {2*B**3:10d} {B*B:9d}")
