#!/usr/bin/env python3
"""Cross-checks: (i) valid pairs == image points with S3=0;
(ii) T1 computed two ways (2-D box sum vs u-parametrisation);
(iii) E[N] exact over all curve targets."""
import numpy as np

import common as C
from exp5_detection import T1_sum


def image_set(B):
    S = set()
    for x1 in range(B + 1):
        for x2 in range(x1, B + 1):
            S.add((x1 + x2, x1 * x2))
    return S


print("== (i) valid pairs == image points with S3_e=0 ==")
for p, B, A, Bc in [(4099, 16, 3, 5), (32771, 32, 3, 5), (101, 8, 2, 3)]:
    Im = image_set(B)
    rng = np.random.default_rng(5)
    bad = 0
    tested = 0
    for _ in range(200):
        x = int(rng.integers(0, p))
        v = C.f(x, A, Bc, p)
        if v == 0 or C.legendre(v, p) != 1:
            continue
        tested += 1
        N1 = len(C.valid_pairs_bruteforce(p, A, Bc, B, x, curve_only=True))
        N2 = sum(1 for (e1, e2) in Im if C.S3_e(e1, e2, x, A, Bc, p) == 0)
        if N1 != N2:
            bad += 1
    print(f"p={p} B={B}: targets={tested}, mismatches={bad}")

print("\n== (ii) T1 two ways ==")
p, B, A, Bc = 4099, 16, 3, 5
rng = np.random.default_rng(6)
for _ in range(5):
    xR = int(rng.integers(0, p))
    if C.f(xR, A, Bc, p) == 0 or C.legendre(C.f(xR, A, Bc, p), p) != 1:
        continue
    direct = T1_sum(p, A, Bc, B, xR)
    # u-parametrisation: e2 = xR*e1 - u
    e1 = np.arange(2 * B + 1, dtype=np.int64)
    e2 = np.arange(B * B + 1, dtype=np.int64)
    U = (xR * e1[:, None] - e2[None, :]) % p
    E1 = np.broadcast_to(e1[:, None], U.shape) % p
    S = (U * U + (4 * xR * xR + 2 * A) * U - 4 * C.f(xR, A, Bc, p) * E1
         + (A * A - 4 * Bc * xR)) % p
    viau = np.exp(2j * np.pi * S / p).sum()
    print(f"xR={xR}: |direct|={abs(direct):.6f} |via u|={abs(viau):.6f} "
          f"diff={abs(direct-viau):.2e}")

print("\n== (iii) exact mean N over all curve targets, p=4099 B=16 ==")
p, B, A, Bc = 4099, 16, 3, 5
xs = C.curve_xs(p, A, Bc)
tot = 0
for xR in xs:
    tot += len(C.valid_pairs_bruteforce(p, A, Bc, B, xR, curve_only=True))
on_in_box = sum(1 for x in range(B + 1) if C.on_curve(x, A, Bc, p))
print(f"#on-curve x in [0,B] = {on_in_box} (expected ~{(B+1)/2:.1f}); "
      f"#on-curve x in F_p = {len(xs)}")
print(f"mean N = {tot/len(xs):.5f}  (naive B^2/(2p)={B*B/(2*p):.5f})")
