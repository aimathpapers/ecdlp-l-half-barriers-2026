#!/usr/bin/env python3
"""IX-1 exp2: the lifted region.

Map Phi(x1,x2) = (e1,e2) = (x1+x2, x1*x2) on the integer square [0,B]^2.

Checks:
  (A) exact image characterisation, count = B(B+1)/2 (unordered pairs);
  (B) the box 0<=e1<=2B, 0<=e2<=B^2 + squareness is strictly larger than the
      image (explicit witnesses);
  (C) coordinates (e1,s) with s = x1-x2: the image is the triangle
      0<=s<=min(e1, 2B-e1), s == e1 (mod 2);
  (D) rectangle structure: rank of the region indicator matrix, number of
      distinct rows, a fooling set of size 2B+1 (non-negative rectangle cover
      needs >= 2B+1), greedy disjoint rectangle count;
  (E) m=4 splitting density: number of split triples (e1,e2,e3) in the box
      vs box volume.
"""
import math

import numpy as np

import common as C


def image_set(B):
    S = set()
    for x1 in range(B + 1):
        for x2 in range(x1, B + 1):
            S.add((x1 + x2, x1 * x2))
    return S


def char_set(B):
    """Exact characterisation of the image (see report eq. (R))."""
    S = set()
    for e1 in range(2 * B + 1):
        lo = max(0, B * (e1 - B))
        hi = (e1 * e1) // 4
        for e2 in range(lo, hi + 1):
            n = e1 * e1 - 4 * e2
            if n < 0:
                continue
            s = math.isqrt(n)
            if s * s == n and (s - e1) % 2 == 0:
                S.add((e1, e2))
    return S


def box_square_set(B):
    """{0<=e1<=2B, 0<=e2<=B^2, e1^2-4e2 = s^2, s<=2B, parity}."""
    S = set()
    for e1 in range(2 * B + 1):
        for e2 in range(0, B * B + 1):
            n = e1 * e1 - 4 * e2
            if n < 0:
                continue
            s = math.isqrt(n)
            if s * s == n and s <= 2 * B and (s - e1) % 2 == 0:
                S.add((e1, e2))
    return S


print("== (A) image = characterisation ==")
for B in [4, 8, 16, 32]:
    I = image_set(B)
    Ch = char_set(B)
    print(f"B={B:3d}: |image|={len(I):5d}  (B+1)(B+2)/2={(B+1)*(B+2)//2:5d}  "
          f"|char|={len(Ch):5d}  equal={I == Ch}")

print("\n== (B) box+squareness is strictly larger than the image ==")
for B in [4, 8, 16, 32]:
    I = image_set(B)
    BS = box_square_set(B)
    extra = sorted(BS - I)
    print(f"B={B:3d}: |image|={len(I):5d} |box&square|={len(BS):5d} "
          f"extras={len(extra):5d} ratio={len(BS)/len(I):.3f} "
          f"example_extra={extra[0] if extra else None}")
    if extra:
        e1, e2 = extra[0]
        n = e1 * e1 - 4 * e2
        s = math.isqrt(n)
        x1, x2 = (e1 - s) // 2, (e1 + s) // 2
        print(f"        witness e1={e1} e2={e2} -> roots ({x1},{x2}) "
              f"(max root {max(x1,x2)} > B={B})")

print("\n== (C) (e1,s) coordinates: image is the triangle ==")
for B in [4, 8, 16, 32]:
    I = image_set(B)
    T = set()
    for e1 in range(2 * B + 1):
        for s in range(0, min(e1, 2 * B - e1) + 1):
            if (s - e1) % 2 == 0:
                T.add((e1, s))
    # map image -> (e1,s)
    Im = set()
    for x1 in range(B + 1):
        for x2 in range(x1, B + 1):
            Im.add((x1 + x2, x2 - x1))
    print(f"B={B:3d}: |(e1,s) image|={len(Im):5d}  triangle count={len(T):5d} "
          f"equal={Im == T}")

print("\n== (D) region indicator matrix (all integer points in region) ==")
print("    M[e1,e2] = 1 iff max(0,B(e1-B)) <= e2 <= e1^2/4 ; e1=0..2B, e2=0..B^2")
for B in [8, 16, 32, 64]:
    rows = 2 * B + 1
    cols = B * B + 1
    M = np.zeros((rows, cols), dtype=np.float64)
    for e1 in range(rows):
        lo = max(0, B * (e1 - B))
        hi = (e1 * e1) // 4
        hi = min(hi, B * B)
        if hi >= lo:
            M[e1, lo:hi + 1] = 1.0
    distinct_rows = len(set(map(tuple, M.astype(int).tolist())))
    sv = np.linalg.svd(M, compute_uv=False)
    rank = int(np.sum(sv > 1e-8))
    # fooling set: top cells (e1, floor(e1^2/4)) for e1=2..2B (strictly increasing)
    fool = [(e1, (e1 * e1) // 4) for e1 in range(2, rows)]
    ok = True
    for i in range(len(fool)):
        for j in range(i + 1, len(fool)):
            e1i, e2i = fool[i]
            e1j, e2j = fool[j]
            # rectangle spanned contains (e1i, e2j) which is outside the region
            if e2j <= (e1i * e1i) // 4:
                ok = False
    # greedy disjoint rectangle partition count
    covered = np.zeros_like(M, dtype=bool)
    rects = 0
    for e1 in range(rows):
        e2 = 0
        while e2 < cols:
            if M[e1, e2] and not covered[e1, e2]:
                # extend right
                e2r = e2
                while e2r + 1 < cols and M[e1, e2r + 1] and not covered[e1, e2r + 1]:
                    e2r += 1
                # extend down
                e1b = e1
                while e1b + 1 < rows and all(M[e1b + 1, e2:e2r + 1]) and not covered[e1b + 1, e2:e2r + 1].any():
                    e1b += 1
                covered[e1:e1b + 1, e2:e2r + 1] = True
                rects += 1
                e2 = e2r + 1
            else:
                e2 += 1
    print(f"B={B:3d}: shape={rows}x{cols} distinct_rows={distinct_rows:4d} "
          f"rank={rank:4d} 2B+1={2*B+1:4d} fooling_ok={ok} greedy_rects={rects:5d}")

print("\n== (E) m=4: split triples (e1,e2,e3) vs box volume ==")
for B in [4, 6, 8, 10, 12]:
    S = set()
    for x1 in range(B + 1):
        for x2 in range(x1, B + 1):
            for x3 in range(x2, B + 1):
                S.add((x1 + x2 + x3, x1 * x2 + x1 * x3 + x2 * x3, x1 * x2 * x3))
    # box 0<=e1<=3B, 0<=e2<=3B^2, 0<=e3<=B^3
    vol = (3 * B + 1) * (3 * B * B + 1) * (B ** 3 + 1)
    print(f"B={B:3d}: split_triples={len(S):6d}  box_vol={vol:10d}  "
          f"density={len(S)/vol:.4e}  B^-3={B**-3:.4e}  "
          f"density*B^3={len(S)/vol*B**3:.3f}")
