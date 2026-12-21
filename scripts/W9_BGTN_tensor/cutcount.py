#!/usr/bin/env python3
"""BG-TN: exact domain projections #A, #B at n=16 (d=4, g=1, H_d=1541, C=14).

Domain (Kiltz (2.2), Lemma 2.1): w = (v_{i0}, w_{i0}, z_i)_{i<d} in Z^12 with
   sum_i (v_i^2 + w_i^2) <= H_d = 1541          (ball, level 0)
   sum_i z_i^2 <= d C^2 = 784                    (top ball)
   (box constraints on j(w) are ignored here: upper bound on #A, #B).
The flattening of the digit-chain tensor across a cut A|B has at most
min(#A, #B) rows/columns; in the chirp test (rank_toy.py) the rank equals the
analogous count exactly.

Output: cutcount.json + table.
"""
import json
import math


def disk2(R2):
    """#{(x,y) in Z^2: x^2+y^2 <= R2}."""
    lim = math.isqrt(R2)
    c = 0
    for x in range(-lim, lim + 1):
        c += 2 * math.isqrt(R2 - x * x) + 1
    return c


def ball2d(d, H):
    """#{(x_1..x_2d) in Z^{2d}: sum x_i^2 <= H} by DP on pairs."""
    pair = [0] * (H + 1)
    lim = math.isqrt(H)
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            r = v * v + w * w
            if r <= H:
                pair[r] += 1
    cur = pair
    for _ in range(d - 1):
        nxt = [0] * (H + 1)
        for r, c in enumerate(cur):
            if c == 0:
                continue
            for r2 in range(0, H - r + 1):
                c2 = pair[r2]
                if c2:
                    nxt[r + r2] += c * c2
        cur = nxt
    return sum(cur)


def main():
    Hd, C, d = 1541, 14, 4
    topR2 = d * C * C
    # A = first k variables of [v00,w00,z00,v10,w10,z10,v20,w20,z20,v30,w30,z30]
    # variables: index i: 3i -> v_i, 3i+1 -> w_i, 3i+2 -> z_i
    rows = []
    for k in range(1, 12):
        A = list(range(k))
        B = list(range(k, 12))
        # count #A: rows fully/partly in A contribute pairs; z's in A contribute disk counts
        nA_pairs = sum(1 for i in A if i % 3 in (0, 1))
        nA_z = sum(1 for i in A if i % 3 == 2)
        nB_pairs = sum(1 for i in B if i % 3 in (0, 1))
        nB_z = sum(1 for i in B if i % 3 == 2)
        # partial sums are bounded by the full balls -> upper bounds
        cA = ball2d(nA_pairs // 2, Hd) * disk2(topR2)
        cB = ball2d(nB_pairs // 2, Hd) * disk2(topR2)
        rows.append(dict(k=k, nA_pairs=nA_pairs, nA_z=nA_z, nB_pairs=nB_pairs, nB_z=nB_z,
                         log2_upper_A=round(math.log2(cA), 2),
                         log2_upper_B=round(math.log2(cB), 2),
                         log2_min=round(min(math.log2(cA), math.log2(cB)), 2)))
        print(f"k={k}: pairs A {nA_pairs} z A {nA_z} | pairs B {nB_pairs} z B {nB_z} | "
              f"#A<=2^{math.log2(cA):.2f} #B<=2^{math.log2(cB):.2f} min 2^{rows[-1]['log2_min']:.2f}")
    # exact disk counts for reference
    print("\ndisk2(d*C^2=784) =", disk2(topR2), " log2", round(math.log2(disk2(topR2)), 3))
    print("ball2d(1,1541)  =", ball2d(1, Hd), " log2", round(math.log2(ball2d(1, Hd)), 3))
    print("ball2d(2,1541)  =", ball2d(2, Hd), " log2", round(math.log2(ball2d(2, Hd)), 3))
    with open("cutcount.json", "w") as f:
        json.dump(rows, f, indent=1)


if __name__ == "__main__":
    main()
