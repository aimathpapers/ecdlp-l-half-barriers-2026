#!/usr/bin/env python3
"""F2 probes (part 2): the application's parameter chain, the shells-identity
covering bound, and det(B) statistics for dense B mod 1.

Run:  python3 probe2.py
"""
import math
import random


# ------------------------------------------------------------------ P9: parameter chain
def chain(n):
    """Reproduce the chain of the Kiltz-Zhang box instance (windows.tex) at
    d = a = round(sqrt(n)), g = 1, to show every box side is polynomial in n.

    Sources:  windows.tex (R, D, J, P, l1, A1, P'), arithmetic.tex (N_f),
    cost.tex (log2 Y = n/d).  Values are only used to check the *orders*.
    """
    d = max(1, round(math.sqrt(n)))
    log2Y = n / d
    # rough data: M = b = 64 n (only the order matters); log2 N_G ~ d*log2(log2 Y)
    M = 64 * n
    b = 64 * n
    log2NG = d * math.log2(max(2.0, 2 * math.log2(2 * log2Y + 2)))
    Lam0 = M + b + 5 * d + math.ceil(log2NG) + 32
    l0 = 1024 * Lam0
    P = 16 * l0
    R = P + b + 20 * d + 32
    D = 8 * R
    J = D * R
    # B_2 = 2^b (8J)^d  ->  log2 B_2
    log2B2 = b + d * math.log2(8 * J)
    l1 = 8 * (P + math.ceil(log2B2) + 32)
    A1 = 64 * J + 4 * l1
    Pj = A1 + l1  # largest node 1/P'
    # short-box variables: 2d variables j_i (|j_i| <= J) and 2d variables k_i (0<=k_i<P')
    # G on the j block: (2j+1)^2/(4D^2) -> effective width ~ D
    return dict(n=n, d=d, log2Y=log2Y, log2_M=math.log2(M),
                log2_R=math.log2(R), log2_D=math.log2(D), log2_J=math.log2(J),
                log2_Pj=math.log2(Pj), log2_B0=math.log2(max(J, Pj)),
                m=2 * d, log2_m=math.log2(2 * d))


# ------------------------------------------------------------------ P10: shells covering bound
def shells_covering(A):
    """h=1, modulus B=A^2+1, v+Aw == z mod B.  Smallest H such that every
    residue z in Z/B is hit by a pair (v,w) with v^2+w^2 <= H."""
    B = A * A + 1
    hit = {}
    lim = int(math.isqrt(3 * B)) + 3
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            R = v * v + w * w
            z = (v + A * w) % B
            if z not in hit or R < hit[z]:
                hit[z] = R
    if len(hit) < B:
        return B, None, None
    H = max(hit.values())
    return B, H, H / B


# ------------------------------------------------------------------ P11: det(B) statistics
def det_stats(m, N, trials=200, seed=0):
    """|det(A/N)| for a random symmetric integer matrix A mod N (dense)."""
    rng = random.Random(seed)
    vals = []
    for _ in range(trials):
        A = [[0] * m for _ in range(m)]
        for i in range(m):
            for j in range(i, m):
                x = rng.randrange(N)
                A[i][j] = A[j][i] = x
        # fraction-free Gaussian elimination over Q (use floats on A/N)
        M = [[A[i][j] / N for j in range(m)] for i in range(m)]
        d = 1.0
        for k in range(m):
            p = max(range(k, m), key=lambda i: abs(M[i][k]))
            if abs(M[p][k]) < 1e-300:
                d = 0.0
                break
            if p != k:
                M[k], M[p] = M[p], M[k]
                d = -d
            d *= M[k][k]
            for i in range(k + 1, m):
                f = M[i][k] / M[k][k]
                for j in range(k, m):
                    M[i][j] -= f * M[k][j]
        vals.append(abs(d))
    vals.sort()
    med = vals[len(vals) // 2]
    return med, vals[0], vals[-1], (m / (12 * math.e)) ** (m / 2)


if __name__ == "__main__":
    print("P9 parameter chain (all logs base 2):")
    for n in (259, 1 << 16, 1 << 24):
        c = chain(n)
        print("   n=%-9d d=%-4d log2Y=%.1f  log2J=%.1f log2P'=%.1f  m=%d "
              "log2 B0=%.1f  log2(B0^m)=%.1f"
              % (n, c["d"], c["log2Y"], c["log2_J"], c["log2_Pj"], c["m"],
                 c["log2_B0"], c["m"] * c["log2_B0"]))
    print()
    print("P10 shells covering: B=A^2+1, min H covering all residues, H/B")
    for A in (2, 4, 6, 8, 10, 12, 16, 20, 24, 30, 40):
        B, H, ratio = shells_covering(A)
        print("   A=%-3d B=%-5d H_min=%s  H_min/B=%s" % (A, B, H, None if ratio is None else round(ratio, 2)))
    print()
    print("P11 median |det(A/N)| for random symmetric dense A mod N (N=2^20):")
    for m in (2, 4, 6, 8, 12, 16, 22, 32, 48):
        med, lo, hi, pred = det_stats(m, 1 << 20, trials=60, seed=m)
        print("   m=%-3d median=%.3e  range=[%.2e, %.2e]  (m/12e)^(m/2)=%.3e"
              % (m, med, lo, hi, pred))
