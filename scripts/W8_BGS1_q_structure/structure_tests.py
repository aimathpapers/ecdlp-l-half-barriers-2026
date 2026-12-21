#!/usr/bin/env python3
"""
structure_tests.py -- what structure does Kiltz's phase matrix have, and does
any of it reduce |det B|?  Every test prints its own numbers.

  T1  Q(w) = sum_i kappa_i A_i(w) + sum_{i<j} kappa_ij B_ij(w) = w^T S' w/(2M)
  T2  gauge: kappa_i -> kappa_i + gamma_i shifts Q by sum gamma_i w_i^2 / M
  T3  S = (Hankel H_ij = h(c_i+c_j) - h_i - h_j)/2 + diagonal   (exact)
  T4  ranks: S', the Hankel matrix, and the rank when coincident marks share
      a frame (d-1 coincident pairs -> rank 2dg+1)
  T5  linear complexity (Berlekamp-Massey) of h(t)
  T6  special h: affine h -> diagonal + rank 2 ; quadratic h -> rank 1
  T7  Sp-type reduction: (a) integer shifts B -> B + S0, (b) diagonal gauge,
      (c) half-integer shifts (the representative coset)
  T8  partial theta: is -B^{-1} mod 1 again of Hankel+diag form?
"""
import itertools
import random
from fractions import Fraction

import kiltz_phase as K
import det_scan as D


def Q_direct(h, cs, w, M):
    m = len(cs)
    tot, W = 0, sum(w)
    for i in range(m):
        tot += h[cs[i]] * (2 * w[i] * w[i] - w[i] * W)
    for i in range(m):
        for j in range(i + 1, m):
            tot += h[cs[i] + cs[j]] * (w[i] * w[j])
    return tot % M


def rank_mod(A, p):
    n = len(A)
    A = [row[:] for row in A]
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if A[i][c] % p), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        for i in range(r + 1, n):
            f = A[i][c] * inv % p
            if f:
                for j in range(c, n):
                    A[i][j] = (A[i][j] - f * A[r][j]) % p
        r += 1
    return r


def T1_T2(rng):
    print("T1  Q(w) == w^T S' w/(2M):")
    for (d, g, Ar) in ((3, 1, 2), (4, 1, 2)):
        cs = [mk["c"] for mk in K.marks(d, g, Ar, Ar * Ar + 1, (Ar * Ar + 1) ** g)]
        M = 101
        hh = {t: rng.randrange(M) for t in
              set(cs) | set(cs[i] + cs[j] for i in range(len(cs)) for j in range(i, len(cs)))}
        S = K.build_Sprime(hh, cs, M)
        ok = True
        for _ in range(200):
            w = [rng.randrange(-3, 4) for _ in cs]
            lhs = Q_direct(hh, cs, w, M)
            rhs = (sum(w[i] * S[i][j] * w[j] for i in range(len(cs))
                       for j in range(len(cs))) * pow(2, -1, M)) % M
            ok &= (lhs - rhs) % M == 0
        print("    (d,g,Ar)=%s  m=%d  200 random w: %s" %
              ((d, g, Ar), len(cs), "identical" if ok else "MISMATCH"))
    print("T2  gauge kappa_i -> kappa_i + gamma_i, kappa_ij -> kappa_ij + gamma_i + gamma_j:")
    cs = [1, 2, 3, 4, 5, 6, 7, 8]
    M = 101
    m = len(cs)
    rng2 = random.Random(77)
    kap = [rng2.randrange(M) for _ in cs]
    kp = {(i, j): rng2.randrange(M) for i in range(m) for j in range(i + 1, m)}
    gam = [rng2.randrange(M) for _ in cs]

    def Q(kap, kp, w):
        tot, W = 0, sum(w)
        for i in range(m):
            tot += kap[i] * (2 * w[i] * w[i] - w[i] * W)
        for (i, j), v in kp.items():
            tot += v * w[i] * w[j]
        return tot % M

    ok = True
    for _ in range(200):
        w = [rng2.randrange(-2, 3) for _ in cs]
        d0 = Q(kap, kp, w)
        kap2 = [(kap[i] + gam[i]) % M for i in range(m)]
        kp2 = {(i, j): (kp[(i, j)] + gam[i] + gam[j]) % M for (i, j) in kp}
        d1 = Q(kap2, kp2, w)
        shift = sum(gam[i] * w[i] * w[i] for i in range(m)) % M
        ok &= (d1 - d0 - shift) % M == 0
    print("    200 random w: Q' - Q == sum_i gamma_i w_i^2 (mod M): %s" % ok)


def T3_T4(rng):
    print("T3  S == (H - h1^T - 1h^T)/2 + diag  (H_ij = h(c_i+c_j)):")
    for (d, g, Ar) in ((3, 1, 2), (4, 1, 2), (4, 2, 2)):
        B = Ar * Ar + 1
        cs = [mk["c"] for mk in K.marks(d, g, Ar, B, B ** g)]
        M = 1000003
        hh = {t: rng.randrange(M) for t in
              set(cs) | set(cs[i] + cs[j] for i in range(len(cs)) for j in range(i, len(cs)))}
        S = K.build_Sprime(hh, cs, M)
        m = len(cs)
        ok = True
        for i in range(m):
            for j in range(m):
                if i == j:
                    ok &= S[i][i] % (2 * M) == 2 * hh[cs[i]] % (2 * M)
                else:
                    ok &= S[i][j] % M == (hh[cs[i] + cs[j]] - hh[cs[i]] - hh[cs[j]]) % M
        p = 1000003
        rS = rank_mod([[S[i][j] % p for j in range(m)] for i in range(m)], p)
        rH = rank_mod([[hh[cs[i] + cs[j]] % p for j in range(m)] for i in range(m)], p)
        print("    (d,g,Ar)=%s m=%d  formula: %s  rank(S')=%d rank(H)=%d "
              "distinct c=%d" % ((d, g, Ar), m, ok, rS, rH, len(set(cs))))
        # coincident pair (i,j): row_j - row_i is supported on {i,j}
        pair = None
        for i in range(m):
            for j in range(i + 1, m):
                if cs[i] == cs[j]:
                    pair = (i, j)
                    break
            if pair:
                break
        if pair:
            i, j = pair
            diff = [(S[j][k] - S[i][k]) % (2 * M) for k in range(m)]
            supp = [k for k in range(m) if diff[k] % (2 * M)]
            print("        coincident pair (%d,%d): row_j-row_i supported on %s "
                  "(= {i,j}: %s)" % (i, j, supp, set(supp) <= {i, j}))
    print("T4  duplicate place values in the Kiltz mark list:")
    for (d, g, Ar) in ((4, 1, 2), (5, 1, 2), (4, 2, 2), (4, 1, 4)):
        B = 17 if Ar == 4 else Ar * Ar + 1
        cs = [mk["c"] for mk in K.marks(d, g, Ar, B, B ** g)]
        print("    (d,g,Ar)=%s m=%d distinct=%d duplicates=%d (d-1=%d)" %
              ((d, g, Ar), len(cs), len(set(cs)), len(cs) - len(set(cs)), d - 1))


def berlekamp_massey(s, p):
    C, B, L, m, b = [1], [1], 0, 1, 1
    for n in range(len(s)):
        d = s[n] % p
        for i in range(1, L + 1):
            d = (d + C[i] * s[n - i]) % p
        if d == 0:
            m += 1
        else:
            T = C[:]
            coef = d * pow(b, -1, p) % p
            if len(C) < len(B) + m:
                C += [0] * (len(B) + m - len(C))
            for i in range(len(B)):
                C[i + m] = (C[i + m] - coef * B[i]) % p
            if 2 * L <= n:
                L, B, b, m = n + 1 - L, T, d, 1
            else:
                m += 1
    return L


def T5(rng):
    print("T5  linear complexity of h(t) = dlog psi_t(V) (Berlekamp-Massey):")
    cs = [mk["c"] for mk in K.marks(4, 1, 2, 5, 5)]
    pe = D.pick_p_and_ell(cs, seed=7)
    p, ell, k = pe
    N = p + 1
    a = rng.randrange(1, p)
    V = None
    for _ in range(400):
        x = rng.randrange(p)
        rhs = (x * x * x + a * x) % p
        if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
            continue
        y = K._sqrt_mod(rhs, p)
        Q = K.ec_mul(N // ell, (x, y), a, p)
        if Q is not None and K.ec_mul(ell, Q, a, p) is None:
            V = Q
            break
    Wv = K.eds(V, a, 0, p, 300, ell)
    vals = {Wv[t] % p for t in range(1, 301) if Wv[t] % p}
    g, tbl = K.dlog_needed(p, vals)
    seq = [tbl[Wv[t] % p] for t in range(1, 301) if Wv[t] % p]
    for prime in (1000003, 2, 3):
        s = [v % prime for v in seq]
        print("    %d values (p=%d, ell=%d), BM over F_%d: complexity %d  (random ~ %d)"
              % (len(s), p, ell, prime, berlekamp_massey(s, prime), len(s) // 2))


def T6():
    print("T6  special h (exact structural limits), m=8:")
    m, M = 8, 1000003
    cs = list(range(1, m + 1))
    rng = random.Random(1)
    for name, fn in (("affine  h=a t + b", lambda t: (7 * t + 3) % M),
                     ("quadratic h=a t^2", lambda t: (7 * t * t) % M),
                     ("random", lambda t: rng.randrange(M))):
        hh = {t: fn(t) for t in range(1, 2 * m + 1)}
        S = K.build_Sprime(hh, cs, M)
        r = rank_mod([[S[i][j] % M for j in range(m)] for i in range(m)], M)
        print("    %-20s rank(S') mod p = %d (m=%d)" % (name, r, m))


def invert_frac(A):
    n = len(A)
    M = [row[:] + [Fraction(1 if i == j else 0) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        M[c] = [x / piv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [row[n:] for row in M]


def det_float(A):
    n = len(A)
    A = [row[:] for row in A]
    d = 1.0
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(A[i][k]))
        if abs(A[p][k]) < 1e-300:
            return 0.0
        if p != k:
            A[k], A[p] = A[p], A[k]
            d = -d
        d *= A[k][k]
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k, n):
                A[i][j] -= f * A[k][j]
    return d


def T7_T8(rng):
    print("T7  Sp-type reduction (m=4, M=37, c_i=1..4):")
    m, M = 4, 37
    cs = list(range(1, m + 1))
    hh = {t: rng.randrange(M) for t in range(1, 2 * m + 1)}
    S = K.build_Sprime(hh, cs, M)
    B0 = [[S[i][j] / (2.0 * M) for j in range(m)] for i in range(m)]
    d0 = abs(det_float(B0))
    print("    base |det B| = %.4e" % d0)
    best = d0
    for sh in itertools.product(range(-1, 2), repeat=m * (m + 1) // 2):
        A = [row[:] for row in B0]
        k = 0
        for i in range(m):
            for j in range(i, m):
                A[i][j] += sh[k]
                A[j][i] = A[i][j]
                k += 1
        best = min(best, abs(det_float(A)))
    print("    (a) min over integer symmetric shifts in [-1,1]: %.4e (gain %.1f x)"
          % (best, d0 / best if best else float("inf")))
    # (a2) control: the same shift search on a random symmetric matrix
    R = [[rng.randrange(2 * M) / (2.0 * M) for _ in range(m)] for _ in range(m)]
    R = [[0.5 * (R[i][j] + R[j][i]) for j in range(m)] for i in range(m)]
    dr = abs(det_float(R))
    bestr = dr
    for sh in itertools.product(range(-1, 2), repeat=m * (m + 1) // 2):
        A = [row[:] for row in R]
        k = 0
        for i in range(m):
            for j in range(i, m):
                A[i][j] += sh[k]
                A[j][i] = A[i][j]
                k += 1
        bestr = min(bestr, abs(det_float(A)))
    print("    (a2) control, random symmetric: %.4e -> %.4e (gain %.1f x)"
          % (dr, bestr, dr / bestr if bestr else float("inf")))
    # (b) diagonal gauge at m=3
    m3, M3 = 3, 17
    cs3 = [1, 2, 3]
    hh3 = {t: rng.randrange(M3) for t in range(1, 7)}
    S3 = K.build_Sprime(hh3, cs3, M3)
    B3 = [[S3[i][j] / (2.0 * M3) for j in range(m3)] for i in range(m3)]
    d3 = abs(det_float(B3))
    best = d3
    for gam in itertools.product(range(0, 2 * M3, 2), repeat=m3):
        A = [row[:] for row in B3]
        for i in range(m3):
            A[i][i] += gam[i] / (2.0 * M3)
        best = min(best, abs(det_float(A)))
    print("    (b) diagonal/frame gauge, m=3 M=17: base %.3e -> min %.3e (gain %.1f x)"
          % (d3, best, d3 / best if best else float("inf")))
    # (b2) solve det == 0 mod M by choosing one diagonal entry
    M4, m4 = 1009, 8
    cs4 = list(range(1, m4 + 1))
    hh4 = {t: rng.randrange(M4) for t in range(1, 2 * m4 + 1)}
    S4 = K.build_Sprime(hh4, cs4, M4)
    S4m = [[S4[i][j] % (2 * M4) for j in range(m4)] for i in range(m4)]
    S4m[0][0] = 0
    A0 = K.det_int(S4m)
    S4m[0][0] = 2
    A1 = K.det_int(S4m)
    slope = (A1 - A0) // 2
    g = (-A0) * pow(slope % M4, -1, M4) % M4
    S4m[0][0] = (2 * g) % (2 * M4)
    dnew = abs(K.det_int(S4m)) / float(2 * M4) ** m4
    dbase = K.detB(K.build_Sprime(hh4, cs4, M4), M4)
    print("    (b2) gauge chosen so det == 0 mod M (m=8, M=1009): base %.3e -> %.3e "
          "(ratio %.1e, |det S'| = %d, M = %d)"
          % (dbase, dnew, dnew / dbase, K.det_int(S4m), M4))
    # (c) half-integer representative coset, m=4
    best = d0
    for _ in range(20000):
        A = [row[:] for row in B0]
        for i in range(m):
            for j in range(i, m):
                if rng.random() < 0.5:
                    A[i][j] += 0.5
                    A[j][i] = A[i][j]
        best = min(best, abs(det_float(A)))
    print("    (c) min over 20000 half-integer representatives: %.4e (gain %.1f x)"
          % (best, d0 / best if best else float("inf")))
    print("T8  partial-theta closure: C = -B^{-1} mod 1, m=6, M=97, c_i=1..6:")
    m, M = 6, 97
    cs = list(range(1, m + 1))
    hh = {t: rng.randrange(M) for t in range(1, 2 * m + 1)}
    S = K.build_Sprime(hh, cs, M)
    Bf = [[Fraction(S[i][j], 2 * M) for j in range(m)] for i in range(m)]
    C = invert_frac(Bf)
    Cm = [[(-C[i][j]) - ((-C[i][j]).numerator // (-C[i][j]).denominator)
           for j in range(m)] for i in range(m)]
    viol = tot = 0
    for i in range(m):
        for j in range(i + 1, m):
            for k in range(m):
                for l in range(k + 1, m):
                    if i + j == k + l and (i, j) != (k, l):
                        tot += 1
                        if Cm[i][j] != Cm[k][l]:
                            viol += 1
    print("    i+j=k+l pairs: %d, Hankel violations: %d (%.0f%%)"
          % (tot, viol, 100.0 * viol / max(1, tot)))


if __name__ == "__main__":
    rng = random.Random(2026)
    T1_T2(rng)
    T3_T4(rng)
    T5(rng)
    T6()
    T7_T8(rng)
