#!/usr/bin/env python3
"""
B1 probe -- Can the "common weights" support bound  H_d = floor(d N_0^2/12) = floor(4 d B^2/3)
(Kiltz Lemma A.1 = Zhang Lemma 6.1) be improved to H_d = O(dB) ?

Setting (Kiltz App. A, Zhang shells.tex Lemma 6.1):
    A = A_rad >= 2 even,  B = A^2+1,  N_0 = 4B,  H_d = floor(d N_0^2 / 12).
    For z in (Z/BZ)^d and j >= 0:
        a_j(z) = #{(v,w) in Z^{2d} : v + A w = z (mod B),  ||v||^2 + ||w||^2 = j}.
    H_min(d,B) := min{ H : 1 is in the span of {a_j : 0 <= j <= H} }   (as functions of z).
Lemma A.1 says H_min(d,B) <= H_d;  the c_j exist exactly for H >= H_min(d,B).

This script computes
  (1) H_min(1,B) exactly (rational arithmetic + two primes) for B = 5,17,37,65,101,257;
  (2) H_min(d,B) directly for d = 1..4 (as far as feasible), the dimension dim V_d of the span
      of the theta columns, and the comparison with d*H_min(1,B) and with H_d;
  (3) the growth of H_min(1,B) versus the full-rank threshold M(B), the covering radius
      H_cov(B), n_orb = (B+3)/4 = dim V_1, S(H_min) = #{j<=H_min : j a sum of two squares},
      and the rank at H_min;
  (4) structural checks: H_cov = (A^2-2A+2)/2, M = (A-2)^2 (and where it fails), the subset-sum
      threshold, the shape of the optimal weights (radial fundamental domains);
  (5) [--big] the large-B runs showing H_min(1,B) > B (A = 180,200,210,230);
  (6) the cost arithmetic of the consequence H_d = d B^{1+o(1)}  =>  N_f = D_* Y, constant sqrt(2).

Usage:  python3 probe.py            # parts 1-4, 6   (~3 min)
        python3 probe.py --big      # + part 5        (~10 min, up to ~4 GB RAM)

Every number quoted in report.md is produced here.
"""
import sys, time
from fractions import Fraction
from math import isqrt, log, sqrt, comb

import numpy as np

P1, P2 = 1000003, 999983


# --------------------------------------------------------------------------------------
# basic objects
# --------------------------------------------------------------------------------------

def orbits(B, A):
    """orbits of z -> +-z, +-A z on Z/BZ  (A^2 = -1 mod B); returns orb_of, reps, sizes."""
    orb_of = [-1] * B
    reps, sizes = [], []
    for z in range(B):
        if orb_of[z] < 0:
            orb = set()
            cur = z
            for _ in range(4):
                orb.add(cur); orb.add((-cur) % B); cur = (A * cur) % B
            oid = len(reps); reps.append(min(orb)); sizes.append(len(orb))
            for x in orb:
                orb_of[x] = oid
    return orb_of, reps, sizes


def amat(B, A, Hmax):
    """N[j,o] = a_j(z_o)  (value at a fixed representative of orbit o),  j = 0..Hmax.
    Columns are the orbits; n_orb = (B+3)/4."""
    orb_of, reps, sizes = orbits(B, A)
    n = len(reps)
    N = np.zeros((Hmax + 1, n), dtype=np.int64)
    R = isqrt(Hmax) + 1
    for v in range(-R, R + 1):
        for w in range(-R, R + 1):
            j = v * v + w * w
            if j <= Hmax:
                N[j, orb_of[(v + A * w) % B]] += 1
    for o in range(n):
        N[:, o] //= sizes[o]          # a_j is constant on an orbit
    return N, reps, sizes


def amat_d(d, B, A, Hmax):
    """a_j(z) for z in (Z/BZ)^d; columns = orbits of (Z/4)^d (coordinatewise z_i -> A^k z_i).
    a_j factors over coordinates: theta_z = prod_i theta_{z_i}."""
    N1, reps, sizes = amat(B, A, Hmax)
    n = N1.shape[1]
    tuples = [()]
    for _ in range(d):
        tuples = [t + (o,) for t in tuples for o in range(n)]
    rows = []
    for t in tuples:
        v = N1[:, t[0]].astype(np.int64)
        for o in t[1:]:
            v = np.convolve(v, N1[:, o])[:Hmax + 1]
        rows.append(v)
    return np.array(rows, dtype=np.int64).T          # rows j, cols orbit-tuples


# --------------------------------------------------------------------------------------
# linear algebra: is the all-ones vector in the row span of rows 0..H ?
# --------------------------------------------------------------------------------------

def _echelon_mod(N, p):
    """row-echelon basis of the rows of N (in row order), mod p.
    returns list (pivot_col, vec, row_index) in *creation order*."""
    n = N.shape[1]
    Ee = []
    for i in range(N.shape[0]):
        r = (N[i] % p).astype(np.int64).copy()
        for (c, v, _) in Ee:
            if r[c]:
                r = (r - r[c] * v) % p
        nz = np.nonzero(r)[0]
        if len(nz) == 0:
            continue
        c = int(nz[0])
        inv = pow(int(r[c]), p - 2, p)
        Ee.append((c, (r * inv) % p, i))
    return Ee


def _Hmin_from_echelon(Ee, js, n, p):
    """forward substitution of the all-ones vector in creation order.
    returns (ok, Hmin, M, rank).  ok=False means 1 is not in the span."""
    t = np.ones(n, dtype=np.int64) % p
    ys = []
    for (c, v, i) in Ee:
        val = int(t[c]) % p
        if val:
            t = (t - val * v) % p
        ys.append((js[i], val))
    ok = not t.any()
    Hmin = max([j for (j, v) in ys if v % p != 0], default=None) if ok else None
    M = max(js[i] for (c, v, i) in Ee) if Ee else None
    return ok, Hmin, M, len(Ee)


def solve_mod(N, js, p):
    Ee = _echelon_mod(N, p)
    return _Hmin_from_echelon(Ee, js, N.shape[1], p)


def solve_exact(N, js):
    """the same computation over Q with Fractions (small B only)."""
    n = N.shape[1]
    Ee = []
    for i in range(N.shape[0]):
        r = [Fraction(int(x)) for x in N[i]]
        for (c, v, _) in Ee:
            if r[c]:
                f = r[c]
                r = [a - f * b for a, b in zip(r, v)]
        nz = [k for k in range(n) if r[k]]
        if not nz:
            continue
        c = nz[0]
        f = r[c]
        Ee.append((c, [a / f for a in r], i))
    t = [Fraction(1)] * n
    ys = []
    for (c, v, i) in Ee:
        val = t[c]
        if val:
            t = [a - val * b for a, b in zip(t, v)]
        ys.append((js[i], val))
    ok = all(x == 0 for x in t)
    Hmin = max([j for (j, v) in ys if v != 0], default=None) if ok else None
    M = max(js[i] for (c, v, i) in Ee) if Ee else None
    return ok, Hmin, M, len(Ee)


# --------------------------------------------------------------------------------------
# fast blocked elimination (same answer; needed for B ~ 5*10^4 and for dim V_d ~ 2000)
# --------------------------------------------------------------------------------------

def solve_fast_matrix(A0, js, p=1000003, block=128, chunk=256):
    """A0: int64 matrix (rows in increasing order, js = the associated j values).
    blocked RREF-based elimination; returns dict(ok, Hmin, M, rank, dim)."""
    A0 = A0 % p
    n = A0.shape[1]
    S = A0.shape[0]
    Er = np.zeros((0, n), dtype=np.float64)     # RREF basis
    Pr = np.zeros((0,), dtype=np.int64)
    Ee = []                                     # echelon basis in creation order
    pos = 0
    while pos < S:
        blk = A0[pos:pos + block].astype(np.float64)
        for s in range(0, len(Pr), chunk):
            Pc = Pr[s:s + chunk]; Ec = Er[s:s + chunk]
            blk = (blk - (blk[:, Pc] % p) @ Ec) % p
        blk = np.rint(blk).astype(np.int64) % p
        new = []
        for i in range(blk.shape[0]):
            r = blk[i].copy()
            for (pc, pv) in new:
                if r[pc]:
                    r = (r - r[pc] * pv) % p
            nz = np.nonzero(r)[0]
            if len(nz) == 0:
                continue
            c = int(nz[0])
            inv = pow(int(r[c]), p - 2, p)
            r = (r * inv) % p
            new.append((c, r)); Ee.append((c, r, js[pos + i]))
        if new:
            k = len(new)
            V = [v.copy() for (c, v) in new]; C = [c for (c, v) in new]
            order = sorted(range(k), key=lambda t: C[t])
            V = [V[t] for t in order]; C = [C[t] for t in order]
            for i in range(k):
                ci = C[i]
                for j2 in range(k):
                    if j2 != i and V[j2][ci] % p:
                        V[j2] = (V[j2] - V[j2][ci] * V[i]) % p
            if len(Pr):
                Cn = np.array(C); Vn = np.array(V, dtype=np.float64)
                Er = np.rint(((Er - (Er[:, Cn] % p) @ Vn) % p)).astype(np.int64) % p
                Er = np.vstack([Er, np.array(V, dtype=np.int64)])
            else:
                Er = np.array(V, dtype=np.int64)
            Pr = np.concatenate([Pr, np.array(C, dtype=np.int64)])
            o = np.argsort(Pr); Pr = Pr[o]; Er = Er[o]
        pos += block
    t = np.ones(n, dtype=np.int64) % p
    ys = []
    for (c, vec, j) in Ee:
        val = int(t[c]) % p
        if val:
            t = (t - val * vec) % p
        ys.append((j, val))
    ok = not t.any()
    Hmin = max([j for (j, v) in ys if v % p != 0], default=None) if ok else None
    M = max(j for (c, v, j) in Ee) if Ee else None
    return dict(n=n, rank=len(Ee), Hmin=Hmin, M=M, ok=ok)


def solve_fast(B, A, Hmax, p=1000003):
    """build the d=1 matrix for B and run the blocked solver."""
    orb_of, reps, sizes = orbits(B, A)
    n = len(reps)
    dd = {}
    R = isqrt(Hmax) + 1
    for v in range(-R, R + 1):
        for w in range(-R, R + 1):
            j = v * v + w * w
            if j <= Hmax:
                if j not in dd:
                    dd[j] = np.zeros(n, dtype=np.int64)
                dd[j][orb_of[(v + A * w) % B]] += 1
    js = sorted(dd)
    A0 = np.array([dd[j] for j in js], dtype=np.int64)
    return solve_fast_matrix(A0, js, p)


# --------------------------------------------------------------------------------------
# number-theoretic helpers
# --------------------------------------------------------------------------------------

def S_count(H):
    """#{j <= H : j is a sum of two squares}"""
    seen = set()
    R = isqrt(H)
    for v in range(R + 1):
        for w in range(R + 1):
            j = v * v + w * w
            if j <= H:
                seen.add(j)
    return len(seen)


def r2_table(H):
    r = [0] * (H + 1)
    R = isqrt(H)
    for v in range(-R, R + 1):
        for w in range(-R, R + 1):
            j = v * v + w * w
            if j <= H:
                r[j] += 1
    return r


def subset_sum_threshold(B, Hmax=None):
    """min H such that B-1 is a subset sum of {r_2(j) : 1 <= j <= H}."""
    if Hmax is None:
        Hmax = 2 * B
    r = r2_table(Hmax)
    target = (B - 1) // 4
    assert 4 * target == B - 1
    bits = 1
    mask = (1 << (target + 1)) - 1
    for H in range(1, Hmax + 1):
        if r[H] > 0:
            bits |= (bits << (r[H] // 4))
            bits &= mask
        if (bits >> target) & 1:
            return H
    return None


def covering_radius(N):
    best = 0
    for o in range(N.shape[1]):
        j = 0
        while N[j, o] == 0:
            j += 1
        best = max(best, j)
    return best


def coeff_pattern(N, p=P1):
    """the unique coefficients y with 1 = sum_k y_k a_{j_k} (pivot basis)."""
    js = list(range(N.shape[0]))
    Ee = _echelon_mod(N, p)
    t = np.ones(N.shape[1], dtype=np.int64) % p
    ys = []
    for (c, v, i) in Ee:
        val = int(t[c]) % p
        if val:
            t = (t - val * v) % p
        ys.append((js[i], val))
    vals = sorted(set((v if v < p // 2 else v - p) for (j, v) in ys if v % p))
    return vals, [j for (j, v) in ys if v % p]


# --------------------------------------------------------------------------------------
# main parts
# --------------------------------------------------------------------------------------

def part1():
    print("=" * 104)
    print("PART 1  exact H_min(1,B) for the six requested B  (B = A^2+1, A even)")
    print("=" * 104)
    print(f"{'B':>6} {'A':>4} {'n_orb':>6} {'H_d':>8} {'H_min(exact Q)':>15} "
          f"{'H_min(p1)':>10} {'H_min(p2)':>10} {'H_min/B':>8} {'H_min/H_d':>9}")
    for A in [2, 4, 6, 8, 10, 16]:
        B = A * A + 1
        Hd = (16 * B * B) // 12
        Hmax = min(2 * B, 300) + 5
        N, reps, sizes = amat(B, A, Hmax)
        js = list(range(Hmax + 1))
        ok0, H0, M0, r0 = solve_exact(N, js)
        ok1, H1, M1, r1 = solve_mod(N, js, P1)
        ok2, H2, M2, r2 = solve_mod(N, js, P2)
        assert ok0 and ok1 and ok2 and H0 == H1 == H2, (H0, H1, H2)
        print(f"{B:>6} {A:>4} {len(reps):>6} {Hd:>8} {H0:>15} {H1:>10} {H2:>10} "
              f"{H0/B:>8.4f} {H0/Hd:>9.4f}")
    print("  H_d = floor(d (4B)^2/12) = floor(4 d B^2/3).  Lemma A.1's support bound is loose by a")
    print("  factor ~ B at d=1; but see PART 2: in dimension d>=2 H_min is of order B^2, not B.")


def part2():
    print()
    print("=" * 104)
    print("PART 2  H_min(d,B) for d=1..4:  direct d-dimensional computation, dim V_d and H_d")
    print("=" * 104)
    print(f"{'d':>2} {'B':>5} {'A':>3} {'n_orb^d':>8} {'H_min(d,B)':>10} {'dim V_d':>8} "
          f"{'d*H_min(1,B)':>12} {'H_min/H_d':>10} {'H_min/dim':>9}")
    cases = [(1, 5), (1, 17), (1, 37), (1, 65), (1, 101), (1, 257),
             (2, 5), (2, 17), (2, 37), (2, 65), (2, 101), (2, 257),
             (3, 5), (3, 17), (3, 37), (3, 65),
             (4, 5), (4, 17)]
    HMAX = {(1, 5): 40, (1, 17): 60, (1, 37): 90, (1, 65): 120, (1, 101): 180, (1, 257): 320,
            (2, 5): 60, (2, 17): 120, (2, 37): 200, (2, 65): 400, (2, 101): 520, (2, 257): 2600,
            (3, 5): 60, (3, 17): 150, (3, 37): 320, (3, 65): 1300,
            (4, 5): 60, (4, 17): 260}
    H1 = {5: 1, 17: 5, 37: 13, 65: 29, 101: 41, 257: 136}
    for (d, B) in cases:
        A = isqrt(B - 1)
        assert A * A + 1 == B
        Hmax = HMAX[(d, B)]
        M = amat_d(d, B, A, Hmax) if d > 1 else amat(B, A, Hmax)[0]
        js = list(range(Hmax + 1))
        r = solve_fast_matrix(M, js)
        Hd = (16 * d * B * B) // 12
        dimV = r['rank']
        Hm = r['Hmin']
        print(f"{d:>2} {B:>5} {A:>3} {M.shape[1]:>8} "
              f"{(str(Hm) if Hm is not None else '>' + str(Hmax)):>10} {dimV:>8} "
              f"{d * H1[B]:>12} {('%.4f' % (Hm / Hd) if Hm else '-'):>10} "
              f"{('%.2f' % (Hm / dimV) if Hm else '-'):>9}", flush=True)
    print("  d=1: H_min = H_min(1,B) is much smaller than H_d (factor ~ B).")
    print("  d>=2: H_min(d,B) is of order dim V_d = rank{theta_z} (0.67..1.00 of it); dim V_2 ~ B^2/32")
    print("        and dim V_3, dim V_4 also grow like Theta(B^2) -- the same order as H_d.")
    print("        H_min(2,37)=40 > 2*H_min(1,37)=26: H_min(d,B) = d H_min(1,B) is FALSE in general")


def part3():
    print()
    print("=" * 104)
    print("PART 3  growth of H_min(1,B): H_min, full-rank threshold M, covering radius H_cov,")
    print("        n_orb=(B+3)/4=dim V_1, S(H_min)=#(sums of two squares <= H_min), rank at H_min")
    print("=" * 104)
    print(f"{'A':>3} {'B':>6} {'n_orb':>5} {'H_min':>6} {'M':>6} {'H_cov':>6} {'(A-2)^2':>7} "
          f"{'S(Hmin)':>7} {'S/n_orb':>7} {'rk(Hmin)':>8} {'Hmin/B':>7} {'Hmin/(B sqrt lnB)':>17}")
    rows = []
    for A in range(2, 62, 2):
        B = A * A + 1
        Hmax = int(1.35 * B) + 60
        N, reps, sizes = amat(B, A, Hmax)
        js = list(range(Hmax + 1))
        ok, H, M, rk = solve_mod(N, js, P1)
        Hcov = covering_radius(N)
        rkH = len(_echelon_mod(N[:H + 1], P1))
        S = S_count(H)
        print(f"{A:>3} {B:>6} {len(reps):>5} {H:>6} {M:>6} {Hcov:>6} {(A-2)**2:>7} "
              f"{S:>7} {S/len(reps):>7.3f} {rkH:>8} {H/B:>7.4f} {H/(B*sqrt(log(B))):>17.4f}")
        rows.append((A, B, len(reps), H, M, Hcov, S, rkH))
    return rows


def part4(rows):
    print()
    print("=" * 104)
    print("PART 4  structural checks")
    print("=" * 104)
    print("(a) covering radius:  H_cov = (A^2-2A+2)/2 ?")
    bad = [(A, Hcov, (A * A - 2 * A + 2) // 2) for (A, B, n, H, M, Hcov, S, rk) in rows
           if Hcov != (A * A - 2 * A + 2) // 2]
    print("    mismatches:", bad if bad else "none (exact for all A<=60)")
    print("(b) full-rank threshold M = (A-2)^2 ?")
    bad = [(A, M, (A - 2) ** 2) for (A, B, n, H, M, Hcov, S, rk) in rows if M != (A - 2) ** 2]
    print("    mismatches:", bad if bad else "none")
    print("(c) subset-sum threshold  H_sub = min H with B-1 a subset sum of {r_2(j), j<=H}  (necessary")
    print("    condition: sum_j c_j r_2(j) = B);  compare with H_min and with B/pi = 0.3183 B")
    print(f"    {'A':>3} {'B':>6} {'H_sub':>6} {'H_sub/B':>8} {'H_min':>6} {'H_min/H_sub':>11}")
    for A in range(6, 42, 4):
        B = A * A + 1
        Hs = subset_sum_threshold(B)
        Hmin = [r[3] for r in rows if r[0] == A][0]
        print(f"    {A:>3} {B:>6} {Hs:>6} {Hs/B:>8.4f} {Hmin:>6} {Hmin/Hs:>11.3f}")
    print("(d) shape of the optimal weights: 1 = sum_k y_k a_{j_k} in the pivot basis")
    print(f"    {'A':>3} {'B':>6} {'H_min':>6} {'coeff values':>14} {'#nonzero':>9}")
    for A in [4, 6, 8, 10, 12, 16, 20, 30, 40]:
        B = A * A + 1
        Hmax = int(1.35 * B) + 60
        N, reps, sizes = amat(B, A, Hmax)
        vals, nz = coeff_pattern(N)
        print(f"    {A:>3} {B:>6} {max(nz):>6} {str(vals):>14} {len(nz):>9}")
    print("    -> for A<=20 the weights are 0/1: a *radial fundamental domain*, i.e. a set T of norms")
    print("       with #{x in Z[i]: |x|^2 in T} = B and one representative per coset of L_B.")
    print("       For larger A small denominators appear (at B=1601 the pivot-basis coefficients are")
    print("       in {1, -1, 1/2, -1/3};  -500002 = -1/2 and 333334 = -1/3 mod 1000003).")


def part5():
    print()
    print("=" * 104)
    print("PART 5  large B:  H_min(1,B) exceeds B   (blocked elimination, prime p=1000003)")
    print("=" * 104)
    print(f"{'A':>4} {'B':>7} {'n_orb':>6} {'H_min':>7} {'M':>7} {'H_min/B':>8} "
          f"{'H_min/(B sqrt lnB)':>18} {'rank':>6} {'ok':>5} {'t(s)':>6}")
    for A in [100, 120, 140, 160, 180, 200, 210, 230]:
        B = A * A + 1
        t0 = time.time()
        r = solve_fast(B, A, int(1.12 * B) + 100)
        print(f"{A:>4} {B:>7} {r['n']:>6} {r['Hmin']:>7} {r['M']:>7} {r['Hmin']/B:>8.4f} "
              f"{r['Hmin']/(B*sqrt(log(B))):>18.4f} {r['rank']:>6} {str(r['ok']):>5} "
              f"{time.time()-t0:>6.1f}", flush=True)
    print("  H_min(1,52901) = 53329 > 52901 = B : the support bound is NOT O(B).")


def part6():
    print()
    print("=" * 104)
    print("PART 6  cost arithmetic: what H_d = d B^{1+o(1)} would buy (and what the truth buys)")
    print("=" * 104)
    print("  T <= D_* Y^kappa n^{d/2}  ->  log2 T = (kappa/alpha + alpha/2) X_n,  alpha = sqrt(2 kappa),")
    print("  constant c = 2 sqrt(kappa/2) = sqrt(2 kappa).")
    for kappa, name in [(2, "baseline  N_f = D_* Y^2  (Kiltz)"),
                        (1, "H_d = d B^{1+o(1)}  ->  N_f = D_* Y")]:
        alpha = sqrt(2 * kappa)
        print(f"    kappa={kappa}: alpha*={alpha:.4f}  c=2 sqrt(kappa/2)={2*sqrt(kappa/2):.4f}"
              f"   [{name}]")
    print("  the extra factor (d L)^g with L = sqrt(ln B): log2(d L) * g = O(log n * sqrt(log n))")
    print("  = o(sqrt n), hence absorbed into D_* = 2^{O(sqrt n)}.")
    n = 259
    a = isqrt(n) + 1
    d = int(np.ceil(sqrt(4 * n / int(np.ceil(np.log2(n))))))
    g = -(-a // d)
    Arad = 2 ** (-(-n // (2 * a)))
    B = Arad * Arad + 1
    log2B = np.log2(B)
    print(f"  n=259: a={a} d={d} g={g} A_rad={Arad} B={B} log2 B={log2B:.4f} "
          f"log2 Y=g log2 B={g*log2B:.3f}")
    print(f"    2 log2 Y = {2*g*log2B:.2f}   (d/2) log2 n = {d/2*np.log2(n):.2f}"
          f"   lead = {2*g*log2B + d/2*np.log2(n):.2f}  X_n = {sqrt(n*np.log2(n)):.2f}")
    print(f"    with kappa=1 (H_d = d B^{{1+o(1)}}): log2 Y = {g*log2B:.2f}, lead = "
          f"{g*log2B + d/2*np.log2(n):.2f}, ratio to X_n = "
          f"{(g*log2B + d/2*np.log2(n))/sqrt(n*np.log2(n)):.3f}")


if __name__ == "__main__":
    t0 = time.time()
    part1()
    part2()
    rows = part3()
    part4(rows)
    part6()
    if "--big" in sys.argv:
        part5()
    if "--big2" in sys.argv:
        r = solve_fast(52901, 230, int(1.12 * 52901) + 100, p=P2)
        print("  second prime p=999983, A=230: ", r)
    print()
    print(f"total time {time.time()-t0:.1f}s")
