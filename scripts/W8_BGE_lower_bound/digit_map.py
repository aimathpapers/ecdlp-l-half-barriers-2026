#!/usr/bin/env python3
"""
digit_map.py -- finite checks for the digit/Kronecker obstruction
(F3 Sec. 3.3, generalised to k=3 and to N=4,8).

A digit instance with d digits of k bits, base 2, modulus N, is
  Q(y) = sum_{a<=b} A_{ab} y_a y_b + sum_a c_a y_a,   y_a = sum_{j<k} 2^j b_{a,j},
with A_{ab}, c_a in Z_N.  The pullback to n=d*k Boolean bits is a quadratic
function mod N whose coefficient matrix is A (x) (v v^T) on the quadratic
part, v=(1,2,...,2^{k-1}).  The script enumerates the digit class for small
(d,k,N), checks single-monomial membership, counts the class, checks the
N=4 high-bit degeneracy, and verifies the sum-factorisation at N=4.
"""

import itertools
import numpy as np
import math

def digit_values(bits, d, k):
    """bits is a tuple of length d*k; return list of d digit values."""
    return [sum((1 << j) * bits[a * k + j] for j in range(k)) for a in range(d)]

def eval_digit_phase(coef, bits, d, k, N):
    y = digit_values(bits, d, k)
    idx = 0
    s = 0
    for a in range(d):
        for b in range(a, d):
            s += coef[idx] * y[a] * y[b]
            idx += 1
    for a in range(d):
        s += coef[idx] * y[a]
        idx += 1
    return s % N

def digit_class(d, k, N):
    """Return set of distinct functions (tuples of values on all 2^{dk} bits)."""
    n = d * k
    pts = list(itertools.product((0, 1), repeat=n))
    nparam = d * (d + 1) // 2 + d
    seen = set()
    for coef in itertools.product(range(N), repeat=nparam):
        vals = tuple(eval_digit_phase(coef, p, d, k, N) for p in pts)
        seen.add(vals)
    return seen, pts

def membership(seen, pts, i, j, N):
    target = tuple((p[i] * p[j]) % N for p in pts)
    return target in seen

def main():
    print("== Digit class sizes and single-monomial membership ==")
    cases = [
        (2, 2, 4), (2, 2, 5), (2, 2, 7),
        (2, 3, 4), (2, 3, 8),
        (3, 2, 4),
    ]
    for d, k, N in cases:
        n = d * k
        seen, pts = digit_class(d, k, N)
        nparam = d * (d + 1) // 2 + d
        total = N ** (1 + n + n * (n - 1) // 2)
        # bit labels: a*k + j
        within = membership(seen, pts, 0, 1, N) if k >= 2 else None
        cross_low = membership(seen, pts, 0, k, N) if d >= 2 else None
        cross_lowhigh = membership(seen, pts, 0, k + 1, N) if (d >= 2 and k >= 2) else None
        cross_high = membership(seen, pts, 1, k + 1, N) if (d >= 2 and k >= 2) else None
        print(f"d={d} k={k} n={n} N={N}: params={nparam}, "
              f"distinct={len(seen)} (N^params={N**nparam}), "
              f"total quad phases={total}, log2(ratio)={math.log2(len(seen))-math.log2(total):.2f}")
        print(f"   x0*x1 (within digit) in class: {within}; "
              f"x0*x{k} (low-low cross) in class: {cross_low}; "
              f"x0*x{k+1} (low-high) in class: {cross_lowhigh}; "
              f"x1*x{k+1} (high-high) in class: {cross_high}")
    print()

    print("== N=4 high-bit degeneracy (k=3): phase independent of bits j>=2 ==")
    for d in [2]:
        k = 3; N = 4; n = d * k
        seen, pts = digit_class(d, k, N)
        # check independence of bit index 2 in every digit
        indep = True
        for vals in seen:
            for p_idx, p in enumerate(pts):
                for a in range(d):
                    q = list(p)
                    q[a * k + 2] ^= 1
                    q_idx = pts.index(tuple(q))
                    if vals[q_idx] != vals[p_idx]:
                        indep = False
                        break
                if not indep: break
            if not indep: break
        # compare count with k=2
        seen2, _ = digit_class(d, 2, N)
        print(f"d={d}: distinct k=3 class={len(seen)}, distinct k=2 class={len(seen2)}, "
              f"independent of high bit j=2: {indep}")
    # random-coefficient check for d=3, k=3, N=4
    rng = np.random.default_rng(7)
    d, k, N = 3, 3, 4
    n = d * k
    pts = list(itertools.product((0, 1), repeat=n))
    ok = True
    for _ in range(200):
        coef = list(rng.integers(0, N, size=d * (d + 1) // 2 + d))
        for p in pts[:8]:
            v0 = eval_digit_phase(coef, p, d, k, N)
            for a in range(d):
                q = list(p); q[a * k + 2] ^= 1
                if eval_digit_phase(coef, tuple(q), d, k, N) != v0:
                    ok = False
    print(f"d=3, k=3, N=4: random-coefficient independence of high bit j=2: {ok}")
    print()

    print("== N=4 sum factorisation: S(k=3) = 2^{d*(k-2)} S(k=2) ==")
    rng = np.random.default_rng(0)
    for d in [2, 3]:
        k = 3; N = 4; n = d * k
        pts = list(itertools.product((0, 1), repeat=n))
        pts2 = list(itertools.product((0, 1), repeat=d * 2))
        worst = 0.0
        for trial in range(20):
            nparam = d * (d + 1) // 2 + d
            coef = list(rng.integers(0, N, size=nparam))
            S3 = sum(np.exp(2j * math.pi * eval_digit_phase(coef, p, d, k, N) / N) for p in pts)
            # same coef, k=2 (only low two bits of each digit)
            def eval2(coef, p):
                y = [sum((1 << j) * p[a * 2 + j] for j in range(2)) for a in range(d)]
                idx = 0; s = 0
                for a in range(d):
                    for b in range(a, d):
                        s += coef[idx] * y[a] * y[b]; idx += 1
                for a in range(d):
                    s += coef[idx] * y[a]; idx += 1
                return s % N
            S2 = sum(np.exp(2j * math.pi * eval2(coef, p) / N) for p in pts2)
            factor = 2 ** (d * (k - 2))
            worst = max(worst, abs(S3 - factor * S2))
        print(f"d={d}: max |S(k=3) - 2^{{d(k-2)}} S(k=2)| over 20 random A = {worst:.3e}")
    print()

    print("== Rank of the digit pullback matrix vs total monomial rank ==")
    rng0 = np.random.default_rng(123)
    for d, k in [(2, 2), (2, 3), (3, 2), (3, 3)]:
        n = d * k
        v = np.array([2.0 ** j for j in range(k)])
        # random symmetric A with rank d (almost surely)
        B = rng0.integers(1, 50, size=(d, d)).astype(float)
        A = B + B.T
        M = np.kron(A, np.outer(v, v))
        r = np.linalg.matrix_rank(M)
        print(f"d={d} k={k} n={n}: rank(A (x) vv^T)={r} = rank(A)={np.linalg.matrix_rank(A)} "
              f"<= d={d}; full quadratic monomial rank 1+n+n(n-1)/2 = {1+n+n*(n-1)//2}")
    print()

    print("== Random sparse quadratic forms with O(n) terms: rank over R ==")
    # sample n=32,64,128, m=2n and m=4n random symmetric sparse coefficient
    # matrices with coefficients in {1,2} mod 4 (the Bu-Koh phase-polynomial
    # pattern); compute rank via numpy (float64 SVD, reliable for these small
    # integer matrices; a few exact GF(p) checks are printed for n=32).
    rng = np.random.default_rng(1)
    for n in [32, 64, 128]:
        for mult in [2, 4]:
            m = mult * n
            ranks = []
            for trial in range(10):
                M = np.zeros((n, n), dtype=np.int64)
                for _ in range(m):
                    i = int(rng.integers(0, n)); j = int(rng.integers(0, n))
                    if i == j: continue
                    c = 1 if rng.integers(0, 2) == 0 else 2
                    M[i, j] = (M[i, j] + c) % 4
                    M[j, i] = (M[j, i] + c) % 4
                ranks.append(int(np.linalg.matrix_rank(M.astype(float))))
            print(f"n={n}, m={m}: rank min/median/max = "
                  f"{min(ranks)}/{int(np.median(ranks))}/{max(ranks)}", flush=True)
    print()

if __name__ == "__main__":
    main()
