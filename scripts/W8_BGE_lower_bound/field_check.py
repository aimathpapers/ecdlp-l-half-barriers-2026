#!/usr/bin/env python3
"""
field_check.py -- the algebraic-output obstruction.

For G=0, a BoxGauss sum S = sum_{x in B} exp(2 pi i Q(x)/N) lies in Q(zeta_N).
For an incomplete (aperiodic) box sum it is typically not rational; for a
complete period it is a Gauss sum (poly-time computable, in a quadratic field
or Q).  A many-one reduction to an integer #SAT count needs S to determine an
integer; the generic algebraic value does not lie in a small field.

Checks:
  1. minimal polynomials of 1 + zeta_N^a for N=5,7 (degree 4,6).
  2. S for d=1, L=2,3, N=5,7 and d=2, L=2, N=5: minimal polynomial degree.
  3. complete period L=N: S is a Gauss sum; compare with the incomplete value.
  4. trace identity for prime N: Tr(S) = N * #{x in B : Q(x)=0 mod N} - |B|.
"""

import cmath, math, itertools
import sympy as sp

def e(x):
    return cmath.exp(2j * math.pi * x)

def S_sum(coeffs, d, L, N, box=None):
    """coeffs: dict (i,j)->int for i<=j plus ('c',)->int, Q(x)=sum c_ij x_i x_j.
    box: list of (a_i, L_i); default [0,L)^d."""
    if box is None:
        box = [(0, L)] * d
    tot = 0j
    ranges = [range(a, a + l) for (a, l) in box]
    for x in itertools.product(*ranges):
        q = coeffs.get(('c',), 0)
        for key, c in coeffs.items():
            if key == ('c',):
                continue
            i, j = key
            q += c * x[i] * x[j]
        tot += e(q / N)
    return tot

def minpoly_deg(expr):
    try:
        mp = sp.minimal_polynomial(expr)
        return sp.degree(mp), mp
    except Exception as ex:
        return None, str(ex)

def main():
    print("== 1. 1 + zeta_N^a for prime N: minimal polynomial degrees ==")
    for N in [5, 7, 11]:
        z = sp.exp(2*sp.pi*sp.I/N)
        for a in [1, 2]:
            deg, mp = minpoly_deg(1 + z**a)
            print(f"N={N}, a={a}: degree={deg}, minpoly={mp}")

    print("\n== 2. incomplete d=1 sums S = sum_{x=0}^{L-1} e(a x^2/N) ==")
    for N in [5, 7]:
        z = sp.exp(2*sp.pi*sp.I/N)
        for L in [2, 3, 4]:
            for a in [1, 2]:
                S = sum(z**(a*x*x) for x in range(L))
                deg, mp = minpoly_deg(sp.expand(S))
                print(f"N={N} L={L} a={a}: degree={deg}, S={sp.simplify(S)}")
    print("\n== 2b. d=2, L=2, N=5: S = sum_{x,y in {0,1}} e((a x^2 + b xy + c y^2)/5) ==")
    z = sp.exp(2*sp.pi*sp.I/5)
    seen = {}
    for a in range(5):
        for b in range(5):
            for c in range(5):
                S = sum(z**(a*x*x + b*x*y + c*y*y) for x in (0,1) for y in (0,1))
                deg, mp = minpoly_deg(sp.expand(S))
                seen.setdefault(deg, 0)
                seen[deg] += 1
    print("degree distribution over 125 phases:", seen)

    print("\n== 3. complete period L=N: Gauss sum vs incomplete ==")
    for N in [5, 7]:
        z = sp.exp(2*sp.pi*sp.I/N)
        for a in [1, 2]:
            Sfull = sum(z**(a*x*x) for x in range(N))
            Sinc = sum(z**(a*x*x) for x in range(2))
            degf, mpf = minpoly_deg(sp.expand(Sfull))
            degi, mpi = minpoly_deg(sp.expand(Sinc))
            print(f"N={N} a={a}: complete S={sp.simplify(Sfull)} (deg {degf}); "
                  f"incomplete L=2 S={sp.simplify(Sinc)} (deg {degi})")
            if a == 1:
                print(f"   numeric complete S = {complex(Sfull.evalf())}, "
                      f"S^2 = {sp.simplify(Sfull**2)}")

    print("\n== 4. trace identity for prime N: Tr(S) = N*#zeros - |B| ==")
    for N in [5, 7]:
        for d, L in [(1, 2), (1, 3), (2, 2)]:
            for trial in range(5):
                # random quadratic Q with integer coefficients mod N
                coeffs = {('c',): 0}
                for i in range(d):
                    for j in range(i, d):
                        coeffs[(i, j)] = (trial * 7 + 3*i + 5*j + 1) % N
                B = list(itertools.product(range(L), repeat=d))
                # trace over k=1..N-1 of S(kQ) equals sum_x sum_{k=1}^{N-1} e(k Q(x)/N)
                tr = sum(S_sum({key: (val * k) % N for key, val in coeffs.items()}, d, L, N)
                         for k in range(1, N))
                zeros = 0
                for x in B:
                    q = sum(coeffs.get((i, j), 0) * x[i] * x[j]
                            for i in range(d) for j in range(i, d))
                    if q % N == 0:
                        zeros += 1
                pred = N * zeros - len(B)
                print(f"N={N} d={d} L={L} trial={trial}: Tr(S)={tr.real:.6f}+{tr.imag:.1e}i, "
                      f"N*zeros-|B|={pred}, diff={abs(tr - pred):.2e}")
        print()

if __name__ == "__main__":
    main()
