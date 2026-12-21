#!/usr/bin/env python3
"""
gadget_search.py -- exhaustive small search for a ONE-coordinate gadget that
implements the CCZ (3-bit AND) phase (-1)^{x1 x2 x3} by summing a quadratic
phase over y in [0,L):

    sum_{y=0}^{L-1} exp(2 pi i q(y,x)/N) = c * (-1)^{x1 x2 x3}   for all x in {0,1}^3,

with q(y,x) = alpha y^2 + y*(b0 + b1 x1 + b2 x2 + b3 x3) + q0(x), q0 quadratic.
Factorisation: S(x) = e(q0(x)) F(ell(x)), ell(x)=b0+b1x1+b2x2+b3x3,
F(ell) = sum_{y=0}^{L-1} e((alpha y^2 + ell y)/N).
Necessary conditions tested: (i) |F(ell(x))| independent of x; (ii) F(ell(x))
is a real multiple of a 2N-th root of unity; (iii) residual phases quadratic.
"""

import cmath, math, itertools, sys

CUBE = list(itertools.product((0, 1), repeat=3))
MONS = [[1, x[0], x[1], x[2], x[0]*x[1], x[0]*x[2], x[1]*x[2]] for x in CUBE]

def F_table(N, L, alpha):
    out = []
    for ell in range(N):
        s = 0j
        for y in range(L):
            s += cmath.exp(2j * math.pi * (alpha * y * y + ell * y) / N)
        out.append(s)
    return out

def phase_class(z, N, tol=1e-7):
    if abs(z) < 1e-12:
        return None
    ang = cmath.phase(z)
    k = round(ang * (2 * N) / (2 * math.pi)) % (2 * N)
    target = cmath.exp(2j * math.pi * k / (2 * N))
    if abs(z / abs(z) - target) < tol:
        return k
    return None

_pattern_cache = {}
def quad_patterns(N):
    """Set of normalised patterns (2q(x)-2q(0)) mod 2N for quadratic q mod N."""
    if N in _pattern_cache:
        return _pattern_cache[N]
    pats = set()
    twoN = 2 * N
    for coef in itertools.product(range(N), repeat=7):
        vals = [2 * sum(coef[k] * MONS[i][k] for k in range(7)) % twoN
                for i in range(8)]
        base = vals[0]
        pats.add(bytes((v - base) % twoN for v in vals))
    _pattern_cache[N] = pats
    return pats

def ell_tuples(N):
    out = []
    for b0 in range(N):
        for b1 in range(N):
            for b2 in range(N):
                for b3 in range(N):
                    out.append((b0, b1, b2, b3))
    return out

def search(N, L, alpha_max=None, verbose=False):
    alpha_max = N if alpha_max is None else alpha_max
    hits = []
    pats = quad_patterns(N)
    twoN = 2 * N
    btups = ell_tuples(N)
    for alpha in range(alpha_max):
        Ft = F_table(N, L, alpha)
        mags = [abs(z) for z in Ft]
        pcls = [phase_class(z, N) for z in Ft]
        for b0, b1, b2, b3 in btups:
            ls = [(b0 + b1*x[0] + b2*x[1] + b3*x[2]) % N for x in CUBE]
            vals = [Ft[l] for l in ls]
            m0 = abs(vals[0])
            if m0 < 1e-10:
                continue
            if any(abs(abs(v) - m0) > 1e-7 * max(1.0, m0) for v in vals):
                continue
            ks = [pcls[l] for l in ls]
            if any(k is None for k in ks):
                continue
            tvals = [(N * (CUBE[i][0]*CUBE[i][1]*CUBE[i][2]) - ks[i]) % twoN
                     for i in range(8)]
            base = tvals[0]
            pat = bytes((v - base) % twoN for v in tvals)
            if pat in pats:
                hits.append((N, L, alpha, (b0, b1, b2, b3)))
    return hits

def main():
    print("Exhaustive one-coordinate CCZ gadget search (N in {4,5,7,8}, L=2..8).")
    print("Testing necessary conditions (i)-(iii); a hit would be a solution.\n")
    total = 0
    from collections import Counter
    for N in [4, 5, 7, 8]:
        print(f"precomputing quadratic patterns mod {2*N} ...", flush=True)
        pats = quad_patterns(N)
        print(f"  {len(pats)} distinct normalised patterns", flush=True)
        for L in range(2, 9):
            hits = search(N, L)
            total += len(hits)
            if hits:
                img = Counter()
                for (Nn, Ll, alpha, b) in hits:
                    ls = [(b[0] + b[1]*x[0] + b[2]*x[1] + b[3]*x[2]) % N
                          for x in CUBE]
                    img[len(set(ls))] += 1
                print(f"N={N} L={L}: hits={len(hits)}, ell-image sizes={dict(img)}, "
                      f"alphas={sorted(set(h[2] for h in hits))}, example={hits[0]}", flush=True)
            else:
                print(f"N={N} L={L}: hits=0", flush=True)
    print("TOTAL HITS:", total)

if __name__ == "__main__":
    main()
