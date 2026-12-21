#!/usr/bin/env python3
"""
F5 -- higher complete sums: the E^(2k) generalization of Kiltz Sections 16-21.

Checks, for A = E^(2k), g0 = 2k:
  (A) plane family V_X = span{u_j(X)} in F_l^(2k), isotropic, pairwise trivial
      intersections, generators affine in X;
  (B) the lattice lemma 16.1 in dimension 2k:
        Lambda_V = {z in Z^(2k) : z mod l in V},
        is l^(-1/2) Lambda_V isometric to Z^(2k) ?  (i.e. M M^T = l I exists)
  (C) the recovery identity of Section 21:  M u(X) = (X-x) s mod l,
      F(Y,u(X)) = Y^(2k) iff X = x, gcd with X^l - X = X - x.

Everything is exact integer / F_l arithmetic (sympy for HNF and LLL).
"""
import sys, itertools, random
import sympy as sp
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

random.seed(11)

# ---------------------------------------------------------------- F_l basics
def inv(a, l):
    return pow(a % l, -1, l)

def dot(u, v, l):
    return sum((a * b) for a, b in zip(u, v)) % l

def matvec(A, v, l):
    return [sum(A[i][j] * v[j] for j in range(len(v))) % l for i in range(len(A))]

def rank_mod(M, l):
    """rank of a list-of-lists matrix over F_l"""
    A = [row[:] for row in M]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % l:
                piv = i; break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        iv = inv(A[r][c], l)
        A[r] = [(x * iv) % l for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % l:
                f = A[i][c] % l
                A[i] = [(A[i][j] - f * A[r][j]) % l for j in range(n)]
        r += 1
        if r == m:
            break
    return r

# --------------------------------------------------- hyperbolic basis (16.1)
def sqrt_mod(a, l):
    """a square root of a mod l, brute force (small l only)"""
    a %= l
    for x in range(l):
        if x * x % l == a:
            return x
    return None

def a0_b0(l):
    """a0^2 + b0^2 = -1 mod l"""
    for a0 in range(l):
        b0 = sqrt_mod((-1 - a0 * a0) % l, l)
        if b0 is not None:
            return a0, b0
    return None

def hyperbolic_basis(l, g0):
    """g0 = 4m; returns e[0..g0/2-1], d[0..g0/2-1] in F_l^g0 (Kiltz (16.1) per block)"""
    assert g0 % 4 == 0
    a0, b0 = a0_b0(l)
    i2 = inv(2, l)
    e, d = [], []
    for b in range(g0 // 4):
        off = 4 * b
        def emb(t):
            v = [0] * g0
            for i, x in enumerate(t):
                v[off + i] = x % l
            return v
        e.append(emb([1, 0, a0, b0]))
        e.append(emb([0, 1, -b0, a0]))
        d.append(emb([1, 0, -a0, -b0]) if False else emb([(1 * i2) % l, 0, (-a0 * i2) % l, (-b0 * i2) % l]))
        d.append(emb([0, i2 % l, (b0 * i2) % l, (-a0 * i2) % l]))
    return e, d

def check_hyperbolic(e, d, l):
    k = len(e)
    ok = True
    for i in range(k):
        for j in range(k):
            ok &= dot(e[i], d[j], l) == (1 if i == j else 0)
            ok &= dot(e[i], e[j], l) == 0
            ok &= dot(d[i], d[j], l) == 0
    return ok

# ------------------------------------------------------------- plane families
def block_plane(e, d, l, X):
    """m = g0/4 blocks of Kiltz's plane; returns k = g0/2 generators"""
    m = len(e) // 2
    gens = []
    for b in range(m):
        gens.append([(e[2 * b][i] + X * d[2 * b + 1][i]) % l for i in range(len(e[0]))])
        gens.append([(e[2 * b + 1][i] - X * d[2 * b][i]) % l for i in range(len(e[0]))])
    return gens

def skew_invertible(k, l):
    """random invertible skew-symmetric k x k over F_l (k even)"""
    assert k % 2 == 0
    A = [[0] * k for _ in range(k)]
    while True:
        for i in range(k):
            for j in range(i + 1, k):
                A[i][j] = random.randrange(l)
                A[j][i] = (-A[i][j]) % l
        if rank_mod(A, l) == k:
            return A

def graph_plane(e, d, l, A0, X):
    """V_X = {(a, X A0 a)}; generators e_j + X * sum_i (A0)_{ij} d_i"""
    k = len(e)
    g0 = 2 * k
    gens = []
    for j in range(k):
        v = e[j][:]
        for i in range(k):
            c = (X * A0[i][j]) % l
            if c:
                v = [(v[t] + c * d[i][t]) % l for t in range(g0)]
        gens.append(v)
    return gens

def plane_ok(gens, l):
    """isotropy + dimension"""
    k = len(gens); g0 = len(gens[0])
    if rank_mod(gens, l) != k:
        return False
    for a in gens:
        for b in gens:
            if dot(a, b, l):
                return False
    return True

def intersect_trivial(gens1, gens2, l):
    return rank_mod(gens1 + gens2, l) == len(gens1) + len(gens2)

# --------------------------------------------------------- lattice of V (16.2)
def row_hnf(rows, n):
    """row-style Hermite normal form of an integer matrix given as a list of rows (m x n, m>=n)"""
    A = [list(map(int, r)) for r in rows]
    m = len(A)
    r = 0
    for c in range(n):
        # find pivot row with smallest nonzero |entry| in column c among rows >= r
        while True:
            nz = [i for i in range(r, m) if A[i][c] != 0]
            if not nz:
                break
            p = min(nz, key=lambda i: abs(A[i][c]))
            A[r], A[p] = A[p], A[r]
            done = True
            for i in range(r + 1, m):
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    A[i] = [A[i][j] - q * A[r][j] for j in range(n)]
                    if A[i][c] != 0:
                        done = False
            if done:
                break
        if r < m and A[r][c] != 0:
            # reduce above
            for i in range(r):
                q = A[i][c] // A[r][c]
                A[i] = [A[i][j] - q * A[r][j] for j in range(n)]
            r += 1
        if r == m:
            break
    return [row for row in A[:n] if any(row)]

def lattice_basis(gens, l):
    """Lambda = {z in Z^g0 : z mod l in V}; rows = basis, from row HNF of [gens ; l I]"""
    k = len(gens); g0 = len(gens[0])
    rows = [list(map(int, g)) for g in gens] + [[l if i == j else 0 for j in range(g0)] for i in range(g0)]
    B = row_hnf(rows, g0)
    assert len(B) == g0, (len(B), g0)
    return Matrix(B)

def lll_basis(B):
    return B.lll()

def find_orthonormal(B, l, g0, bound=3):
    """try to find g0 mutually orthogonal vectors of norm^2 = l in the lattice with rows B"""
    rows = [[int(x) for x in B.row(i)] for i in range(B.rows)]
    # enumerate short combinations
    cands = {}
    rng = range(-bound, bound + 1)
    for c in itertools.product(rng, repeat=g0):
        if all(x == 0 for x in c):
            continue
        v = [sum(c[i] * rows[i][t] for i in range(g0)) for t in range(g0)]
        n2 = sum(x * x for x in v)
        if n2 == l:
            key = tuple(v)
            cands[key] = v
    vecs = list(cands.values())
    # greedy: pick mutually orthogonal
    chosen = []
    for v in vecs:
        if all(dot(v, w, l) == 0 for w in chosen):
            chosen.append(v)
            if len(chosen) == g0:
                return chosen
    return chosen

# ---------------------------------------------------------- polynomial tools
def pmul(a, b, l):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % l
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r

def padd(a, b, l):
    n = max(len(a), len(b))
    r = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % l for i in range(n)]
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r

def psub(a, b, l):
    return padd(a, [(-x) % l for x in b], l)

def pmod(a, b, l):
    a = a[:]
    db = len(b) - 1
    ib = inv(b[-1], l)
    while len(a) - 1 >= db and any(a):
        if a[-1] == 0:
            a.pop(); continue
        c = a[-1] * ib % l
        shift = len(a) - 1 - db
        for i in range(db + 1):
            a[shift + i] = (a[shift + i] - c * b[i]) % l
        while len(a) > 1 and a[-1] == 0:
            a.pop()
    return a

def pgcd(a, b, l):
    a = [x % l for x in a]; b = [x % l for x in b]
    while any(b) and not (len(b) == 1 and b[0] == 0):
        a, b = b, pmod(a, b, l)
    # monic
    if a and a[-1] % l:
        iv = inv(a[-1], l)
        a = [(x * iv) % l for x in a]
    return a

def peval(a, x, l):
    r = 0
    for c in reversed(a):
        r = (r * x + c) % l
    return r

# --------------------------------------------------------------- the checks
def run(g0, l, family, xval, verbose=True):
    k = g0 // 2
    e, d = hyperbolic_basis(l, g0)
    assert check_hyperbolic(e, d, l), "hyperbolic basis failed"
    A0 = None
    if family == 'block':
        gen = lambda X: block_plane(e, d, l, X)
    else:
        A0 = skew_invertible(k, l)
        gen = lambda X: graph_plane(e, d, l, A0, X)
    # (A) plane family
    iso = all(plane_ok(gen(X), l) for X in range(min(l, 6)))
    pair = True
    for X in range(min(l, 6)):
        for Y in range(X + 1, min(l, 6)):
            if not intersect_trivial(gen(X), gen(Y), l):
                pair = False
    # (B) lattice
    V = gen(xval)
    B = lattice_basis(V, l)
    # det of lattice must be l^k
    detB = abs(int(B.det()))
    BL = lll_basis(B)
    orth = find_orthonormal(BL, l, g0)
    ok_orth = len(orth) == g0
    # (C) recovery
    ok_rec = None
    if ok_orth:
        M = orth  # rows m_i, m_i.m_j = l delta_ij
        # rowspace mod l == V ; kernel mod l == V
        Mmod = [[x % l for x in row] for row in M]
        rs = rank_mod(Mmod + V, l) == k and rank_mod(Mmod, l) == g0 - k
        # s = M d_2 mod l  (block 0's d_2 = d[1])
        s = matvec(Mmod, d[1], l)
        # M u_0(X) = (X-x) s  for u_0 = first generator e[0] + X d[1]
        u0 = lambda X: [(e[0][i] + X * d[1][i]) % l for i in range(g0)]
        ident = all(matvec(Mmod, u0(X), l) == [((X - xval) * si) % l for si in s] for X in range(min(l, 7)))
        # F(Y,u0(X)) mod l : roots r_i(X) = (m_i.u0(X))^2, quadratic polys in X
        roots = []
        for i in range(g0):
            # m_i . u0(X) = (m_i.e_1) + X (m_i.d_2) : linear poly in X
            lin = [dot(M[i], e[0], l), dot(M[i], d[1], l)]
            roots.append(pmul(lin, lin, l))
        # F(Y, u0(X)) = prod_i (Y - r_i(X)) ; coefficient of Y^{g0-h} = (-1)^h e_h(r)
        # elementary symmetric polys in the r_i (as polys in X)
        es = [[1]]  # e_0 = 1
        for r in roots:
            new = []
            for h in range(len(es) + 1):
                t = []
                if h < len(es):
                    t = es[h]
                if h >= 1:
                    t = padd(t, pmul(es[h - 1], r, l), l) if False else padd(t, pmul(es[h - 1], r, l), l)
                new.append(t)
            es = new
        # es[h] = e_h(r_1..r_g0); coeff of Y^{g0-h} = (-1)^h es[h]
        coeffs = [es[h] if h % 2 == 0 else [(-c) % l for c in es[h]] for h in range(g0 + 1)]
        # lowest power of Y present: find largest h with coeff nonzero (mod l as polynomial in X)
        hlow = None
        for h in range(1, g0 + 1):
            if any(c % l for c in coeffs[h]):
                hlow = h; break
        # at X = x all nonleading coeffs vanish; for X != x the lowest one is nonzero
        vanish_at_x = all(peval(c, xval, l) == 0 for c in coeffs[1:g0])
        nonvanish_else = all(peval(coeffs[hlow], X, l) != 0 for X in range(l) if X != xval)
        # exact shape of the lowest coefficient: (-1)^h (X-x)^(2h) * prod_{s_i != 0} s_i^2
        h = hlow
        pred = [0] * (2 * h + 1)
        pred[0] = 1
        for _ in range(2 * h):
            pred = pmul(pred, [(-xval) % l, 1], l)
        c = 1
        for si in s:
            if si:
                c = c * si * si % l
        pred = [(c * x) % l for x in pred]
        shape = (coeffs[h] == pred) or (coeffs[h] == [(-x) % l for x in pred])
        # gcd with X^l - X
        XlX = [0] * l + [1]
        XlX[1] = (-1) % l
        if hlow is not None:
            g = pgcd(coeffs[hlow], XlX, l)
        else:
            g = None
        ok_rec = dict(rowspace=rs, ident=ident, vanish_at_x=vanish_at_x,
                      nonvanish_else=nonvanish_else, hlow=hlow,
                      gcd=[c for c in g] if g else None,
                      gcd_is_X_minus_x=(g == [(-xval) % l, 1]),
                      coeff_shape=shape)
    return dict(g0=g0, l=l, family=family, iso=iso, pair=pair, det=detB,
                det_ok=(detB == l ** k), orth=ok_orth, rec=ok_rec)

if __name__ == '__main__':
    print("=== A. plane families + lattice lemma + recovery, E^(2k) ===")
    for g0, fams in [(4, ['block', 'graph']), (8, ['block', 'graph']), (12, ['block', 'graph'])]:
        for l in [5, 7, 13, 17, 29]:
            if g0 % 4: continue
            for fam in fams:
                if fam == 'graph' and g0 // 2 % 2: continue
                x = random.randrange(1, l)
                r = run(g0, l, fam, x)
                rec = r['rec']
                print(f"g0={g0:2d} l={l:3d} {fam:5s} x={x:2d} | iso={r['iso']} pair={r['pair']} "
                      f"det=l^k:{r['det_ok']} orthonormal_basis={r['orth']}"
                      + ("" if not rec else f" | rowsp={rec['rowspace']} ident={rec['ident']} "
                         f"vanish@x={rec['vanish_at_x']} nonvan_else={rec['nonvanish_else']} "
                         f"hlow={rec['hlow']} gcd=X-x:{rec['gcd_is_X_minus_x']}"))
