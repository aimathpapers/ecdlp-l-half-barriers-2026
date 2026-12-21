#!/usr/bin/env python3
"""
F5 -- does Kiltz's "two complete sums" construction (Sections 16-21, E^4) generalise to E^(2k)?

Runs, exactly:
  E1  plane family V_X = graph(X psi) in F_l^(2k) : isotropy, pairwise trivial
      intersection, generators affine in X.  (k = 2..6, several l)
  E2  split-form caveat: for 2k = 2 mod 4, does F_l^(2k) with the standard dot
      product admit a k-dim isotropic subspace?  (only when -1 is a square mod l)
  E3  Lemma 16.1 in dimension 2k:  Lambda_V = {z in Z^(2k) : z mod l in V},
      L_V = l^(-1/2) Lambda_V : is L_V isometric to Z^(2k) ?
      -> short-vector census (#norm1, #norm2, max orthogonal norm-1)
  E4  Section 21 recovery for the block family (m copies of Kiltz's plane) in
      every dimension 4m: M M^T = l I, M u(X) = (X-x) s, F(Y,u(X)) = Y^(2k) iff X=x,
      gcd with X^l - X equals X - x.
  E5  constants hidden in D_* as functions of g0 = 2k (b = 4^g0, delta = g0! 4^g0, ...)
"""
import itertools, random
from math import log2, factorial
import sympy as sp
from sympy import Matrix
import f5_lattice as F

random.seed(2026)

# ---------------------------------------------------------------- E1 / E2
def nullspace_mod(rows, n, l):
    """basis of {x in F_l^n : rows . x = 0} (rows given as list of vectors)"""
    A = [r[:] for r in rows]
    piv = []
    r = 0
    for c in range(n):
        p = None
        for i in range(r, len(A)):
            if A[i][c] % l:
                p = i; break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        iv = F.inv(A[r][c], l)
        A[r] = [(x * iv) % l for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % l:
                f = A[i][c] % l
                A[i] = [(A[i][j] - f * A[r][j]) % l for j in range(n)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-A[i][fc]) % l
        basis.append(v)
    return basis

def find_isotropic_basis(k, l, tries=400):
    """find k mutually orthogonal independent isotropic vectors in F_l^(2k), standard dot"""
    g0 = 2 * k
    chosen = []
    for j in range(k):
        sp_basis = nullspace_mod(chosen, g0, l) if chosen else [[1 if i == t else 0 for i in range(g0)] for t in range(g0)]
        got = None
        for _ in range(tries):
            c = [random.randrange(l) for _ in range(len(sp_basis))]
            if not any(c):
                continue
            v = [sum(c[i] * sp_basis[i][t] for i in range(len(c))) % l for t in range(g0)]
            if not any(v):
                continue
            if F.dot(v, v, l) == 0 and F.rank_mod(chosen + [v], l) == j + 1:
                got = v; break
        if got is None:
            return None
        chosen.append(got)
    return chosen

def hyperbolic_basis_from(E, l):
    """given maximal isotropic E = [e_1..e_k], find d_1..d_k with e_i.d_j = delta_ij, d_i.d_j = 0"""
    k = len(E); g0 = 2 * k
    W = []
    for j in range(k):
        # solve e_i . w = delta_ij : linear system in w (2k unknowns)
        A = [E[i][:] + [1 if i == j else 0] for i in range(k)]
        # gaussian elimination
        piv = []
        r = 0
        for c in range(g0):
            p = None
            for i in range(r, k):
                if A[i][c] % l:
                    p = i; break
            if p is None:
                continue
            A[r], A[p] = A[p], A[r]
            iv = F.inv(A[r][c], l)
            A[r] = [(x * iv) % l for x in A[r]]
            for i in range(k):
                if i != r and A[i][c] % l:
                    f = A[i][c] % l
                    A[i] = [(A[i][t] - f * A[r][t]) % l for t in range(g0 + 1)]
            piv.append(c); r += 1
            if r == k:
                break
        assert r == k, "pairing with E not surjective"
        free = [c for c in range(g0) if c not in piv]
        w = [0] * g0
        for i, pc in enumerate(piv):
            w[pc] = A[i][g0] % l
        # particular solution with free vars 0
        W.append(w)
    # d_j = w_j + sum_i a_ij e_i, with a_jl + a_lj = - w_j . w_l  (incl. diagonal)
    D = []
    half = F.inv(2, l)
    for j in range(k):
        d = W[j][:]
        for i in range(k):
            a = 0
            if i < j:
                a = (-F.dot(W[i], W[j], l)) % l
            elif i == j:
                a = (-F.dot(W[i], W[j], l) * half) % l
            d = [(d[t] + a * E[i][t]) % l for t in range(g0)]
        D.append(d)
    return D

def e1_check(k, l, trials=2):
    """V_X = {(X psi d, d)} = span{ d_i + X psi d_i }, psi skew; check the pencil"""
    g0 = 2 * k
    E = find_isotropic_basis(k, l)
    if E is None:
        return 'no isotropic k-subspace'
    d = hyperbolic_basis_from(E, l)
    e = E
    ok = True
    if k % 2:
        return 'k odd: every skew k x k is singular -> no affine pencil (see report Lemma 2.1)'
    for _ in range(trials):
        P = [[0] * k for _ in range(k)]
        while True:
            for i in range(k):
                for j in range(i + 1, k):
                    P[i][j] = random.randrange(l); P[j][i] = (-P[i][j]) % l
            if F.rank_mod(P, l) == k:
                break
        def gen(X):
            out = []
            for j in range(k):
                v = d[j][:]
                for i in range(k):
                    c = (X * P[i][j]) % l
                    if c:
                        v = [(v[t] + c * e[i][t]) % l for t in range(g0)]
                out.append(v)
            return out
        for X in range(min(l, 5)):
            if not F.plane_ok(gen(X), l):
                ok = False
        for X in range(min(l, 5)):
            for Y in range(X + 1, min(l, 5)):
                if not F.intersect_trivial(gen(X), gen(Y), l):
                    ok = False
    return ok

def e2_check(k, l):
    """does F_l^(2k) with the standard dot product contain a k-dim isotropic subspace?"""
    return find_isotropic_basis(k, l) is not None

def e1b_search(k, l, trials=4000):
    """random search for ANY affine pencil V_X = rowspace([I+XC | XD]), D skew, DC^T = CD,
       with V_X pairwise disjoint over P^1(F_l).  (Lemma 2.1 says: exists iff k even.)"""
    def test(C, D):
        def rows(X):
            A = [[0] * (2 * k) for _ in range(k)]
            for i in range(k):
                for j in range(k):
                    A[i][j] = ((1 if i == j else 0) + X * C[i][j]) % l
                    A[i][k + j] = (X * D[i][j]) % l
            return A
        inf = [[C[i][j] for j in range(k)] + [D[i][j] for j in range(k)] for i in range(k)]
        if F.rank_mod(inf, l) < k:
            return False
        for X in range(l):
            if F.rank_mod(rows(X) + inf, l) < 2 * k:
                return False
        for X in range(l):
            for Y in range(X + 1, l):
                if F.rank_mod(rows(X) + rows(Y), l) < 2 * k:
                    return False
        return True
    for _ in range(trials):
        C = [[random.randrange(l) for _ in range(k)] for _ in range(k)]
        D = [[0] * k for _ in range(k)]
        for i in range(k):
            for j in range(i + 1, k):
                D[i][j] = random.randrange(l); D[j][i] = (-D[i][j]) % l
        if any(any(r) for r in D) and test(C, D):
            return True
    return False

# ---------------------------------------------------------------- E3
def e3_census(g0, l, family, xval=3):
    import f5_shortvec as S
    r = S.analyse(g0, l, family, xval)
    return r

# ---------------------------------------------------------------- E4
def block_M(l, m):
    """block diagonal of m copies of the E^4 matrix M (found by LLL in dim 4)"""
    e, d = F.hyperbolic_basis(l, 4)
    V = F.block_plane(e, d, l, 3)
    B = F.lattice_basis(V, l)
    BL = F.lll_basis(B)
    rows = [[int(BL.row(i)[t]) for t in range(4)] for i in range(4)]
    # check it is l * identity Gram
    G = [[sum(rows[i][t] * rows[j][t] for t in range(4)) for j in range(4)] for i in range(4)]
    assert all(G[i][i] == l for i in range(4)) and all(G[i][j] == 0 for i in range(4) for j in range(4) if i != j)
    return rows, e, d

def e4_recovery(l, m, xval=3):
    """block family in dim 4m; M block diagonal; check (16.2), Mu(X)=(X-x)s, gcd"""
    g0 = 4 * m
    M4, e4, d4 = block_M(l, m)
    # build global hyperbolic basis and plane
    e, d = F.hyperbolic_basis(l, g0)
    V = F.block_plane(e, d, l, xval)
    # block diagonal M
    M = [[0] * g0 for _ in range(g0)]
    for b in range(m):
        for i in range(4):
            for j in range(4):
                M[4 * b + i][4 * b + j] = M4[i][j]
    # M M^T = l I ?
    MMt = [[sum(M[i][t] * M[j][t] for t in range(g0)) % l for j in range(g0)] for i in range(g0)]
    ok_gram = all(MMt[i][i] == l % l for i in range(g0)) and all(MMt[i][j] == 0 for i in range(g0) for j in range(g0) if i != j)
    Mmod = [[x % l for x in row] for row in M]
    # rowspace = V, kernel = V
    ok_kernel = all(F.matvec(Mmod, v, l) == [0] * g0 for v in V)
    ok_rowspace = F.rank_mod(Mmod + V, l) == g0 // 2
    # s = M d_2 (block 0's d_2 = d[1]); u_0(X) = e[0] + X d[1]
    s = F.matvec(Mmod, d[1], l)
    u0 = lambda X: [(e[0][i] + X * d[1][i]) % l for i in range(g0)]
    ok_ident = all(F.matvec(Mmod, u0(X), l) == [((X - xval) * si) % l for si in s] for X in range(l))
    # F(Y,u0(X)) = prod_i (Y - r_i(X)), r_i = (m_i.u0(X))^2
    roots = []
    for i in range(g0):
        lin = [F.dot(M[i], e[0], l), F.dot(M[i], d[1], l)]
        roots.append(F.pmul(lin, lin, l))
    es = [[1]]
    for r in roots:
        new = []
        for h in range(len(es) + 1):
            t = es[h] if h < len(es) else []
            if h >= 1:
                t = F.padd(t, F.pmul(es[h - 1], r, l), l)
            new.append(t)
        es = new
    coeffs = [es[h] if h % 2 == 0 else [(-c) % l for c in es[h]] for h in range(g0 + 1)]
    hlow = None
    for h in range(1, g0 + 1):
        if any(c % l for c in coeffs[h]):
            hlow = h; break
    vanish_at_x = all(F.peval(c, xval, l) == 0 for c in coeffs[1:g0])
    nonvanish = all(F.peval(coeffs[hlow], X, l) != 0 for X in range(l) if X != xval)
    XlX = [0] * l + [1]; XlX[1] = (-1) % l
    g = F.pgcd(coeffs[hlow], XlX, l)
    return dict(g0=g0, l=l, m=m, ok_gram=ok_gram, ok_kernel=ok_kernel, ok_rowspace=ok_rowspace,
                ok_ident=ok_ident, hlow=hlow, vanish_at_x=vanish_at_x, nonvanish=nonvanish,
                gcd_is_X_minus_x=(g == [(-xval) % l, 1]), s=s)

# ---------------------------------------------------------------- E5
def e5_constants():
    rows = []
    for g0 in [4, 8, 12, 16, 20, 24]:
        b = 4 ** g0
        delta = factorial(g0) * 4 ** g0
        astar = 12 * g0 + 1
        Jmax = 4 * (delta + astar + g0 + 5)
        log2_m0 = log2(factorial(g0)) + g0 * log2(Jmax)
        rows.append((g0, log2(b), log2(delta), astar, log2_m0))
    return rows

if __name__ == '__main__':
    print("=== E1: plane family V_X = graph(X psi) in F_l^(2k), standard dot product ===")
    for k in [2, 3, 4, 5, 6]:
        for l in [5, 7, 13, 17]:
            r = e1_check(k, l)
            print(f"k={k} 2k={2*k} l={l:2d} : pencil V_X exists and is pairwise disjoint: {r}")
    print()
    print("=== E1b: random search over ALL affine pencils (C,D), k odd: none exists ===")
    for k in [3, 5]:
        for l in [5, 7]:
            print(f"k={k} 2k={2*k} l={l:2d} : pencil found in 4000 random (C,D)? {e1b_search(k, l)}")
    print()
    print()
    print("=== E2: split-form caveat: isotropic k-subspace in F_l^(2k), standard dot ===")
    for k in [2, 3, 4, 5]:
        for l in [5, 7, 13, 17]:
            print(f"k={k} 2k={2*k} l={l:2d} : {e2_check(k, l)}   (-1 square mod l: {F.sqrt_mod(l-1, l) is not None})")
    print()
    print("=== E3: lattice census L_V = l^(-1/2) Lambda_V, block vs generic psi ===")
    for g0 in [4, 8, 12, 16]:
        for fam in ['block', 'graph']:
            for l in [7, 13]:
                r = e3_census(g0, l, fam)
                print(f"2k={g0:2d} {fam:5s} l={l:2d} : #norm1={r['num_norm1']:3d} "
                      f"#norm2={r['num_norm2']:5d} max_orth_norm1={r['n_orth']:2d} diag={r['diag']}")
    print()
    print("=== E4: recovery, block family in dim 4m ===")
    for m in [1, 2, 3, 4]:
        for l in [7, 13, 17]:
            r = e4_recovery(l, m)
            print(f"2k={4*m:2d} l={l:2d} : MM^T=lI {r['ok_gram']} kernel {r['ok_kernel']} rowspace {r['ok_rowspace']} "
                  f"ident {r['ok_ident']} h={r['hlow']} vanish@x {r['vanish_at_x']} nonvanish {r['nonvanish']} "
                  f"gcd=X-x {r['gcd_is_X_minus_x']}  s={r['s']}")
    print()
    print("=== E5: constants hidden in D_* (g0 = 2k) ===")
    print("g0   log2 b=4^g0   log2 delta=g0!4^g0   a*    log2 m0 (m0 > g0! Jmax^g0)")
    for g0, lb, ld, a, lm in e5_constants():
        print(f"{g0:3d}  {lb:10.1f}   {ld:14.1f}    {a:4d}   {lm:10.1f}")
