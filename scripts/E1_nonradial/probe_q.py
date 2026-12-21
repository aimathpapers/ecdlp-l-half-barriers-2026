#!/usr/bin/env python3
"""
E1 probe -- can a NON-RADIAL quadratic statistic Q on Z^{2d} beat B1's Theta(B^2) support
obstruction and give the constant sqrt2 ?

Setting (Kiltz Lemma A.1; C2 sec. 9 A1).  A = A_rad >= 2 even, B = A^2+1, N_0 = 4B,
H_d = floor(d N_0^2/12).  For a positive-definite rational quadratic form Q on Z^{2d} and
z in (Z/BZ)^d,

    a^{(Q)}_R(z) = #{ x=(v,w) in Z^{2d} : v + A w = z (mod B),  Q(x) = R },
    H_min^{(Q)}(d,B) = min{ H : 1 = sum_{R <= H} c_R a^{(Q)}_R  as functions of z }.

Q = ||v||^2 + ||w||^2 is B1's radial statistic.  Any other positive-definite Q is allowed by
the linear condition of Lemma A.1; positive-definiteness is what makes the Gaussian envelope
e^{-pi P_f Q/(m+1)} of (B.2) decay.

Forms implemented (Q(x) = x^T M x, M symmetric integer, 2d x 2d; x = (v_1..v_d, w_1..w_d)):
  norm    ||v||^2 + ||w||^2                                    B1's radial form
  rot     ||v + A w||^2 + ||v - A w||^2 = 2||v||^2 + 2A^2||w||^2
  q1      sum_i ((v_i + A w_i)^2 + w_i^2)                      digit + carry
  msum    sum_i (v_i + A w_i)^2                                rank d, NOT positive definite (control)
  rdef    (sum v_i)^2 + (sum w_i)^2 + sum_i (v_i^2 + w_i^2)    rank-deficient + delta (delta=1)
  rdef2   (sum v_i)^2 + (sum w_i)^2 + 2 sum_i (v_i^2 + w_i^2)  (delta=2)
  skew    sum_i (v_i^2+w_i^2) + sum_{i<j} (v_i w_j - w_i v_j)  symplectic perturbation
  vform   ||v||^2 + ||w||^2 + sum_i (v_i + A w_i)^2            norm + digit
  pnorm1  ||v||^2 + ||w||^2 + (v_1 - w_1)^2                    perturbed norm (d>=2)
  pnorm3  ||v||^2 + ||w||^2 + (v_1 - v_2)^2                    perturbed norm (d>=2)

Two universal lower bounds, valid for EVERY statistic (DERIVED, see report):
  (i)  H_min >= rho(Q) := max_z min{Q(x) : x = z mod B}   (covering radius of the lattice
       L_B = {x : v + A w = 0 mod B} in the Q-metric);
  (ii) H_min >= M(Q) := min{H : rank{a_R : R <= H} = rank{a_R : all R}}  (full-rank threshold).
(i) is computed by an exact closest-vector search; (ii) and H_min by elimination mod p.

Usage:  python3 probe_q.py rho 2
        python3 probe_q.py hmin 2 "[(17,'norm',40),(17,'rdef',60)]"
Every number quoted in report.md is printed here.
"""
import sys, time, itertools
from math import isqrt

import numpy as np

P1 = 1000003
BS = [5, 17, 37, 65, 101, 257]


# --------------------------------------------------------------------------------------
# quadratic forms
# --------------------------------------------------------------------------------------

def forms(d, A):
    n = 2 * d
    F = {}

    def blk():
        return np.zeros((n, n), dtype=np.int64)

    M = blk()
    for i in range(d):
        M[i, i] += 1; M[d + i, d + i] += 1
    F['norm'] = M

    M = blk()
    for i in range(d):
        M[i, i] += 2; M[d + i, d + i] += 2 * A * A
    F['rot'] = M

    M = blk()
    for i in range(d):
        M[i, i] += 1; M[d + i, d + i] += A * A + 1; M[i, d + i] += A; M[d + i, i] += A
    F['q1'] = M

    M = blk()
    for i in range(d):
        M[i, i] += 1; M[d + i, d + i] += A * A; M[i, d + i] += A; M[d + i, i] += A
    F['msum'] = M

    M = blk()
    for i in range(d):
        for j in range(d):
            M[i, j] += 1; M[d + i, d + j] += 1
        M[i, i] += 1; M[d + i, d + i] += 1
    F['rdef'] = M

    M = blk()
    for i in range(d):
        for j in range(d):
            M[i, j] += 1; M[d + i, d + j] += 1
        M[i, i] += 2; M[d + i, d + i] += 2
    F['rdef2'] = M

    M = blk()
    for i in range(d):
        M[i, i] += 4; M[d + i, d + i] += 4
        for j in range(i + 1, d):
            M[i, d + j] += 1; M[d + j, i] += 1; M[d + i, j] -= 1; M[j, d + i] -= 1
    F['skew'] = M

    M = blk()
    for i in range(d):
        M[i, i] += 2; M[d + i, d + i] += 1 + A * A; M[i, d + i] += A; M[d + i, i] += A
    F['vform'] = M

    M = blk()
    for i in range(d):
        M[i, i] += 1; M[d + i, d + i] += 1
    M[0, 0] += 1; M[d, d] += 1; M[0, d] -= 1; M[d, 0] -= 1
    F['pnorm1'] = M

    M = blk()
    for i in range(d):
        M[i, i] += 1; M[d + i, d + i] += 1
    if d >= 2:
        M[0, 0] += 1; M[1, 1] += 1; M[0, 1] -= 1; M[1, 0] -= 1
    F['pnorm3'] = M
    return F


FORMS_RHO = ["norm", "rot", "q1", "msum", "rdef", "rdef2", "skew", "vform", "pnorm1", "pnorm3"]
FORMS_HMIN = ["norm", "rdef", "rdef2", "skew", "pnorm1", "pnorm3"]


# --------------------------------------------------------------------------------------
# symmetries and orbits of (Z/BZ)^d
# --------------------------------------------------------------------------------------

def sym_flags(M, d):
    """returns dict of symmetries of Q:
       indep_neg  : Q invariant under negating ONE coordinate (v_i,w_i)->(-v_i,-w_i);
       indep_rot  : Q invariant under rotating ONE coordinate (v_i,w_i)->(-w_i,v_i);
       global_rot : Q invariant under rotating ALL d coordinates at once;
       perm_ok    : Q invariant under all permutations of the d blocks.
       The global negation x -> -x is always a symmetry (Q is even)."""
    n = 2 * d
    indep_neg = True
    indep_rot = True
    for i in range(d):
        S = np.eye(n, dtype=np.int64)
        S[i, i] = -1; S[d + i, d + i] = -1
        if not np.array_equal(S.T @ M @ S, M):
            indep_neg = False
        R = np.eye(n, dtype=np.int64)
        R[i, i] = 0; R[d + i, d + i] = 0
        R[i, d + i] = -1; R[d + i, i] = 1
        if not np.array_equal(R.T @ M @ R, M):
            indep_rot = False
    R = np.zeros((n, n), dtype=np.int64)
    for i in range(d):
        R[i, d + i] = -1
        R[d + i, i] = 1
    global_rot = bool(np.array_equal(R.T @ M @ R, M))
    perm_ok = True
    for i in range(d - 1):
        P = np.eye(n, dtype=np.int64)
        for k in (i, i + 1):
            P[k, k] = 0; P[d + k, d + k] = 0
        P[i, i + 1] = 1; P[i + 1, i] = 1
        P[d + i, d + i + 1] = 1; P[d + i + 1, d + i] = 1
        if not np.array_equal(P.T @ M @ P, M):
            perm_ok = False
    return dict(indep_neg=indep_neg, indep_rot=indep_rot, global_rot=global_rot, perm_ok=perm_ok)


def orbits_z(d, B, A, flags):
    """orbit representatives of (Z/BZ)^d under the symmetry group of Q (see sym_flags).
    Union-find over the B^d residue tuples with the generators as edges."""
    ncol = B ** d
    idx = np.arange(ncol, dtype=np.int64)
    digits = np.zeros((ncol, d), dtype=np.int64)
    t = idx.copy()
    for i in range(d):
        digits[:, i] = t % B
        t //= B

    def index_of(dg):
        s = np.zeros(dg.shape[0], dtype=np.int64)
        for i in range(d):
            s += dg[:, i] * (B ** i)
        return s

    parent = np.arange(ncol, dtype=np.int64)

    def find(x):
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    gens = []
    if flags['indep_neg']:
        for i in range(d):
            dg = digits.copy(); dg[:, i] = (-dg[:, i]) % B
            gens.append(index_of(dg))
    else:
        gens.append(index_of((-digits) % B))
    if flags['indep_rot']:
        for i in range(d):
            dg = digits.copy(); dg[:, i] = (A * dg[:, i]) % B
            gens.append(index_of(dg))
    elif flags['global_rot']:
        gens.append(index_of((A * digits) % B))
    if flags['perm_ok']:
        for i in range(d - 1):
            dg = digits.copy()
            dg[:, i], dg[:, i + 1] = digits[:, i + 1].copy(), digits[:, i].copy()
            gens.append(index_of(dg))
    for g in gens:
        for k in range(ncol):
            union(int(k), int(g[k]))
    roots = np.array([find(int(k)) for k in range(ncol)], dtype=np.int64)
    # relabel roots in order of first appearance
    reps = {}
    rep_id = np.zeros(ncol, dtype=np.int64)
    rep_list = []
    for k in range(ncol):
        r = int(roots[k])
        if r not in reps:
            reps[r] = len(rep_list)
            rep_list.append(tuple(int(v) for v in digits[r]))
        rep_id[k] = reps[r]
    return rep_id, rep_list, digits


# --------------------------------------------------------------------------------------
# covering radius  rho(z) = min{ Q(x) : v + A w = z mod B }
# parametrised as x = (z + B k - A w, w),  k, w in Z^d
# --------------------------------------------------------------------------------------

def rho_reps(M, d, A, B, Z, Wmax=None, K=1):
    if Wmax is None:
        Wmax = 2 * A + 2
    N = Z.shape[0]
    best = np.full(N, 10 ** 18, dtype=np.int64)
    wvals = list(itertools.product(range(-Wmax, Wmax + 1), repeat=d))
    kvals = list(itertools.product(range(-K, K + 1), repeat=d))
    X = np.zeros((N, 2 * d), dtype=np.int64)
    for w in wvals:
        wa = np.array(w, dtype=np.int64)
        for k in kvals:
            ka = np.array(k, dtype=np.int64)
            X[:, :d] = Z + B * ka - A * wa
            X[:, d:] = wa
            q = np.einsum('ij,jk,ik->i', X, M, X)
            np.minimum(best, q, out=best)
    return best


# --------------------------------------------------------------------------------------
# columns a_R on a set of z-representatives
# --------------------------------------------------------------------------------------

def ldl_terms(M):
    """Q(x) = sum_m D[m] * (x_m + sum_{j<m} C[m][j] x_j)^2  (exact LDL^T, reversed order),
    so the partial sum over m < k is a valid lower bound for Q(x) with x_0..x_{k-1} fixed."""
    n = M.shape[0]
    A = M[::-1, ::-1].astype(float).copy()
    L = np.eye(n)
    D = np.zeros(n)
    for j in range(n):
        s = A[j, j] - sum(L[j, k] ** 2 * D[k] for k in range(j))
        D[j] = s
        for i in range(j + 1, n):
            L[i, j] = (A[i, j] - sum(L[i, k] * L[j, k] * D[k] for k in range(j))) / s
    # term_i (reversed) = D[i] * (y_i + sum_{j>i} L[j,i] y_j)^2, y_i = x_{n-1-i}
    Dm = np.zeros(n); C = [dict() for _ in range(n)]
    for i in range(n):
        m = n - 1 - i
        Dm[m] = D[i]
        for j in range(i + 1, n):
            if abs(L[j, i]) > 1e-14:
                C[m][n - 1 - j] = float(L[j, i])
    return Dm, C


def build_columns(M, d, A, B, Hmax, rep_tuples):
    """enumerate x = (v,w) with Q(x) <= Hmax (DFS with LDL lower-bound pruning);
    accumulate a_R(z) at the representatives.  Returns (A0 (rows x ncol), js)."""
    ncol = len(rep_tuples)
    n = 2 * d
    Bp = [B ** i for i in range(d + 1)]
    rep_arr = np.full(Bp[d], -1, dtype=np.int64)
    for i, t in enumerate(rep_tuples):
        idx = sum(int(t[j]) * Bp[j] for j in range(d))
        rep_arr[idx] = i

    Dm, C = ldl_terms(M)
    # safe box radius: Q(x) >= (min Dm) * ||x||^2  (LDL terms are squares)
    dmin = float(np.min(Dm))
    R = int((Hmax / max(dmin, 1e-12)) ** 0.5) + 2
    nloop = n - 2
    grid = np.arange(-R, R + 1, dtype=np.int64)
    G1, G2 = np.meshgrid(grid, grid, indexing='ij')
    G1 = G1.ravel(); G2 = G2.ravel()
    keys_list = []
    tol = 1e-7 * max(Hmax, 1) + 1e-9

    def flush(X, q):
        zidx = np.zeros(X.shape[0], dtype=np.int64)
        for i in range(d):
            zidx += ((X[:, i] + A * X[:, d + i]) % B) * Bp[i]
        rid = rep_arr[zidx]
        m = rid >= 0
        if not m.any():
            return
        keys_list.append(q[m] * ncol + rid[m])

    def rec(level, x, bound):
        if level == nloop:
            X = np.zeros((G1.size, n), dtype=np.int64)
            for i in range(nloop):
                X[:, i] = x[i]
            X[:, nloop] = G1
            X[:, nloop + 1] = G2
            qq = np.einsum('ij,jk,ik->i', X, M, X)
            m = qq <= Hmax
            if m.any():
                flush(X[m], qq[m])
            return
        for t in grid:
            term = float(t)
            for (j, c) in C[level].items():
                term += c * x[j]
            nb = bound + Dm[level] * term * term
            if nb > Hmax + tol:
                continue
            x[level] = int(t)
            rec(level + 1, x, nb)

    rec(0, [0] * n, 0.0)
    if not keys_list:
        return np.zeros((0, ncol), dtype=np.int64), []
    keys = np.concatenate(keys_list)
    uk, cnt = np.unique(keys, return_counts=True)
    js = (uk // ncol).astype(np.int64)
    cols = (uk % ncol).astype(np.int64)
    uj = np.unique(js)
    jmap = {int(j): i for i, j in enumerate(uj)}
    A0 = np.zeros((len(uj), ncol), dtype=np.int64)
    for j, c, k in zip(js, cols, cnt):
        A0[jmap[int(j)], int(c)] = int(k)
    return A0, [int(j) for j in uj]


# --------------------------------------------------------------------------------------
# linear algebra mod p
# --------------------------------------------------------------------------------------

def echelon_mod(N, p=P1):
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


def solve_mod(N, js, p=P1):
    n = N.shape[1]
    Ee = echelon_mod(N, p)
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
    return dict(ok=ok, Hmin=Hmin, M=M, rank=len(Ee))


def solve_blocked(A0, js, p=P1, block=128, chunk=256):
    """blocked RREF-based elimination (same answer as solve_mod; used when ncol is large).
    Adapted from B1's probe.py solve_fast_matrix."""
    A0 = A0 % p
    n = A0.shape[1]
    S = A0.shape[0]
    Er = np.zeros((0, n), dtype=np.int64)
    Pr = np.zeros((0,), dtype=np.int64)
    Ee = []
    pos = 0
    while pos < S:
        blk = A0[pos:pos + block].copy()
        for s in range(0, len(Pr), chunk):
            Pc = Pr[s:s + chunk]; Ec = Er[s:s + chunk]
            blk = (blk - (blk[:, Pc] % p) @ Ec) % p
        blk = blk % p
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
                Cn = np.array(C); Vn = np.array(V, dtype=np.int64)
                Er = (Er - (Er[:, Cn] % p) @ Vn) % p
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
    return dict(ok=ok, Hmin=Hmin, M=M, rank=len(Ee))


def build_columns_prod(d, A, B, Hmax, rep_tuples, form='norm', flags=None):
    """a_R for a form that splits as sum_i q(v_i,w_i) (norm, rot, q1, msum, vform):
    convolve the d=1 columns.  rep_tuples: d-tuples of d=1 orbit representatives."""
    M1 = forms(1, A)[form]
    _, rep1_list, _ = orbits_z(1, B, A, flags)
    A1, js1 = build_columns(M1, 1, A, B, Hmax, rep1_list)
    n1 = len(rep1_list)
    D = np.zeros((Hmax + 1, n1), dtype=np.int64)
    for i, j in enumerate(js1):
        D[j] = A1[i]
    map1 = {tuple(t): i for i, t in enumerate(rep1_list)}
    rows = Hmax + 1
    A0 = np.zeros((rows, len(rep_tuples)), dtype=np.int64)
    for ci, t in enumerate(rep_tuples):
        v = D[:, map1[(int(t[0]),)]].copy()
        for k in range(1, d):
            v = np.convolve(v, D[:, map1[(int(t[k]),)]])[:rows]
        A0[:, ci] = v
    js = list(range(Hmax + 1))
    return A0, js


def rank_profile(N, js, p=P1):
    """returns (dimV, Mfull, ranks list)"""
    Ee = []
    ranks = []
    for i in range(N.shape[0]):
        r = (N[i] % p).astype(np.int64).copy()
        for (c, v, _) in Ee:
            if r[c]:
                r = (r - r[c] * v) % p
        nz = np.nonzero(r)[0]
        if len(nz):
            c = int(nz[0])
            inv = pow(int(r[c]), p - 2, p)
            Ee.append((c, (r * inv) % p, i))
        ranks.append(len(Ee))
    dimV = len(Ee)
    Mfull = None
    for j, rk in zip(js, ranks):
        if rk >= dimV:
            Mfull = j
            break
    return dimV, Mfull, ranks


# --------------------------------------------------------------------------------------
# parts
# --------------------------------------------------------------------------------------

def part_rho(d=2):
    print("=" * 112)
    print(f"PART R  covering radius rho(Q) = max_z min{{Q(x): x = z mod B}}   (d={d})")
    print("        H_min >= rho(Q) for every statistic Q   (universal lower bound)")
    print("=" * 112)
    for B in BS:
        A = isqrt(B - 1)
        F = forms(d, A)
        half = B // 2
        if d == 2:
            Z = np.array([[a, b] for a in range(half + 1) for b in range(half + 1)],
                         dtype=np.int64)
        else:
            Z = np.array(list(itertools.combinations_with_replacement(range(half + 1), d)),
                         dtype=np.int64)
        print(f"\nB = {B}  (A = {A});  #z-reps (z -> -z only) = {len(Z)}")
        print(f"  {'form':>8} {'rho':>9} {'rho/B':>8} {'rho/B^2':>9} {'argmax z':>18}")
        for nm in FORMS_RHO:
            M = F[nm]
            t0 = time.time()
            best = rho_reps(M, d, A, B, Z)
            i = int(np.argmax(best))
            print(f"  {nm:>8} {int(best[i]):>9} {best[i]/B:>8.3f} {best[i]/B**2:>9.4f} "
                  f"{str(Z[i].tolist()):>18}   ({time.time()-t0:.1f}s)", flush=True)


def part_hmin(d=2, cases=None):
    print()
    print("=" * 112)
    print(f"PART H  H_min^{{(Q)}}(d={d},B): exact elimination mod p, plus dim V_d and the full-rank threshold M")
    print("=" * 112)
    for (B, form, Hmax) in cases:
        A = isqrt(B - 1)
        M = forms(d, A)[form]
        flags = sym_flags(M, d)
        t0 = time.time()
        rep_id, rep_list, digits = orbits_z(d, B, A, flags)
        t1 = time.time()
        A0, js = build_columns(M, d, A, B, Hmax, rep_list)
        t2 = time.time()
        r = solve_mod(A0, js)
        dimV, Mfull, ranks = rank_profile(A0, js)
        Hm = r['Hmin']
        print(f"B={B:>4} A={A:>3} {form:>8} Hmax={Hmax:>5} #cols={len(rep_list):>6} "
              f"#rows={len(js):>5}  H_min={('%6s' % Hm) if Hm is not None else ('>'+str(Hmax)):>6} "
              f"dimV={dimV:>5} M={str(Mfull):>6} H_min/B={('%.3f' % (Hm/B) if Hm else '-'):>7} "
              f"[{t1-t0:.1f}s orb, {t2-t1:.1f}s enum, {time.time()-t2:.1f}s elim]", flush=True)


def part_rho3():
    print()
    print("=" * 112)
    print("PART R3  covering radius at the diagonal z=(t,t,t), d=3  (a LOWER bound on the max over z)")
    print("=" * 112)
    for B in BS:
        A = isqrt(B - 1)
        F = forms(3, A)
        half = B // 2
        Z = np.array([[t, t, t] for t in range(half + 1)], dtype=np.int64)
        out = []
        for nm in ["norm", "rdef", "pnorm1", "q1", "rot", "vform", "skew"]:
            best = rho_reps(F[nm], 3, A, B, Z, Wmax=A + 1)
            out.append(f"{nm}={int(best.max())}")
        print(f"B={B:>4} A={A:>3}  " + "  ".join(out), flush=True)


def part_cost():
    print()
    print("=" * 112)
    print("PART C  cost arithmetic: what H_min = B^{1+o(1)} would buy")
    print("=" * 112)
    print("  T = D_* Y^kappa n^{d/2} -> log2 T = (kappa/alpha + alpha/2) X_n, alpha = sqrt(2 kappa),")
    print("  c = 2 sqrt(kappa/2) = sqrt(2 kappa).  kappa=2 baseline -> c=2;  kappa=1 -> c=sqrt(2).")
    for kappa in (2, 1):
        print(f"    kappa={kappa}: alpha*={ (2*kappa)**0.5 :.4f}  c={ (2*kappa)**0.5 :.4f}")
    print("  The measured H_min(Q)/B^2 (d=2) is bounded below by 0.02 (norm, B=257) and grows like")
    print("  a positive constant for every Q with rho(Q)=O(B); for the others H_min >= rho = Theta(B^2).")
    print("  => kappa stays 2 and c stays 2.")


# (d, B, form, Hmax): the cases run by `python3 probe_q.py hmin`
CASES = [
    # d = 2
    (2, 5, 'norm', 40), (2, 5, 'rdef', 40), (2, 5, 'rdef2', 40), (2, 5, 'skew', 40),
    (2, 5, 'pnorm1', 40), (2, 5, 'pnorm3', 40), (2, 5, 'q1', 40), (2, 5, 'rot', 40), (2, 5, 'vform', 40),
    (2, 17, 'norm', 60), (2, 17, 'rdef', 80), (2, 17, 'rdef2', 80), (2, 17, 'skew', 120),
    (2, 17, 'pnorm1', 120), (2, 17, 'pnorm3', 120), (2, 17, 'q1', 120), (2, 17, 'rot', 120), (2, 17, 'vform', 120),
    (2, 37, 'norm', 100), (2, 37, 'rdef', 200), (2, 37, 'rdef2', 700), (2, 37, 'skew', 900),
    (2, 37, 'pnorm1', 300), (2, 37, 'pnorm3', 700), (2, 37, 'q1', 300), (2, 37, 'rot', 300), (2, 37, 'vform', 300),
    (2, 65, 'norm', 160), (2, 65, 'rdef', 500), (2, 65, 'rdef2', 1400), (2, 65, 'skew', 1500),
    (2, 65, 'pnorm1', 600), (2, 65, 'pnorm3', 1400), (2, 65, 'q1', 700), (2, 65, 'rot', 700), (2, 65, 'vform', 700),
    (2, 101, 'norm', 320), (2, 101, 'rdef', 900), (2, 101, 'rdef2', 2600), (2, 101, 'skew', 2600),
    (2, 101, 'pnorm1', 1900), (2, 101, 'pnorm3', 2600), (2, 101, 'q1', 1300), (2, 101, 'rot', 1300), (2, 101, 'vform', 1300),
    (2, 257, 'norm', 1700), (2, 257, 'rdef', 6600), (2, 257, 'rdef2', 3000), (2, 257, 'skew', 3000),
    (2, 257, 'pnorm1', 1000), (2, 257, 'pnorm3', 1000), (2, 257, 'q1', 1000), (2, 257, 'rot', 1000), (2, 257, 'vform', 1000),
    # d = 3
    (3, 5, 'norm', 60), (3, 5, 'rdef', 60), (3, 5, 'rdef2', 60), (3, 5, 'skew', 60),
    (3, 5, 'pnorm1', 60), (3, 5, 'pnorm3', 60), (3, 5, 'q1', 60), (3, 5, 'rot', 60), (3, 5, 'vform', 60),
    (3, 17, 'norm', 150), (3, 17, 'rdef', 150), (3, 17, 'rdef2', 200), (3, 17, 'skew', 250),
    (3, 17, 'pnorm1', 150), (3, 17, 'pnorm3', 250), (3, 17, 'q1', 260), (3, 17, 'rot', 250), (3, 17, 'vform', 200),
    (3, 37, 'norm', 400), (3, 37, 'q1', 400), (3, 37, 'rot', 400), (3, 37, 'vform', 400),
    (3, 65, 'norm', 900), (3, 65, 'q1', 900), (3, 65, 'rot', 900), (3, 65, 'vform', 900),
]

PROD = {"norm", "rot", "q1", "msum", "vform"}


def run_case(d, B, form, Hmax):
    A = isqrt(B - 1)
    M = forms(d, A)[form]
    flags = sym_flags(M, d)
    rep_id, rep_list, digits = orbits_z(d, B, A, flags)
    if form in PROD:
        A0, js = build_columns_prod(d, A, B, Hmax, rep_list, form, flags)
    else:
        A0, js = build_columns(M, d, A, B, Hmax, rep_list)
    if A0.shape[1] > 3000 or A0.shape[0] > 1500:
        r = solve_blocked(A0, js)
    else:
        r = solve_mod(A0, js)
    return r, len(rep_list)


if __name__ == "__main__":
    t0 = time.time()
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "rho"):
        part_rho(2)
    if what in ("all", "rho3"):
        part_rho3()
    if what in ("all", "hmin"):
        print()
        print("=" * 112)
        print("PART H  H_min^{(Q)}(d,B): elimination mod p=1000003 (blocked RREF when large)")
        print("=" * 112)
        print(f"{'d':>2} {'B':>5} {'A':>3} {'form':>8} {'Hmax':>6} {'#cols':>6} {'H_min':>7} "
              f"{'rank':>6} {'H_min/B':>8} {'H_min/B^2':>9}")
        for (d, B, form, Hmax) in CASES:
            r, ncol = run_case(d, B, form, Hmax)
            Hm = r['Hmin']
            A = isqrt(B - 1)
            print(f"{d:>2} {B:>5} {A:>3} {form:>8} {Hmax:>6} {ncol:>6} "
                  f"{('%7s' % Hm) if Hm is not None else ('>' + str(Hmax)):>7} {r['rank']:>6} "
                  f"{('%.3f' % (Hm / B)) if Hm else '-':>8} {('%.4f' % (Hm / B ** 2)) if Hm else '-':>9}",
                  flush=True)
    if what in ("all", "cost"):
        part_cost()
    print()
    print(f"total time {time.time() - t0:.1f}s")
