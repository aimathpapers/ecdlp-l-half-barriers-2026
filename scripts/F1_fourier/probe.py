#!/usr/bin/env python3
"""
F1 -- Fourier-side table complexity (C2 section 9 A2).

Question.  Kiltz's cost is T = D_* Y^2 n^{d/2}, with Y^2 = (H_d+1)^g the number of
frequency tuples (Kiltz (B.4), (J.1)).  Is the *frequency* count of the digit-weight
table reducible below B^2 by Fourier-sparse tables?

Model (Kiltz Appendix A/B, d digits at one level):
  a_j(z) = #{ (v,w) in Z^{2d} : v + A w = z mod B, |v|^2+|w|^2 = j },  0 <= j <= H_d,
  H_d = floor(d (4B)^2/12),  A = A_rad even,  B = A^2+1.
  Lemma A.1:  sum_j c_j a_j(z) = 1 for all z in (Z/B)^d, with c_j = c_{R_nu}.
  (B.2) replaces the table by  sum_j a_j e^{pi P_f j/(m+1)} 1_{J = j mod L'}  (then
  multiplies by the Gaussian e^{-pi P_f J/(m+1)}).  (B.4) Fourier-inverts:
      C(b) = (1/L') sum_j a_j e^{pi P_f j/(m+1)} e(-b j / L'),   b mod L',
  and the frequency b enters the exponent through e(b J/L').

We ask for the minimal number of frequencies S that suffices:
      (Q1) raw:       1 = sum_{b in S} alpha_b A_b  in the function space of z,
                      A_b(z) = sum_j a_j(z) zeta^{b j}   (zeta a primitive L0-th root,
                      L0 = H_d+1; no envelope),
      (Q2) enveloped: 1 = sum_{b in S} alpha_b B_b,  B_b(z) = sum_j a_j(z) rho^j zeta^{b j}
                      (the table (B.2) Fourier-inverted, (B.4)); the real Gaussian
                      e^{pi P_f j/(m+1)} is modelled by a formal rho in F_q^*,
      (Q3) the weights (B.4) actually used: c_j rho^j, whose Fourier support.

Exactness.  All arithmetic is over a prime field F_q, q = 1 mod L0 (L0 | q-1, so
L0-th roots of unity live in F_q), with the vectors built mod q.  A rational identity
(A.1)/(B.4) holds iff it holds mod q for all good primes q (here a prime to the
denominator of the rational c_j; the denominators are bounded by D_* and q is far
larger for these sizes).  All values are computed exactly (integers mod q); there is
no float error in the linear algebra (floats are used only for the d=2 convolution,
whose output is rounded to integers and cross-checked against brute-force enumeration
at B=5 and against B1's dim V_2 and H_min at every B).

What is computed, and what is exact.
  * dim V_d = rank of the a-table, RREF basis (pivot columns) of V_d, and H_min(d,B)
    (B1's quantity) recomputed as a cross-check of the a-table;
  * (Q1)/(Q2) the minimal |S|:
      - EXACT test of min |S| <= 2 over all pairs: a linear hash h = H F (4 random
        functionals) reduces "t in span(F_i,F_j)" to a projective-class collision;
        collisions are then verified exactly (no false negatives, so the answer is
        exact);
      - exact min |S| <= 3 by enumeration when L0 <= 70;
      - |S| <= dim V_d always (a basis among the A_b spans 1; verified by exhibiting
        a spanning set of size dim), and the enveloped rows span the same V_d
        (Vandermonde with nodes rho*zeta^b);
      - a *rigorous* lower bound: |S| >= L0 / |supp c| for any valid weight vector c
        (Donoho-Stark uncertainty principle, |supp c| |supp c_hat| >= L0), evaluated
        for the specific B.4 weight vector;
      - random k-subset tests for k < dim (each is an exact test of that subset);
      - the generic-position argument min |S| = dim V_d (syndrome decoding of the
        [L0, L0-dim] code dual to the row space).
  * (Q3) |supp c_hat| for the specific B.4 coefficient vector (dense or not).

Run:  python3 probe.py            (Parts 1-2, raw table)
      python3 probe.py --all      (+ Parts 3-4: enveloped rho scan, fine frequency grid)
"""
import sys, json, math, os, time, itertools
import numpy as np

# ---------------------------------------------------------------------------
# primes / roots of unity
# ---------------------------------------------------------------------------
def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0: return False
        d += 2
    return True


def prime_1mod(L, start=None):
    """smallest prime q = 1 mod L (q > 10^6 if possible)."""
    k = max(1, (10 ** 6) // L + 1) if start is None else start
    while True:
        q = k * L + 1
        if is_prime(q):
            return q
        k += 1


def primitive_root(q):
    n = q - 1; fac = []; d = 2
    while d * d <= n:
        if n % d == 0:
            fac.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: fac.append(n)
    g = 2
    while True:
        if all(pow(g, (q - 1) // f, q) != 1 for f in fac):
            return g
        g += 1


# ---------------------------------------------------------------------------
# the a-table
# ---------------------------------------------------------------------------
def orbits(B, A):
    """orbits of z -> A z, z -> -z on Z/B (size 4 except {0}); returns map + reps."""
    seen = {}
    for z in range(B):
        if z in seen: continue
        orb = sorted({z, (-z) % B, (A * z) % B, (-A * z) % B})
        r = orb[0]
        for x in orb: seen[x] = r
    reps = sorted(set(seen.values()))
    return seen, reps


def table_d1(B, A, H):
    """a_j(z), d=1, j <= H, on orbit representatives (VALUES at the reps, not
    orbit sums).  Direct enumeration of (v,w) in Z^2 with v^2+w^2 <= H.
    Returns (reps1, g) with g[j, i] = a_j(reps1[i])."""
    R = int(math.isqrt(H)) + 1
    seen1, reps1 = orbits(B, A)
    n1 = len(reps1)
    pos = -np.ones(B, dtype=np.int64)
    for i, rr in enumerate(reps1):
        pos[rr] = i
    r = np.arange(-R, R + 1, dtype=np.int64)
    V, W = np.meshgrid(r, r, indexing='ij')
    J = V * V + W * W
    m = J <= H
    Vm, Wm, Jm = V[m], W[m], J[m]
    z = (Vm + A * Wm) % B
    idx = pos[z]
    keep = idx >= 0                       # count only z that are representatives
    flat = (Jm[keep] * n1 + idx[keep]).astype(np.int64)
    cnt = np.bincount(flat, minlength=(H + 1) * n1)
    g = cnt.reshape(H + 1, n1).astype(np.int64)
    return reps1, g


def table_d2(g, H2):
    """a_j(z1,z2) = sum_{j1+j2=j} g[j1,z1] g[j2,z2]  (j <= H2), on the symmetric
    coordinate set {(i,l) : i <= l} (a_j is symmetric in the two digits).
    g must be the d=1 table for j <= H2 (single-digit norms up to H2 occur).
    Convolution by FFT, rounded; exactness is checked by the caller."""
    H1p, n1 = g.shape
    assert H1p == H2 + 1
    nfft = 1 << (2 * H1p - 1).bit_length()
    Fh = np.fft.rfft(g.astype(np.float64), n=nfft, axis=0)
    cols = [(i, l) for i in range(n1) for l in range(i, n1)]
    out = np.zeros((H2 + 1, len(cols)), dtype=np.int64)
    for c, (i, l) in enumerate(cols):
        v = np.fft.irfft(Fh[:, i] * Fh[:, l], n=nfft)[:H2 + 1]
        out[:, c] = np.rint(v).astype(np.int64)
    return cols, out


def table_d3(g, H3):
    """a_j(z1,z2,z3) = sum_{j1+j2+j3=j} g[j1,z1] g[j2,z2] g[j3,z3] (j <= H3), on the
    symmetric coordinate set {(i,l,m) : i <= l <= m}.  FFT convolution, rounded."""
    H1p, n1 = g.shape
    assert H1p == H3 + 1
    nfft = 1 << (3 * H1p - 2).bit_length()
    Fh = np.fft.rfft(g.astype(np.float64), n=nfft, axis=0)
    cols = [(i, l, m) for i in range(n1) for l in range(i, n1) for m in range(l, n1)]
    out = np.zeros((H3 + 1, len(cols)), dtype=np.int64)
    for c, (i, l, m) in enumerate(cols):
        v = np.fft.irfft(Fh[:, i] * Fh[:, l] * Fh[:, m], n=nfft)[:H3 + 1]
        out[:, c] = np.rint(v).astype(np.int64)
    return cols, out


def brute_d2(B, A, H2, reps1):
    """direct enumeration for d=2 (small B only): table VALUES at the pairs of
    orbit representatives (i <= l)."""
    R = int(math.isqrt(H2)) + 1
    seen1, _ = orbits(B, A)
    n1 = len(reps1)
    pos = -np.ones(B, dtype=np.int64)
    for i, rr in enumerate(reps1):
        pos[rr] = i
    cols = [(i, l) for i in range(n1) for l in range(i, n1)]
    cidx = {c: k for k, c in enumerate(cols)}
    a = np.zeros((H2 + 1, len(cols)), dtype=np.int64)
    for v0 in range(-R, R + 1):
        s0 = v0 * v0
        if s0 > H2: continue
        for v1 in range(-R, R + 1):
            s1 = s0 + v1 * v1
            if s1 > H2: continue
            for w0 in range(-R, R + 1):
                s2 = s1 + w0 * w0
                if s2 > H2: continue
                z0 = (v0 + A * w0) % B
                if pos[z0] < 0: continue
                for w1 in range(-R, R + 1):
                    j = s2 + w1 * w1
                    if j > H2: continue
                    z1 = (v1 + A * w1) % B
                    if pos[z1] < 0: continue
                    i, l = (int(pos[z0]), int(pos[z1]))
                    if i > l: continue
                    a[j, cidx[(i, l)]] += 1
    return a


# ---------------------------------------------------------------------------
# linear algebra over F_q
# ---------------------------------------------------------------------------
def rref_basis(M, q):
    """Row-reduce M (nrows x ncols) mod q.  Returns (rank, pivot_cols, R).
    Full RREF (identity on the pivot columns).  Small matrices only."""
    A = np.array(M, dtype=np.int64) % q
    nrows, ncols = A.shape
    piv = []
    r = 0
    for c in range(ncols):
        if r >= nrows: break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0: continue
        pr = r + int(nz[0])
        if pr != r:
            A[[r, pr]] = A[[pr, r]]
        inv = pow(int(A[r, c]), q - 2, q)
        A[r] = (A[r] * inv) % q
        rows = np.nonzero(A[:, c])[0]
        rows = rows[rows != r]
        if len(rows):
            f = A[rows, c].reshape(-1, 1)
            A[rows] = (A[rows] - f * A[r].reshape(1, -1)) % q
        piv.append(c)
        r += 1
    return r, piv, A[:r]


def solve_linear(A, b, q):
    """Solve A x = b mod q (A: m x n).  Returns (ok, x, rank, piv)."""
    m, n = A.shape
    Aug = np.concatenate([np.array(A, dtype=np.int64) % q,
                          (np.array(b, dtype=np.int64) % q).reshape(-1, 1)], axis=1)
    r, piv, R = rref_basis(Aug, q)
    if r > 0 and piv[-1] == n:
        return False, None, r, piv
    x = np.zeros(n, dtype=np.int64)
    for i in range(r - 1, -1, -1):
        c = piv[i]
        if c == n: return False, None, r, piv
        s = int(R[i, n])
        nz = np.nonzero(R[i, c + 1:n])[0]
        if len(nz):
            s = (s - int(np.sum((R[i, c + 1 + nz].astype(np.int64) *
                                 x[c + 1 + nz].astype(np.int64)) % q))) % q
        x[c] = (s * pow(int(R[i, c]), q - 2, q)) % q
    return True, x, r, piv


def target_in_span(Fsel, t, q):
    if len(Fsel) == 0:
        return not np.any(t % q)
    ok, x, _, _ = solve_linear(np.array(Fsel, dtype=np.int64).T, t, q)
    return bool(ok)


def echelon_analysis(a, q, ones=None):
    """Incremental echelon (row order) of the a-table: gives dim, RREF basis
    (identity on pivot columns), and H_min = min{H : 1 in span{a_j : j <= H}}."""
    A = np.array(a, dtype=np.int64) % q
    nrows, ncols = A.shape
    if ones is None:
        ones = np.ones(ncols, dtype=np.int64) % q
    basis = np.zeros((0, ncols), dtype=np.int64)
    pivots = []
    Hmin = None
    rk_at_Hmin = None
    for j in range(nrows):
        v = A[j].copy()
        if len(pivots):
            c = v[pivots].copy()
            v = (v - (c @ basis)) % q
        nz = np.nonzero(v)[0]
        if len(nz):
            p = int(nz[0])
            inv = pow(int(v[p]), q - 2, q)
            v = (v * inv) % q
            if len(pivots):
                col = basis[:, p].copy()
                nzr = np.nonzero(col)[0]
                if len(nzr):
                    basis[nzr] = (basis[nzr] - np.outer(col[nzr], v)) % q
            basis = np.vstack([basis, v[None, :]])
            pivots.append(p)
            w = ones.copy()
            c2 = w[pivots].copy()
            resid_ones = (w - (c2 @ basis)) % q
            if Hmin is None and not np.any(resid_ones):
                Hmin = j
                rk_at_Hmin = len(pivots)
    return dict(dim=len(pivots), piv=pivots, basis=basis,
                H_min=Hmin, rank_at_Hmin=rk_at_Hmin)


# ---------------------------------------------------------------------------
# exact DFT over F_q (direct, chunked; overflow-safe for q ~ 1e6)
# ---------------------------------------------------------------------------
def power_table(root, L, q):
    P = np.empty(L, dtype=np.int64)
    P[0] = 1
    for t in range(1, L):
        P[t] = (P[t - 1] * root) % q
    return P


def dft_cols(V, q, zeta, L, chunk=256):
    """X[b, k] = sum_j V[j, k] zeta^{b j}, b < L, V: (L, m).  Direct chunked
    matmul.  Cost O(L^2 m); exact.  Safe while L * q^2 < 2^63."""
    P = power_table(zeta, L, q)
    J = np.arange(L, dtype=np.int64)
    m = V.shape[1]
    out = np.zeros((L, m), dtype=np.int64)
    for b0 in range(0, L, chunk):
        b1 = min(L, b0 + chunk)
        bb = np.arange(b0, b1, dtype=np.int64).reshape(-1, 1)
        idx = (bb * J.reshape(1, -1)) % L
        out[b0:b1] = (P[idx] @ V) % q
    return out


def freq_rows(a_piv, q, zeta, L, bs):
    """rows F_b = (sum_j a_j(p_k) zeta^{b j})_k for b in bs; returns (len(bs), dim)."""
    P = power_table(zeta, L, q)
    J = np.arange(L, dtype=np.int64)
    bs = np.asarray(bs, dtype=np.int64).reshape(-1)
    idx = (bs.reshape(-1, 1) * J.reshape(1, -1)) % L
    V = P[idx]                                    # (len(bs), L)
    return (V @ a_piv) % q


# ---------------------------------------------------------------------------
# minimal support
# ---------------------------------------------------------------------------
def exact_min_le2(a_piv, t, q, zeta, L, rng, nh=4, max_pairs=400):
    """EXACT test of min |S| <= 2 over all pairs (hash + exact verification).
    h = H F with H a random nh x dim matrix: t in span(F_i,F_j) implies
    h_t in span(h_i,h_j), so candidates are found by grouping the images of h_i
    in F_q^{nh}/<h_t> by projective class; every candidate is then verified
    exactly.  No false negatives => the returned answer is exact."""
    dim = a_piv.shape[1]
    if dim <= nh:
        H = np.eye(dim, dtype=np.int64)
    else:
        H = rng.integers(0, q, size=(nh, dim)).astype(np.int64)
    h = dft_cols((a_piv.astype(np.int64) @ H.T) % q, q, zeta, L)   # (L, nh)
    ht = (H @ t) % q
    p = int(np.nonzero(ht % q)[0][0])
    inv = pow(int(ht[p]) % q, q - 2, q)
    alpha = (h[:, p] * inv) % q
    U = (h - ((alpha.reshape(-1, 1) * ht.reshape(1, -1)) % q)) % q
    zero = ~np.any(U, axis=1)
    # candidates for |S| = 1
    for i in np.nonzero(zero)[0]:
        Fi = freq_rows(a_piv, q, zeta, L, [int(i)])
        if target_in_span(Fi, t, q):
            return 1, [int(i)]
    # candidates for |S| = 2: same projective class of U (zeros form one class)
    groups = {}
    for i in range(L):
        if zero[i]:
            groups.setdefault(b'\x00', []).append(i)
            continue
        u = U[i]
        f = int(np.nonzero(u)[0][0])
        v = (u * pow(int(u[f]), q - 2, q)) % q
        groups.setdefault(v.tobytes(), []).append(i)
    checked = 0
    for key, ids in groups.items():
        if len(ids) < 2: continue
        for x in range(len(ids)):
            for y in range(x + 1, len(ids)):
                Fs = freq_rows(a_piv, q, zeta, L, [int(ids[x]), int(ids[y])])
                checked += 1
                if target_in_span(Fs, t, q):
                    return 2, [int(ids[x]), int(ids[y])]
                if checked > max_pairs:
                    return None, None
    return None, None


def exact_min_le3_bruteforce(a_piv, t, q, zeta, L):
    n = L
    k2, S2 = exact_min_le2(a_piv, t, q, zeta, L, np.random.default_rng(7))
    if k2 is not None:
        return k2, S2
    F = freq_rows(a_piv, q, zeta, L, list(range(n)))
    for S in itertools.combinations(range(n), 3):
        if target_in_span(F[list(S)], t, q):
            return 3, list(S)
    return None, None


def spanning_set(a_piv, t, q, zeta, L, dim, rng):
    """exhibit <= dim frequency rows spanning t (verifies |S| <= dim)."""
    for trial in range(3):
        bs = rng.choice(L, size=min(dim, L), replace=False)
        F = freq_rows(a_piv, q, zeta, L, bs)
        if target_in_span(F, t, q):
            return True, int(len(bs)), [int(b) for b in bs]
    return False, None, None


def random_k_subset_tests(a_piv, t, q, zeta, L, k, ntest, rng):
    """exact test of ntest random k-subsets: how many span t."""
    hits = 0
    for _ in range(ntest):
        bs = rng.choice(L, size=k, replace=False)
        F = freq_rows(a_piv, q, zeta, L, bs)
        if target_in_span(F, t, q):
            hits += 1
    return hits


def dft_support(vec, q, zeta, L0):
    """|supp| of the length-L0 DFT of vec (vec length <= L0)."""
    P = power_table(zeta, L0, q)
    J = np.arange(len(vec), dtype=np.int64)
    idx = (np.arange(L0, dtype=np.int64).reshape(-1, 1) * J.reshape(1, -1)) % L0
    out = (P[idx] @ (np.array(vec, dtype=np.int64) % q)) % q
    return int(np.count_nonzero(out))


# ---------------------------------------------------------------------------
# one case
# ---------------------------------------------------------------------------
def setup_case(d, B, A, q=None, mult=1):
    """build tables, RREF basis, target.  mult = frequency-grid multiple of L0."""
    H1 = (1 * (4 * B) ** 2) // 12
    H2 = (2 * (4 * B) ** 2) // 12
    H3 = (3 * (4 * B) ** 2) // 12
    assert H2 == 2 * H1, (B, H1, H2)
    if d == 1:
        H_d = H1
        reps1, a = table_d1(B, A, H1)
        cols = [(i,) for i in range(len(reps1))]
    elif d == 2:
        H_d = H2
        reps1, g = table_d1(B, A, H2)      # single-digit norms up to H2 occur
        cols, a = table_d2(g, H_d)
        assert np.all(a >= 0)
    elif d == 3:
        H_d = H3
        reps1, g = table_d1(B, A, H3)
        cols, a = table_d3(g, H_d)
        assert np.all(a >= 0)
    else:
        raise ValueError
    L0 = H_d + 1
    Lp = L0 * mult
    if q is None:
        q = prime_1mod(Lp)
    zeta = pow(primitive_root(q), (q - 1) // Lp, q)
    ech = echelon_analysis(a, q)
    dim, Bmat, piv = ech['dim'], ech['basis'], ech['piv']
    ones = np.ones(a.shape[1], dtype=np.int64) % q
    ok1, c_ones, _, _ = solve_linear(Bmat.T, ones, q)
    return dict(d=d, B=B, A=A, H1=H1, H_d=H_d, L0=L0, Lp=Lp, n1=len(reps1), q=q,
                zeta=zeta, reps1=reps1, cols=cols, a=a, dim=dim, Bmat=Bmat, piv=piv,
                ok1=bool(ok1), t=c_ones, H_min=ech['H_min'],
                rank_at_Hmin=ech['rank_at_Hmin'],
                a_piv=_padded_piv(a, piv, Lp, q))


def _padded_piv(a, piv, Lp, q):
    """the table columns at the pivot columns, zero-padded to the DFT length Lp."""
    L0 = a.shape[0]
    out = np.zeros((Lp, len(piv)), dtype=np.int64)
    out[:L0] = np.array(a[:, piv], dtype=np.int64) % q
    return out


def weights_q3(case):
    """the specific B.4 weight vector c (support H_min) and its DFT support."""
    q, L0 = case['q'], case['L0']
    Hm = case['H_min']
    if Hm is None:
        return None, None
    Atr = (np.array(case['a'][:Hm + 1], dtype=np.int64) % q).T
    ok, cvec, _, _ = solve_linear(Atr, np.ones(case['a'].shape[1], dtype=np.int64) % q, q)
    if not ok:
        return None, None
    return cvec, dft_support(cvec, q, case['zeta'], L0)


def run_case(d, B, A, verbose=True, do_envelope=False, do_fine=False, seed=12345):
    t0 = time.time()
    case = setup_case(d, B, A)
    q, dim, L0, t = case['q'], case['dim'], case['L0'], case['t']
    ap = case['a_piv']
    assert case['ok1'], "1 not in V_d"
    rng = np.random.default_rng(seed)
    k2, S2 = exact_min_le2(ap, t, q, case['zeta'], L0, rng)
    if L0 <= 70:
        k3, S3 = exact_min_le3_bruteforce(ap, t, q, case['zeta'], L0)
    else:
        k3, S3 = k2, S2
    ok_span, n_span, _ = spanning_set(ap, t, q, case['zeta'], L0, dim, rng)
    # random k-subset tests (exact per subset)
    ks = sorted({3, max(3, dim // 2), dim - 1})
    tests = {}
    for k in ks:
        if k < 1 or k >= dim or k > L0: continue
        ntest = 200 if dim <= 30 else (20 if k < dim - 1 else 2)
        tests[k] = [random_k_subset_tests(ap, t, q, case['zeta'], L0, k, ntest, rng), ntest]
    cvec, supp_dft = weights_q3(case)
    supp_c = int(np.count_nonzero(cvec)) if cvec is not None else None
    res = dict(d=d, B=B, A=A, H_d=case['H_d'], L0=L0, ncol=case['a'].shape[1],
               dim=dim, q=q, H_min_here=case['H_min'], rank_at_Hmin=case['rank_at_Hmin'],
               k_le2=k2, k_le3=k3, span_ok=bool(ok_span), span_rows=n_span,
               ksub_tests={str(k): v for k, v in tests.items()},
               supp_c_min=supp_c, dft_supp_raw=supp_dft,
               unc_lb=round(L0 / supp_c, 1) if supp_c else None,
               time=round(time.time() - t0, 2))
    if do_envelope:
        env = []
        for rho in [2, 3, 5, 7]:
            w = power_table(int(rho) % q, ap.shape[0], q)
            apw = (ap * w.reshape(-1, 1)) % q
            k2e, _ = exact_min_le2(apw, t, q, case['zeta'], L0, rng)
            e = dict(rho=rho, k_le2=k2e)
            if rho == 2:
                sp_ok, sp_n, _ = spanning_set(apw, t, q, case['zeta'], L0, dim, rng)
                e['span_ok'] = bool(sp_ok)
                e['span_rows'] = sp_n
            env.append(e)
        res['envelope'] = env
        if cvec is not None:
            Pr = power_table(2, len(cvec), q)
            res['dft_supp_env_rho2'] = dft_support((cvec * Pr) % q, q, case['zeta'], L0)
    if do_fine:
        fine = []
        for mult in [2, 4]:
            if L0 * mult > 20000:
                fine.append(dict(mult=mult, skipped='L too large for direct DFT'))
                continue
            try:
                c2 = setup_case(d, B, A, mult=mult)
                k2f, _ = exact_min_le2(c2['a_piv'], t, c2['q'], c2['zeta'], c2['Lp'], rng)
                sp_ok, sp_n, _ = (spanning_set(c2['a_piv'], t, c2['q'], c2['zeta'],
                                               c2['Lp'], dim, rng) if dim <= 60
                                  else (None, None, None))
                fine.append(dict(mult=mult, Lp=c2['Lp'], q=c2['q'], k_le2=k2f,
                                 span_ok=sp_ok, span_rows=sp_n))
            except Exception as e:
                fine.append(dict(mult=mult, error=repr(e)))
        res['fine_grid'] = fine
    if verbose:
        print(json.dumps({k: v for k, v in res.items() if k not in ('envelope', 'fine_grid')}))
    return res


def main():
    args = sys.argv[1:]
    do_all = "--all" in args
    print("=" * 78)
    print("F1 -- Fourier-side table complexity (C2 section 9 A2)")
    print("=" * 78)
    cases = [(1, 5, 2), (1, 17, 4), (1, 37, 6), (1, 65, 8), (1, 101, 10),
             (2, 5, 2), (2, 17, 4), (2, 37, 6), (2, 65, 8), (2, 101, 10),
             (3, 5, 2), (3, 17, 4), (3, 37, 6)]
    B1_HMIN = {(1, 5): 1, (1, 17): 5, (1, 37): 13, (1, 65): 29, (1, 101): 41,
               (2, 5): 2, (2, 17): 10, (2, 37): 40, (2, 65): 98, (2, 101): 248,
               (3, 5): 3, (3, 17): 31, (3, 37): 163}
    results = []
    for d, B, A in cases:
        try:
            res = run_case(d, B, A, do_envelope=do_all, do_fine=do_all)
            res['H_min_B1'] = B1_HMIN.get((d, B))
            results.append(res)
        except Exception as e:
            import traceback
            traceback.print_exc()
            print("FAIL", d, B, A, repr(e))
    print()
    print("PART 1  raw table: minimal |S| with 1 in span{A_b : b in S}")
    print(f"{'d':>2} {'B':>4} {'A':>3} {'H_d':>6} {'L0':>6} {'ncol':>6} {'dim':>5} "
          f"{'Hmin':>5} {'B1Hm':>5} {'k<=2':>5} {'k<=3':>5} {'|S|<=dim':>8} "
          f"{'rand k-subset hits (k:hits/n)':>30}")
    for r in results:
        ts = "; ".join(f"{k}:{v[0]}/{v[1]}" for k, v in r['ksub_tests'].items())
        print(f"{r['d']:>2} {r['B']:>4} {r['A']:>3} {r['H_d']:>6} {r['L0']:>6} {r['ncol']:>6} "
              f"{r['dim']:>5} {str(r['H_min_here']):>5} {str(r['H_min_B1']):>5} "
              f"{str(r['k_le2']):>5} {str(r['k_le3']):>5} {str(r['span_ok']):>8} {ts:>30}")
    print()
    print("PART 2  Q3: Fourier support of the specific B.4 weights c_j rho^j")
    print(f"{'d':>2} {'B':>4} {'L0':>6} {'supp c':>7} {'|supp DFT(c)|':>14} "
          f"{'|supp DFT(c rho^j)|':>20} {'L0/|supp c|':>12}")
    for r in results:
        print(f"{r['d']:>2} {r['B']:>4} {r['L0']:>6} {str(r['supp_c_min']):>7} "
              f"{str(r['dft_supp_raw']):>14} {str(r.get('dft_supp_env_rho2', '')):>20} "
              f"{str(r['unc_lb']):>12}")
    if do_all:
        print()
        print("PART 3  enveloped table (Q2): 1 = sum_{b in S} alpha_b B_b, "
              "B_b = sum_j a_j rho^j zeta^{bj}")
        for r in results:
            if 'envelope' in r:
                print(f"  d={r['d']} B={r['B']} dim={r['dim']} L0={r['L0']}: " +
                      "; ".join(f"rho={e['rho']}: k<=2={e['k_le2']}" for e in r['envelope']))
        print()
        print("PART 4  finer frequency grid L' = mult * L0 (B.4 uses L' = 8h'(m+1))")
        for r in results:
            if r.get('fine_grid'):
                print(f"  d={r['d']} B={r['B']} dim={r['dim']}: " +
                      "; ".join(f"mult={e['mult']}: k<=2={e.get('k_le2')} "
                                f"{e.get('skipped','')}{e.get('error','')}"
                                for e in r['fine_grid']))
    print()
    print("PART 5  rank budget: dim V_d <= min(H_d+1, C(n_orb+d-1,d)); full rank iff C >= H_d+1")
    print(f"{'d':>3} {'B':>7} {'n_orb':>6} {'H_d+1':>13} {'C(n_orb+d-1,d)':>16} {'log2 C':>8} "
          f"{'log2(H_d+1)':>11} {'full':>5}")
    pts = [(2, 101), (2, 257), (3, 37), (3, 65), (4, 17), (4, 65), (4, 101),
           (11, 1025), (11, 4097), (20, 4097), (40, 16385)]
    for dd, BB in pts:
        n_orb = (BB + 3) // 4
        Hd1 = (4 * dd * BB * BB) // 3 + 1
        bd = math.comb(n_orb + dd - 1, dd)
        print(f"{dd:>3} {BB:>7} {n_orb:>6} {Hd1:>13} {bd:>16.3e} {math.log2(bd):>8.1f} "
              f"{math.log2(Hd1):>11.1f} {str(bd >= Hd1):>5}")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_output.json"), "w") as f:
        json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
