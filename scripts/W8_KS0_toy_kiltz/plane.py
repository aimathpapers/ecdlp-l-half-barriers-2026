#!/usr/bin/env python3
"""Kiltz §23.1 plane construction and §16 lattice M for KS-0.

All arithmetic in F_ell (and F_ell[i] for ell = 3 mod 4).  The lattice
Lambda = {z in Z^4 : z mod ell in V_X} is built from u(X), v(X), ell*e_i;
M is found by LLL + exact enumeration of all vectors of squared norm ell.
"""
import itertools
from fractions import Fraction
import sympy
from sympy.matrices.normalforms import hermite_normal_form


# ---------- F_{ell^2} = F_ell[i], i^2 = -1 ----------
class F2:
    def __init__(self, a, b, ell):
        self.a = a % ell
        self.b = b % ell
        self.ell = ell

    def __add__(self, o):
        return F2(self.a + o.a, self.b + o.b, self.ell)

    def __sub__(self, o):
        return F2(self.a - o.a, self.b - o.b, self.ell)

    def __mul__(self, o):
        # (a+bi)(c+di) = ac - bd + (ad+bc)i
        return F2(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a, self.ell)

    def inv(self):
        n = (self.a * self.a + self.b * self.b) % self.ell
        ni = pow(n, -1, self.ell)
        return F2(self.a * ni, -self.b * ni, self.ell)

    def __truediv__(self, o):
        return self * o.inv()

    def norm(self):
        return (self.a * self.a + self.b * self.b) % self.ell

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b

    def __repr__(self):
        return f"({self.a}+{self.b}i)"


def is_square_mod(a, ell):
    a %= ell
    return a == 0 or pow(a, (ell - 1) // 2, ell) == 1


def sqrt_mod_prime(a, ell):
    """sqrt in F_ell; deterministic Tonelli-Shanks."""
    a %= ell
    if a == 0:
        return 0
    if ell % 4 == 3:
        r = pow(a, (ell + 1) // 4, ell)
        assert r * r % ell == a
        return r
    # Tonelli-Shanks
    q, s = ell - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while is_square_mod(z, ell):
        z += 1
    m, c, t, r = s, pow(z, q, ell), pow(a, q, ell), pow(a, (q + 1) // 2, ell)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % ell
            i += 1
        b = pow(c, 1 << (m - i - 1), ell)
        m, c, t, r = i, b * b % ell, t * b * b % ell, r * b % ell
    assert r * r % ell == a
    return r


def plane_23_1(ell):
    """Return (a0,b0) with a0^2+b0^2 = -1 mod ell, following Kiltz §23.1."""
    assert ell > 3 and sympy.isprime(ell)
    if ell % 4 == 1:
        a0 = sqrt_mod_prime(-1 % ell, ell)
        return a0, 0
    # ell = 3 mod 4: norm-one group in F_ell[i]
    ell_ = ell
    z = F2(0, 1, ell_)
    steps = 0
    while True:
        steps += 1
        one = F2(1, 0, ell_)
        c = (one + z).norm() % ell_
        assert c != 0
        if is_square_mod(c, ell_):
            sc = sqrt_mod_prime(c, ell_)
            # z <- (1+z)/sqrt(c)
            z = (one + z) * F2(pow(sc, -1, ell_), 0, ell_)
        else:
            # -c is a square
            sc = sqrt_mod_prime((-c) % ell_, ell_)
            val = (one + z) * F2(pow(sc, -1, ell_), 0, ell_)
            a0, b0 = val.a, val.b
            assert (a0 * a0 + b0 * b0) % ell == (-1) % ell
            return a0, b0
        if steps > 4 * ell.bit_length() + 10:
            raise RuntimeError("plane loop did not terminate")


def plane_basis(ell, a0, b0):
    """§16 vectors e1,e2,d1,d2 mod ell, and the pairing checks."""
    inv2 = pow(2, -1, ell)
    e1 = [1, 0, a0 % ell, b0 % ell]
    e2 = [0, 1, (-b0) % ell, a0 % ell]
    d1 = [inv2 % ell, 0, (-a0 * inv2) % ell, (-b0 * inv2) % ell]
    d2 = [0, inv2 % ell, (b0 * inv2) % ell, (-a0 * inv2) % ell]
    return e1, e2, d1, d2


def dot_mod(u, v, ell):
    return sum(x * y for x, y in zip(u, v)) % ell


def check_pairings(e1, e2, d1, d2, ell):
    vecs = [e1, e2, d1, d2]
    names = ["e1", "e2", "d1", "d2"]
    ok = True
    for i in range(4):
        for j in range(4):
            val = dot_mod(vecs[i], vecs[j], ell)
            expected = 1 if (i, j) in [(0, 2), (2, 0), (1, 3), (3, 1)] else 0
            if val != expected % ell:
                ok = False
                print("pairing mismatch", names[i], names[j], val, expected)
    return ok


def u_of_X(e1, d2, X, ell):
    return [(e1[k] + X * d2[k]) % ell for k in range(4)]


def v_of_X(e2, d1, X, ell):
    return [(e2[k] - X * d1[k]) % ell for k in range(4)]


# ---------- integer lattice ----------
def hnf_basis(rows):
    """Row-style HNF over Z via sympy; returns list of rows (integer)."""
    M = sympy.Matrix(rows)
    H = hermite_normal_form(M.T).T  # column HNF of transpose = row HNF
    # drop zero rows
    out = []
    for i in range(H.rows):
        r = [int(H[i, j]) for j in range(H.cols)]
        if any(r):
            out.append(r)
    return out


def lll_rows(rows):
    M = sympy.Matrix(rows)
    L = M.lll()
    return [[int(L[i, j]) for j in range(L.cols)] for i in range(L.rows)]


def gram_schmidt_enumeration(B, bound):
    """All nonzero integer vectors x with ||x B||^2 <= bound (B rows basis)."""
    n = len(B)
    # Gram matrix and exact Gram-Schmidt with Fractions
    G = [[sum(B[i][k] * B[j][k] for k in range(len(B[0]))) for j in range(n)] for i in range(n)]
    Bstar = []
    mu = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    Bnorm = []
    bstar = []
    for i in range(n):
        v = [Fraction(x) for x in B[i]]
        for j in range(i):
            num = sum(Fraction(B[i][k]) * bstar[j][k] for k in range(len(B[0])))
            mu[i][j] = num / Bnorm[j]
            for k in range(len(v)):
                v[k] -= mu[i][j] * bstar[j][k]
        bstar.append(v)
        Bnorm.append(sum(x * x for x in v))
    # recursive enumeration
    res = []
    x = [0] * n

    def rec(i, partial):
        # partial = norm of sum_{j>i} (x_j + sum_{k>j} mu_{k,j} x_k) b_j^*
        if i < 0:
            if any(x):
                res.append(tuple(x))
            return
        # center c_i = - sum_{j>i} mu_{j,i} x_j
        c = Fraction(0)
        for j in range(i + 1, n):
            c -= mu[j][i] * x[j]
        # |x_i + c|^2 <= (bound - partial)/Bnorm[i]
        rem = Fraction(bound) - partial
        if rem < 0 or Bnorm[i] == 0:
            return
        rad = float(rem / Bnorm[i]) ** 0.5
        lo = int(-float(c) - rad - 1e-9) - 1
        hi = int(-float(c) + rad + 1e-9) + 1
        for xi in range(lo, hi + 1):
            x[i] = xi
            t = Fraction(xi) + c
            p2 = partial + Bnorm[i] * t * t
            if p2 <= bound:
                rec(i - 1, p2)
        x[i] = 0

    rec(n - 1, Fraction(0))
    return res


def build_lattice_and_M(ell, u, v):
    """Build Lambda = <u, v, ell e_i>_Z and find M with M M^T = ell I."""
    rows = [list(u), list(v)] + [[ell if i == j else 0 for j in range(4)] for i in range(4)]
    # Reduce with LLL (start from HNF to be safe)
    H = hnf_basis(rows)
    B = lll_rows(H)
    # enumerate all nonzero vectors of squared norm <= ell
    coeffs = gram_schmidt_enumeration(B, ell)
    vecs = []
    for c in coeffs:
        w = [sum(c[i] * B[i][k] for i in range(4)) for k in range(4)]
        n2 = sum(x * x for x in w)
        if 0 < n2 <= ell:
            vecs.append((n2, tuple(w)))
    norm_ell = [w for n2, w in vecs if n2 == ell]
    # unique up to sign
    uniq = []
    seen = set()
    for w in norm_ell:
        if w not in seen and tuple(-x for x in w) not in seen:
            uniq.append(w)
            seen.add(w)
    # find 4 pairwise orthogonal rows
    M = None
    for comb in itertools.combinations(uniq, 4):
        if all(sum(comb[a][k] * comb[b][k] for k in range(4)) == 0 for a in range(4) for b in range(a + 1, 4)):
            M = [list(r) for r in comb]
            break
    return dict(B=B, H=H, norm_ell_vectors=len(norm_ell), uniq_norm_ell=len(uniq),
                M=M, all_norm_ell=norm_ell)


def verify_M(M, ell, u, v):
    """Check Lemma 16.1 identities."""
    ok = True
    det = sympy.Matrix(M).det()
    ok &= abs(det) == ell * ell
    for i in range(4):
        for j in range(4):
            val = sum(M[i][k] * M[j][k] for k in range(4))
            ok &= val == (ell if i == j else 0)
    for r in M:
        ok &= all(x % ell == 0 for x in [sum(r[k] * u[k] for k in range(4))])
        ok &= all(x % ell == 0 for x in [sum(r[k] * v[k] for k in range(4))])
    # rows mod ell span V_X (rank 2 and each row in V)
    R = sympy.Matrix([[x % ell for x in r] for r in M])
    rank = R.rank() if ell > 4 else None
    # sympy rank over integers is not mod ell; do Gaussian elimination mod ell
    A = [[x % ell for x in r] for r in M]
    rank = matrix_rank_mod(A, ell)
    ok &= rank == 2
    return ok, dict(det=det, rank_mod_ell=rank)


def matrix_rank_mod(A, p):
    A = [[x % p for x in row] for row in A]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c], -1, p)
        A[r] = [(x * inv) % p for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] % p:
                f = A[i][c]
                A[i] = [(A[i][k] - f * A[r][k]) % p for k in range(n)]
        r += 1
    return r


def recover_x(M, ell, a0, b0, x_true=None):
    """§21 recovery from M: F(Y,u(X)) mod ell, gcd with X^ell-X."""
    inv2 = pow(2, -1, ell)
    e1 = [1, 0, a0 % ell, b0 % ell]
    d2 = [0, inv2 % ell, (b0 * inv2) % ell, (-a0 * inv2) % ell]
    # m_i . u(X) = alpha_i + beta_i X mod ell
    lines = []
    for r in M:
        alpha = sum((r[k] % ell) * e1[k] for k in range(4)) % ell
        beta = sum((r[k] % ell) * d2[k] for k in range(4)) % ell
        lines.append((alpha % ell, beta % ell))
    # F(Y,u(X)) = prod_i (Y - (alpha_i+beta_i X)^2)
    # coefficients in Y are polynomials in X (lists low->high)
    def poly_mul(a, b):
        res = [0] * (len(a) + len(b) - 1)
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    res[i + j] = (res[i + j] + ai * bj) % ell
        return res

    def poly_add(a, b):
        n = max(len(a), len(b))
        return [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % ell for i in range(n)]

    def poly_scale(a, c):
        return [(x * c) % ell for x in a]

    # coefficient polynomials of F in Y: F = sum_{k=0}^4 C_k(X) Y^k
    C = [[1]]  # C[0] = 1 (constant poly)
    for (al, be) in lines:
        # factor (Y - q(X)) with q(X) = (al+be X)^2
        q = [al * al % ell, 2 * al * be % ell, be * be % ell]
        new = [[0] for _ in range(len(C) + 1)]
        # multiply C(Y) by (Y - q)
        for k, ck in enumerate(C):
            new[k + 1] = poly_add(new[k + 1], ck)
            new[k] = poly_add(new[k], poly_scale(poly_mul(ck, q), -1))
        C = new
    # nonleading coefficients C_0..C_3; gcd with X^ell - X
    XlX = [0] * (ell + 1)
    XlX[0] = 0
    XlX[1] = (-1) % ell
    XlX[ell] = 1
    g = XlX
    for k in range(4):
        ck = [x % ell for x in C[k]]
        # trim
        while len(ck) > 1 and ck[-1] == 0:
            ck.pop()
        if len(ck) == 1 and ck[0] == 0:
            continue
        g = poly_gcd_mod(g, ck, ell)
        if len(g) == 2:
            break
    # g should be X - x (monic degree 1)
    if len(g) == 2:
        # g = [c0, 1] -> root -c0
        x = (-g[0]) % ell
        return dict(gcd_degree=len(g) - 1, x=x, matches=(x_true is not None and x == x_true),
                    coefficient_polys_deg=[len(c) - 1 for c in C], C=C, lines=lines)
    return dict(gcd_degree=len(g) - 1, x=None, matches=False,
                coefficient_polys_deg=[len(c) - 1 for c in C], C=C, lines=lines)


def poly_trim(a):
    a = [x for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_mod(a, b, p):
    a = poly_trim(a)
    b = poly_trim(b)
    if len(b) == 1:
        return [0]
    inv_lc = pow(b[-1], -1, p)
    a = a[:]
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        if a[-1] == 0:
            a.pop()
            continue
        coef = a[-1] * inv_lc % p
        shift = len(a) - len(b)
        for i in range(len(b)):
            a[shift + i] = (a[shift + i] - coef * b[i]) % p
        a = poly_trim(a)
    return a


def poly_gcd_mod(a, b, p):
    a = poly_trim([x % p for x in a])
    b = poly_trim([x % p for x in b])
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, poly_mod(a, b, p)
    inv = pow(a[-1], -1, p)
    return [(x * inv) % p for x in a]
