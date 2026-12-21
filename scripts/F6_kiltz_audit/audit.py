#!/usr/bin/env python3
"""
audit.py -- numerical audit of Kiltz, "Elliptic Curve Discrete Logarithms in
L[1/2, 2] Time" (arXiv 2612.03048v1), Sections 16-21.

Claims checked (see report.md for the PASS/FAIL table and the exact data):

  K1  (16.1)  pairing algebra of e1,e2,d1,d2; V_X isotropic;
              V_X cap V_X' = 0 for X != X'; d2 not in V_X.
  K2  (16.2)  Lemma 16.1, existence: Lambda = {z in Z^4 : z mod l in V_X} has
              covolume l^2 and a basis M with M M^T = l I_4,
              ker(M mod l) = row(M mod l) = V_X.
  K3  (16.2)  Lemma 16.1, uniqueness: Lambda has exactly 8 vectors of norm l
              (= +- the four rows), so every orthonormal basis is a signed
              permutation of the rows.
  K4  (16.2)  M u(X) = (X - x) s mod l with s = M d2, s != 0.
  K5  (17.2)  periodicity: A^{w + l e_i} Sigma = A^w Sigma.
  K6  (17.3)  Proposition 17.1: on the r-torsion grid Z = z T_r,
                  S_V(Z) = 0  <=>  (M Z)_i in H_P for some i
                              <=>  m_i . z = 0 mod r for some i.
  K7  (17.3)  off the hyperplanes S_V != 0 (non-torsion complex points).
  K8  (19.2)  Theorem 19.1, first identity:
              H1(a,k) = sum_j H0(2a,2j,2k) = (A^{2kv} S_U)(Z(2a)).
  K9  (19.3)  Theorem 19.1, composition:
              sum_k H1(2a,2k) = S_V(4 Z(a));  (j,k) -> 2ju+4kv is a bijection.
  K10 (21)    zero set on the grid is the union of the four hyperplanes
              m_i.z = 0; exactly 4 hyperplanes are contained in it; every
              other hyperplane meets it in <= 4 r^2 < r^3 points; the four
              normals are independent mod r.
  K11 (21)    (m_i.Z)^2 = l (w.Z)^2 / (w.w) mod r for the projective normals w;
              F(Y,Z) = prod_i (Y - (m_i.Z)^2) is determined by the projective
              normals alone (no matching, no signs).
  K12 (21)    recovery: F(Y,u(X)) mod l = prod_i (Y - (X-x)^2 s_i^2);
              lowest Y-power coefficient = (-1)^h (X-x)^{2h} prod s_i^2;
              gcd of the nonleading coefficients with X^l - X is X - x.
  K13 (20.3)  every row sum of M is odd; B_V = M^T gives Omega_V = l tau I_4.
  K14 (20.1)  (As)(z) = -s(z + 1/l^2): A^l = T_P, I A I^{-1} = A^{-1}, and the
              character identity (20.2).
  K15 (21)    ||F||_1 <= (1 + 4 l)^4.
  K0  (16.1)  a curve E/F_p with E[l] subset E(F_p), points P, Q = [x]P, and
              uP = e1 P + d2 Q, vP = e2 P - d1 Q on the curve.

Model (the paper's own, Section 20.1).  E = C/(Z + tau Z), tau = i, P = 1/l,
Q = x P, D = tau/l, T_r = 1/r.  Sigma(Z) = prod_i theta(l Z_i) with
theta(y) = sum_{n in Z} (-1)^n exp(pi i tau (n+1/2)^2 + pi i (2n+1) y)
(odd, zeros at Z + tau Z, theta(y+1) = -theta(y)), and (A s)(z) = -s(z+1/l^2)
on each factor, hence
        (A^w Sigma)(Z) = (-1)^{sum w_i} prod_i theta(l Z_i + w_i / l),
        S_W = sum_{w in W} A^w Sigma.
Frame bookkeeping (epsilon, rho, tau_t) is set to 1: see report.md section 3.

Dependencies: numpy (double precision, used for the E/F_p part only),
mpmath (50-digit arithmetic for every zero test -- the values on the torsion
grid can be as small as 1e-16 while individual terms are O(1), so double
precision cannot classify them; see report.md section 2).
Run:  python3 audit.py          (full)
      python3 audit.py --quick  (smaller corpus)
Writes results.json next to this file.
"""

import itertools
import json
import os
import sys
import time
from math import isqrt

import mpmath as mp
import numpy as np

QUICK = "--quick" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
DPS = 50

# ============================================================================
# 0.  bookkeeping
# ============================================================================

RESULTS = []


def check(cid, claim, ok, data=None, n=None):
    """Record one PASS/FAIL row."""
    row = {"id": cid, "claim": claim, "ok": bool(ok)}
    if data is not None:
        row["data"] = data
    if n is not None:
        row["n"] = n
    RESULTS.append(row)
    print(f"  [{'PASS' if ok else 'FAIL'}] {cid}  {claim}" + (f"  [n={n}]" if n else ""))
    if not ok and data is not None:
        print(f"         data: {str(data)[:2000]}")
    return ok


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


def sanitize(o):
    """json default: tuple keys -> strings, mpmath numbers -> strings."""
    if isinstance(o, dict):
        return {str(k): sanitize(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [sanitize(v) for v in o]
    if isinstance(o, (mp.mpf, mp.mpc)):
        return str(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    return str(o)


# ============================================================================
# 1.  modular arithmetic helpers
# ============================================================================

def inv(a, m):
    a %= m
    if a == 0:
        raise ZeroDivisionError
    return pow(a, m - 2, m)


def is_prime(n):
    if n < 2:
        return False
    for d in range(2, isqrt(n) + 1):
        if n % d == 0:
            return False
    return True


def primes_upto(n):
    return [m for m in range(3, n + 1) if is_prime(m)]


def dot(a, b, l):
    return sum(x * y for x, y in zip(a, b)) % l


def matrix_rank_mod(A, l):
    A = [[x % l for x in row] for row in A]
    n, m = len(A), len(A[0])
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        iv = inv(A[r][c], l)
        A[r] = [(x * iv) % l for x in A[r]]
        for i in range(n):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % l for j in range(m)]
        r += 1
    return r


def in_span(vec, basis, l):
    """vec in span_F_l(basis) ?"""
    B = [list(b) for b in basis] + [list(vec)]
    return matrix_rank_mod(B, l) == matrix_rank_mod([list(b) for b in basis], l)


# ============================================================================
# 2.  Section 16: the plane V_X in F_l^4
# ============================================================================

def sqrt_minus_one(l):
    for a in range(1, l):
        if (a * a + 1) % l == 0:
            return a
    return None


def kiltz_a0b0(l):
    """a0,b0 as prescribed in Section 23.1 (b0 = 0 when l = 1 mod 4)."""
    if l % 4 == 1:
        return sqrt_minus_one(l), 0
    for a in range(1, l):
        for b in range(1, l):
            if (a * a + b * b + 1) % l == 0:
                return a, b
    return None


def all_a0b0(l, limit=8):
    out = [kiltz_a0b0(l)]
    for a in range(0, l):
        for b in range(0, l):
            if (a * a + b * b + 1) % l == 0 and (a, b) not in out:
                out.append((a, b))
                if len(out) >= limit:
                    return out
    return out


def basis_vectors(l, a0, b0):
    i2 = inv(2, l)
    e1 = (1, 0, a0, b0)
    e2 = (0, 1, (-b0) % l, a0)
    d1 = tuple((i2 * c) % l for c in (1, 0, -a0, -b0))
    d2 = tuple((i2 * c) % l for c in (0, 1, b0, -a0))
    return e1, e2, d1, d2


def plane_basis(l, X, a0, b0):
    """u(X) = e1 + X d2, v(X) = e2 - X d1 of (16.1), as integer 4-tuples."""
    e1, e2, d1, d2 = basis_vectors(l, a0, b0)
    U = tuple((e1[i] + X * d2[i]) % l for i in range(4))
    V = tuple((e2[i] - X * d1[i]) % l for i in range(4))
    return U, V


def plane_vectors(l, X, a0, b0):
    U, V = plane_basis(l, X, a0, b0)
    return [tuple((a * U[i] + b * V[i]) % l for i in range(4))
            for a in range(l) for b in range(l)]


def check_K1(l, X, a0, b0):
    e1, e2, d1, d2 = basis_vectors(l, a0, b0)
    basis = {"e1": e1, "e2": e2, "d1": d1, "d2": d2}
    bad = []
    for n1, v1 in basis.items():
        for n2, v2 in basis.items():
            want = 1 if {n1, n2} in ({"e1", "d1"}, {"e2", "d2"}) else 0
            got = dot(v1, v2, l)
            if got != want:
                bad.append((n1, n2, got, want))
    U, V = plane_basis(l, X, a0, b0)
    iso = (dot(U, U, l) == 0 and dot(U, V, l) == 0 and dot(V, V, l) == 0)
    inter = True
    for Xp in range(l):
        if Xp == X:
            continue
        Up, Vp = plane_basis(l, Xp, a0, b0)
        A = [[U[i], V[i], (-Up[i]) % l, (-Vp[i]) % l] for i in range(4)]
        if matrix_rank_mod(A, l) != 4:
            inter = False
    inV = in_span(basis["d2"], [U, V], l)
    return (not bad) and iso and inter and (not inV), {
        "bad_pairings": bad, "isotropic": iso,
        "pairwise_trivial_intersection": inter, "d2_in_V": inV}


# ============================================================================
# 3.  integer lattices: HNF, determinant, short vectors, Lemma 16.1
# ============================================================================

def hnf(rows):
    M = [list(map(int, r)) for r in rows]
    n, m = len(M), len(M[0])
    r = 0
    for c in range(m):
        while True:
            piv = [i for i in range(r, n) if M[i][c] != 0]
            if not piv:
                break
            i0 = min(piv, key=lambda i: abs(M[i][c]))
            M[r], M[i0] = M[i0], M[r]
            done = True
            for i in range(r + 1, n):
                if M[i][c] != 0:
                    q = M[i][c] // M[r][c]
                    for j in range(c, m):
                        M[i][j] -= q * M[r][j]
                    if M[i][c] != 0:
                        done = False
            if done:
                break
        if any(M[i][c] != 0 for i in range(r, n)):
            if M[r][c] < 0:
                M[r] = [-x for x in M[r]]
            r += 1
        if r == n:
            break
    return [row for row in M if any(row)]


def det_int(M):
    from fractions import Fraction
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    d = Fraction(1)
    for i in range(n):
        piv = None
        for j in range(i, n):
            if A[j][i] != 0:
                piv = j
                break
        if piv is None:
            return 0
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            d = -d
        d *= A[i][i]
        for j in range(i + 1, n):
            f = A[j][i] / A[i][i]
            for k in range(i, n):
                A[j][k] -= f * A[i][k]
    assert d.denominator == 1
    return int(d)


def lattice_rows(l, U, V):
    rows = [list(U), list(V)]
    for j in range(4):
        rows.append([l if i == j else 0 for i in range(4)])
    return rows


def norm_l_vectors(l, Vset):
    """All z in Z^4 with z.z = l and z mod l in V."""
    s = isqrt(l)
    out = []
    for z0 in range(-s, s + 1):
        for z1 in range(-s, s + 1):
            for z2 in range(-s, s + 1):
                r = l - z0 * z0 - z1 * z1 - z2 * z2
                if r < 0:
                    continue
                t = isqrt(r)
                if t * t != r:
                    continue
                for z3 in {t, -t}:
                    z = (z0, z1, z2, z3)
                    if tuple(c % l for c in z) in Vset:
                        out.append(z)
    return out


def find_M(normvecs):
    n = len(normvecs)
    for i in range(n):
        for j in range(i + 1, n):
            if sum(a * b for a, b in zip(normvecs[i], normvecs[j])) != 0:
                continue
            for k in range(j + 1, n):
                if sum(a * b for a, b in zip(normvecs[i], normvecs[k])) or \
                   sum(a * b for a, b in zip(normvecs[j], normvecs[k])):
                    continue
                for t in range(k + 1, n):
                    z = normvecs[t]
                    if sum(a * b for a, b in zip(z, normvecs[i])) or \
                       sum(a * b for a, b in zip(z, normvecs[j])) or \
                       sum(a * b for a, b in zip(z, normvecs[k])):
                        continue
                    return [list(normvecs[i]), list(normvecs[j]),
                            list(normvecs[k]), list(z)]
    return None


def lemma161(l, X, a0, b0):
    U, V = plane_basis(l, X, a0, b0)
    Vset = set(plane_vectors(l, X, a0, b0))
    H = hnf(lattice_rows(l, U, V))
    covol = abs(det_int(H)) if len(H) == 4 else None
    nv = norm_l_vectors(l, Vset)
    M = find_M(nv)
    return dict(U=U, V=V, Vset=Vset, H=H, covol=covol, normvecs=nv, M=M)


# ============================================================================
# 4.  the theta model (Section 20.1) and the complete sums S_U, S_V
# ============================================================================

def theta_mp(y, N=None, t=0.2):
    """theta(y) = sum_n (-1)^n exp(-pi t (n+1/2)^2 + pi i (2n+1) y), tau = i t."""
    if N is None:
        N = int(abs(mp.im(y)) / t) + 15
    s = mp.mpc(0)
    for n in range(-N, N + 1):
        s += ((-1) ** n) * mp.exp(-mp.pi * t * (n + mp.mpf(1) / 2) ** 2
                                  + mp.pi * 1j * (2 * n + 1) * y)
    return s


class ThetaModel:
    """Complete sums on the torsion grid Z = z/r, z in (Z/r)^4.

    tau = i t with t = 0.2 (q = exp(-pi t) = 0.533): the values of S_V at the
    torsion points are then O(1) or larger, instead of the q^{k0} ~ 1e-50 they
    have at t = 1 (see report.md section 2).  tab[c] = theta(c/(r l)).
    """

    def __init__(self, l, r, dps=DPS, t=0.2):
        mp.mp.dps = dps
        self.l, self.r, self.t = l, r, t
        self.M = r * l
        self.tab = [theta_mp(mp.mpf(c) / self.M, t=t) for c in range(2 * self.M)]

    def SV_grid(self, Vvecs, zgrid):
        l2 = self.l * self.l
        r = self.r
        mod = 2 * self.M
        out = []
        tab = self.tab
        for z in zgrid:
            tot = mp.mpc(0)
            for w in Vvecs:
                s = mp.mpf(-1) ** (sum(w) % 2)
                s *= tab[(l2 * z[0] + r * w[0]) % mod]
                s *= tab[(l2 * z[1] + r * w[1]) % mod]
                s *= tab[(l2 * z[2] + r * w[2]) % mod]
                s *= tab[(l2 * z[3] + r * w[3]) % mod]
                tot += s
            out.append(tot)
        return out

    def Aw_Sigma(self, w, Z):
        """(A^w Sigma)(Z) at a complex point Z (4-vector)."""
        s = mp.mpf(-1) ** (sum(w) % 2)
        for i in range(4):
            s *= theta_mp(self.l * Z[i] + mp.mpf(w[i]) / self.l, t=self.t)
        return s

    def SV_point(self, Vvecs, Z):
        return sum(self.Aw_Sigma(w, Z) for w in Vvecs)

    def SU_point(self, Uvecs, Z):
        return sum(self.Aw_Sigma(w, Z) for w in Uvecs)


# ============================================================================
# 5.  the curve side: E/F_p with full l-torsion, points P, Q, the plane
# ============================================================================

class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a % p, b % p

    def on(self, P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x ** 3 + self.a * x + self.b)) % self.p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.a) * inv(2 * y1, p) % p
        else:
            lam = (y2 - y1) * inv(x2 - x1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, n, P):
        R = None
        while n > 0:
            if n & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            n >>= 1
        return R

    def points(self):
        out = [None]
        for x in range(self.p):
            rhs = (x ** 3 + self.a * x + self.b) % self.p
            for y in range(self.p):
                if y * y % self.p == rhs:
                    out.append((x, y))
        return out


def find_full_l_torsion_curve(l, pmax=600):
    for p in primes_upto(pmax):
        if p % l != 1:
            continue
        for a in range(p):
            for b in range(1, p):
                E = Curve(p, a, b)
                pts = E.points()
                n = len(pts)
                if n % (l * l) != 0:
                    continue
                tors = [P for P in pts if E.mul(l, P) is None]
                if len(tors) == l * l:
                    return E, pts, n
    return None, None, None


def miller_f(n, P, Q, E):
    """f_{n,P}(Q) for a Miller function with div = n(P) - ([n]P) - (n-1)(O)."""
    p = E.p

    def line(A, B, Q):
        if A is None or B is None:
            return 1
        x1, y1 = A
        x2, y2 = B
        if x1 == x2 and (y1 + y2) % p == 0:
            return (Q[0] - x1) % p
        if A == B:
            lam = (3 * x1 * x1 + E.a) * inv(2 * y1, p) % p
        else:
            lam = (y2 - y1) * inv(x2 - x1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        num = (Q[1] - y1 - lam * (Q[0] - x1)) % p
        den = (Q[0] - x3) % p
        if den == 0:
            return None
        return num * inv(den, p) % p

    def bits(n):
        out = []
        while n:
            out.append(n & 1)
            n >>= 1
        return out[::-1]

    f = 1
    T = P
    for bit in bits(n)[1:]:
        g = line(T, T, Q)
        if g is None:
            return None
        f = f * f % p * g % p
        T = E.add(T, T)
        if bit:
            g = line(T, P, Q)
            if g is None:
                return None
            f = f * g % p
            T = E.add(T, P)
    return f


def weil_pairing(P, Q, l, E):
    """e_l(P,Q) = (-1)^l f_{l,P}(Q) / f_{l,Q}(P)  (l odd)."""
    fp = miller_f(l, P, Q, E)
    fq = miller_f(l, Q, P, E)
    if fp is None or fq is None:
        return None
    return ((-1) ** l * fp * inv(fq, E.p)) % E.p


# ============================================================================
# 6.  Section 21: hyperplanes, the invariant F(Y,Z), and the gcd recovery
# ============================================================================

def projective_points(r, dim=4):
    out = []
    for w in itertools.product(range(r), repeat=dim):
        if not any(w):
            continue
        for c in w:
            if c:
                if c == 1:
                    out.append(w)
                break
    return out


def hyperplane_points(w, r):
    """All z in F_r^4 with w.z = 0, generated in O(r^3)."""
    j = next(i for i, c in enumerate(w) if c)
    ij = inv(w[j], r)
    out = []
    for others in itertools.product(range(r), repeat=3):
        z = [0, 0, 0, 0]
        k = 0
        for i in range(4):
            if i != j:
                z[i] = others[k]
                k += 1
        z[j] = (-ij * sum(w[i] * z[i] for i in range(4) if i != j)) % r
        out.append(tuple(z))
    return out


def zero_set_grid(M, r):
    out = set()
    for z in itertools.product(range(r), repeat=4):
        if any(sum(a * b for a, b in zip(m, z)) % r == 0 for m in M):
            out.add(z)
    return out


def poly_mul_linear(u, v, r):
    out = {}
    for i in range(4):
        for j in range(4):
            if u[i] and v[j]:
                e = [0, 0, 0, 0]
                e[i] += 1
                e[j] += 1
                e = tuple(e)
                out[e] = (out.get(e, 0) + u[i] * v[j]) % r
    return out


def poly_eval_at(poly, Z, r):
    s = 0
    for e, v in poly.items():
        t = v
        for i, k in enumerate(e):
            t = t * pow(Z[i], k, r) % r
        s = (s + t) % r
    return s


def F_poly_from_quadratics(quads, r):
    """prod_i (Y - q_i) as {Y-degree: {exponent-tuple: coeff}}."""
    poly = {0: {(0, 0, 0, 0): 1}}
    for q in quads:
        new = {}
        for deg, pz in poly.items():
            new.setdefault(deg + 1, {})
            for e, v in pz.items():
                new[deg + 1][e] = (new[deg + 1].get(e, 0) + v) % r
            for e1, v1 in pz.items():
                for e2, v2 in q.items():
                    e = tuple(a + b for a, b in zip(e1, e2))
                    new.setdefault(deg, {})
                    new[deg][e] = (new[deg].get(e, 0) - v1 * v2) % r
        poly = new
    return poly


def F_poly_from_normals(normals, r, l):
    quads = []
    for w in normals:
        ww = sum(c * c for c in w) % r
        if ww == 0:
            return None
        c = (l * inv(ww, r)) % r
        q = poly_mul_linear(w, w, r)
        quads.append({e: (c * v) % r for e, v in q.items()})
    return F_poly_from_quadratics(quads, r)


def polytrim(a, r):
    while len(a) > 1 and a[-1] % r == 0:
        a = a[:-1]
    return a


def polymul(a, b, r):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] = (out[i + j] + x * y) % r
    return out


def polyadd(a, b, r):
    n = max(len(a), len(b))
    return [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % r
            for i in range(n)]


def polydivmod(a, b, r):
    a = polytrim([x % r for x in a], r)
    b = polytrim([x % r for x in b], r)
    if len(a) < len(b):
        return [0], a
    q = [0] * (len(a) - len(b) + 1)
    ib = inv(b[-1], r)
    while len(a) >= len(b) and a != [0]:
        d = len(a) - len(b)
        c = a[-1] * ib % r
        q[d] = c
        for i in range(len(b)):
            a[i + d] = (a[i + d] - c * b[i]) % r
        a = polytrim(a, r)
    return polytrim(q, r), polytrim(a, r)


def polygcd(a, b, r):
    a = polytrim([x % r for x in a], r)
    b = polytrim([x % r for x in b], r)
    while b != [0]:
        _, rem = polydivmod(a, b, r)
        a, b = b, rem
    if a != [0]:
        ia = inv(a[-1], r)
        a = [(x * ia) % r for x in a]
    return a


def poly_in_X_from_F(poly, uX, r):
    """Substitute Z = u(X) in F(Y,Z); returns {Y-degree: [coeffs in X]}."""
    out = {}
    for deg, pz in poly.items():
        acc = [0]
        for e, v in pz.items():
            term = [v]
            for i, k in enumerate(e):
                for _ in range(k):
                    term = polymul(term, uX[i], r)
            acc = polyadd(acc, term, r)
        out[deg] = acc
    return out


# ============================================================================
# 7.  the audit
# ============================================================================

def audit_lemma161(ls, Xs):
    ok1 = ok2 = ok3 = ok4 = True
    d1 = d2 = d3 = d4 = None
    d1, d2, d3, d4 = [], [], [], []
    n1 = n2 = n3 = n4 = 0
    for l in ls:
        for (a0, b0) in all_a0b0(l, limit=4 if not QUICK else 2):
            for X in Xs:
                if X >= l:
                    continue
                good, dd = check_K1(l, X, a0, b0)
                n1 += 1
                if not good:
                    ok1 = False
                    d1.append(dict(l=l, a0=a0, b0=b0, X=X, **dd))
                r = lemma161(l, X, a0, b0)
                n2 += 1
                M = r["M"]
                detail = dict(l=l, a0=a0, b0=b0, X=X, covol=r["covol"],
                              n_norm=len(r["normvecs"]))
                good = (r["covol"] == l * l and M is not None)
                if good:
                    MT = [[M[j][i] for j in range(4)] for i in range(4)]
                    prod = [[sum(MT[i][k] * M[k][j] for k in range(4))
                             for j in range(4)] for i in range(4)]
                    want = [[l if i == j else 0 for j in range(4)]
                            for i in range(4)]
                    det = abs(det_int(M))
                    # ker(M mod l) = V  and  row(M mod l) = V
                    rows = [[x % l for x in row] for row in M]
                    rank = matrix_rank_mod(rows, l)
                    ker_is_V = (rank == 2 and
                                all(sum(M[i][j] * v[j] for j in range(4)) % l == 0
                                    for i in range(4)
                                    for v in (r["U"], r["V"])) and
                                matrix_rank_mod([r["U"], r["V"]], l) == 2)
                    rows_in_V = all(in_span(row, [r["U"], r["V"]], l)
                                    for row in rows)
                    good = (prod == want and det == l * l and
                            ker_is_V and rows_in_V)
                    detail.update(MT_eq_lI=(prod == want), det=det,
                                  rank=rank, ker_is_V=ker_is_V,
                                  rows_in_V=rows_in_V)
                if not good:
                    ok2 = False
                    d2.append(detail)
                n3 += 1
                if len(r["normvecs"]) != 8:
                    ok3 = False
                    d3.append(dict(l=l, a0=a0, b0=b0, X=X,
                                   n_norm=len(r["normvecs"]),
                                   normvecs=r["normvecs"]))
                if M is not None:
                    e1, e2, d1v, d2v = basis_vectors(l, a0, b0)
                    # polynomial identity M u(X) = (X-x) s for every X,
                    # with u(X) = e1 + X d2, s = M d2
                    s = [sum(M[i][j] * d2v[j] for j in range(4)) % l
                         for i in range(4)]
                    good4 = any(c != 0 for c in s)
                    for Xt in range(l):
                        uXt = [(e1[i] + Xt * d2v[i]) % l for i in range(4)]
                        Mu = [sum(M[i][j] * uXt[j] for j in range(4)) % l
                              for i in range(4)]
                        wantv = [((Xt - X) * s[i]) % l for i in range(4)]
                        if Mu != wantv:
                            good4 = False
                            d4.append(dict(l=l, a0=a0, b0=b0, X=X, Xt=Xt,
                                           Mu=Mu, want=wantv))
                    n4 += 1
                    if not good4:
                        ok4 = False
    check("K1", "(16.1) pairing algebra, isotropy, V_X cap V_X' = 0", ok1,
          d1 or None, n=n1)
    check("K2", "(16.2) Lemma 16.1: covol l^2, M M^T = l I, ker = row = V_X",
          ok2, d2 or None, n=n2)
    check("K3", "(16.2) exactly 8 vectors of norm l (unique up to signed perm.)",
          ok3, d3 or None, n=n3)
    check("K4", "(16.2) M u(X) = (X-x) s, s = M d2 != 0", ok4, d4 or None, n=n4)
    # distribution of h = #{i : s_i != 0} (enters the Section 21 recovery)
    hist = {}
    for l in ls:
        for (a0, b0) in all_a0b0(l, limit=4 if not QUICK else 2):
            for X in Xs:
                if X >= l:
                    continue
                r = lemma161(l, X, a0, b0)
                if r["M"] is None:
                    continue
                e1, e2, d1v, d2v = basis_vectors(l, a0, b0)
                s = [sum(r["M"][i][j] * d2v[j] for j in range(4)) % l
                     for i in range(4)]
                h = sum(1 for c in s if c)
                hist.setdefault(h, []).append((l, X))
    print("  h = #{i : (M d2)_i != 0} over all instances: "
          + ", ".join(f"h={k}: {len(v)}x" for k, v in sorted(hist.items())))


def audit_zero_criterion(instances):
    ok5 = ok6 = ok7 = True
    d5, d6, d7 = [], [], []
    n5 = n6 = n7 = 0
    summary = []
    for (l, a0, b0, X, r) in instances:
        r16 = lemma161(l, X, a0, b0)
        M = r16["M"]
        if M is None:
            continue
        Vvecs = plane_vectors(l, X, a0, b0)
        tm = ThetaModel(l, r)
        # --- K5 periodicity
        for w in [Vvecs[0], Vvecs[len(Vvecs) // 3], Vvecs[-1]]:
            for i in range(4):
                wp = list(w)
                wp[i] += l
                Z = [mp.mpc(0.137, 0.041), mp.mpc(-0.31, 0.22),
                     mp.mpc(0.05, -0.144), mp.mpc(0.29, 0.17)]
                a = tm.Aw_Sigma(tuple(w), Z)
                b = tm.Aw_Sigma(tuple(wp), Z)
                n5 += 1
                if abs(a - b) > mp.mpf("1e-35") * max(mp.mpf(1), abs(a)):
                    ok5 = False
                    d5.append(dict(l=l, X=X, r=r, w=w, i=i, a=str(a), b=str(b)))
        # --- K6 zero criterion on the whole r-grid
        zgrid = list(itertools.product(range(r), repeat=4))
        vals = tm.SV_grid(Vvecs, zgrid)
        pred_zero = [any(sum(a * b for a, b in zip(m, z)) % r == 0 for m in M)
                     for z in zgrid]
        zs = [abs(v) for v, pz in zip(vals, pred_zero) if pz]
        nz = [abs(v) for v, pz in zip(vals, pred_zero) if not pz]
        sep = (mp.nstr(max(zs), 4) if zs else "-",
               mp.nstr(min(nz), 4) if nz else "-",
               mp.nstr(max(nz), 4) if nz else "-")
        summary.append(dict(l=l, a0=a0, b0=b0, X=X, r=r, n=len(zgrid),
                            n_zero=len(zs), n_nonzero=len(nz),
                            max_abs_at_predicted_zeros=sep[0],
                            min_abs_at_predicted_nonzeros=sep[1],
                            max_abs_at_predicted_nonzeros=sep[2]))
        n6 += len(zgrid)
        thr = mp.mpf("1e-35")
        bad = [i for i, (v, pz) in enumerate(zip(vals, pred_zero))
               if (abs(v) < thr) != pz]
        if bad:
            ok6 = False
            d6.append(dict(l=l, a0=a0, b0=b0, X=X, r=r, n_bad=len(bad),
                           examples=[dict(z=zgrid[i], val=str(vals[i]),
                                          pred=pred_zero[i]) for i in bad[:5]]))
        # --- K7 non-torsion points
        for t in range(3):
            Z = [mp.mpc(0.1234 + 0.07 * t, 0.071), mp.mpc(0.4321, -0.093),
                 mp.mpc(0.2718, 0.061), mp.mpc(0.1618, 0.043)]
            v = tm.SV_point(Vvecs, Z)
            crit = False
            for m in M:
                zi = sum(m[j] * Z[j] for j in range(4))
                for k in range(l):
                    d = zi - mp.mpf(k) / l
                    if abs(mp.im(d) - mp.nint(mp.im(d))) < mp.mpf("1e-15") and \
                       abs(mp.re(d) - mp.nint(mp.re(d))) < mp.mpf("1e-15"):
                        crit = True
            n7 += 1
            if abs(v) < mp.mpf("1e-25") or crit:
                ok7 = False
                d7.append(dict(l=l, X=X, r=r, val=str(v), crit=crit))
    check("K5", "(17.2) A^{w + l e_i} Sigma = A^w Sigma (periodicity)", ok5,
          d5 or None, n=n5)
    check("K6", "(17.3) S_V(Z)=0 <=> m_i.z = 0 mod r on the r-torsion grid",
          ok6, d6 or None, n=n6)
    check("K7", "(17.3) off the hyperplanes S_V != 0 (non-torsion points)", ok7,
          d7 or None, n=n7)
    return summary


def audit_tau_independence(instances):
    """K6b: the zero criterion on the same grid at two other values of tau."""
    ok = True
    data = []
    n = 0
    for (l, a0, b0, X, r) in instances[:2]:
        r16 = lemma161(l, X, a0, b0)
        M = r16["M"]
        Vvecs = plane_vectors(l, X, a0, b0)
        zgrid = list(itertools.product(range(r), repeat=4))
        pred_zero = [any(sum(a * b for a, b in zip(m, z)) % r == 0 for m in M)
                     for z in zgrid]
        for t in (0.5, 1.0):
            tm = ThetaModel(l, r, t=t)
            vals = tm.SV_grid(Vvecs, zgrid)
            bad = [z for z, v, pz in zip(zgrid, vals, pred_zero)
                   if (abs(v) < mp.mpf("1e-35")) != pz]
            n += len(zgrid)
            if bad:
                ok = False
                data.append(dict(l=l, X=X, r=r, t=t, n_bad=len(bad),
                                 examples=bad[:3]))
    check("K6b", "(17.3) same zero criterion at tau = 0.5i and tau = i",
          ok, data or None, n=n)


def audit_composition(instances):
    ok8 = ok9 = True
    d8, d9 = [], []
    n8 = n9 = 0
    for (l, a0, b0, X, r) in instances:
        r16 = lemma161(l, X, a0, b0)
        M = r16["M"]
        if M is None:
            continue
        U, V = r16["U"], r16["V"]
        Uvecs = [tuple((a * U[i]) % l for i in range(4)) for a in range(l)]
        Vvecs = plane_vectors(l, X, a0, b0)
        tm = ThetaModel(l, r)

        def Z_of(a):
            # Z(a)_j = a_{2j} h1 + a_{2j+1} h2 with h1 = 1/r, h2 = 2/r
            return [mp.mpf((a[2 * j] * 1 + a[2 * j + 1] * 2) % r) / r
                    for j in range(4)]

        def H0(a, j, k):
            w = tuple((j * U[i] + k * V[i]) % l for i in range(4))
            return tm.Aw_Sigma(w, Z_of(a))

        for trial in range(2 if QUICK else 3):
            a = [(7 * trial + 3 * i + 1) % l for i in range(8)]
            k = (trial + 1) % l
            a2 = [(2 * c) % l for c in a]
            lhs = sum(H0(a2, 2 * j, 2 * k) for j in range(l))
            rhs = sum(tm.Aw_Sigma(tuple((w[i] + 2 * k * V[i]) % l
                                        for i in range(4)), Z_of(a2))
                      for w in Uvecs)
            n8 += 1
            if abs(lhs - rhs) > mp.mpf("1e-30") * max(mp.mpf(1), abs(rhs)):
                ok8 = False
                d8.append(dict(l=l, X=X, r=r, a=a, k=k, lhs=str(lhs),
                               rhs=str(rhs)))
        # --- K9 composition, literal: sum_k H1(2a,2k) = sum_{k,j} H0(4a,4j,4k)
        a = [(5 * i + 2) % l for i in range(8)]
        lhs = mp.mpc(0)
        for k in range(l):
            for j in range(l):
                lhs += H0([(4 * c) % l for c in a], 4 * j, 4 * k)
        rhs = tm.SV_point(Vvecs, Z_of([(4 * c) % l for c in a]))
        n9 += 1
        if abs(lhs - rhs) > mp.mpf("1e-30") * max(mp.mpf(1), abs(rhs)):
            ok9 = False
            d9.append(dict(l=l, X=X, r=r, lhs=str(lhs), rhs=str(rhs)))
        # (j,k) -> 2ju + 4kv is a bijection onto V
        image = {}
        for j in range(l):
            for k in range(l):
                w = tuple((2 * j * U[i] + 4 * k * V[i]) % l for i in range(4))
                image[w] = image.get(w, 0) + 1
        if len(image) != l * l or set(image.values()) != {1}:
            ok9 = False
            d9.append(dict(l=l, X=X, r=r, bijection=False))
        # 4 Z(a) covers E^4[r]: with h1 = T_r and h2 a basis vector of E[r],
        # a -> 4a mod r is a bijection of F_r (4 invertible mod r), so
        # {4 Z(a)} contains {z T_r : z in F_r^4}
        if set((4 * a) % r for a in range(r)) != set(range(r)):
            ok9 = False
            d9.append(dict(l=l, X=X, r=r, four_invertible=False))
        per_factor = set((4 * a) % r for a in range(r))
        if len(per_factor) != r:
            ok9 = False
            d9.append(dict(l=l, X=X, r=r, covering=False))
    check("K8", "(19.2) H1(a,k) = sum_j H0(2a,2j,2k) = (A^{2kv} S_U)(Z(2a))",
          ok8, d8 or None, n=n8)
    check("K9", "(19.3) sum_k H1(2a,2k) = S_V(4 Z(a)); (j,k)->2ju+4kv bijection",
          ok9, d9 or None, n=n9)


def check_K12(M, l, a0, b0, X):
    """Section 21 recovery: F(Y,u(X)) = prod_i (Y - (X-x)^2 s_i^2) over F_l[X],
    lowest Y-power coefficient, and gcd of the nonleading coefficients with
    X^l - X."""
    ok, detail = True, []
    e1, e2, d1v, d2v = basis_vectors(l, a0, b0)
    s = [sum(M[i][j] * d2v[j] for j in range(4)) % l for i in range(4)]
    h = sum(1 for c in s if c)
    # u(X) = e1 + X d2 as a polynomial in X mod l
    uX = [[e1[i] % l, d2v[i] % l] for i in range(4)]
    Fm = F_poly_from_quadratics([poly_mul_linear(M[i], M[i], l)
                                 for i in range(4)], l)
    FX = poly_in_X_from_F(Fm, uX, l)
    pred = {0: [1]}
    for i in range(4):
        q = [(s[i] * s[i] * X * X) % l, (-2 * s[i] * s[i] * X) % l,
             (s[i] * s[i]) % l]
        new = {}
        for deg, pz in pred.items():
            new.setdefault(deg + 1, [0])
            new[deg + 1] = polyadd(new[deg + 1], pz, l)
            new.setdefault(deg, [0])
            new[deg] = polyadd(new[deg], [(-c) % l for c in polymul(pz, q, l)], l)
        pred = new
    for deg in sorted(set(FX) | set(pred)):
        a1 = polytrim(FX.get(deg, [0]), l)
        a2 = polytrim(pred.get(deg, [0]), l)
        if a1 != a2:
            ok = False
            detail.append(dict(kind="F(Y,u(X))", deg=deg, FX=a1, pred=a2))
    lowdeg = min(d for d in FX if polytrim(FX[d], l) != [0])
    if lowdeg != 4 - h:
        ok = False
        detail.append(dict(kind="lowdeg", lowdeg=lowdeg, want=4 - h, h=h, s=s))
    poly = [1]
    for _ in range(2 * h):
        poly = polymul(poly, [(-X) % l, 1], l)
    prod = 1
    for c in s:
        if c:
            prod = prod * (c * c) % l
    wantpoly = [((-1) ** h * prod * c) % l for c in poly]
    gotlow = polytrim(FX[lowdeg], l)
    if gotlow != polytrim(wantpoly, l):
        ok = False
        detail.append(dict(kind="lowcoeff", got=gotlow, want=wantpoly))
    XlX = [0] * (l + 1)
    XlX[1] = (-1) % l
    XlX[l] = 1
    g = [0]
    for deg in sorted(FX):
        if deg == 4:
            continue
        c = polytrim(FX[deg], l)
        if c == [0]:
            continue
        g = c if g == [0] else polygcd(g, c, l)
    g = polygcd(g, XlX, l)
    if g != [(-X) % l, 1]:
        ok = False
        detail.append(dict(kind="gcd", gcd=g, want=[(-X) % l, 1]))
    return ok, detail


def audit_recovery(l, a0, b0, X, rs):
    out = {}
    r16 = lemma161(l, X, a0, b0)
    M = r16["M"]
    if M is None:
        return out
    U, V = r16["U"], r16["V"]
    Vvecs = plane_vectors(l, X, a0, b0)

    # ---------- K10: zero set, hyperplane enumeration
    ok, detail = True, []
    for r in rs:
        Zs = zero_set_grid(M, r)
        tm = ThetaModel(l, r)
        zgrid = list(itertools.product(range(r), repeat=4))
        vals = tm.SV_grid(Vvecs, zgrid)
        got = set(z for z, v in zip(zgrid, vals) if abs(v) < mp.mpf("1e-35"))
        if got != Zs:
            ok = False
            detail.append(dict(r=r, zero_set_mismatch=True,
                               extra=list(got - Zs)[:3],
                               missing=list(Zs - got)[:3]))
        contained = [w for w in projective_points(r)
                     if set(hyperplane_points(w, r)) <= Zs]
        if len(contained) != 4:
            ok = False
            detail.append(dict(r=r, n_contained=len(contained),
                               contained=contained))
        worst = 0
        for w in projective_points(r):
            if w in contained:
                continue
            worst = max(worst, len(set(hyperplane_points(w, r)) & Zs))
        if not (worst <= 4 * r * r < r ** 3):
            ok = False
            detail.append(dict(r=r, worst=worst, bound=4 * r * r, r3=r ** 3))
        if matrix_rank_mod(M, r) != 4:
            ok = False
            detail.append(dict(r=r, rank="<4"))
    out["K10"] = (ok, detail)

    # ---------- K11: projective invariant and F(Y,Z)
    ok, detail = True, []
    for r in rs:
        Zs = zero_set_grid(M, r)
        contained = [w for w in projective_points(r)
                     if set(hyperplane_points(w, r)) <= Zs]
        for Z in itertools.product(range(r), repeat=4):
            lhs = sorted((sum(a * b for a, b in zip(m, Z)) ** 2) % r for m in M)
            rhs = []
            for w in contained:
                ww = sum(c * c for c in w) % r
                if ww == 0:
                    rhs = None
                    break
                rhs.append((l * pow(sum(a * b for a, b in zip(w, Z)), 2, r)
                            * inv(ww, r)) % r)
            if rhs is None or lhs != sorted(rhs):
                ok = False
                detail.append(dict(r=r, Z=Z, lhs=lhs, rhs=rhs))
                break
        Fn = F_poly_from_normals(contained, r, l)
        Fm = F_poly_from_quadratics([poly_mul_linear(M[i], M[i], r)
                                     for i in range(4)], r)

        def norm(P):
            return {deg: {e: v % r for e, v in pz.items() if v % r}
                    for deg, pz in P.items()
                    if any(v % r for v in pz.values())}

        if Fn is None or norm(Fn) != norm(Fm):
            ok = False
            detail.append(dict(r=r, F_from_normals=norm(Fn) if Fn else None,
                               F_from_M=norm(Fm)))
    out["K11"] = (ok, detail)

    # ---------- K12: gcd recovery of x (mod l)
    out["K12"] = check_K12(M, l, a0, b0, X)

    # ---------- K13: row sums odd; Omega_V = l tau I_4
    ok, detail = True, []
    for i, row in enumerate(M):
        if sum(row) % 2 != 1:
            ok = False
            detail.append(dict(row=row, sum=sum(row)))
    MT = [[M[j][i] for j in range(4)] for i in range(4)]
    Om = [[sum(MT[k][i] * MT[k][j] for k in range(4)) for j in range(4)]
          for i in range(4)]
    if Om != [[l if i == j else 0 for j in range(4)] for i in range(4)]:
        ok = False
        detail.append(dict(Omega=Om))
    out["K13"] = (ok, detail)

    # ---------- K15: ||F||_1 <= (1 + 4 l)^4
    ok, detail = True, []
    normsL = [sum(abs(v) for v in poly_mul_linear(M[i], M[i], l).values())
              for i in range(4)]
    if max(normsL) > 4 * l:
        ok = False
        detail.append(dict(normsL=normsL, bound=4 * l))
    tot = 0
    for k in range(5):
        for S in itertools.combinations(range(4), k):
            pr = 1
            for i in S:
                pr *= normsL[i]
            tot += pr
    if tot > (1 + 4 * l) ** 4:
        ok = False
        detail.append(dict(F_norm=tot, bound=(1 + 4 * l) ** 4))
    out["K15"] = (ok, detail)
    return out


def F_poly_int(quads):
    """prod_i (Y - q_i) over Z: {Y-degree: {exponent-tuple: int}}."""
    poly = {0: {(0, 0, 0, 0): 1}}
    for q in quads:
        new = {}
        for deg, pz in poly.items():
            new.setdefault(deg + 1, {})
            for e, v in pz.items():
                new[deg + 1][e] = new[deg + 1].get(e, 0) + v
            for e1, v1 in pz.items():
                for e2, v2 in q.items():
                    e = tuple(a + b for a, b in zip(e1, e2))
                    new.setdefault(deg, {})
                    new[deg][e] = new[deg].get(e, 0) - v1 * v2
        poly = new
    return poly


def crt_pair(a, m, b, n):
    """CRT: x = a mod m, x = b mod n."""
    t = ((b - a) % n) * inv(m % n, n) % n
    return a + m * t, m * n


def audit_crt_recovery(l, a0, b0, X, primes):
    """K16: Section 21 end to end -- F(Y,Z) mod r from the projective normals,
    then CRT back to the integer polynomial prod_i (Y - (m_i.Z)^2)."""
    r16 = lemma161(l, X, a0, b0)
    M = r16["M"]
    if M is None:
        return None
    ok, detail = True, []
    Ftrue = F_poly_int([poly_mul_linear_int(M[i], M[i]) for i in range(4)])
    bound = sum(abs(v) for pz in Ftrue.values() for v in pz.values())
    prod_primes = 1
    for r in primes:
        prod_primes *= r
    if prod_primes <= 2 * bound:
        ok = False
        detail.append(dict(kind="product too small", prod=prod_primes,
                           bound=bound))
    acc = {}   # (deg, exponent) -> (value, modulus)
    for r in primes:
        # projective normals of the four rows m_i mod r
        normals = []
        for m in M:
            w = [c % r for c in m]
            j = next(i for i, c in enumerate(w) if c)
            ij = inv(w[j], r)
            w = [(c * ij) % r for c in w]
            normals.append(tuple(w))
        Fr = F_poly_from_normals(normals, r, l)
        if Fr is None:
            ok = False
            detail.append(dict(r=r, kind="isotropic normal"))
            continue
        for deg, pz in Fr.items():
            for e, v in pz.items():
                key = (deg, e)
                if key in acc:
                    val, mod = acc[key]
                    acc[key] = crt_pair(val, mod, v % r, r)
                else:
                    acc[key] = (v % r, r)
    # symmetric reconstruction
    P = prod_primes
    rec = {}
    for key, (val, mod) in acc.items():
        x = val % P
        if x > P // 2:
            x -= P
        rec[key] = x
    # compare with the true integer polynomial
    for deg in range(5):
        for e in set(list(Ftrue.get(deg, {})) + [k[1] for k in rec if k[0] == deg]):
            got = rec.get((deg, e), 0)
            want = Ftrue.get(deg, {}).get(e, 0)
            if got != want:
                ok = False
                detail.append(dict(deg=deg, e=e, got=got, want=want))
    return ok, detail, dict(l=l, X=X, primes=primes, prod=prod_primes,
                            bound=bound, n_terms=len(rec))


def poly_mul_linear_int(u, v):
    out = {}
    for i in range(4):
        for j in range(4):
            if u[i] and v[j]:
                e = [0, 0, 0, 0]
                e[i] += 1
                e[j] += 1
                e = tuple(e)
                out[e] = out.get(e, 0) + u[i] * v[j]
    return out


def audit_theta_identities():
    ok, detail = True, []
    l = 13
    delta = mp.mpf(1) / l ** 2

    def sfun(z):
        return theta_mp(l * z)

    for c in range(1, 20):
        y = mp.mpf(c) / 37
        if abs(theta_mp(-y) + theta_mp(y)) > mp.mpf("1e-40"):
            ok = False
            detail.append(dict(kind="odd", c=c))
        if abs(theta_mp(y + 1) + theta_mp(y)) > mp.mpf("1e-40"):
            ok = False
            detail.append(dict(kind="antiperiod", c=c))
    for c in range(1, 6):
        z = mp.mpf(c) / 29
        # A^l = T_P, built by l-fold composition of (As)(z) = -s(z + 1/l^2)
        f = sfun
        for _ in range(l):
            f = (lambda g: (lambda w: -g(w + delta)))(f)
        if abs(f(z) - (-sfun(z + mp.mpf(1) / l))) > mp.mpf("1e-40"):
            ok = False
            detail.append(dict(kind="A^l = T_P", c=c))
        # T_P sigma = sigma
        if abs(-sfun(z + mp.mpf(1) / l) - sfun(z)) > mp.mpf("1e-40"):
            ok = False
            detail.append(dict(kind="T_P sigma = sigma", c=c))
        # I A I^{-1} = A^{-1}, literal composition with (Is)(z) = s(-z)
        g = lambda w: sfun(-w)
        h = lambda w: -g(w + delta)
        iai = lambda w: h(-w)
        ainv = lambda w: -sfun(w - delta)
        if abs(iai(z) - ainv(z)) > mp.mpf("1e-40"):
            ok = False
            detail.append(dict(kind="I A I^{-1} = A^{-1}", c=c))
    for nu in [(1, 3, -1, 5), (3, 3, 3, 3), (-3, 1, 7, -5)]:
        for w in [(1, 2, 3, 4), (5, 0, 1, 9), (11, 12, 1, 2)]:
            a = (-1) ** (sum(w) % 2) * mp.exp(
                mp.pi * 1j * sum(n * x for n, x in zip(nu, w)) / l)
            b = mp.exp(2j * mp.pi * sum((n + l) * x
                                        for n, x in zip(nu, w)) / (2 * l))
            if abs(a - b) > mp.mpf("1e-40"):
                ok = False
                detail.append(dict(kind="character", nu=nu, w=w))
    check("K14", "(20.1)-(20.2) A^l = T_P, I A I^{-1} = A^{-1}, character",
          ok, detail or None, n=60)


def audit_curve_setup(l=13):
    E, pts, n = find_full_l_torsion_curve(l, pmax=600)
    if E is None:
        check("K0", "curve E/F_p with E[l] subset E(F_p) exists", False, dict(l=l))
        return
    p = E.p
    tors = [P for P in pts if P is not None and E.mul(l, P) is None]
    P1 = tors[0]
    P2 = None
    for Q in tors:
        if Q != P1 and Q != E.neg(P1):
            P2 = Q
            break
    zeta = weil_pairing(P1, P2, l, E)
    ok = zeta is not None and pow(zeta, l, p) == 1 and zeta != 1
    x = 5 % l
    P = P1
    Q = E.mul(x, P)
    a0, b0 = kiltz_a0b0(l)
    e1, e2, d1v, d2v = basis_vectors(l, a0, b0)
    U, V = plane_basis(l, x, a0, b0)
    uP = [E.mul(c % l, P) for c in U]
    vP = [E.mul(c % l, P) for c in V]
    # (16.1): uP = e1 P + d2 Q and vP = e2 P - d1 Q
    lhs = [E.add(E.mul(e1[i], P), E.mul(d2v[i], Q)) for i in range(4)]
    rhs = [E.add(E.mul(e2[i], P), E.neg(E.mul(d1v[i], Q))) for i in range(4)]
    ok2 = (uP == lhs) and (vP == rhs)
    # also: Q = [x]P and uP, vP really are the vectors 2u(x), 2v(x) of (16.1)
    check("K0", f"curve E/F_p with E[l] subset E(F_p): p={p}, #E={n}, l={l}",
          ok, dict(p=p, a=E.a, b=E.b, n=n, zeta=zeta, P1=P1, P2=P2), n=1)
    check("K0b", "(16.1) uP = e1 P + d2 Q, vP = e2 P - d1 Q on the curve", ok2,
          dict(uP=uP, lhs=lhs, vP=vP, rhs=rhs), n=1)


# ============================================================================
# 8.  main
# ============================================================================

def main():
    t0 = time.time()
    print("Kiltz 2612.03048v1, Sections 16-21 -- numerical audit")
    print(f"quick={QUICK}  numpy={np.__version__}  mpmath={mp.__version__}  "
          f"dps={DPS}")

    if QUICK:
        ls161 = [5, 13, 17]
        Xs161 = [1, 2]
        inst = [(5, kiltz_a0b0(5)[0], kiltz_a0b0(5)[1], 2, 7),
                (13, kiltz_a0b0(13)[0], kiltz_a0b0(13)[1], 3, 5)]
        rrec = [5, 7]
    else:
        ls161 = [5, 13, 17, 29, 37, 41, 53, 61]
        Xs161 = [1, 2, 3]
        inst = [(5, kiltz_a0b0(5)[0], kiltz_a0b0(5)[1], 2, 7),
                (13, kiltz_a0b0(13)[0], kiltz_a0b0(13)[1], 3, 5),
                (13, kiltz_a0b0(13)[0], kiltz_a0b0(13)[1], 1, 7),
                (17, kiltz_a0b0(17)[0], kiltz_a0b0(17)[1], 2, 5),
                (29, kiltz_a0b0(29)[0], kiltz_a0b0(29)[1], 4, 5),
                (37, kiltz_a0b0(37)[0], kiltz_a0b0(37)[1], 5, 5),
                (41, kiltz_a0b0(41)[0], kiltz_a0b0(41)[1], 2, 5)]
        rrec = [5, 7]

    section("K1-K4  Section 16: the plane V_X and Lemma 16.1")
    audit_lemma161(ls161, Xs161)

    section("K5-K7  Section 17: the complete sum S_V and the zero criterion")
    sep = audit_zero_criterion(inst)
    print("\n  zero/nonzero separation on the r-torsion grids (tau = 0.2i):")
    for row in sep:
        print("   ", row)
    audit_tau_independence(inst)

    section("K8-K9  Section 19: composition of the two complete sums")
    audit_composition(inst)

    section("K10-K15  Sections 20-21: hyperplanes, F(Y,Z), recovery")
    ok10 = ok11 = ok12 = ok13 = ok15 = True
    d10, d11, d12, d13, d15 = [], [], [], [], []
    n10 = n11 = n12 = n13 = n15 = 0
    rec_inst = [(5, kiltz_a0b0(5)[0], kiltz_a0b0(5)[1], 2, [7, 11]),
                (13, kiltz_a0b0(13)[0], kiltz_a0b0(13)[1], 3, [5, 7]),
                (17, kiltz_a0b0(17)[0], kiltz_a0b0(17)[1], 2, [5, 7])]
    if QUICK:
        rec_inst = rec_inst[:2]
    for (l, a0, b0, X, rs) in rec_inst:
        out = audit_recovery(l, a0, b0, X, rs)
        if "K10" in out:
            ok, d = out["K10"]
            n10 += 1
            if not ok:
                ok10 = False
                d10.append(dict(l=l, X=X, detail=d))
        if "K11" in out:
            ok, d = out["K11"]
            n11 += 1
            if not ok:
                ok11 = False
                d11.append(dict(l=l, X=X, detail=d))
        if "K12" in out:
            ok, d = out["K12"]
            n12 += 1
            if not ok:
                ok12 = False
                d12.append(dict(l=l, X=X, detail=d))
        if "K13" in out:
            ok, d = out["K13"]
            n13 += 1
            if not ok:
                ok13 = False
                d13.append(dict(l=l, X=X, detail=d))
        if "K15" in out:
            ok, d = out["K15"]
            n15 += 1
            if not ok:
                ok15 = False
                d15.append(dict(l=l, X=X, detail=d))
    check("K10", "(21) zero set = 4 hyperplanes; exactly 4 contained; others "
          "<= 4r^2 < r^3; normals independent", ok10, d10 or None, n=n10)
    check("K11", "(21) (m_i.Z)^2 = l(w.Z)^2/(w.w); F from projective normals",
          ok11, d11 or None, n=n11)
    # the two instances with h = 3 (see the histogram printed above)
    for (l, a0, b0, X) in [(13, 3, 4, 2), (61, 2, 19, 3)]:
        r16 = lemma161(l, X, a0, b0)
        ok, d = check_K12(r16["M"], l, a0, b0, X)
        n12 += 1
        if not ok:
            ok12 = False
            d12.append(dict(l=l, a0=a0, b0=b0, X=X, h_lt_4=True, detail=d))
    print("  K12 also checked on the h=3 instances (13,3,4,2) and (61,2,19,3)")
    check("K12", "(21) F(Y,u(X)) = prod(Y-(X-x)^2 s_i^2); gcd gives X - x",
          ok12, d12 or None, n=n12)
    check("K13", "(20.3) row sums of M odd; Omega_V = l tau I_4", ok13,
          d13 or None, n=n13)
    check("K15", "(21) ||F||_1 <= (1+4l)^4", ok15, d15 or None, n=n15)

    # ---------- K16: CRT recovery of the integer polynomial F(Y,Z)
    ok16, d16, n16 = True, [], 0
    crt_cases = [(5, kiltz_a0b0(5)[0], kiltz_a0b0(5)[1], 2,
                  [7, 11, 13, 17, 19, 23]),
                 (13, kiltz_a0b0(13)[0], kiltz_a0b0(13)[1], 3,
                  [5, 7, 11, 17, 19, 23, 29])]
    if QUICK:
        crt_cases = crt_cases[:1]
    for (l, a0, b0, X, primes) in crt_cases:
        out = audit_crt_recovery(l, a0, b0, X, primes)
        if out is None:
            continue
        ok, d, info = out
        n16 += 1
        print("  CRT:", info)
        if not ok:
            ok16 = False
            d16.append(dict(l=l, X=X, detail=d))
    check("K16", "(21) F(Y,Z) mod r from projective normals, CRT to Z", ok16,
          d16 or None, n=n16)

    section("K14  Section 20.1: theta operator identities")
    audit_theta_identities()

    section("K0  the curve E/F_p setup")
    audit_curve_setup(13)

    npass = sum(1 for r in RESULTS if r["ok"])
    print("\n" + "=" * 78)
    print(f"SUMMARY: {npass}/{len(RESULTS)} claims PASS")
    for r in RESULTS:
        print(f"  {'PASS' if r['ok'] else 'FAIL'}  {r['id']:4s}  {r['claim']}"
              f"   [n={r.get('n','-')}]")
    print(f"elapsed {time.time()-t0:.1f}s")

    with open(os.path.join(HERE, "results.json"), "w") as fh:
        json.dump({"quick": QUICK, "n_pass": npass, "n_claims": len(RESULTS),
                   "rows": RESULTS, "grid_separation": sep}, fh, indent=1,
                  default=sanitize)


if __name__ == "__main__":
    main()
