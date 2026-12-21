#!/usr/bin/env python3
"""F3 — finite checks for the box-Gauss-sum lower-bound report.

Everything here is finite arithmetic / small brute force.  It backs:
  (1) the Bu-Koh -> BoxGauss translation at L=2, G=(1/2)I, N=4;
  (2) the size of the "digit-representable" quadratic phases (the
      compression obstruction of section 3);
  (3) full-period elimination: summing a periodic quadratic phase over a
      complete period in one variable leaves a quadratic phase;
  (4) the ETH accounting arithmetic of sections 2 and 5.
"""
import itertools, cmath, math
from fractions import Fraction

import numpy as np

def e(x):
    return cmath.exp(2j * math.pi * x)

# ----------------------------------------------------------------------------
# (1) Bu-Koh (D)  Z_{1/2}(2,f) = sum_{x in {0,1}^n} i^{f(x)}  is a BoxGauss
#     instance with d=n, L=2, N=4, G=(1/2)I  (E3 section 2.1).
#
#     NOTE: E3's stated derivation is wrong.  e^{-pi eps |x|^2} is a positive
#     REAL weight, not a phase:  e^{-pi eps x} != e^{2 pi i (-eps/2) x}.
#     The correct reduction takes eps tiny:  |e^{-pi eps |x|^2} - 1| <= pi eps n
#     on {0,1}^n, so |S(eps I) - Z_{1/2}(2,f)| <= pi eps n 2^n.  With
#     eps = 2^{-(2n+M+4)} and M = n+2 this is < 2^{-M}.  Checked below.
# ----------------------------------------------------------------------------
def quad_phase(fcoef, x, n):
    """fcoef: dict (i,j)->int for i<=j, plus ('c',)->int ; returns f(x)."""
    s = fcoef.get(('c',), 0)
    for key, a in fcoef.items():
        if key[0] == 'c':
            continue
        i, j = key
        s += a * x[i] * x[j]
    return s

def bukoh_sum(fcoef, n):
    tot = 0j
    for x in itertools.product((0, 1), repeat=n):
        tot += 1j ** (quad_phase(fcoef, x, n) % 4)
    return tot

def boxgauss_L2(fcoef, n, eps):
    """sum_{x in {0,1}^n} exp(-pi eps |x|^2) exp(f(x)/4)."""
    tot = 0j
    for x in itertools.product((0, 1), repeat=n):
        g = sum(x)
        tot += cmath.exp(-math.pi * float(eps) * g) * e(quad_phase(fcoef, x, n) / 4.0)
    return tot

def check_bukoh_translation(n=4, trials=40, seed=0):
    """|S(eps I) - Z_{1/2}(2,f)| <= pi*eps*n*2^n  for eps tiny."""
    rng = np.random.default_rng(seed)
    eps = Fraction(1, 2 ** (2 * n + 30))
    bound = math.pi * float(eps) * n * 2 ** n
    worst = 0.0
    for _ in range(trials):
        fc = {('c',): int(rng.integers(0, 4))}
        for i in range(n):
            fc[(i, i)] = int(rng.integers(0, 4))
        for i in range(n):
            for j in range(i + 1, n):
                fc[(i, j)] = int(rng.integers(0, 4))
        lhs = boxgauss_L2(fc, n, eps)
        rhs = bukoh_sum(fc, n)
        worst = max(worst, abs(lhs - rhs))
    return worst, bound

# ----------------------------------------------------------------------------
# (2) Digit compression: number of quadratic phases on n = d*k bits that can
#     be written as Q(y) with y_i = sum_j 2^j b_{ij} (d digits of k bits).
# ----------------------------------------------------------------------------
def monomial_basis(n):
    """rows: evaluation of 1, x_i, x_i x_j on all 2^n cube points."""
    pts = list(itertools.product((0, 1), repeat=n))
    cols = [np.array([1] * len(pts))]
    for i in range(n):
        cols.append(np.array([p[i] for p in pts]))
    for i in range(n):
        for j in range(i + 1, n):
            cols.append(np.array([p[i] * p[j] for p in pts]))
    return np.array(cols, dtype=float).T, pts   # 2^n x (1+n+n(n-1)/2)

def digit_pullback_matrix(d, k):
    """n x n symmetric matrix M with  Q(y(b)) = b^T M b  (b in {0,1}^n),
    for the monomial y_i^2 and y_i y_j pulled back through y_i=sum 2^j b_ij."""
    n = d * k
    v = np.array([2.0 ** j for j in range(k)])
    M = np.zeros((n, n))
    for a in range(d):
        for b in range(a, d):
            blk = np.outer(v, v)
            if a == b:      # y_a^2 -> diagonal block
                M[a*k:(a+1)*k, a*k:(a+1)*k] = blk
            else:
                M[a*k:(a+1)*k, b*k:(b+1)*k] = blk
                M[b*k:(b+1)*k, a*k:(a+1)*k] = blk
    return M

def check_digit_count(n=4, d=2, k=2, N=4):
    A, pts = monomial_basis(n)
    # rank of the monomial evaluation matrix over Q  -> injectivity of the
    # coefficient->function map, so #{quadratic phases mod N} = N^rank
    rank = np.linalg.matrix_rank(A)
    total = N ** rank
    # digit-representable: parameters = d(d+1)/2 + d, all in Z_N
    nparam = d * (d + 1) // 2 + d
    # verify the pulled-back monomials are independent (so exactly N^nparam
    # distinct digit-representable phases)
    dg = []
    v = np.array([2.0 ** j for j in range(k)])
    for a in range(d):
        col = np.array([sum(2 ** j * p[a*k + j] for j in range(k)) for p in pts], float)
        dg.append(col)                       # y_a
    for a in range(d):
        for b in range(a, d):
            ya = np.array([sum(2 ** j * p[a*k + j] for j in range(k)) for p in pts], float)
            yb = np.array([sum(2 ** j * p[b*k + j] for j in range(k)) for p in pts], float)
            dg.append(ya * yb)               # y_a y_b
    dg = np.array(dg).T
    dr = np.linalg.matrix_rank(dg)
    return dict(rank_monomials=rank, total_phases=total,
                digit_params=nparam, digit_rank=dr,
                digit_phases=N ** dr,
                ratio_log2=math.log2(N ** dr) - math.log2(total))

def check_kronecker(d=2, k=2):
    """The bit-level coefficient matrix of a digit-quadratic phase is a
    Kronecker product  A (x) (v v^T)  with v=(1,2,...,2^{k-1})."""
    v = np.array([2.0 ** j for j in range(k)])
    A = np.arange(1, d * d + 1, dtype=float).reshape(d, d)
    A = A + A.T
    M = np.kron(A, np.outer(v, v))
    # direct: pull back  sum_{ab} A_ab y_a y_b
    n = d * k
    pts = list(itertools.product((0, 1), repeat=n))
    y = np.array([[sum(2 ** j * p[a*k + j] for j in range(k)) for a in range(d)] for p in pts], float)
    vals = np.einsum('pi,ij,pj->p', y, A, y)
    b = np.array(pts, float)
    vals2 = np.einsum('pi,ij,pj->p', b, M, b)
    return float(np.max(np.abs(vals - vals2)))

def digit_class_membership(n=4, d=2, k=2, N=4):
    """Is the single-monomial phase i^{x_1 x_3} digit-representable?"""
    pts = list(itertools.product((0, 1), repeat=n))
    # all digit-representable phases mod N
    seen = set()
    for coef in itertools.product(range(N), repeat=d * (d + 1) // 2 + d):
        vals = []
        for p in pts:
            y = [sum(2 ** j * p[a*k + j] for j in range(k)) for a in range(d)]
            idx = 0
            s = 0
            for a in range(d):
                for b in range(a, d):
                    s += coef[idx] * y[a] * y[b]; idx += 1
            for a in range(d):
                s += coef[idx] * y[a]; idx += 1
            vals.append(s % N)
        seen.add(tuple(vals))
    target = tuple((p[0] * p[2]) % N for p in pts)      # x_1 x_3
    target2 = tuple((p[0] * p[1]) % N for p in pts)     # x_1 x_2 (inside one digit)
    return dict(N=N, digit_class_size=len(seen), total=N ** 11,
                x1x3_in_class=(target in seen), x1x2_in_class=(target2 in seen))

# ----------------------------------------------------------------------------
# (3) Full-period elimination: for Q quadratic of period N in each variable,
#     g(y) = sum_{x=0}^{N-1} e(Q(x,y)) is a constant times a quadratic phase.
# ----------------------------------------------------------------------------
def full_period_elim(N=5, trials=30, seed=1):
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(trials):
        a = int(rng.integers(0, N)); b = int(rng.integers(0, N))
        c = int(rng.integers(0, N)); l1 = int(rng.integers(0, N))
        l2 = int(rng.integers(0, N))
        def Q(x, y):
            return Fraction(a * x * x + b * x * y + c * y * y + l1 * x + l2 * y, N)
        g = np.array([sum(e(Q(x, y)) for x in range(N)) for y in range(N)])
        # a quadratic phase satisfies  g(y+1)g(y-1)/g(y)^2 constant  (cyclic)
        if np.min(np.abs(g)) < 1e-9:
            continue
        r = np.array([g[(y + 1) % N] * g[(y - 1) % N] / g[y] ** 2 for y in range(N)])
        worst = max(worst, float(np.max(np.abs(r - r[0]))))
    return worst

# ----------------------------------------------------------------------------
# (4) ETH accounting
# ----------------------------------------------------------------------------
def eth_accounting():
    rows = []
    for n in [64, 256, 1024, 4096]:
        m = n                      # 3-CNF with m = n clauses
        s = 3 * m                  # <=3 gates per clause (2 OR + 1 AND)
        qubits = n + 1 + 3 * s     # input + output + O(1) ancilla per gate
        toff = 3 * s
        H = 2 * (n + 1) + 2 * toff # two H layers + 2 H per Toffoli
        N1 = H + qubits            # Montanaro: variables = h + l
        # Bu-Koh gadget stage: O(1) H gates per CCZ (<=3) + 2n at the ends
        H2 = 2 * qubits + 3 * toff
        N2 = H2 - qubits           # Bu-Koh: N = h - n_qubits
        rows.append((n, N1, N2))
    return rows

def barrier_table():
    """Theorem-windows exponent vs the 2^{Omega(n)} lower bound, per regime.

    Upper bound (E3 eq. (0.1)):
       2^{O(s + d loglog(n+4))} (1 + log2(2L) + log2(n+2))^d n^{O(1)}
    so the exponent to compare with n is
       E = d * log2(1 + log2(2L) + log2(n+2)).
    A 2^{Omega(n)} lower bound is consistent only if E >= n.
    """
    out = []
    n = 10 ** 6
    for name, d, L in [
        ("L=2, d=n (Bu-Koh)", n, 2),
        ("digit k=2: L=4, d=n/2", n // 2, 4),
        ("digit k=log2 n: L=n, d=n/log2 n", int(n / math.log2(n)), n),
        ("target: L=n, d=n/log2log2 n", int(n / math.log2(math.log2(n))), n),
        ("naive: L=n, d=n/log2 n", int(n / math.log2(n)), n),
    ]:
        E = d * math.log2(1 + math.log2(2 * L) + math.log2(n + 2))
        out.append((name, d, L, E, E / n))
    return out

if __name__ == "__main__":
    print("=" * 74)
    print("(1) Bu-Koh (D) vs BoxGauss(d=n, L=2, N=4, G=eps I): |S - Z_{1/2}|, bound")
    print("   ", check_bukoh_translation())
    print("=" * 74)
    print("(2) digit compression, n=4 bits, d=2 digits of k=2 bits, N=4")
    for k_, v_ in check_digit_count().items():
        print("    %-16s %s" % (k_, v_))
    print("    Kronecker identity max err:", check_kronecker())
    print("    membership:", digit_class_membership(N=4))
    print("    membership:", digit_class_membership(N=5))
    print("    membership:", digit_class_membership(N=7))
    print("=" * 74)
    print("(3) full-period elimination: second-difference spread of g(y)")
    print("   ", full_period_elim())
    print("=" * 74)
    print("(4) ETH accounting  (n, N1=Montanaro vars, N2=Bu-Koh vars)")
    for r in eth_accounting():
        print("    n=%5d  N1=%6d  N2=%6d   N2/n=%.2f" % (r[0], r[1], r[2], r[2] / r[0]))
    print("=" * 74)
    print("(5) Theorem-windows exponent E = d log2(1+log2(2L)+log2(n+2)), n=10^6:")
    print("    %-32s %10s %14s %10s" % ("regime", "d", "E", "E/n"))
    for name, d, L, E, r in barrier_table():
        print("    %-32s %10d %14.0f %10.2f" % (name, d, E, r))
