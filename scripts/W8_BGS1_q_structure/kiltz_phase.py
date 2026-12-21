#!/usr/bin/env python3
"""
kiltz_phase.py -- reconstruct Kiltz's phase matrix Q from the paper's own
definitions and compute |det B| for it.

Sources (file + section, all line references are to
explorations/B5-glv-kiltz/kiltz.txt = pdftotext of 2612.03048v1.pdf):

  * Kiltz Sec. 2.1 eq. (2.2)  : j = sum_i Y^i y_i,  y_i = sum_nu B^nu (v_{i,nu}
                                + A_rad w_{i,nu}) + Y z_i   (positional radix-B
                                digit chain; the marks are the place values).
  * Kiltz Sec. 6.1            : A_i(w) = 2 w_i^2 - w_i sum_j w_j ,
                                B_ij(w) = w_i w_j ,
                                C(w) = prod_i b_i^{A_i(w)} prod_{i<j} b_ij^{B_ij(w)}.
  * Kiltz Sec. 13 eq. (13.3)  : the phase exponent is  sum_i kappa_i A_i(w)
                                + sum_{i<j} kappa_ij B_ij(w)  with kappa the
                                discrete logs of the net values.
  * Kiltz App. B.2 (l. 2529-2550): the phase is an integer-valued quadratic
                                P(z) mod (b-1) built from dlog_rho(base).
  * Kiltz Sec. 18.3 eq. (18.5) : the net is the sigma-function quotient
                                W_v = sigma(sum v_j z_j) / ( prod sigma(z_j)^{A_j}
                                      prod sigma(z_i+z_j)^{B_ij} ).

Everything below is derived from those definitions; nothing is quoted from
another exploration.

Conventions.  Q(w) = (1/M) q(w) with q integer-valued.  We store S' = 2*S with
Q(w) = w^T S' w / (2M), so that S' is an integer matrix mod 2M and
|det B| = |det S'| / (2M)^m.  (S'_{ii} = 2 kappa_i, S'_{ij} = kappa_ij - kappa_i - kappa_j.)
"""
import math
import random


# --------------------------------------------------------------------------
# Kiltz Sec. 2.1 parameters
# --------------------------------------------------------------------------
def kiltz_params(n):
    """Kiltz eq. (2.1) at bit length n."""
    a = math.ceil(math.sqrt(n))
    d = math.ceil(math.sqrt(4 * n / math.ceil(math.log2(n))))
    g = math.ceil(a / d)
    A_rad = 2 ** math.ceil(n / (2 * a))
    B = A_rad * A_rad + 1
    Y = B ** g
    return dict(n=n, a=a, d=d, g=g, A_rad=A_rad, B=B, Y=Y)


def marks(d, g, A_rad, B, Y):
    """The place values of the digit variables of (2.2), in order.

    (2.2):  j = sum_i Y^i [ sum_nu B^nu (v_{i,nu} + A_rad w_{i,nu}) + Y z_i ]
    so the marks (non-offset list entries) are
        Z_{i,nu}   = [Y^i B^nu] V        coefficient of v_{i,nu}
        Z'_{i,nu}  = [A_rad Y^i B^nu] V  coefficient of w_{i,nu}
        Z_i        = [Y^{i+1}] V         coefficient of z_i
    Returns a list of dicts.  The number of marks is m = 2 d g + d.
    """
    out = []
    for i in range(d):
        for nu in range(g):
            out.append(dict(c=Y ** i * B ** nu, kind="v", i=i, nu=nu))
            out.append(dict(c=A_rad * Y ** i * B ** nu, kind="w", i=i, nu=nu))
        out.append(dict(c=Y ** (i + 1), kind="z", i=i, nu=0))
    return out


# --------------------------------------------------------------------------
# the elliptic net  h(t) = dlog_rho psi_t(V)  (Kiltz Sec. 18.3 / sigma logs)
# --------------------------------------------------------------------------
def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * pow(2 * y1 % p, -1, p) % p
    else:
        lam = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k, P, a, p):
    R = None
    while k:
        if k & 1:
            R = ec_add(R, P, a, p)
        P = ec_add(P, P, a, p)
        k >>= 1
    return R


def curve_order(a, b, p):
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    return cnt


def find_curve_with_big_prime_order(p, ell_min):
    """Search curves y^2=x^3+ax+b over F_p for one with a point of prime order
    ell >= ell_min.  Returns (a, b, N, ell, V)."""
    for a in range(1, 30):
        for b in range(1, 30):
            if (4 * a ** 3 + 27 * b ** 2) % p == 0:
                continue
            N = curve_order(a, b, p)
            # largest prime factor
            n, best, d = N, 1, 2
            while d * d <= n:
                while n % d == 0:
                    best = max(best, d)
                    n //= d
                d += 1
            best = max(best, n)
            if best < ell_min:
                continue
            ell = best
            # a point of order ell
            for x in range(p):
                rhs = (x * x * x + a * x + b) % p
                if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
                    continue
                # sqrt via Tonelli-Shanks
                y = _sqrt_mod(rhs, p)
                if y is None:
                    continue
                Q = ec_mul(N // ell, (x, y), a, p)
                if Q is not None and ec_mul(ell, Q, a, p) is None:
                    return a, b, N, ell, Q
    return None


def _sqrt_mod(n, p):
    if n % p == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def eds(P, a, b, p, Nmax, ell):
    """psi_t(P) for t = 0..Nmax, P of prime order ell.  Elliptic divisibility
    sequence (Stange's elliptic net, 1-D):
        W(m+n) W(m-n) = W(m+1)W(m-1)W(n)^2 - W(n+1)W(n-1)W(m)^2 ,  W(1)=1.
    W(t) = 0 exactly when t = 0 mod ell.
    """
    x, y = P
    W = [0] * (Nmax + 1)
    if Nmax >= 1:
        W[1] = 1
    if Nmax >= 2:
        W[2] = 2 * y % p
    if Nmax >= 3:
        W[3] = (3 * pow(x, 4, p) + 6 * a * x * x + 12 * b * x - a * a) % p
    if Nmax >= 4:
        W[4] = (4 * y * (pow(x, 6, p) + 5 * a * pow(x, 4, p) + 20 * b * pow(x, 3, p)
                         - 5 * a * a * x * x - 4 * a * b * x - 8 * b * b - a ** 3)) % p
    for k in range(5, Nmax + 1):
        if k % ell == 0:
            W[k] = 0
            continue
        for n in (2, 3, 4, 5):
            idx = k - 2 * n
            if idx < 0 or W[idx] % p == 0:
                continue
            m = k - n
            rhs = (W[m + 1] * W[m - 1] * W[n] * W[n]
                   - W[n + 1] * W[n - 1] * W[m] * W[m]) % p
            W[k] = rhs * pow(W[idx], -1, p) % p
            break
        else:
            raise RuntimeError("eds stuck at %d" % k)
    return W


def dlog_table(p):
    """table of discrete logs base a generator of F_p^*, mod p-1."""
    g = None
    for cand in range(2, p):
        seen = set()
        x = 1
        for _ in range(p - 1):
            seen.add(x)
            x = x * cand % p
        if len(seen) == p - 1:
            g = cand
            break
    tbl = {}
    x = 1
    for k in range(p - 1):
        tbl.setdefault(x, k)
        x = x * g % p
    return g, tbl


def dlog_needed(p, needed):
    """dlog base a generator of F_p^*, but only for the values in `needed`
    (O(p) time, O(|needed|) memory)."""
    g = None
    for cand in range(2, p):
        seen = set()
        x = 1
        for _ in range(p - 1):
            seen.add(x)
            x = x * cand % p
        if len(seen) == p - 1:
            g = cand
            break
    out = {}
    x = 1
    for k in range(p - 1):
        if x in needed:
            out[x] = k
        x = x * g % p
    return g, out


def net_logs(p, a, b, ell, V, need):
    """h(t) = dlog psi_t(V) mod (p-1) for t in `need`.  Returns (h, M, gen)."""
    Nmax = max(need)
    W = eds(V, a, b, p, Nmax, ell)
    vals = {W[t] % p for t in need}
    if 0 in vals:
        return None
    g, tbl = dlog_needed(p, vals)
    M = p - 1
    h = {t: tbl[W[t] % p] % M for t in need}
    return h, M, g


# --------------------------------------------------------------------------
# the phase matrix
# --------------------------------------------------------------------------
def build_Sprime(h, cs, M):
    """S' (m x m) integer matrix mod 2M with Q(w) = w^T S' w / (2M):
         S'_ii = 2 kappa_i ,  S'_ij = kappa_ij - kappa_i - kappa_j  (i<j)
       with kappa_i = h(c_i), kappa_ij = h(c_i + c_j).
    """
    m = len(cs)
    mod = 2 * M
    S = [[0] * m for _ in range(m)]
    for i in range(m):
        S[i][i] = (2 * h[cs[i]]) % mod
        for j in range(i + 1, m):
            v = (h[cs[i] + cs[j]] - h[cs[i]] - h[cs[j]]) % M
            S[i][j] = S[j][i] = v % mod
    return S


def build_Sprime_random_h(cs, M, rng):
    """same structure, h replaced by an iid uniform function on the needed values."""
    m = len(cs)
    vals = sorted(set(cs) | set(cs[i] + cs[j] for i in range(m) for j in range(i, m)))
    hh = {t: rng.randrange(M) for t in vals}
    return build_Sprime(hh, cs, M)


def build_Sprime_random_sym(m, M, rng):
    """F2's baseline: iid uniform symmetric integer matrix mod 2M."""
    mod = 2 * M
    S = [[0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i, m):
            S[i][j] = S[j][i] = rng.randrange(mod)
    return S


def det_int(A):
    """exact integer determinant (Bareiss)."""
    n = len(A)
    A = [row[:] for row in A]
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            for i in range(k + 1, n):
                if A[i][k] != 0:
                    A[k], A[i] = A[i], A[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return sign * A[n - 1][n - 1]


def detB(A, M):
    """|det B| for B = A/(2M)."""
    m = len(A)
    return abs(det_int(A)) / float(2 * M) ** m
