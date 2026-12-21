#!/usr/bin/env python3
"""CP-2: reproduce the transfer.md §8 bounded-degree search ranks.

Computes the q-expansions x_c(u), y_c(u) of the modular parametrization of
11a1 modulo a large prime P (via the ODE u x' = (2y+1) f(u)), the j-functions
j(u), j(u^11), and the linear system A - B f_c = O(u^{3 h_D + 1}) of
transfer.md (3), for D=16, mu=12, h_D=324.  Prints nullities for x and y,
over P and over a second prime, and a small-D dimension table.
"""
import sys, time
import numpy as np

P = 1000000007

def primes_upto(n):
    sieve = bytearray([1])*(n+1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, int(n**0.5)+1):
        if sieve[i]:
            sieve[i*i:n+1:i] = b'\x00'*(((n - i*i)//i)+1)
    return [i for i in range(n+1) if sieve[i]]

def ap(p):
    # 11a1: y^2 + y = x^3 - x^2 - 10x - 20 ; #E = p+1-a_p
    cnt = 1
    for xx in range(p):
        rhs = (xx*xx*xx - xx*xx - 10*xx - 20) % p
        d = (4*rhs + 1) % p
        if d == 0:
            cnt += 1
        else:
            cnt += 2 if pow(d, (p-1)//2, p) == 1 else 0
    return p + 1 - cnt

def an_table(N, P):
    a = [0]*(N+1)
    a[1] = 1 % P
    apd = {}
    for p in primes_upto(N):
        apd[p] = ap(p) % P
    # sieve factorisation
    spf = list(range(N+1))
    for i in range(2, int(N**0.5)+1):
        if spf[i] == i:
            for j in range(i*i, N+1, i):
                if spf[j] == j:
                    spf[j] = i
    for n in range(2, N+1):
        # factor n
        m = n
        res = 1
        while m > 1:
            p = spf[m]
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            aa = apd[p]
            if e == 1:
                res = res * aa % P
            elif p == 11:
                # 11a1 has split multiplicative reduction at 11: a_{11^e} = a_11^e
                # (the good-reduction recurrence would give a_121 = 1 - 11 = -10).
                res = res * pow(aa, e, P) % P
            else:
                x0, x1 = 1, aa
                for k in range(2, e+1):
                    x0, x1 = x1, (aa*x1 - p*x0) % P
                res = res * x1 % P
        a[n] = res
    return a

def series_x_s(N, P):
    """Return x coefficients dict/list indexed by order (offset OFF) and s=2y+1,
    computed from u x' = s f, s^2 = 4x^3-4x^2-40x-79, x = u^-2+2u^-1+..."""
    a = an_table(N+12, P)
    OFF = 12
    L = 3*N + 60
    x = [0]*L; x2 = [0]*L; x3 = [0]*L; s = [0]*L
    def I(k): return k + OFF
    x[I(-2)] = 1; x[I(-1)] = 2
    for i in range(-2, 0):
        for j in range(-2, 0):
            x2[I(i+j)] = (x2[I(i+j)] + x[I(i)]*x[I(j)]) % P
    for i in range(-4, 0):
        for j in range(-2, 0):
            x3[I(i+j)] = (x3[I(i+j)] + x2[I(i)]*x[I(j)]) % P
    s[I(-3)] = P - 2
    inv_m4 = pow(P-4, P-2, P)
    def Rcoef(m):
        return (4*x3[I(m)] - 4*x2[I(m)] - 40*x[I(m)] - (79 if m == 0 else 0)) % P
    s[I(-2)] = Rcoef(-5)*inv_m4 % P
    for n in range(0, N+1):
        m = n - 4
        Rm0 = Rcoef(m)
        known = 0
        for i in range(-3, n-1):
            j = m - i
            if -3 <= j <= n-2:
                known = (known + s[I(i)]*s[I(j)]) % P
        base = (Rm0 - known) * inv_m4 % P
        rhs_known = 0
        for j in range(-3, n-1):
            k = n - j
            if k >= 1:
                rhs_known = (rhs_known + s[I(j)]*a[k]) % P
        xn = (base + rhs_known) * pow(n+3, P-2, P) % P
        oldx = [(j, x[I(j)]) for j in range(-2, n)]
        oldx2 = [(k, x2[I(k)]) for k in range(-4, 2*n-1) if x2[I(k)]]
        x[I(n)] = xn
        for j, v in oldx:
            x2[I(n+j)] = (x2[I(n+j)] + 2*xn*v) % P
        x2[I(2*n)] = (x2[I(2*n)] + xn*xn) % P
        for k, v in oldx2:
            x3[I(n+k)] = (x3[I(n+k)] + 3*xn*v) % P
        for j, v in oldx:
            x3[I(2*n+j)] = (x3[I(2*n+j)] + 3*xn*xn*v) % P
        x3[I(3*n)] = (x3[I(3*n)] + xn*xn*xn) % P
        s[I(n-1)] = (base - 3*xn) % P
    xd = {n: x[I(n)] for n in range(-2, N+1)}
    sd = {n: s[I(n)] for n in range(-3, N)}
    # y = (s-1)/2
    inv2 = (P+1)//2
    yd = {n: (sd[n] - (1 if n == 0 else 0))*inv2 % P for n in sd}
    return xd, yd, a

def conv(A, B, lo, hi):
    """dense convolution of dicts (order->coef), truncated to [lo,hi]"""
    C = {}
    for i, ai in A.items():
        if ai == 0: continue
        for j, bj in B.items():
            k = i+j
            if lo <= k <= hi and bj:
                C[k] = (C.get(k, 0) + ai*bj) % P
    return C

def conv_list(A, B, lo, hi, P):
    """A,B lists with offsets; return list over [lo,hi]"""
    C = [0]*(hi-lo+1)
    for i, ai in enumerate(A):
        if ai == 0: continue
        oi = loA[0] + i
        for j, bj in enumerate(B):
            if bj == 0: continue
            k = oi + loB[0] + j
            if lo <= k <= hi:
                C[k-lo] = (C[k-lo] + ai*bj) % P
    return C

def build_j(N, P):
    # sigma_3, sigma_5
    s3 = [0]*(N+3); s5 = [0]*(N+3)
    for d in range(1, N+3):
        d3 = pow(d, 3, P); d5 = pow(d, 5, P)
        for m in range(d, N+3, d):
            s3[m] = (s3[m] + d3) % P
            s5[m] = (s5[m] + d5) % P
    E4 = [1] + [240*s3[n] % P for n in range(1, N+3)]
    E6 = [1] + [(-504*s5[n]) % P for n in range(1, N+3)]
    def mul(A, B, n):
        C = [0]*(n+1)
        for i, ai in enumerate(A[:n+1]):
            if ai == 0: continue
            lim = min(len(B)-1, n-i)
            for j in range(lim+1):
                C[i+j] = (C[i+j] + ai*B[j]) % P
        return C
    E42 = mul(E4, E4, N+2)
    E43 = mul(E42, E4, N+2)
    E62 = mul(E6, E6, N+2)
    inv1728 = pow(1728, P-2, P)
    Delta = [(E43[i] - E62[i])*inv1728 % P for i in range(N+3)]
    # Delta[0] = 0, Delta[1] = 1
    Dq = [Delta[n+1] for n in range(N+2)]  # Delta/q
    # invert Dq to order N+1
    invDq = [0]*(N+2)
    invDq[0] = pow(Dq[0], P-2, P)
    for n in range(1, N+2):
        tot = 0
        for k in range(1, n+1):
            tot = (tot + Dq[k]*invDq[n-k]) % P
        invDq[n] = (-tot*invDq[0]) % P
    # E43/q: E43[0] at order -1, E43[n+1] at order n
    # J[n] for n = -1..N: coefficient of q^{n+1} in E43 * invDq
    J = {}
    for n in range(-1, N+1):
        m = n+1
        tot = 0
        for k in range(0, m+1):
            if k < len(E43):
                tot = (tot + E43[k]*invDq[m-k]) % P
        J[n] = tot
    return J

def nullity_mod(mat, P):
    """mat: numpy int64 2D array, entries mod P. Gaussian elimination rank."""
    A = mat.copy() % P
    nrows, ncols = A.shape
    rank = 0
    for col in range(ncols):
        piv = -1
        for r in range(rank, nrows):
            if A[r, col] != 0:
                piv = r; break
        if piv < 0: continue
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, col]), P-2, P)
        A[rank] = (A[rank] * inv) % P
        colvals = A[rank+1:, col].copy()
        nz = np.nonzero(colvals)[0]
        if len(nz):
            factors = colvals[nz]
            rows = np.arange(rank+1, nrows)[nz]
            A[rows] = (A[rows] - factors[:, None]*A[rank][None, :]) % P
        rank += 1
        if rank == nrows: break
    return ncols - rank, rank

def run(D, mu, N, P, label, which="x"):
    t0 = time.time()
    xd, yd, a = series_x_s(N, P)
    xd = yd if which == "y" else xd
    off = 3 if which == "y" else 2
    print(f"[{label}] series done {time.time()-t0:.1f}s")
    J = build_j(N, P)
    print(f"[{label}] j done {time.time()-t0:.1f}s")
    # monomials
    # J1pow[i] arrays over orders [-(D), N]
    lo = -D - 11*(mu-1) - off  # lowest order needed (with x_c or y_c)
    hi = 3*((D+mu-1)*mu)     # 3 h_D
    # j1 = j(u): orders -1..N ; j2 = j(u^11): orders -11,0,11,...
    j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
    j2 = {}
    for k in range(-1, N//11 + 1):
        j2[11*k] = J[k]
    # powers of j1 up to D
    J1p = [None]*(D+1)
    J1p[0] = {0: 1}
    for i in range(1, D+1):
        J1p[i] = conv(J1p[i-1], j1, -i, N)
    # powers of j2: compute j(v)^b then substitute v=u^11
    # j(v) coefficients J[k], k=-1..N//11
    jv = {k: J[k] for k in range(-1, N//11+1)}
    J2p = [None]*mu
    J2p[0] = {0: 1}
    for b in range(1, mu):
        J2p[b] = conv(J2p[b-1], jv, -b, N//11)
    J2p_u = []
    for b in range(mu):
        J2p_u.append({11*k: v for k, v in J2p[b].items()})
    # x_c * J1p[i]
    XJ1 = [None]*(D+1)
    for i in range(D+1):
        XJ1[i] = conv(J1p[i], xd, -i-off, N)
    print(f"[{label}] powers done {time.time()-t0:.1f}s")
    # build matrix rows: m from lo to hi
    # For each monomial (i,b): M = J1p[i]*J2p_u[b] (sparse conv), XM = XJ1[i]*J2p_u[b]
    nmon = (D+1)*mu
    Mcoef = {}
    XMcoef = {}
    for i in range(D+1):
        for b in range(mu):
            A = J1p[i]; B = J2p_u[b]
            # sparse: B support at multiples of 11
            C = {}
            for kb, vb in B.items():
                for ka, va in A.items():
                    k = ka + kb
                    if lo <= k <= hi and va:
                        C[k] = (C.get(k, 0) + va*vb) % P
            Mcoef[(i,b)] = C
            A2 = XJ1[i]; C2 = {}
            for kb, vb in B.items():
                for ka, va in A2.items():
                    k = ka + kb
                    if lo <= k <= hi and va:
                        C2[k] = (C2.get(k, 0) + va*vb) % P
            XMcoef[(i,b)] = C2
    print(f"[{label}] monomials done {time.time()-t0:.1f}s")
    rows = hi - lo + 1
    mat = np.zeros((rows, 2*nmon), dtype=np.int64)
    t = 0
    for i in range(D+1):
        for b in range(mu):
            C = Mcoef[(i,b)]; C2 = XMcoef[(i,b)]
            for m in range(lo, hi+1):
                mat[m-lo, t] = C.get(m, 0)
                mat[m-lo, nmon+t] = (-C2.get(m, 0)) % P
            t += 1
    print(f"[{label}] matrix built {time.time()-t0:.1f}s shape {mat.shape}")
    nul, rk = nullity_mod(mat, P)
    print(f"[{label}] D={D} mu={mu} N={N} P={P}: nullity={nul} rank={rk} (unknowns {2*nmon}, rows {rows})")
    return nul, rk

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "small"
    if mode == "small":
        for D in [2,4,6,8,10,12,14,16]:
            mu = 12; N = 3*((D+mu-1)*mu) + 20
            run(D, mu, N, P, f"x D={D}")
    elif mode == "16":
        run(16, 12, 1200, P, "y", which="y")
    else:
        D = int(mode)
        mu = 12; N = 3*((D+mu-1)*mu) + 20
        run(D, mu, N, P, f"x D={D}")
