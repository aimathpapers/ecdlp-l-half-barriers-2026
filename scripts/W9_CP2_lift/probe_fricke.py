from fractions import Fraction as Fr
import sympy as sp, mpmath as mp, cmath, math

def ap(p):
    cnt = 1
    for xx in range(p):
        rhs = (xx**3 - xx**2 - 10*xx - 20) % p
        d = (4*rhs + 1) % p
        if d == 0: cnt += 1
        else: cnt += 2 if pow(d, (p-1)//2, p) == 1 else 0
    return p + 1 - cnt

def an(n):
    if n == 1: return 1
    res = 1
    for p, e in sp.factorint(n).items():
        aa = ap(p)
        if e == 1: res *= aa
        else:
            x0, x1 = 1, aa
            for k in range(2, e+1):
                x0, x1 = x1, aa*x1 - p*x0
            res *= x1
    return res

def series_frac(N):
    a = {n: an(n) for n in range(1, N+12)}
    x = {-2: Fr(1), -1: Fr(2)}
    x2 = {}
    for i, vi in x.items():
        for j, vj in x.items():
            x2[i+j] = x2.get(i+j, Fr(0)) + vi*vj
    x3 = {}
    for i, vi in x2.items():
        for j, vj in x.items():
            x3[i+j] = x3.get(i+j, Fr(0)) + vi*vj
    s = {-3: Fr(-2)}
    def Rcoef(m):
        return 4*x3.get(m,0) - 4*x2.get(m,0) - 40*x.get(m,0) - (79 if m == 0 else 0)
    s[-2] = Rcoef(-5) / (2*s[-3])
    for n in range(0, N+1):
        m = n-4
        Rm0 = Rcoef(m)
        known = Fr(0)
        for i in range(-3, n-1):
            j = m - i
            if -3 <= j <= n-2:
                known += s.get(i,0)*s.get(j,0)
        base = (Rm0 - known) / (2*s[-3])
        rhs_known = Fr(0)
        for j in range(-3, n-1):
            k = n - j
            if k >= 1:
                rhs_known += s.get(j,0)*a.get(k,0)
        xn = (base + rhs_known) / (n + 3)
        oldx = [(j, x[j]) for j in range(-2, n)]
        oldx2 = [(k, x2[k]) for k in range(-4, 2*n-1) if k in x2 and x2[k] != 0]
        x[n] = xn
        for j, v in oldx:
            x2[n+j] = x2.get(n+j, Fr(0)) + 2*xn*v
        x2[2*n] = x2.get(2*n, Fr(0)) + xn*xn
        for k, v in oldx2:
            x3[n+k] = x3.get(n+k, Fr(0)) + 3*xn*v
        for j, v in oldx:
            x3[2*n+j] = x3.get(2*n+j, Fr(0)) + 3*xn*xn*v
        x3[3*n] = x3.get(3*n, Fr(0)) + xn*xn*xn
        s[n-1] = base - 3*xn
    yd = {}
    for n in range(-3, N):
        val = s.get(n, Fr(0))
        if n == 0: val -= 1
        yd[n] = val/2
    return x, yd

N = 300
x, y = series_frac(N)
mp.mp.dps = 60

def ev(ser, q):
    tot = mp.mpf(0)
    qn = {}
    for n, c in ser.items():
        if n < -6: continue
        tot += mp.mpf(c.numerator)/mp.mpf(c.denominator) * mp.power(q, n)
    return tot

# group law on E: y^2+y = x^3-x^2-10x-20 over mpmath complex
def add(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if abs(x1-x2) < mp.mpf('1e-40'):
        if abs(y1+y2+1) < mp.mpf('1e-40'):
            return None
        lam = (3*x1*x1 - 2*x1 - 10) / (2*y1 + 1)
    else:
        lam = (y2-y1)/(x2-x1)
    x3 = lam*lam + 1 - x1 - x2
    nu = y1 - lam*x1
    y3 = -lam*x3 - nu - 1
    return (x3, y3)

def neg(P):
    if P is None: return None
    return (P[0], -P[1]-1)

tors5 = [(mp.mpf(5),mp.mpf(5)), (mp.mpf(5),mp.mpf(-6)), (mp.mpf(16),mp.mpf(60)), (mp.mpf(16),mp.mpf(-61))]

for zz in [complex(0.31, 0.83), complex(0.07, 0.61), complex(0.5, 0.77)]:
    z = mp.mpc(zz.real, zz.imag)
    z2 = -1/(11*z)
    q = mp.e**(2j*mp.pi*z)
    q2 = mp.e**(2j*mp.pi*z2)
    P = (ev(x,q), ev(y,q))
    Q = (ev(x,q2), ev(y,q2))
    # check P, Q on curve
    onP = abs(P[1]**2 + P[1] - (P[0]**3 - P[0]**2 - 10*P[0] - 20))
    onQ = abs(Q[1]**2 + Q[1] - (Q[0]**3 - Q[0]**2 - 10*Q[0] - 20))
    found = []
    for eps in [1,-1]:
        base = P if eps==1 else neg(P)
        for T in [None] + tors5:
            R = add(base, T) if T is not None else base
            if R is None: continue
            if abs(R[0]-Q[0]) < mp.mpf('1e-20') and abs(R[1]-Q[1]) < mp.mpf('1e-20'):
                found.append((eps, T))
    print("z", zz, "onP", mp.nstr(onP,5), "onQ", mp.nstr(onQ,5), "matches", found[:3], "x(Q)-x(P) sign", mp.nstr(Q[0]-P[0],8))
