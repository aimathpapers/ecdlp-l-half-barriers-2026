from fractions import Fraction as Fr
import sympy as sp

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

def x_series_exact(N):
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
        # add
        oldx = [(j, x[j]) for j in range(-2, n)]
        oldx2 = [(k, x2[k]) for k in range(-4, 2*n) if k in x2 and x2[k] != 0]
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
    # check integrality
    nonint = [n for n in x if x[n].denominator != 1]
    yd = {}
    for n in range(-3, N):
        val = s.get(n, Fr(0))
        if n == 0: val -= 1
        yd[n] = val/2
    nonint_y = [n for n in yd if yd[n].denominator != 1]
    return {n:int(x[n]) for n in x}, {n:int(yd[n]) for n in yd if yd[n].denominator==1}, nonint, nonint_y

if __name__ == "__main__":
    N = 120
    x, y, ni, niy = x_series_exact(N)
    print("nonint x:", ni[:10], len(ni))
    print("nonint y:", niy[:10], len(niy))
    print("x0..10:", [x[n] for n in range(0,11)])
    print("y0..10:", [y.get(n,None) for n in range(0,11)])
