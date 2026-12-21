from fractions import Fraction as Fr
import sympy as sp

def ap(p):
    cnt = 1
    for xx in range(p):
        rhs = (xx**3 - xx**2 - 10*xx - 20) % p
        d = (4*rhs + 1) % p
        if d == 0:
            cnt += 1
        else:
            cnt += 2 if pow(d, (p-1)//2, p) == 1 else 0
    return p + 1 - cnt

def an(n):
    if n == 1: return 1
    fac = sp.factorint(n)
    res = 1
    for p, e in fac.items():
        a = ap(p)
        if e == 1:
            res *= a
        else:
            x0, x1 = 1, a
            for k in range(2, e+1):
                x0, x1 = x1, a*x1 - p*x0
            res *= x1
    return res

N = 30
a = {n: an(n) for n in range(1, N+10)}

# arrays as dicts for simplicity, but maintain full convolutions incrementally
x = {-2: Fr(1), -1: Fr(2)}
x2 = {}
x3 = {}
s = {-3: Fr(-2)}

def update_powers(n, xn):
    # x currently has coefficients < n; add xn u^n and update x2, x3 up to order N+6
    # x2_new = x2_old + 2*xn*u^n*x_old + xn^2 u^{2n}
    old = {k:v for k,v in x.items() if k < n}
    for k, v in old.items():
        x2[n+k] = x2.get(n+k, Fr(0)) + 2*xn*v
    x2[2*n] = x2.get(2*n, Fr(0)) + xn*xn
    # x3_new = x3_old + 3*xn*u^n*x2_old + 3*xn^2 u^{2n} x_old + xn^3 u^{3n}
    # careful: x2_old before adding the new terms? use old x2 snapshot
    x2old = {k:v for k,v in x2.items() if k < n + (-2)}  # hmm
    # easier: recompute delta x3 using old x and old x2
    # We'll pass old x2 via closure; but x2 already updated. Let's compute delta before updating x2.
    pass

# Simpler: implement with explicit loops using old snapshots.
def solve(N):
    x = {-2: Fr(1), -1: Fr(2)}
    x2 = {-4: Fr(1)}  # x^2 with x = u^-2 + 2u^-1: u^-4 + 4u^-3 + 4u^-2
    # recompute x2 exactly
    x2 = {}
    for i, vi in x.items():
        for j, vj in x.items():
            x2[i+j] = x2.get(i+j, Fr(0)) + vi*vj
    x3 = {}
    for i, vi in x2.items():
        for j, vj in x.items():
            x3[i+j] = x3.get(i+j, Fr(0)) + vi*vj
    s = {-3: Fr(-2)}
    # s_{-2} from R_{-5}
    def Rcoef(m):
        return 4*x3.get(m,0) - 4*x2.get(m,0) - 40*x.get(m,0) - (79 if m==0 else 0)
    # known sum for s^2 at order m excluding s_m (m>= -2)
    def s_sq_known(m, upto):
        tot = Fr(0)
        for i in range(-3, upto+1):
            j = m - i
            if -3 <= j <= upto:
                tot += s.get(i,0)*s.get(j,0)
        return tot
    s[-2] = (Rcoef(-5) - 0) / (2*s[-3])
    for n in range(0, N+1):
        # R at order n-4 with x_n absent (current x has < n)
        m = n-4
        Rm0 = Rcoef(m)
        # known pairs i+j=m with i,j <= n-2
        known = s_sq_known(m, n-2)
        base = (Rm0 - known) / (2*s[-3])
        rhs_known = Fr(0)
        for j in range(-3, n-1):
            k = n - j
            if k >= 1:
                rhs_known += s.get(j,0)*a.get(k,0)
        xn = (base + rhs_known) / (n + 3)
        # add xn
        x[n] = xn
        # update x2, x3 with new x
        for k, v in list(x.items()):
            if k == n: continue
            x2[n+k] = x2.get(n+k, Fr(0)) + 2*xn*v
        x2[2*n] = x2.get(2*n, Fr(0)) + xn*xn
        # x3 update: 3*xn*u^n*x2_old + 3*xn^2 u^{2n}*x_old + xn^3 u^{3n}
        # x2_old = x2 minus terms just added involving xn
        # easier: recompute x3 contributions from scratch for the new terms using old x and old x2 snapshots
        # We'll rebuild x3 incrementally: delta = 3*xn*u^n*x2_old + 3*xn^2 u^{2n}*x_old + xn^3 u^{3n}
        # but x2_old is not stored. Let's instead recompute x3 entirely each n (O(N^3) but N=30 fine).
        x3 = {}
        for i, vi in x2.items():
            for j, vj in x.items():
                x3[i+j] = x3.get(i+j, Fr(0)) + vi*vj
        s[n-1] = base - 3*xn
    return x, s

x, s = solve(N)
print("x:", [str(x[n]) for n in range(0, 21)])
print("denoms:", set(str(Fr(x[n]).denominator) for n in range(0, 21)))
print("s:", [str(s[n]) for n in range(-3, 18)])
