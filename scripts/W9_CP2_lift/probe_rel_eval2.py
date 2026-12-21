import numpy as np, cmath, math, random
from fractions import Fraction as Fr
import sympy as sp

# exact series functions (Fractions)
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

def x_series_frac(N):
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
    return x

def j_series_exact(N):
    s3 = [0]*(N+3); s5 = [0]*(N+3)
    for d in range(1, N+3):
        for m in range(d, N+3, d):
            s3[m] += d**3; s5[m] += d**5
    E4 = [1] + [240*s3[n] for n in range(1, N+3)]
    E6 = [1] + [-504*s5[n] for n in range(1, N+3)]
    def mul(A,B,n):
        C=[0]*(n+1)
        for i,ai in enumerate(A[:n+1]):
            if ai:
                for j in range(min(len(B)-1,n-i)+1):
                    C[i+j] += ai*B[j]
        return C
    E42=mul(E4,E4,N+2); E43=mul(E42,E4,N+2); E62=mul(E6,E6,N+2)
    Delta=[(E43[i]-E62[i])//1728 for i in range(N+3)]
    Dq=[Delta[n+1] for n in range(N+2)]
    invDq=[0]*(N+2); invDq[0]=1
    for n in range(1,N+2):
        invDq[n]=-sum(Dq[k]*invDq[n-k] for k in range(1,n+1))
    J={}
    for n in range(-1,N+1):
        m=n+1
        J[n]=sum(E43[k]*invDq[m-k] for k in range(0,m+1))
    return J

N = 500
print("building x...")
xf = x_series_frac(N)
print("building j...")
J = j_series_exact(N)

def ev(ser, q):
    return sum(mp_float(c) * (q**n) for n, c in ser.items() if n <= N)
def mp_float(c):
    return c.numerator / c.denominator

random.seed(5)
M = 700
Z = []
for _ in range(M):
    # |q| between 0.35 and 0.6 -> y in [0.081, 0.167]
    y = 0.20 + 0.10*random.random()
    x = random.random()
    z = complex(x, y)
    q = cmath.exp(2j*math.pi*z)
    j1 = ev(J, q)
    xc = ev(xf, q)
    Z.append(((q*j1)/100.0, ((q**2)*xc)/2.0))

def rank_test(D, i_max=12):
    cols = [(i,k) for i in range(i_max+1) for k in range(D+1)]
    mat = np.zeros((M, len(cols)), dtype=np.complex128)
    for r,(J1,X) in enumerate(Z):
        Jp = [1.0]*(D+1)
        for k in range(1,D+1): Jp[k] = Jp[k-1]*J1
        Xp = [1.0]*(i_max+1)
        for i in range(1,i_max+1): Xp[i] = Xp[i-1]*X
        for ci,(i,k) in enumerate(cols):
            mat[r,ci] = Jp[k]*Xp[i]
    norms = np.max(np.abs(mat), axis=0)
    mat = mat / norms[None,:]
    s = np.linalg.svd(mat, compute_uv=False)
    return s, len(cols)

for D in [10, 20, 30, 40]:
    s, ncol = rank_test(D)
    print("D",D,"cols",ncol,"smax",s[0],"rank@1e-8",int(np.sum(s>s[0]*1e-8)),"rank@1e-10",int(np.sum(s>s[0]*1e-10)),"smallest",s[-3:])
