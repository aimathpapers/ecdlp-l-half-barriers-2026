import numpy as np, cmath, math, random
from exact_series import x_series_exact
from probe_eval2 import j_series_exact

N = 110
x, y, ni, niy = x_series_exact(N)
J = j_series_exact(N)

def ev(ser, q):
    return sum(c * (q**n) for n, c in ser.items() if n <= N)

random.seed(3)
M = 900
Z = []
for _ in range(M):
    yy = 0.65 + 0.5*random.random()
    xx = random.random()
    z = complex(xx, yy)
    q = cmath.exp(2j*math.pi*z)
    j1 = ev(J, q)
    xc = ev(x, q)
    Z.append((q*j1, (q**2)*xc))

def rank_test(D, i_max=12):
    cols = [(i,k) for i in range(i_max+1) for k in range(D+1)]
    mat = np.zeros((M, len(cols)), dtype=np.complex128)
    for r,(J1,X) in enumerate(Z):
        # precompute powers
        Jp = [1.0]*(D+1)
        for k in range(1,D+1): Jp[k] = Jp[k-1]*J1
        Xp = [1.0]*(i_max+1)
        for i in range(1,i_max+1): Xp[i] = Xp[i-1]*X
        for ci,(i,k) in enumerate(cols):
            mat[r,ci] = Jp[k]*Xp[i]
    norms = np.linalg.norm(mat, axis=0)
    mat = mat / norms[None,:]
    s = np.linalg.svd(mat, compute_uv=False)
    return s, len(cols)

for D in [10, 20, 30, 40, 60]:
    s, ncol = rank_test(D)
    print("D",D,"cols",ncol,"smax",s[0],"rank@1e-8",int(np.sum(s>s[0]*1e-8)),"smallest",s[-3:])
