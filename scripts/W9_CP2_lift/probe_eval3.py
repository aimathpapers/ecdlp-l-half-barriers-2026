import numpy as np, cmath, math, random
from exact_series import x_series_exact
from probe_eval2 import j_series_exact, eval_series, N

x, y, ni, niy = x_series_exact(N)
J = j_series_exact(N)
random.seed(2)
D, mu = 16, 12
nmon = (D+1)*mu
M = 520
Z = []
for _ in range(M):
    yy = 0.45 + 0.6*random.random()
    xx = random.random()
    z = complex(xx, yy)
    q = cmath.exp(2j*math.pi*z)
    j1 = eval_series(J, q, N)
    j2 = eval_series(J, q**11, N)
    xc = eval_series(x, q, N)
    Z.append((q*j1, (q**11)*j2, (q**2)*xc))
mat = np.zeros((M, 2*nmon), dtype=np.complex128)
for r,(J1,J2,X) in enumerate(Z):
    t=0
    for i in range(D+1):
        for b in range(mu):
            val = (J1**i)*(J2**b)
            mat[r,t] = val
            mat[r, nmon+t] = X*val
            t+=1
# normalize columns
norms = np.linalg.norm(mat, axis=0)
mat = mat / norms[None, :]
s = np.linalg.svd(mat, compute_uv=False)
print("smax", s[0], "smin", s[-1])
for tol in [1e-6, 1e-8, 1e-10, 1e-12]:
    print("tol", tol, "rank", np.sum(s > s[0]*tol))
print("smallest 40:", s[-40:])
