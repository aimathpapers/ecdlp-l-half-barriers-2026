import cp2_bounded as cb
import numpy as np, time
P = cb.P
D, B, N = 10, 40, 600
t0=time.time()
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
j2 = {11*k: J[k] for k in range(-1, N//11+1)}
J1p = [None]*(D+1); J1p[0] = {0:1}
for i in range(1, D+1):
    J1p[i] = cb.conv(J1p[i-1], j1, -i, N)
J2p = [None]*(B+1); J2p[0] = {0:1}
for b in range(1, B+1):
    J2p[b] = cb.conv(J2p[b-1], j2, -11*b, N)
lo = -(D + 11*B + 2)
hi = 500
cols = [(i,b) for i in range(D+1) for b in range(B+1)]
nmon = len(cols)
print("nmon", nmon, "lo", lo, "hi", hi, "series", time.time()-t0)
# precompute X*J1p
XJ1 = [cb.conv(J1p[i], xd, -i-2, N) for i in range(D+1)]
# build matrix
rows = hi-lo+1
mat = np.zeros((rows, 2*nmon), dtype=np.int64)
for t,(i,b) in enumerate(cols):
    # M = J1p[i]*J2p[b]; J2p[b] support every 11
    C = {}
    for kb, vb in J2p[b].items():
        for ka, va in J1p[i].items():
            k = ka+kb
            if lo <= k <= hi and va:
                C[k] = (C.get(k,0)+va*vb) % P
    C2 = {}
    for kb, vb in J2p[b].items():
        for ka, va in XJ1[i].items():
            k = ka+kb
            if lo <= k <= hi and va:
                C2[k] = (C2.get(k,0)+va*vb) % P
    for m in range(lo, hi+1):
        mat[m-lo, t] = C.get(m,0)
        mat[m-lo, nmon+t] = (-C2.get(m,0)) % P
print("built", time.time()-t0, mat.shape)
nul, rk = cb.nullity_mod(mat, P)
print("nullity", nul, "rank", rk)
