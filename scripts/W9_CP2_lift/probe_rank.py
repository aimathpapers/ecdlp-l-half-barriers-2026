import cp2_bounded as cb
import numpy as np, time
P = cb.P
D, mu, N = 16, 12, 1120
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
lo = -D - 11*(mu-1) - 2
hi = 3*((D+mu-1)*mu)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
jv = {k: J[k] for k in range(-1, N//11+1)}
J1p = [None]*(D+1); J1p[0] = {0:1}
for i in range(1, D+1):
    J1p[i] = cb.conv(J1p[i-1], j1, -i, N)
J2p = [None]*mu; J2p[0] = {0:1}
for b in range(1, mu):
    J2p[b] = cb.conv(J2p[b-1], jv, -b, N//11)
J2p_u = [{11*k: v for k,v in J2p[b].items()} for b in range(mu)]
XJ1 = [cb.conv(J1p[i], xd, -i-2, N) for i in range(D+1)]
nmon = (D+1)*mu
Mcoef = {}; XMcoef = {}
for i in range(D+1):
    for b in range(mu):
        B = J2p_u[b]
        C = {}
        for kb, vb in B.items():
            for ka, va in J1p[i].items():
                k = ka+kb
                if lo <= k <= hi and va:
                    C[k] = (C.get(k,0)+va*vb) % P
        Mcoef[(i,b)] = C
        C2 = {}
        for kb, vb in B.items():
            for ka, va in XJ1[i].items():
                k = ka+kb
                if lo <= k <= hi and va:
                    C2[k] = (C2.get(k,0)+va*vb) % P
        XMcoef[(i,b)] = C2
rows = hi-lo+1
mat = np.zeros((rows, 2*nmon), dtype=np.int64)
t = 0
for i in range(D+1):
    for b in range(mu):
        C = Mcoef[(i,b)]; C2 = XMcoef[(i,b)]
        for m in range(lo, hi+1):
            mat[m-lo, t] = C.get(m, 0)
            mat[m-lo, nmon+t] = (-C2.get(m, 0)) % P
        t += 1
# ranks of leading row blocks
for end in [0, 50, 100, 200, 300, 400, 500, 600, 700, 800, 900, 972]:
    sub = mat[:end-lo+1, :]
    # rank via simple elimination on columns? use nullity_mod (returns nullity, rank)
    nul, rk = cb.nullity_mod(sub, P)
    print("rows up to order", end, "shape", sub.shape, "rank", rk, "nullity", nul)
