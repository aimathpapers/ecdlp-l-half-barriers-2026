import cp2_bounded as cb
import numpy as np, time

P = cb.P
D, mu, N = 2, 12, 200
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
# test f = j1
f = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
# We'll write a simplified build using the same logic as run but f arbitrary
def run_f(f, D, mu, N, P, label):
    lo = -D - 11*(mu-1) - 2
    hi = 3*((D+mu-1)*mu)
    j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
    jv = {k: J[k] for k in range(-1, N//11+1)}
    j2 = {}
    for k in range(-1, N//11 + 1):
        j2[11*k] = J[k]
    J1p = [None]*(D+1); J1p[0] = {0:1}
    for i in range(1, D+1):
        J1p[i] = cb.conv(J1p[i-1], j1, -i, N)
    J2p = [None]*mu; J2p[0] = {0:1}
    for b in range(1, mu):
        J2p[b] = cb.conv(J2p[b-1], jv, -b, N//11)
    J2p_u = [{11*k: v for k,v in J2p[b].items()} for b in range(mu)]
    XJ1 = [cb.conv(J1p[i], f, -i-2, N) for i in range(D+1)]
    nmon = (D+1)*mu
    rows = hi-lo+1
    mat = np.zeros((rows, 2*nmon), dtype=np.int64)
    t = 0
    for i in range(D+1):
        for b in range(mu):
            B = J2p_u[b]
            C = {}
            for kb, vb in B.items():
                for ka, va in J1p[i].items():
                    k = ka+kb
                    if lo <= k <= hi and va:
                        C[k] = (C.get(k,0)+va*vb) % P
            C2 = {}
            for kb, vb in B.items():
                for ka, va in XJ1[i].items():
                    k = ka+kb
                    if lo <= k <= hi and va:
                        C2[k] = (C2.get(k,0)+va*vb) % P
            for m in range(lo, hi+1):
                mat[m-lo, t] = C.get(m,0)
                mat[m-lo, nmon+t] = (-C2.get(m,0)) % P
            t += 1
    nul, rk = cb.nullity_mod(mat, P)
    print(label, "shape", mat.shape, "nullity", nul, "rank", rk)

run_f(f, D, mu, N, P, "f=j1 D=2")
run_f({n: J[n] for n in range(-11, N+1, 11) if n in J}, D, mu, N, P, "f=j2 D=2")
run_f(xd, D, mu, N, P, "f=xc D=2")
run_f(xd, 4, mu, 300, P, "f=xc D=4")
