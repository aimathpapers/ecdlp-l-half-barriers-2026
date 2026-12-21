import cp2_bounded as cb
import numpy as np, time
P = cb.P
N = 900
t0=time.time()
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
print("series", time.time()-t0)
def rel_deg(D):
    maxord = 13*(D+1) + 24 + D + 10
    if maxord > N: maxord = N
    xp = [None]*13; xp[0] = {0:1}
    for i in range(1,13):
        xp[i] = cb.conv(xp[i-1], xd, -2*i, N)
    jp = [None]*(D+1); jp[0] = {0:1}
    for k in range(1,D+1):
        jp[k] = cb.conv(jp[k-1], j1, -k, N)
    cols = [(i,k) for i in range(13) for k in range(D+1)]
    lo = -24 - D
    rows = list(range(lo, maxord+1))
    mat = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ci,(i,k) in enumerate(cols):
        ser = cb.conv(xp[i], jp[k], lo, maxord)
        for r,m in enumerate(rows):
            mat[r, ci] = ser.get(m,0)
    nul, rk = cb.nullity_mod(mat, P)
    return nul, rk, len(cols), maxord
for D in [20, 25, 30]:
    print("D", D, rel_deg(D), "time", time.time()-t0)
