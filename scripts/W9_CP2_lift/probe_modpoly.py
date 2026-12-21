import cp2_bounded as cb
import numpy as np
P = cb.P
N = 200
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
j2 = {}
for k in range(-1, N//11+1):
    j2[11*k] = J[k]

def rel_j1j2(deg=12, maxord=150):
    j1p = [None]*(deg+1); j1p[0] = {0:1}
    for a in range(1, deg+1):
        j1p[a] = cb.conv(j1p[a-1], j1, -a, N)
    j2p = [None]*(deg+1); j2p[0] = {0:1}
    for b in range(1, deg+1):
        j2p[b] = cb.conv(j2p[b-1], j2, -11*b, N)
    cols = [(a,b) for a in range(deg+1) for b in range(deg+1)]
    lo = -(deg + 11*deg)
    rows = list(range(lo, maxord+1))
    mat = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ci,(a,b) in enumerate(cols):
        ser = cb.conv(j1p[a], j2p[b], lo, maxord)
        for r,m in enumerate(rows):
            mat[r, ci] = ser.get(m,0)
    nul, rk = cb.nullity_mod(mat, P)
    return nul, rk, len(cols)
print(rel_j1j2(12, 150))
