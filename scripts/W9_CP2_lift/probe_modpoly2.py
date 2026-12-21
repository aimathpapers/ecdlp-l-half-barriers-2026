import cp2_bounded as cb
import numpy as np
P = cb.P
N = 120
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
for NN, deg in [(2,3),(3,4),(5,6)]:
    j2 = {}
    for k in range(-1, N//NN+1):
        j2[NN*k] = J[k]
    j1p = [None]*(deg+1); j1p[0] = {0:1}
    for a in range(1, deg+1):
        j1p[a] = cb.conv(j1p[a-1], j1, -a, N)
    j2p = [None]*(deg+1); j2p[0] = {0:1}
    for b in range(1, deg+1):
        j2p[b] = cb.conv(j2p[b-1], j2, -NN*b, N)
    cols = [(a,b) for a in range(deg+1) for b in range(deg+1)]
    lo = -(deg + NN*deg)
    maxord = 100
    rows = list(range(lo, maxord+1))
    mat = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ci,(a,b) in enumerate(cols):
        ser = cb.conv(j1p[a], j2p[b], lo, maxord)
        for r,m in enumerate(rows):
            mat[r, ci] = ser.get(m,0)
    nul, rk = cb.nullity_mod(mat, P)
    print("N=",NN,"deg",deg,"shape",mat.shape,"nullity",nul,"rank",rk,"cols",len(cols))
