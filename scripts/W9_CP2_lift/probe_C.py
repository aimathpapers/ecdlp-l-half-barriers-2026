import cp2_bounded as cb
import numpy as np
P = cb.P
N = 200
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}

def test_C(x0, degC=11, degA=11, degB=10, maxord=120):
    # C(x) = (x - x0)^degC
    Cx = {0:1}
    for _ in range(degC):
        Cx = cb.conv(Cx, {0: -x0 % P, 1: 1}, -2*degC, N)
    lhs = cb.conv(j1, Cx, -1-2*degC, N)
    xp = [None]*(max(degA,degB)+1); xp[0] = {0:1}
    for k in range(1, max(degA,degB)+1):
        xp[k] = cb.conv(xp[k-1], xd, -2*k, N)
    yxp = [cb.conv(xp[k], yd, -3-2*k, N) for k in range(degB+1)]
    cols = [('A',k) for k in range(degA+1)] + [('B',k) for k in range(degB+1)]
    lo = -1-2*degC
    rows = list(range(lo, maxord+1))
    mat = np.zeros((len(rows), len(cols)+1), dtype=np.int64)
    for ci,(typ,k) in enumerate(cols):
        ser = xp[k] if typ=='A' else yxp[k]
        for r,m in enumerate(rows):
            mat[r, ci] = ser.get(m,0)
    for r,m in enumerate(rows):
        mat[r, -1] = (-lhs.get(m,0)) % P
    nul, rk = cb.nullity_mod(mat, P)
    return nul, rk, len(cols)+1

for x0 in [5, 16]:
    for dC in [11, 12]:
        print("x0", x0, "dC", dC, test_C(x0, dC, 11, 10, 120))
