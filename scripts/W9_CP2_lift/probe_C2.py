import cp2_bounded as cb
import numpy as np
P = cb.P
N = 200
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
j2 = {11*k: J[k] for k in range(-1, N//11+1)}

def test_C(f, x0, degC, degA, degB, maxord=100):
    Cx = {0:1}
    for _ in range(degC):
        Cx = cb.conv(Cx, {0: (-x0) % P, 1: 1}, -2*degC, N)
    lhs = cb.conv(f, Cx, -1-2*degC if f is J else -11-2*degC, N)
    xp = [None]*(max(degA,degB)+1); xp[0] = {0:1}
    for k in range(1, max(degA,degB)+1):
        xp[k] = cb.conv(xp[k-1], xd, -2*k, N)
    yxp = [cb.conv(xp[k], yd, -3-2*k, N) for k in range(degB+1)]
    cols = [('A',k) for k in range(degA+1)] + [('B',k) for k in range(degB+1)]
    lo = min(-1-2*degC, -11-2*degC, -2*degA, -3-2*degB)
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

j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
for x0 in [5, 16]:
    print("j2 x0",x0,"degC1:", test_C(j2, x0, 1, 6, 5, 100))
    print("j1 x0",x0,"degC11:", test_C(j1, x0, 11, 11, 10, 100))
    print("j1 x0",x0,"degC1:", test_C(j1, x0, 1, 6, 5, 100))
