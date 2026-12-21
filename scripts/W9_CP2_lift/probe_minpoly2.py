import cp2_bounded as cb
import numpy as np
P = cb.P
N = 500
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}

def rel_with_B(D, d, maxord=300):
    xp = [None]*(d+1); xp[0] = {0:1}
    for k in range(1, d+1):
        xp[k] = cb.conv(xp[k-1], xd, -2*k, N)
    yxp = [cb.conv(xp[k], yd, -3-2*k, N) for k in range(d+1)]
    jp = [None]*(D+1); jp[0] = {0:1}
    for i in range(1, D+1):
        jp[i] = cb.conv(jp[i-1], j1, -i, N)
    cols = []
    for i in range(D+1):
        for k in range(d+1):
            cols.append((i,k,'a')); cols.append((i,k,'b'))
    for k in range(d+1):
        cols.append((-1,k,'a')); cols.append((-1,k,'b'))  # B
    lo = -2*d - 3 - D
    rows = list(range(lo, maxord+1))
    mat = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ci,(i,k,typ) in enumerate(cols):
        base = xp[k] if typ=='a' else yxp[k]
        if i == -1:
            ser = base
        else:
            ser = cb.conv(base, jp[i], lo, maxord)
        for r,m in enumerate(rows):
            mat[r, ci] = ser.get(m,0)
    nul, rk = cb.nullity_mod(mat, P)
    return nul, rk, len(cols)
for D in [1,2,3,4,5,6]:
    print("D",D, rel_with_B(D, 12, 250))
