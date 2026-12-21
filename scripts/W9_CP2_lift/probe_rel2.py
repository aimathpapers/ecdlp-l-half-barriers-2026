import cp2_bounded as cb
import numpy as np
P = cb.P
N = 300
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}

def find_rel(maxdeg=6, maxord=120):
    # unknowns A_0..A_a, B_0..B_b, C_0..C_c with a=b=c=maxdeg
    d = maxdeg
    cols = []
    for k in range(d+1):
        cols.append(('A', k)); cols.append(('B', k)); cols.append(('C', k))
    # series x^k, y*x^k
    xp = [None]*(d+1); xp[0] = {0:1}
    for k in range(1, d+1):
        xp[k] = cb.conv(xp[k-1], xd, -2*k, N)
    yxp = [None]*(d+1)
    for k in range(d+1):
        yxp[k] = cb.conv(xp[k], yd, -3-2*k, N)
    jxp = [None]*(d+1)
    for k in range(d+1):
        jxp[k] = cb.conv(xp[k], j1, -1-2*k, N)
    lo = -3-2*d
    rows = list(range(lo, maxord+1))
    mat = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ci,(typ,k) in enumerate(cols):
        if typ == 'A': ser = xp[k]
        elif typ == 'B': ser = yxp[k]
        else: ser = jxp[k]
        for r,m in enumerate(rows):
            mat[r, ci] = ser.get(m, 0)
    nul, rk = cb.nullity_mod(mat, P)
    return nul, rk, len(cols)

for d in [1,2,3,4,5,6,7,8]:
    print("deg", d, find_rel(d, 120))
