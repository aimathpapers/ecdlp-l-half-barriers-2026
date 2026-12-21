import cp2_bounded as cb
import numpy as np
P = cb.P
N = 200
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}

def find_rel_f(f, maxdeg=6, maxord=120):
    d = maxdeg
    cols = []
    for k in range(d+1):
        cols.append(('A', k)); cols.append(('B', k)); cols.append(('C', k))
    xp = [None]*(d+1); xp[0] = {0:1}
    for k in range(1, d+1):
        xp[k] = cb.conv(xp[k-1], xd, -2*k, N)
    yxp = [cb.conv(xp[k], yd, -3-2*k, N) for k in range(d+1)]
    fxp = [cb.conv(xp[k], f, -3-2*k if f is yd else -1-2*k, N) for k in range(d+1)]
    lo = -3-2*d
    rows = list(range(lo, maxord+1))
    mat = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ci,(typ,k) in enumerate(cols):
        ser = xp[k] if typ=='A' else (yxp[k] if typ=='B' else fxp[k])
        for r,m in enumerate(rows):
            mat[r, ci] = ser.get(m,0)
    nul, rk = cb.nullity_mod(mat, P)
    return nul, rk, len(cols)

print("f=y:", find_rel_f(yd, 2, 80))
print("f=j1:", find_rel_f(j1, 2, 80))
print("f=1:", find_rel_f({0:1}, 2, 80))
