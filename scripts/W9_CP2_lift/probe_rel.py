import cp2_bounded as cb
import numpy as np
P = cb.P
N = 400
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}

# test relation sum_{i=0}^{12} A_i(j1) x^i = 0, deg A_i <= d
def test_rel(d, maxord=250):
    # unknowns: (i,k) i=0..12, k=0..d
    cols = [(i,k) for i in range(13) for k in range(d+1)]
    # build series for x^i * j1^k
    # powers of x (Laurent)
    xp = [None]*13
    xp[0] = {0:1}
    for i in range(1, 13):
        xp[i] = cb.conv(xp[i-1], xd, -2*i, N)
    jp = [None]*(d+1)
    jp[0] = {0:1}
    for k in range(1, d+1):
        jp[k] = cb.conv(jp[k-1], j1, -k, N)
    # orders from min to maxord
    lo = -2*12 - d
    rows = list(range(lo, maxord+1))
    mat = np.zeros((len(rows), len(cols)), dtype=np.int64)
    for ci,(i,k) in enumerate(cols):
        ser = cb.conv(xp[i], jp[k], lo, maxord)
        for r,m in enumerate(rows):
            mat[r, ci] = ser.get(m,0)
    nul, rk = cb.nullity_mod(mat, P)
    return nul, rk, len(cols)

for d in [1,2,3,4,6,8,10,12]:
    print("deg A <=", d, test_rel(d, 250))
