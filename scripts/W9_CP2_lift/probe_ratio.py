import cp2_bounded as cb
import numpy as np
P = cb.P
D, mu, N = 4, 12, 800
xd, yd, a = cb.series_x_s(N, P)
J = cb.build_j(N, P)
lo = -D - 11*(mu-1) - 2
hi = 3*((D+mu-1)*mu)
j1 = {n: J[n] for n in range(-1, N+1) if J.get(n,0)}
jv = {k: J[k] for k in range(-1, N//11+1)}
J1p = [None]*(D+1); J1p[0] = {0:1}
for i in range(1, D+1):
    J1p[i] = cb.conv(J1p[i-1], j1, -i, N)
J2p = [None]*mu; J2p[0] = {0:1}
for b in range(1, mu):
    J2p[b] = cb.conv(J2p[b-1], jv, -b, N//11)
J2p_u = [{11*k: v for k,v in J2p[b].items()} for b in range(mu)]

def inv_series(A, lo, hi):
    # A dict with lowest order lo, invert to hi
    a0 = A[lo]
    inv0 = pow(a0, P-2, P)
    # shift: B = u^{-lo} * 1/(a0 + ...)
    C = {k-lo: v for k,v in A.items()}
    # invert C to order hi-lo
    M = hi-lo
    invC = {0: inv0}
    for n in range(1, M+1):
        tot = 0
        for k in range(1, n+1):
            if k in C and (n-k) in invC:
                tot = (tot + C[k]*invC[n-k]) % P
        invC[n] = (-tot*inv0) % P
    return {k-lo: v for k,v in invC.items() if k-lo <= hi}

j2 = J2p_u[1]
den = dict(j2)
den[0] = (den.get(0,0) - 744) % P
f = cb.conv(j1, inv_series(den, -11, N), -12, N)
print("f lowest", min(f), "check j1 - f*(j2-744) lowest residual:")
res = cb.conv(f, den, -12, N)
for k in range(-1, 5):
    print(k, (j1.get(k,0) - res.get(k,0)) % P)
# now run system with f
XJ1 = [cb.conv(J1p[i], f, -i-12, N) for i in range(D+1)]
rows = hi-lo+1
mat = np.zeros((rows, 2*((D+1)*mu)), dtype=np.int64)
nmon=(D+1)*mu
t=0
for i in range(D+1):
    for b in range(mu):
        C={}; C2={}
        for kb,vb in J2p_u[b].items():
            for ka,va in J1p[i].items():
                k=ka+kb
                if lo<=k<=hi and va: C[k]=(C.get(k,0)+va*vb)%P
            for ka,va in XJ1[i].items():
                k=ka+kb
                if lo<=k<=hi and va: C2[k]=(C2.get(k,0)+va*vb)%P
        for m in range(lo,hi+1):
            mat[m-lo,t]=C.get(m,0); mat[m-lo,nmon+t]=(-C2.get(m,0))%P
        t+=1
nul,rk=cb.nullity_mod(mat,P)
print("f=j1/(j2-744): nullity", nul, "rank", rk, "shape", mat.shape)
