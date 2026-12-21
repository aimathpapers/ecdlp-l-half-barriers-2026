import cp2_bounded as cb
import numpy as np, time
P = cb.P

def series_x_c(N, c):
    a = cb.an_table(N+12, P)
    OFF = 12
    L = 3*N + 60
    x = [0]*L; x2 = [0]*L; x3 = [0]*L; s = [0]*L
    def I(k): return k + OFF
    invc = pow(c, P-2, P); invc2 = invc*invc % P; invc3 = invc2*invc % P
    x[I(-2)] = invc2
    x[I(-1)] = 2*invc2 % P
    for i in range(-2, 0):
        for j in range(-2, 0):
            x2[I(i+j)] = (x2[I(i+j)] + x[I(i)]*x[I(j)]) % P
    for i in range(-4, 0):
        for j in range(-2, 0):
            x3[I(i+j)] = (x3[I(i+j)] + x2[I(i)]*x[I(j)]) % P
    s[I(-3)] = (-2*invc3) % P
    def Rcoef(m):
        return (4*x3[I(m)] - 4*x2[I(m)] - 40*x[I(m)] - (79 if m == 0 else 0)) % P
    inv2s = pow(2*s[I(-3)] % P, P-2, P)
    s[I(-2)] = Rcoef(-5)*inv2s % P
    for n in range(0, N+1):
        m = n-4
        Rm0 = Rcoef(m)
        known = 0
        for i in range(-3, n-1):
            j = m - i
            if -3 <= j <= n-2:
                known = (known + s[I(i)]*s[I(j)]) % P
        base = (Rm0 - known) * inv2s % P
        rhs_known = 0
        for j in range(-3, n-1):
            k = n - j
            if k >= 1:
                rhs_known = (rhs_known + s[I(j)]*a[k]) % P
        xn = c*(base + rhs_known) % P * pow(n+3, P-2, P) % P
        oldx = [(j, x[I(j)]) for j in range(-2, n)]
        oldx2 = [(k, x2[I(k)]) for k in range(-4, 2*n-1) if x2[I(k)]]
        x[I(n)] = xn
        for j, v in oldx:
            x2[I(n+j)] = (x2[I(n+j)] + 2*xn*v) % P
        x2[I(2*n)] = (x2[I(2*n)] + xn*xn) % P
        for k, v in oldx2:
            x3[I(n+k)] = (x3[I(n+k)] + 3*xn*v) % P
        for j, v in oldx:
            x3[I(2*n+j)] = (x3[I(2*n+j)] + 3*xn*xn*v) % P
        x3[I(3*n)] = (x3[I(3*n)] + xn*xn*xn) % P
        # s_{n-1} = base - 3*c^{-1} x_n
        s[I(n-1)] = (base - 3*invc*xn) % P
    return {n: x[I(n)] for n in range(-2, N+1)}

def run_system(D, mu, N, xc, label):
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
    nmon = (D+1)*mu
    XJ1 = [cb.conv(J1p[i], xc, -i-2, N) for i in range(D+1)]
    rows = hi-lo+1
    mat = np.zeros((rows, 2*nmon), dtype=np.int64)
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
    nul,rk = cb.nullity_mod(mat, P)
    print(label, "nullity", nul, "rank", rk)

if __name__ == "__main__":
    # verify c=1 matches known first coefficients
    x1 = series_x_c(30, 1)
    print("c=1 x:", [x1[n] if x1[n]<P//2 else x1[n]-P for n in range(0,11)])
    for c in [1,2,5,11,25]:
        N=400
        xc = series_x_c(N, c)
        print("c",c,"x-2..2", [xc[n] if xc[n]<P//2 else xc[n]-P for n in range(-2,3)])
        run_system(10,12,N,xc,f"c={c} D=10")
