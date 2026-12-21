import cp2_bounded as cb
import numpy as np, time
P = cb.P

def series_general_c(N, c):
    # build x(t), y(t), lambda(t) mod P from the curve 11a1
    a = cb.an_table(N+12, P)
    # v(t)
    v = {3:1}
    for _ in range(3*N):
        v2 = cb.conv(v,v,0,N+5)
        t2v = {k+2:val for k,val in v.items() if k+2<=N+5}
        tv2 = {k+1:val for k,val in v2.items() if k+1<=N+5}
        v3 = cb.conv(v2,v,0,N+5)
        new = {3:1}
        for D,coef in ((v2,1),(t2v,-1),(tv2,-10),(v3,-20)):
            for k,val in D.items():
                if k<=N+5: new[k]=(new.get(k,0)+coef*val)%P
        if new == v: break
        v = new
    # x = t/v: v = t^3 * V, V = v/t^3
    V = {k-3:val for k,val in v.items() if k>=3}
    # invert V to order N
    def invs(A, hi):
        inv0 = pow(A[0], P-2, P)
        B = {0: inv0}
        for n in range(1, hi+1):
            tot = 0
            for k in range(1, n+1):
                if k in A and (n-k) in B:
                    tot = (tot + A[k]*B[n-k]) % P
            B[n] = (-tot*inv0) % P
        return B
    iV = invs(V, N+2)
    xt = {k-2:val for k,val in iV.items() if k-2<=N}
    # y = -1/v
    yt = {k-3:(-val)%P for k,val in iV.items() if k-3<=N}
    # omega = dx/(2y+1); 2y+1 = (v-2)/v
    dx = {k-1: k*val%P for k,val in xt.items() if k!=0}
    # 1/(v-2) = -1/2 * 1/(1 - v/2)
    inv2=(P+1)//2
    w = {0:1}; term = {0:1}
    for m in range(1, N+3):
        term = cb.conv(term, {k:val*inv2%P for k,val in v.items()}, 0, N+2)
        for k,val in term.items(): w[k]=(w.get(k,0)+val)%P
    vdx = cb.conv(v, dx, 0, N+1)
    om = {}
    for k1,v1 in vdx.items():
        for k2,v2 in w.items():
            if k1+k2<=N: om[k1+k2]=(om.get(k1+k2,0)-v1*v2*inv2)%P
    lam = {k+1: om[k]*pow(k+1,P-2,P)%P for k in om if k>=0}
    # F(u) = c sum a(n)/n u^n
    F = {n: c*a[n]%P*pow(n,P-2,P)%P for n in range(1,N+1)}
    # solve lam(t(u)) = F(u) by fixed point: t = F - (lam(t)-t); composition via powers
    # use iterative fixed point (gains 1 order each step); O(N^3) maybe slow; use Newton? do simple loop with series composition
    def compose(lam, t, hi):
        # lam lowest order 1
        res = {}
        pw = {0:1}
        for k in range(1, hi+1):
            pw = cb.conv(pw, t, 0, hi)
            if k in lam:
                lk = lam[k]
                for m,val in pw.items():
                    if m<=hi: res[m]=(res.get(m,0)+lk*val)%P
        return res
    # Newton iteration for t: t <- t - (lam(t)-F)/lam'(t)
    # derivative lam'(t)
    lamp = {k-1: k*lam[k]%P for k in lam if k>=1}
    t = {1:1}
    # initial t = F
    t = dict(F)
    for it in range(12):
        lt = compose(lam, t, N)
        diff = {k: (lt.get(k,0)-F.get(k,0))%P for k in range(1,N+1)}
        lp = compose(lamp, t, N)
        # invert lp (constant 1)
        ilp = invs(lp, N)
        corr = cb.conv(diff, ilp, 0, N)
        for k,v in corr.items():
            if k>=1: t[k]=(t.get(k,0)-v)%P
    # x_c = x(t)
    # compose xt (has negative orders) with t: handle t^{-2},t^{-1}, and positive powers
    ti = invs({k-1: t[k] for k in range(1,N+1)}, N)
    ti = {k-1: val for k,val in ti.items()}
    ti2 = cb.conv(ti,ti,0,N)
    xc = {}
    for k,val in xt.items():
        if k==-2:
            for m,vv in ti2.items():
                if m<=N-2: xc[m]=(xc.get(m,0)+val*vv)%P
        elif k==-1:
            for m,vv in ti.items():
                if m<=N-2: xc[m]=(xc.get(m,0)+val*vv)%P
        elif k==0:
            xc[0]=(xc.get(0,0)+val)%P
        else:
            pw = {0:1}
            for j in range(1,k+1):
                pw = cb.conv(pw, t, 0, N-2)
            for m,vv in pw.items():
                if m<=N-2: xc[m]=(xc.get(m,0)+val*vv)%P
    return xc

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

N = 220
for c in [1,2,3,5,11]:
    t0=time.time()
    xc = series_general_c(N, c)
    print("c",c,"series time",time.time()-t0, "x-2..2", [xc.get(k,0) for k in range(-2,3)])
    run_system(10, 12, N, xc, f"c={c} D=10")
