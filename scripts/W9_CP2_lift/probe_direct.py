import sympy as sp
P = 1000000007
N = 20

def ap(p):
    cnt = 1
    for xx in range(p):
        rhs = (xx*xx*xx - xx*xx - 10*xx - 20) % p
        d = (4*rhs + 1) % p
        if d == 0: cnt += 1
        else: cnt += 2 if pow(d, (p-1)//2, p) == 1 else 0
    return p + 1 - cnt

def an(n):
    if n == 1: return 1
    res = 1
    for p, e in sp.factorint(n).items():
        aa = ap(p)
        if e == 1: res *= aa
        else:
            x0, x1 = 1, aa
            for k in range(2, e+1):
                x0, x1 = x1, aa*x1 - p*x0
            res *= x1
    return res

# series arithmetic mod P, lists indexed by order (dict)
def mul(A,B,hi):
    C={}
    for i,ai in A.items():
        for j,bj in B.items():
            if i+j<=hi: C[i+j]=(C.get(i+j,0)+ai*bj)%P
    return C
def inv(A,hi):
    # A[0]!=0
    B={0:pow(A[0],P-2,P)}
    for n in range(1,hi+1):
        s=0
        for k in range(1,n+1):
            if k in A and (n-k) in B: s=(s+A[k]*B[n-k])%P
        B[n]=(-s*B[0])%P
    return B

# v(t): v = t^3 + v^2 - t^2 v - 10 t v^2 - 20 v^3 (a1=0,a2=-1,a3=1,a4=-10,a6=-20)
v={}
for it in range(3*N):
    # compute RHS with current v, truncate to N+5
    t3={3:1}
    v2=mul(v,v,N+5); t2v={k+2:val for k,val in v.items() if k+2<=N+5}
    tv2={k+1:val for k,val in v2.items() if k+1<=N+5}
    v3=mul(v2,v,N+5)
    new={}
    for D in (t3,v2):
        for k,val in D.items(): new[k]=(new.get(k,0)+val)%P
    for D in (t2v,):
        for k,val in D.items(): new[k]=(new.get(k,0)-val)%P
    for k,val in tv2.items(): new[k]=(new.get(k,0)-10*val)%P
    for k,val in v3.items(): new[k]=(new.get(k,0)-20*val)%P
    v=new
print("v:", {k:(v.get(k,0) if v.get(k,0)<P//2 else v.get(k,0)-P) for k in range(3,9)})
# x = t/v: v = t^3 * V(t), V = 1 + ...
V={k-3:val for k,val in v.items() if k>=3}
iV=inv(V,N+2)
x={k-2:val for k,val in iV.items() if k-2<=N}
print("x(t):", {k:(x.get(k,0) if x.get(k,0)<P//2 else x.get(k,0)-P) for k in range(-2,6)})
# omega = dx/(2y+1), y=-1/v; 2y+1 = -2/v + 1 = (v-2)/v ; dx/dt / ((v-2)/v) = v dx/dt/(v-2)
# compute dx/dt
dx={k-1: k*val%P for k,val in x.items() if k!=0}
# v-2: v has lowest 3; 1/(v-2) = -1/2 * 1/(1 - v/2)
inv2=(P+1)//2
# series w = 1/(1 - v/2) = sum (v/2)^m, m up to N
w={0:1}; term={0:1}
for m in range(1,N+3):
    term=mul(term,{k:val*inv2%P for k,val in v.items()},N+2)
    for k,val in term.items(): w[k]=(w.get(k,0)+val)%P
# omega = v*dx/dt * (-1/2)*w
vdx=mul(v,dx,N+1)
om={}
for a1,va in vdx.items():
    for b,vb in w.items():
        if a1+b<=N: om[a1+b]=(om.get(a1+b,0)-va*vb*inv2)%P
print("omega:", {k:om.get(k,0) if om.get(k,0)<P//2 else om.get(k,0)-P for k in range(0,8)})
# lambda = integral omega
lam={k+1: om[k]*pow(k+1,P-2,P)%P for k in om if k>=0}
# F(u) = sum a(n)/n u^n
F={n: an(n)%P*pow(n,P-2,P)%P for n in range(1,N+1)}
# solve lam(t(u)) = F(u) coefficient by coefficient: t = u + sum c_n u^n
# brute: build t coefficients sequentially, evaluating lam(t) via composition each step
def compose(lam, t, hi):
    # lam has lowest 1; compute sum_k lam[k]*t^k
    res={}
    pw={0:1}
    for k in range(1, hi+1):
        pw=mul(pw,t,hi)
        if k in lam:
            lk=lam[k]
            for m,val in pw.items():
                if m<=hi: res[m]=(res.get(m,0)+lk*val)%P
    return res
t={}
for n in range(1,N+1):
    # set t[n] = 0, compute lam(t) coeff n, solve t[n] = F[n] - coeff
    t[n]=0
    comp=compose(lam,t,N)
    t[n]=(F.get(n,0)-comp.get(n,0))%P
print("t(u):", {k:(t.get(k,0) if t.get(k,0)<P//2 else t.get(k,0)-P) for k in range(1,10)})
# compose x(t) (x has negative powers)
ti = inv({k-1: val for k,val in t.items() if k >= 1}, N)  # 1/t = u^-1 * 1/(t/u)
ti = {k-1: val for k,val in ti.items()}
ti2 = mul(ti, ti, N)
xt = {}
for k, val in x.items():
    if k == -2: D = ti2
    elif k == -1: D = ti
    elif k == 0: D = {0:1}
    else: D = None
    if D is not None:
        for m,vv in D.items():
            if m <= N-2: xt[m] = (xt.get(m,0)+val*vv) % P
    else:
        pw = {0:1}
        for j in range(1, k+1):
            pw = mul(pw, t, N-2)
        for m,vv in pw.items():
            if m <= N-2: xt[m] = (xt.get(m,0)+val*vv) % P
print("x_c:", {k:(xt.get(k,0) if xt.get(k,0)<P//2 else xt.get(k,0)-P) for k in range(-2,15)})
