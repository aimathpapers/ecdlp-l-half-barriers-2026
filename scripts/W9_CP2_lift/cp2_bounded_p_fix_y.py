import numpy as np, time
from fractions import Fraction as Fr
import sympy as sp

# exact series (copied, Fractions) to N
def ap(p):
    cnt=1
    for xx in range(p):
        rhs=(xx**3-xx**2-10*xx-20)%p
        d=(4*rhs+1)%p
        if d==0: cnt+=1
        else: cnt+=2 if pow(d,(p-1)//2,p)==1 else 0
    return p+1-cnt
def an(n):
    if n==1: return 1
    res=1
    for p,e in sp.factorint(n).items():
        aa=ap(p)
        if e==1: res*=aa
        elif p==11: res*=aa**e   # bad split multiplicative reduction: a_{11^e}=a_11^e
        else:
            x0,x1=1,aa
            for k in range(2,e+1): x0,x1=x1,aa*x1-p*x0
            res*=x1
    return res
def x_series_frac(N):
    a={n:an(n) for n in range(1,N+12)}
    x={-2:Fr(1),-1:Fr(2)}
    x2={}
    for i,vi in x.items():
        for j,vj in x.items(): x2[i+j]=x2.get(i+j,Fr(0))+vi*vj
    x3={}
    for i,vi in x2.items():
        for j,vj in x.items(): x3[i+j]=x3.get(i+j,Fr(0))+vi*vj
    s={-3:Fr(-2)}
    def Rcoef(m): return 4*x3.get(m,0)-4*x2.get(m,0)-40*x.get(m,0)-(79 if m==0 else 0)
    s[-2]=Rcoef(-5)/(2*s[-3])
    for n in range(0,N+1):
        m=n-4; Rm0=Rcoef(m); known=Fr(0)
        for i in range(-3,n-1):
            j=m-i
            if -3<=j<=n-2: known+=s.get(i,0)*s.get(j,0)
        base=(Rm0-known)/(2*s[-3]); rhs_known=Fr(0)
        for j in range(-3,n-1):
            k=n-j
            if k>=1: rhs_known+=s.get(j,0)*a.get(k,0)
        xn=(base+rhs_known)/(n+3)
        oldx=[(j,x[j]) for j in range(-2,n)]
        oldx2=[(k,x2[k]) for k in range(-4,2*n-1) if k in x2 and x2[k]!=0]
        x[n]=xn
        for j,v in oldx: x2[n+j]=x2.get(n+j,Fr(0))+2*xn*v
        x2[2*n]=x2.get(2*n,Fr(0))+xn*xn
        for k,v in oldx2: x3[n+k]=x3.get(n+k,Fr(0))+3*xn*v
        for j,v in oldx: x3[2*n+j]=x3.get(2*n+j,Fr(0))+3*xn*xn*v
        x3[3*n]=x3.get(3*n,Fr(0))+xn*xn*xn
        s[n-1]=base-3*xn
    return x, s

def j_series_exact(N):
    s3=[0]*(N+3); s5=[0]*(N+3)
    for d in range(1,N+3):
        for m in range(d,N+3,d): s3[m]+=d**3; s5[m]+=d**5
    E4=[1]+[240*s3[n] for n in range(1,N+3)]
    E6=[1]+[-504*s5[n] for n in range(1,N+3)]
    def mul(A,B,n):
        C=[0]*(n+1)
        for i,ai in enumerate(A[:n+1]):
            if ai:
                for j in range(min(len(B)-1,n-i)+1): C[i+j]+=ai*B[j]
        return C
    E42=mul(E4,E4,N+2); E43=mul(E42,E4,N+2); E62=mul(E6,E6,N+2)
    Delta=[(E43[i]-E62[i])//1728 for i in range(N+3)]
    Dq=[Delta[n+1] for n in range(N+2)]
    invDq=[0]*(N+2); invDq[0]=1
    for n in range(1,N+2): invDq[n]=-sum(Dq[k]*invDq[n-k] for k in range(1,n+1))
    J={}
    for n in range(-1,N+1):
        m=n+1; J[n]=sum(E43[k]*invDq[m-k] for k in range(0,m+1))
    return J

def conv_mod(A,B,lo,hi,p):
    C={}
    for i,ai in A.items():
        if ai==0: continue
        for j,bj in B.items():
            k=i+j
            if lo<=k<=hi and bj:
                C[k]=(C.get(k,0)+ai*bj)%p
    return C

def rank_mod(mat,p):
    A=mat.copy()%p
    nr,nc=A.shape; rank=0
    for col in range(nc):
        piv=-1
        for r in range(rank,nr):
            if A[r,col]%p: piv=r; break
        if piv<0: continue
        if piv!=rank: A[[rank,piv]]=A[[piv,rank]]
        inv=pow(int(A[rank,col]%p),p-2,p)
        A[rank]=(A[rank]*inv)%p
        for r in range(rank+1,nr):
            if A[r,col]%p:
                f=A[r,col]%p
                A[r]=(A[r]-f*A[rank])%p
        rank+=1
        if rank==nr: break
    return rank

if __name__=="__main__":
    t0=time.time()
    N=1200
    print("x series...")
    xf, sf = x_series_frac(N)
    xf = {n: (sf.get(n,0) - (1 if n==0 else 0))/2 for n in sf}
    print("x done",time.time()-t0)
    print("j series...")
    J=j_series_exact(N)
    print("j done",time.time()-t0)
    D,mu=16,12
    lo=-D-11*(mu-1)-3
    hi=3*((D+mu-1)*mu)
    nmon=(D+1)*mu
    for p in [2,3,5,7,1000000007]:
        # reduce xc
        xc={}
        for n,v in xf.items():
            if n<=N:
                num=v.numerator % p; den=v.denominator % p
                if den==0: print("den zero",n,p)
                xc[n]=num*pow(den,p-2,p)%p
        j1={n:J[n]%p for n in range(-1,N+1)}
        jv={k:J[k]%p for k in range(-1,N//11+1)}
        J1p=[None]*(D+1); J1p[0]={0:1%p}
        for i in range(1,D+1): J1p[i]=conv_mod(J1p[i-1],j1,-i,N,p)
        J2p=[None]*mu; J2p[0]={0:1%p}
        for b in range(1,mu): J2p[b]=conv_mod(J2p[b-1],jv,-b,N//11,p)
        J2p_u=[{11*k:v for k,v in J2p[b].items()} for b in range(mu)]
        XJ1=[conv_mod(J1p[i],xc,-i-3,N,p) for i in range(D+1)]
        rows=hi-lo+1
        mat=np.zeros((rows,2*nmon),dtype=np.int64)
        t=0
        for i in range(D+1):
            for b in range(mu):
                C={}; C2={}
                for kb,vb in J2p_u[b].items():
                    for ka,va in J1p[i].items():
                        k=ka+kb
                        if lo<=k<=hi and va: C[k]=(C.get(k,0)+va*vb)%p
                    for ka,va in XJ1[i].items():
                        k=ka+kb
                        if lo<=k<=hi and va: C2[k]=(C2.get(k,0)+va*vb)%p
                for m in range(lo,hi+1):
                    mat[m-lo,t]=C.get(m,0); mat[m-lo,nmon+t]=(-C2.get(m,0))%p
                t+=1
        nul,rk=__import__('cp2_bounded').nullity_mod(mat,p)
        print("p",p,"rank",rk,"nullity",nul, "time",time.time()-t0)
