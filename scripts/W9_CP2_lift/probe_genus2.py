import random, itertools

p = 17
# F_q = F_17[u]/(u^2-3), 3 non-square mod 17
nq = 3
q = p*p
def fadd(a,b): return ((a[0]+b[0])%p, (a[1]+b[1])%p)
def fsub(a,b): return ((a[0]-b[0])%p, (a[1]-b[1])%p)
def fmul(a,b): return ((a[0]*b[0] + nq*a[1]*b[1])%p, (a[0]*b[1]+a[1]*b[0])%p)
def fpow(a,e):
    r=(1,0)
    while e:
        if e&1: r=fmul(r,a)
        a=fmul(a,a); e>>=1
    return r
def finv(a): return fpow(a, q-2)
def fneg(a): return ((-a[0])%p, (-a[1])%p)
ZERO=(0,0); ONE=(1,0)
def is_square(a):
    if a==ZERO: return True
    return fpow(a,(q-1)//2)==ONE

# polynomial ops over F_q: list low->high
def ptrim(a):
    while a and a[-1]==ZERO: a.pop()
    return a
def padd(a,b):
    c=[ZERO]*max(len(a),len(b))
    for i in range(len(a)): c[i]=fadd(c[i],a[i])
    for i in range(len(b)): c[i]=fadd(c[i],b[i])
    return ptrim(c)
def psub(a,b):
    c=[ZERO]*max(len(a),len(b))
    for i in range(len(a)): c[i]=fadd(c[i],a[i])
    for i in range(len(b)): c[i]=fsub(c[i],b[i])
    return ptrim(c)
def pmul(a,b):
    if not a or not b: return []
    c=[ZERO]*(len(a)+len(b)-1)
    for i,ai in enumerate(a):
        if ai==ZERO: continue
        for j,bj in enumerate(b):
            if bj!=ZERO: c[i+j]=fadd(c[i+j], fmul(ai,bj))
    return ptrim(c)
def pscale(a,s): return ptrim([fmul(x,s) for x in a])
def pdivmod(a,b):
    a=ptrim(a[:]); b=ptrim(b[:])
    if not b: raise ZeroDivisionError
    invb=finv(b[-1])
    db=len(b)-1
    quo=[ZERO]*max(1,len(a)-db)
    while len(a)-1 >= db and a:
        d=len(a)-1-db
        coef=fmul(a[-1],invb)
        quo[d]=coef
        for i in range(len(b)):
            a[d+i]=fsub(a[d+i], fmul(coef,b[i]))
        ptrim(a)
    return ptrim(quo), a
def pmod(a,b): return pdivmod(a,b)[1]
def pgcd(a,b):
    a=ptrim(a[:]); b=ptrim(b[:])
    while b:
        a,b=b,pmod(a,b)
    if a:
        inv=finv(a[-1]); a=pscale(a,inv)
    return a
def pinvmod(a,m):
    # extended gcd
    r0,r1=m[:],pmod(a,m)
    s0,s1=[], [ONE]
    while r1:
        qq,r2=pdivmod(r0,r1)
        r0,r1=r1,r2
        s0,s1=s1,psub(s0,pmul(qq,s1))
    # r0 constant
    inv=finv(r0[0])
    return pscale(s0,inv)

# curve y^2 = f(x), deg f=5 monic
f = [ (1,0), (0,0), (0,0), (0,0), (0,0), (1,0) ]  # x^5 + 1? we'll change
# choose f = x^5 + a x + b
f = [(3,0), (5,0), (0,0), (0,0), (0,0), (1,0)]

def curve_rhs(x):  # f(x)
    r=ZERO
    for i,c in enumerate(f):
        r=fadd(r, fmul(c, fpow(x,i)))
    return r

def points_Fq():
    pts=[]
    for a in range(p):
        for b in range(p):
            x=(a,b)
            y2=curve_rhs(x)
            if y2==ZERO:
                pts.append((x,ZERO))
            elif is_square(y2):
                # sqrt via Tonelli? q=289, q-1=288; brute find y
                for c in range(p):
                    for d in range(p):
                        y=(c,d)
                        if fmul(y,y)==y2:
                            pts.append((x,y))
    return pts

pts = points_Fq()
N1 = len(pts)+1  # + point at infinity
print("N1", N1, "q", q)
# count N2 over F_{q^2}: need F_q2 arithmetic. Represent F_q2 = F_q[w]/(w^2 - beta) with beta non-square in F_q.
# find non-square beta in F_q
beta=None
for a in range(p):
    for b in range(p):
        cand=(a,b)
        if cand!=ZERO and not is_square(cand):
            beta=cand; break
    if beta: break
print("beta", beta)
# F_q2 elements: pairs (A,B) over F_q; mul: (A+Bw)(C+Dw) = AC + BD beta + (AD+BC)w
def q2add(a,b): return (fadd(a[0],b[0]), fadd(a[1],b[1]))
def q2mul(a,b):
    return (fadd(fmul(a[0],b[0]), fmul(fmul(a[1],b[1]), beta)),
            fadd(fmul(a[0],b[1]), fmul(a[1],b[0])))
def q2pow(a,e):
    r=(ONE,ZERO)
    while e:
        if e&1: r=q2mul(r,a)
        a=q2mul(a,a); e>>=1
    return r
def q2is_square(a):
    if a==(ZERO,ZERO): return True
    return q2pow(a,(q*q-1)//2)==(ONE,ZERO)
# count x in F_q2: all (A,B) with A,B in F_q -> q^2 = 83521
N2=1
# precompute powers of x? direct loop
for A in range(p):
    for B in range(p):
        x0=(A,B)
        # x in F_q2 is (x0, ZERO) if B=0 else (x0, ZERO) with x0 in F_q
        pass
# F_q2 elements as (x_q, 0) where x_q in F_q: there are q of them, not q^2! Need x = a + b w with a,b in F_q.
# so loop a in F_q, b in F_q:
cnt2=1
for a0 in range(p):
    for a1 in range(p):
        A=(a0,a1)
        for b0 in range(p):
            for b1 in range(p):
                B=(b0,b1)
                x=(A,B)
                # evaluate f(x) = x^5 + 3 + 5x in F_q2
                x2=q2mul(x,x); x3=q2mul(x2,x); x5=q2mul(x3,x2)
                y2=q2add(x5, q2add(( (3,0), ZERO), q2mul(((5,0),ZERO), x)))
                if y2==(ZERO,ZERO):
                    cnt2 += 1
                elif q2is_square(y2):
                    cnt2 += 2
N2=cnt2
print("N2", N2)
a1 = q+1-N1
a2 = (N2 - q*q - 1 + a1*a1)//2
Jord = 1 + a1 + a2 + a1*q + q*q
print("a1,a2,#J", a1,a2,Jord)

# Cantor arithmetic
def make_class(P):
    x,y=P
    u=[fneg(x), ONE]
    v=[y]
    return (u,v)
def cantor_add(D1,D2):
    u1,v1=D1; u2,v2=D2
    d1=pgcd(u1,u2)
    d=pgcd(d1, padd(v1,v2))
    u=pmul(pmul(u1,u2), pinvmod(pmul(d,d), f))  # divide by d^2: better pdivmod
    u=pmul(pdivmod(pmul(u1,u2), pmul(d,d))[0], [ONE])
    # v = v1 + (u1/d)*((v2-v1)/d)*inv(u1/d mod u2/d) mod u
    u1d=pdivmod(u1,d)[0]; u2d=pdivmod(u2,d)[0]
    diff=pdivmod(psub(v2,v1),d)[0]
    if len(u2d)>0 and not (len(u2d)==1 and u2d[0]==ONE):
        inv=pinvmod(u1d, u2d)
        t=pmod(pmul(diff,inv), u2d)
    else:
        t=[]
    v=padd(v1, pmul(u1d, t))
    v=pmod(v,u)
    # reduce
    while len(u)-1 > 2:
        # u' = (f - v^2)/u
        num=psub(f, pmul(v,v))
        uu,rem=pdivmod(num,u)
        # make monic
        inv=finv(uu[-1]); uu=pscale(uu,inv)
        vv=pmod([fneg(x) for x in v], uu)
        u,v=uu,vv
    return (u,v)

def cantor_neg(D):
    u,v=D
    return (u, pmod([fneg(x) for x in v], u))

def cantor_mul(D, n):
    R=([ONE],[])
    B=D
    while n:
        if n&1: R=cantor_add(R,B)
        B=cantor_add(B,B); n>>=1
    return R

def eq(D1,D2):
    return D1[0]==D2[0] and D1[1]==D2[1]

# BFS subgroup generated by differences
def subgroup_size(gens, limit):
    zero=([ONE],[])
    seen={ (tuple(g[0]),tuple(g[1])): g for g in [zero] }
    frontier=[zero]
    while frontier:
        new=[]
        for D in frontier:
            for G in gens:
                E=cantor_add(D,G)
                key=(tuple(E[0]),tuple(E[1]))
                if key not in seen:
                    seen[key]=E
                    if len(seen)>=limit: return len(seen)
                    new.append(E)
        frontier=new
    return len(seen)

# test lemma: delete H points from C(F_q) = pts + infinity
base_pts = pts + [None]  # None = infinity
print("total C(Fq)", len(base_pts), "J", Jord)
for H in [0, 5, 10, 15, 20, 25]:
    if len(base_pts)-H <= 0: continue
    trials=1
    ok=0
    for tr in range(trials):
        random.shuffle(base_pts)
        Z=[P for P in base_pts if P is not None][:len(base_pts)-H]  # keep non-infinity points, delete H
        x0=Z[0]
        gens=[]
        for P in Z:
            # difference P - x0
            DP=make_class(P); D0=make_class(x0)
            G=cantor_add(DP, cantor_neg(D0))
            if G[0]!=[ONE]: gens.append(G)
        # sanity: first generator plus its negative should be zero
        if gens:
            chk=cantor_add(gens[0], cantor_neg(gens[0]))
            if not (len(chk[0])==1 and chk[0][0]==ONE and chk[1]==[]):
                print("CANTOR SANITY FAIL", chk)
        random.shuffle(gens)
        gens = gens[:6]
        sz=subgroup_size(gens, Jord+1)
        ok += (sz==Jord)
    print("H",H,"Z size",len(Z),"ok",ok,"/",trials)
