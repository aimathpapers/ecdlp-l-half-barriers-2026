import cmath, math, itertools

N=8; L=4; alpha=1; b=(0,3,4,4)
CUBE=list(itertools.product((0,1),repeat=3))
MONS=[[1,x[0],x[1],x[2],x[0]*x[1],x[0]*x[2],x[1]*x[2]] for x in CUBE]

def F(ell):
    return sum(cmath.exp(2j*math.pi*(alpha*y*y+ell*y)/N) for y in range(L))

ls=[(b[0]+b[1]*x[0]+b[2]*x[1]+b[3]*x[2])%N for x in CUBE]
vals=[F(l) for l in ls]
print("ls",ls)
print("F values:")
for l,v in zip(ls,vals):
    print(l, v, abs(v), cmath.phase(v)*N/(2*math.pi))
print("mags", [abs(v) for v in vals])
# phase classes k in Z_{2N}
ks=[round(cmath.phase(v)*(2*N)/(2*math.pi))%(2*N) for v in vals]
print("ks",ks)
tvals=[(ks[i]+N*(CUBE[i][0]*CUBE[i][1]*CUBE[i][2]))%(2*N) for i in range(8)]
print("tvals",tvals)
# find q coefficients mod N matching 2q(x)+const = tvals mod 2N
found=[]
for coef in itertools.product(range(N),repeat=7):
    vv=[2*sum(coef[k]*MONS[i][k] for k in range(7))%(2*N) for i in range(8)]
    if all((vv[i]-vv[0])%(2*N)==(tvals[i]-tvals[0])%(2*N) for i in range(8)):
        found.append(coef)
        if len(found)>=5: break
print("q coeffs (first):",found)
# evaluate S with one q
if found:
    coef=found[0]
    S=[]
    for i,x in enumerate(CUBE):
        q0=sum(coef[k]*MONS[i][k] for k in range(7))
        S.append(cmath.exp(2j*math.pi*q0/N)*vals[i])
    print("S(x):")
    for x,s in zip(CUBE,S):
        print(x, s, abs(s), cmath.phase(s))
    c=S[0]/(-1)**(0)
    print("c=S[0]=",c)
    print("S/(-1)^cubic:", [s/((-1)**(x[0]*x[1]*x[2])) for x,s in zip(CUBE,S)])
    print("max diff from c:", max(abs(s- c*((-1)**(x[0]*x[1]*x[2]))) for x,s in zip(CUBE,S)))
