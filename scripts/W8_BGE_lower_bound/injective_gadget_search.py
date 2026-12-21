import cmath, math, itertools

def F_table(N,L,alpha):
    return [sum(cmath.exp(2j*math.pi*(alpha*y*y+ell*y)/N) for y in range(L)) for ell in range(N)]

def phase_class(z,N,tol=1e-7):
    if abs(z)<1e-12: return None
    ang=cmath.phase(z); k=round(ang*(2*N)/(2*math.pi))%(2*N)
    if abs(z/abs(z)-cmath.exp(2j*math.pi*k/(2*N)))<tol: return k
    return None

def is_quadratic_mod(tvals, N):
    """tvals[z], z=0..7, in Z_{2N}.  Check if tvals = 2 q(x) + const mod 2N
    for a quadratic q on 3 bits with coefficients mod N.  Uses the Mobius
    transform: all coefficients must be even and the degree-3 coefficient 0."""
    twoN = 2*N
    g = [t % twoN for t in tvals]
    # Mobius coefficients c[S] = sum_{T subset S} (-1)^{|S|-|T|} g(T)
    c = [0]*8
    for S in range(8):
        s = 0
        T = S
        while True:
            sign = -1 if ((bin(S).count('1') - bin(T).count('1')) % 2) else 1
            s += sign * g[T]
            if T == 0: break
            T = (T - 1) & S
        c[S] = s % twoN
    if c[7] % twoN != 0:
        return False
    if any(c[S] % 2 != 0 for S in range(8)):
        return False
    return True

for N in [8,16,32,64]:
    print("N=",N, flush=True)
    hits=0; modpass=0; ray_pass=0
    for L in range(2,min(32,N)+1):
        for alpha in range(N):
            Ft=F_table(N,L,alpha)
            for c in range(1,N):
                if math.gcd(c,N)!=1: continue
                ls=[(c*z)%N for z in range(8)]
                if len(set(ls))<8: continue
                vals=[Ft[l] for l in ls]
                m0=abs(vals[0])
                if m0<1e-10: continue
                if any(abs(abs(v)-m0)>1e-7*max(1.0,m0) for v in vals): continue
                modpass+=1
                ks=[phase_class(v,N) for v in vals]
                if any(k is None for k in ks): continue
                ray_pass+=1
                tvals=[(N*((z>>0)&1)*((z>>1)&1)*((z>>2)&1)-ks[z])%(2*N) for z in range(8)]
                if is_quadratic_mod(tvals, N):
                    hits+=1
                    print("HIT",N,L,alpha,c, flush=True)
    print(f"  N={N}: modpass={modpass}, ray_pass={ray_pass}, hits={hits}", flush=True)
