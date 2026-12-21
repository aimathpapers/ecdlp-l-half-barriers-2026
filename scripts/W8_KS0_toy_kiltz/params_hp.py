#!/usr/bin/env python3
"""High-precision (mpmath 60 digits) recheck of the n=16 schedule and k."""
import mpmath as mp
mp.mp.dps = 60

def sched(n):
    sn = mp.sqrt(n); l2n = mp.log(n, 2)
    a = mp.ceil(sn); d = mp.ceil(mp.sqrt(4*n/mp.ceil(l2n))); g = mp.ceil(a/d)
    Arad = 2**int(mp.ceil(n/(2*a)))
    B = Arad**2 + 1; Y = B**int(g); l2Y = g*mp.log(B,2)
    s = 2*int(g)*int(d) + int(d); hp = int(g)+10
    Hd = (int(d)*(4*B)**2)//12
    coeff_bits = 2*int(d)*mp.log(1+2*mp.sqrt(Hd),2)
    LA = (Hd+1)*(coeff_bits + mp.mpf('0.5')*mp.log(Hd+1,2))
    Lw = hp*LA + hp*mp.log(hp,2)
    C = 1 + mp.ceil((1+Arad)*mp.sqrt(Hd)/(B-1))
    top = int(d)*int(C)**2
    cD=8; h=40; E0=1000; cE=10; E1=cE*E0
    kh = 2*(h+1)+cD*s+2
    D1 = mp.log(2*s,2)+2*mp.log(E1,2)+kh
    l2b = D1 + mp.log(2*hp,2)+2
    npr = mp.log(Lw/l2b,2)
    fh = hp*mp.log(8*hp,2); fd = g*(1+mp.log(d,2))
    U = 2*(Hd+1); Bstar = s*mp.log(1+mp.ceil(mp.sqrt(U)),2)
    P0 = 10 + 2*int(mp.ceil(l2b))
    Pf = P0 + int(mp.ceil(Bstar)) + hp*int(mp.ceil(l2b)) + 12
    atab = hp+1
    sumlogm = g*mp.log(Hd+1,2) + (hp-g)*max(mp.log(Hd+1,2), mp.log(top+1,2))
    log2W = sumlogm + atab*int(mp.ceil(l2b)) + 5*atab*Pf
    log2Nf = 2*l2Y + fh + fd + l2b
    M = P0 + 8 + log2Nf + Bstar + log2W
    R = M + Bstar + 20*d + 40
    J = 8*R*R
    l1 = 8*(M + Bstar + d*mp.ceil(mp.log(8*J,2)) + 40)
    A1 = 64*J + 4*l1; B0 = max(J,A1)
    k = 0
    while (mp.mpf('0.6')**k)*mp.ceil(mp.log(2*B0,2)) > 1:
        k += 1
    m = 2*int(d); r = s+m+2*m*k
    return dict(n=n,a=int(a),d=int(d),g=int(g),B=B,Y=int(Y),s=s,hp=hp,Hd=int(Hd),
                D1=D1,l2b=l2b,Bstar=Bstar,P0=P0,Pf=Pf,log2W=log2W,M=M,R=R,
                log2J=mp.log(J,2),log2l1=mp.log(l1,2),log2A1=mp.log(A1,2),
                log2B0=mp.log(B0,2),ceil_log2_2B0=int(mp.ceil(mp.log(2*B0,2))),
                k=k,m=m,r=r)

for n in (16,259):
    o = sched(n)
    print(f"n={n}: a={o['a']} d={o['d']} g={o['g']} B={o['B']} Y={o['Y']} s={o['s']} h'={o['hp']}")
    print(f"   D1={mp.nstr(o['D1'],10)} log2b={mp.nstr(o['l2b'],10)} Bstar={mp.nstr(o['Bstar'],12)}")
    print(f"   M={mp.nstr(o['M'],15)} R={mp.nstr(o['R'],15)} log2B0={mp.nstr(o['log2B0'],12)} ceil_log2_2B0={o['ceil_log2_2B0']}")
    print(f"   k={o['k']} m={o['m']} r={o['r']}")
