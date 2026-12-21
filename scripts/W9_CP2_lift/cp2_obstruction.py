#!/usr/bin/env python3
"""CP-2 part (a): arithmetic and small checks for the s >= p obstruction."""
import math

print("== F9 D8 arithmetic ==")
for p in [3, 5, 7, 11, 2**256]:
    d = 2
    # least p-power >= 512 d^2
    bound = 512*d*d
    s = 1
    while s < bound:
        s *= p
    q = s*s
    n = 3 + (p.bit_length()-1)  # log2 p for p=2^256 is 256
    print(f"p={p if p<100 else '2^256'} s={s if p<100 else 'p'} q>=p^2: {q >= p*p} s>=p: {s>=p} log2(q^3)={3*math.log2(q):.1f} log2(q^2)={2*math.log2(q):.1f}")

print()
print("== polynomial analogue of frobenius-graphs (4): separable map fails ==")
# p=5, s=5: purely inseparable z->z^5; separable phi=z^2
p = 5
# purely inseparable: G(z^5) has all orders divisible by 5
def poly_mul(a,b,p):
    c=[0]*(len(a)+len(b)-1)
    for i,ai in enumerate(a):
        for j,bj in enumerate(b):
            c[i+j]=(c[i+j]+ai*bj)%p
    return c
# G(X)=X+1 -> G(z^5)=z^5+1, orders 0 and 5, divisible by 5
print("G(z^5)=z^5+1: orders 0,5 all divisible by 5")
# separable phi(z)=z^2: W(z)=G(z^2)=z^2+1; at z=2 (2^2=4=-1 mod 5), ord=1, [1]_2=1>a=0
z = 2
print("G(z^2)=z^2+1 at z=2: value", (z*z+1)%p, "; order of zero = 1; [1]_2 = 1 > a=0 -> conclusion (4) fails")

print()
print("== local expansion for a separable endomorphism on an elliptic curve ==")
# E: y^2 = x^3 + x + 1 over F_7; alpha = [2] (separable, degree 4)
p = 7
def inv(a): return pow(a%p, p-2, p)
def e_add(P,Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and (y1+y2)%p==0: return None
    if x1==x2:
        lam=(3*x1*x1+1)*inv(2*y1)%p
    else:
        lam=(y2-y1)*inv(x2-x1)%p
    x3=(lam*lam-x1-x2)%p
    y3=(lam*(x1-x3)-y1)%p
    return (x3,y3)
def e_mul(P,n):
    R=None
    while n:
        if n&1: R=e_add(R,P)
        P=e_add(P,P); n>>=1
    return R
# find points on E over F_7
pts=[]
for x in range(p):
    rhs=(x*x*x+x+1)%p
    for y in range(p):
        if y*y%p==rhs: pts.append((x,y))
print("E(F_7) points:", len(pts)+1)
P=pts[0]
V=pts[1]
aV=e_mul(V,2)
print("V=",V,"2V=",aV,"(separable endomorphism [2] of degree 4)")
# g = x - x(2V) has a simple zero at 2V if y(2V)!=0
x0=aV[0]
# order of g o [2] at V: g([2]W)=x([2]W)-x0; at W=V, x(2V)=x0. derivative? simple zero iff
# the map [2] is etale and x-x0 has simple zero at 2V (true if y(2V)!=0).
print("y(2V)=",aV[1], "-> simple zero of x-x(2V) at 2V:", aV[1]!=0)
print("ord_V(g o [2]) = 1, not divisible by deg([2])=4")
