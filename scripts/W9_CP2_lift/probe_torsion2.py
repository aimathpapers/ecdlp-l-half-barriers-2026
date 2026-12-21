import math
# find integer points on E: y^2+y = x^3 - x^2 - 10x - 20
pts = []
for x in range(-200, 201):
    rhs = x**3 - x**2 - 10*x - 20
    d = 4*rhs + 1
    if d < 0: continue
    s = math.isqrt(d)
    if s*s == d:
        for y in ((-1+s)//2, (-1-s)//2):
            if y*y + y == rhs:
                pts.append((x,y))
print(pts)
# group law over Q
from fractions import Fraction as F
def add(P,Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1=P; x2,y2=Q
    if x1==x2 and y1+y2+1==0: return None
    if x1==x2:
        lam = F(3*x1*x1 - 2*x1 - 10, 2*y1+1)
    else:
        lam = F(y2-y1, x2-x1)
    x3 = lam*lam + 1 - x1 - x2  # a2=-1 -> -a2 = +1
    nu = y1 - lam*x1
    y3 = -lam*x3 - nu - 1
    return (x3,y3)
for P in pts:
    Q=P; order=1
    while Q is not None and order<20:
        Q=add(Q,P); order+=1
    print(P, "order", order if Q is None else ">20")
