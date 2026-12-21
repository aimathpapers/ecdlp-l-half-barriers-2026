import sympy as sp
x, y = sp.symbols('x y')
# E: y^2 + y = x^3 - x^2 - 10x - 20
# group law: for P=(x1,y1), Q=(x2,y2), slope for doubling:
# implicit: 2y y' + y' = 3x^2 - 2x - 10 -> y' = (3x^2-2x-10)/(2y+1)
# Use sympy to compute 5-division polynomial via duplication/addition.
# Easier: brute force over rationals with small denominator? Use known: torsion Z/5.
# Compute division polynomial psi_5 for general Weierstrass a1=0,a2=-1,a3=1,a4=-10,a6=-20.
# Use sympy's division_polynomial? sympy has EllipticCurve? Not in sympy core.
# Compute multiples symbolically with tangent formulas.

def add(P, Q):
    if P is None: return Q
    if Q is None: return P
    x1,y1 = P; x2,y2 = Q
    if x1 == x2:
        if y1 + y2 + 1 == 0:  # y1 + y2 + a1(x1+x2) + a3 = 0 -> since a1=0,a3=1
            return None
        # tangent
        lam = (3*x1**2 - 2*x1 - 10) / (2*y1 + 1)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = sp.simplify(lam**2 - x1 - x2 + 1)  # for y^2 + a1xy + a3y = x^3 + a2x^2+...: x3 = lam^2 - a2 - x1 - x2 (a1=0)
    # y3 = -(lam + a1)x3 - nu - a3 with line y = lam x + nu
    nu = y1 - lam*x1
    y3 = sp.simplify(-(lam)*(x3) - nu - 1)
    return (x3, y3)

P = (x, y)
P2 = add(P, P)
P3 = add(P2, P)
P4 = add(P3, P)
P5 = add(P4, P)
print("2P:", P2)
print("3P:", P3)
print("4P:", P4)
# P5 should be O: x5 = ...; solve numerator of x5 = 0? P5 = O means denominator zero / x3...
# Instead solve 4P = -P: x(4P)=x, y(4P) = -y-1
print("4P = -P equations:")
print(sp.together(P4[0] - x))
print(sp.together(P4[1] + y + 1))
# find rational roots of numerator of x4 - x
num = sp.numer(sp.together(P4[0] - x))
print("factor num:", sp.factor(num))
