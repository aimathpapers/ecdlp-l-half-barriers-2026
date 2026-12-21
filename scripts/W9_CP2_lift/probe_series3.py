import sympy as sp
t, u = sp.symbols('t u')
N = 16
a1, a2, a3, a4, a6 = 0, -1, 1, -10, -20
v = sp.Integer(0)
for k in range(40):
    v = sp.expand(t**3 + a1*t*v + a2*t**2*v + a3*v**2 + a4*t*v**2 + a6*v**3)
    v = sp.series(v, t, 0, N+4).removeO()
v = sp.series(v, t, 0, N+4).removeO()
x = sp.series(t/v, t, 0, N).removeO()
y = sp.series(-1/v, t, 0, N).removeO()
den = sp.series(2*y + 1, t, 0, N).removeO()
omega = sp.series(sp.diff(x, t)/den, t, 0, N).removeO()
lam = sp.integrate(omega, t)

def ap(p):
    cnt = 1
    for xx in range(p):
        rhs = (xx**3 - xx**2 - 10*xx - 20) % p
        d = (4*rhs + 1) % p
        if d == 0:
            cnt += 1
        else:
            cnt += 2 if pow(d, (p-1)//2, p) == 1 else 0
    return p + 1 - cnt

def an(n):
    if n == 1: return 1
    fac = sp.factorint(n)
    res = 1
    for p, e in fac.items():
        a = ap(p)
        if e == 1:
            res *= a
        else:
            x0, x1 = 1, a
            for k in range(2, e+1):
                x0, x1 = x1, a*x1 - p*x0
            res *= x1
    return res

F = sum(sp.Rational(an(n), n)*u**n for n in range(1, N+2))
F = sp.series(F, u, 0, N+2).removeO()
T = sp.symbols('T')
lamT = sp.series(lam.subs(t, T), T, 0, N+2).removeO()
tu = sp.Integer(0)
for it in range(N+2):
    tu = sp.series(F - (lamT.subs(T, tu) - tu), u, 0, N+2).removeO()
    tu = sp.expand(tu)
print("t(u):", sp.series(tu, u, 0, 12))
xc = sp.series(x.subs(t, tu), u, 0, N-3).removeO()
yc = sp.series(y.subs(t, tu), u, 0, N-3).removeO()
print("x_c:", sp.series(xc, u, 0, 11))
print("y_c:", sp.series(yc, u, 0, 11))
print("curve:", sp.series(sp.expand(yc**2 + yc - (xc**3 - xc**2 - 10*xc - 20)), u, 0, 7))
print("ode:", sp.series(sp.expand(u*sp.diff(xc,u) - (2*yc+1)*F.diff(u)*u), u, 0, 7))
