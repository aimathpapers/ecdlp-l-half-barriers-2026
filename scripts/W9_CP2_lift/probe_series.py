import sympy as sp

t = sp.symbols('t')
N = 12
a1, a2, a3, a4, a6 = 1, -1, 0, -10, -20
v = sp.Integer(0)
for k in range(24):
    v = sp.expand(t**3 + a1*t*v + a2*t**2*v + a3*v**2 + a4*t*v**2 + a6*v**3)
    v = sp.series(v, t, 0, N+4).removeO()
v = sp.series(v, t, 0, N+4).removeO()
print("v =", sp.series(v, t, 0, 9))
x = sp.series(t/v, t, 0, N).removeO()
y = sp.series(-1/v, t, 0, N).removeO()
print("x(t) =", sp.series(x, t, 0, 9))
print("y(t) =", sp.series(y, t, 0, 9))
den = sp.series(2*y + x, t, 0, N).removeO()
dx = sp.diff(x, t)
omega = sp.series(dx/den, t, 0, N).removeO()
print("omega =", sp.series(omega, t, 0, 12))
lam = sp.integrate(omega, t)
print("lambda =", sp.series(lam, t, 0, 12))
print("lam coeffs:", [sp.nsimplify(lam.coeff(t,i)) for i in range(1,10)])
