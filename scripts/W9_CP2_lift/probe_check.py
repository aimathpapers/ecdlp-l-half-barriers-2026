import sympy as sp
t = sp.symbols('t')
N = 14
a1, a2, a3, a4, a6 = 0, -1, 1, -10, -20
v = sp.Integer(0)
for k in range(30):
    v = sp.expand(t**3 + a1*t*v + a2*t**2*v + a3*v**2 + a4*t*v**2 + a6*v**3)
    v = sp.series(v, t, 0, N+4).removeO()
v = sp.series(v, t, 0, N+4).removeO()
x = sp.series(t/v, t, 0, N).removeO()
y = sp.series(-1/v, t, 0, N).removeO()
s = sp.series(2*y+1, t, 0, N).removeO()
R = sp.series(4*x**3 - 4*x**2 - 40*x - 79, t, 0, N).removeO()
print("v:", sp.series(v,t,0,10))
print("x:", sp.series(x,t,0,10))
print("y:", sp.series(y,t,0,10))
print("s^2-R:", sp.series(sp.expand(s**2 - R), t, 0, 8))
print("curve:", sp.series(sp.expand(y**2 + y - (x**3 - x**2 - 10*x - 20)), t, 0, 8))
# omega and lambda
den = sp.series(2*y + 1, t, 0, N).removeO()
omega = sp.series(sp.diff(x, t)/den, t, 0, N).removeO()
lam = sp.integrate(omega, t)
print("omega:", sp.series(omega,t,0,10))
print("lambda:", sp.series(lam,t,0,10))
