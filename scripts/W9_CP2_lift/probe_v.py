import sympy as sp
t = sp.symbols('t')
N = 16
a1, a2, a3, a4, a6 = 1, -1, 0, -10, -20
v = sp.Integer(0)
for k in range(10):
    v = sp.expand(t**3 + a1*t*v + a2*t**2*v + a3*v**2 + a4*t*v**2 + a6*v**3)
    v = sp.series(v, t, 0, N+4).removeO()
    print(k, sp.series(v, t, 0, 9))
