import sympy as sp
u = sp.symbols('u')
x = u**(-2) + 2/u + 4 + 5*u + 8*u**2 + u**3 + 7*u**4 - 11*u**5 + 10*u**6
y = -u**(-3) - 3*u**(-2) - 7/u - 13 - 17*u - 26*u**2 - 19*u**3 - 37*u**4 + 15*u**5 + 76*u**6
s = 2*y+1
a = [0,1,-2,-1,2,1,2,-2,0,-2,-2]
f = sum(a[n]*u**n for n in range(1, 11))
print("u x' - s f =", sp.series(sp.expand(u*sp.diff(x,u) - s*f), u, 0, 5))
print("curve =", sp.series(sp.expand(y**2 + y - (x**3 - x**2 - 10*x - 20)), u, 0, 5))
print("s^2 - R =", sp.series(sp.expand(s**2 - (4*x**3 - 4*x**2 - 40*x - 79)), u, 0, 5))
