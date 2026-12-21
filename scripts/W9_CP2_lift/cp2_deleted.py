#!/usr/bin/env python3
"""CP-2 part (b): exact arithmetic of the deleted-point inequality at g_*."""
import math

N = 11
mu = N * (1 + 1//N) if False else 12
D = 13
H = 4*(D + mu + 1)*N*N
q = 2*1*3*N*(H+1)
# least prime = 1 mod q: we know 3322441 = 4q+1
ell = 3322441
assert (ell-1) % q == 0
assert all(ell % r for r in range(2, int(ell**0.5)+1))
M = ell*(ell*ell-1)
J = (N*ell)**3
g = 1 + J
R = J + M*H
# s least positive even with 3^{s/2} > 16(g+R+1)
s = 2
while 3**(s//2) <= 16*(g+R+1):
    s += 2
Q = 3**s
print("mu",mu,"H",H,"q",q,"ell",ell)
print("M",M,"J",J,"g",g,"R",R,"s",s)
print("log2 Q", Q.bit_length()-1, "log2 g", g.bit_length()-1, "log2 R", R.bit_length()-1)
# check Q+1 > (8g-2)*sqrt(Q)+2R exactly: square both sides of (Q+1-2R) > (8g-2)*sqrt(Q)
lhs = Q + 1 - 2*R
rhs_sq = (8*g - 2)**2 * Q
print("Q+1-2R > 0:", lhs > 0)
print("(Q+1-2R)^2 - (8g-2)^2 Q > 0:", lhs*lhs - rhs_sq > 0)
print("margin factor (Q+1)/((8g-2)sqrtQ+2R):", float(Q)/(float((8*g-2))*math.sqrt(float(Q))+2*float(R)))
