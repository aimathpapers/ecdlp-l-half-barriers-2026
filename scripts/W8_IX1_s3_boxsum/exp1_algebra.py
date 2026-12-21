#!/usr/bin/env python3
"""IX-1 exp1: verify the algebraic claims of the brief.

(1) S_3(x1,x2,x3) is biquadratic in (x1,x2) and degree 2 in (e1,e2).
(2) Its quadratic part in (e1,e2) is (x3 e1 - e2)^2  -- rank 1.
(3) disc_{x3} S_3 = 16 f(x1) f(x2),  disc_{x2} S_3 = 16 f(x1) f(x3).
(4) u = x3 e1 - e2  gives  S_3 = u^2 + (4x3^2+2A)u - 4 f(x3) e1 + (A^2-4B x3).
(5) With x3=x_R on E (f(x_R) != 0), S_3(x1,x2,x_R)=0 forces x1,x2 on E:
    curve membership is redundant on the relation set.
(6) S_4 has degree 4 in each x_i, so it is NOT quadratic in (e1,e2,e3).
"""
import random

import sympy as sp

import common as C

x1, x2, x3, x4, A, B = sp.symbols('x1 x2 x3 x4 A B')
e1, e2, e3 = sp.symbols('e1 e2 e3')

S3 = ((x1 - x2) ** 2 * x3 ** 2
      - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3
      + (x1 * x2 - A) ** 2 - 4 * B * (x1 + x2))

claimed = ((e1 ** 2 - 4 * e2) * x3 ** 2
           - 2 * (e1 * e2 + A * e1 + 2 * B) * x3
           + (e2 - A) ** 2 - 4 * B * e1)

print("== (1) identity and degrees ==")
print("S3 - claimed(e1=x1+x2,e2=x1x2) =", sp.expand(S3 - claimed.subs({e1: x1 + x2, e2: x1 * x2})))
T = (x1 * x2 + x1 * x3 + x2 * x3 - A) ** 2 - 4 * (x1 + x2 + x3) * (x1 * x2 * x3 + B)
print("collinearity form T - S3 =", sp.expand(T - S3),
      " (T = 0 is the three-point collinearity condition)")
print("deg_x1 =", sp.degree(S3, x1), " deg_x2 =", sp.degree(S3, x2))
print("total degree in (e1,e2) =", sp.Poly(sp.expand(claimed), e1, e2).total_degree())
print("expanded in (e1,e2):", sp.expand(claimed))

print("\n== (2) quadratic part ==")
exp_e = sp.expand(claimed)
quad = (exp_e.coeff(e1, 2) * e1 ** 2 + exp_e.coeff(e1 * e2) * e1 * e2
        + exp_e.coeff(e2, 2) * e2 ** 2)
print("quadratic part =", sp.factor(quad))
M = sp.Matrix([[exp_e.coeff(e1, 2), exp_e.coeff(e1 * e2) / 2],
               [exp_e.coeff(e1 * e2) / 2, exp_e.coeff(e2, 2)]])
print("M =", M, " det =", sp.factor(M.det()), " rank =", M.rank())

print("\n== (3) discriminants ==")
print("disc_{x3} S3 =", sp.factor(sp.discriminant(S3, x3)))
print("disc_{x2} S3 =", sp.factor(sp.discriminant(S3, x2)))

print("\n== (4) u-parametrisation ==")
u = sp.symbols('u')
u_sub = u - (x3 * e1 - e2)  # placeholder
expr = sp.expand(claimed)
expr_u = sp.expand(expr.subs(e2, x3 * e1 - u))
target = sp.expand(u ** 2 + (4 * x3 ** 2 + 2 * A) * u - 4 * (x3 ** 3 + A * x3 + B) * e1 + (A ** 2 - 4 * B * x3))
print("S3(e1, x3 e1 - u, x3) - target =", sp.simplify(expr_u - target))

s, e2s = sp.symbols('s e2s')
quart = sp.expand(expr.subs(e2, (e1 ** 2 - s ** 2) / 4))
print("after e2=(e1^2-s^2)/4: total degree in (e1,s) =",
      sp.Poly(quart, e1, s).total_degree(),
      " (terms of degree 4 present:", any(m[0] + m[1] == 4 for m in sp.Poly(quart, e1, s).monoms()), ")")
print("S3 in (x1,x2): total degree =", sp.Poly(S3, x1, x2).total_degree(),
      " (biquadratic, but not jointly quadratic)")

print("\n== (5) curve membership is redundant on S3=0 (numerical) ==")
for p, Aa, Bb in [(101, 2, 3), (1009, 3, 5), (1009, 17, 29)]:
    xs_all = C.curve_xs(p, Aa, Bb)
    xs_nontors = [x for x in xs_all if C.f(x, Aa, Bb, p) != 0]
    tors = [x for x in xs_all if C.f(x, Aa, Bb, p) == 0]
    xs_set = set(xs_all)
    for label, targets in [("f(xR)!=0", xs_nontors[:60]), ("f(xR)==0 (2-torsion)", tors)]:
        bad = 0
        total_triples = 0
        for xR in targets:
            for xa in range(p):
                # solutions x2 of S3(xa,x2,xR)=0
                a = (xR - xa) ** 2 % p
                b = (-2 * xa * xR * xR - 2 * xR * (xa * xa + Aa) - 2 * Aa * xa - 4 * Bb) % p
                c = (xa * xa * xR * xR - 2 * (Aa * xa + 2 * Bb) * xR + Aa * Aa - 4 * Bb * xa) % p
                if a == 0:
                    if b != 0:
                        roots = [(-c * pow(b, p - 2, p)) % p]
                    elif c == 0:
                        roots = list(range(p))
                    else:
                        roots = []
                else:
                    disc = (b * b - 4 * a * c) % p
                    s = C.sqrt_mod(disc, p)
                    if s is None:
                        roots = []
                    else:
                        inv2a = pow(2 * a, p - 2, p)
                        roots = [(-b + s) * inv2a % p, (-b - s) * inv2a % p]
                for xb in roots:
                    total_triples += 1
                    if xa not in xs_set or xb not in xs_set:
                        bad += 1
        print(f"p={p} A={Aa} B={Bb} [{label}] #targets={len(targets)}: "
              f"triples={total_triples}, with an off-curve x1 or x2={bad}")

print("\n== (5b) off-curve x1 has no partner when xR on E ==")
p, Aa, Bb = 1009, 3, 5
xs = set(C.curve_xs(p, Aa, Bb))
off = [x for x in range(p) if x not in xs]
cnt = 0
for xR in list(xs)[:30]:
    for xa in off[:200]:
        for xb in range(p):
            if C.S3(xa, xb, xR, Aa, Bb, p) == 0:
                cnt += 1
print("solutions with xR on E and x1 off E:", cnt)

print("\n== (6) S4 is degree 4 in each variable (not quadratic in e's) ==")
X = sp.symbols('X')
S3a = S3.subs({x3: X})
S3b = ((x3 - x4) ** 2 * X ** 2
       - 2 * ((x3 + x4) * (x3 * x4 + A) + 2 * B) * X
       + (x3 * x4 - A) ** 2 - 4 * B * (x3 + x4))
# resultant in X; use the standard recursion S4 = Res_X(S3(x1,x2,X), S3(x3,x4,X))
res = sp.resultant(sp.Poly(S3a, X), sp.Poly(S3b, X), X)
print("deg_x1(S4) =", sp.degree(res, x1), " deg_x2 =", sp.degree(res, x2),
      " deg_x3 =", sp.degree(res, x3), " deg_x4 =", sp.degree(res, x4))
print("=> a symmetric polynomial quadratic in (e1,e2,e3) would have degree <=2 in "
      "each xi (e1,e2,e3 have xi-degrees 1,1,1 and products e_i e_j have xi-degree "
      "<=2); S4 has degree 4 in each xi, so it is NOT quadratic in (e1,e2,e3).")

print("\n== (7) direct numerical check of S3 vs group law on a tiny curve ==")
p, Aa, Bb = 101, 2, 3
pts = C.curve_points(p, Aa, Bb)
byx = {}
for (xx, yy) in pts:
    byx.setdefault(xx, []).append((xx, yy))
mismatch = 0
checked = 0
for xR in list(byx)[:20]:
    R = byx[xR][0]
    for (x1p, y1p) in pts:
        for sgn in (1, -1):
            # x(P1 + sgn*R)
            if sgn == 1:
                Q = C.ec_add((x1p, y1p), R, Aa, p)
            else:
                Q = C.ec_add((x1p, y1p), (R[0], (-R[1]) % p), Aa, p)
            if Q is None:
                continue
            x2p = Q[0]
            checked += 1
            if C.S3(x1p, x2p, xR, Aa, Bb, p) != 0:
                mismatch += 1
print(f"p={p} curve y^2=x^3+{Aa}x+{Bb}: group-law pairs checked={checked}, "
      f"S3 nonzero={mismatch}")
