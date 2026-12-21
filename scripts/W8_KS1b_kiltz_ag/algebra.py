#!/usr/bin/env python3
"""KS-1b -- algebraic checks of the Sec.4-Sec.15 spine that can be done
exactly (sympy / rational arithmetic):

  A1  Lemma 8.1   trace identity Tr(q(t) g(t)) = f'(a) g(a),  (t-a) q(t) = 0
  A2  (14.1)      L(t)^Q = L_+(t)^{Q+J} L_-(t)^J  mod t^{K1+1}
  A3  Sec.6       e_h = 4 e_{h-1} + 1,  k_h <= 4 k_{h-1} + C
  A4  Sec.11      (11.1) implies the stated C0 (ratio 9/4)
  A5  Sec.5.2     least eigenvalue N(a*-4i) > 0 for i <= 3 g0
  A6  Sec.6.1     C(w) exponents A_i(w) = 2w_i^2 - w_i sum w_j
  A7  Sec.15.1    H^{D1} m(B) is a polynomial after B_j = H_j/H
  A8  Sec.14.3    D2 = M + Emax + sum d_lambda W_lambda  (definition only)
"""
import random
import sympy as sp

ok = True
def check(name, cond):
    global ok
    print(("PASS " if cond else "FAIL ") + name)
    ok = ok and cond

T = sp.symbols("T")

# ---------------------------------------------------------------- A1 Lemma 8.1
print("== A1: Lemma 8.1 (trace identity) ==")
# (a) split case: f = prod (T - r_i) over Q, a = r_1
for deg in [2, 3, 4, 5]:
    for trial in range(3):
        roots = [sp.Rational(random.randint(-4, 4), random.randint(1, 3)) for _ in range(deg)]
        f = sp.expand(sp.prod([T - r for r in roots]))
        a = roots[0]
        q = sp.cancel((f - f.subs(T, a)) / (T - a))
        g = sum(sp.Rational(random.randint(-3, 3)) * T ** i for i in range(deg))
        # trace of multiplication by q(t)g(t) in Q[t]/(f): sum over roots
        tr = sum(sp.simplify((q * g).subs(T, r)) for r in roots)
        rhs = sp.simplify(sp.diff(f, T).subs(T, a) * g.subs(T, a))
        check(f"split deg={deg} trial={trial}: Tr(q g) = f'(a) g(a)", sp.simplify(tr - rhs) == 0)

# (b) non-split base ring: R = Q(sqrt 2), f = T^2 - 2, a = sqrt 2 in R
s2 = sp.sqrt(2)
f = T ** 2 - 2
a = s2
q = T + s2          # (f(T) - f(a))/(T - a) = (T^2 - 2)/(T - sqrt2)
check("(T - sqrt2)(T + sqrt2) = f(T) - f(a)", sp.expand((T - a) * q - (f - f.subs(T, a))) == 0)
g = sp.Rational(3, 5) * T + sp.Rational(1, 7)
# multiplication by q(t) g(t) in R[t]/(t^2-2), basis 1,t
def mult_matrix(h):
    # h is a polynomial in T with coefficients in R; reduce mod T^2 - 2
    hp = sp.Poly(sp.expand(h), T).rem(sp.Poly(T ** 2 - 2, T))
    c0 = sp.simplify(hp.coeff_monomial(1))
    c1 = sp.simplify(hp.coeff_monomial(T))
    # h*(1) = c0 + c1 t ; h*(t) = c0 t + c1 t^2 = 2 c1 + c0 t
    return sp.Matrix([[c0, 2 * c1], [c1, c0]])
M = mult_matrix(sp.expand(q * g))
tr = sp.simplify(M.trace())
rhs = sp.simplify(sp.diff(f, T).subs(T, a) * g.subs(T, a))
check("non-split: Tr(q g) = f'(a) g(a) in Q(sqrt2)[t]/(t^2-2)", sp.simplify(tr - rhs) == 0)
# (t - a) q(t) = 0 in the algebra
check("(t - a) q(t) = f(t) - f(a) = 0 in the algebra",
      sp.simplify(sp.expand((T - a) * q - (f - f.subs(T, a)))) == 0)

# ---------------------------------------------------------------- A2 (14.1)
print("\n== A2: (14.1) truncation identity ==")
t = sp.symbols("t")
for K1 in [4, 6]:
    for trial in range(4):
        coeffs = [sp.Rational(random.randint(-5, 5), random.randint(1, 4)) for _ in range(K1)]
        L = 1 + sum(coeffs[i] * t ** (i + 1) for i in range(K1))
        Q = random.randint(-4, 4)
        J = abs(Q) + 1 + random.randint(0, 2)
        Lp = sp.series(L, t, 0, K1 + 1).removeO()
        Linv = sp.series(1 / L, t, 0, K1 + 1).removeO()
        # L^Q  and  L_+^{Q+J} L_-^J  mod t^{K1+1}
        left = sp.series(L ** Q, t, 0, K1 + 1).removeO()
        right = sp.series(Lp ** (Q + J) * Linv ** J, t, 0, K1 + 1).removeO()
        diff = sp.expand(left - right)
        diff = sp.Poly(diff, t)
        zero_mod = all(diff.coeff_monomial(t ** k) == 0 for k in range(K1 + 1))
        check(f"K1={K1} Q={Q} J={J}: L^Q = L_+^{{Q+J}} L_-^J mod t^{{K1+1}}", zero_mod)

# ---------------------------------------------------------------- A3 Sec.6 recursion
print("\n== A3: Sec.6 recursion ==")
def e_rec(h):
    e = 1
    for _ in range(h):
        e = 4 * e + 1
    return e
check("e_h = 4 e_{h-1} + 1 = (4^{h+1}-1)/3", all(e_rec(h) == (4 ** (h + 1) - 1) // 3 for h in range(8)))
h = 40
k0 = 2 ** 440
C = 2 ** 442
# k_h <= 4 k_{h-1} + C  ->  k_h <= 4^h k0 + (4^h - 1)/3 C
import math
log2_kh = math.log2(4 ** h * k0 + (4 ** h - 1) / 3 * C)
print(f"h={h}: log2 k_h <= {log2_kh:.1f}  (B2: 524 with k0=2^440, C=2^442)")
check("log2 k_40 <= 525", log2_kh <= 525)

# ---------------------------------------------------------------- A4 Sec.11 constant
print("\n== A4: Sec.11 (11.1) -> C0 ==")
g0 = 4
for hprime, U in [(1, 1), (10, 100)]:
    k = 4 * hprime * U
    bound = sp.Rational(g0 * k, 12) * sp.Rational(4, 3) ** (g0 - 1)   # (11.1)
    C0 = sp.Rational(g0, 4) * sp.Rational(4, 3) ** g0 * U
    print(f"  h'={hprime} |U|={U}: (11.1) bound/h' = {float(bound / hprime):.4f}, C0 = {float(C0):.4f}")
    check(f"h'={hprime} |U|={U}: C0 h' >= (11.1) bound", sp.simplify(C0 * hprime - bound) >= 0)
    print(f"     ratio C0 h' / bound = {sp.simplify(C0*hprime/bound)}")
# the paper's intermediate: 'identity factor contributes at most g0 (4/3)^{g0} k/16'
k = 4 * hprime * U
mid = sp.Rational(g0, 16) * sp.Rational(4, 3) ** g0 * k
check("g0(4/3)^{g0} k/16 >= (11.1) bound", sp.simplify(mid - bound) >= 0)

# ---------------------------------------------------------------- A5 Sec.5.2
print("\n== A5: Sec.5.2 ampleness ==")
a_star, N = 49, 4
for i in range(1, 13):
    lam = N * (a_star - 4 * i)
    if lam <= 0:
        ok = False
print(f"  least eigenvalue N(a*-4i) at i=12: {N*(a_star-4*12)} > 0; a* = 4*3g0+1 = {4*3*4+1}")
check("a* = 49 > 4*3*g0 = 48", a_star > 4 * 3 * g0)

# ---------------------------------------------------------------- A6 Sec.6.1 exponents
print("\n== A6: Sec.6.1 exponent bookkeeping ==")
w = sp.symbols("w1:5")
for i in range(4):
    Ai = 2 * w[i] ** 2 - w[i] * sum(w)
    direct = w[i] ** 2 - sum(w[i] * w[j] for j in range(4) if j != i)
    check(f"i={i}: 2 w_i^2 - w_i sum_j w_j = w_i^2 - sum_{{j!=i}} w_i w_j",
          sp.simplify(Ai - direct) == 0)

# ---------------------------------------------------------------- A7 Sec.15.1 substitution
print("\n== A7: H^{D1} m(B) polynomial ==")
H, H1, om, xi = sp.symbols("H H1 om xi")
B1 = H1 / H
D1 = 3
m = B1 ** 2 * om * xi
expr = sp.simplify(sp.expand(H ** D1 * m))
check("H^3 * (B1^2 om xi) = H1^2 H om xi", sp.simplify(expr - H1 ** 2 * H * om * xi) == 0)

# ---------------------------------------------------------------- A8 Sec.14.3 D2
print("\n== A8: Sec.14.3 D2 ==")
print("  D2 = M + Emax + sum_lambda d_lambda W_lambda  (definition; no numeric claim)")

print("\nALL PASS" if ok else "\nSOME CHECKS FAILED")
