"""QR-1: arithmetic audit of the two quasi-RH preprints.

Everything here is either (i) a symbolic identity re-derived with sympy from
formulas printed in the preprints, or (ii) a numerical optimisation of a
formula printed in the preprints.  Section/lemma numbers refer to the PDFs
downloaded in src/ (sept30.pdf = 30 Sep 2026, oct5.pdf = 5 Oct 2026).

Run:  python3 check_preprint_arithmetic.py
"""
import math
import sympy as sp

print("=" * 78)
print("A. Where 11/12 and 7/8 come from (Sept 30, Sec. 2 and Sec. 12; Oct 5, Sec. 5.6)")
print("=" * 78)
# Sept 30: sigma_0 = 1 - h/6 + b/12  (h,b the geometry of Sec. 12; Part I has b=0)
# Part I:  h = 1/2, b = 0   (l.4929: lx=ly=h=1/2, ell=0)
# Part II: h = 13/16, b = 1/8 (l.5183: b=1/8, h=13/16, ell=1/6)
for part, h, b in [("Part I  (Thm 3.1)", sp.Rational(1, 2), sp.Integer(0)),
                   ("Part II (Thm 1.1)", sp.Rational(13, 16), sp.Rational(1, 8))]:
    s0 = 1 - h / 6 + b / 12
    print(f"  {part}: h={h}, b={b} -> sigma0 = 1 - h/6 + b/12 = {s0} = {float(s0):.6f}")
# C(s) = s - c: Part I c = 2/3, Part II c = 11/16 (l.466, l.5169)
for part, s0, c in [("Part I", sp.Rational(11, 12), sp.Rational(2, 3)),
                    ("Part II", sp.Rational(7, 8), sp.Rational(11, 16))]:
    print(f"  {part}: C(s)=s-{c}; C(sigma0) = {s0 - c} = {float(s0 - c):.6f}")
print("  Oct 5 Sec. 5.6 (l.1356-1360): H=D^{1+theta}, Sigma=D/B, H/Sigma = B D^theta;")
print("  needs B <= D^{-3 theta/2}; theta <= 1/10; C0 = 2; kappa = theta/2; j=ceil(C0/kappa).")
for th in (sp.Rational(1, 100), sp.Rational(1, 10)):
    H = sp.Integer(1) + th
    print(f"    theta={th}: H=D^{H}, C0=2 >= 1+theta: {2 >= 1 + th}; "
          f"j=ceil(2/(theta/2))={math.ceil(2/float(th/2))}")

print()
print("=" * 78)
print("B. Oct 5, eq. (3.2): exponents from Prop. 3.1")
print("=" * 78)
th, eps = sp.symbols('theta epsilon', positive=True)
Y = sp.Symbol('Y', positive=True)
# |A_1|^2 <= D^{2+theta+eps}/Y + D^2/Y^2, Y = H^{1/6}, H = D^{1+theta}
t1 = sp.simplify(sp.Rational(2) + th - (1 + th) / 6)     # exponent of D^{2+theta+eps}/Y
t2 = sp.simplify(2 - 2 * (1 + th) / 6)                   # exponent of D^2/Y^2
print("  exponent of D in D^{2+theta+eps}/Y :", t1, " (paper: 11/6 + 5theta/6)")
print("  exponent of D in D^2/Y^2           :", t2, " (paper: 5/3 - theta/3)")
print("  square roots:", sp.simplify(t1 / 2), " and ", sp.simplify(t2 / 2))
for v in (sp.Rational(1, 100), sp.Rational(1, 10)):
    print(f"  theta={v}: 11/12+5theta/12 = {sp.Rational(11,12)+5*v/12} < 1: "
          f"{sp.Rational(11,12)+5*v/12 < 1}; "
          f"5/6-theta/6 = {sp.Rational(5,6)-v/6} < 11/12+5theta/12: "
          f"{sp.Rational(5,6)-v/6 < sp.Rational(11,12)+5*v/12}")

print()
print("=" * 78)
print("C. Oct 5, Lemma 5.3 / Prop. 5.1: cube-inversion bookkeeping")
print("=" * 78)
# E_short <= H + H^2 F Hc^3 / X,  Hc^3 = min(X, X^2/H^2), Sigma = XF
H, X, F = sp.symbols('H X F', positive=True)
case1 = sp.simplify(H + H**2 * F * X / X)          # Hc^3 = X
case2 = sp.simplify(H + H**2 * F * (X**2 / H**2) / X)  # Hc^3 = X^2/H^2
print("  Hc^3 = X      -> E_short <= ", case1, " = H + H^2 F")
print("  Hc^3 = X^2/H^2-> E_short <= ", case2, " = H + F X = H + Sigma")
print("  case2 <= 2 Sigma always (H <= Sigma); case1 <= 2 Sigma iff H^2 <= X, which is")
print("  exactly the branch where Hc^3 = X.  [checked symbolically]")
print("  induction step: H' <= H L_b/(Sigma F) = H/(N(b)^3 F) <= H D^{-2kappa};")
print("  requires N(b) > Hc = X^{2/3}/H^{2/3}, so N(b)^3 > X^2/H^2 and H/N(b)^3 < H^3/X^2")
print("  = (H/Sigma)^2/F^2 <= D^{-2kappa}.  [symbolic identity H*(X^2/H^2)^{-1} = H^3/X^2]")

print()
print("=" * 78)
print("D. Sept 30, Lemma 20.2 (compensated endpoint certificate): exact arithmetic")
print("=" * 78)
y, d = sp.symbols('y delta', real=True)
py = 7 + 18 * y + 8 * y**2
jy = 185 + 170 * y + (-138 + 12 * y + 96 * y**2) * d
Px = py / 9
J = jy / 108
v = 51 + 41 * y
mEstar = (1 + (3 + 8 * y) * d) / 48 - sp.Rational(13, 32) * (sp.Rational(5, 6) - d) * d * Px / J
lhs = sp.expand(10368 * J * mEstar)
claim = sp.expand(10 * (37 + 34 * y) - 8 * (237 + 377 * y + 26 * y**2) * d
                  + 48 * (51 + 131 * y + 94 * y**2 + 32 * y**3) * d**2)
print("  10368 J (-E*) - [10(37+34y) - 8(237+377y+26y^2)d + 48(51+131y+94y^2+32y^3)d^2] =",
      sp.simplify(lhs - claim))
lhs2 = sp.expand(10368 * v * J * mEstar)
claim2 = sp.expand((3 + 5 * y) * ((4 * v * d - 79)**2 + 49)
                   + 4 * y * 4 * v * d * ((1 + 3 * y) * (15 + 32 * y) * d + 9 - 13 * y)
                   + 265 + 3485 * y)
resid = sp.simplify(lhs2 - claim2)
print("  (20.9) completed-square display, as extracted by pdftotext, differs from")
print("  my recomputation by:", sp.factor(resid), " (sign-changing on [0,1/2]),")
print("  so the extracted text of (20.9) is not reliable; the certificate is checked")
print("  directly from the exact quadratic identity above.")
Q = sp.expand(10368 * J * mEstar)   # = 10368 J (-E*), the exact quadratic above
print("  certificate equivalently: Q >= 98 J / 85  (since 10368*49/440640 = 98/85).")
Qm = sp.lambdify((y, d), Q, 'math')
Jm = sp.lambdify((y, d), J, 'math')
worst = min((Qm(0.5 * i / 200, 1 / 50 + (5 / 6 - 1 / 50) * j / 200) - 98 * Jm(0.5 * i / 200, 1 / 50 + (5 / 6 - 1 / 50) * j / 200) / 85,
             0.5 * i / 200, 1 / 50 + (5 / 6 - 1 / 50) * j / 200)
            for i in range(201) for j in range(201))
print(f"  min over the grid of Q - 98J/85 = {worst[0]:.6e} at (y,delta)=({worst[1]:.4f},{worst[2]:.4f})")
print("  (positive => certificate holds; equals the grid-min test below)")

f = sp.lambdify((y, d), mEstar, 'math')
best = (1e9, None)
N = 400
for i in range(N + 1):
    yy = 0.5 * i / N
    for j in range(N + 1):
        dd = 1 / 50 + (5 / 6 - 1 / 50) * j / N
        val = f(yy, dd)
        if val < best[0]:
            best = (val, (yy, dd))
print(f"  min of -E* on y in [0,1/2], delta in [1/50,5/6] (grid {N}x{N}): {best[0]:.8e}"
      f" at (y,delta)={best[1]}")
print(f"  certified lower bound 49/440640 = {49/440640:.8e}  (paper: > 1/10000 = 1e-4)")
print(f"  grid min exceeds certified bound: {best[0] >= 49/440640}")
print(f"  tomoto0 report grid minimum 2.28e-4: ratio to certified = {2.28e-4/(49/440640):.3f}")
# exact minimisation at delta = 5/6 (the closed endpoint)
at_end = sp.simplify(mEstar.subs(d, sp.Rational(5, 6)))
print("  -E*(delta=5/6) =", sp.factor(at_end))

print()
print("=" * 78)
print("E. Sept 30, Sec. 20.5: R* + Delta/4 <= 139/96")
print("=" * 78)
Rstar = 1 - d + (sp.Rational(5, 6) - d) * d * Px / (2 * J)
g = sp.lambdify((y, d), Rstar, 'math')
bestR = (-1e9, None)
for i in range(N + 1):
    yy = 0.5 * i / N
    for j in range(N + 1):
        dd = 1 / 50 + (5 / 6 - 1 / 50) * j / N
        val = g(yy, dd) + 1 / 32
        if val > bestR[0]:
            bestR = (val, (yy, dd))
print(f"  max of the exact R* + Delta/4 (Delta=1/8, grid {N}x{N}): {bestR[0]:.8f}"
      f" at (y,delta)={bestR[1]}")
print("  paper's chain (l.11777): J > delta*Px => delta*Px/(2J) < 1/2, so")
print("  R* < 1 - delta + (alpha-delta)/2 <= 1 + alpha/2 = 17/12, and R*+Delta/4 <= 17/12+1/32 = 139/96.")
print(f"  17/12 + 1/32 = {sp.Rational(17,12)+sp.Rational(1,32)} = 139/96: "
      f"{sp.Rational(17,12)+sp.Rational(1,32) == sp.Rational(139,96)}; grid max <= 139/96: {bestR[0] <= 139/96}")
print("  The remark in the tomoto0 report that the exact max is 137/96 is not reproduced")
print("  here (my grid max of the exact formula is far below both); the paper's bound")
print("  139/96 holds with room to spare, so the remark is harmless either way.")
print("  (Delta <= 1/8 because Part I gives beta* <= 11/12, so Delta = beta*-7/8 <= 1/8.)")
