#!/usr/bin/env python3
"""JW-1 (retry): numeric sanity checks for joint-windows.md theorem constants.
Pure stdlib. Prints PASS/FAIL per check; used by report.md."""
import math
from fractions import Fraction

out = []
def log(s):
    print(s)
    out.append(s)

def even_ceil(x):
    a = math.ceil(x)
    return a if a % 2 == 0 else a + 1

# 1. T = A^2+1 bounds: W^{2/5} <= T <= 10 W^{2/5}
ok = True
for W in [2, 3, 5, 10, 100, 10**3, 10**6, 10**12]:
    A = even_ceil(W ** 0.2)
    T = A * A + 1
    ok &= (W ** 0.4 <= T <= 10 * W ** 0.4)
log(f"[1] T bounds W^(2/5)<=T<=10W^(2/5): {'PASS' if ok else 'FAIL'}")

# 2. eq (7)+(8): (4/3)mT^3 + 2mW^2/T^2 + (8/3)mT < 1400 m W^{6/5}
worst = 0.0
ok = True
for W in [2, 3, 5, 10, 100, 10**3, 10**6, 10**12]:
    A = even_ceil(W ** 0.2)
    T = A * A + 1
    for m in [1, 2, 10, 100]:
        H = math.floor(m * (4 * T) ** 2 / 12)
        lhs = Fraction(4, 3) * m * T ** 3 + Fraction(2 * m) * Fraction(W * W, T * T) + Fraction(8, 3) * m * T
        rhs = 1400 * m * W ** 1.2
        worst = max(worst, float(lhs) / rhs)
        ok &= (lhs < rhs) and (T * H <= Fraction(4, 3) * m * T ** 3)
log(f"[2] ||y'||^2 < 1400 m W^(6/5): {'PASS' if ok else 'FAIL'} (max ratio {worst:.4f})")
log(f"    1400 < 1600 (=40^2): {'PASS' if 1400 < 1600 else 'FAIL'}")

# 3. recursion W_{j+1}=ceil(40 W^{3/5}) from W0=2^B; l first with (3/5)^l log2 W0 <= 1
ok = True; worst = 0
for Bbits in [4, 8, 16, 32, 64, 128, 1024]:
    log2W = float(Bbits)                      # work with log2 to avoid overflow
    l = max(0, math.ceil(math.log(Bbits) / math.log(5 / 3)))
    for _ in range(l):
        log2W = math.log2(40 * 2 ** (0.6 * log2W) + 1)
    W = 2 ** log2W
    worst = max(worst, W)
    ok &= W <= 2 * 41 ** 2.5
log(f"[3] W_l <= 2*41^(5/2)={2*41**2.5:.0f}: {'PASS' if ok else 'FAIL'} (max {worst:.0f})")

# 4. Section 4 extrapolation constants
ok = True
for (M, b, d, NG) in [(10, 5, 3, 2**8), (64, 20, 10, 2**40), (132, 40, 30, 2**200)]:
    Lam = M + b + 5 * d + math.ceil(math.log2(NG)) + 32
    l0 = 1024 * Lam
    ok &= (math.log2(33) + b + 5 * d + (l0 + 1) * math.log2(129 / 131)) < -10 * Lam
    ok &= l0 * math.log2(258 * l0) - math.lgamma(l0 + 1) / math.log(2) < 10 * l0
log(f"[4] eq (14) 33*2^(b+5d)(129/131)^(l0+1)<2^(-10Lam): {'PASS' if ok else 'FAIL'}")
log(f"    129/131 < 2^(-1/64): {'PASS' if 129/131 < 2**(-1/64) else 'FAIL'}")
log(f"    log2((258l0)^l0/l0!) < 10 l0: {'PASS' if ok else 'FAIL'}")

# 5. Section 6 extrapolation constants
ok = True
for (P, b, d) in [(16*1024*100, 20, 10), (16*1024*2000, 40, 30)]:
    R = P + b + 20 * d + 32
    D = 8 * R; J = D * R
    B2 = 2 ** b * (8 * J) ** d
    l1 = 8 * (P + math.ceil(math.log2(B2)) + 32)
    A1 = 64 * J + 4 * l1
    ok &= l1 <= 64 * J                      # ensures l1/A1 <= 1/5 (Cauchy disk)
    ok &= 6 * math.pi * J / A1 < 1 / 3
    log2B2 = b + d * math.log2(8 * J)
    ok &= (1 + log2B2 + (l1 + 1) * math.log2(5 / 9)) < -P - 6
log(f"[5] eq (17) 2B2(5/9)^(l1+1)<2^(-P-6), disk |pi r t|<1/3, l1<=64J: {'PASS' if ok else 'FAIL'}")

# 6. Lemma 3 tail bounds, R >= 32 (compare log2)
ok = True
for R in [32, 64, 200, 10**4]:
    D = 8 * R; J = D * R
    ok &= (math.log2(32 * R) - math.pi * R * R / math.log(2)) < -2 * R
    ok &= (math.log2(4 * J + 1) - 2 * math.pi * R * R / math.log(2)) < -2 * R
log(f"[6] Lemma 3 tails < 2^(-2R) for R>=32: {'PASS' if ok else 'FAIL'}")

# 7. eq (19): A(1/P',r) = -1/(2P') sum_{k<P'} e(rk/(2P')) for odd r, 2P' > |r|
#    verify with exact rationals via real/imag of complex roots using high-precision float
import cmath
def e(x): return cmath.exp(2j * math.pi * x)
ok = True; maxdiff = 0.0
for Pp in [7, 11, 19, 64]:
    for r in [-17, -5, -1, 1, 3, 5, 17]:
        lhs = (1 / Pp) / (e(r / (2 * Pp)) - 1)
        rhs = -(1 / (2 * Pp)) * sum(e(r * k / (2 * Pp)) for k in range(Pp))
        maxdiff = max(maxdiff, abs(lhs - rhs))
        ok &= abs(lhs - rhs) < 1e-12
log(f"[7] eq (19) geometric identity (P'=7..64, r odd): {'PASS' if ok else 'FAIL'} (maxdiff {maxdiff:.2e})")

# 8. eq (18): weights omega_j = (-1)^(l1-j) P_j^l1/(j!(l1-j)!) and moment identities
def omega_check(l1):
    Pj = [64 * 8 * 100 * 100 + 4 * l1 + j for j in range(l1 + 1)]  # arbitrary A1
    om = [Fraction((-1) ** (l1 - j) * Pj[j] ** l1, math.factorial(j) * math.factorial(l1 - j))
          for j in range(l1 + 1)]
    okm = all(sum(om[j] * Fraction(1, Pj[j]) ** q for j in range(l1 + 1)) == (1 if q == 0 else 0)
              for q in range(l1 + 1))
    return okm, sum(abs(x) for x in om) <= Fraction(2 * (Pj[0] + l1)) ** l1
ok8 = all(all(omega_check(l1)) for l1 in [1, 2, 4, 8, 16])
log(f"[8] eq (18) omega formula + moments sum omega_j P_j^(-q)=delta_q0, |omega|_1 bound: {'PASS' if ok8 else 'FAIL'}")

# 9. final error budget (line 358) for a sample
M, b, d = 40, 20, 5
T0 = M + b + d + 32
NG = 2 ** 12
Lam = M + b + 5 * d + math.ceil(math.log2(NG)) + 32
l0 = 1024 * Lam
err = d * 2 ** (b - 4 * T0) + NG * (2 ** (-10 * Lam) + 2 ** (-6 * l0)) + 2 ** (-M - 2)
log(f"[9] line 358 final error {err:.3e} < 2^-M={2**-M:.3e}: {'PASS' if err < 2**-M else 'FAIL'}")

# 10. asymptotics: (2) with s=O(sqrt n), d=Theta(sqrt(n/log n)), log2 L=O(sqrt(n log n))
ok = True
prev = 1e9
for n in [10**6, 10**10, 10**16, 10**24]:
    s = math.sqrt(n); d = math.sqrt(n / math.log2(n)); log2L = math.sqrt(n * math.log2(n))
    # exponent of n in the prefactor (1+log2(2L)+log2(n+2))^d:
    expo = d * math.log2(1 + log2L + 1 + math.log2(n + 2)) / math.log2(n)
    # (expo/d - 1/2)*log2 n should be O(log log n) and -> small relative to log n
    delta = (expo / d - 0.5) * math.log2(n)
    ok &= delta <= 0.5 * math.log2(math.log2(n)) + 2.0
    # d loglog(n+4)/sqrt n -> 0
    ratio = d * math.log2(math.log2(n + 4)) / s
    ok &= ratio < prev
    prev = ratio
ok &= prev < 1.0
log(f"[10] substitution: (log L)^d = n^(1/2+o(1))^d, d loglog n = o(sqrt n): {'PASS' if ok else 'FAIL'} (ratio -> {prev:.3f}, decreasing)")

# 11. section 7 constants
c = math.sqrt(12)
log(f"[11] c=sqrt12: 6/c+c/2={6/c+c/2:.4f} (=2sqrt3={2*math.sqrt(3):.4f}), 10/c={10/c:.4f}, 12/c={12/c:.4f}: "
    f"{'PASS' if abs(6/c+c/2-2*math.sqrt(3))<1e-12 and 10/c < 2*math.sqrt(3) and abs(12/c-2*math.sqrt(3))<1e-12 else 'FAIL'}")

# 12. Lem 2 point count: e^{pi m} sum_{u in Z^m} e^{-pi||u||^2/W^2} <= (e^pi (1+W))^m
ok = True
for W in [1, 2, 10, 100]:
    theta = 1 + 2 * sum(math.exp(-math.pi * u * u / (W * W)) for u in range(1, 4000))
    ok &= theta <= 1 + W + 1e-9
log(f"[12] 1D theta <= 1+W (gives point count <= (e^pi(1+W))^m): {'PASS' if ok else 'FAIL'}")

log("ALL: " + ("PASS" if all("FAIL" not in s for s in out) else "SOME FAILED"))
with open(__file__.replace("checks.py", "checks.log"), "w") as f:
    f.write("\n".join(out) + "\n")
