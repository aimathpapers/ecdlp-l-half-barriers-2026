#!/usr/bin/env python3
"""KS-1b -- arithmetic of the Kiltz Sec.15 specialization grid, and of the
terms that compete with it in the explicit D_* bound.

Sources (all from 2612.03048v1):
  Sec.4  line 372:  g0=4, N=4, b=N^g0, delta=g0! N^g0
  Sec.5.3 (5.4):    Jmax = N(delta + a* + g0 + 5),  m0 > g0! Jmax^g0
  Sec.7.1:          grid search in b and (g0+2)b coefficients
  Sec.8.1:          the structural list B (coefficients of f, u_j, two
                    addition tensors, F(0))
  Sec.9:            at most D_* monomials of degree <= D1 in B, omega, xi
  Sec.10.2:         all |GL_{2g0}(F_m0)| markings
  Sec.15.1:         grid side > deg Delta + deg(cleared eq), p parameters
  Sec.14.1:         N^{g0 s} chart tuples, (g0!)^s rank
B2 report Sec.3.6 / Sec.3.7:  p <= 70000, log2 deg Delta <= 568.92, side 570.92.

Every printed number is derived here from those formulas.
"""
import math

def log2(x):
    return math.log(x, 2)

def lchoose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)

def log2_choose(n, k):
    """log2 of C(n,k), n and k integers (possibly huge)."""
    return lchoose(n, k) / math.log(2)

# ---------------------------------------------------------------- parameters
g0, N = 4, 4
b = N ** g0                      # 256
delta = math.factorial(g0) * N ** g0   # 6144
a_star = 49                      # Sec.5.2
s = 55                           # 2gd+d at n=259 (B2 Sec.1)
n = 259
sqn = math.sqrt(n)

print("== Sec.4 / Sec.5 parameters ==")
print(f"g0={g0} N={N} b={b} delta={delta} a*={a_star} s={s}")
assert b == 256 and delta == 6144

# ranks of Sec.5.3
rank_add = (2 * N) ** (2 * g0)             # (2N)^{2g0}
M3 = [[(a_star + 1) * (1 if i == j else 0) + 1 for j in range(3)] for i in range(3)]
det3 = round(M3[0][0] * (M3[1][1] * M3[2][2] - M3[1][2] * M3[2][1])
             - M3[0][1] * (M3[1][0] * M3[2][2] - M3[1][2] * M3[2][0])
             + M3[0][2] * (M3[1][0] * M3[2][1] - M3[1][1] * M3[2][0]))
rank_triple = N ** (3 * g0) * det3 ** g0
print(f"rank of (5.1) space  (2N)^(2g0) = {rank_add} = 2^{log2(rank_add):.2f}")
print(f"det((a*+1)I3+11^T) = {det3};  rank of (5.3) space = {rank_triple} = 2^{log2(rank_triple):.2f}")

# ---------------------------------------------------------------- Sec.5.3 m0
Jmax = N * (delta + a_star + g0 + 5)
m0_min = math.factorial(g0) * Jmax ** g0
print("\n== Sec.5.3 (5.4) grid prime ==")
print(f"Jmax = N(delta+a*+g0+5) = {Jmax}")
print(f"m0 > g0! Jmax^g0 = {m0_min:.4e}  (log2 = {log2(m0_min):.2f})")
print(f"#A[m0] = m0^(2g0) >= 2^{8*log2(m0_min):.1f}   (a grid term the proof uses)")
print(f"log2|GL_8(F_m0)| ~ 64 log2(m0) = {64*log2(m0_min):.1f}  (Sec.10.2: all markings)")

# ---------------------------------------------------------------- Sec.15 grid
# B2's parameter list (B2 report Sec.3.6):
p_G = 256 * 256          # G in GL_256
p_tau = 10               # symmetric 4x4: 4 diagonal + 6 off-diagonal (d_a, beta_ac)
p_forms = 7 * 256        # l0..l4, l, omega : 7 forms x b coefficients
p_xi = 1
p_B2 = p_G + p_tau + p_forms + p_xi
print("\n== Sec.15.1 grid: parameter count ==")
print(f"G: 256^2 = {p_G};  tau/d,beta: {p_tau};  forms+omega: 7*256 = {p_forms};  xi: {p_xi}")
print(f"p = {p_B2}  (B2 used p <= 70000)")
print(f"if the c-th row of G is normalized by gamma=1: p = {p_B2-1}")

# B2's degree bound
log2_D1 = 557.36
log2_degDelta = log2_D1 + log2(1 + s * s)
side = log2_degDelta + 2          # B2: take 570.92
print("\n== Sec.15.1 degree and side ==")
print(f"log2 D1 = {log2_D1};  log2(1+s^2) = {log2(1+s*s):.2f};  log2 deg Delta = {log2_degDelta:.2f}")
print(f"log2(side) = {side:.2f}  (B2: 570.92)")
for p, name in [(70000, "B2 p=70000"), (p_B2, "recounted p"), (1000, "p=1000"), (16, "p=16")]:
    bits = p * side
    print(f"  {name:16s}: p*side = {bits:,.0f} bits = {bits/sqn:,.0f} sqrt(n)")

grid_bits_B2 = 70000 * side
core = 16991.0
full = core + grid_bits_B2
print(f"\nB2: grid = {grid_bits_B2:,.0f} bits; core = {core:,.0f}; full = {full:,.0f}")
print(f"grid / full = {100*grid_bits_B2/full:.4f} %   (B2 says 99.96 %)")
print(f"recounted p: grid = {p_B2*side:,.0f} bits, {100*p_B2*side/(core+p_B2*side):.4f} % of full")

# ---------------------------------------------------------------- the unknown vector
# Sec.8.1: B = coeffs of f (other than the leading one), coeffs of the u_j,
# the two addition tensors, F(0).
n_f = math.comb(delta + g0 + 1, g0 + 1) - 1        # f: degree delta in (y1..y4,T)
n_uj = b * (math.comb(delta + g0 + 1, g0 + 1))      # u_j: b ambient coordinate forms
n_add = b ** 4                                      # two addition tensors <= b^4 each
n_F0 = b
B_f_only = n_f
B_full = n_f + n_uj + n_add + n_F0
print("\n== Sec.8.1 the structural list B ==")
print(f"coeffs of f alone: C(delta+5,5)-1 = C({delta+5},5)-1 = {n_f:.4e}  (log2 {log2(n_f):.1f})")
print(f"coeffs of u_j (b={b} forms): {n_uj:.4e}")
print(f"B_add <= b^4 = {n_add:.3e};  F(0): {n_F0}")
print(f"|B| >= {B_f_only:.4e} (f alone);  |B| ~ {B_full:.4e}  (log2 {log2(B_full):.1f})")

# number of monomials of degree <= D1 in M variables
def log2_monomials(M, D):
    """log2 C(D+M, M) with D = 2^log2D, M integer."""
    # lgamma overflows for D = 2^557; use the asymptotic
    # log C(D+M,M) ~ M*log(D/M) + M  (D >> M)
    return (M * (log2_D1 - log2(M)) + M * math.log2(math.e))

M_B = B_full + b + 1
M_f = B_f_only + b + 1
M_par = p_B2 + 1     # if R were a polynomial in the parameters only
print("\n== Sec.9: 'at most D_* monomials of degree <= D1 in B, omega, xi' ==")
print(f"M = |B|+b+1 = {M_B:.4e}:  log2 #monomials ~ {log2_monomials(M_B, None):.3e} bits")
print(f"M = |B_f|+b+1 = {M_f:.4e}: log2 #monomials ~ {log2_monomials(M_f, None):.3e} bits")
print(f"M = p+1 = {M_par} (parameter ring): log2 #monomials ~ {log2_monomials(M_par, None):,.0f} bits")
print(f"ratio monomials(B_full) / grid(B2) = {log2_monomials(M_B, None)/grid_bits_B2:.3e}")
print(f"ratio monomials(parameter ring) / grid(B2) = {log2_monomials(M_par, None)/grid_bits_B2:.3f}")

# the threshold |B| at which the monomial count equals the grid
lo, hi = 1, 10**6
for _ in range(200):
    mid = (lo + hi) // 2
    if log2_monomials(mid + b + 1, None) < grid_bits_B2:
        lo = mid
    else:
        hi = mid
print(f"monomial count exceeds the grid once |B| > ~{lo:,}")

# ---------------------------------------------------------------- Sec.7.1 search
print("\n== Sec.7.1 deterministic search (omitted by B2) ==")
print(f"omega: b = {b} coefficients; projection tuple: (g0+2)b = {(g0+2)*b} coefficients")
print(f"certificate degree 'O(1+s)' (Sec.7) = {1+s}: side^{{1536}} = 2^{(g0+2)*b*log2(1+s):,.0f}")
print(f"certificate degree D_* (Sec.7.1): side^{{1536}} = 2^{(g0+2)*b*log2_D1:,.0f}")
print(f"omega only, degree O(1+s): 2^{b*log2(1+s):,.0f};  degree D_*: 2^{b*log2_D1:,.0f}")

# ---------------------------------------------------------------- Sec.14.1 counts
print("\n== Sec.14.1 chart tuples and trace rank (N=4) ==")
print(f"N^(g0 s) = 4^220 = 2^{g0*s*log2(N):.0f};  (g0!)^s = 24^55 = 2^{s*log2(24):.0f}")
print(f"with the application's level N=l^2: N^(g0 s) = l^(8s) = 2^{8*s*256:.0f} at n=259")
print(f"   (vs D_* = 2^16991: exceeds it by 2^{8*s*256-16991:,})")
print(f"delta^s = 6144^55 = 2^{s*log2(delta):.0f};  with level l^2: (24 l^8)^s = 2^{s*(log2(24)+2048):.0f}")

# ---------------------------------------------------------------- supplementary ledger
print("\n== supplementary terms of the proof (not in B2's table) ==")
L0 = N * m0_min ** 2
log2_L0 = log2(L0)
# |U| <= 4 (Fourier) * 2L0 (scalars) * L0^{2 g0} (translations x characters)
log2_U = 2 + log2(2 * L0) + 2 * g0 * log2_L0
log2_C0 = log2(g0 * (4 / 3) ** g0 / 4) + log2_U
log2_K0 = log2(2) + log2_L0 + log2_C0 + 1.4427 + log2_D1
print(f"L0 = N m0^2 = {L0:.3e}  (log2 {log2_L0:.1f})")
print(f"|U| <= 4 * 2L0 * L0^(2g0) : log2 <= {log2_U:.0f}")
print(f"log2 C0 <= {log2_C0:.0f};  log2 K0 = log2(2 L0 C0 e D1) <= {log2_K0:.0f}")
print(f"#equations of (15.1) ~ |GL_8| * (K0+1) * #grid : log2 = "
      f"{64*log2(m0_min) + log2_K0 + grid_bits_B2:,.0f}")

# ---------------------------------------------------------------- sensitivity
print("\n== sensitivity of the grid ==")
for log2_D in [500, 520, 557.36, 600, 640]:
    d = log2_D + log2(1 + s * s) + 2
    print(f"  log2 D1 = {log2_D:7.2f} -> grid(70000) = {70000*d:,.0f} bits")
