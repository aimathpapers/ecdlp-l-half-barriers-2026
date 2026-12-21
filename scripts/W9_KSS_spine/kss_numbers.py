#!/usr/bin/env python3
"""KSS-spine: true |B|, triple-sum tensor, section 15 grid, and parameter checks.
Pure stdlib. Every number in report.md comes from here."""
import math

def l2(x):
    return math.log2(x)

def row(name, x):
    print(f"{name:55s} {x!s:>28s}  log2={l2(x):.3f}")

b = 256          # N^{g0}, N=4, g0=4
g0 = 4
N = 4
delta = 6144
a = 49           # triple-sum degree
R = 4**12 * 132500**4
h0 = a**g0 * b
m = math.comb(a + b - 1, b - 1)

print("=== 1. section 5.2-5.3 triple-sum tensor ===")
row("R_triple = 4^12 * 132500^4", R)
row("b^4", b**4)
row("h^0(L^{a*}) = a*^4 * b", h0)
row("m = C(a*+b-1, b-1) (coordinate monomials)", m)
per_factor = R * b**4 * h0**3
literal = R * b**4 * m**3
row("|B|_triple per-factor basis", per_factor)
row("|B|_triple literal coordinate monomial", literal)
row("ratio literal/per-factor", literal // per_factor)

print()
print("=== 2. other |B| entries (KS1b 4.2) ===")
f_coeff = math.comb(delta + g0 + 1, g0 + 1) - 1
u_coeff = b * math.comb(delta + g0 + 1, g0 + 1)
B_add = b**4
row("f coefficients C(6149,5)-1", f_coeff)
row("u_j coefficients b*C(6149,5)", u_coeff)
row("B_add <= b^4", B_add)
print("sum f+u_j+B_add+F0 =", f_coeff + u_coeff + B_add + b)
print("log2 of that =", l2(f_coeff + u_coeff + B_add + b))
print("triple / (f+u_j) =", per_factor / (f_coeff + u_coeff + B_add + b))

print()
print("=== 3. section 15 grid (B2/KS1b) ===")
p = 70000
side_log2 = 570.92
grid_log2 = p * side_log2
print("B2 p =", p, " side log2 =", side_log2, " grid bits =", grid_log2, " log2 =", l2(grid_log2))
p2 = 67339
print("recount p =", p2, " grid bits =", p2 * side_log2)
# s=55, c_D=8, E1=1e4, h=40
s = 55
h = 40
cD = 8
log2_k0 = cD * s
log2_KP = 2 * (h + 1) + cD * s + 2
log2_E1 = math.log2(1e4)
log2_D1 = math.log2(2 * s) + 2 * log2_E1 + log2_KP
print("log2 k0 =", log2_k0, " log2 KP =", log2_KP, " log2 D1 =", log2_D1)
print("log2 deg Delta =", log2_D1 + math.log2(1 + s * s))
print("grid bits (p=67339, side=log2 degDelta+2) =", p2 * (log2_D1 + math.log2(1 + s * s) + 2))

print()
print("=== 4. monomial count C(D1+M, M) ===")
def log2_1p2(x):
    return (max(x, 0.0) + math.log2(1 + 2**(-abs(x))))
for name, M in [("per-factor |B|=7.14e64", per_factor), ("literal |B|=4.41e208", literal)]:
    log2M = l2(M)
    for log2D in [557.36]:
        log2C = M * log2_1p2(log2D - log2M) + (2**log2D) * log2_1p2(log2M - log2D)
        print(f"{name}, log2D1={log2D}: log2 C(D1+M,M) ~ 2^{l2(log2C):.1f} bits "
              f"(= {log2C:.3g})")
    for log2D in [177.6, 243.6]:
        log2C = M * log2_1p2(log2D - log2M) + (2**log2D) * log2_1p2(log2M - log2D)
        print(f"{name}, log2D1={log2D}: log2 C(D1+M,M) ~ 2^{l2(log2C):.1f} bits")

print()
print("=== 5. parameter counts ===")
print("G in GL_256:", 256 * 256)
print("tau symmetric 4x4:", 10)
print("forms l0..l4,l and omega: 7*256 =", 7 * 256)
print("xi: 1")
print("total:", 256 * 256 + 10 + 7 * 256 + 1)
print("B2 total 67339, difference:", 67339 - (256 * 256 + 10 + 7 * 256 + 1))
print("B2 70000, difference:", 70000 - 67339)

print()
print("=== 6. section 14.1 counts, N=4 vs N=ell^2 ===")
n = 259
ell_bits = 256
print("4^{220} log2 =", l2(4**220))
print("24^{55} log2 =", l2(24**55))
print("ell^{8*55} log2 =", 8 * 55 * ell_bits)
print("(24*ell^8)^55 log2 =", 55 * (l2(24) + 8 * ell_bits))
print("D_* core log2 =", 16991)
print("D_* full log2 =", 39981389)
print("grid with p=67339, side=570.92 bits =", 67339 * 570.92)
print("full total with p=67339 =", 16991 + 67339 * 570.92)
print("grid/(core+grid) with p=67339 =", (67339 * 570.92) / (16991 + 67339 * 570.92))
print("B2 full total 39981389; grid(67339)/B2full =", (67339 * 570.92) / 39981389)

print()
print("=== 7. a* alternatives ===")
for a_alt in [5, 9, 13, 49]:
    # det((a+1)I_3 + 11^T) = (a+4)*(a+1)^2
    det = (a_alt + 4) * (a_alt + 1)**2
    R_alt = 4**12 * det**4
    h0_alt = a_alt**g0 * b
    m_alt = math.comb(a_alt + b - 1, b - 1)
    pf = R_alt * b**4 * h0_alt**3
    lit = R_alt * b**4 * m_alt**3
    # 1-D tensor (g0=1, N=4, b1=4) and its fourth power
    R1 = 4**3 * det
    h01 = a_alt * 4
    one_d = R1 * 4**4 * h01**3
    # one_d is the 1-D triple-sum tensor on E (the Call-1 replacement: all four
    # factors are the same curve E); one_d**4 is only the identity check
    # R_triple(4-dim) = R_triple(1-dim)^4, NOT the cost after the replacement.
    print(f"a*={a_alt:2d}: det={det:8d} R_triple=2^{l2(R_alt):.2f} "
          f"|B|pf=2^{l2(pf):.1f} |B|lit=2^{l2(lit):.1f} "
          f"1-D=2^{l2(one_d):.1f} (replacement) 1-D^4=2^{l2(one_d**4):.1f} "
          f"match={one_d**4 == pf}")

print()
print("=== 8. rank-4 Tate expansion cost vs ell^2 ===")
for log2K in [178, 244, 557, 1844]:
    print(f"log2K={log2K}: K^2=2^{2*log2K}, K^4=2^{4*log2K}, ell^2=2^512")
