#!/usr/bin/env python3
"""
NT-1 identity checks.  Pure stdlib.  Run: python3 checks.py

Each check re-derives, from the formulas quoted in the sources, a number used
in report.md; every assert must pass.
"""

import math

LN2 = math.log(2.0)
SQ6 = math.sqrt(6.0)

def p1_bound(n_bits):
    n = math.ceil(n_bits)
    ell = math.log2(n)
    X = math.sqrt(n * ell)
    return 2.0 * SQ6 * X + SQ6 * math.sqrt(n / ell) * math.log2(ell), X

def L_half_bits(n_bits, c):
    lnq = n_bits * LN2
    return c * math.sqrt(lnq * math.log(lnq)) / LN2

def kiltz_integer_rule(n):
    a = math.ceil(math.sqrt(n))
    d = math.ceil(math.sqrt(4.0 * n / math.ceil(math.log2(n))))
    g = math.ceil(a / d)
    Arad = 2 ** math.ceil(n / (2.0 * a))
    B = Arad * Arad + 1
    return 2.0 * g * math.log2(B) + 0.5 * d * math.log2(n), (a, d, g, Arad, B)

def zhang_ecdlp_integer_rule(n):
    a = math.ceil(math.sqrt(n))
    d = math.ceil(math.sqrt(12.0 * n / math.ceil(math.log2(n))))
    g = math.ceil(a / d)
    Arad = 2 ** math.ceil(n / (2.0 * a))
    B = Arad * Arad + 1
    return 6.0 * g * math.log2(B) + 0.5 * d * math.log2(n), (a, d, g, Arad, B)

ok = 0
def check(name, cond, detail=""):
    global ok
    assert cond, (name, detail)
    ok += 1
    print(f"PASS {name} {detail}")

# --- 0. curve structure ---
P_BN = 21888242871839275222246405745257275088696311157297823662689037894645226208583
R_BN = 21888242871839275222246405745257275088548364400416034343698204186575808495617
P_BL = 4002409555221667393417789825735904156556882819939007885332058136124031650490837864442687629129015664037894272559787
R_BL = 52435875175126190479447740508185965837690552500527637822603658699938581184513
_u = 4965661367192848881
check("BN254 #E(F_p) = p+1-(6u^2+1) = r (cofactor 1)",
      P_BN + 1 - (6 * _u**2 + 1) == R_BN)
check("BN254 embedding degree exactly 12",
      [k for k in range(1, 13) if pow(P_BN, k, R_BN) == 1] == [12])
check("BLS12-381 embedding degree exactly 12",
      [k for k in range(1, 13) if pow(P_BL, k, R_BL) == 1] == [12])

# --- 1. P1 exponent algebra (introduction.tex Table 1 / cost.tex l.44) ---
c = math.sqrt(8.0 / 3.0)
check("P1 max{6/c,4/c+3c/2}=2sqrt6 at c=sqrt(8/3)",
      abs(max(6.0 / c, 4.0 / c + 1.5 * c) - 2.0 * SQ6) < 1e-12,
      f"(= {max(6.0/c, 4.0/c+1.5*c):.6f}, 2sqrt6 = {2*SQ6:.6f})")
check("P1 6/c = 3sqrt6/2", abs(6.0 / c - 1.5 * SQ6) < 1e-12)
check("P1 3c/2 = sqrt6", abs(1.5 * c - SQ6) < 1e-12)

# --- 2. integer-rule leading terms reproduce A1-cost-model Sec. 0/1 ---
k259, kpar = kiltz_integer_rule(259)
check("Kiltz integer rule n=259 = 108.09 (A1)", abs(k259 - 108.09) < 0.02, f"(got {k259:.2f}, params {kpar})")
z259, zpar = zhang_ecdlp_integer_rule(259)
check("Zhang ECDLP integer rule n=259 = 172.16 (A1)", abs(z259 - 172.16) < 0.02, f"(got {z259:.2f}, params {zpar})")
check("Kiltz leading term at 256-bit order = 87.47 (A1)",
      abs(L_half_bits(256.0, 2.0) - 87.47) < 0.05, f"(got {L_half_bits(256.0, 2.0):.2f})")
check("Zhang ECDLP sqrt12 leading term at 256-bit order = 151.50 (A1)",
      abs(L_half_bits(256.0, math.sqrt(12.0)) - 151.50) < 0.05)

# --- 3. Botrel ledger arithmetic (Table 9, Table 8) ---
LOG2_UNIT = math.log2(20000.0)
check("log2(20000) = 14.287712", abs(LOG2_UNIT - 14.287712) < 1e-6)
check("2^81.14 units = 2^95.43 Ir", abs(81.14 + LOG2_UNIT - 95.43) < 0.01)
bn_rows = [80.88, 75.64, 75.13, 72.46, 77.58, 73.19, 74.61, 75.56, 73.64]
bl_rows = [105.70, 102.54, 102.03, 95.76, 102.27, 99.63, 86.00, 84.00, 83.96]
for name, rows, tot in (("BN254", bn_rows, 81.14), ("BLS12-381", bl_rows, 106.08)):
    lin = sum(2.0 ** x for x in rows)
    check(f"{name} rows sum to Table 9 total in linear units",
          abs(math.log2(lin) - tot) < 0.02, f"(sum 2^{math.log2(lin):.2f}, total 2^{tot:.2f})")
check("BN254 descent share 8.5% -> free-descent saving 0.128 bits",
      abs((81.14 - math.log2(sum(2.0 ** x for x in bn_rows) - 2.0 ** 77.58)) - 0.128) < 0.005)
check("BN254 cells*Ir/cell = 2^95.16 (Table 8: 92.72 + log2 5.43)",
      abs(92.72 + math.log2(5.43) - 95.16) < 0.02)
check("BLS12 cells*Ir/cell = 2^119.98",
      abs(117.56 + math.log2(5.36) - 119.98) < 0.02)
check("BLS12 descent share 7.1% -> free-descent saving 0.107 bits",
      abs((106.08 - math.log2(sum(2.0 ** x for x in bl_rows) - 2.0 ** 102.27)) - 0.107) < 0.005)

# --- 4. P1 at BN254 fields (report Table 2) ---
check("P1 F_{p^12} BN254 = 2^1059.8", abs(p1_bound(3043.16)[0] - 1059.8) < 0.5,
      f"(got {p1_bound(3043.16)[0]:.1f})")
check("P1 F_p BN254 = 2^262.1", abs(p1_bound(253.597)[0] - 262.1) < 0.5,
      f"(got {p1_bound(253.597)[0]:.1f})")
check("P1 F_{p^12} BLS12 = 2^1325.8", abs(p1_bound(4568.41)[0] - 1325.8) < 0.5,
      f"(got {p1_bound(4568.41)[0]:.1f})")
check("P1 F_p BLS12 = 2^330.6", abs(p1_bound(380.701)[0] - 330.6) < 0.5)

# --- 5. threshold constants ---
check("c_max at F_p (254b) for 2^95.43 = 2.194",
      abs(L_half_bits(253.597, 2.194) - 95.43) < 0.1)
check("c_max at F_{p^12} (3043b) for 2^95.43 = 0.521",
      abs(L_half_bits(3043.16, 0.521) - 95.43) < 0.1)

# --- 6. STNFS heuristic L[1/3] ---
def L_third_bits(n_bits, cc):
    lnq = n_bits * LN2
    return cc * (lnq ** (1.0 / 3.0)) * (math.log(lnq) ** (2.0 / 3.0)) / LN2
check("L_{p^12}[1/3,1.526] BN254 = 2^109.66", abs(L_third_bits(3043.16, 1.526) - 109.66) < 0.1)
check("L_{p^12}[1/3,1.526] BLS12 = 2^129.97", abs(L_third_bits(4568.41, 1.526) - 129.97) < 0.1)

# --- 7. hypothetical c=2 finite field ---
def hyp_c2(n_bits):
    p = p1_bound(n_bits)[0]
    s = 2.0 / (2.0 * SQ6)
    return s * p
check("hypothetical c=2 at F_p BN254 = 2^107.0", abs(hyp_c2(253.597) - 107.0) < 0.5,
      f"(got {hyp_c2(253.597):.1f})")
check("hypothetical c=2 at F_{p^12} BN254 = 2^432.7", abs(hyp_c2(3043.16) - 432.7) < 0.5)

# --- 8. Kiltz explicit lower bounds (B2 Sec. 5, F7 Sec. 1.4) ---
check("B2 lower bound 2^508.74 is +413.3 bits vs 2^95.43", abs(508.74 - 95.43 - 413.31) < 0.05)
check("F7 lower bound 2^1046.6 is +951.2 bits vs 2^95.43", abs(1046.6 - 95.43 - 951.17) < 0.05)

print(f"\n{ok} checks passed.")
