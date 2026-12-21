#!/usr/bin/env python3
"""
NT-1 cost arithmetic: Zhang P1 (finite-field Gaussian sums, 2612.01628 v2.4)
and Kiltz's complete-sum method (2612.03048v1) versus the fully-costed STNFS
ledger of Botrel (ePrint 2026/2831) for BN254 and BLS12-381.

Every number printed is either (a) a constant transcribed from a cited source
or (b) computed from those constants. Pure stdlib.

Run:  python3 costs.py
"""

import math

LN2 = math.log(2.0)
SQ6 = math.sqrt(6.0)

# ---------------------------------------------------------------------------
# 0. Curve constants (standard published parameters)
# ---------------------------------------------------------------------------
P_BN254 = 21888242871839275222246405745257275088696311157297823662689037894645226208583
R_BN254 = 21888242871839275222246405745257275088548364400416034343698204186575808495617
P_BLS = 4002409555221667393417789825735904156556882819939007885332058136124031650490837864442687629129015664037894272559787
R_BLS = 52435875175126190479447740508185965837690552500527637822603658699938581184513

# BN254 family check: p = 36u^4+36u^3+24u^2+6u+1, r = 36u^4+36u^3+18u^2+6u+1
_u = 4965661367192848881
assert P_BN254 == 36*_u**4 + 36*_u**3 + 24*_u**2 + 6*_u + 1
assert R_BN254 == 36*_u**4 + 36*_u**3 + 18*_u**2 + 6*_u + 1
assert P_BN254.bit_length() == 254 and R_BN254.bit_length() == 254
assert P_BLS.bit_length() == 381 and R_BLS.bit_length() == 255
# BN254: #E(F_p) = p + 1 - (6u^2+1) = r (cofactor 1), so Theorem 1.1's prime-order hypothesis holds
assert P_BN254 + 1 - (6 * _u**2 + 1) == R_BN254
# embedding degree 12: the smallest k >= 1 with r | p^k - 1 is k = 12 (so no proper subfield holds the r-torsion)
assert [k for k in range(1, 13) if pow(P_BN254, k, R_BN254) == 1] == [12]
assert [k for k in range(1, 13) if pow(P_BLS, k, R_BLS) == 1] == [12]

CURVES = {
    "BN254": dict(p=P_BN254, r=R_BN254),
    "BLS12-381": dict(p=P_BLS, r=R_BLS),
}

# ---------------------------------------------------------------------------
# 1. Botrel ePrint 2026/2831, Table 9 (complete-run ledgers, log2 units)
#    One unit = 20,000 retired scalar 64-bit ARM instructions.
#    Columns used: "BN254 (B=2^64)" = final; "BLS12 (final)".
#    Rows are in the order printed in Table 9.
# ---------------------------------------------------------------------------
LOG2_UNIT = math.log2(20000.0)  # 14.287712...

BOTREL_ROWS = [
    "Relation collection",
    "Replay lists / table build",
    "Linear algebra (matrix products)",
    "Block Wiedemann generator",
    "Two individual logarithms",
    "Splitting kept relations (ECM)",
    "Canonical a list & sort",
    "Schirokauer maps",
    "Other (band split, filter, FB, trees, verify)",
]

BOTREL = {
    "BN254": {
        "rows": [80.88, 75.64, 75.13, 72.46, 77.58, 73.19, 74.61, 75.56, 73.64],
        "total_units": 81.14,
        "total_ir": 95.43,
        "cells": 92.72,       # Table 8: cells V (log2)
        "ir_per_cell": 5.43,  # Table 8
        "B": 64.00,           # Table 8: smoothness bound log2 B
        "dim": 12,            # Table 8: 12D sieve, tower (6,2)
        "boot_units": 74.93, "dag_units": 77.33,  # Sec. 7.4
    },
    "BLS12-381": {
        "rows": [105.70, 102.54, 102.03, 95.76, 102.27, 99.63, 86.00, 84.00, 83.96],
        "total_units": 106.08,
        "total_ir": 120.36,
        "cells": 117.56,
        "ir_per_cell": 5.36,
        "B": 74.40,           # Table 8: B_f (B_g = 74.76); use B_f
        "dim": 16,            # Table 8: 16D sieve, tower (4,3)
        "boot_units": 100.96, "subtree_units": 101.52,  # Sec. 7.4
    },
}

# ---------------------------------------------------------------------------
# 2. Zhang P1 Theorem 1.1 (introduction.tex l.11-24; cost.tex)
#    n = ceil(log2 q), ell = log2 n, X = sqrt(n*ell)
#    log2 T <= 2*sqrt(6)*X + sqrt(6)*sqrt(n/ell)*log2(ell) + O(sqrt(n/ell))
# ---------------------------------------------------------------------------
def p1_bound(n_bits):
    n = math.ceil(n_bits)
    ell = math.log2(n)
    X = math.sqrt(n * ell)
    main = 2.0 * SQ6 * X
    second = SQ6 * math.sqrt(n / ell) * math.log2(ell)
    return dict(n=n, ell=ell, X=X, main=main, second=second, total=main + second)

def L_half_bits(n_bits, c):
    """Leading term log2 exp(c sqrt(ln q ln ln q)) for q = 2^n_bits."""
    lnq = n_bits * LN2
    return c * math.sqrt(lnq * math.log(lnq)) / LN2

def kiltz_integer_rule(n):
    """Kiltz 2612.03048v1 (2.1) and (1.2), D_* suppressed.
    n = 3 + ceil(log2 ell).  Cost Y^2 n^{d/2}; log2 = 2 log2 Y + (d/2) log2 n.
    Reproduces A1's 108.09 at n=259 (check below)."""
    a = math.ceil(math.sqrt(n))
    d = math.ceil(math.sqrt(4.0 * n / math.ceil(math.log2(n))))
    g = math.ceil(a / d)
    Arad = 2 ** math.ceil(n / (2.0 * a))
    B = Arad * Arad + 1
    log2Y = g * math.log2(B)
    return dict(a=a, d=d, g=g, Arad=Arad, B=B, log2Y=log2Y,
                bits=2.0 * log2Y + 0.5 * d * math.log2(n))

def zhang_ecdlp_integer_rule(n):
    """Zhang 2612.02490v1 parameter rule (as recorded in A1 Sec. 1):
    a=ceil(sqrt n), d=ceil(sqrt(12n/ceil(log2 n))), g=ceil(a/d),
    Arad=2^ceil(n/(2a)), B=Arad^2+1, Y=B^g; cost Y^6 n^{d/2}."""
    a = math.ceil(math.sqrt(n))
    d = math.ceil(math.sqrt(12.0 * n / math.ceil(math.log2(n))))
    g = math.ceil(a / d)
    Arad = 2 ** math.ceil(n / (2.0 * a))
    B = Arad * Arad + 1
    log2Y = g * math.log2(B)
    return dict(a=a, d=d, g=g, Arad=Arad, B=B, log2Y=log2Y,
                bits=6.0 * log2Y + 0.5 * d * math.log2(n))

# ---------------------------------------------------------------------------
# 3. Hypothetical finite-field analogue of Kiltz's constant (c=2 instead of
#    2*sqrt(6)): scale P1's main term by 2/(2*sqrt(6)) = 1/sqrt(6) and the
#    explicit second term by the same factor.  NOT an established algorithm.
# ---------------------------------------------------------------------------
def hypothetical_c2(n_bits):
    p = p1_bound(n_bits)
    s = 2.0 / (2.0 * SQ6)
    return dict(main=s * p["main"], second=s * p["second"],
                total=s * p["main"] + s * p["second"])

# ---------------------------------------------------------------------------
# 4. STNFS heuristic L[1/3] leading terms
# ---------------------------------------------------------------------------
def L_third_bits(n_bits, c):
    lnq = n_bits * LN2
    return c * (lnq ** (1.0 / 3.0)) * (math.log(lnq) ** (2.0 / 3.0)) / LN2

# ---------------------------------------------------------------------------
# output helpers
# ---------------------------------------------------------------------------
def hdr(s):
    print("\n" + "=" * 78)
    print(s)
    print("=" * 78)

def main():
    hdr("0. Unit conversion")
    print(f"log2(20000) = {LOG2_UNIT:.6f}  (1 unit = 20,000 scalar ARM instructions)")
    print(f"check: 2^81.14 units * 20000 = 2^{81.14 + LOG2_UNIT:.2f} Ir  (Botrel: 2^95.43)")

    # ---------------- Botrel ledger ----------------
    hdr("1. Botrel ePrint 2026/2831 Table 9: complete-run ledger (BN254 final, BLS12-381 final)")
    for name, d in BOTREL.items():
        rows = d["rows"]
        lin = sum(2.0 ** x for x in rows)
        print(f"\n{name}:  total {d['total_units']:.2f} units = 2^{d['total_ir']:.2f} Ir")
        print(f"  linear sum of rows = 2^{math.log2(lin):.2f} units "
              f"(Table 9 total {d['total_units']:.2f})")
        for lab, x in zip(BOTREL_ROWS, rows):
            share = 100.0 * 2.0 ** x / 2.0 ** math.log2(lin)
            print(f"    {lab:<46s} {x:6.2f} units = 2^{x + LOG2_UNIT:6.2f} Ir  share {share:5.1f}%")
        # free-descent ceiling: remove the 'Two individual logarithms' row (index 4)
        no_desc = lin - 2.0 ** rows[4]
        print(f"  free-descent ceiling: total would fall from 2^{math.log2(lin):.2f} to "
              f"2^{math.log2(no_desc):.2f} units  "
              f"(saving {math.log2(lin) - math.log2(no_desc):.3f} bits)")
        print(f"  descent row is {rows[4]:.2f} units = 2^{rows[4] + LOG2_UNIT:.2f} Ir; "
              f"relation-collection row {rows[0]:.2f} units = 2^{rows[0] + LOG2_UNIT:.2f} Ir")
        print(f"  cells V = 2^{d['cells']:.2f}; Ir/cell = {d['ir_per_cell']:.2f} "
              f"(= 2^{math.log2(d['ir_per_cell']):.2f}); "
              f"check cells*Ir/cell = 2^{d['cells'] + math.log2(d['ir_per_cell']):.2f} Ir")

    # ---------------- Zhang P1 ----------------
    hdr("2. Zhang P1 Theorem 1.1 (exact finite-n bound) on F_{p^d}, BN254 and BLS12-381")
    print("   log2 T <= 2*sqrt(6)*X + sqrt(6)*sqrt(n/ell)*log2(ell) + O(sqrt(n/ell)),")
    print("   n = ceil(log2 q), ell = log2 n, X = sqrt(n*ell).")
    for name, c in CURVES.items():
        log2p = math.log2(c["p"])
        print(f"\n{name}: log2 p = {log2p:.3f}, log2 p^12 = {12*log2p:.2f}, "
              f"log2 r = {math.log2(c['r']):.3f}")
        for d in (1, 2, 3, 4, 6, 12):
            b = p1_bound(d * log2p)
            print(f"  F_{{p^{d:<2d}}}: n={b['n']:5d} ell={b['ell']:.2f} X={b['X']:7.2f} "
                  f"main={b['main']:8.1f} second={b['second']:6.1f} total={b['total']:8.1f} bits")
        tot = BOTREL[name]["total_ir"]
        print(f"  vs STNFS total 2^{tot:.2f} Ir: F_p gap = "
              f"{p1_bound(log2p)['total'] - tot:+.1f} bits; "
              f"F_{{p^12}} gap = {p1_bound(12*log2p)['total'] - tot:+.1f} bits")

    # ---------------- Kiltz ----------------
    hdr("3. Kiltz 2612.03048v1 Theorem 1.1 on E(F_p) (group order r), D_* suppressed vs explicit")
    for name, c in CURVES.items():
        log2r = math.log2(c["r"])
        asym = L_half_bits(log2r, 2.0)
        ir = kiltz_integer_rule(3 + math.ceil(log2r))
        print(f"\n{name}: log2 r = {log2r:.3f}, n=3+ceil(log2 r)={3+math.ceil(log2r)}")
        print(f"  leading term (ln convention, Kiltz Remark 1.3): 2^{asym:.2f} bits")
        print(f"  integer rule (2.1)+(1.2), D_* suppressed: 2^{ir['bits']:.2f} bits "
              f"(a={ir['a']}, d={ir['d']}, g={ir['g']}, A_rad={ir['Arad']}, "
              f"log2 Y={ir['log2Y']:.3f})")
    print("\n  sanity vs A1-cost-model Sec. 0/1 (at n=259):")
    print(f"    Kiltz integer rule n=259 -> {kiltz_integer_rule(259)['bits']:.2f} bits (A1: 108.09)")
    print(f"    Zhang ECDLP integer rule n=259 -> {zhang_ecdlp_integer_rule(259)['bits']:.2f} bits (A1: 172.16)")
    print("  Zhang ECDLP sqrt(12) leading term at log2 r (BN254): "
          f"2^{L_half_bits(math.log2(R_BN254), math.sqrt(12.0)):.2f} bits")
    print("\n  explicit costs of the proof-described Kiltz algorithm (D_* made explicit):")
    print("    B2 Sec. 5 (n=259): work >= 2^508.74 bit ops, log2 D_* >= 400.65 (upper 16,991 bits)")
    print("    F7 Sec. 1.4 (n=259): work >= 2^1046.6 bit ops, log2 D_* >= 938.5")
    for label, val in (("B2", 508.74), ("F7", 1046.6)):
        print(f"    {label}: vs 2^95.43 Ir -> {val - 95.43:+.1f} bits; "
              f"vs 2^81.14 units -> {val - 81.14:+.1f} bits")

    # ---------------- hypothetical c=2 finite field ----------------
    hdr("4. Hypothetical finite-field analogue with Kiltz's constant c=2 (NOT established)")
    for name, c in CURVES.items():
        log2p = math.log2(c["p"])
        for d in (1, 12):
            h = hypothetical_c2(d * log2p)
            print(f"  {name} F_{{p^{d:<2d}}}: 2^{h['total']:.1f} bits "
                  f"(main {h['main']:.1f} + second {h['second']:.1f})")
        print(f"  {name}: hypothetical c=2 at F_p is {hypothetical_c2(log2p)['total'] - BOTREL[name]['total_ir']:+.1f} bits "
              f"vs STNFS 2^{BOTREL[name]['total_ir']:.2f}")

    # ---------------- thresholds ----------------
    hdr("5. What constant c would an L[1/2,c] algorithm need to beat the STNFS ledger?")
    for name, c in CURVES.items():
        log2p = math.log2(c["p"])
        for target in (95.43, 68.0):
            for d in (1, 12):
                n = d * log2p
                Xln = math.sqrt(n * LN2 * math.log(n * LN2)) / LN2
                print(f"  {name} F_{{p^{d:<2d}}} target 2^{target:.2f}: c_max = {target / Xln:.3f}")
        print(f"  (Zhang P1 uses c = 2*sqrt(6) = {2*SQ6:.3f}; Kiltz uses c = 2)")

    # ---------------- STNFS L[1/3] asymptotics ----------------
    hdr("6. STNFS heuristic L[1/3] leading terms and leading-term crossover")
    for name, c in CURVES.items():
        log2p = math.log2(c["p"])
        Q = 12 * log2p
        for cc, lab in ((1.526, "(32/9)^{1/3} STNFS"), (1.923, "(64/9)^{1/3} NFS")):
            print(f"  {name}: L_{{p^12}}[1/3, {cc:.3f}] {lab} = "
                  f"2^{L_third_bits(Q, cc):.2f} bits (ledger: 2^{BOTREL[name]['total_ir']:.2f})")
    # crossover of leading terms: 2*sqrt(ln r ln ln r) vs 1.526*(12 ln p)^{1/3}(ln(12 ln p))^{2/3}
    def kiltz_lead(lnp):
        return 2.0 * math.sqrt(lnp * math.log(lnp))
    def stnfs_lead(lnp):
        L = 12.0 * lnp
        return 1.526 * (L ** (1.0 / 3.0)) * (math.log(L) ** (2.0 / 3.0))
    lo, hi = 10.0, 1e6
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if kiltz_lead(mid) < stnfs_lead(mid):
            lo = mid
        else:
            hi = mid
    print(f"  leading-term crossover (r ~ p): ln p ~ {lo:.1f} -> p ~ 2^{lo/LN2:.1f}; "
          f"below it Kiltz's L[1/2,2] leading term is the smaller")

    # ---------------- box-Gauss optimistic cost ----------------
    hdr("7. Relation harvesting: hypothetical BoxGauss charge (HEURISTIC, not an algorithm)")
    print("   E3 (0.1): cost of a d-interval box sum = 2^{O(s+d loglog(n+4))} (1+log2(2L)+log2(n+2))^d n^{O(1)}.")
    print("   Charging it to the whole STNFS sieve region (s=d=dim, L = cube side of V points):")
    for name, c in BOTREL.items():
        d = c["dim"]; V = c["cells"]
        n = 3044 if name == "BN254" else 4569
        log2L = V / d                      # log2 side if the region were a cube of V points
        box = d * math.log2(log2L)         # log2 (log2 L)^d
        short = d * (1.0 + math.log2(math.log2(n)))  # log2 2^{s + d log2 log2 n}, s=d
        sieve = V + math.log2(c["ir_per_cell"])
        print(f"  {name}: d={d}, V=2^{V:.2f}, log2 L={log2L:.2f}, "
              f"box factor 2^{box:.1f}, short-box 2^{short:.1f}, "
              f"hypothetical total 2^{box + short:.1f} vs sieve 2^{sieve:.2f}")
        print(f"    -> even this hypothetical is at best a {sieve - (box + short):+.1f}-bit gain; "
              f"it counts rather than lists relations, and the predicate is not a box indicator")

    # ---------------- a 57-bit descent node ----------------
    hdr("8. Zhang P1 on a 57-bit descent-node residue field (moot: the log is already known)")
    b = p1_bound(57.0)
    print(f"  n=57: ell={b['ell']:.3f} X={b['X']:.2f} main={b['main']:.1f} "
          f"second={b['second']:.1f} total={b['total']:.1f} bits")
    print(f"  Pollard rho at 57 bits: 0.5*57 + log2(sqrt(pi/2)) = {0.5*57 + math.log2(math.sqrt(math.pi/2)):.2f} bits")

if __name__ == "__main__":
    main()
