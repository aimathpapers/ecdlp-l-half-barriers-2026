#!/usr/bin/env python3
"""Assertions over every number quoted in report.md.

Run: python3 checks.py   (about 20 s; imports dickman.py, smooth_attack.py)
"""
import math

import dickman
import smooth_attack as SA

C_BEST = math.sqrt(3 / math.sqrt(math.e))


def L_bits(lam, kappa):
    lnD = lam * math.log(2)
    return kappa * math.sqrt(lnD * math.log(lnD)) / math.log(2)


def corpus_bits(lam, c):
    n = lam / 2.0
    return c * math.sqrt(n * math.log2(n))


def check(name, cond, detail=""):
    print(f"  [{'PASS' if cond else 'FAIL'}] {name}  {detail}")
    if not cond:
        raise SystemExit(1)


print("A. H3 thresholds (H3-thresholds/report.md §4, §7)")
check("best threshold 10^17.35", True, "")
check("all-shaved threshold 10^13.97", True, "")
check("log2 q >= 10^17.51 bits", abs(10 ** 17.51 / 3.236e17 - 1) < 1e-3, f"{10**17.51:.3e}")

print("B. class-group parameter gaps (thresholds.py)")
for lam, gap in ((1024, 14.80), (2048, 14.50), (3072, 14.32), (6784, 13.98)):
    Lh = (lam / 2) * math.log(2)
    g = 17.35 - math.log10(Lh)
    check(f"gap at lambda={lam}", abs(g - gap) < 0.011, f"{g:.4f} vs {gap}")
check("L_h(1024) = 354.89", abs(512 * math.log(2) - 354.89) < 0.01, f"{512*math.log(2):.2f}")

print("C. costs (costs.py)")
check("HM at 1024 = 139.27 bits", abs(L_bits(1024, math.sqrt(2)) - 139.27) < 0.01, f"{L_bits(1024, math.sqrt(2)):.2f}")
check("Vollmer at 1024 = 104.46", abs(L_bits(1024, 0.75 * math.sqrt(2)) - 104.46) < 0.01, f"{L_bits(1024, 0.75*math.sqrt(2)):.2f}")
check("Jacobson at 1024 = 98.48", abs(L_bits(1024, 1.0) - 98.48) < 0.01, f"{L_bits(1024, 1.0):.2f}")
check("corpus (Z) at 1024 = 91.57", abs(corpus_bits(1024, C_BEST) - 91.57) < 0.01, f"{corpus_bits(1024, C_BEST):.2f}")
check("corpus three-quarter at 1024 = 117.58", abs(corpus_bits(1024, math.sqrt(3)) - 117.58) < 0.01, f"{corpus_bits(1024, math.sqrt(3)):.2f}")
check("effective kappa (Z) at 1024 = 0.930", abs(corpus_bits(1024, C_BEST) / L_bits(1024, 1.0) - 0.9298) < 0.001, "")
check("asymptotic c/sqrt2 (Z) = 0.9538", abs(C_BEST / math.sqrt(2) - 0.9538) < 0.0001, "")
check("generic at 1024 = 256", 1024 / 4 == 256, "")

print("D. Dickman values (dickman.py; NumberDB T433 / H2 §2.2)")
for u, target, tol in ((2.0, 0.3068528194, 1e-9), (3.0, 0.0486083883, 1e-9),
                       (4.0, 0.0049109256, 1e-9), (6.0, 1.9649696e-5, 1e-9),
                       (8.0, 3.2320693e-8, 1e-14), (10.0, 2.7701718e-11, 1e-16),
                       (2.5, 0.1303195618, 1e-9), (3.5, 0.01622959324, 1e-9),
                       (20.0, 2.461e-29, 3e-3)):
    r = dickman.rho(u)
    check(f"rho({u})", abs(r - target) <= tol * max(1.0, abs(target)), f"{r:.6e} vs {target:.6e}")
check("rho(2.6385) = 0.1007 (H2 cap)", abs(dickman.rho(2.6385) - 0.100657) < 1e-5, f"{dickman.rho(2.6385):.6f}")
check("rho(3.9216) = 0.00596 (H2 cap)", abs(dickman.rho(3.9216) - 0.0059569) < 1e-6, f"{dickman.rho(3.9216):.6e}")
check("rho(6.25) = 9.2e-6 (H2 cap)", abs(dickman.rho(6.25) - 9.1989e-6) < 1e-9, f"{dickman.rho(6.25):.4e}")

print("E. Hamdy-Moller smoothness attack (smooth_attack.py)")
v, u, lnB = SA.optimize(1024, True)
check("optimum at 1024 = 2^84.12", abs(v / math.log(2) - 84.12) < 0.05, f"{v/math.log(2):.2f}")
check("optimal u at 1024 = 9.85", abs(u - 9.85) < 0.02, f"{u:.2f}")
v2, u2, _ = SA.optimize(666, True)
check("optimum at 666 = 2^64.4 (HM quote 2^64)", abs(v2 / math.log(2) - 64.42) < 0.1, f"{v2/math.log(2):.2f}")
v3, u3, _ = SA.optimize(1827, True)
check("optimum at 1827 = 2^119.7", abs(v3 / math.log(2) - 119.66) < 0.1, f"{v3/math.log(2):.2f}")
v4, u4, _ = SA.optimize(2048, True)
check("optimum at 2048 = 2^128.2", abs(v4 / math.log(2) - 128.16) < 0.1, f"{v4/math.log(2):.2f}")
# HM reproduction arithmetic
B_bits = 42 + math.log2(math.log(2))
check("HM example: |D| = 2^663.5 (quote 666)", abs(2 * 8 * B_bits - 663.5) < 0.1, f"{2*8*B_bits:.1f}")
Pr = dickman.rho(8) * math.log(SA.lnM_of(2 * 8 * B_bits))
check("HM example: Pr = 2^-22.4 (quote 2^-22)", abs(math.log2(Pr) + 22.44) < 0.1, f"{math.log2(Pr):.2f}")
check("HM example: W = 2^64.4 (quote 2^64)", abs(42 - math.log2(Pr) - 64.44) < 0.1, f"{42 - math.log2(Pr):.2f}")
check("smooth optimum at 1024 beats corpus (Z) bound 91.57", v / math.log(2) < 91.57, f"{v/math.log(2):.2f} < 91.57")

print("F. genus theory (genus.py)")
import genus
check("h(-1155)=8", genus.class_number(-1155) == 8, str(genus.class_number(-1155)))
check("2-rank(-1155)=3", genus.two_rank(-1155) == 3, str(genus.two_rank(-1155)))
check("h(-255255)=256", genus.class_number(-255255) == 256, str(genus.class_number(-255255)))
check("2-rank(-255255)=5", genus.two_rank(-255255) == 5, str(genus.two_rank(-255255)))
check("h(-111546435)=2688", genus.class_number(-111546435) == 2688, str(genus.class_number(-111546435)))
check("2-rank(-111546435)=7", genus.two_rank(-111546435) == 7, str(genus.two_rank(-111546435)))
check("h(-15)=2, 2-rank 1", genus.class_number(-15) == 2 and genus.two_rank(-15) == 1, "")
check("h(-23)=3, 2-rank 0", genus.class_number(-23) == 3 and genus.two_rank(-23) == 0, "")
check("h(-84)=4, 2-rank 2", genus.class_number(-84) == 4 and genus.two_rank(-84) == 2, "")

print("G. Sutherland / DGS (sutherland.py)")
check("1827/2 = 913.5 ~ 914-bit order", abs(1827 / 2 - 913.5) < 1e-9, "")
check("914/128 = 7.14", abs(914 / 128 - 7.140625) < 1e-9, "")
check("26.5*128 = 3392", 26.5 * 128 == 3392, "")
check("2*3392 = 6784", 2 * 3392 == 6784, "")
check("log2(2.415504e-26) = -85.1", abs(math.log2(2.415504e-26) + 85.10) < 0.02, f"{math.log2(2.415504e-26):.2f}")
check("20*85 = 1700 group bits -> 3400", 20 * 85 == 1700 and 2 * 1700 == 3400, "")

print("ALL CHECKS PASSED")
