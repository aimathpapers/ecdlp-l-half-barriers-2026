#!/usr/bin/env python3
"""Hamdy-Moller (2000) §3.4-3.5 smoothness attack on class groups, optimised.

If h(-D) is B-smooth, the (p-1)-like procedure of Hamdy-Moller §3.4 computes
the order of a random element gamma by successively raising it to p_i^{e(p_i,B)}
for all primes p_i <= B; the cost is ~ q/ln 2 group operations where q is the
largest prime factor of ord(gamma), so <= B/ln 2 if h is B-smooth.  With
B = M^{1/u}, M = c0 * sqrt(|D|), c0 = 0.461559 (average class number), the
success probability is estimated in §3.5 as

        Pr[h B-smooth] <= rho(u) * ln ln M          (their (7)-(8)),

and the expected total work is  W = (B/ln2) / Pr[h B-smooth].

This script minimises ln W over u for a range of lambda = log2|D|, and compares
with the index-calculus formulas used in costs.py.  It also reproduces
Hamdy-Moller's numerical example (W_max = 2^42, u = 8, |D| >= 666 bits).
"""
import math
from dickman import rho

C0 = 0.461559          # Hamdy-Moller §3.5 / Cohen: average h ~ c0 sqrt|D|


def lnM_of(lam):
    return math.log(C0) + (lam / 2.0) * math.log(2)


def lnW(lam, u, use_lnln=True):
    """ln of the expected total work W = (B/ln2) / (rho(u) * ln ln M)."""
    lnM = lnM_of(lam)
    lnB = lnM / u
    val = lnB - math.log(math.log(2)) - math.log(rho(u))
    if use_lnln:
        val -= math.log(math.log(lnM))      # log of the factor (ln ln M)
    return val, lnB


def optimize(lam, use_lnln=True):
    best = None
    u = 1.02
    while u < 20.0:
        val, lnB = lnW(lam, u, use_lnln)
        if best is None or val < best[0]:
            best = (val, u, lnB)
        u += 0.005
    return best


def L_bits(lam, kappa):
    lnD = lam * math.log(2)
    return kappa * math.sqrt(lnD * math.log(lnD)) / math.log(2)


def main():
    print("== 1. optimised Hamdy-Moller smoothness attack (with the ln ln M factor) ==")
    print(" lambda   u*     B (bits)   ln W       log2 W   L[1/2,1]  L[1/2,sqrt2]  generic")
    for lam in (666, 1024, 1665, 1827, 2048, 3072, 3400, 4096, 6784):
        val, u, lnB = optimize(lam, True)
        print(f"{lam:7d} {u:6.2f} {lnB/math.log(2):10.1f} {val:10.2f} {val/math.log(2):9.2f}"
              f" {L_bits(lam,1.0):9.2f} {L_bits(lam,math.sqrt(2)):12.2f} {lam/4:8.1f}")

    print()
    print("== 2. same without the ln ln M factor (rho(u) only) ==")
    for lam in (666, 1024, 1827, 2048, 3072, 6784):
        val, u, lnB = optimize(lam, False)
        print(f"  lambda={lam:5d}: u*={u:5.2f} B=2^{lnB/math.log(2):6.1f} log2 W={val/math.log(2):8.2f}")

    print()
    print("== 3. reproduce Hamdy-Moller's example ==")
    # W_max = 2^42 group ops  <=>  B = 2^42 * ln 2 ;  u = 8 ; |D| >= 666 bits
    Wmax_bits = 42.0
    B_bits = Wmax_bits + math.log2(math.log(2))
    u = 8
    lam = 2 * u * B_bits                       # |D| = B^{2u} = 2^{2u B_bits}
    print(f"  W_max = 2^42 group ops  =>  B = 2^{B_bits:.2f}  (they quote 2^41.5)")
    print(f"  u = 8  =>  |D| = B^(2u) = 2^{lam:.1f}  (they quote >= 666 bits)")
    lnM = lnM_of(lam)
    Pr = rho(8) * math.log(lnM)
    print(f"  rho(8) = {rho(8):.4e} = 2^{math.log2(rho(8)):.2f};  ln ln M = {math.log(lnM):.3f}")
    print(f"  Pr <= rho(8)*ln ln M = 2^{math.log2(Pr):.2f}  (they need 2^-22)")
    print(f"  W = W_max/Pr = 2^{Wmax_bits - math.log2(Pr):.2f}  (they quote 2^64)")

    print()
    print("== 4. comparison with the corpus constants at lambda = 1024 ==")
    val, u, lnB = optimize(1024, True)
    print(f"  Hamdy-Moller optimum: 2^{val/math.log(2):.2f} bits (u={u:.2f}, B=2^{lnB/math.log(2):.1f})")
    print(f"  Jacobson empirical L[1/2,1]: 2^{L_bits(1024,1.0):.2f} bits")
    print(f"  Hafner-McCurley L[1/2,sqrt2]: 2^{L_bits(1024,math.sqrt(2)):.2f} bits")
    print(f"  corpus invariant-sampling (Z), thresholds granted: 2^{1.3489225*math.sqrt(512*9):.2f} bits")
    print(f"  generic rho: 2^{1024/4:.0f} bits")


if __name__ == "__main__":
    main()
