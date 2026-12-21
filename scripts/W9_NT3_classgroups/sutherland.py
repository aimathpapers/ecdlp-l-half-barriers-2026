#!/usr/bin/env python3
"""Numbers from Dobson-Galbraith-Smith, "Trustless unknown-order groups"
(arXiv:2211.16128v1, received 24 Aug 2026) on Sutherland's primorial-steps
algorithm, and the arithmetic of their parameter sizes.

Sutherland's algorithm (generic group, unknown order): O(M^{1/u}) time and
space, success probability >= G(1/u, 2/u) (semismooth probability), where M is
an upper bound on the order.  DGS §2 (Table 1) and §3.2:

  * G(1/20, 2/20) = 2.415504e-26 = 2^-85  => 85-bit security needs
    20*85 = 1700-bit group orders = 3400-bit discriminants.
  * u = 22.5 for 2^-100;  u = 26.5 for 2^-128.
  * (lambda, rho) = (128, 55): u = 15, 15*128 = 1920-bit group orders.
  * (128, 128): u = 26.5, 26.5*128 = 3392-bit group orders = 6784-bit
    discriminants.
  * 1665-bit discriminant ~ 833-bit order (Buchmann-Hamdy);
    1827-bit discriminant ~ 914-bit order (Biasse-Jacobson-Silvester);
    2048-bit discriminant ~ 1024-bit order.
  * at 1827 bits: probability of <128-bit security is >= 2^-14.3 (u = 914/128
    = 7.14); probability of <64-bit security is 2^-50 (u = 914/64 = 14.28).
"""
import math


def main():
    print("== 1. group order vs discriminant size ==")
    for D in (1665, 1827, 2048, 3400, 6784):
        print(f"  discriminant {D:5d} bits -> group order {D/2:7.1f} bits")

    print()
    print("== 2. u values and implied security ==")
    for rho_bits in (64, 128):
        u = 914 / rho_bits
        print(f"  1827-bit discriminant, <{rho_bits}-bit security: u = 914/{rho_bits} = {u:.3f}")
    print(f"  G(1/20,2/20) = 2.415504e-26 -> log2 = {math.log2(2.415504e-26):.2f}")
    print(f"  20*85 = {20*85} group bits -> {2*20*85} discriminant bits (DGS: 3400)")
    print(f"  u=22.5, 100-bit: 22.5*100 = {22.5*100} group bits -> {2*22.5*100:.0f} discriminant bits (DGS: 4500)")
    print(f"  u=15, 128-bit: 15*128 = {15*128} group bits (DGS: 1920)")
    print(f"  u=26.5, 128-bit: 26.5*128 = {26.5*128} group bits -> {2*26.5*128:.0f} discriminant bits (DGS: 3392 / 6784)")

    print()
    print("== 3. prose values quoted in DGS §2-§3.2 ==")
    print(f"  G(1/20,2/20) = 2.415504e-26 = 2^{math.log2(2.415504e-26):.2f}  (DGS §3.2, from Bach-Peralta)")
    print(f"  u=20 for 2^-85;  u=22.5 for 2^-100;  u=26.5 for 2^-128;  u=15 for 2^-55  (DGS §2)")
    print(f"  at 1827 bits: P(<128-bit security) >= 2^-14.3;  P(<64-bit security) = 2^-50  (DGS §3.2)")

    print()
    print("== 4. check: 1827-bit discriminant is '914-bit order' ==")
    print(f"  1827/2 = {1827/2}")
    print(f"  u for 128-bit security = 914/128 = {914/128:.4f}  (DGS: 7.1)")
    print(f"  u for 64-bit security  = 914/64  = {914/64:.4f}  (DGS: 14.3)")


if __name__ == "__main__":
    main()
