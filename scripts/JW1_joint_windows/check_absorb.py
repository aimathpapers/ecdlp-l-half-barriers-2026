#!/usr/bin/env python3
"""JW-1 (part 3): does G6's eps = L0^4 e^{-W/12} absorb (7)'s O(.) constant?

(7) of auxiliary-orders.md sec.5 has error  O(W^2 log(3+|t|) Y^{-1/12}).
G6 uses eps = L0^4 e^{-W/12} (i.e. L0^4 Y^{-1/12}).  The constant is absorbed iff
   C * W^2 * log(3+|t|)  <<  L0^4   for the |t|-ranges used,
with |t| up to e^{W/48} in the first range (so log(3+|t|) <= W/48 + O(1)).

We evaluate log2 of both sides in the two G6 regimes (same parameters as
G6-polynomial-blocks/check_sec2.py).
"""
import math

C = 10 ** 8


def regime_main(L_bits):
    L = L_bits * math.log(2)
    l = math.log(L)
    w = C * l * l / math.log(l)
    k = (L - math.log(2)) / w
    W = (L - math.log(2)) / k
    return L, k, W


def regime_small(W):
    L0 = W
    k = math.floor(math.sqrt(L0 / math.log(L0)))
    Wp = (L0 - math.log(2)) / k
    return L0, k, Wp


def main():
    print("regime, L0, W, log2(W^2 log(3+|t|)), log2(L0^4), margin (bits)")
    for L_bits in [10 ** 9, 10 ** 12, 10 ** 15, 10 ** 18, 10 ** 24, 10 ** 40]:
        L0, k, W = regime_main(L_bits)
        if k < 2:
            continue
        lhs = math.log2(W * W * (W / 48.0 + 1.0))
        rhs = 4 * math.log2(L0)
        print(f"main  2^{L_bits}: L0=2^{math.log2(L0):.1f} W={W:.4g} "
              f"lhs={lhs:.1f} rhs={rhs:.1f} margin={rhs-lhs:.1f}")
    for l in [10, 20, 30, 40, 60, 100]:
        L0, k, W = regime_small(math.exp(l))
        lhs = math.log2(W * W * (W / 48.0 + 1.0))
        rhs = 4 * math.log2(L0)
        print(f"small l={l}: L0={L0:.4g} W={W:.4g} lhs={lhs:.1f} rhs={rhs:.1f} "
              f"margin={rhs-lhs:.1f}")


if __name__ == "__main__":
    main()
