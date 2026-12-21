#!/usr/bin/env python3
"""BG-TN: exponent comparison Kiltz vs the Akshima et al. (2026/3187) BTN bound.

Kiltz's leading cost:            2^{2 X_n},  X_n = sqrt(n log2 n)
BTN contraction on O(n) edges:   2^{O(n / sqrt(log2 n))}
(the BTN theorem is 2^{O(s/sqrt(log s))} with s = Theta(n) edges).
Ratio of exponents = (n/sqrt(L)) / (2 sqrt(n L)) = sqrt(n)/(2 L), L = log2 n;
they cross at n = 4 (log2 n)^2, i.e. n = 256.
"""
import json
import math


def main():
    rows = []
    for n in [16, 64, 259, 2 ** 16, 2 ** 24, 2 ** 64]:
        L = math.log2(n)
        kiltz = 2 * math.sqrt(n * L)
        btn = n / math.sqrt(L)
        rows.append(dict(n=n, kiltz_exp=round(kiltz, 2), btn_exp=round(btn, 2),
                         ratio=round(btn / kiltz, 3),
                         cross=round(math.sqrt(n) / (2 * L), 3)))
        print(f"n={n}: Kiltz 2^{kiltz:.1f}   BTN 2^{btn:.1f}   ratio {btn/kiltz:.2f}")
    with open("btn_exponents.json", "w") as f:
        json.dump(rows, f, indent=1)


if __name__ == "__main__":
    main()
