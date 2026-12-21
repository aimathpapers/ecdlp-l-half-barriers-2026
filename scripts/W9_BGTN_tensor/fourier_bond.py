#!/usr/bin/env python3
"""BG-TN: the Fourier-basis bond dimension of Kiltz's own contraction.

Kiltz App. B: one frequency per table; the tables have periods L'_i =
8 h' (m_i+1) with m_i the table length.  The g digit tables have m_i = O(dB^2)
= H_d; App. C: the d interval tests expand into N_G = prod (1 + 2 J_i) groups
with J_i = ceil(log2(2 A_0 L_i)), L_i <= Y.
So the number of frequency/interval groups is
     N_F = (H_d+1)^g * (log2(2Y)+1)^d ,
to be compared with Kiltz's stated (B^2 n^{O(1)})^g * n^{d/2} = Y^2 n^{d/2}.
"""
import json
import math

from sched import schedule


def main():
    rows = []
    for n in [16, 64, 259, 2 ** 16, 2 ** 24, 2 ** 64]:
        sc = schedule(n)
        d, g = sc["d"], sc["g"]
        if sc["exact"]:
            Hd = sc["Hd"]
            log2Hd = math.log2(Hd + 1)
            log2Y = sc["log2Y"]
        else:
            log2Hd = sc["log2Hd"]
            log2Y = sc["log2Y"]
        kiltz = 2 * log2Y + 0.5 * d * math.log2(n)
        N_F = g * log2Hd + d * math.log2(math.log2(2) + log2Y + 1)
        carry = g * log2Hd + d * log2Y          # carry DP state count (Sec. 2.5)
        rows.append(dict(n=n, log2_kiltz=round(kiltz, 2), log2_NF=round(N_F, 2),
                         diff=round(N_F - kiltz, 2), log2_carry_dp=round(carry, 2),
                         log2_n_plus_Xn=round(n + math.sqrt(n * math.log2(n)), 2)))
        print(f"n={n}: Kiltz Y^2 n^(d/2) = 2^{kiltz:.1f};  Fourier-mode count N_F = 2^{N_F:.1f}"
              f"  (diff {N_F - kiltz:+.1f});  carry DP = 2^{carry:.1f}  (n+X_n = "
              f"{n + math.sqrt(n * math.log2(n)):.1f})")
    with open("fourier_bond.json", "w") as f:
        json.dump(rows, f, indent=1)


if __name__ == "__main__":
    main()
