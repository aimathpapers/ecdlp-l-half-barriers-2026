#!/usr/bin/env python3
"""BG-TN: effective digit variables (after the duplicate-mark collapse) and the
maximal Schmidt rank across a balanced cut.

At n=16 (g=1) KS-0 noted three duplicate place values; in general the place
value of z_i is Y^{i+1} and that of v_{i+1,0} is also Y^{i+1} (Kiltz (2.2)),
so z_i and v_{i+1,0} carry the same mark for i = 0..d-2.  Hence the phase and
the weights depend on w only through s_eff = s - (d-1) = 2gd + 1 effective
integer coordinates.  The flattening rank across a cut A|B of the chirp tensor
is min(#distinct coords on A, #distinct coords on B) (verified in rank_toy.py).

Output: eff.json + a table.
"""
import json
import math

from sched import schedule, isqrt_ceil


def best_cut(m, log2Dv, log2Dz, k):
    """sum of the k largest of the multiset {log2Dv x m, log2Dz}."""
    if log2Dv >= log2Dz:
        return k * log2Dv if k <= m else m * log2Dv + log2Dz
    return k * log2Dz if k == 1 else log2Dz + (k - 1) * log2Dv


def even_cut(m, log2Dv, log2Dz):
    """split the s_eff = m+1 coordinates alternately; return the smaller side."""
    # sorted descending: m copies of Dv then one Dz (Dv > Dz)
    # alternating: side1 gets indices 0,2,4,... ; side2 gets 1,3,5,...
    n1 = (m + 2) // 2          # number of Dv's on side1 among the first m slots
    n2 = m - n1
    side1 = n1 * log2Dv + (log2Dz if (m + 1) % 2 == 1 else 0)
    side2 = n2 * log2Dv + (log2Dz if (m + 1) % 2 == 0 else 0)
    return min(side1, side2)


def main():
    sched = {r["n"]: r for r in json.load(open("sched.json"))}
    rows = []
    for n in [16, 64, 259, 2 ** 16, 2 ** 24, 2 ** 64]:
        sc = schedule(n)
        d, g, s = sc["d"], sc["g"], sc["s"]
        m = 2 * g * d
        s_eff = m + 1
        if sc["exact"]:
            Dv = 2 * isqrt_ceil(sc["Hd"]) + 1
            Dz = 2 * sc["C"] + 1
            log2Dv = math.log2(Dv)
            log2Dz = math.log2(Dz)
        else:
            log2Dv = 1 + 0.5 * sc["log2Hd"]
            log2Dz = 1 + sc["log2C"]
        k = s_eff // 2
        rb = best_cut(m, log2Dv, log2Dz, k)
        re = even_cut(m, log2Dv, log2Dz)
        T = 2 * sc["log2Y"] + 0.5 * d * math.log2(n)
        rows.append(dict(n=n, d=d, g=g, s=s, s_eff=s_eff,
                         log2Dv=round(log2Dv, 3), log2Dz=round(log2Dz, 3),
                         log2_rank_best_cut=round(rb, 3),
                         log2_rank_even_cut=round(re, 3),
                         log2_T_kiltz=round(T, 3),
                         log2_tuples=sched[n]["log2_tuples"]))
        print(f"n={n}: s={s} s_eff={s_eff} Dv~2^{log2Dv:.2f} Dz~2^{log2Dz:.2f} "
              f"rank best-cut 2^{rb:.1f} even-cut 2^{re:.1f} "
              f"#D 2^{sched[n]['log2_tuples']:.1f} Kiltz 2^{T:.1f}")
    with open("eff.json", "w") as f:
        json.dump(rows, f, indent=1)


if __name__ == "__main__":
    main()
