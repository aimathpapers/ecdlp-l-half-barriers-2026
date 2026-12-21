#!/usr/bin/env python3
"""BG-FUSE: cost schedule at n=16 and n=32 (re-uses W8_KS0_toy_kiltz/params.py).

Reads  ../W8_KS0_toy_kiltz/params.py  (source, read-only) and evaluates the
Kiltz schedule (2.1)-(2.2), (1.2), App. B (B.4), Thm C.1 for n=16 and n=32.

Outputs schedule.json and prints the table used in report.md Sec. 3.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "W8_KS0_toy_kiltz"))
import params  # noqa: E402  (source file, read-only)


def key_numbers(n):
    o = params.schedule(n, verbose=False)
    d, g, s = o["d"], o["g"], o["s"]
    l2Y = o["log2Y"]
    r_short = s + 2 * d                      # rank of eq. (shortbox): z (s) + j,k (2d)
    lead = o["lead"]                         # 2 log2 Y + (d/2) log2 n
    lead_fused = lead - 2 * l2Y              # what is left if Y^kappa is fused away
    return dict(
        n=n, a=o["a"], d=d, g=g, B=o["B"], Y=o["Y"], log2Y=l2Y, s=s, hp=o["hp"],
        Hd=o["Hd"], Lp_digit=8 * o["hp"] * (o["Hd"] + 1),
        log2_Lp_digit=math.log2(8 * o["hp"] * (o["Hd"] + 1)),
        Nf_bits=o["log2Nf"], NG_bits=o["NG"], rank_full=o["rank"], k=o["k"],
        r_short=r_short, gauss_bits=o["gauss"], lead=lead,
        lead_fused=lead_fused, core=o["tot_core"], total=lead + o["tot_core"],
        total_fused=lead_fused + o["tot_core"] - o["log2Nf"],
        save_bits=o["log2Nf"],
        Nf=2.0 ** o["log2Nf"], NG=2.0 ** o["NG"],
    )


if __name__ == "__main__":
    out = {str(n): key_numbers(n) for n in (16, 32)}
    with open(os.path.join(HERE, "schedule.json"), "w") as f:
        json.dump(out, f, indent=1)

    print("quantity                      n=16          n=32")
    for k in ["a", "d", "g", "B", "Y", "log2Y", "s", "hp", "Hd", "Lp_digit",
              "log2_Lp_digit", "Nf_bits", "NG_bits", "r_short", "gauss_bits",
              "lead", "lead_fused", "core", "total", "total_fused", "save_bits"]:
        a, b = out["16"][k], out["32"][k]
        if isinstance(a, int):
            print(f"{k:26s} {a:12d}  {b:12d}")
        else:
            print(f"{k:26s} {a:12.3f}  {b:12.3f}")
    print()
    print("separate cost (bits) = log2 N_f + log2 N_G + gauss_bits  :",
          out["16"]["Nf_bits"] + out["16"]["NG_bits"] + out["16"]["gauss_bits"],
          "|", out["32"]["Nf_bits"] + out["32"]["NG_bits"] + out["32"]["gauss_bits"])
    print("fused    cost (bits) = log2 N_G + gauss_bits              :",
          out["16"]["NG_bits"] + out["16"]["gauss_bits"], "|",
          out["32"]["NG_bits"] + out["32"]["gauss_bits"])
    print("leading term Y^kappa (X_n)^d (bits)                       :",
          round(out["16"]["lead"], 3), "|", round(out["32"]["lead"], 3))
    print("leading term (X_n)^d only (bits)                          :",
          round(out["16"]["lead_fused"], 3), "|", round(out["32"]["lead_fused"], 3))
