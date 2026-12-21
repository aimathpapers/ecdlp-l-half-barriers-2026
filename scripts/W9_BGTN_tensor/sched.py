#!/usr/bin/env python3
"""BG-TN: schedule, digit-domain size, bond dimensions and cost comparison.

Kiltz (2.1)-(2.2): a, d, g, A_rad, B, Y, H_d, C, s = 2gd+d.
Computes for several n:
  * the variable ranges D_v = 2*sqrt(H_d)+1 (v,u) and D_z = 2C+1 (z),
  * log2 of the number of digit tuples #D (exact DP at n=16, volume formula else),
  * the exact-Schmidt-rank bound across a balanced cut, sqrt(#D),
  * Kiltz's cost  log2 T = 2 log2 Y + (d/2) log2 n  (= 2 X_n),
  * the naive tensor-network contraction cost log2 #D,
  * the Fourier (Kiltz App. B) bond dimensions: H_d+1 per level, Y per row.
Pure stdlib + math.  Exact integers only where they fit (n <= 2^16);
log-space elsewhere (A_rad = 2^{n/(2a)} has 2^{31} bits at n = 2^64).
"""
import json
import math

def isqrt_ceil(x):
    x = int(math.ceil(x))
    r = math.isqrt(x)
    return r if r * r == x else r + 1

def ceil_div(x, y):
    return -(-x // y)

def schedule(n):
    """Exact integer schedule when n <= 2**16, log-space otherwise."""
    log2n = math.log2(n)
    a = isqrt_ceil(n)
    d = isqrt_ceil(4.0 * n / math.ceil(log2n))
    g = ceil_div(a, d)
    eA = ceil_div(n, 2 * a)                    # log2 A_rad
    exact = n <= 2 ** 16
    if exact:
        Arad = 2 ** eA
        B = Arad * Arad + 1
        Y = B ** g
        Hd = (d * (4 * B) ** 2) // 12
        C = 1 + ceil_div((1 + Arad) * isqrt_ceil(Hd), B - 1)
        log2B = math.log2(B)
        log2Y = math.log2(Y)
        log2Hd = math.log2(Hd)
        log2C = math.log2(C)
    else:
        Arad = B = Y = Hd = C = None
        log2B = 2 * eA + math.log2(1 + 2 ** (-2 * eA))
        log2Y = g * log2B
        log2Hd = math.log2(d) + 2 * math.log2(4) + 2 * log2B - math.log2(12)
        log2C = max(0.0, eA + 0.5 * log2Hd - log2B)   # (1+A_rad)*sqrt(H_d)/(B-1), in logs
    s = 2 * g * d + d
    return dict(n=n, a=a, d=d, g=g, Arad=Arad, B=B, Y=Y, Hd=Hd, C=C, s=s,
                log2B=log2B, log2Y=log2Y, log2Hd=log2Hd, log2C=log2C, exact=exact)

def nball_exact(d, H):
    """#{x in Z^{2d}: sum x_i^2 <= H} by DP (pairs v^2+w^2)."""
    pair = [0] * (H + 1)
    lim = math.isqrt(H)
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            r = v * v + w * w
            if r <= H:
                pair[r] += 1
    cur = pair
    for _ in range(d - 1):
        nxt = [0] * (H + 1)
        for r, c in enumerate(cur):
            if c == 0:
                continue
            for r2 in range(0, H - r + 1):
                c2 = pair[r2]
                if c2:
                    nxt[r + r2] += c * c2
        cur = nxt
    return sum(cur)

def nball_volume_log2(d, log2H):
    """log2 of the 2d-dimensional ball volume pi^d H^d / Gamma(d+1), H = 2^log2H."""
    return d * math.log2(math.pi) + d * log2H - math.lgamma(d + 1) / math.log(2)

def main():
    rows = []
    for n in [16, 64, 259, 2 ** 16, 2 ** 24, 2 ** 64]:
        sc = schedule(n)
        d, g, Hd, C = sc["d"], sc["g"], sc["Hd"], sc["C"]
        if sc["exact"] and Hd <= 2000:
            nb = nball_exact(d, Hd)
            log2_nb = math.log2(nb)
            how = "exact DP"
        else:
            log2_nb = nball_volume_log2(d, sc["log2Hd"])
            how = "volume"
        log2_Dz = d * (1 + sc["log2C"]) if not sc["exact"] else d * math.log2(2 * C + 1)
        log2_tuples = g * log2_nb + log2_Dz + math.log2(d)   # per box, times d boxes
        log2_T = 2 * sc["log2Y"] + 0.5 * d * math.log2(n)
        Xn = math.sqrt(n * math.log2(n))
        Dv = None if not sc["exact"] else 2 * isqrt_ceil(Hd) + 1
        Dz = None if not sc["exact"] else 2 * C + 1
        rows.append(dict(
            n=n, a=sc["a"], d=d, g=g, log2B=round(sc["log2B"], 3),
            log2Y=round(sc["log2Y"], 3), log2Hd=round(sc["log2Hd"], 3),
            log2C=round(sc["log2C"], 3), s=sc["s"], Dv=Dv, Dz=Dz,
            log2_nball=round(log2_nb, 3), nball_how=how,
            log2_tuples=round(log2_tuples, 3),
            half_log2_tuples=round(0.5 * log2_tuples, 3),
            log2_T_kiltz=round(log2_T, 3), two_Xn=round(2 * Xn, 3),
            tn_minus_kiltz=round(log2_tuples - log2_T, 3),
            log2_fourier_total=round(g * (sc["log2Hd"] + 1e-9) + 0.5 * d * math.log2(n), 3),
        ))
    with open("sched.json", "w") as f:
        json.dump(rows, f, indent=1)
    cols = ["n", "a", "d", "g", "log2B", "log2Y", "log2Hd", "log2C", "s", "Dv", "Dz",
            "log2_tuples", "half_log2_tuples", "log2_T_kiltz", "two_Xn", "tn_minus_kiltz",
            "log2_fourier_total"]
    print("| " + " | ".join(cols) + " |")
    print("|" + "---|" * len(cols))
    for r in rows:
        print("| " + " | ".join(str(r[k]) for k in cols) + " |")
    print()
    for r in rows:
        print(f"n={r['n']}: nball={r['log2_nball']} ({r['nball_how']}), "
              f"log2_fourier_total={r['log2_fourier_total']}")

if __name__ == "__main__":
    main()
