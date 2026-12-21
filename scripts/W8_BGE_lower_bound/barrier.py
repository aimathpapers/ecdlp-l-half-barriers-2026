#!/usr/bin/env python3
"""
barrier.py -- arithmetic for the compression barrier (F3 Prop. 5.1) and the
target parameters of BG-E.

F3 eq. (5.1): U(L,n) = 1 + log2(2L) + log2(n+2); the known upper bound is
U(L,n)^d = 2^{d log2 U(L,n)}.  The barrier is d * log2 U = Omega(n).
"""

import math

def log2_U(L_log2, n):
    """Return log2(U) where U = 1 + log2(2L) + log2(n+2), given log2(L)."""
    U = 1.0 + (1.0 + L_log2) + math.log2(n + 2.0)
    return math.log2(U), U

def main():
    print("== F3 Prop. 5.1 boundary: d * log2 U(L) = n ==")
    print("U = 1 + log2(2L) + log2(n+2),  log2 U = log2(U)   (F3 eq. (5.1))\n")
    ns = [10**3, 10**6, 10**9]
    cases = [
        ("2",           lambda n: 1.0),
        ("4",           lambda n: 2.0),
        ("log2 n",      lambda n: math.log2(math.log2(n))),
        ("n",           lambda n: math.log2(n)),
        ("n^2",         lambda n: 2.0*math.log2(n)),
        ("2^n",         lambda n: float(n)),
    ]
    for n in ns:
        print(f"--- n = {n} ---")
        print(f"{'L':>8} {'log2L':>10} {'U':>10} {'log2U':>9} {'d*=n/log2U':>14} {'d*/n':>10} {'E/n':>8}")
        for name, f in cases:
            log2L = f(n)
            log2U, U = log2_U(log2L, n)
            dstar = n / log2U
            E = dstar * log2U
            print(f"{name:>8} {log2L:10.3f} {U:10.3f} {log2U:9.3f} {dstar:14.2f} {dstar/n:10.4f} {E/n:8.3f}")
        print()

    print("== Exact boundary choices d = ceil(n/log2 U) and the resulting exponent ==")
    for n in ns:
        print(f"--- n = {n} ---")
        for name, log2L in [
            ("2", 1.0),
            ("4", 2.0),
            ("log2 n", math.log2(math.log2(n))),
            ("n", math.log2(n)),
            ("n^2", 2.0*math.log2(n)),
        ]:
            log2U, U = log2_U(log2L, n)
            d = math.ceil(n / log2U)
            E = d * log2U
            print(f"L={name:>7}: U={U:8.2f}, log2U={log2U:7.3f}, d=ceil={d:10d}, d/n={d/n:8.4f}, E/n={E/n:8.4f}")
        print()

    print("== The two named target regimes (F3 Sec. 5.3 / BG-E task) ==")
    for n in ns:
        loglog = math.log2(math.log2(n))
        logn = math.log2(n)
        print(f"n={n}: n/loglog(n)={n/loglog:12.1f}  n/log(n)={n/logn:12.1f}  ratio={math.log(n)/math.log(math.log(n)):7.2f}")
    print()

    print("== F3 Sec. 5.2 digit-compressed half-Gauss family: L=2^(k-1), N=2^k, d=n/(k-1) ==")
    print("U^d exponent = d log2 U, compared with n (the brute-force/#ETH scale).")
    for n in [10**6, 10**9]:
        print(f"--- n = {n} ---")
        print(f"{'k':>8} {'log2L':>8} {'d=n/(k-1)':>14} {'U':>9} {'log2U':>8} {'d*log2U':>14} {'/n':>8}")
        ks = [2, 3, 4, 8, 16]
        kstar = int(round(math.log2(n)))
        ks.append(kstar)
        for k in ks:
            if k < 2: continue
            d = n / (k - 1.0)
            log2L = k - 1.0
            log2U, U = log2_U(log2L, n)
            E = d * log2U
            print(f"{k:8d} {log2L:8.1f} {d:14.1f} {U:9.3f} {log2U:8.3f} {E:14.2f} {E/n:8.4f}")
        print()

if __name__ == "__main__":
    main()
