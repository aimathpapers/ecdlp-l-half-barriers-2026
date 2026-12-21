#!/usr/bin/env python3
"""NT-2: costed benchmark of Zhang P2 (14 Dec 2026 binary-field DLP) and the
char-2 supersingular candidate against NIST B-233, B-283, K-283.

All curve parameters are read from the local OpenSSL explicit parameter output;
all costs are leading-term arithmetic.  Pure stdlib.  Run: python3 costs.py
"""
import math
import re
import subprocess

CURVES = [
    ("B-233", "sect233r1", 233),
    ("B-283", "sect283r1", 283),
    ("K-283", "sect283k1", 283),
]
K_MOV = 200_000  # small-embedding-degree scan limit


def log2(x):
    return math.log2(x)


def parse_curve(ossl_name):
    out = subprocess.check_output(
        ["openssl", "ecparam", "-name", ossl_name, "-param_enc", "explicit",
         "-text", "-noout"], text=True, stderr=subprocess.DEVNULL)
    # Order: a label line followed by indented colon-separated hex byte lines
    m = re.search(r"Order:\s*\n((?:\s+[0-9a-fA-F:]{2,}\n?)+)", out)
    order_hex = re.sub(r"[^0-9a-fA-F]", "", m.group(1))
    r = int(order_hex, 16)
    h = int(re.search(r"Cofactor:\s+(\d+)", out).group(1))
    m_poly = re.search(r"Polynomial:\s*\n((?:\s+[0-9a-fA-F:]{2,}\n?)+)", out)
    poly_hex = re.sub(r"[^0-9a-fA-F]", "", m_poly.group(1))
    poly_int = int(poly_hex, 16)
    poly_bits = [i for i in range(poly_int.bit_length()) if (poly_int >> i) & 1]
    ma = re.search(r"^A:\s+(\d+)", out, re.M)
    a = int(ma.group(1)) if ma else None
    mb = re.search(r"B:\s*\n((?:\s+[0-9a-fA-F:]{2,}\n?)+)", out)
    b = int(re.sub(r"[^0-9a-fA-F]", "", mb.group(1)), 16) if mb else None
    return {"r": r, "h": h, "poly_bits": poly_bits, "a": a, "b": b}


def koblitz_trace(m):
    """t_m for E: y^2+xy=x^3+1 over F_2: t_0=2, t_1=-1, t_m=-t_{m-1}-2t_{m-2}."""
    t0, t1 = 2, -1
    for _ in range(2, m + 1):
        t0, t1 = t1, -t1 - 2 * t0
    return t1


def mult_order_2(mod):
    """Multiplicative order of 2 mod an odd prime mod (mod-1 factored by trial)."""
    n = mod - 1
    fac = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac[d] = fac.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    order = mod - 1
    for p in fac:
        while order % p == 0 and pow(2, order // p, mod) == 1:
            order //= p
    return order


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def next_prime_1_mod(step, start_mult=1):
    k = start_mult
    while True:
        cand = step * k + 1
        if cand != 11 and is_prime(cand):
            return cand
        k += 1


def main():
    print("=" * 78)
    print("NT-2: B-233 / B-283 / K-283 vs Zhang P2 (14 Dec 2026) and char-2 supersingular")
    print("=" * 78)

    data = {}
    print("\n[1] CURVE PARAMETERS AND ORDINARINESS (from local OpenSSL)")
    print("-" * 78)
    for label, ossl, m in CURVES:
        p = parse_curve(ossl)
        r, h = p["r"], p["h"]
        N = h * r
        t = (1 << m) + 1 - N
        hasse = 2 * math.isqrt(1 << m) + 2
        j_zero = (p["b"] == 0)
        print(f"{label:6s} ({ossl}): m={m}, h={h}")
        print(f"  field poly exponents : {p['poly_bits']}")
        print(f"  a={p['a']}, b!=0={p['b'] != 0}  -> j=1/b != 0: {not j_zero}")
        print(f"  r = {r}")
        print(f"  bits(r)={r.bit_length()}, log2(r)={log2(r):.4f}")
        print(f"  #E = h*r = 2^m+1-t -> t = {t}")
        print(f"  bits(t)={t.bit_length()}, |t|<=2*2^(m/2)+2: {abs(t) <= hasse}, "
              f"t odd (ordinary): {t % 2 == 1}")
        if label == "K-283":
            tk = koblitz_trace(m)
            print(f"  Koblitz recurrence t_{m} = {tk}")
            print(f"  matches order: {tk == t}")
        data[label] = {"m": m, "r": r, "h": h, "t": t, "b": p["b"]}
        print()

    print("[2] LEADING-TERM COSTS AT THE DEPLOYED SIZES")
    print("-" * 78)
    print("X_m = sqrt(m log2 m); L[1/2,c] leading log2 cost = c*X_m")
    print("rho = 0.5*log2(r) group operations (leading term)")
    print("P2 monomials: 14*log2(n) and 9.6618*log2(n) bit-time, n=field degree")
    for label, _, m in CURVES:
        r = data[label]["r"]
        X = math.sqrt(m * log2(m))
        rho = 0.5 * log2(r)
        print(f"\n{label}: m={m}, rho={rho:.2f} bits, X_m={X:.3f}")
        print(f"  Zhang general sqrt12 : {math.sqrt(12)*X:8.2f} bits")
        print(f"  char-2 EC sqrt6      : {math.sqrt(6)*X:8.2f} bits  (conditional)")
        print(f"  Kiltz general c=2    : {2*X:8.2f} bits  (hidden D_* omitted)")
        print(f"  P2 on F_2^{m}^x: n^14 -> {14*log2(m):8.2f} bits; "
              f"n^9.6618 -> {9.6618*log2(m):8.2f} bits")
        print(f"  P2 matrix scale: n^4 = {m**4:,} (~2^{log2(m**4):.1f}), "
              f"n^6 = {m**6:,} (~2^{log2(m**6):.1f})")
        print(f"  single-tape P2 priced exponent: k = 2^(2^1139) (README)")

    print("\n[3] MOV / PAIRING EMBEDDING-DEGREE CHECK")
    print("-" * 78)
    print(f"Test 2^(m*k) == 1 (mod r) for k = 1..{K_MOV}")
    for label, _, m in CURVES:
        r = data[label]["r"]
        base = pow(2, m, r)
        cur = 1
        found = None
        for k in range(1, K_MOV + 1):
            cur = (cur * base) % r
            if cur == 1:
                found = k
                break
        if found is None:
            n_lb = m * K_MOV
            p2_lb = 9.6618 * log2(n_lb)
            print(f"{label}: no k <= {K_MOV}; k > {K_MOV}")
            print(f"  embedding field degree n = m*k > {n_lb:,} "
                  f"(log2 n > {log2(n_lb):.2f})")
            print(f"  P2 n^9.6618 at n>that: > 2^{p2_lb:.1f} vs rho 2^{0.5*log2(r):.2f}"
                  f"  -> P2-through-MOV is worse by {p2_lb - 0.5*log2(r):.1f} bits")
        else:
            print(f"{label}: FOUND k={found} (embedding degree)")

    print("\n[4] SUPERSINGULAR CHAR-2 CANDIDATE: COST IF IT APPLIED")
    print("-" * 78)
    for label, _, m in CURVES:
        r = data[label]["r"]
        w = mult_order_2(m)
        lam = 24 + w
        print(f"\n{label} (m={m} prime): w(m)=ord_m(2)={w} (X^m-1 factors into "
              f"degree-{w} irreducibles)")
        print(f"  supersingular.md lambda(m) <= 24+w(m) = {lam}; "
              f"time 2^O(lambda) ~ 2^{lam} poly(m) vs rho 2^{0.5*log2(r):.2f}")
        # modular-generators.md auxiliary construction lower bound
        ell = next_prime_1_mod(22 * m)
        M = ell * (ell * ell - 1)
        H = 10 * M
        gstar = 1 + 5 * (ell * ell - 1) * (ell - 1)
        target = 16 * (gstar + H + 1)
        s = 24
        while (1 << (s // 2)) <= target:
            s += 24
        print(f"  modular-generators: smallest ell=1 mod 22m is {ell}")
        print(f"    M={M:,} (~2^{log2(M):.1f}), g*={gstar:,} (~2^{log2(gstar):.1f}), "
              f"H=10M (~2^{log2(H):.1f})")
        print(f"    smallest admissible s (24|s, 2^(s/2)>16(g*+H+1)) = {s}; "
              f"aux field q=2^{s} ({s} bits)")

    print("\n[5] OTHER CHAR-2 CLASSES / PARAMETER CHECKS")
    print("-" * 78)
    pow2_2j = [2 ** (2 ** j) for j in range(6)]
    for label, _, m in CURVES:
        print(f"{label}: m={m}; m in {{2^(2^j)}}={m in pow2_2j} "
              f"(list {pow2_2j}) -> trace-three class applies: {m in pow2_2j}")
        # binary-family proposition: Q=2^m, Q=q^d, d>=7 odd, q>=d^(32d)
        # m prime -> only d=1 or d=m
        d = m
        q = 2
        lhs = log2(q)
        rhs = 32 * d * log2(d)
        print(f"  binary-family (d={d}, q={q}): log2 q={lhs:.2f} vs "
              f"32 d log2 d={rhs:.1f}; condition q>=d^(32d): {lhs >= rhs}")
    print("\nShort-orders family: group orders r are prime (no medium-factor product); fails.")
    print("Kiltz general L[1/2,2] applies to all three (see [2]); hidden D_* dominates:")
    for n in (233, 259, 283):
        print(f"  F4 scaling 1056*sqrt(n) at n={n}: {1056*math.sqrt(n):.0f} bits "
              f"(quoted at n=259: 16,991 bits)")
    print("F4 quoted values: log2 D_* <= 16,991 bits at n=259; structural lower bounds")
    print("  400.6 bits (B2), 610 bits (C4); F7 proof algorithm >= 2^938.5 at n=259;")
    print("  crossover with rho at n ~ 4.55 million bits; F8 sec.6.2.")
    print("\nDone.")


if __name__ == "__main__":
    main()
