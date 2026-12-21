#!/usr/bin/env python3
"""H5 — can a standard curve be tested against the average-case pass condition?

What this script does (all output is computed, nothing hard-coded except the
published curve parameters):

1. Verifies #E(F_p) for P-256, P-384, secp256k1, Curve25519 the rigorous way:
   pick a point P on the curve, check that N*P = O with N the published order,
   check N lies in the Hasse interval.  If N is prime, ord(P) = N, so N | #E;
   the Hasse interval is shorter than N, so #E = N.  For Curve25519 N = 8*l
   with l prime: l | #E and the only multiple of l in the Hasse interval is 8l.
2. Reports the largest irreducible block of N (what the splitting check would
   have to shrink) and compares it with the pass thresholds of
   three-quarter / hasse-products / nested-blocks / dense-blocks /
   invariant-sampling / polynomial-blocks.
3. Reports whether the pair-sampling range (2) [2^{n^{2/3}}, q^{1/1000}] is
   non-empty at these sizes, and the size of the claimed coverage
   q*exp(-10^9 S) and q*exp(-10^26 S_1).
"""
import math
import random
from sympy import isprime

random.seed(20261219)

# ---------------------------------------------------------------- curve data
P256 = dict(
    name="P-256 (secp256r1)",
    p=2**256 - 2**224 + 2**192 + 2**96 - 1,
    a=-3,
    b=0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B,
    G=(0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296,
       0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5),
    N=0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551,
)
P384 = dict(
    name="P-384 (secp384r1)",
    p=2**384 - 2**128 - 2**96 + 2**32 - 1,
    a=-3,
    b=0xB3312FA7E23EE7E4988E056BE3F82D19181D9C6EFE8141120314088F5013875AC656398D8A2ED19D2A85C8EDD3EC2AEF,
    G=(0xAA87CA22BE8B05378EB1C71EF320AD746E1D3B628BA79B9859F741E082542A385502F25DBF55296C3A545E3872760AB7,
       0x3617DE4A96262C6F5D9E98BF9292DC29F8F41DBD289A147CE9DA3113B5F0B8C00A60B1CE1D7E819D7A431D7C90EA0E5F),
    N=0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC7634D81F4372DDF581A0DB248B0A77AECEC196ACCC52973,
)
K256 = dict(
    name="secp256k1",
    p=2**256 - 2**32 - 977,
    a=0,
    b=7,
    G=(0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
       0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8),
    N=0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141,
)


def add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def mul(k, P, a, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = add(R, Q, a, p)
        Q = add(Q, Q, a, p)
        k >>= 1
    return R


def on_curve(P, a, b, p):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


# ------------------------------------------------- Curve25519 in Weierstrass
def c25519_weierstrass():
    p = 2**255 - 19
    A = 486662
    inv3 = pow(3, -1, p)
    a = (1 - A * A * inv3) % p
    b = (2 * pow(A, 3, p) * pow(27, -1, p) - A * inv3) % p
    # base point u = 9; y^2 = 9^3 + A*9^2 + 9
    u = 9
    y2 = (u**3 + A * u * u + u) % p
    # p = 5 mod 8 -> sqrt via Tonelli-Shanks
    y = tonelli_shanks(y2, p)
    assert y is not None and (y * y - y2) % p == 0
    X = (u + A * inv3) % p
    assert on_curve((X, y), a, b, p)
    return p, a, b, (X, y)


def tonelli_shanks(n, p):
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 0
        tt = t
        while tt != 1:
            tt = tt * tt % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


# ---------------------------------------------------------------- thresholds
def thresholds(q):
    """Pass thresholds (bit lengths) for the six checks, at this q."""
    n = 3 + math.ceil(math.log2(q))
    u = math.ceil(math.log2(n))
    v = math.ceil(math.log2(u))
    L = math.log(q)
    l = math.log(L)
    out = {}
    # three-quarter.md section 1, tau = 1/2500 (their own example, sqrt(3.024)<1.74)
    out["three-quarter tau=1/2500"] = math.ceil((0.25 + 5 / 2500) * n) + 2
    # hasse-products.md section 1, tau = 1/1000
    out["hasse-products tau=1/1000"] = math.ceil((3 / 8 + 4 / 1000) * n) + 2
    # nested-blocks.md section 3, omega = 4/7, C = 1e8, b = ceil(4 C n^omega u^{1-omega})
    om = 4 / 7
    out["nested-blocks omega=4/7"] = math.ceil(4e8 * n**om * u ** (1 - om))
    # dense-blocks.md section 2, alpha = 2/5, lambda = 1: 2 C_2 B_2 bits,
    # B_2 = ceil(n^{1-alpha/2} u^{alpha/2}), C_2 = 1000 + ceil(100/lambda)
    al = 2 / 5
    C2 = 1000 + math.ceil(100 / 1)
    B2 = math.ceil(n ** (1 - al / 2) * u ** (al / 2))
    out["dense-blocks alpha=2/5 lambda=1"] = 2 * C2 * B2
    # invariant-sampling.md section 1, beta = 759/5000
    out["invariant-sampling beta=759/5000"] = math.ceil(759 / 5000 * n) + 2
    # polynomial-blocks.md section 1: b = ceil(4 C u^2 / v), C = 1e8
    out["polynomial-blocks"] = math.ceil(4e8 * u * u / v)
    # pair-sampling trial sizes
    r = math.floor(math.sqrt(n * u) / 4)
    out["_r"] = r
    out["_U"] = 2**r
    out["_n"] = n
    out["_X"] = math.sqrt(n * math.log2(n))
    out["_L"] = L
    out["_l"] = l
    return out


def main():
    from sympy import primerange
    small = list(primerange(2, 100000))

    def no_small_factor(N):
        return all(N % q for q in small)

    curves = []
    for C in (P256, P384, K256):
        p, a, b, N, G = C["p"], C["a"] % C["p"], C["b"], C["N"], C["G"]
        assert on_curve(G, a, b, p), C["name"]
        t = p + 1 - N
        hasse = abs(t) <= 2 * math.isqrt(p) + 1
        NP = mul(N, G, a, p)
        curves.append(dict(name=C["name"], p=p, N=N, t=t, hasse=hasse,
                           N_times_G_is_O=(NP is None),
                           prime_N=isprime(N), Nbits=N.bit_length(),
                           no_small_factor=no_small_factor(N),
                           largest_block_bits=N.bit_length(),
                           blocks="N (one block)"))
        print(f"{C['name']}: p bits={p.bit_length()}, N bits={N.bit_length()}, "
              f"t=p+1-N bits={abs(t).bit_length()}, |t|<=2sqrt(p): {hasse}, "
              f"N*G=O: {NP is None}, N prime (BPSW): {isprime(N)}, "
              f"no prime factor < 1e5: {no_small_factor(N)}")
        print(f"   N = {hex(N)}")

    # Curve25519
    p, a, b, G = c25519_weierstrass()
    ell = 2**252 + 27742317777372353535851937790883648493
    N = 8 * ell
    t = p + 1 - N
    hasse = abs(t) <= 2 * math.isqrt(p) + 1
    ellP = mul(ell, G, a, p)
    NP = mul(N, G, a, p)
    print(f"Curve25519: p bits={p.bit_length()}, N=8*ell bits={N.bit_length()}, "
          f"ell bits={ell.bit_length()}, ell prime: {isprime(ell)}, "
          f"|t|<=2sqrt(p): {hasse}, ell*G=O: {ellP is None}, 8ell*G=O: {NP is None}")
    print(f"   ell = {hex(ell)}")
    # only multiple of ell in the Hasse interval?
    lo, hi = p + 1 - 2 * math.isqrt(p) - 2, p + 1 + 2 * math.isqrt(p) + 2
    mults = [k for k in range(1, 20) if lo <= k * ell <= hi]
    print(f"   multiples of ell in Hasse interval: {mults} (=> #E = 8*ell)")
    curves.append(dict(name="Curve25519", p=p, N=N, t=t, hasse=hasse,
                       N_times_G_is_O=(NP is None), prime_N=isprime(N),
                       Nbits=N.bit_length(), largest_block_bits=ell.bit_length(),
                       blocks="8 and ell (ell is a 253-bit prime)"))

    print()
    for c in curves:
        th = thresholds(c["p"])
        print(f"=== {c['name']}  n={th['_n']}  X={th['_X']:.2f}  "
              f"r={th['_r']}  U=2^{th['_r']}={th['_U']}")
        print(f"    largest irreducible block: {c['largest_block_bits']} bits ({c['blocks']})")
        for k, val in th.items():
            if k.startswith("_"):
                continue
            verdict = "PASS" if c["largest_block_bits"] <= val else "FAIL"
            print(f"    threshold {k:38s} = {val:>10} bits   -> {verdict}")
        # vacuity diagnostics
        L, l = th["_L"], th["_l"]
        S = L ** 0.25 * l ** 0.75
        S1 = L ** 0.125 * l ** 0.875
        log10_cov3q = math.log10(c["p"]) - 1e9 * S / math.log(10)
        log10_covnb = math.log10(c["p"]) - 1e26 * S1 / math.log(10)
        print(f"    log10(q exp(-1e9 S))  = {log10_cov3q:.1f}   (three-quarter coverage)")
        print(f"    log10(q exp(-1e26 S1)) = {log10_covnb:.1f}   (nested-blocks coverage)")
        lo_r = 2 ** math.ceil(th["_n"] ** (2 / 3))
        hi_r = c["p"] ** (1 / 1000)
        print(f"    pair-sampling range (2): lower 2^ceil(n^(2/3)) = 2^{math.ceil(th['_n']**(2/3))}, "
              f"upper q^(1/1000) = {hi_r:.4f}  -> {'EMPTY' if lo_r > hi_r else 'non-empty'}")
        print()

    # crossover for range (2): 2^ceil(n^{2/3}) <= q^{1/1000}, q >= 2^{n-3}
    n = 10**9 - 10**6
    while math.ceil(n ** (2 / 3)) > (n - 3) / 1000:
        n += 1000
    print(f"range (2) non-empty only when ceil(n^(2/3)) <= (n-3)/1000 "
          f"(i.e. 2^ceil(n^(2/3)) <= q^(1/1000), q >= 2^(n-3)): "
          f"first n = {n} => log2 q >= {n-3} (G7 quotes 1,000,002,003)")

    crossovers()


def crossovers():
    """Where does each check start to bite, and where does the coverage bound reach 1?"""
    print("\n=== crossovers (n = 3 + log2 q) ===")

    def th_nested(n):
        u = math.ceil(math.log2(n))
        return math.ceil(4e8 * n ** (4 / 7) * u ** (3 / 7))

    def th_dense(n):
        u = math.ceil(math.log2(n))
        return 2 * 1100 * math.ceil(n ** 0.8 * u ** 0.2)

    def th_poly(n):
        u = math.ceil(math.log2(n))
        v = math.ceil(math.log2(u))
        return math.ceil(4e8 * u * u / v)

    for name, f in (("nested-blocks omega=4/7", th_nested),
                    ("dense-blocks alpha=2/5", th_dense),
                    ("polynomial-blocks", th_poly)):
        lo, hi = 10, 10**26
        # first n with f(n) < n  (f is monotone increasing, n/f increasing eventually)
        while hi - lo > max(1, lo // 10**6):
            mid = (lo + hi) // 2
            if f(mid) < mid:
                hi = mid
            else:
                lo = mid
        print(f"{name:26s}: threshold < n first at n ~ 10^{math.log10(hi):.1f} "
              f"(check vacuous below that)")
    print("three-quarter, hasse-products, invariant-sampling thresholds are 0.252n, "
          "0.379n, 0.152n -> always < n, so those checks bite at every size")
    # where does q*exp(-1e9 S) reach 1?
    lo, hi = 10**6, 10**20
    while hi - lo > 1:
        mid = (lo + hi) // 2
        L = mid * math.log(2)
        l = math.log(L)
        S = L ** 0.25 * l ** 0.75
        if L - 1e9 * S > 0:
            hi = mid
        else:
            lo = mid
    print(f"q*exp(-1e9 S) >= 1 first at n ~ {hi:.3g} (log2 q), i.e. log2 q ~ 10^{math.log10(hi):.1f}")
    # where does q*exp(-1e26 S1) reach 1?
    lo, hi = 10**6, 10**40
    while hi - lo > max(1, lo // 10**6):
        mid = (lo + hi) // 2
        L = mid * math.log(2)
        l = math.log(L)
        S1 = L ** 0.125 * l ** 0.875
        if L - 1e26 * S1 > 0:
            hi = mid
        else:
            lo = mid
    print(f"q*exp(-1e26 S1) >= 1 first at n ~ 10^{math.log10(hi):.1f}")


if __name__ == "__main__":
    main()
