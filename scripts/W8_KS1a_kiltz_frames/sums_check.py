#!/usr/bin/env python3
"""Checks for Kiltz 2612.03048v1 Sec.23.2 and Sec.23.5.

(1) eq (23.1): a=j*e1+k*e2, b=j*d2-k*d1 satisfy a.a = b.b = a.b = 0 mod l,
    and j*u(x)+k*v(x) = a+x*b (exact identity in F_l^4).
(2) eq (23.4): multiplying (23.2) over the four coordinates with (s,t)=(a_i,b_i)
    leaves gamma_P^(a.a) gamma_Q^(b.b) delta^(a.b); check the exponents equal
    the printed (23.4) Gamma_P^((a.a)/l) Gamma_Q^((b.b)/l) (Gamma_{P+Q}/(Gamma_P Gamma_Q))^((a.b)/l)
    using Gamma_X = gamma_X^l (formal exponents in l).
(3) Sec.23.5: T + D_* T + D_*^2 = 2^((2+o(1)) X_n) with
    n = 3+ceil(log2 l), X_n = n log2 n, T = 2^(2 X_n), log2 D_* = c*sqrt(n).
"""
import json, math, random

def plane(l, a0, b0):
    inv2 = pow(2, -1, l)
    e1 = (1, 0, a0, b0)
    e2 = (0, 1, -b0 % l, a0)
    d1 = (inv2, 0, (-a0) * inv2 % l, (-b0) * inv2 % l)
    d2 = (0, inv2, b0 * inv2 % l, (-a0) * inv2 % l)
    return e1, e2, d1, d2

out = {}
dot = lambda x, y, l: sum(a * b for a, b in zip(x, y)) % l

# ---- (1) eq (23.1) and j*u+k*v = a+x*b
random.seed(1)
bad = []
for l in [7, 11, 19, 23, 31, 43, 101, 1009, 65537]:
    a0, b0 = (3, 2) if l % 4 == 3 else (pow(l - 1, 1, l), 0)
    # pick a valid a0,b0: brute force smallest solution of a0^2+b0^2=-1
    for aa in range(l):
        for bb in range(l):
            if (aa * aa + bb * bb) % l == l - 1:
                a0, b0 = aa, bb
                break
        else:
            continue
        break
    e1, e2, d1, d2 = plane(l, a0, b0)
    x = random.randrange(l)
    u = tuple((e1[t] + x * d2[t]) % l for t in range(4))
    v = tuple((e2[t] - x * d1[t]) % l for t in range(4))
    for _ in range(50):
        j, k = random.randrange(-3 * l, 3 * l), random.randrange(-3 * l, 3 * l)
        a = tuple((j * e1[t] + k * e2[t]) for t in range(4))          # integral lift
        b = tuple((j * d2[t] - k * d1[t]) for t in range(4))
        ok1 = dot(a, a, l) == 0 and dot(b, b, l) == 0 and dot(a, b, l) == 0
        lhs = tuple((j * u[t] + k * v[t]) % l for t in range(4))
        rhs = tuple((a[t] + x * b[t]) % l for t in range(4))
        ok2 = lhs == rhs
        ok3 = (dot(a, a, l) // 1 == 0) and (dot(a, a, l) % l == 0)
        if not (ok1 and ok2):
            bad.append((l, j, k, ok1, ok2))
out["eq23_1_bad"] = bad
out["eq23_1_checked"] = "9 primes x 50 random (j,k): a.a=b.b=a.b=0 mod l and ju+kv=a+xb"

# ---- (2) exponent bookkeeping for (23.4)
def gamma_exponents(a, b, l):
    """exponents of gamma_P, gamma_Q, gamma_{P+Q} in prod_i (23.2) at (s,t)=(a_i,b_i)."""
    eP = sum(ai * ai for ai in a)
    eQ = sum(bi * bi for bi in b)
    ePQ = sum(ai * bi for ai, bi in zip(a, b))       # delta^{st} -> gamma_{P+Q}^{st}
    return eP, eQ, ePQ

rows = []
for l in [101, 1009, 65537]:
    a0 = b0 = None
    for aa in range(l):
        for bb in range(l):
            if (aa * aa + bb * bb) % l == l - 1:
                a0, b0 = aa, bb
                break
        else:
            continue
        break
    e1, e2, d1, d2 = plane(l, a0, b0)
    j, k = random.randrange(l), random.randrange(l)
    a = tuple((j * e1[t] + k * e2[t]) for t in range(4))
    b = tuple((j * d2[t] - k * d1[t]) for t in range(4))
    eP, eQ, ePQ = gamma_exponents(a, b, l)
    # (23.4): Gamma_P^(eP/l) Gamma_Q^(eQ/l) (Gamma_{P+Q}/(Gamma_P Gamma_Q))^(ePQ/l)
    # with Gamma_X = gamma_X^l: exponents are eP, eQ, ePQ for gamma_P,gamma_Q,gamma_{P+Q}
    # minus the delta denominator: gamma_P^{-ePQ}, gamma_Q^{-ePQ}
    rows.append(dict(l=l, j=j, k=k, div_l=(eP % l == 0 and eQ % l == 0 and ePQ % l == 0),
                     eP=eP, eQ=eQ, ePQ=ePQ,
                     Gamma_P_exp=(eP - ePQ), Gamma_Q_exp=(eQ - ePQ), Gamma_PQ_exp=ePQ,
                     check=(eP - ePQ) % l == 0 and (eQ - ePQ) % l == 0 and ePQ % l == 0))
out["eq23_4"] = rows

# ---- (3) Sec.23.5 cost arithmetic
cost = []
for bits in [128, 192, 256, 384, 512, 1024, 2048, 3072, 4096]:
    l = 1 << bits
    n = 3 + math.ceil(math.log2(l))
    Xn = n * math.log2(n)
    log2T = 2 * Xn
    for c in [1.0, 2.0, 4.0]:
        log2D = c * math.sqrt(n)
        # log2(T + D T + D^2) = log2T + log2(1 + 2^(log2D) + 2^(2 log2D - log2T))
        s = 1 + 2 ** (log2D) + 2 ** (2 * log2D - log2T)
        tot = log2T + math.log2(s)
        cost.append(dict(bits=bits, n=n, Xn=Xn, c=c,
                         log2D_over_Xn=log2D / Xn,
                         ratio_total_over_2Xn=tot / (2 * Xn)))
out["sec23_5_cost"] = cost

json.dump(out, open(__file__.rsplit("/", 1)[0] + "/sums_check.json", "w"), indent=1)
print("eq23_1 bad:", out["eq23_1_bad"])
print("eq23_4:", [(r["l"], r["div_l"], r["check"]) for r in out["eq23_4"]])
print("cost ratios (bits, c, ratio):",
      [(r["bits"], r["c"], round(r["ratio_total_over_2Xn"], 5)) for r in cost])
print("max log2D/Xn:", max(r["log2D_over_Xn"] for r in cost))
