#!/usr/bin/env python3
"""ks2_lift_obstruction.py -- test T1 of report.md.

(a) For l in {5,13} and curves E/F_p with l^2 | #E(F_p): for every P in E[l]
    of order l, count the F_p-rational lifts  N(P) = #{P~ in E(F_p) : [l]P~ = P}.
    Records the structure of E(F_p)[l] (cyclic or (Z/l)^2).
    Purpose: the skeleton's operator A (17.1) needs P~ in E[l^2] with [l]P~ = P;
    when N(P) = 0 no such P~ is rational and the field of definition of P~ has
    degree > 1 (<= l^2, since the Galois orbit lies in the coset P~ + E[l]).

(b) For the plane V_X of (16.1): the multiset {1.w : w in V_X} (1 = all-ones).
    If 1.w is not identically zero on V, it is a nonzero linear functional, so
    c^{1.w} is a nontrivial character of V for any primitive l-th root c; then
    replacing P~ by P~ + T multiplies the w-th summand of S_V by c^{1.w} and
    S_V is NOT a scalar multiple of itself.  Only its divisor is canonical.

Writes t1_results.json.
"""
import itertools
import json
import math

# ------------------------------------------------------------------ E(F_p)
def inv(a, p):
    return pow(a % p, p - 2, p)


def add(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        lam = (3 * x1 * x1 + a) * inv(2 * y1, p) % p
    else:
        lam = (y2 - y1) * inv(x2 - x1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def mul(k, P, p, a):
    R, Q = None, P
    while k:
        if k & 1:
            R = add(R, Q, p, a)
        Q = add(Q, Q, p, a)
        k >>= 1
    return R


def curve_points(p, a, b, sq=None):
    if sq is None:
        sq = {}
        for y in range(1, p):
            sq.setdefault(y * y % p, y)
    pts = [None]
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            pts.append((x, 0))
        elif rhs in sq:
            y = sq[rhs]
            pts.append((x, y))
            pts.append((x, p - y))
    return pts


def order_of(P, p, a, N):
    """order of P given N = #E(F_p), by trial division."""
    n = N
    for q in prime_factors(n):
        while n % q == 0 and mul(n // q, P, p, a) is None:
            n //= q
    return n


def prime_factors(n):
    fs, d = [], 2
    while d * d <= n:
        while n % d == 0:
            fs.append(d)
            n //= d
        d += 1
    if n > 1:
        fs.append(n)
    return fs


def is_prime(n):
    if n < 2:
        return False
    for d in range(2, int(n ** 0.5) + 1):
        if n % d == 0:
            return False
    return True


# ------------------------------------------------------------------ (a)
def part_a(l, pmax=400, want_each=6):
    rows = []
    for p in range(11, pmax):
        if not is_prime(p) or (p - 1) % l != 0:
            continue
        sq = {}
        for y in range(1, p):
            sq.setdefault(y * y % p, y)
        for a in range(1, min(p, 12)):
            for b in range(1, min(p, 12)):
                if (4 * a ** 3 + 27 * b ** 2) % p == 0:
                    continue
                pts = curve_points(p, a, b, sq)
                N = len(pts)
                if N % (l * l) != 0:
                    continue
                tors = [R for R in pts if R is not None and mul(l, R, p, a) is None]
                # structure of E(F_p)[l]
                struct = "trivial"
                if len(tors) == l - 1:
                    struct = "Z/l"
                elif len(tors) == l * l - 1:
                    struct = "(Z/l)^2"
                if struct == "trivial":
                    continue
                counts = []
                for P in tors:
                    if order_of(P, p, a, N) != l:
                        continue
                    n = sum(1 for R in pts if mul(l, R, p, a) == P)
                    counts.append(n)
                rows.append(dict(l=l, p=p, a=a, b=b, N=N, struct=struct,
                                 n_P=len(counts), counts=sorted(set(counts)),
                                 hist={str(k): counts.count(k) for k in sorted(set(counts))}))
                have = {s: len([r for r in rows if r["struct"] == s]) for s in ("Z/l", "(Z/l)^2")}
                if all(v >= want_each for v in have.values()):
                    return rows
    return rows


# ------------------------------------------------------------------ (b)
def plane_V(l, a0, b0, X):
    inv2 = (l + 1) // 2
    e1 = (1, 0, a0 % l, b0 % l)
    e2 = (0, 1, (-b0) % l, a0 % l)
    d1 = (inv2, 0, (-a0 * inv2) % l, (-b0 * inv2) % l)
    d2 = (0, inv2, (b0 * inv2) % l, (-a0 * inv2) % l)
    u = tuple((e1[i] + X * d2[i]) % l for i in range(4))
    v = tuple((e2[i] - X * d1[i]) % l for i in range(4))
    V = sorted({tuple((s * u[i] + t * v[i]) % l for i in range(4))
                for s in range(l) for t in range(l)})
    return u, v, V


def a0b0(l):
    for a in range(l):
        for b in range(l):
            if (a * a + b * b + 1) % l == 0:
                return a, b
    return None


def part_b():
    rows = []
    for l, X in [(5, 2), (13, 3), (13, 1), (17, 2), (29, 4), (37, 5), (41, 2),
                 (53, 7), (61, 3)]:
        ab = a0b0(l)
        if ab is None:
            continue
        a0, b0 = ab
        u, v, V = plane_V(l, a0, b0, X)
        vals = [sum(w) % l for w in V]
        hist = {c: vals.count(c) for c in range(l)}
        rows.append(dict(l=l, a0=a0, b0=b0, X=X, nV=len(V),
                         hist=hist, uniform=all(h == l for h in hist.values()),
                         constant=len(set(vals)) == 1,
                         one_dot_u=sum(u) % l, one_dot_v=sum(v) % l))
    return rows


# ------------------------------------------------------------------ (c)
def frobenius_M(p, N, l):
    """When E[l] subset E(F_p) and l^2 | N: pi = 1 + l*M on E[l^2];
    tr M = (t-2)/l, det M = (p - 1 - l*tr M)/l^2, both exact integers.
    Orbit of any P~ with [l]P~ = P has size l iff M is invertible mod l."""
    t = p + 1 - N
    if t % l != 2 % l or (p - 1) % l != 0:
        return None
    trM = (t - 2) // l
    num = p - 1 - l * trM
    if num % (l * l) != 0:
        return None
    detM = num // (l * l)
    return dict(t=t, trM=trM, detM=detM, detM_mod_l=detM % l,
                invertible=(detM % l) != 0,
                orbit_size=(l if detM % l else 1))


def part_c():
    """The F6 audit's own curve (F6 Sec.5, K0): E: y^2 = x^3 + 15 over F_157,
    P = (1,4) of order 13, #E = 169 = 13^2."""
    p, a, b, l = 157, 0, 15, 13
    pts = curve_points(p, a, b)
    N = len(pts)
    P = (1, 4)
    assert mul(l, P, p, a) is None and P in pts
    lifts = sum(1 for R in pts if mul(l, R, p, a) == P)
    tors = [R for R in pts if R is not None and mul(l, R, p, a) is None]
    return dict(p=p, a=a, b=b, l=l, N=N, P=P, n_E_l=len(tors) + 1,
                lifts_in_Fp=lifts, lifts_abstract=l * l,
                frob=frobenius_M(p, N, l))


if __name__ == "__main__":
    out = {"part_a": [], "part_b": part_b(), "part_c": part_c()}
    for l in (5, 13):
        out["part_a"] += part_a(l)

    print("== T1(a): F_p-rational lifts of P in E[l] to E[l^2] ==")
    print(f"{'l':>3} {'p':>5} {'a':>4} {'b':>4} {'#E':>6} {'E[l]':>9} "
          f"{'#P':>3}  histogram of N(P)")
    for r in out["part_a"]:
        print(f"{r['l']:3d} {r['p']:5d} {r['a']:4d} {r['b']:4d} {r['N']:6d} "
              f"{r['struct']:>9} {r['n_P']:3d}  {r['hist']}")

    print("\n== T1(b): the character twist, {1.w : w in V_X} ==")
    print(f"{'l':>3} {'a0':>3} {'b0':>3} {'X':>3} {'|V|':>4}  hist over F_l   uniform constant")
    for r in out["part_b"]:
        h = r["hist"]
        print(f"{r['l']:3d} {r['a0']:3d} {r['b0']:3d} {r['X']:3d} {r['nV']:4d}  "
              f"{[h[c] for c in sorted(h)]}  {r['uniform']}  {r['constant']}")

    with open("t1_results.json", "w") as f:
        json.dump(out, f, indent=1)

    # summary
    print("\n== T1(c): the F6 K0 curve  E: y^2 = x^3 + 15 over F_157, P = (1,4), l = 13 ==")
    c = out["part_c"]
    print(f"#E(F_157) = {c['N']},  #E[13](F_157) = {c['n_E_l']},  P = {c['P']}")
    print(f"lifts P~ in E(F_157) with [13]P~ = P:  {c['lifts_in_Fp']}"
          f"   (abstractly l^2 = {c['lifts_abstract']} exist in E[169])")
    f = c["frob"]
    print(f"pi = 1 + 13 M on E[169]:  t = {f['t']}, tr M = {f['trM']}, det M = {f['detM']}"
          f"  -> M invertible mod 13: {f['invertible']}  -> orbit size {f['orbit_size']}")
    print("  => F_157(P~) has degree 13 = l; the operator A of (17.1) and S_V are not F_157-rational.")

    print("\n== summary ==")
    z = [r for r in out["part_a"] if r["counts"] == [0]]
    print(f"curves with l^2 | #E: {len(out['part_a'])};  with N(P)=0 for every P: {len(z)}")
    print(f"  by structure: {sorted({r['struct'] for r in out['part_a']})}")
    print(f"  (Z/l)^2 curves: {[ (r['l'],r['p'],r['N']) for r in out['part_a'] if r['struct']=='(Z/l)^2' ]}")
    print(f"  Z/l  curves:    {[ (r['l'],r['p'],r['N']) for r in out['part_a'] if r['struct']=='Z/l' ]}")
    print(f"part_b: uniform for all {len(out['part_b'])} instances: "
          f"{all(r['uniform'] for r in out['part_b'])};  "
          f"constant for any: {any(r['constant'] for r in out['part_b'])}")
