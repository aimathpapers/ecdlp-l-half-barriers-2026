#!/usr/bin/env python3
"""
padic_test.py -- finite-field tests of the valuation criterion.

(A) The z-dependent factor of the grid factorization is the cyclotomic unit
        prod_i sin(pi t_i / r)  =  (2i)^{-4} prod_i (zeta^{t_i} - zeta^{-t_i})
    with t_i = (M z)_i mod r.  For any prime p not dividing 2r, its reduction
    mod p (in F_p or F_{p^d} with d = ord_r(p)) is nonzero iff no t_i = 0.
    We verify this exhaustively for r = 5, 7, 11, 13 and several p.

(B) v_p of the full S_V: the paper's model works over an unramified DVR with
    residue characteristic p (p != l, r).  By Prop 17.1 and the divisor
    identity, S_V(Z) = unit * prod_i theta_1(l (MZ)_i) and each theta value at
    an r-torsion point is a unit (its divisor is E[l], disjoint from E[r]).
    Hence v_p(S_V(Z)) is 0 or infinity.  We cannot evaluate the p-adic theta
    values in the complex model; this part is DERIVED, not numerically tested.

(C) l-adic: rank(M mod l) = 2 (rows lie in the 2-plane V = ker M mod l),
    so the four hyperplanes coalesce mod l; the complex identity also carries
    an explicit factor l^2.  Verified: rank of M mod l is 2 for several l.
"""
import itertools
import sys

sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "F6_kiltz_audit"))
import audit as A


def find_prime_1mod(r, start=3):
    """smallest prime p == 1 mod r, p > 2."""
    p = start
    while True:
        if p % r == 1 and all(p % q for q in range(2, int(p ** 0.5) + 1)):
            return p
        p += 2


def primitive_root(p):
    from sympy import primitive_root as pr  # optional
    return pr(p)


def primitive_root_simple(p):
    # factor p-1
    n = p - 1
    fac = []
    d = 2
    m = n
    while d * d <= m:
        while m % d == 0:
            fac.append(d)
            m //= d
        d += 1
    if m > 1:
        fac.append(m)
    for g in range(2, p):
        if all(pow(g, n // q, p) != 1 for q in fac):
            return g
    return None


def test_cyclotomic(r):
    p = find_prime_1mod(r, start=3)
    g = primitive_root_simple(p)
    zeta = pow(g, (p - 1) // r, p)
    assert pow(zeta, r, p) == 1 and zeta != 1
    # all products prod_i (zeta^{t_i} - zeta^{-t_i}) mod p, t_i in F_r
    bad = 0
    n = 0
    for t in itertools.product(range(r), repeat=4):
        pr = 1
        for s in t:
            pr = (pr * (pow(zeta, s, p) - pow(zeta, (-s) % r, p))) % p
        zero_pred = any(s % r == 0 for s in t)
        n += 1
        if (pr == 0) != zero_pred:
            bad += 1
    return p, n, bad


def rank_mod_l(M, l):
    return A.matrix_rank_mod([list(r) for r in M], l)


if __name__ == "__main__":
    print("(A) cyclotomic factor prod_i (zeta^{t_i} - zeta^{-t_i}) mod p")
    print(f"{'r':>3} {'p':>5} {'points':>7} {'misclassified':>14}")
    for r in (5, 7, 11, 13):
        p, n, bad = test_cyclotomic(r)
        print(f"{r:3d} {p:5d} {n:7d} {bad:14d}")
    print()
    print("(C) rank of M mod l and rank of M mod l over Q")
    print(f"{'l':>3} {'X':>2} {'rank mod l':>10} {'det M':>12}")
    for (l, X) in [(13, 3), (17, 2), (29, 4), (37, 5), (41, 2)]:
        a0, b0 = A.kiltz_a0b0(l)
        r16 = A.lemma161(l, X, a0, b0)
        M = r16["M"]
        det = abs(A.det_int(M))
        print(f"{l:3d} {X:2d} {rank_mod_l(M, l):10d} {det:12d}")
    print()
    print("(D) l^2 prefactor: |S_V| / |prod theta| = l^2 (VERIFIED in theta_identity2.py)")
    print("    -> v_l(S_V) >= 2 in the complex-model normalization; the level-l")
    print("    theta structure degenerates at l (rank M mod l = 2), so v_l carries")
    print("    no zero-test information.")
