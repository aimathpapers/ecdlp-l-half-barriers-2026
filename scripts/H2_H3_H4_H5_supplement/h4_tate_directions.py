"""H4 — independent check of the G10 claim about large-pairings.md §5.

Pure Python (no Sage/numpy/sympy).  Everything here is written from scratch.

Contents
--------
1.  EC arithmetic over F_p, point counting, invariant factors (a,b) of G_l.
2.  Miller's algorithm for the l-Tate pairing
        tau_l(V, Q) = f_{l,V}(Q)^{(q-1)/l}  in  mu_l subset F_q^*,
    for V in E[l], Q in E(F_q).  Degenerate evaluations are avoided by
    shifting Q inside its class mod lE; the diagonal tau(V,V) is recovered
    from bilinearity.  Bilinearity and non-degeneracy are checked.
3.  The two different "direction" statistics for G_l = Z/l^a + Z/l^b:
      RAW  : directions of V_l = [l^{c-1}]A over all A in G_l
             (this is what G10's check_large_pairings.py measured), and
      BAD  : directions of V_l over A with tau_l(V_l, A) = 1
             (this is what §5's "待检查的 V_l" / "at most two directions"
              argument actually needs, because the table contains A:
              "表中已经加入 A，所以只要考虑 tau_l(V_l,A_l)=1 的情形").
4.  The p=19, y^2=x^3+5, N=27, l=3, (a,b)=(2,1) example in full detail.
5.  A census over small primes p <= 31 (all curves y^2=x^3+ax+b).
"""

import sys
from math import gcd

OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------- EC over F_p
def ec_add(P, Q, a, p):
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
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k, P, a, p):
    R = None
    Q = P
    while k:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def ec_neg(P, p):
    return None if P is None else (P[0], (-P[1]) % p)


def ec_points(a, b, p):
    pts = [None]
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            pts.append((x, 0))
        elif pow(rhs, (p - 1) // 2, p) == 1:
            for y in range(p):
                if y * y % p == rhs:
                    pts.append((x, y))
                    pts.append((x, p - y))
                    break
    return pts


def prime_factors(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def group_struct(pts, a, p, N, l, v):
    """(a_inv, b_inv) with a_inv>=b_inv>=0, a_inv+b_inv=v, from |G[l^k]|."""
    counts = {}
    for k in range(1, v + 1):
        lk = l ** k
        counts[k] = sum(1 for P in pts if ec_mul(lk, P, a, p) is None)
    sol = []
    for bb in range(0, v // 2 + 1):
        aa = v - bb
        if all(counts[k] == l ** (min(aa, k) + min(bb, k)) for k in counts):
            sol.append((aa, bb))
    return sol


# ---------------------------------------------------------------- Tate pairing
def g_val(A, B, Q, a, p):
    """l_{A,B}(Q)/v_{A+B}(Q) mod p; None if it is 0/0 or has zero denominator."""
    if A is None or B is None:
        return None
    if A[0] == B[0] and (A[1] + B[1]) % p == 0:
        # A + B = O : l_{A,B} is the vertical line x - x_A, and v_O = 1
        val = (Q[0] - A[0]) % p
        return None if val == 0 else val
    if A == B:
        if A[1] == 0:  # 2-torsion: tangent line is vertical, 2A = O
            val = (Q[0] - A[0]) % p
            return None if val == 0 else val
        lam = (3 * A[0] * A[0] + a) * pow(2 * A[1], -1, p) % p
    else:
        lam = (B[1] - A[1]) * pow(B[0] - A[0], -1, p) % p
    num = (Q[1] - A[1] - lam * (Q[0] - A[0])) % p
    S = ec_add(A, B, a, p)
    if S is None:
        return num
    den = (Q[0] - S[0]) % p
    if den == 0:
        return None
    return num * pow(den, -1, p) % p


def miller(l, V, Q, a, p):
    """f_{l,V}(Q) with div f = l(V) - l(O) - ([l]V); None on degeneracy."""
    f = 1
    T = V
    for bit in bin(l)[3:]:
        g = g_val(T, T, Q, a, p)
        if g is None:
            return None
        f = f * f % p * g % p
        T = ec_add(T, T, a, p)
        if bit == '1':
            g = g_val(T, V, Q, a, p)
            if g is None:
                return None
            f = f * g % p
            T = ec_add(T, V, a, p)
    return f


class Pairing:
    """Tate pairing on E[l] x E(F_q) for one curve and one prime l."""

    def __init__(self, a, p, pts, l, v):
        self.a, self.p, self.l, self.pts = a, p, l, pts
        self.q = p
        self.N = len(pts)
        self.v = v
        # lE = { [l] R }
        lE = set()
        for R in pts:
            lE.add(ec_mul(l, R, a, p))
        self.lE = [S for S in lE]
        # E[l]
        self.El = [P for P in pts if ec_mul(l, P, a, p) is None]
        self.mu = pow(2, (p - 1) // l, p)  # an element of order l (p odd, l | p-1)

    def raw(self, V, Q):
        """tau_l(V,Q) by Miller; None if every shift is degenerate."""
        for S in self.lE:
            Qs = ec_add(Q, S, self.a, self.p) if S is not None else Q
            if Qs is None:
                continue
            f = miller(self.l, V, Qs, self.a, self.p)
            if f is None or f == 0:
                continue
            return pow(f, (self.q - 1) // self.l, self.p)
        return None

    def tau(self, V, Q):
        """tau_l(V,Q) with diagonal filled in by bilinearity."""
        if Q is None or V is None:
            return 1
        r = self.raw(V, Q)
        if r is not None:
            return r
        # Q = V (or V = 0): use Q = Q1 + Q2 with Q1, Q2 != V, O
        for Q1 in self.El:
            if Q1 is None or Q1 == V or Q1 == Q:
                continue
            Q2 = ec_add(Q, ec_neg(Q1, self.p), self.a, self.p)
            if Q2 is None or Q2 == V or Q2 == Q1:
                continue
            r1 = self.raw(V, Q1)
            r2 = self.raw(V, Q2)
            if r1 is not None and r2 is not None:
                return r1 * r2 % self.p
        return None


def check_pairing_props(pr, l, p):
    """bilinearity in both arguments + non-degeneracy on E[l] x E/ lE."""
    bad = 0
    El = pr.El
    # representatives of E/lE: all points
    for V in El:
        for Q in pr.pts[:min(len(pr.pts), 40)]:
            pass
    # bilinear in V
    for _ in range(0):
        pass
    # systematic: for small groups do all triples
    for V1 in El:
        for V2 in El:
            V12 = ec_add(V1, V2, pr.a, p)
            for Q in pr.pts:
                t1 = pr.tau(V1, Q)
                t2 = pr.tau(V2, Q)
                t12 = pr.tau(V12, Q)
                if t1 is None or t2 is None or t12 is None:
                    bad += 1
                    continue
                if t12 != t1 * t2 % p:
                    bad += 1
    # bilinear in Q (second argument): tau(V, Q1+Q2)
    for V in El:
        for Q1 in pr.pts:
            for Q2 in pr.pts:
                t1 = pr.tau(V, Q1)
                t2 = pr.tau(V, Q2)
                t12 = pr.tau(V, ec_add(Q1, Q2, pr.a, p))
                if t1 is None or t2 is None or t12 is None:
                    bad += 1
                    continue
                if t12 != t1 * t2 % p:
                    bad += 1
    # non-degeneracy: V != 0 has some Q with tau != 1
    nd_bad = 0
    for V in El:
        if V is None:
            continue
        if all(pr.tau(V, Q) == 1 for Q in pr.pts):
            nd_bad += 1
    # tau(V, Q) = 1 whenever Q in lE
    le_bad = 0
    for V in El:
        for Q in pr.lE:
            if pr.tau(V, Q) != 1:
                le_bad += 1
    # values lie in mu_l
    val_bad = 0
    for V in El:
        for Q in pr.pts:
            t = pr.tau(V, Q)
            if t is None or pow(t, l, p) != 1:
                val_bad += 1
    return dict(bilinear_bad=bad, nondeg_bad=nd_bad, lE_bad=le_bad, val_bad=val_bad)


def directions_of(pr, V):
    """frozenset of the l-1 nonzero multiples of V (the line spanned)."""
    return frozenset(ec_mul(k, V, pr.a, pr.p) for k in range(1, pr.l))


def primary_part(pts, a, p, N, l, v):
    """G_l = [N/l^v] E ; list of its elements."""
    out = []
    for P in pts:
        A = ec_mul(N // l ** v, P, a, p)
        out.append(A)
    return out


def order_l(A, a, p, l):
    """c with ord(A) = l^c (A in G_l, A != O)."""
    c = 1
    Q = A
    while True:
        Q = ec_mul(l, Q, a, p)
        if Q is None:
            return c
        c += 1


def direction_stats(pr, l, a, p, N, v):
    """(raw dirs, bad dirs, #A, #badA, sizes of raw dirs, sizes of bad dirs)."""
    pts = pr.pts
    G = [A for A in primary_part(pts, a, p, N, l, v)]
    raw = {}
    bad = {}
    nbad = 0
    for A in G:
        if A is None:
            continue
        c = order_l(A, a, p, l)
        V = ec_mul(l ** (c - 1), A, a, p)
        if V is None:
            continue
        D = directions_of(pr, V)
        raw[D] = raw.get(D, 0) + 1
        if pr.tau(V, A) == 1:
            nbad += 1
            bad[D] = bad.get(D, 0) + 1
    return (len(raw), len(bad), len(G), nbad,
            sorted(raw.values()), sorted(bad.values()), raw, bad)


# ---------------------------------------------------------------- 1. example
def example_p19():
    say("== A. the p=19 example: E: y^2 = x^3 + 5 over F_19 ==")
    p, a, b = 19, 0, 5
    pts = ec_points(a, b, p)
    N = len(pts)
    t = p + 1 - N
    D = 4 * p - t * t
    say("N = %d, t = %d, Delta = 4q-t^2 = %d, N factorization = %s"
        % (N, t, D, prime_factors(N)))
    l = 3
    v = prime_factors(N)[l]
    sols = group_struct(pts, a, p, N, l, v)
    say("v_l(N) = %d ; group structure solutions (a,b) = %s" % (v, sols))
    aa, bb = sols[0]
    say("G_3 = Z/3^%d + Z/3^%d  (order %d)" % (aa, bb, 3 ** (aa + bb)))
    pr = Pairing(a, p, pts, l, v)
    say("pairing sanity:", check_pairing_props(pr, l, p))
    nr, nb, nA, nbadA, sraw, sbad, raw, bad = direction_stats(pr, l, a, p, N, v)
    say("elements of G_3: %d ; nonzero: %d" % (nA, nA - 1))
    say("RAW  directions of V_3 over all A: %d (= l+1 = %d) ; sizes %s"
        % (nr, l + 1, sraw))
    say("BAD  directions (tau_3(V_3,A)=1): %d ; #A with tau=1: %d ; sizes %s"
        % (nb, nbadA, sbad))
    # which lines
    say("lines (as sorted nonzero multiples):")
    for D, cnt in sorted(raw.items(), key=lambda kv: -kv[1]):
        inbad = D in bad
        say("   line %s : raw count %2d, bad count %2d" %
            (sorted(D), cnt, bad.get(D, 0)))
    # exact table for the 27 elements: (A, c, V, tau(V,A))
    say("full table A -> (c, V, tau_3(V,A)) for G_3:")
    G = primary_part(pts, a, p, N, l, v)
    seen = {}
    for A in G:
        if A is None:
            continue
        c = order_l(A, a, p, l)
        V = ec_mul(l ** (c - 1), A, a, p)
        tv = pr.tau(V, A)
        key = (c, tuple(sorted(directions_of(pr, V))), tv)
        seen[key] = seen.get(key, 0) + 1
    for key, cnt in sorted(seen.items()):
        say("   c=%d  line=%s  tau(V,A)=%d : %d elements" % (key[0], key[1], key[2], cnt))
    return pr, aa, bb


# ---------------------------------------------------------------- 2. census
def census(primes):
    say("== B. census: all curves y^2=x^3+ax+b over F_p, p <= %d ==" % primes[-1])
    tot = dict(curves=0, cases=0, ab=0, agtb=0, b0=0, b1=0)
    worst_raw_agtb = 0
    worst_bad_agtb = 0
    worst_bad_ab = 0
    raw_agtb_dist = {}
    bad_agtb_dist = {}
    bad_ab_dist = {}
    raw_b1_dist = {}
    bad_b1_dist = {}
    viol_raw_agtb = 0     # raw dirs > 2  (G10's statistic)
    viol_bad_agtb = 0     # bad dirs > 2  (the note's needed statistic)
    viol_bad_ab = 0       # bad dirs > 2 for a=b
    viol_b1_raw = 0       # b=1: raw dirs != 1 (note's b=1 remark)
    viol_b1_bad = 0       # b=1: bad dirs > 1
    pairing_bad = 0
    examples_bad_gt2 = []
    examples_ab_bad = []
    for p in primes:
        for a in range(0, p):
            for b in range(0, p):
                if (4 * a ** 3 + 27 * b ** 2) % p == 0:
                    continue
                pts = ec_points(a, b, p)
                N = len(pts)
                tot['curves'] += 1
                fac = prime_factors(N)
                for l, v in fac.items():
                    if l == p or l == 2:
                        continue
                    if (p - 1) % l != 0:
                        continue  # only d=1 primes: l | q-1
                    sols = group_struct(pts, a, p, N, l, v)
                    if len(sols) != 1:
                        continue
                    aa, bb = sols[0]
                    if bb == 0:
                        tot['b0'] += 1
                        continue
                    pr = Pairing(a, p, pts, l, v)
                    chk = check_pairing_props(pr, l, p)
                    if sum(chk.values()):
                        pairing_bad += 1
                    nr, nb, nA, nbadA, sraw, sbad, raw, bad = direction_stats(pr, l, a, p, N, v)
                    tot['cases'] += 1
                    if aa == bb:
                        tot['ab'] += 1
                        worst_bad_ab = max(worst_bad_ab, nb)
                        bad_ab_dist[nb] = bad_ab_dist.get(nb, 0) + 1
                        if nb > 2:
                            viol_bad_ab += 1
                            if len(examples_ab_bad) < 8:
                                examples_ab_bad.append((p, a, b, N, l, aa, bb, nr, nb, sraw, sbad))
                    else:
                        tot['agtb'] += 1
                        worst_raw_agtb = max(worst_raw_agtb, nr)
                        worst_bad_agtb = max(worst_bad_agtb, nb)
                        raw_agtb_dist[nr] = raw_agtb_dist.get(nr, 0) + 1
                        bad_agtb_dist[nb] = bad_agtb_dist.get(nb, 0) + 1
                        if nr > 2:
                            viol_raw_agtb += 1
                        if nb > 2:
                            viol_bad_agtb += 1
                            if len(examples_bad_gt2) < 10:
                                examples_bad_gt2.append((p, a, b, N, l, aa, bb, nr, nb, sraw, sbad))
                        if bb == 1:
                            tot['b1'] += 1
                            raw_b1_dist[nr] = raw_b1_dist.get(nr, 0) + 1
                            bad_b1_dist[nb] = bad_b1_dist.get(nb, 0) + 1
                            if nr != 1:
                                viol_b1_raw += 1
                            if nb > 1:
                                viol_b1_bad += 1
    say("curves: %d ; (l,curve) cases with b>=1, l odd, l|q-1: %d" % (tot['curves'], tot['cases']))
    say("   a=b: %d ; a>b: %d (of which b=1: %d) ; b=0 skipped: %d"
        % (tot['ab'], tot['agtb'], tot['b1'], tot['b0']))
    say("pairing property failures (curves): %d" % pairing_bad)
    say("")
    say("RAW directions (all A in G_l, G10's statistic):")
    say("   a>b: max = %d ; distribution %s" % (worst_raw_agtb, dict(sorted(raw_agtb_dist.items()))))
    say("   violations of '<=2' (a>b, raw): %d / %d" % (viol_raw_agtb, tot['agtb']))
    say("   b=1 raw direction distribution: %s ; violations of '=1': %d / %d"
        % (dict(sorted(raw_b1_dist.items())), viol_b1_raw, tot['b1']))
    say("")
    say("BAD directions (A with tau_l(V_l,A)=1; what §5's argument needs):")
    say("   a>b: max = %d ; distribution %s" % (worst_bad_agtb, dict(sorted(bad_agtb_dist.items()))))
    say("   violations of '<=2' (a>b, bad): %d / %d" % (viol_bad_agtb, tot['agtb']))
    say("   a=b: max = %d ; distribution %s ; violations of '<=2': %d / %d"
        % (worst_bad_ab, dict(sorted(bad_ab_dist.items())), viol_bad_ab, tot['ab']))
    say("   b=1 bad direction distribution: %s ; violations of '<=1': %d / %d"
        % (dict(sorted(bad_b1_dist.items())), viol_b1_bad, tot['b1']))
    if examples_bad_gt2:
        say("   examples with bad dirs > 2 (a>b): (p,a,b,N,l,a_inv,b_inv,raw,bad,sraw,sbad)")
        for r in examples_bad_gt2:
            say("      ", r)
    if examples_ab_bad:
        say("   examples with bad dirs > 2 (a=b): (p,a,b,N,l,a_inv,b_inv,raw,bad,sraw,sbad)")
        for r in examples_ab_bad:
            say("      ", r)
    return tot


if __name__ == "__main__":
    pr, aa, bb = example_p19()
    say("")
    census([5, 7, 11, 13, 17, 19, 23])
    with open(__file__.replace(".py", ".out"), "w") as f:
        f.write("\n".join(OUT) + "\n")
