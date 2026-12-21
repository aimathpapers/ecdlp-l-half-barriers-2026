#!/usr/bin/env python3
"""F7-dstar-reduction: arithmetic for report.md.

Everything below is recomputed from formulas quoted in the sources:

  Kiltz 2612.03048v1: (2.1) parameters; App. C Thm C.1 (P, M, l0, A0);
    App. D.1 (R, D, J); App. D.2 (l1, A1, P_j); (D.4); App. E Lemma E.1 and
    its proof ((E.1)-(E.2), T, H_T, 3^m, W' = ceil(40 W^{3/5}), N_p,
    "unrestricted lattice rank ... exactly s+m+2mk"); App. I (P_f, W_f, N_f);
    App. J.1 (J.1), J.2 (m=2d, k=O(log log(n+4))), J.3 (2(s+2d+4dk)).
  B2-explicit-dstar report: sec 1 (parameters), 3.5 items 15-18 (chain),
    3.7 (core total), 5 (lower bound), 6 (avoidability).
  C4-gaussian-rank report: 1.1-1.2 (c_G=14), 2.2 (rank blocks), 2.4 (c_F
    floor ~2), 4.1 (lever table), 4.3 (path-count lower bound).

Pure stdlib.  Run:  python3 verify.py
"""

import math

N = 259
SQN = math.sqrt(N)
LOG2N = math.log2(N)
A = 17
D = 11
G = 2
B = 65537
LOGB = math.log2(B)
LEAD = 108.092            # B2 sec 1: 2 log2 Y + (d/2) log2 n
RHO = 128.0
CORE = 16991.0            # B2 sec 3.7
GAUSS = 14 * 429          # B2 sec 3.5 item 17
RESID = CORE - 2 * GAUSS  # 4,979 bits: every non-Gaussian term
S, M, K = 55, 22, 8
RANK = S + M + 2 * M * K
LOG2NF = 2 * math.log2(8 * 2 * (62994776078 + 1))   # B2 sec 5: two digit tables
Wsat = 2 * 41 ** 2.5
NP0 = 22 * math.log2(2 * 3 ** 8 * math.ceil(24 * (1 + Wsat)))   # 718.5
RESID0 = RESID - NP0      # 4,260.5: the 12 non-Gaussian, non-path terms


def ceil_log2(x):
    return math.ceil(math.log2(x))


def k_rule(B0, rate=0.6):
    """least k with rate^k * ceil(log2(2 B0)) <= 1 (Kiltz App. E)."""
    L = ceil_log2(2 * B0)
    k = 0
    while rate ** k * L > 1:
        k += 1
    return k, L


def W_iter(B0, k, rate=0.6, c=41.0):
    """W_j <= c W_{j-1}^rate, W_0 = 2 B0 (Kiltz App. E: W' <= 41 W^{3/5})."""
    W = 2.0 * B0
    for _ in range(k):
        W = c * W ** rate
    return W


def log2Np(k, m, Wk):
    return m * math.log2(2 * 3 ** k * math.ceil(24 * (1 + Wk)))


def W_exact(k, m=M):
    """Iterate the proof's own recurrence exactly: A = least even >= W^{1/5},
    T = A^2+1, H_T = floor(4 m T^2/3), ||y'||^2 <= (4/3) m T^3 + 2 m W^2/T^2
    + 2 H_T/T, W' = sqrt(.../m).  (Kiltz App. E, (E.2).)"""
    W = 2.0 ** 48.35
    for _ in range(k):
        A = 2 * math.ceil(W ** 0.2 / 2)
        T = A * A + 1
        HT = math.floor(4 * m * T * T / 3)
        val = (4.0 / 3.0) * m * T ** 3 + 2 * m * W * W / (T * T) + 2 * HT / T
        W = math.sqrt(val / m)
    return W


def core_bound(cG, r, lp=NP0):
    """core = RESID0 + log2 N_p + 2 c_G r   (RESID0 = 4,260.5 fixed)."""
    return RESID0 + lp + 2.0 * cG * r


def line(ch="-", n=78):
    print(ch * n)


def main():
    line("=")
    print("0. Reproduce B2 / C4 at n=259")
    print(f"   a={A} d={D} g={G} B={B} log2 B={LOGB:.5f} s={S} m=2d={M}")
    print(f"   log2 Y = g log2 B = {G*LOGB:.3f};  2 log2 Y = {2*G*LOGB:.3f}")
    print(f"   (d/2) log2 n = {D/2*LOG2N:.3f};  leading term = "
          f"{2*G*LOGB + D/2*LOG2N:.3f}")
    print(f"   threshold 128 - leading = {RHO - LEAD:.2f} bits")
    print(f"   r = s+m+2mk = {S}+{M}+{2*M*K} = {RANK};  c_G r = 14*{RANK} = {GAUSS}")
    print(f"   core = {CORE:.0f};  residual (all non-Gaussian terms) = {RESID:.0f}"
          f" = {RESID/SQN:.1f} sqrt n")
    print(f"   RESID0 (residual without N_p) = {RESID0:.1f}")
    print(f"   W_k bound 2*41^(5/2) = {Wsat:,.1f};  log2 N_p(k=8,m=22) = "
          f"{NP0:.1f}  (C4: 718.5)")

    line("=")
    print("1. Anatomy of N_p and r at n=259")
    print(f"   N_p = (2 * 3^k * ceil(24(1+W_k)))^m")
    print(f"   log2 N_p = m*[1 + k log2 3 + log2(24(1+W_k))]")
    print(f"            = {M}*[1 + {K}*{math.log2(3):.4f} + "
          f"{math.log2(24*(1+Wsat)):.4f}] = {NP0:.1f}")
    print(f"   pieces: 2^m = {M} bits;  3^(mk) = {M*K*math.log2(3):.1f} bits;"
          f"  final enumeration = {M*math.log2(24*(1+Wsat)):.1f} bits")
    print(f"   rank:   s = {S} (digit variables);  m = {M} (Fourier+reciprocal);"
          f"  2mk = {2*M*K} (short-box tower)")
    print(f"   fractions of r: s {S/RANK*100:.1f}%, m {M/RANK*100:.1f}%, "
          f"2mk {2*M*K/RANK*100:.1f}%")
    print("   a lower count on the same enumeration (final ball contains the")
    print("   cube {0..W_k}^m, and all 2^m endpoint and 3^(mk) difference terms):")
    low = M * 1 + M * K * math.log2(3) + M * math.log2(Wsat)
    print(f"   log2 N_p^lower >= m + mk log2 3 + m log2 W_k = {low:.1f}")
    print(f"   (proof's upper count {NP0:.1f}; gap {NP0-low:.1f} bits = the")
    print("   constants e^pi, 24 and the ceiling)")
    print(f"   lower bound on the described algorithm with the 2^r first step:")
    print(f"   log2 work >= {low:.1f} + {RANK} = {low+RANK:.1f};  log2 D_* >= "
          f"{low+RANK-LEAD:.1f};  K >= {(low+RANK-LEAD)/SQN:.1f}")
    print(f"   with the proof's upper count: log2 D_* >= {NP0+RANK-LEAD:.1f}, "
          f"K >= {(NP0+RANK-LEAD)/SQN:.1f}")
    print(f"   C4 sec 4.3 (conservative, no +r): {NP0-LEAD:.1f}, "
          f"K >= {(NP0-LEAD)/SQN:.1f}")

    line("=")
    print("2. Lever k: what k is forced by the precision chain")
    Hd = math.floor(D * (4 * B) ** 2 / 12)
    U = 2 * (Hd + 1)
    log2Bs = S * math.log2(1 + math.ceil(math.sqrt(U)))
    print(f"   H_d = {Hd:,};  sqrt(2(H_d+1)) = {math.sqrt(U):,.0f}; "
          f"log2 B_* = s log2(1+ceil sqrt U) = {log2Bs:.1f}")
    P = 591283
    print(f"   B2: P (the (D.4) precision = M of Thm C.1) = {P:,}")
    R = P + log2Bs + 20 * D + 40
    J = 8 * R * R
    l1 = 8 * (P + log2Bs + D * math.log2(8 * J) + 40)
    A1 = 64 * J + 4 * l1
    B0 = max(J, A1)
    print(f"   R = P + b + 20d + 40 = {R:,.0f};  J = 8R^2 = 2^{math.log2(J):.2f}; "
          f"l1 = 2^{math.log2(l1):.2f}; A1 = 2^{math.log2(A1):.2f}")
    print(f"   B0 = max(J,A1) = 2^{math.log2(B0):.2f}; "
          f"log2(2B0) = {math.log2(2*B0):.2f}; k = {k_rule(B0)[0]}")
    print("   k=7 needs ceil(log2(2B0)) <= 35 (0.6^7*35 = "
          f"{0.6**7*35:.3f} <= 1; 0.6^7*36 = {0.6**7*36:.3f} > 1)")
    print("   k=8 needs ceil(log2(2B0)) <= 59 (0.6^8*59 = "
          f"{0.6**8*59:.3f} <= 1)")
    print("   floor: R >= M + log2 B_* + 20d + 40, and M >= 5*h'*P_f")
    print("   with P_f = P_0 + log2 B_* + h' log2 A_* + 12 >= log2 B_*")
    for hp in (2, 3, 6, 12, 13):
        Pf = 1138 + log2Bs + hp * 564 + 12
        Mlow = 5 * hp * Pf
        Rlow = Mlow + log2Bs + 20 * D + 40
        Blow = 512 * Rlow ** 2          # 64 J, J = 8 R^2
        print(f"   h'={hp:>2}: P_f={Pf:>7,.0f}  M>={Mlow:>8,.0f}  R>={Rlow:>9,.0f}"
              f"  log2(2B0)>={math.log2(2*Blow):.2f}  -> k>={k_rule(Blow)[0]}")
    print("   k=7 needs M <= 45,000 (R <= 46,340, J <= 2^34): with h'=2")
    print("   M = 32,920 -> k=7; with h' >= 3 -> k=8.  k=6 needs R <= 45")
    print("   (since B0 >= 512 R^2 and log2(2B0) <= 21): impossible.")
    print("   The paper's own table count: h <= 2g+2 = 6 (Prop 8.1 proof),")
    print("   so h' >= 3 -> k=8 is forced.  [VERIFIED arithmetic]")

    line("=")
    print("3. Lever: the constant 41 in W' <= 41 W^{3/5}")
    print("   Kiltz uses T <= 10 W^{2/5} and gets ||y'||^2 < 1400 m W^{6/5},")
    print("   i.e. W' = sqrt(1400) W^{3/5} ~ 37.4 -> ceil(40 W^{3/5}) <= 41 W^{3/5}.")
    print("   T = A^2+1 with A the least even >= W^{1/5}, so T <= (W^{1/5}+2)^2+1:")
    for W0 in (2 ** 48.35, 2 ** 20, 2 ** 10):
        Aev = 2 * math.ceil(W0 ** 0.2 / 2)
        T = Aev ** 2 + 1
        print(f"   W=2^{math.log2(W0):.1f}: T/W^(2/5) = {T/W0**0.4:.3f}")
    c_tight = math.sqrt(4.0 / 3.0 + 2.0)   # (4/3) m T^3 + 2 m W^2/T^2
    print(f"   asymptotic constant c = sqrt(4/3 + 2) = {c_tight:.3f}  (vs 41)")
    print("   BUT the exact recurrence (least even A, +1 in T, floor in H_T)")
    print("   stalls at small W: W_j -> 81.5.  Exact iteration:")
    print(f"   {'k':>3} {'W_k exact':>12} {'log2 Np':>9} {'r':>5} {'core':>8} {'K':>7}")
    for kk in range(1, 11):
        Wk = W_exact(kk)
        lp = log2Np(kk, M, Wk)
        r = S + M + 2 * M * kk
        cval = RESID0 + lp + 2 * 14.0 * r
        print(f"   {kk:>3} {Wk:>12,.1f} {lp:>9.1f} {r:>5} {cval:>8,.0f} {cval/SQN:>7.1f}")
    print(f"   W_8 exact = {W_exact(8):,.1f}; log2 N_p = "
          f"{log2Np(8, M, W_exact(8)):.1f} (proof's bound 718.5; saves "
          f"{NP0 - log2Np(8, M, W_exact(8)):.1f} bits)")
    print(f"   best exact k = 1: W_1 = {W_exact(1):,.1f}, log2 N_p = "
          f"{log2Np(1, M, W_exact(1)):.1f}, core = "
          f"{RESID0 + log2Np(1, M, W_exact(1)) + 2*14*121:,.0f}")

    line("=")
    print("4. Lever k optimised for the bound (the proof's rule is not optimal)")
    print("   core(k) = RESID0 + log2 N_p(k) + 2 c_G r(k), r(k) = s+m+2mk")
    for c, lab in ((41.0, "proof's constant c=41 (raw iteration)"),):
        print(f"   --- {lab}")
        print(f"   {'k':>3} {'W_k':>12} {'log2 Np':>9} {'r':>5} {'core':>8} {'K':>7}")
        for kk in range(1, 11):
            Wk = W_iter(2 ** 48.35, kk, c=c)
            lp = log2Np(kk, M, Wk)
            r = S + M + 2 * M * kk
            cval = RESID0 + lp + 2 * 14.0 * r
            print(f"   {kk:>3} {Wk:>12,.1f} {lp:>9.1f} {r:>5} {cval:>8,.0f}"
                  f" {cval/SQN:>7.1f}")
    print("   the exact-recurrence table (best k=1, core 8,464) is in sec 3.")
    print("   the proof's rule picks k=8 (least k with (3/5)^k log2(2B0) <= 1);")
    print("   the cost-optimal k is 5 (c=41) or 1 (exact recurrence).")
    print("   note: iterating from W_0=2^48.35 with c=41 gives W_8=16,359 and")
    print("   log2 N_p=709.8; the proof's saturated bound 2*41^{5/2} gives the")
    print("   718.5 used in B2/C4 and in the table of sec 8 (difference 8.7 bits).")

    line("=")
    print("5. Lever: the expansion factors (2^m, 3^{mk}, final (24(1+W_k))^m)")
    print(f"   2^m endpoint choices: {M} bits  (Kiltz (D.4): 2^d)")
    print(f"   3^(mk) difference expansion: {M*K*math.log2(3):.1f} bits "
          "(Kiltz App. E: 'at most 3^m signed terms' per step)")
    print(f"   final enumeration: {M*math.log2(24*(1+Wsat)):.1f} bits "
          "(Kiltz: [e^pi(1+W_k)]^m <= [24(1+W_k)]^m)")
    print(f"   removing the 3^m expansion entirely would leave N_p = "
          f"{NP0 - M*K*math.log2(3):.1f} bits")
    print(f"   the final enumeration alone is >= m log2 W_k = "
          f"{M*math.log2(Wsat):.1f} bits")

    line("=")
    print("6. Lever: rank blocks")
    print("   (a) drop the reciprocal indices k_i (m=2d -> d=11):")
    r_a = S + 11 + 2 * 11 * K
    lp_a = log2Np(K, 11, Wsat)
    print(f"       m=11, r = {r_a}, log2 N_p = {lp_a:.1f}, "
          f"core = {core_bound(14, r_a, lp_a):,.0f}, K = "
          f"{core_bound(14, r_a, lp_a)/SQN:.1f}")
    print("       needs a Gaussian routine with non-quadratic (smooth 1-periodic)")
    print("       weights: open (C4 sec 2.2(2)).")
    print("   (b) drop both j_i and k_i (m=0): r = s = 55, N_p = 1, core = "
          f"{core_bound(14, S, 0.0):,.0f}, K = {core_bound(14, S, 0.0)/SQN:.1f}")
    print("   (c) k=1 with the proof's other terms held fixed (B2's caveat): "
          f"r={S+M+2*M}, core={core_bound(14, S+M+2*M):,.0f}, K="
          f"{core_bound(14, S+M+2*M)/SQN:.1f};")
    print("       a consistent k=1 also raises N_p to 2^927 (c=41) or 2^815")
    print("       (exact recurrence), so the consistent core is "
          f"{core_bound(14, 121, 927.0):,.0f} (K="
          f"{core_bound(14, 121, 927.0)/SQN:.1f}) with c=41, or "
          f"{core_bound(14, 121, log2Np(1, M, W_exact(1))):,.0f} "
          f"(K={core_bound(14, 121, log2Np(1, M, W_exact(1)))/SQN:.1f}) exact.")
    print("   (d) no tower at all (r=s+m=77, N_p=2^22): core = "
          f"{core_bound(14, S+M, 22.0):,.0f}, K = "
          f"{core_bound(14, S+M, 22.0)/SQN:.1f}")
    print("   (e) Gaussian constant c_G (B2: 14 = 2+2*6):")
    for cG, lab in ((14.0, "as proved (c_F=6)"),
                    (2 + 2 * (3 + math.log2(3)), "FWT + exact App. H (c_F=4.585)"),
                    (6.0, "batched preprocessing (c_F=2, floor per C4 sec 2.4)")):
        c = core_bound(cG, RANK)
        print(f"       c_G={cG:>5.2f}  {lab:<48} core={c:>8,.0f} K={c/SQN:>6.1f}")

    line("=")
    print("7. Lever: d (the number of intervals / dimension parameter)")
    print("   leading term L(d) = 2*ceil(a/d)*log2 B + (d/2) log2 n  (exact)")
    for dd in range(5, 18):
        gg = math.ceil(A / dd)
        Ld = 2 * gg * LOGB + dd / 2 * LOG2N
        ss = 2 * gg * dd + dd
        mm = 2 * dd
        rr = ss + mm + 2 * mm * K
        lpp = log2Np(K, mm, Wsat)
        print(f"   d={dd:>2} g={gg} s={ss:>2} m={mm:>2} r={rr:>4} "
              f"L(d)={Ld:>7.2f} budget={RHO-Ld:>6.1f} log2Np={lpp:>7.1f}"
              f" core={core_bound(14, rr, lpp):>8,.0f}")
    print("   the paper's rule d = ceil(sqrt(4n/ceil(log2 n))) = 11 gives")
    print("   L(11)=108.09; the n=259 optimum of L(d) is d=9, L(9)=100.08")
    print("   (g=2 on a plateau d in [9,17], so the smallest d in the plateau")
    print("   wins).  d=9 lowers the leading term 8.0 bits and the budget")
    print("   rises from 19.91 to 27.93 bits; r falls 429 -> 351 and")
    print("   log2 N_p 718.5 -> 587.9.  Still far above the threshold.")

    line("=")
    print("8. Core bound under every lever")
    rows = [
        ("as proved", 14.0, RANK, NP0),
        ("FWT, c_F=4.585", 11.17, RANK, NP0),
        ("c_F=2 floor", 6.0, RANK, NP0),
        ("tight constant, exact k=8", 14.0, RANK, log2Np(8, M, W_exact(8))),
        ("exact recurrence, k=5", 14.0, 297, log2Np(5, M, W_exact(5))),
        ("exact recurrence, k=1 (best)", 14.0, 121, log2Np(1, M, W_exact(1))),
        ("c=41, k=5 (bound optimal)", 14.0, 297, log2Np(5, M, W_iter(2**48.35, 5, c=41.0))),
        ("drop k_i (m=11)", 14.0, 242, log2Np(K, 11, Wsat)),
        ("no tower (r=77)", 14.0, 77, 22.0),
        ("no tower + c_F=2", 6.0, 77, 22.0),
        ("poly-time Gaussian", 0.0, RANK, NP0),
        ("poly-time Gaussian, r=77", 0.0, 77, 22.0),
        ("poly-time Gaussian, r=55", 0.0, 55, 0.0),
    ]
    print(f"   {'scenario':<32} {'r':>4} {'c_G':>6} {'log2Np':>7} {'core':>9} {'K':>7}")
    for name, cG, r, lpp in rows:
        c = core_bound(cG, r, lpp)
        print(f"   {name:<32} {r:>4} {cG:>6.2f} {lpp:>7.1f} {c:>9,.0f} {c/SQN:>7.1f}")

    line("=")
    print("9. What log2 D_* < 19.91 would require")
    print("   (a) upper-bound form: core = 4,260.5 + log2 N_p + 2 c_G r")
    print(f"       even c_G=0, N_p=1, r=0 leaves {RESID0:.0f} bits = "
          f"{RESID0/SQN:.1f} sqrt n:")
    print(f"       the residual must fall by a factor {RESID0/(RHO-LEAD):.0f}.")
    print("   (b) each term of B2 sec 3.7, vs the budget:")
    terms = [("frequency polynomial overhead", 87.9),
             ("frequency D_* (period b-1)", 563.9),
             ("interval expansion N_G", 117.2),
             ("auxiliary prime count", 39.1),
             ("nodes", 557.4),
             ("short-box paths N_p", 718.5),
             ("polynomial arithmetic L_w^10", 482.2),
             ("sec 23 numerical calls", 557.4),
             ("additional balls/radii", 48.2),
             ("sec 15 markings", 557.4),
             ("algebra rank (g0!)^s", 252.2),
             ("number of monomials", 557.4),
             ("chart tuples 4^{4s}", 440.0)]
    for nm, v in terms:
        print(f"       {nm:<34} {v:>7.1f} bits = {v/(RHO-LEAD):>5.1f}x the "
              f"{RHO-LEAD:.1f}-bit budget")
    print(f"       sum = {sum(v for _, v in terms):.1f}")
    print("   (c) lower-bound form: log2 D_* >= log2 N_f + c r - 108.09")
    print(f"       log2 N_f = {LOG2NF:.2f} (B2 sec 5).  Need log2 N_f + c r < 128:")
    for r in (429, 242, 121, 77, 55, 48, 22):
        cstar = (RHO - LOG2NF) / r
        print(f"       r={r:>3}: need c < {cstar:>7.4f} "
              f"(2^(r/{1/cstar:>5.1f}) Gaussian)" +
              ("   IMPOSSIBLE (c<1)" if cstar < 1 else ""))
    print("       with c=1 the rank would have to be <= 48 < s = 55.")
    print(f"       with r=429 and c=1: log2 D_* >= {LOG2NF+429-LEAD:.2f} "
          f"(K={(LOG2NF+429-LEAD)/SQN:.1f})")
    print("   (d) path-count form: need log2 N_p + r < 128; log2 N_p alone")
    print(f"       is {NP0:.1f} (upper) / >= {low:.1f} (lower count)")
    print("   (e) if one insists on the leading-term threshold at d=9 (27.93):")
    print("       still every term above exceeds 27.93 (smallest 39.1)")
    print("   (f) even the continuous relaxation in d cannot help:")
    Lmin = 2 * math.sqrt(N * LOG2N)
    print(f"       min over real d of 2n/d + (d/2)log2 n = 2 sqrt(n log2 n) = "
          f"{Lmin:.2f} bits")
    print(f"       so the budget is at most 128 - {Lmin:.2f} = {128-Lmin:.2f} bits,")
    print(f"       still below the smallest residual term (39.1 bits).")

    line("=")
    print("10. Verdict arithmetic")
    print(f"   best core over all levers (Gaussian free, no tower): "
          f"{RESID0:.0f} bits, K = {RESID0/SQN:.1f}")
    print(f"   threshold: {RHO-LEAD:.2f} bits, K = 1.24")
    print(f"   ratio: {RESID0/(RHO-LEAD):.0f}x")
    print(f"   rank alone r=429 = {429} bits = {429/SQN:.1f} sqrt n > 19.91")
    print(f"   s alone = {S} bits = {S/SQN:.1f} sqrt n > 19.91")
    print(f"   every one of the 13 terms is > 19.91 bits "
          f"(smallest {min(v for _, v in terms):.1f})")


if __name__ == "__main__":
    main()
