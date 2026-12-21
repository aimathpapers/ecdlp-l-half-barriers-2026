#!/usr/bin/env python3
"""CP-1 (narrowed): arithmetic of the transfer.md §5 enumeration claim.

Parameters of transfer.md §5 (lines 125-183):
  ell = least prime == 1 mod 2*m*p*N*(H+1)
  M   = ell(ell^2-1),  J_* = (N ell)^3,  g_* = 1 + J_*,  R_* = J_* + M H
  s   = least even positive integer with p^{a s/2} > 16(g_*+R_*+1)
  Q   = p^{a s},  k = F_Q,  K = F_{Q^m}
Enumeration of C(k) (line 183): all long Weierstrass equations over k (Q^5 of them),
their N-torsion points T in k (<= N^2), symplectic bases theta of D[ell] with
sigma theta = theta g (<= |GL_2(F_ell)|), and evaluation of Phi.
"""

import json, math, sys

def is_prime(n):
    if n < 2: return False
    small = [2,3,5,7,11,13,17,19,23,29,31,37]
    for p in small:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True

def least_prime_1mod(q):
    """least prime == 1 mod q, by trial division search (q ~ 1e6 here)"""
    k = 1
    while True:
        n = k*q + 1
        if is_prime(n):
            return n, k
        k += 1

def params(p, m, N, D, mu, a=1, verbose=True):
    H = 4*(D + mu + 1)*N*N
    q = 2*m*p*N*(H+1)
    ell, kk = least_prime_1mod(q)
    assert ell % q == 1 and is_prime(ell)
    assert ell > H, (ell, H)
    M = ell*(ell*ell - 1)
    Jstar = (N*ell)**3
    gstar = 1 + Jstar
    Rstar = Jstar + M*H
    s = 2
    while True:
        # p^{a s/2} > 16(g_*+R_*+1), exact integer comparison
        lhs = p**(a*s//2) if (a*s) % 2 == 0 else None
        if lhs is not None and lhs > 16*(gstar + Rstar + 1):
            break
        s += 2
    Q = p**(a*s)
    # exact inequality Q+1 > (8 g_*-2) sqrt(Q) + 2 R_*  <=>  (Q+1-2R_*)^2 > (8g_*-2)^2 Q and Q+1>2R_*
    ok_lin = (Q + 1 - 2*Rstar) > 0 and (Q + 1 - 2*Rstar)**2 > (8*gstar - 2)**2 * Q
    # enumeration counts
    n_eq = Q**5                      # long Weierstrass equations over k
    n_T  = N*N                       # N-torsion points per curve (<= N^2)
    GL2  = ell*(ell-1)**2*(ell+1)    # |GL_2(F_ell)|
    n_cand = n_eq * n_T * GL2        # candidates before Phi evaluation
    # #C(k) by Hasse-Weil with genus <= g_*
    hw_lo = Q + 1 - 2*gstar*math.isqrt(Q) - 2
    hw_hi = Q + 1 + 2*gstar*math.isqrt(Q) + 2
    # input bit size
    nbits = 3 + math.ceil(m*math.log2(p))
    base = p**a * m * N * H
    out = dict(p=p, m=m, N=N, D=D, mu=mu, H=H, q_mod=q, ell=ell, ell_k=kk,
               ell_minus_1_over_q=(ell-1)//q, ell_is_prime=is_prime(ell),
               ell_gt_H=ell > H, M=M, Jstar=Jstar, gstar=gstar, Rstar=Rstar,
               s=s, Q=Q, Q_ok=ok_lin,
               log2_ell=math.log2(ell), log2_Q=math.log2(Q),
               log2_gstar=math.log2(gstar), log2_Rstar=math.log2(Rstar),
               log2_sqrtQ=math.log2(Q)/2,
               log2_n_eq=math.log2(n_eq), log2_GL2=math.log2(GL2),
               log2_n_cand=math.log2(n_cand),
               log2_C_lower=math.log2(hw_lo), log2_C_upper=math.log2(hw_hi),
               nbits=nbits,
               exponent_cand=math.log2(n_cand)/math.log2(base),
               exponent_Q=math.log2(Q)/math.log2(base),
               degree_in_2n=math.log2(n_cand)/nbits,
               linnik_5p2_log2=5.2*math.log2(q),
               ratio_ell_to_linnik=math.log2(ell)/(5.2*math.log2(q)),
               )
    if verbose:
        for k, v in out.items():
            if isinstance(v, float): print(f"  {k:24s} = {v:.4f}")
            elif k == 'Q':
                print(f"  {k:24s} = 10^{math.log10(v):.3f}")
            else:
                print(f"  {k:24s} = {v}")
    return out

def log_exponents(p, m, N, D, mu, a=1):
    """log-space version of params(); returns implied exponents in the base
    B = p^a m N H, for rows too large to instantiate."""
    ln = math.log
    H = 4*(D + mu + 1)*N*N
    q = 2*m*p*N*(H+1)
    # Xylouris: least prime == 1 mod q is <= q^5.2 ; use the bound (upper bound on ell)
    log_ell = min(5.2*ln(q), ln(least_prime_1mod(q)[0]) if q < 10**7 else 5.2*ln(q))
    log_J = 3*(ln(N) + log_ell)
    log_g = log_J + ln(1 + math.exp(-log_J))
    log_R = max(log_J, log_ell + ln(3*log_ell) + ln(H))  # M ~ ell^3
    log_Q = 2*(ln(16) + max(log_g, log_R))               # Q <= 256 (g_*+R_*+1)^2
    log_B = a*ln(p) + ln(m) + ln(N) + ln(H)
    return dict(log2_Q=log_Q/math.log(2), log2_cand=5*log_Q/math.log(2),
                exp_Q=log_Q/log_B, exp_cand=5*log_Q/log_B)


if __name__ == "__main__":
    rows = [(3,1,11,13,12),(3,1,11,16,12),(5,1,11,13,12),(2,1,11,13,12),
            (3,1,5,13,6),(3,1,37,13,12)]
    res = []
    for (p,m,N,D,mu) in rows:
        print(f"=== (p,m,N,D,mu)=({p},{m},{N},{D},{mu}) ===")
        res.append(params(p,m,N,D,mu,verbose=(p,m,N)==(3,1,11)))
    with open("cp1_enum_out.json","w") as f:
        json.dump([{k:(str(v) if isinstance(v,int) and v>2**53 else v) for k,v in r.items()} for r in res], f, indent=1)
    print("\nminimal row (3,1,11,13):")
    r = res[0]
    print(f"  ell={r['ell']}  g_*={r['gstar']:.4e}  Q=2^{r['log2_Q']:.1f}=10^{math.log10(r['Q']):.1f}")
    print(f"  #C(k) in [10^{r['log2_C_lower']*0.30103:.1f}, 10^{r['log2_C_upper']*0.30103:.1f}]")
    print(f"  candidates Q^5*N^2*|GL2| = 2^{r['log2_n_cand']:.1f}")
    print(f"  candidates = (p^a m N H)^{r['exponent_cand']:.1f}")
    print("\nuniformity of the exponent (worst case N <= p^12, mu <= N^2, D = p^3):")
    grid = [(2,1,2**12,2**3), (3,1,3**12,3**3), (10**6,1,10**72,10**18),
            (2,1,11,13), (3,1,11,13), (3,2,11,13), (10**6,1,11,13),
            (2,20,11,13), (3,20,11,13)]
    for (p,m,N,D) in grid:
        mu = min(N*N, N*N)  # mu <= N^2 by transfer.md line 59
        e = log_exponents(p,m,N,D,mu)
        print(f"  p={p:<8d} m={m:<3d} N={N:<24d} D={D:<10d} "
              f"log2Q<={e['log2_Q']:8.1f} log2#cand<={e['log2_cand']:9.1f} "
              f"exp_Q<={e['exp_Q']:6.1f} exp_cand<={e['exp_cand']:6.1f}")
