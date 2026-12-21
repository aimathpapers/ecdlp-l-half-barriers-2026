#!/usr/bin/env python3
"""IX-1 exp5: does a fast quadratic-phase statistic detect valid pairs?

For E: y^2=x^3+A x+B over F_p, box [0,B], target x_R on E:
  N(x_R)       = # unordered valid pairs (x1<=x2, both on E, S3=0)
  N_box(x_R)   = # (e1,e2) in [0,2B]x[0,B^2] with S3=0 mod p (no squareness)
  N_sq(x_R)    = # such (e1,e2) that also satisfy e1^2-4e2 = integer square
  T1(x_R)      = sum_{e1=0}^{2B} sum_{e2=0}^{B^2} e_p(S3(e1,e2,x_R))
                 (a single quadratic-phase box sum; computable in polylog by
                  Zhang's Theorem `windows`, or here directly in O(B^3))

Reports empirical means vs predictions, and correlation / AUC of |T1|, Re T1,
Im T1 against N.  A statistic that "detects valid pairs" must separate N>0
from N=0.
"""
import time

import numpy as np

import common as C


def random_targets(p, A, B, count, rng):
    """x_R with f(x_R) a nonzero square (non-2-torsion points on E)."""
    out = []
    while len(out) < count:
        x = int(rng.integers(0, p))
        v = C.f(x, A, B, p)
        if v != 0 and C.legendre(v, p) == 1:
            out.append(x)
    return out


def T1_sum(p, A, Bc, Bbox, xR):
    e1 = np.arange(2 * Bbox + 1, dtype=np.int64)
    e2 = np.arange(Bbox * Bbox + 1, dtype=np.int64)
    E1 = e1[:, None]
    E2 = e2[None, :]
    xr2 = (xR * xR) % p
    S = (((E1 * E1 - 4 * E2) % p) * xr2
         - 2 * ((E1 * E2 + A * E1 + 2 * Bc) % p) * xR
         + (E2 - A) ** 2 - 4 * Bc * E1) % p
    return np.exp(2j * np.pi * S / p).sum()


def auc(pos, neg):
    """Mann-Whitney AUC: P(pos > neg) + 0.5 P(tie)."""
    if len(pos) == 0 or len(neg) == 0:
        return float('nan')
    pos = np.asarray(pos)
    neg = np.asarray(neg)
    gt = np.sum(pos[:, None] > neg[None, :])
    eq = np.sum(pos[:, None] == neg[None, :])
    return (gt + 0.5 * eq) / (len(pos) * len(neg))


def run(p, Bbox, T, seed, do_T1=True):
    A, Bc = 3, 5
    rng = np.random.default_rng(seed)
    targets = random_targets(p, A, Bc, T, rng)
    Ns, Nboxs, Nsqs, T1s = [], [], [], []
    t0 = time.time()
    for xR in targets:
        pairs = C.valid_pairs_bruteforce(p, A, Bc, Bbox, xR, curve_only=True)
        Ns.append(len(pairs))
        nb, pts = C.count_all_box_pairs(p, A, Bc, Bbox, xR)
        Nboxs.append(nb)
        nsq = 0
        for (e1, e2) in pts:
            n = e1 * e1 - 4 * e2
            if n >= 0 and C.is_int_square(n) and (C.math.isqrt(n) - e1) % 2 == 0:
                nsq += 1
        Nsqs.append(nsq)
        if do_T1:
            T1s.append(T1_sum(p, A, Bc, Bbox, xR))
    dt = time.time() - t0
    Ns = np.array(Ns)
    Nboxs = np.array(Nboxs)
    Nsqs = np.array(Nsqs)
    print(f"\n--- p={p} B={Bbox} targets={T} (B^2/(2p)={Bbox*Bbox/(2*p):.4f}, "
          f"2B^3/p={2*Bbox**3/p:.3f}, time={dt:.1f}s) ---")
    print(f"N:     mean={Ns.mean():.4f}  max={Ns.max()}  #(N>0)={np.sum(Ns>0)}  "
          f"pred B^2/(2p)={Bbox*Bbox/(2*p):.4f}")
    print(f"N_box: mean={Nboxs.mean():.4f}  max={Nboxs.max()}  "
          f"pred 2B^3/p={2*Bbox**3/p:.3f}")
    print(f"N_sq:  mean={Nsqs.mean():.4f}  max={Nsqs.max()}  "
          f"N_sq>=N always: {np.all(Nsqs>=Ns)}  mean(N_sq-N)={np.mean(Nsqs-Ns):.4f}")
    if do_T1:
        T1 = np.array(T1s)
        mag = np.abs(T1)
        print(f"T1: |T1| mean={mag.mean():.3f} std={mag.std():.3f} "
              f"max={mag.max():.3f}   sqrt(box)={np.sqrt((2*Bbox+1)*(Bbox*Bbox+1)):.1f}")
        pos = Ns > 0
        for name, stat in [("|T1|", mag), ("Re T1", T1.real), ("Im T1", T1.imag)]:
            if np.sum(pos) > 0:
                a = auc(stat[pos], stat[~pos])
                r = np.corrcoef(stat, Ns)[0, 1] if stat.std() > 0 else float('nan')
                print(f"    {name}: AUC(N>0 vs N=0)={a:.3f}  corr(stat,N)={r:+.3f}")
            else:
                print(f"    {name}: no positive targets")
        # also correlation of N_box with T1 (does T1 see the conic count?)
        print(f"    corr(|T1|, N_box)={np.corrcoef(mag, Nboxs)[0,1]:+.3f}")
    return Ns, Nboxs, Nsqs, np.array(T1s) if do_T1 else None


if __name__ == "__main__":
    # regime B ~ p^{1/3}
    run(C.find_prime_3mod4(12), 16, 3000, 1, do_T1=True)
    run(C.find_prime_3mod4(15), 32, 2000, 2, do_T1=True)
    # larger p, B=64 ~ p^{1/3} (fewer targets, T1 is 5e5-point box sum)
    run(C.find_prime_3mod4(18), 64, 500, 3, do_T1=True)
    # p ~ 2^20 sanity (B=128; few targets because the box sum is 4.2M points)
    run(C.find_prime_3mod4(20), 128, 60, 4, do_T1=True)
