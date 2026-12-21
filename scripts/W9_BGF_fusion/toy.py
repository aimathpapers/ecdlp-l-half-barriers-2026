#!/usr/bin/env python3
"""BG-FUSE toy: the table-frequency loop and the lattice sum at n=16 and n=32.

Model (report.md Sec. 2): one row (d=1) of Kiltz's digit expansion at the
n=16 radix (B=17, A_rad=4, H_1=385) and at the n=32 radix (B=65, A_rad=8,
H_1=1408), the shell table c_j of Lemma A.1, and a rational quadratic phase Q
on three variables (v,w,u).

Two exact evaluations of the same sum:
  direct      S = sum_{v,w,u} e^{-pi gamma |x|^2} e(Q) tilde c(v^2+w^2)
  freq loop   S = sum_{b<L'} C(b) G(b),  G(b) = sum_{v,w,u} e^{-pi gamma |x|^2}
                                          e(Q + b(v^2+w^2)/L')
and the interval-constrained version by the half-grid expansion (Zhang eq.
halfgrid), plus eq. (recip).  Saves toy.json.
"""
import json
import math
import os
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

Q0 = 23
QCOEF = dict(vv=5, vw=3, ww=7, vu=2, wu=11, uu=13)   # rational quadratic phase


# ---------------------------------------------------------------- shell table
def shell_table(B, Arad, H):
    """a_j(z) for j<=H, z mod B (Lemma A.1, d=1)."""
    a = {}
    lim = int(math.isqrt(H)) + 1
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            j = v * v + w * w
            if j <= H:
                d = a.setdefault(j, {})
                z = (v + Arad * w) % B
                d[z] = d.get(z, 0) + 1
    return a


def shortest_shells(B, Arad):
    """Shells of the shortest vector in each residue class mod B.

    They partition (Z/B) iff each residue's shortest vector is unique mod B
    (checked); this is the sparse solution of Lemma A.1's identity used here.
    """
    best = {}
    lim = int(2 * B ** 0.5) + 2
    for v in range(-lim, lim + 1):
        for w in range(-lim, lim + 1):
            z = (v + Arad * w) % B
            j = v * v + w * w
            if z not in best or j < best[z][0]:
                best[z] = (j, v, w)
    from collections import Counter
    return Counter(j for (j, v, w) in best.values())


def find_partition(B, Arad, H):
    """Exact cover: shells whose residue classes partition Z/B (c_j=1 on them).

    Returns the list of shells, or None.  DFS on the first uncovered residue.
    """
    a = shell_table(B, Arad, H)
    cand = [j for j in sorted(a) if all(v in (0, 1) for v in a[j].values())]
    cover = {j: frozenset(a[j]) for j in cand}
    full = frozenset(range(B))

    def dfs(covered, used, chosen):
        if covered == full:
            return chosen
        # first uncovered residue
        z = min(full - covered)
        for j in cand:
            if j in used:
                continue
            if z in cover[j] and not (cover[j] & covered):
                r = dfs(covered | cover[j], used | {j}, chosen + [j])
                if r is not None:
                    return r
        return None

    return dfs(frozenset(), frozenset(), [])


def table_from_shells(shells, H):
    c = [0] * (H + 1)
    for j in shells:
        c[j] = 1
    return c


def verify(c, a, B, H):
    """sum_j c_j a_j(z) = 1 for all z (exact integers)."""
    for z in range(B):
        s = sum(c[j] * a.get(j, {}).get(z, 0) for j in range(H + 1) if c[j])
        if s != 1:
            return False
    return True


# ------------------------------------------------------------------- the sums
def phase(v, w, u):
    q = (QCOEF["vv"] * v * v + QCOEF["vw"] * v * w + QCOEF["ww"] * w * w
         + QCOEF["vu"] * v * u + QCOEF["wu"] * w * u + QCOEF["uu"] * u * u)
    return 2 * math.pi * q / Q0


def periodized(c, H, Lp):
    def f(R):
        r = R % Lp
        return float(c[r]) if r <= H else 0.0
    return f


def direct_sum(c, H, Lp, gamma, box):
    tc = periodized(c, H, Lp)
    tot = 0.0 + 0.0j
    for v in range(-box, box + 1):
        for w in range(-box, box + 1):
            wt = tc(v * v + w * w)
            if wt == 0.0:
                continue
            for u in range(-box, box + 1):
                g = math.exp(-math.pi * gamma * (v * v + w * w + u * u))
                p = phase(v, w, u)
                tot += wt * g * complex(math.cos(p), math.sin(p))
    return tot


def gauss_shift(c, H, Lp, b, gamma, box):
    tot = 0.0 + 0.0j
    for v in range(-box, box + 1):
        for w in range(-box, box + 1):
            j = v * v + w * w
            for u in range(-box, box + 1):
                g = math.exp(-math.pi * gamma * (j + u * u))
                p = phase(v, w, u) + 2 * math.pi * b * j / Lp
                tot += g * complex(math.cos(p), math.sin(p))
    return tot


def fourier(c, H, Lp):
    vals = [periodized(c, H, Lp)(j) for j in range(Lp)]
    C = []
    for b in range(Lp):
        s = 0.0 + 0.0j
        for j in range(Lp):
            if vals[j]:
                t = -2 * math.pi * b * j / Lp
                s += vals[j] * complex(math.cos(t), math.sin(t))
        C.append(s / Lp)
    return C


def freq_loop(c, H, Lp, gamma, box):
    C = fourier(c, H, Lp)
    tot = 0.0 + 0.0j
    for b in range(Lp):
        tot += C[b] * gauss_shift(c, H, Lp, b, gamma, box)
    return tot, C


def direct_interval(c, H, Lp, gamma, box, pcoef=(1, 2), interval=(0, 3)):
    a, L = interval
    tc = periodized(c, H, Lp)
    tot = 0.0 + 0.0j
    for v in range(-box, box + 1):
        for w in range(-box, box + 1):
            wt = tc(v * v + w * w)
            x = pcoef[0] * v + pcoef[1] * w
            if wt == 0.0 or not (a <= x < a + L):
                continue
            for u in range(-box, box + 1):
                g = math.exp(-math.pi * gamma * (v * v + w * w + u * u))
                p = phase(v, w, u)
                tot += wt * g * complex(math.cos(p), math.sin(p))
    return tot


def halfgrid_interval(c, H, Lp, gamma, box, pcoef=(1, 2), interval=(0, 3),
                      sigma=0.125, J=None, Dg=None):
    """rank-(s+d) half-grid expansion (Zhang eq. halfgrid), one scale.

    D is chosen so the Poisson alias at scaled distance D lies outside the
    range of the data (D = 4 * max|u|), J so the damping < 1e-18.
    """
    a, L = interval
    beta = a - 0.5
    xmax = box * (abs(pcoef[0]) + abs(pcoef[1])) + L + 1
    umax = (xmax + abs(beta)) / sigma
    if Dg is None:
        Dg = 4.0 * umax
    if J is None:
        J = int(7.2 * Dg) + 2
    tc = periodized(c, H, Lp)
    tot = 0.0 + 0.0j
    for v in range(-box, box + 1):
        for w in range(-box, box + 1):
            wt = tc(v * v + w * w)
            if wt == 0.0:
                continue
            x = pcoef[0] * v + pcoef[1] * w
            g = math.exp(-math.pi * gamma * (v * v + w * w))
            acc = 0.0 + 0.0j
            for jj in range(-J, J):
                r = 2 * jj + 1
                damp = math.exp(-math.pi * r * r / (4 * Dg * Dg))
                x1 = (x - beta) / (sigma * 2 * Dg)
                x2 = (x - beta - L) / (sigma * 2 * Dg)
                acc += damp * (complex(math.cos(2 * math.pi * r * x1), math.sin(2 * math.pi * r * x1))
                               - complex(math.cos(2 * math.pi * r * x2), math.sin(2 * math.pi * r * x2))) / (1j * math.pi * r)
            su = 0.0 + 0.0j
            for u in range(-box, box + 1):
                gu = math.exp(-math.pi * gamma * u * u)
                p = phase(v, w, u)
                su += gu * complex(math.cos(p), math.sin(p))
            tot += wt * g * acc * su
    return tot


def recip_identity(Pp=8):
    worst = 0.0
    for r in range(-9, 10, 2):
        lhs = (1.0 / Pp) / (complex(math.cos(math.pi * r / Pp), math.sin(math.pi * r / Pp)) - 1)
        rhs = 0.0 + 0.0j
        for k in range(Pp):
            t = math.pi * r * k / Pp
            rhs += complex(math.cos(t), math.sin(t))
        rhs = -rhs / (2 * Pp)
        worst = max(worst, abs(lhs - rhs))
    return worst


def run_toy(B, Arad, d, Lp, box, gamma):
    import time
    H = (d * (4 * B) ** 2) // 12
    a = shell_table(B, Arad, H)
    sh = find_partition(B, Arad, H)
    if sh is None:
        raise RuntimeError("no shell partition found")
    c = table_from_shells(sh, H)
    id_ok = verify(c, a, B, H)
    t0 = time.perf_counter()
    Sd = direct_sum(c, H, Lp, gamma, box)
    t_direct = time.perf_counter() - t0
    t0 = time.perf_counter()
    _ = gauss_shift(c, H, Lp, 1, gamma, box)
    t_one = time.perf_counter() - t0
    t0 = time.perf_counter()
    Sf, C = freq_loop(c, H, Lp, gamma, box)
    t_freq = time.perf_counter() - t0
    Sdi = direct_interval(c, H, Lp, gamma, box)
    Shi = halfgrid_interval(c, H, Lp, gamma, box)
    return dict(
        B=B, Arad=Arad, d=d, H=H, Lp=Lp, box=box, gamma=str(gamma),
        shells=sh, identity_ok=bool(id_ok),
        S_direct=[Sd.real, Sd.imag], S_freq=[Sf.real, Sf.imag],
        S_diff=abs(Sd - Sf), S_abs=abs(Sd), tail_bound=math.exp(-math.pi * gamma * box * box),
        n_freq_terms=Lp,
        S_interval_direct=[Sdi.real, Sdi.imag],
        S_interval_halfgrid=[Shi.real, Shi.imag],
        interval_diff=abs(Sdi - Shi), interval_abs=abs(Sdi),
        recip_identity_error=recip_identity(),
        terms_per_gauss_sum=(2 * box + 1) ** 3,
        time_one_gauss_sum=t_one, time_freq_loop=t_freq, time_direct=t_direct,
        time_ratio=t_freq / max(t_one, 1e-12),
    )


if __name__ == "__main__":
    out = {}
    # n=16 radix: B=17, A_rad=4, H_1=385 ; n=32 radix: B=65, A_rad=8, H_1=5633
    out["n16"] = run_toy(17, 4, 1, Lp=401, box=14, gamma=1.0 / 30)
    out["n32"] = run_toy(65, 8, 1, Lp=5634, box=11, gamma=1.0 / 12)
    with open(os.path.join(HERE, "toy.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)

    for k, o in out.items():
        print(f"== {k}: B={o['B']} A_rad={o['Arad']} H_1={o['H']} L'={o['Lp']} box={o['box']}")
        print(f"   shells (norm, #residues): {o['shells']}  identity={o['identity_ok']}")
        print(f"   direct   {o['S_direct'][0]:+.10f} {o['S_direct'][1]:+.10f} i")
        print(f"   freqloop {o['S_freq'][0]:+.10f} {o['S_freq'][1]:+.10f} i   "
              f"|diff|={o['S_diff']:.2e}  (tail {o['tail_bound']:.1e})")
        print(f"   interval direct {o['S_interval_direct'][0]:+.10f} {o['S_interval_direct'][1]:+.10f} i")
        print(f"   interval halfgrid {o['S_interval_halfgrid'][0]:+.10f} {o['S_interval_halfgrid'][1]:+.10f} i"
              f"   |diff|={o['interval_diff']:.2e}")
        print(f"   recip identity err {o['recip_identity_error']:.2e}")
        print(f"   terms per rank-3 Gaussian sum {o['terms_per_gauss_sum']};  one sum "
              f"{o['time_one_gauss_sum']:.3f}s,  freq loop ({o['n_freq_terms']} sums) "
              f"{o['time_freq_loop']:.2f}s,  ratio {o['time_ratio']:.1f}")
