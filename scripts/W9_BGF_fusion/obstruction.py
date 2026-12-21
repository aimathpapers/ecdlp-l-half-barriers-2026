#!/usr/bin/env python3
"""BG-FUSE obstruction measurements: cubicity, non-lattice support, cosets,
Gaussian-window control, linear control.

Exact (fractions.Fraction) or integer arithmetic where possible.  Saves
obstruction.json.
"""
import json
import math
import os
from fractions import Fraction as Fr

import toy

HERE = os.path.dirname(os.path.abspath(__file__))
B16, ARAD16, D16, S16, HP = 17, 4, 4, 12, 11
H16 = (D16 * (4 * B16) ** 2) // 12          # 1541
LP16 = 8 * HP * (H16 + 1)                   # 135696 (digit table, n=16)
B32, ARAD32, D32, S32 = 65, 8, 6, 18
H32 = (D32 * (4 * B32) ** 2) // 12          # 33800
LP32 = 8 * HP * (H32 + 1)                   # 2974488 (digit table, n=32)


# ------------------------------------------------------------------ cubicity
def cube_diff(f, a, b, c):
    """third mixed forward difference  D_a D_b D_c f  at the origin (exact)."""
    def add(u, v):
        return (u[0] + v[0], u[1] + v[1], u[2] + v[2])
    z = (0, 0, 0)
    return (f(add(add(a, b), c)) - f(add(a, b)) - f(add(a, c)) - f(add(b, c))
            + f(a) + f(b) + f(c) - f(z))


def cubicity(LP, label):
    """Phi(z,b) = Q(z) + b J(z)/L'  (J quadratic vs linear)."""
    out = {}
    for name, J in [("J=v^2+w^2", lambda v, w: v * v + w * w),
                    ("J=v^2+vw+w^2", lambda v, w: v * v + v * w + w * w),
                    ("J=v+4w (linear)", lambda v, w: v + 4 * w)]:
        def Phi(t):
            v, w, b = t
            return Fr(b) * J(v, w) / Fr(LP)
        d_vv = cube_diff(Phi, (1, 0, 0), (1, 0, 0), (0, 0, 1))
        d_ww = cube_diff(Phi, (0, 1, 0), (0, 1, 0), (0, 0, 1))
        d_vw = cube_diff(Phi, (1, 0, 0), (0, 1, 0), (0, 0, 1))
        out[name] = dict(D_b_D_v_D_v=str(d_vv), D_b_D_w_D_w=str(d_ww),
                         D_b_D_v_D_w=str(d_vw),
                         cubic=bool(d_vv != 0 or d_ww != 0 or d_vw != 0))
    out["Lp"] = LP
    out["label"] = label
    return out


# --------------------------------------------------- closure of the support
def closure_failure():
    out = {}
    for j0 in (0, 1, 5):
        S = [(v, w) for v in range(B16) for w in range(B16)
             if (v * v + w * w) % B16 == j0]
        bad = tot = 0
        wit = None
        for a in S:
            for b in S:
                tot += 1
                s = ((a[0] + b[0]) % B16, (a[1] + b[1]) % B16)
                if (s[0] * s[0] + s[1] * s[1]) % B16 != j0:
                    bad += 1
                    if wit is None and a != b:
                        wit = (a, b, s)
        out[f"s2_j{j0}"] = dict(size=len(S), pairs=tot, failing=bad, witness=str(wit))

    def dist_sum_squares(B, s):
        sq = {}
        for z in range(B):
            sq[z * z % B] = sq.get(z * z % B, 0) + 1
        dist = {0: 1}
        for _ in range(s):
            nd = {}
            for a, ca in dist.items():
                for b, cb in sq.items():
                    nd[(a + b) % B] = nd.get((a + b) % B, 0) + ca * cb
            dist = nd
        return dist

    for label, B, s, LP in [("n16", B16, S16, LP16), ("n32", B32, S32, LP32)]:
        dist = dist_sum_squares(B, s)
        tot = B ** s
        out[f"{label}_sum_of_squares"] = dict(
            s=s, B=B, total=tot,
            count_min=min(dist.values()), count_max=max(dist.values()),
            log2_count=math.log2(max(dist.values())),
            log2_Lp=math.log2(LP), Lp=LP,
            log2_Lp_pow_s_minus_1=(s - 1) * math.log2(LP),
            ratio_log2=(s - 1) * math.log2(LP) - math.log2(LP),
            density=dist[0] / tot)
    return out


# --------------------------------------------------------- linear control
def linear_control():
    """If the invariant is linear (J = v+4w) the fused phase is bilinear:
    the frequency sum is a sublattice sum.  Check numerically."""
    c = toy.table_from_shells(toy.find_partition(B16, ARAD16, H16), H16)
    Lp = 401
    box = 14
    gamma = 1.0 / 30
    tc = toy.periodized(c, H16, Lp)
    C = []
    for b in range(Lp):
        s = 0.0 + 0.0j
        for j in range(Lp):
            w = tc(j)
            if w:
                t = -2 * math.pi * b * j / Lp
                s += w * complex(math.cos(t), math.sin(t))
        C.append(s / Lp)
    Sd = 0.0 + 0.0j
    for v in range(-box, box + 1):
        for w in range(-box, box + 1):
            wt = tc(v + 4 * w)
            for u in range(-box, box + 1):
                g = math.exp(-math.pi * gamma * (v * v + w * w + u * u))
                p = toy.phase(v, w, u)
                if wt:
                    Sd += wt * g * complex(math.cos(p), math.sin(p))
    Sf = 0.0 + 0.0j
    for b in range(Lp):
        if abs(C[b]) < 1e-14:
            continue
        acc = 0.0 + 0.0j
        for v in range(-box, box + 1):
            for w in range(-box, box + 1):
                for u in range(-box, box + 1):
                    g = math.exp(-math.pi * gamma * (v * v + w * w + u * u))
                    p = toy.phase(v, w, u) + 2 * math.pi * b * (v + 4 * w) / Lp
                    acc += g * complex(math.cos(p), math.sin(p))
        Sf += C[b] * acc
    return dict(S_direct=[Sd.real, Sd.imag], S_freq=[Sf.real, Sf.imag],
                diff=abs(Sd - Sf), abs=abs(Sd))


# ------------------------------------------- Gaussian window replaces the group
def window_test():
    """(sqrt(d')/L') sum_{b in Z} e^{-pi d' b^2/L'^2} e(bR/L') ~ 1[R = 0 mod L'].

    Poisson: = sum_m e^{-pi (R - m L')^2/d'}, so the error at |R|=1 is
    ~ e^{-pi/d'}: measured against that prediction.
    """
    out = {}
    Lp = 401
    for dp in (0.1, 0.25, 0.5, 1.0, 2.0):
        delta = dp / Lp ** 2
        pref = math.sqrt(dp) / Lp
        bmax = int(4 * Lp / math.sqrt(dp)) + 5
        worst = 0.0
        for R in list(range(0, 25)) + [Lp // 2, Lp - 1]:
            s = 0.0
            for b in range(-bmax, bmax + 1):
                s += math.exp(-math.pi * delta * b * b) * math.cos(2 * math.pi * b * R / Lp)
            s *= pref
            want = 1.0 if R % Lp == 0 else 0.0
            worst = max(worst, abs(s - want))
        out[str(dp)] = dict(delta=delta, max_err=worst, exp_pred=math.exp(-math.pi / dp))
    out["Lp"] = Lp
    return out


# ------------------------------------------- how far from quadratic (least squares)
def quadratic_fit():
    """Best L2 fit of the fused phase b(v^2+w^2)/L' on the box by a quadratic
    form in (v,w,b) (10 monomials); relative residual."""
    import numpy as np
    Lp = 401
    box = 14
    rows = []
    ys = []
    for v in range(-box, box + 1, 2):
        for w in range(-box, box + 1, 2):
            for b in range(-box, box + 1, 2):
                x = [v * v, v * w, w * w, v * b, w * b, b * b, v, w, b, 1.0]
                rows.append(x)
                ys.append(b * (v * v + w * w) / Lp)
    A = np.array(rows)
    y = np.array(ys)
    coef, res, rank, sv = np.linalg.lstsq(A, y, rcond=None)
    fit = A @ coef
    rel = np.linalg.norm(y - fit) / np.linalg.norm(y)
    return dict(Lp=Lp, box=box, n_points=len(ys), relative_residual=float(rel),
                l2_norm_y=float(np.linalg.norm(y)))


if __name__ == "__main__":
    out = dict(cubicity16=cubicity(LP16, "n16"), cubicity32=cubicity(LP32, "n32"),
               closure=closure_failure(), linear_control=linear_control(),
               window=window_test(), quadratic_fit=quadratic_fit())
    with open(os.path.join(HERE, "obstruction.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)

    for tag in ("cubicity16", "cubicity32"):
        c = out[tag]
        print(f"== cubicity of the fused phase ({c['label']}, L'={c['Lp']}) ==")
        for k, v in c.items():
            if isinstance(v, dict):
                print(f"  {k:18s} D_b D_v D_v={v['D_b_D_v_D_v']}  D_b D_w D_w={v['D_b_D_w_D_w']}"
                      f"  D_b D_v D_w={v['D_b_D_v_D_w']}  cubic={v['cubic']}")
    print()
    print("== closure of {J = j0 mod B} (toy s=2, B=17) ==")
    for k, v in out["closure"].items():
        if k.startswith("s2"):
            print(f"  {k}: |S|={v['size']} pairs={v['pairs']} failing={v['failing']}"
                  f" witness={v['witness']}")
    print()
    for tag in ("n16", "n32"):
        c = out["closure"][f"{tag}_sum_of_squares"]
        print(f"== cosets {tag}: s={c['s']} B={c['B']}  solutions per j0 in "
              f"[{c['count_min']}, {c['count_max']}], log2={c['log2_count']:.3f}")
        print(f"   L'={c['Lp']} log2={c['log2_Lp']:.3f};  L'^(s-1) log2={c['log2_Lp_pow_s_minus_1']:.1f};"
              f"  ratio cosets/freqs = 2^{c['ratio_log2']:.1f}")
    print()
    print("== linear control (J = v+4w): fused phase is bilinear ==")
    print("  |diff|:", out["linear_control"]["diff"])
    print()
    print("== Gaussian window sum_b e^{-pi delta b^2} e(bR/L') vs 1[R=0] ==")
    for dp, v in out["window"].items():
        if isinstance(v, dict):
            print(f"  d'={dp}: max err {v['max_err']:.3e}   e^(-pi/d') = {v['exp_pred']:.3e}")
