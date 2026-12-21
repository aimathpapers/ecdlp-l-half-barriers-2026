#!/usr/bin/env python3
"""
det_scan.py -- |det B| for Kiltz's structured phase matrix, against the
random-symmetric baseline of F2 (probe2.py P11).

B = S'/(2M) with S' the integer phase matrix of kiltz_phase.build_Sprime:
    Q(w) = w^T S' w / (2M),  S'_ii = 2 kappa_i,  S'_ij = kappa_ij - kappa_i - kappa_j,
    kappa_i = h(c_i), kappa_ij = h(c_i + c_j),  h(t) = dlog psi_t(V).

Three h's:
  'real'  : h from an actual elliptic divisibility sequence psi_t(V) over F_p
            (a fresh random curve for each trial -> a distribution);
  'randh' : h an iid uniform function on the values {c_i, c_i+c_j}  (the same
            Hankel structure, random values);
  'sym'   : F2's baseline, S' an iid uniform symmetric integer matrix mod 2M.

Run:  python3 det_scan.py
"""
import json
import random
import sys
import time

import kiltz_phase as K


def instance(d, g, A_rad, B=None):
    B = A_rad * A_rad + 1 if B is None else B
    Y = B ** g
    ms = K.marks(d, g, A_rad, B, Y)
    cs = [mk["c"] for mk in ms]
    return dict(d=d, g=g, A_rad=A_rad, B=B, Y=Y, cs=cs, m=len(cs),
                maxsum=max(cs) + max(cs))


# --------------------------------------------------------------------------
# real elliptic net: pick p = 3 mod 4, p+1 = k*ell with ell prime > 2*maxsum,
# curve y^2 = x^3 + a x has #E = p+1 (trace 0), V of order ell.
# --------------------------------------------------------------------------
def _no_zero_mod(cs, ell):
    """True if no mark c_i and no pair sum c_i+c_j is 0 mod ell (so all psi
    values in the phase are units)."""
    vals = list(cs) + [cs[i] + cs[j] for i in range(len(cs)) for j in range(i, len(cs))]
    return all(v % ell for v in vals)


def pick_p_and_ell(cs, pmin=None, pmax=None, seed=0):
    """Pick a prime ell with max(cs) < ell < 2*max(cs) (so no mark collisions and
    no pair sum = 0 mod ell), and a prime p = 3 mod 4 with p = k*ell - 1
    (k = 0 mod 4), so the j=1728 curve y^2=x^3+ax has #E = p+1 = k*ell."""
    rng = random.Random(seed)
    maxsum = 2 * max(cs)
    ell0 = max(211, max(cs) + 1)
    pmin = 4 * ell0 if pmin is None else pmin
    pmax = max(8 * ell0, 120000) if pmax is None else pmax
    tried = 0
    ell = ell0
    while tried < 300:
        if K._is_prime(ell) and ell < maxsum and _no_zero_mod(cs, ell):
            kmin = max(1, pmin // ell)
            kmax = max(kmin + 2, pmax // ell)
            ks = [k for k in range(kmin, kmax) if k % 4 == 0]
            rng.shuffle(ks)
            for k in ks[:60]:
                p = k * ell - 1
                if K._is_prime(p):
                    return p, ell, k
        ell += 1
        tried += 1
    return None


def real_h(cs, seed=0):
    """h(t) for the needed values, from a real curve; returns (h, M, p, ell)."""
    rng = random.Random(seed)
    maxsum = 2 * max(cs)
    pe = pick_p_and_ell(cs, seed=seed)
    if pe is None:
        return None
    p, ell, k = pe
    N = p + 1
    a, b = rng.randrange(1, p), 0
    V = None
    for _ in range(400):
        x = rng.randrange(p)
        rhs = (x * x * x + a * x) % p
        if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
            continue
        y = K._sqrt_mod(rhs, p)
        Q = K.ec_mul(N // ell, (x, y), a, p)
        if Q is not None and K.ec_mul(ell, Q, a, p) is None:
            V = Q
            break
    if V is None:
        return None
    need = sorted(set(cs) | set(cs[i] + cs[j]
                                for i in range(len(cs)) for j in range(i, len(cs))))
    r = K.net_logs(p, a, b, ell, V, need)
    if r is None:
        return None
    h, M, g = r
    return h, M, p, ell


def sample(kind, inst, ntrials, M, seed):
    rng = random.Random(seed)
    cs, m = inst["cs"], inst["m"]
    out = []
    for t in range(ntrials):
        if kind == "sym":
            S = K.build_Sprime_random_sym(m, M, rng)
        elif kind == "randh":
            S = K.build_Sprime_random_h(cs, M, rng)
        elif kind == "real":
            r = real_h(cs, seed=seed * 1000 + t)
            if r is None:
                continue
            h, M2, p, ell = r
            S = K.build_Sprime(h, cs, M2)
            out.append(K.detB(S, M2))
            continue
        out.append(K.detB(S, M))
    out.sort()
    return out


def summarise(vals):
    if not vals:
        return None
    n = len(vals)
    return dict(n=n, median=vals[n // 2], lo=vals[0], hi=vals[-1])


if __name__ == "__main__":
    Mbase = 1 << 19          # baseline modulus for 'sym' and 'randh'
    out = {}
    print("=== A. Kiltz-natural instances (m = 2dg+d), real elliptic net ===")
    print("%-22s %-3s %-9s %-11s %-11s %-11s %-11s" %
          ("(d,g,A_rad)", "m", "max c+c'", "real median", "randh median",
           "sym median", "(m/12e)^{m/2}"))
    for (d, g, Ar) in ((3, 1, 2), (4, 1, 2), (5, 1, 2), (4, 2, 2)):
        inst = instance(d, g, Ar)
        t0 = time.time()
        v_real = sample("real", inst, 25, Mbase, seed=d * 100 + g)
        v_rand = sample("randh", inst, 200, Mbase, seed=7)
        v_sym = sample("sym", inst, 200, Mbase, seed=11)
        key = "d%dg%dA%d" % (d, g, Ar)
        out[key] = dict(inst=dict(d=d, g=g, A_rad=Ar, B=inst["B"], Y=inst["Y"],
                                  m=inst["m"], cs=inst["cs"]),
                        real=summarise(v_real), randh=summarise(v_rand),
                        sym=summarise(v_sym))
        m = inst["m"]
        print("%-22s %-3d %-9d %-11.3e %-11.3e %-11.3e %-11.3e   (%.1fs)" %
              ("d=%d g=%d Ar=%d" % (d, g, Ar), m, inst["maxsum"],
               out[key]["real"]["median"], out[key]["randh"]["median"],
               out[key]["sym"]["median"],
               (m / (12 * 2.718281828459045)) ** (m / 2), time.time() - t0))

    print()
    print("=== B. matched m = 8,12,16,22 (Kiltz place-value list truncated to m) ===")
    print("%-4s %-11s %-11s %-11s %-11s" %
          ("m", "randh median", "sym median", "randh/sym", "(m/12e)^{m/2}"))
    for m in (8, 12, 16, 22):
        # choose the smallest (d,g) whose place-value list has >= m entries
        found = None
        for d in range(1, 8):
            for g in range(1, 6):
                inst = instance(d, g, 2)
                if inst["m"] >= m:
                    found = inst
                    break
            if found:
                break
        inst = found
        inst["cs"] = inst["cs"][:m]
        inst["m"] = m
        inst["maxsum"] = 2 * max(inst["cs"])
        v_rand = sample("randh", inst, 400, Mbase, seed=m)
        v_sym = sample("sym", inst, 400, Mbase, seed=m + 1)
        key = "matched_m%d" % m
        out[key] = dict(inst=dict(d=inst["d"], g=inst["g"], m=m, cs=inst["cs"]),
                        randh=summarise(v_rand), sym=summarise(v_sym))
        print("%-4d %-11.3e %-11.3e %-11.3f %-11.3e" %
              (m, out[key]["randh"]["median"], out[key]["sym"]["median"],
               out[key]["randh"]["median"] / out[key]["sym"]["median"],
               (m / (12 * 2.718281828459045)) ** (m / 2)))

    print()
    print("=== C. the Kiltz (2.1) instance at n=16: A_rad=4, B=17, d=4, g=1 ===")
    inst = instance(4, 1, 4, B=17)
    print("m =", inst["m"], " max c+c' =", inst["maxsum"], " cs =", inst["cs"])
    v_real = sample("real", inst, 25, Mbase, seed=99)
    v_rand = sample("randh", inst, 200, Mbase, seed=5)
    v_sym = sample("sym", inst, 200, Mbase, seed=6)
    out["kiltz_n16"] = dict(inst=dict(d=4, g=1, A_rad=4, B=17, m=inst["m"],
                                      cs=inst["cs"]),
                            real=summarise(v_real), randh=summarise(v_rand),
                            sym=summarise(v_sym))
    print("real median %.3e   randh %.3e   sym %.3e" %
          (out["kiltz_n16"]["real"]["median"], out["kiltz_n16"]["randh"]["median"],
           out["kiltz_n16"]["sym"]["median"]))

    with open("det_scan.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("\nwrote det_scan.json")
