#!/usr/bin/env python3
"""run_S1.py -- table: exact F_p model of S_V on the r-torsion grid vs (17.3).

For each (l, r, X) the plane V_X of (16.1) is built in F_l^4, M is found by
Lemma 16.1, and S_V is evaluated at every z in F_r^4 in F_p with the truncated
theta series of Section 20.1.  The zero set is compared with union_i {m_i.z=0}.
"""
import json

from s1_fp_model import test_zero_criterion, a0b0
from lib_theta import primes_upto


def find_p(l, r, start=20, stop=5000):
    for p in primes_upto(stop):
        if p > start and (p - 1) % l == 0 and (p - 1) % r == 0:
            return p
    return None


def run(instances):
    rows = []
    for (l, r, X) in instances:
        p = find_p(l, r)
        ab = a0b0(l)
        if p is None or ab is None:
            print("skip", l, r)
            continue
        a0, b0 = ab
        res = test_zero_criterion(l, r, p, a0, b0, X)
        rows.append({k: res[k] for k in ("l", "r", "p", "X", "a0", "b0",
                                         "n_zero_pred", "n_zero_fp", "agree",
                                         "missed", "extra", "n_points")})
        print(f"l={l:3d} r={r:3d} p={p:6d} X={X:2d}  zeros pred={res['n_zero_pred']:5d} "
              f"fp={res['n_zero_fp']:5d}  agree={res['agree']}  "
              f"(missed {res['missed']}, extra {res['extra']})")
    return rows


if __name__ == "__main__":
    inst = [(5, 7, 2), (5, 11, 2), (13, 5, 3), (13, 7, 3),
            (17, 5, 2), (29, 5, 4), (37, 5, 5), (41, 5, 2)]
    rows = run(inst)
    with open("s1_results.json", "w") as f:
        json.dump(rows, f, indent=1)
    print("agree:", sum(1 for r in rows if r["agree"]), "/", len(rows))
