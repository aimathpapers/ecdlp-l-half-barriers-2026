#!/usr/bin/env python3
"""Column-shift experiment: shift each of the 12 marks by a small multiple
of e1*P in E^4 (F9 D11's 'allowed small-multiple column shifts'), with
omega = all ones, and record rank(Q) mod the odd primes of p-1."""
import json
import random
import sympy

import ec
import plane
import phase as ph
import phase_struct as ps


def compute_shifted(inst, curve, x, P, omega, deltas, base_dir):
    ell, p = inst["ell"], inst["p"]
    a0, b0 = plane.plane_23_1(ell)
    e1, e2, d1, d2 = plane.plane_basis(ell, a0, b0)
    # T = e1 P in E^4: coordinate r is [e1[r]] P
    T = tuple(curve.mul(e1[r] % ell, P) for r in range(4))
    Vdir = tuple(curve.mul((2 * (plane.u_of_X(e1, d2, x, ell)[r])) % ell, P) for r in range(4))
    marks = []
    for c, dlt in zip(ph.PLACE, deltas):
        Z = ph.mul_tuple(c, Vdir, curve)
        if dlt:
            Z = ph.add_tuple(Z, ph.mul_tuple(dlt, T, curve), curve)
        marks.append(Z)
    s = len(marks)
    Xv = [ph.mark_vec(Z, p) for Z in marks]
    Xpair = []
    for i in range(s):
        for j in range(i + 1, s):
            Z = ph.add_tuple(marks[i], marks[j], curve)
            Xpair.append(ph.mark_vec(Z, p))
    g, logtab = ph.dlog_table(p)
    bi = [sum(w * xx for w, xx in zip(omega, X)) % p for X in Xv]
    bij = [sum(w * xx for w, xx in zip(omega, X)) % p for X in Xpair]
    if any(t == 0 for t in bi) or any(t == 0 for t in bij):
        return None
    ki = [logtab[t] for t in bi]
    kij = [logtab[t] for t in bij]
    U = ph.phase_from_values(ki, kij, p - 1)
    return U


def main():
    insts = ps.load_instances()
    out = []
    rng = random.Random(2026)
    for inst in insts:
        curve = ec.Curve(inst["p"], inst["A"], inst["B"])
        curve.N = inst["N"]
        P = inst["P"]
        x = int(inst["x_secret"]) if inst["member"] else 0
        ell, p = inst["ell"], inst["p"]
        odd = ph.factor_odd_primes(p - 1)
        omega = [1] * 256
        ranks_list = []
        valid = 0
        for trial in range(30):
            deltas = [rng.randrange(4) for _ in range(12)]
            U = compute_shifted(inst, curve, x, P, omega, deltas, None)
            if U is None:
                continue
            valid += 1
            ranks_list.append({q: ph.rank_mod(U, q) for q in odd})
        summary = {}
        for q in odd:
            vals = [r[q] for r in ranks_list]
            summary[q] = {str(k): vals.count(k) for k in sorted(set(vals))}
        out.append(dict(id=inst["id"], valid=valid, summary=summary))
        print(f"{inst['id']}: valid {valid}/30; rank dists (e1 shifts): {summary}")
    with open("phase_shifts.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote phase_shifts.json")


if __name__ == "__main__":
    main()
