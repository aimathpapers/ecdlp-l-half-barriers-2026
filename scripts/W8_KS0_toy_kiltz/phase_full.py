#!/usr/bin/env python3
"""Full §6.1 phase form including the adjusted-offset mark Z_0.

The shifted nonnegative digit variables w'_i = w_i + s_i give
   j = sum_i c_i w'_i - sum_i c_i s_i,
so the offset mark is Z_0 = W - V * sum_i c_i s_i (with W = 0 for a=0,k=0).
We compute the 13x13 upper-triangular matrix U13 for the marks
(Z_0, Z_1, ..., Z_12) and record the quadratic part (12x12) and the
linear terms from w_0 = 1.
"""
import json
import sympy

import ec
import plane
import phase as ph
import phase_struct as ps

SHIFTS = [40, 40, 28] * 4  # v, w, z per digit i=0..3


def full_phase(inst, curve, x, P, omega):
    ell, p = inst["ell"], inst["p"]
    a0, b0 = plane.plane_23_1(ell)
    e1, e2, d1, d2 = plane.plane_basis(ell, a0, b0)
    u = plane.u_of_X(e1, d2, x, ell)
    Vdir = tuple(curve.mul((2 * u[r]) % ell, P) for r in range(4))
    S = sum(c * s for c, s in zip(ph.PLACE, SHIFTS))
    Z0 = ph.mul_tuple((-S) % ell, Vdir, curve)  # W=0
    marks = [Z0] + [ph.mul_tuple(c, Vdir, curve) for c in ph.PLACE]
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
    # quadratic part on variables 1..12 and linear terms 2*U[0][i]
    Q = [row[1:] for row in U[1:]]
    linear = [2 * U[0][i] % (p - 1) for i in range(1, s)]
    const = U[0][0]
    return dict(U13=U, Q=Q, linear=linear, const=const, bi=bi, ki=ki,
                S_mod_ell=S % ell, marks=marks)


def main():
    insts = ps.load_instances()
    out = []
    for inst in insts:
        curve = ec.Curve(inst["p"], inst["A"], inst["B"])
        curve.N = inst["N"]
        P = inst["P"]
        x = int(inst["x_secret"]) if inst["member"] else 0
        omega = [1] * 256
        r = full_phase(inst, curve, x, P, omega)
        if r is None:
            # fall back to first valid coordinate
            for k in range(256):
                om = [0] * 256
                om[k] = 1
                r = full_phase(inst, curve, x, P, om)
                if r is not None:
                    omega = om
                    break
        assert r is not None
        odd = ph.factor_odd_primes(inst["p"] - 1)
        ranksQ = {q: ph.rank_mod(r["Q"], q) for q in odd}
        ranks13 = {q: ph.rank_mod(r["U13"], q) for q in odd}
        row = dict(id=inst["id"], ell=inst["ell"], p=inst["p"],
                   S_mod_ell=r["S_mod_ell"], const=r["const"],
                   linear=r["linear"], Q=r["Q"], U13=r["U13"],
                   ranks_Q=ranksQ, ranks_U13=ranks13,
                   bi=r["bi"], ki=r["ki"])
        out.append(row)
        print(f"{inst['id']}: S mod ell={r['S_mod_ell']}, const={r['const']}, "
              f"ranks Q={ranksQ}, U13={ranks13}, linear[:4]={r['linear'][:4]}")
    with open("phase_full.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote phase_full.json")


if __name__ == "__main__":
    main()
