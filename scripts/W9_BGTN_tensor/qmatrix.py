#!/usr/bin/env python3
"""BG-TN: recompute the CORRECTED KS-0 §6.1 phase matrix U (and its symmetric
form) for the n=16 toy instances, for one frame omega, and store it.

KS-0 phase.py correction:  U_ii = kappa_i ,  U_ij = kappa_ij - kappa_i - kappa_j (i<j),
symmetric form  U + U^T  (mod p-1).  Re-uses the KS-0 modules (ec, plane, phase).
Output: qmatrix.json  {id: {m, U, Usym, ranks_over_primes, omega_kind}}.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
KS0 = os.path.join(HERE, "..", "W8_KS0_toy_kiltz")
sys.path.insert(0, KS0)
os.chdir(KS0)

import ec          # noqa: E402
import plane       # noqa: E402
import phase       # noqa: E402


def get_U(inst, omega_kind="coord"):
    """omega = a coordinate form e_k (first valid) or a random one; returns dict."""
    curve = ec.Curve(inst["p"], inst["A"], inst["B"])
    curve.N = inst["N"]
    P = tuple(inst["P"])
    ell, p = inst["ell"], inst["p"]
    x = inst["x_secret"] if inst["member"] else 0
    a0, b0 = plane.plane_23_1(ell)
    e1, e2, d1, d2 = plane.plane_basis(ell, a0, b0)
    u = plane.u_of_X(e1, d2, x, ell)
    Vdir = tuple(curve.mul((2 * u[r]) % ell, P) for r in range(4))
    marks = [phase.mul_tuple(c, Vdir, curve) for c in phase.PLACE]
    s = len(marks)
    Xv = [phase.mark_vec(Z, p) for Z in marks]
    Xpair = []
    for i in range(s):
        for j in range(i + 1, s):
            Z = phase.add_tuple(marks[i], marks[j], curve)
            Xpair.append(phase.mark_vec(Z, p))
    g, logtab = phase.dlog_table(p)

    def try_omega(omega):
        bi = [sum(w * xx for w, xx in zip(omega, X)) % p for X in Xv]
        bij = [sum(w * xx for w, xx in zip(omega, X)) % p for X in Xpair]
        if any(t == 0 for t in bi) or any(t == 0 for t in bij):
            return None
        ki = [logtab[t] for t in bi]
        kij = [logtab[t] for t in bij]
        U = phase.phase_from_values(ki, kij, p - 1)
        Usym = [[(U[i][j] + U[j][i]) % (p - 1) for j in range(s)] for i in range(s)]
        return dict(m=p - 1, U=U, Usym=Usym, kappa_i=ki, kappa_ij=kij)

    if omega_kind == "coord":
        for k in range(256):
            omega = [0] * 256
            omega[k] = 1
            r = try_omega(omega)
            if r is not None and any(any(row) for row in r["U"]):
                r["omega"] = f"e{k}"
                return r
        return None
    rng = __import__("random").Random(4242)
    for t in range(50):
        omega = [rng.randrange(p) for _ in range(256)]
        if not any(omega):
            continue
        r = try_omega(omega)
        if r is not None:
            r["omega"] = f"rand{t}"
            return r
    return None


def main():
    insts = json.load(open("instances_run.json"))
    out = {}
    for inst in insts:
        r = get_U(inst, "coord")
        if r is None:
            r = get_U(inst, "rand")
        r["id"] = inst["id"]
        out[inst["id"]] = r
        print(inst["id"], r["omega"], "U[0]=", r["U"][0][:4], "...")
    with open(os.path.join(HERE, "qmatrix.json"), "w") as f:
        json.dump(out, f)
    print("wrote qmatrix.json")


if __name__ == "__main__":
    main()
