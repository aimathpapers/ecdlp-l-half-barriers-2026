#!/usr/bin/env python3
"""Compute the §6.1 phase matrix at a genuine auxiliary node prime b != p.

For I1 (ell=8161, E: y^2=x^3-3x-1) we found b=73643 with a point P_b of
order ell.  We use the same integer curve, the same secret x, and compute
Q mod (b-1); this is a genuine specialization of the Lemma 2.1 node.
"""
import json
import random
import sympy

import ec
import plane
import phase as ph
import phase_struct as ps


def compute_at_node(inst, b, P_b, omega, place=None, x=None):
    ell = inst["ell"]
    if place is None:
        place = ph.PLACE
    if x is None:
        xv = inst.get("x_secret")
        x = int(xv) if xv is not None else 0
    curve = ec.Curve(b, inst["A"], inst["B"])
    curve.N = None
    a0, b0 = plane.plane_23_1(ell)
    e1, e2, d1, d2 = plane.plane_basis(ell, a0, b0)
    u = plane.u_of_X(e1, d2, x, ell)
    Vdir = tuple(curve.mul((2 * u[r]) % ell, P_b) for r in range(4))
    marks = [ph.mul_tuple(c, Vdir, curve) for c in place]
    s = len(marks)
    Xv = [ph.mark_vec(Z, b) for Z in marks]
    Xpair = []
    for i in range(s):
        for j in range(i + 1, s):
            Z = ph.add_tuple(marks[i], marks[j], curve)
            Xpair.append(ph.mark_vec(Z, b))
    g, logtab = ph.dlog_table(b)
    bi = [sum(w * xx for w, xx in zip(omega, X)) % b for X in Xv]
    bij = [sum(w * xx for w, xx in zip(omega, X)) % b for X in Xpair]
    if any(t == 0 for t in bi) or any(t == 0 for t in bij):
        return None
    ki = [logtab[t] for t in bi]
    kij = [logtab[t] for t in bij]
    U = ph.phase_from_values(ki, kij, b - 1)
    return dict(U=U, bi=bi, bij=bij, ki=ki, kij=kij)


def main():
    nodes = json.load(open("node_primes.json"))
    insts = ps.load_instances()
    by_id = {r["id"]: r for r in insts}
    out = []
    for iid, hits in nodes.items():
        if not hits:
            continue
        inst = by_id[iid]
        for b, R in hits:
            b = int(b)
            P_b = tuple(R) if not isinstance(R, str) else eval(R)
            P_b = tuple(int(z) for z in P_b)
            # verify P_b order ell
            curve = ec.Curve(b, inst["A"], inst["B"])
            assert curve.mul(inst["ell"], P_b) is None and P_b is not None
            # verify P_b lies on curve
            assert curve.on(P_b)
            odd = ph.factor_odd_primes(b - 1)
            print(f"{iid}: node b={b}, b-1={b-1}, odd primes={odd}, P_b={P_b}", flush=True)
            # all coordinate omegas
            valid = []
            for k in range(256):
                om = [0] * 256
                om[k] = 1
                r = compute_at_node(inst, b, P_b, om)
                if r is not None:
                    ranks = {q: ph.rank_mod(r["U"], q) for q in odd}
                    valid.append((k, ranks, r))
            # random omegas
            rng = random.Random(555 + b)
            rvalid = []
            for t in range(20):
                om = [rng.randrange(b) for _ in range(256)]
                r = compute_at_node(inst, b, P_b, om)
                if r is not None:
                    ranks = {q: ph.rank_mod(r["U"], q) for q in odd}
                    rvalid.append((t, ranks, r))
            summary = {}
            for q in odd:
                vals = [rk[q] for _, rk, _ in valid]
                summary[q] = {str(k): vals.count(k) for k in sorted(set(vals))}
            rsummary = {}
            for q in odd:
                vals = [rk[q] for _, rk, _ in rvalid]
                rsummary[q] = {str(k): vals.count(k) for k in sorted(set(vals))}
            print(f"   valid coords {len(valid)}/256; rank dists: {summary}")
            print(f"   valid rand {len(rvalid)}/20; rank dists: {rsummary}")
            out.append(dict(id=iid, b=b, odd_primes=odd, P_b=P_b,
                            valid_coords=len(valid), coord_rank_summary=summary,
                            valid_rand=len(rvalid), rand_rank_summary=rsummary,
                            first_rank=valid[0][1] if valid else None))
    with open("node_phase.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote node_phase.json")


if __name__ == "__main__":
    main()
