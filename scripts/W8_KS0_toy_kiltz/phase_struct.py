#!/usr/bin/env python3
"""Detailed §6.1 Q matrices, identity checks, column-shift experiment, and
the §16/(23.4) plane quadratic form."""
import json
import random
import sympy

import ec
import plane
import phase as ph


def load_instances():
    insts = json.load(open("instances_run.json"))
    for inst in insts:
        P = inst["P"]
        if isinstance(P, str):
            P = eval(P)
        inst["P"] = tuple(P)
    return insts


def omega_all_ones():
    return [1] * 256


def compute_for_omega(inst, curve, x, P, omega, place=None):
    ell, p = inst["ell"], inst["p"]
    if place is None:
        place = ph.PLACE
    a0, b0 = plane.plane_23_1(ell)
    e1, e2, d1, d2 = plane.plane_basis(ell, a0, b0)
    u = plane.u_of_X(e1, d2, x, ell)
    Vdir = tuple(curve.mul((2 * u[r]) % ell, P) for r in range(4))
    marks = [ph.mul_tuple(c, Vdir, curve) for c in place]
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
    return dict(U=U, bi=bi, bij=bij, ki=ki, kij=kij, marks=marks, p=p)


def check_phase_identity(U, ki, kij, s, m, rng):
    """Check phi(w) = w^T U w = sum ki A_i + sum kij B_ij mod m."""
    for _ in range(50):
        w = [rng.randrange(m) for _ in range(s)]
        lhs = sum(w[i] * U[i][j] * w[j] for i in range(s) for j in range(s)) % m
        rhs = 0
        tot = sum(w)
        for i in range(s):
            rhs += ki[i] * (2 * w[i] * w[i] - w[i] * tot)
        idx = 0
        for i in range(s):
            for j in range(i + 1, s):
                rhs += kij[idx] * w[i] * w[j]
                idx += 1
        # subtract the pair denominators in C(w): b_i, b_j factors
        rhs2 = 0
        tot = sum(w)
        for i in range(s):
            rhs2 += ki[i] * (2 * w[i] * w[i] - w[i] * tot)
        idx = 0
        for i in range(s):
            for j in range(i + 1, s):
                rhs2 += (kij[idx] - ki[i] - ki[j]) * w[i] * w[j]
                idx += 1
        if lhs % m != rhs2 % m:
            return False
    return True


def plane_quadratic_form(ell, a0, b0):
    """Integer-lift coefficients of (a.a)/ell, (b.b)/ell, (a.b)/ell in
    (23.4) for a = j e1 + k e2, b = j d2 - k d1.

    Lifts: entries in [0, ell) (natural lifts of the §16 vectors).
    Returns 3 upper-triangular 2x2 integer matrices C_P, C_Q, C_PQ such that
    (a.a)/ell = [j,k] C_P [j,k]^T, etc. (mod the integer value, exact).
    """
    inv2 = pow(2, -1, ell)
    e1 = [1, 0, a0 % ell, b0 % ell]
    e2 = [0, 1, (-b0) % ell, a0 % ell]
    d1 = [inv2 % ell, 0, (-a0 * inv2) % ell, (-b0 * inv2) % ell]
    d2 = [0, inv2 % ell, (b0 * inv2) % ell, (-a0 * inv2) % ell]

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))

    A, B, C = dot(e1, e1), dot(e1, e2), dot(e2, e2)
    D, E, F = dot(d2, d2), dot(d2, d1), dot(d1, d1)
    G, H, I, J = dot(e1, d2), dot(e1, d1), dot(e2, d2), dot(e2, d1)
    # a.a = A j^2 + 2B jk + C k^2 ; b.b = D j^2 - 2E jk + F k^2
    # a.b = G j^2 + (I-H) jk - J k^2
    def divs(vals):
        out = []
        for v in vals:
            assert v % ell == 0, (v, ell)
            out.append(v // ell)
        return out
    cp = divs([A, 2 * B, C])
    cq = divs([D, -2 * E, F])
    cpq = divs([G, I - H, -J])
    return dict(cp=cp, cq=cq, cpq=cpq,
                raw=dict(A=A, B=B, C=C, D=D, E=E, F=F, G=G, H=H, I=I, J=J),
                lifts=dict(e1=e1, e2=e2, d1=d1, d2=d2))


def main():
    insts = load_instances()
    out = []
    rng = random.Random(4242)
    for inst in insts:
        curve = ec.Curve(inst["p"], inst["A"], inst["B"])
        curve.N = inst["N"]
        P = inst["P"]
        x = int(inst["x_secret"]) if inst["member"] else 0
        ell, p = inst["ell"], inst["p"]
        a0, b0 = plane.plane_23_1(ell)
        # choose a generic omega: all ones; if invalid, try first valid coord
        omega = omega_all_ones()
        r = compute_for_omega(inst, curve, x, P, omega)
        omega_name = "all_ones"
        if r is None:
            for k in range(256):
                om = [0] * 256
                om[k] = 1
                r = compute_for_omega(inst, curve, x, P, om)
                if r is not None:
                    omega = om
                    omega_name = f"e{k}"
                    break
        assert r is not None
        U = r["U"]
        ki, kij = r["ki"], r["kij"]
        ident_ok = check_phase_identity(U, ki, kij, 12, p - 1, rng)
        odd = ph.factor_odd_primes(p - 1)
        ranks = {q: ph.rank_mod(U, q) for q in odd}
        # plane form
        pf = plane_quadratic_form(ell, a0, b0)
        # shift experiment: break the 3 duplicate place values by adding
        # delta in {0,1,2} to each of the three second copies (indices 3,6,9)
        shift_results = []
        for d1 in range(3):
            for d2 in range(3):
                for d3 in range(3):
                    place = list(ph.PLACE)
                    place[3] += d1  # second 17
                    place[6] += d2  # second 289
                    place[9] += d3  # second 4913
                    rr = compute_for_omega(inst, curve, x, P, omega, place=place)
                    if rr is None:
                        shift_results.append(dict(delta=[d1, d2, d3], valid=False))
                    else:
                        rr_ranks = {q: ph.rank_mod(rr["U"], q) for q in odd}
                        shift_results.append(dict(delta=[d1, d2, d3], valid=True,
                                                  ranks=rr_ranks))
        row = dict(
            id=inst["id"], ell=ell, p=p, omega=omega_name,
            bi=r["bi"], bij=r["bij"], ki=ki, kij=kij,
            U=U, ranks=ranks, identity_ok=ident_ok,
            plane_form=pf,
            shift_results=shift_results,
        )
        out.append(row)
        print(f"{inst['id']} omega={omega_name} identity_ok={ident_ok} ranks={ranks} "
              f"cp={pf['cp']} cq={pf['cq']} cpq={pf['cpq']}")
        # summarize shift ranks mod largest odd prime
        qmax = max(odd)
        cnt = {}
        for sr in shift_results:
            if sr["valid"]:
                rk = sr["ranks"][qmax]
                cnt[rk] = cnt.get(rk, 0) + 1
        print(f"   shift experiment (mod {qmax}): valid={sum(1 for s in shift_results if s['valid'])}/27, ranks={cnt}")
    with open("phase_struct.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote phase_struct.json")


if __name__ == "__main__":
    main()
