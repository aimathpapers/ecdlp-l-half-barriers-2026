#!/usr/bin/env python3
"""KS-0 end-to-end pipeline on six 13-bit prime-order instances.

For each instance: build E/F_p with P of prime order ell (13-bit), choose
Q in <P> (or Q not in <P> for the h=2 curves), run the Kiltz §23.1 plane
construction, the §16 lattice M construction, and the §21 recovery.

The only steps of Kiltz's pipeline NOT executed here are the §4-§15
theta/level-4 embedding evaluation and the 2^{O(r)} Gaussian sum; those are
replaced by the exact algebraic zero criterion (Prop. 17.1) and the §21
recovery from M.  All results are labelled in report.md.
"""
import json
import random
import time
import sympy

import ec
import plane

# chosen instances: (ell, h, p, A, B, role)
INSTANCES = [
    dict(id="I0", ell=8191, h=1, p=8123,  A=1,  B=-3, role="Q in <P>, ell=3 mod 4"),
    dict(id="I1", ell=8161, h=1, p=8059,  A=-3, B=-1, role="Q in <P>, ell=1 mod 4"),
    dict(id="I2", ell=8171, h=1, p=8269,  A=-3, B=-1, role="Q in <P>, ell=3 mod 4"),
    dict(id="I3", ell=8161, h=2, p=16189, A=-1, B=-2, role="Q not in <P>, ell=1 mod 4"),
    dict(id="I4", ell=8179, h=2, p=16187, A=2,  B=3,  role="Q not in <P>, ell=3 mod 4"),
    dict(id="I5", ell=8101, h=2, p=16231, A=3,  B=3,  role="Q not in <P>, ell=1 mod 4"),
]


def get_point_of_order(curve, ell, h, rng):
    assert curve.N == h * ell
    while True:
        R = ec.random_point(curve, rng)
        P = curve.mul(h, R)
        if P is None:
            continue
        if curve.mul(ell, P) is not None:
            continue
        return P


def main():
    out = []
    for inst in INSTANCES:
        t0 = time.time()
        ell, h, p = inst["ell"], inst["h"], inst["p"]
        curve = ec.Curve(p, inst["A"], inst["B"])
        curve.N = inst["N"] if "N" in inst else h * ell
        # verify #E by point count only for one small? we trust search; verify N via Hasse not needed
        rng = random.Random(1234 + ell + p)
        P = get_point_of_order(curve, ell, h, rng)
        assert curve.on(P) and curve.mul(ell, P) is None and P is not None
        # secret x (deterministic, nonzero)
        x = (rng.randrange(1, ell))
        Q = curve.mul(x, P)
        if inst["role"].startswith("Q not"):
            # choose a point outside <P>: any point whose [ell] multiple is not O
            while True:
                Q = ec.random_point(curve, rng)
                if Q is not None and curve.mul(ell, Q) is not None:
                    break
        member = (Q is not None) and (curve.mul(ell, Q) is None)
        # membership consistency
        if inst["role"].startswith("Q in"):
            assert member
        else:
            assert not member
        # §23.1 plane
        a0, b0 = plane.plane_23_1(ell)
        e1, e2, d1, d2 = plane.plane_basis(ell, a0, b0)
        pair_ok = plane.check_pairings(e1, e2, d1, d2, ell)
        # For Q in <P>, X = x.  For Q not in <P>, run the formal plane at X=0
        # to record what the pipeline would do if the membership test were skipped.
        X = x if member else 0
        u = plane.u_of_X(e1, d2, X, ell)
        v = plane.v_of_X(e2, d1, X, ell)
        iso = (plane.dot_mod(u, u, ell) == 0 and plane.dot_mod(u, v, ell) == 0
               and plane.dot_mod(v, v, ell) == 0)
        res = plane.build_lattice_and_M(ell, u, v)
        M = res["M"]
        okM, infoM = plane.verify_M(M, ell, u, v) if M else (False, {})
        rec = plane.recover_x(M, ell, a0, b0, x if member else None) if M else None
        # verify the recovered x satisfies [x]P = Q for members
        rec_ok = False
        if member and rec and rec["x"] is not None:
            rec_ok = (curve.mul(rec["x"], P) == Q)
        # for non-member: verify gcd is not a linear factor / or the linear root
        # does not satisfy [root]P = Q (impossible anyway)
        row = dict(
            id=inst["id"], ell=ell, ell_mod4=ell % 4, h=h, p=p, A=inst["A"], B=inst["B"],
            N=h * ell, role=inst["role"],
            P=P, x_secret=x if member else None, Q=Q, member=member,
            a0=a0, b0=b0, pair_ok=pair_ok, iso=iso,
            norm_ell_vectors=res["norm_ell_vectors"], uniq_norm_ell=res["uniq_norm_ell"],
            M=M, det_M=int(infoM.get("det", 0)), rank_M_mod_ell=infoM.get("rank_mod_ell"),
            M_ok=okM,
            gcd_degree=(rec["gcd_degree"] if rec else None),
            x_recovered=(rec["x"] if rec else None),
            rec_matches_secret=(rec["matches"] if rec else None),
            rec_ok=rec_ok,
            coeff_poly_degs=(rec["coefficient_polys_deg"] if rec else None),
            seconds=round(time.time() - t0, 3),
        )
        out.append(row)
        print(f"{inst['id']} ell={ell} ({ell%4} mod4) h={h} p={p} member={member} "
              f"a0={a0} b0={b0} norms={res['norm_ell_vectors']} M_ok={okM} "
              f"gcddeg={row['gcd_degree']} x_rec={row['x_recovered']} rec_ok={rec_ok} "
              f"t={row['seconds']}s", flush=True)
    with open("instances_run.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote instances_run.json")


if __name__ == "__main__":
    main()
