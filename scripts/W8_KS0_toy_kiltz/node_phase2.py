#!/usr/bin/env python3
"""Compute §6.1 Q at node primes for I4 (from node_primes2.json)."""
import json, random
import ec
import plane
import phase as ph
import phase_struct as ps
from node_phase import compute_at_node

def main():
    nodes = json.load(open("node_primes2.json"))
    insts = ps.load_instances()
    by_id = {r["id"]: r for r in insts}
    out = []
    for iid, hits in nodes.items():
        if not hits:
            continue
        inst = by_id[iid]
        for b, R in hits:
            b = int(b)
            P_b = tuple(int(z) for z in R)
            curve = ec.Curve(b, inst["A"], inst["B"])
            assert curve.on(P_b) and curve.mul(inst["ell"], P_b) is None
            odd = ph.factor_odd_primes(b - 1)
            print(f"{iid}: node b={b}, b-1={b-1}, odd primes={odd}, P_b={P_b}", flush=True)
            valid = []
            for k in range(256):
                om = [0] * 256; om[k] = 1
                r = compute_at_node(inst, b, P_b, om)
                if r is not None:
                    ranks = {q: ph.rank_mod(r["U"], q) for q in odd}
                    valid.append((k, ranks))
            rng = random.Random(555 + b)
            rvalid = []
            for t in range(20):
                om = [rng.randrange(b) for _ in range(256)]
                r = compute_at_node(inst, b, P_b, om)
                if r is not None:
                    ranks = {q: ph.rank_mod(r["U"], q) for q in odd}
                    rvalid.append((t, ranks))
            summary = {q: {str(k): [rk[q] for _, rk in valid].count(k) for k in sorted(set(rk[q] for _, rk in valid))} for q in odd}
            rsummary = {q: {str(k): [rk[q] for _, rk in rvalid].count(k) for k in sorted(set(rk[q] for _, rk in rvalid))} for q in odd}
            print(f"   valid coords {len(valid)}/256; rank dists: {summary}")
            print(f"   valid rand {len(rvalid)}/20; rank dists: {rsummary}")
            out.append(dict(id=iid, b=b, odd_primes=odd, P_b=P_b,
                            valid_coords=len(valid), coord_rank_summary=summary,
                            valid_rand=len(rvalid), rand_rank_summary=rsummary))
    with open("node_phase2.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote node_phase2.json")

if __name__ == "__main__":
    main()
