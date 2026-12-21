import json, plane
d = json.load(open("instances_run.json"))
for r in d:
    if r["id"] in ("I3","I4","I5"):
        M = r["M"]; ell = r["ell"]
        a0, b0 = r["a0"], r["b0"]
        rec = plane.recover_x(M, ell, a0, b0, None)
        print(r["id"], "ell", ell, "lines", rec["lines"][:4], "degC", rec["coefficient_polys_deg"], "gcddeg", rec["gcd_degree"], "x", rec["x"])
        # check M e1 mod ell
        inv2 = pow(2,-1,ell)
        e1 = [1,0,a0%ell,b0%ell]
        print("   M*e1 mod ell:", [sum(row[k]*e1[k] for k in range(4))%ell for row in M])
        print("   M rows mod ell:", [[x%ell for x in row] for row in M][:2])
