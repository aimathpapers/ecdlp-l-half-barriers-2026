import json
d = json.load(open("phase_struct.json"))
for r in d:
    print("===", r["id"], "ell", r["ell"], "p", r["p"], "omega", r["omega"], "ranks", r["ranks"])
    U = r["U"]
    print("U =")
    for row in U:
        print("  ", row)
    print("bi =", r["bi"])
    print("ki =", r["ki"])
    print("plane cp,cq,cpq:", r["plane_form"]["cp"], r["plane_form"]["cq"], r["plane_form"]["cpq"])
    print()
