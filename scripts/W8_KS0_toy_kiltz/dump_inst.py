import json
d = json.load(open("instances_run.json"))
for r in d:
    print(r["id"], "ell",r["ell"],"mod4",r["ell_mod4"],"h",r["h"],"p",r["p"],"A",r["A"],"B",r["B"],
          "member",r["member"],"x_secret",r["x_secret"],"P",r["P"],"Q",r["Q"])
    print("   a0",r["a0"],"b0",r["b0"],"norms",r["norm_ell_vectors"],"M_ok",r["M_ok"],"det",r["det_M"],
          "gcddeg",r["gcd_degree"],"x_rec",r["x_recovered"],"rec_ok",r["rec_ok"])
    print("   M",r["M"])
