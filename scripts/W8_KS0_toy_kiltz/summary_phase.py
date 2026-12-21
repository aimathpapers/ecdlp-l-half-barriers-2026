import json
d = json.load(open("phase_results.json"))
for r in d:
    print(r["id"], "valid_coord", r["num_valid_coord"], "valid_rand", r["num_valid_rand"])
    print("  coord:", r["coord_summary"])
    print("  rand :", r["rand_summary"])
