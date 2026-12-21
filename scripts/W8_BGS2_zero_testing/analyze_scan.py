#!/usr/bin/env python3
"""
analyze_scan.py -- read scan_full.csv and print the summary tables used in
report.md.  Also fits kappa = (pi t / ln 2) l + c0 at fixed t and
kappa(c=lt) at fixed c.
"""
import csv
import math
from collections import defaultdict

rows = list(csv.DictReader(open("scan_full.csv")))
for r in rows:
    for k in ("l", "X", "r", "n"):
        r[k] = int(r[k])
    for k in ("t", "log2_Smin", "log2_Smax", "log2_absum", "log2_maxt",
              "mean", "std", "cv", "kappa_bits", "mc_bits", "sep_rel"):
        r[k] = float(r[k])

ls = sorted(set(r["l"] for r in rows))
ts = sorted(set(r["t"] for r in rows))

print("=== 1. fixed t: kappa vs l  (slope should be pi t / ln2 = 4.53236 t) ===")
for t in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
    pts = [(r["l"], r["kappa_bits"]) for r in rows if abs(r["t"] - t) < 1e-9]
    if len(pts) < 2:
        continue
    n = len(pts)
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    slope = sum((p[0] - mx) * (p[1] - my) for p in pts) / sum((p[0] - mx) ** 2 for p in pts)
    print(f"t={t:5.2f} slope={slope:9.3f}  4.532t={4.53236*t:9.3f}  "
          f"kappa(41)={[p[1] for p in pts if p[0]==41][0]:8.2f} "
          f"kappa(251)={[p[1] for p in pts if p[0]==251][0]:9.2f} "
          f"kappa(1021)={[p[1] for p in pts if p[0]==1021][0]:9.2f}")

print()
print("=== 2. t = c/l: kappa vs c, universality in l ===")
cs = [0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5]
print("c      " + " ".join(f"{l:>7}" for l in (13, 41, 251, 1021)))
for c in cs:
    vals = []
    for l in (13, 41, 251, 1021):
        hits = [r for r in rows if r["l"] == l and abs(r["t"] - c / l) < 1e-5]
        vals.append(hits[0]["kappa_bits"] if hits else float("nan"))
    print(f"{c:5.2f}  " + " ".join(f"{v:7.2f}" for v in vals))

print()
print("=== 3. minimum kappa over c at each l ===")
for l in ls:
    hit = [(r["t"] * l, r["kappa_bits"]) for r in rows
           if r["l"] == l and any(abs(r["t"] - c / l) < 1e-4 for c in cs)]
    cbest, kbest = min(hit, key=lambda x: x[1])
    print(f"l={l:5d}: min kappa = {kbest:7.2f} bits at c = {cbest:5.2f}")

print()
print("=== 4. Monte Carlo: mc_bits vs 2*kappa + 2log2(1+cv^2) ===")
for l in (41, 251, 1021):
    for t in (0.2, 1.0):
        r = [x for x in rows if x["l"] == l and abs(x["t"] - t) < 1e-9][0]
        pred = 2 * r["kappa_bits"] + 2 * math.log2(1 + r["cv"] ** 2)
        print(f"l={l:4d} t={t:4.1f}: kappa={r['kappa_bits']:8.1f} cv={r['cv']:6.2f} "
              f"mc={r['mc_bits']:9.1f}  2k+2log(1+cv^2)={pred:9.1f}")

print()
print("=== 5. sep_rel = min_nonzero/max_nonzero vs (sin(pi/r)/cos(pi/2r))^4 ===")
for r in (5,):
    for t in (0.02, 0.1, 0.2, 0.5, 1.0):
        vals = set(round(x["sep_rel"], 5) for x in rows if abs(x["t"] - t) < 1e-9)
        print(f"r={r} t={t}: sep_rel values={sorted(vals)[:5]}")
print("theory r=5:", (math.sin(math.pi/5)/math.cos(math.pi/10))**4)
