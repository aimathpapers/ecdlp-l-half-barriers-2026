#!/usr/bin/env python3
"""
make_tables.py -- print the main tables of report.md from scan_full.csv.
(Run scan_full.py first; c_scan.py, r_scan.py, grid_stats.py, padic_test.py,
identity_check.py, extrapolate.py produce the other logs.)
"""
import csv
import math

rows = list(csv.DictReader(open("scan_full.csv")))
for r in rows:
    for k in ("l", "X", "r", "n"):
        r[k] = int(r[k])
    for k in ("t", "log2_Smin", "log2_Smax", "log2_absum", "log2_maxt",
              "mean", "std", "cv", "kappa_bits", "mc_bits", "sep_rel"):
        r[k] = float(r[k])

print("Table A: fixed tau=i t, r=5, X=2")
print(f"{'t':>5} {'l':>5} {'log2 min_nz':>12} {'log2 max_nz':>12} "
      f"{'sep_rel':>10} {'kappa':>8} {'mc_bits':>9}")
for t in (0.2, 0.5, 1.0):
    for l in (13, 41, 251, 1021):
        r = [x for x in rows if x["l"] == l and abs(x["t"] - t) < 1e-9][0]
        print(f"{t:5.1f} {l:5d} {r['log2_Smin']:12.2f} {r['log2_Smax']:12.2f} "
              f"{r['sep_rel']:10.5f} {r['kappa_bits']:8.2f} {r['mc_bits']:9.1f}")

print()
print("Table B: slope of kappa vs l at fixed t (pi t / ln2 = 4.53236 t)")
for t in (0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
    pts = [(r["l"], r["kappa_bits"]) for r in rows if abs(r["t"] - t) < 1e-9]
    n = len(pts)
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    slope = sum((p[0] - mx) * (p[1] - my) for p in pts) / sum((p[0] - mx) ** 2 for p in pts)
    print(f"  t={t:5.2f}: slope={slope:9.3f}  4.53236t={4.53236*t:9.3f}")

print()
print("Table C: t = c/l, kappa at z_min, universality in l")
print("  c    " + " ".join(f"{l:>8}" for l in (13, 41, 251, 1021)))
for c in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5):
    vals = []
    for l in (13, 41, 251, 1021):
        hits = [r for r in rows if r["l"] == l and abs(r["t"] - c / l) < 1e-5]
        vals.append(hits[0]["kappa_bits"] if hits else float("nan"))
    print(f"  {c:4.1f} " + " ".join(f"{v:8.2f}" for v in vals))

print()
print("Table D: Monte Carlo sample complexity vs 2*kappa + 2 log2(1+cv^2)")
for l in (41, 251, 1021):
    for t in (0.2, 1.0):
        r = [x for x in rows if x["l"] == l and abs(x["t"] - t) < 1e-9][0]
        pred = 2 * r["kappa_bits"] + 2 * math.log2(1 + r["cv"] ** 2)
        print(f"  l={l:4d} t={t:3.1f}: kappa={r['kappa_bits']:8.2f} "
              f"cv={r['cv']:6.2f} mc_bits={r['mc_bits']:9.1f} "
              f"2k+2log2(1+cv^2)={pred:9.1f}")
