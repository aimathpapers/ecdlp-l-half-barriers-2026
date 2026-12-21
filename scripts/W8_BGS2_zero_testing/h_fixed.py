import sys, numpy as np
sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "F6_kiltz_audit"))
import grid_stats as G
for l in (41, 101):
    for t in (0.2, 0.5, 0.8660254, 1.0):
        d = G.grid_eval(l, 2, 5, t)
        H = float(np.max(d["abssum"])) / (l * l)
        print(f"l={l} t={t:.4f} H={H:.4f} log2H={np.log2(H):.2f}")
