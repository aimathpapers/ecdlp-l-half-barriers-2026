#!/usr/bin/env python3
"""BG-TN: randomised sketching tests.

(1) Truncated-SVD and random-projection error for the chirp flattening
    (I0, R=3, k=6 -> 405 x 405) : how many bond states are needed for a
    relative error eps?
(2) Rank of the chirp after multiplying by the weight factors (ball, box).
(3) Monte-Carlo (random sampling) cost on the F6 theta model: the number of
    samples needed to estimate the complete sum S_V to relative error 1.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
F6 = os.path.join(HERE, "..", "F6_kiltz_audit")
sys.path.insert(0, F6)


def load_chirp(iid="I0", R=3):
    Q = json.load(open(os.path.join(HERE, "qmatrix.json")))[iid]
    U, m, s = Q["Usym"], Q["m"], len(Q["Usym"])
    w = np.indices((R,) * s).reshape(s, -1).T.astype(np.int64)
    q = np.einsum("ij,jk,ik->i", w, np.array(U, dtype=np.int64), w) % m
    T = np.exp(2j * np.pi * q / m).reshape((R,) * s)
    return T, U, m


def truncation_profile(M, chis):
    sv = np.linalg.svd(M, compute_uv=False)
    tot = (sv ** 2).sum()
    out = []
    for c in chis:
        tail = (sv[c:] ** 2).sum() / tot
        out.append((c, float(math.sqrt(tail))))
    return out, sv


def main():
    res = {}
    T, U, m = load_chirp("I0", 3)
    k = 6
    M = T.reshape(3 ** k, -1)
    sv = np.linalg.svd(M, compute_uv=False)
    print("== (1) spectrum of the middle-cut flattening (I0, R=3, k=6) ==")
    print("rank", int((sv > sv[0] * 1e-9).sum()), "of", min(M.shape),
          " sigma_max/sigma_min", sv[0] / sv[len(sv) - 1])
    print("normalised singular values (every 20th):",
          np.round(sv[::20] / sv[0], 4).tolist())
    chis = [1, 2, 5, 10, 20, 50, 100, 200, 290, 300, 350, 380, 400, 405]
    prof, _ = truncation_profile(M, chis)
    print("optimal truncation: chi' -> relative Frobenius error")
    for c, e in prof:
        print(f"   chi'={c:4d}: {e:.4f}")
    # random projection: ambient dimension is 729 (M is 729 x 729, rank 405)
    rng = np.random.default_rng(11)
    print("random projection (Gaussian P, orthonormalised rows; ambient dim 729):")
    rp = []
    for c in chis:
        G = rng.standard_normal((c, M.shape[0]))
        P, _ = np.linalg.qr(G.T)          # 729 x c orthonormal
        Mp = P @ (P.conj().T @ M)
        err = np.linalg.norm(M - Mp) / np.linalg.norm(M)
        rp.append((c, float(err)))
        print(f"   chi'={c:4d}: {err:.4f}   (sqrt(1-chi'/729) = {math.sqrt(max(0,1-c/729)):.4f})")
    res["truncation"] = prof
    res["random_projection"] = rp
    res["spectrum_ratio"] = float(sv[0] / sv[len(sv) - 1])

    # ---------- (2) rank with the weight factors ----------
    print("\n== (2) rank with weights (I0, R=3, k=6) ==")
    w = np.indices((3,) * 12).reshape(12, -1).T.astype(np.int64)
    Hd, C = 1541, 14
    # ball factor: one level of d=4 rows: R = sum_i (v_i^2 + w_i^2)
    ball = np.exp(-0.1 * (w.astype(np.int64) ** 2).sum(axis=1).astype(float))
    ball = ball.reshape((3,) * 12)
    Tw = T * ball
    Mw = Tw.reshape(3 ** k, -1)
    svw = np.linalg.svd(Mw, compute_uv=False)
    print("chirp x ball: rank", int((svw > svw[0] * 1e-9).sum()), "of", min(Mw.shape))
    # box factor: j = sum c_i w_i (KS-0 place values), indicator 0 <= j < ell
    PLACE = [1, 4, 17, 17, 68, 289, 289, 1156, 4913, 4913, 19652, 83521]
    j = (w @ np.array(PLACE, dtype=np.int64))
    ell = 8191
    box = ((j >= 0) & (j < ell)).astype(float).reshape((3,) * 12)
    Tb = T * box
    Mb = Tb.reshape(3 ** k, -1)
    svb = np.linalg.svd(Mb, compute_uv=False)
    print("chirp x box:  rank", int((svb > max(svb[0], 1e-300) * 1e-9).sum()), "of", min(Mb.shape),
          " (box support: %d of %d)" % (int(box.sum()), box.size))
    res["rank_with_ball"] = int((svw > svw[0] * 1e-9).sum())
    res["rank_with_box"] = int((svb > max(svb[0], 1e-300) * 1e-9).sum())
    res["box_support"] = int(box.sum())

    # ---------- (3) Monte-Carlo cost on the F6 theta toy ----------
    print("\n== (3) Monte-Carlo sampling cost, F6 theta model, tau=0.2i, r=5 ==")
    import mpmath as mp
    import audit as A
    mp.mp.dps = 40
    mc = []
    for (l, X) in [(13, 3), (17, 2), (29, 4)]:
        a0, b0 = A.kiltz_a0b0(l)
        Vvecs = A.plane_vectors(l, X, a0, b0)
        tm = A.ThetaModel(l, 5, t=0.2)
        vals = []
        for z in [(0, 0, 0, 1), (1, 2, 3, 4), (2, 1, 0, 3), (0, 1, 1, 1), (3, 0, 2, 2)]:
            tot = mp.mpc(0)
            sq = mp.mpf(0)
            for wv in Vvecs:
                s = mp.mpf(-1) ** (sum(wv) % 2)
                for i in range(4):
                    s *= tm.tab[(l * l * z[i] + 5 * wv[i]) % (2 * tm.M)]
                tot += s
                sq += abs(s) ** 2
            ratio = sq / abs(tot) ** 2 if abs(tot) > 0 else mp.inf
            vals.append(float(l * l * ratio))
        vals_sorted = sorted(vals)
        mc.append(dict(l=l, X=X, l2=l * l, N_samples=vals,
                       N_min=vals_sorted[0], N_med=vals_sorted[2]))
        print(f"l={l}: |V|={l*l}, N = l^2 sum|t|^2/|S_V|^2 over 5 grid points: "
              f"min {mp.nstr(vals_sorted[0], 4)}, median {mp.nstr(vals_sorted[2], 4)}"
              f" (log2 median {math.log2(vals_sorted[2]):.1f})")
    res["monte_carlo"] = mc
    with open(os.path.join(HERE, "sketch_toy.json"), "w") as f:
        json.dump(res, f, indent=1)
    print("wrote sketch_toy.json")


if __name__ == "__main__":
    main()
