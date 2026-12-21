#!/usr/bin/env python3
"""IX-1 exp6: how many additive frequencies t does exact relation detection need?

For fixed x_R, the zero indicator is
   1_{S3(x1,x2,x_R)=0 mod p} = (1/p) sum_{t=0}^{p-1} e_p(t S3).
We build the exact histogram of S3 over the box pairs (ordered pairs, both on
E) and get T(t) = sum_{pairs} e_p(t S3) = p * ifft(H)[t].
Then S_K = (1/p) sum_{t=0}^{K-1} T(t) and we measure how K must grow for
|S_K - N_ordered| < 1/2 (resp. < 1/10).

Same for the lifted squareness-weighted histogram over (e1,e2) in the box.
"""
import numpy as np

import common as C


def analyse(p, A, Bc, Bbox, xR, label=""):
    on = [C.on_curve(x, A, Bc, p) for x in range(Bbox + 1)]
    xs = [x for x in range(Bbox + 1) if on[x]]
    # ordered pairs, both on curve
    H = np.zeros(p, dtype=np.int64)
    M = 0
    for x1 in xs:
        for x2 in xs:
            v = C.S3(x1, x2, xR, A, Bc, p)
            H[v] += 1
            M += 1
    N_ord = int(H[0])
    T = p * np.fft.ifft(H)
    # partial sums
    cs = np.cumsum(T) / p
    err = np.abs(cs - N_ord)
    K_half = int(np.argmax(err < 0.5)) + 1 if np.any(err < 0.5) else -1
    K_tenth = int(np.argmax(err < 0.1)) + 1 if np.any(err < 0.1) else -1
    mag = np.abs(T[1:])
    print(f"  {label} xR={xR}: M={M} N_ord={N_ord} (N_unord~{N_ord/2:.1f}) "
          f"T[0]={abs(T[0]):.0f} mean|T[t!=0]|={mag.mean():.2f} "
          f"max|T[t!=0]|={mag.max():.1f} sqrt(M)={np.sqrt(M):.1f}")
    print(f"      K(err<0.5)={K_half} ({K_half/p:.3f}p)  "
          f"K(err<0.1)={K_tenth} ({K_tenth/p:.3f}p)  B^2={Bbox*Bbox}  p={p}")
    # partial-sum values at fractions
    vals = []
    for frac in [1 / 64, 1 / 32, 1 / 16, 1 / 8, 1 / 4, 1 / 2, 0.75, 1.0]:
        K = max(1, int(frac * p))
        vals.append(f"{frac:g}:{cs[K-1]:.3f}")
    print("      S_K at K/p = " + "  ".join(vals))
    # lifted squareness-weighted histogram over the box
    H2 = np.zeros(p, dtype=np.int64)
    cnt_sq = 0
    for e1 in range(2 * Bbox + 1):
        for e2 in range(Bbox * Bbox + 1):
            n = e1 * e1 - 4 * e2
            if n >= 0:
                s = C.math.isqrt(n)
                if s * s == n and (s - e1) % 2 == 0:
                    v = C.S3_e(e1, e2, xR, A, Bc, p)
                    H2[v] += 1
                    cnt_sq += 1
    T2 = p * np.fft.ifft(H2)
    cs2 = np.cumsum(T2) / p
    Nsq0 = int(H2[0])
    err2 = np.abs(cs2 - Nsq0)
    K2 = int(np.argmax(err2 < 0.5)) + 1 if np.any(err2 < 0.5) else -1
    print(f"      lifted-square: #(box&square)={cnt_sq} N_sq_at_0={Nsq0} "
          f"K2(err<0.5)={K2} ({K2/p:.3f}p)  |T2[0]|={abs(T2[0]):.0f} "
          f"mean|T2[t!=0]|={np.abs(T2[1:]).mean():.1f}  "
          f"S2 at K/p=.25,.5,.75,1: {cs2[p//4-1].real:.3f},"
          f"{cs2[p//2-1].real:.3f},{cs2[3*p//4-1].real:.3f},{cs2[-1].real:.3f}")
    return N_ord, K_half, K_tenth, K2, M


if __name__ == "__main__":
    A, Bc = 3, 5
    for p, Bbox in [(C.find_prime_3mod4(12), 16),
                    (C.find_prime_3mod4(15), 32)]:
        rng = np.random.default_rng(7)
        targets = []
        npos = 0
        nzero = 0
        scanned = 0
        while (npos < 4 or nzero < 4) and scanned < 40000:
            x = int(rng.integers(0, p))
            scanned += 1
            v = C.f(x, A, Bc, p)
            if v == 0 or C.legendre(v, p) != 1:
                continue
            N = len(C.valid_pairs_bruteforce(p, A, Bc, Bbox, x, curve_only=True))
            if N > 0 and npos < 4:
                targets.append(x)
                npos += 1
            elif N == 0 and nzero < 4:
                targets.append(x)
                nzero += 1
        print(f"\n=== p={p} A={A} B={Bc} B={Bbox}  (B^3/p={Bbox**3/p:.2f}; "
              f"scanned {scanned} to find {npos} positive, {nzero} zero targets) ===")
        res = []
        for i, xR in enumerate(targets):
            res.append(analyse(p, A, Bc, Bbox, xR, label=f"t{i}"))
        Kh = [r[1] for r in res if r[1] > 0]
        Kt = [r[2] for r in res if r[2] > 0]
        K2 = [r[3] for r in res if r[3] > 0]
        print(f"\nsummary p={p}: median K(err<0.5)={np.median(Kh):.0f} "
              f"(B^2={Bbox*Bbox}, p={p}); median K(err<0.1)={np.median(Kt):.0f}; "
              f"median K2(err<0.5)={np.median(K2) if K2 else float('nan'):.0f}")
