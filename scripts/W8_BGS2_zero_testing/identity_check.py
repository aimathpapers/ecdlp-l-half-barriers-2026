#!/usr/bin/env python3
"""
identity_check.py -- verify the grid/product identity in its clean form

    S_V(Z) = eps * l^2 * prod_{i=1}^4 theta_1( l (M Z)_i | l tau ),   |eps| = 1,

at grid points Z = z/r (r odd, gcd(r,l)=1), where
    theta_1(y | i T) = sum_m (-1)^m exp(-pi T (m+1/2)^2 + pi i (2m+1) y).
This is Kiltz Sec. 20.3 (the second restriction) with the scalar fixed to
l^2 in the F6 model (frames = 1).

Usage: python3 identity_check.py
"""
import sys

import mpmath as mp

sys.path.insert(0, __import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "F6_kiltz_audit"))
import audit as A

mp.mp.dps = 50


def theta_T(y, T, dps=50):
    mp.mp.dps = dps
    N = max(15, int(mp.sqrt(1.5 * dps * mp.log(10) / (mp.pi * T))) + 5)
    s = mp.mpc(0)
    for m in range(-N, N + 1):
        s += ((-1) ** m) * mp.exp(-mp.pi * T * (m + mp.mpf(1) / 2) ** 2
                                  + mp.pi * 1j * (2 * m + 1) * y)
    return s


def inv_mod(a, m):
    return pow(a % m, -1, m)


def mat_inv_mod(M, r):
    n = 4
    B = [[M[i][j] % r for j in range(n)] + [1 if i == j else 0 for j in range(n)]
         for i in range(n)]
    for c in range(n):
        piv = next(i for i in range(c, n) if B[i][c] % r)
        B[c], B[piv] = B[piv], B[c]
        iv = inv_mod(B[c][c], r)
        B[c] = [(x * iv) % r for x in B[c]]
        for i in range(n):
            if i != c and B[i][c]:
                f = B[i][c]
                B[i] = [(B[i][j] - f * B[c][j]) % r for j in range(2 * n)]
    return [row[n:] for row in B]


def check(l, X, r, t, target, dps=50):
    mp.mp.dps = dps
    a0, b0 = A.kiltz_a0b0(l)
    r16 = A.lemma161(l, X, a0, b0)
    M = r16["M"]
    Vvecs = A.plane_vectors(l, X, a0, b0)
    Minv = mat_inv_mod(M, r)
    z = tuple(sum(Minv[i][j] * target[j] for j in range(4)) % r for i in range(4))
    Z = [mp.mpf(c) / r for c in z]
    tot = mp.mpc(0)
    for w in Vvecs:
        s = mp.mpf(-1) ** (sum(w) % 2)
        for i in range(4):
            s *= theta_T(l * Z[i] + mp.mpf(w[i]) / l, t, dps)
        tot += s
    tt = [sum(a * b for a, b in zip(m, z)) % r for m in M]
    pr = mp.mpc(1)
    for s in tt:
        pr *= theta_T(mp.mpf(l * s) / r, l * t, dps)
    ratio = tot / (l * l * pr)
    return z, tt, tot, pr, ratio


if __name__ == "__main__":
    print("ratio = S_V(z/r) / (l^2 prod_i theta_1(l (M z)_i/r | i l t))")
    for (l, X, r, t) in [(13, 3, 5, 0.2), (13, 3, 7, 0.2), (17, 2, 5, 0.2),
                         (29, 4, 5, 0.2), (37, 5, 5, 0.2), (41, 2, 5, 0.2),
                         (13, 3, 5, 1.0), (17, 2, 5, 0.5)]:
        for target in [(1, 1, 1, 1), (1, 2, 1, 3), (2, 1, 3, 2)]:
            try:
                z, tt, tot, pr, ratio = check(l, X, r, t, target)
                print(f"l={l:3d} X={X} r={r} t={t:4.1f} target={target}: "
                      f"tt={tt} ratio={mp.nstr(ratio, 12)}")
            except Exception as e:
                print(f"l={l} t={t} target={target}: ERROR {e}")
        print()
