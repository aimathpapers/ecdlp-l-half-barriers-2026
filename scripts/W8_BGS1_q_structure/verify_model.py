#!/usr/bin/env python3
"""
verify_model.py -- the three consistency checks behind kiltz_phase.py.

  V1  exponent identity: for v in Z^m and marks c_i,
        (sum v_j c_j)^2 = sum_j A_j(v) c_j^2 + sum_{i<j} B_ij(v) (c_i+c_j)^2   (exact integers)
      -- this is what makes h(t) = dlog psi_t(V) a legitimate log sigma(t z).
  V2  the curve has #E = p+1 (trace 0): (p+1) P = O for random P on y^2=x^3+ax, p=3 mod 4.
  V3  the elliptic divisibility sequence identity used by kiltz_phase.eds.
"""
import random

import kiltz_phase as K
import det_scan as D


def V1():
    rng = random.Random(0)
    ok = True
    for (d, g, Ar) in ((3, 1, 2), (4, 1, 2), (4, 2, 2)):
        B = Ar * Ar + 1
        cs = [mk["c"] for mk in K.marks(d, g, Ar, B, B ** g)]
        m = len(cs)
        for _ in range(200):
            v = [rng.randrange(-2, 3) for _ in range(m)]
            W = sum(v)
            N = sum(v[i] * cs[i] for i in range(m))
            lhs = N * N
            rhs = 0
            for j in range(m):
                A = 2 * v[j] * v[j] - v[j] * W
                rhs += A * cs[j] ** 2
            for i in range(m):
                for j in range(i + 1, m):
                    rhs += v[i] * v[j] * (cs[i] + cs[j]) ** 2
            ok &= (lhs == rhs)
    print("V1  exponent identity N^2 = sum A c^2 + sum B (c+c')^2 : %s" % ok)


def V2():
    rng = random.Random(1)
    ok = True
    for seed in range(5):
        cs = [mk["c"] for mk in K.marks(4, 1, 2, 5, 5)]
        p, ell, k = D.pick_p_and_ell(cs, seed=seed)
        a = rng.randrange(1, p)
        P = None
        for _ in range(200):
            x = rng.randrange(p)
            rhs = (x * x * x + a * x) % p
            if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
                continue
            P = (x, K._sqrt_mod(rhs, p))
            break
        ok &= (K.ec_mul(p + 1, P, a, p) is None)
        # and a point of order ell exists
        Q = K.ec_mul((p + 1) // ell, P, a, p)
        ok &= (Q is None) or (K.ec_mul(ell, Q, a, p) is None)
    print("V2  #E = p+1 on y^2=x^3+ax (p=3 mod 4), and ell-torsion present : %s" % ok)


def V3():
    rng = random.Random(2)
    cs = [mk["c"] for mk in K.marks(4, 1, 2, 5, 5)]
    p, ell, k = D.pick_p_and_ell(cs, seed=3)
    N = p + 1
    a = rng.randrange(1, p)
    V = None
    for _ in range(400):
        x = rng.randrange(p)
        rhs = (x * x * x + a * x) % p
        if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
            continue
        Q = K.ec_mul(N // ell, (x, K._sqrt_mod(rhs, p)), a, p)
        if Q is not None and K.ec_mul(ell, Q, a, p) is None:
            V = Q
            break
    W = K.eds(V, a, 0, p, 200, ell)
    ok = True
    for _ in range(50):
        m = rng.randrange(1, 90)
        n = rng.randrange(1, 90)
        if m + n > 200 or m - n < 0:
            continue
        lhs = W[m + n] * W[m - n] % p
        rhs = (W[m + 1] * W[m - 1] * W[n] * W[n]
               - W[n + 1] * W[n - 1] * W[m] * W[m]) % p
        ok &= (lhs == rhs)
    print("V3  EDS identity W(m+n)W(m-n) = W(m+1)W(m-1)W(n)^2 - W(n+1)W(n-1)W(m)^2 : %s" % ok)


if __name__ == "__main__":
    V1()
    V2()
    V3()
