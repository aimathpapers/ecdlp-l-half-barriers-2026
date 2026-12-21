"""BGL native_reduction_check.py — checks for the narrowed BG-L question:
does the trace identity give a NATIVE integer-box reduction
#SubsetSum -> zero-counting of a quadratic form mod N in [0,L)^d
(d = O(n) or smaller, no Boolean digit packing)?

Checks (all brute force, no floating point except the trace sums):
  A. d = n, L = 2: Q(x) = (a.x - t)^2 mod N, N prime > max(sum a, |t|).
     Z == #SubsetSum, and the trace identity recovers Z from S.
  B. d = n, L = 3: Q(x) = (a.x - t)^2 + sum_i x_i(x_i - 1) mod N,
     N prime > max_B Q. Non-Boolean points are killed; Z == #SubsetSum.
  C. Digit obstruction: y -> y mod 2 on {0,1,2,3} is not a quadratic mod p.
  D. Degree-2 forms vanishing on {0,1}^d are exactly the penalties
     sum c_i (x_i^2 - x_i): kernel dimension == d.  A nonzero univariate
     quadratic cannot vanish on 3 points, so a quadratic cannot force a
     coordinate to a set of size >= 3.
  E. Barrier arithmetic at the #ETH boundary (F3 Prop. 5.1 / 5.3).
"""
import cmath, math
from itertools import product


def is_prime(m):
    if m < 2:
        return False
    for q in range(2, int(m ** 0.5) + 1):
        if m % q == 0:
            return False
    return True


def next_prime(m):
    while not is_prime(m):
        m += 1
    return m


def subset_sum_count(a, t):
    n = len(a)
    z = 0
    for x in product((0, 1), repeat=n):
        if sum(ai * xi for ai, xi in zip(a, x)) == t:
            z += 1
    return z


# ---------- A / B: the two d = n encodings + trace recovery ----------
def check_A():
    n, a, t = 4, [2, 3, 5, 7], 5
    N = next_prime(max(sum(a), abs(t)) + 1)
    Q = lambda x: (sum(ai * xi for ai, xi in zip(a, x)) - t) ** 2
    B = list(product((0, 1), repeat=n))
    Z = sum(1 for x in B if Q(x) % N == 0)
    Ztrue = subset_sum_count(a, t)
    # trace identity: S_k = sum_x e(k Q(x)/N), Tr = sum_{k in U} S_k
    Tr = 0j
    for k in range(1, N):
        Tr += sum(cmath.exp(2j * math.pi * (k * Q(x) % N) / N) for x in B)
    Zrec = (Tr.real + len(B)) / N
    print(f"A  n={n} L=2 N={N}  Z={Z}  #SubsetSum={Ztrue}  "
          f"|Tr-(N Z-|B|)|={abs(Tr - (N * Z - len(B))):.2e}  "
          f"Z_rec={Zrec:.6f}  {'OK' if Z == Ztrue and abs(Zrec - Z) < 1e-6 else 'FAIL'}")
    return Z == Ztrue


def check_B():
    n, a, t, L = 3, [1, 2, 4], 3, 3
    pen = lambda x: sum(xi * (xi - 1) for xi in x)
    Q = lambda x: (sum(ai * xi for ai, xi in zip(a, x)) - t) ** 2 + pen(x)
    B = list(product(range(L), repeat=n))
    N = next_prime(max(Q(x) for x in B) + 1)
    Z = sum(1 for x in B if Q(x) % N == 0)
    Ztrue = subset_sum_count(a, t)
    Tr = 0j
    for k in range(1, N):
        Tr += sum(cmath.exp(2j * math.pi * (k * Q(x) % N) / N) for x in B)
    Zrec = (Tr.real + len(B)) / N
    print(f"B  n={n} L={L} N={N} |B|={len(B)}  Z={Z}  #SubsetSum={Ztrue}  "
          f"|Tr-(N Z-|B|)|={abs(Tr - (N * Z - len(B))):.2e}  "
          f"Z_rec={Zrec:.6f}  {'OK' if Z == Ztrue and abs(Zrec - Z) < 1e-6 else 'FAIL'}")
    return Z == Ztrue


# ---------- C: y -> y mod 2 is not a quadratic mod p ----------
def check_C():
    out = []
    for p in (5, 7, 11, 13):
        # solve alpha y^2 + beta y + gamma = (y mod 2) for y = 0,1,2
        # y=0 -> gamma = 0; y=1 -> alpha+beta = 1; y=2 -> 4 alpha+2 beta = 0
        gamma = 0
        # alpha+beta=1, 4alpha+2beta=0 -> beta = 1-alpha -> 4a+2-2a=0 -> 2a=-2
        alpha = (-2) * pow(2, p - 2, p) % p
        beta = (1 - alpha) % p
        val3 = (alpha * 9 + beta * 3 + gamma) % p
        out.append((p, val3, 3 % 2))
    ok = all(v != 1 for (_, v, _) in out)
    print("C  p, fitted quad at y=3, y mod 2:", [(p, v, r) for (p, v, r) in out],
          "->", "not a quadratic: OK" if ok else "FAIL")
    return ok


# ---------- D: degree-2 forms vanishing on the Boolean cube ----------
def rank_mod_p(rows, p):
    M = [r[:] for r in rows]
    r = 0
    ncols = len(M[0])
    for c in range(ncols):
        piv = None
        for i in range(r, len(M)):
            if M[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(v * inv) % p for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        r += 1
    return r


def check_D():
    p = 7
    ok = True
    for d in (2, 3, 4):
        # monomials 1, x_i, x_i x_j (i<=j): 1 + d + d(d+1)/2 coefficients
        def ev(x):
            return ([1] + [x[i] for i in range(d)] +
                    [x[i] * x[j] for i in range(d) for j in range(i, d)])
        rows = [[v % p for v in ev(x)] for x in product((0, 1), repeat=d)]
        k = len(rows[0]) - rank_mod_p(rows, p)
        ok = ok and k == d
        print(f"D  d={d}  degree-2 forms vanishing on {{0,1}}^d: dim={k} (expect {d})")
    # univariate quadratic vanishing on 3 points: dim 0
    rows = [[(y * y) % p, y % p, 1] for y in (0, 1, 2)]
    k3 = 3 - rank_mod_p(rows, p)
    ok = ok and k3 == 0
    print(f"D  univariate quadratics vanishing on 3 points: dim={k3} (expect 0)")
    return ok


# ---------- E: barrier arithmetic ----------
def check_E():
    for n in (64, 256):
        for name, L in (("L=n", n), ("L=2^n", 2 ** n)):
            U = 1 + math.log2(2 * L) + math.log2(n + 2)
            d = n / math.log2(U)
            print(f"E  n={n} {name}: U={U:.2f}  d_sharp=n/log2 U={d:.2f}  "
                  f"d_sharp*log2 U={d * math.log2(U):.2f} (=n)")
    return True


if __name__ == "__main__":
    ok = True
    ok = check_A() and ok
    ok = check_B() and ok
    ok = check_C() and ok
    ok = check_D() and ok
    check_E()
    print("ALL:", "OK" if ok else "FAIL")
