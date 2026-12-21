"""BGL trace_check.py — verify the trace identity for prime and composite N.

Identity: with S_k = sum_{x in B} e(k Q(x)/N), Q integer-valued quadratic,
  Tr_{Q(zeta_N)/Q}(S_1) = sum_{k in (Z/N)^*} S_k = sum_{x in B} c_N(Q(x)),
where c_N(m) = sum_{k in (Z/N)^*} e(km/N) is the Ramanujan sum
  c_N(m) = mu(N/g) * phi(N) / phi(N/g),  g = gcd(N,m).
For N prime: c_N(m) = N-1 if N|m, else -1, so
  Tr(S_1) = N * #{x in B : Q(x) = 0 mod N} - |B|.
For composite N: Tr(S_1) = sum_{d | N} c_N-class weight, i.e. a gcd-weighted
count; the zero count is recovered by Möbius inversion over divisors of N
(see count_complexity.py / report section 1).
"""
import cmath, math
from itertools import product
from sympy import totient, mobius, divisors

def ramanujan(N, m):
    g = math.gcd(N, m)
    return mobius(N // g) * totient(N) // totient(N // g)

def Q_eval(A, c, x):
    d = len(x)
    s = 0
    for a in range(d):
        s += c[a] * x[a]
        for b in range(a, d):
            s += A[a][b] * x[a] * x[b]
    return s

def box(L, d):
    return product(*[range(L)] * d)

def check(N, d, L, A, c):
    # brute force the Ramanujan-weighted sum
    W = 0
    Z = 0
    nb = 0
    for x in box(L, d):
        m = Q_eval(A, c, x) % N
        W += ramanujan(N, m)
        if m == 0:
            Z += 1
        nb += 1
    # trace: sum over units k of S_k, computed in complex arithmetic
    Tr = 0j
    units = [k for k in range(1, N) if math.gcd(k, N) == 1]
    for k in units:
        S = 0j
        for x in box(L, d):
            m = Q_eval(A, c, x)
            S += cmath.exp(2j * math.pi * (k * m % N) / N)
        Tr += S
    # zero count from the trace by Möbius inversion over divisors
    # n_e := #{x : e | Q(x)}.  sum_{x} c_N(Q(x)) = sum_{x} sum_{k in U(N)} e(kQ/N)
    # and c_N(m) = sum_{e | gcd(N,m)} e * mu(N/e)  =>  Tr = sum_{e|N} e mu(N/e) n_e.
    # Solve for n_N given n_e for e < N (computed directly here).
    nN_from_trace = None
    if abs(Tr.imag) < 1e-8:
        tr = Tr.real
        # subtract proper divisors
        rest = 0.0
        for e in divisors(N):
            if e == N:
                continue
            ne = sum(1 for x in box(L, d) if Q_eval(A, c, x) % e == 0)
            rest += e * mobius(N // e) * ne
        nN_from_trace = (tr - rest) / N
    return int(W), Tr, Z, nb, nN_from_trace

if __name__ == "__main__":
    tests = []
    # prime N, d=1 and d=2
    tests.append((5, 1, 2, [[1]], [3]))
    tests.append((5, 2, 2, [[1, 2], [0, 3]], [1, 4]))
    tests.append((7, 2, 2, [[2, 1], [0, 3]], [0, 5]))
    tests.append((7, 1, 3, [[1]], [0]))
    # composite N coprime to disc
    tests.append((9, 2, 2, [[1, 2], [0, 1]], [3, 4]))
    tests.append((15, 2, 2, [[1, 2], [0, 4]], [1, 2]))
    tests.append((8, 2, 2, [[1, 2], [0, 1]], [1, 0]))
    tests.append((12, 2, 2, [[1, 2], [0, 1]], [1, 2]))
    print(f"{'N':>3} {'d':>2} {'L':>2} {'|B|':>4} {'W=sum c_N':>10} {'Tr(S)':>22} {'Z':>4} {'n_N from Tr':>12}")
    for (N, d, L, A, c) in tests:
        W, Tr, Z, nb, nN = check(N, d, L, A, c)
        nNs = "None" if nN is None else f"{nN:.6f}"
        print(f"{N:>3} {d:>2} {L:>2} {nb:>4} {W:>10} {Tr.real:>10.6f}{Tr.imag:>+9.2e}i {Z:>4} {nNs:>12}")
    # precision check: max |Tr - W| over random instances
    import random
    random.seed(1)
    worst = 0.0
    for _ in range(200):
        N = random.choice([5, 7, 8, 9, 12, 15])
        d = random.choice([1, 2])
        L = random.choice([2, 3])
        A = [[random.randrange(N) if b >= a else 0 for b in range(d)] for a in range(d)]
        c = [random.randrange(N) for _ in range(d)]
        W, Tr, Z, nb, nN = check(N, d, L, A, c)
        worst = max(worst, abs(Tr - W))
    print("max |Tr(S) - sum_x c_N(Q(x))| over 200 random instances:", f"{worst:.3e}")
