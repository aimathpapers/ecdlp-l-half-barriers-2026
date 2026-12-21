"""BGL subset_sum_check.py — numerical check of the aperiodic-type 1-coordinate
indicator identity behind the #SubsetSum reduction (report section 2.1).

For a prime p > L (L = max digit value + 1, so values 0..L-1 < p) define
  w(t) = (1/(p-1)) * sum_{k=1}^{p-1} e(k t / p) = 1 if p | t else -1/(p-1).
For random instance values (n, L, p) we check
  sum_{k=1}^{p-1} sum_{x in [0,L)^n} e(k (sum_i x_i a_i)/p)
     = (p-1) * #subset-sum solutions - (|B| - #solutions)
i.e.  Tr(S) = p * #{x : sum x_i a_i = 0 mod p} - |B|.
"""
import cmath, math, random

def indicator_check(n, L, p, trials=5):
    random.seed(7)
    worst = 0.0
    ok = True
    for _ in range(trials):
        a = [random.randrange(1, p) for _ in range(n)]
        # direct trace
        Tr = 0j
        for k in range(1, p):
            for x in range(L ** n):
                t = 0
                y = x
                for i in range(n):
                    t += (y % L) * a[i]
                    y //= L
                Tr += cmath.exp(2j * math.pi * (k * t % p) / p)
        Z = 0
        for x in range(L ** n):
            t = 0
            y = x
            for i in range(n):
                t += (y % L) * a[i]
                y //= L
            if t % p == 0:
                Z += 1
        pred = p * Z - L ** n
        worst = max(worst, abs(Tr - pred))
        ok = ok and abs(Tr - pred) < 1e-6
    return worst, ok

if __name__ == "__main__":
    print(f"{'n':>2} {'L':>2} {'p':>3} {'max|Tr - (pZ-|B|)|':>24}")
    for (n, L, p) in [(3, 2, 5), (3, 3, 7), (4, 2, 5), (2, 5, 7), (3, 2, 11)]:
        w, ok = indicator_check(n, L, p)
        print(f"{n:>2} {L:>2} {p:>3} {w:>24.3e}  {'OK' if ok else 'FAIL'}")
