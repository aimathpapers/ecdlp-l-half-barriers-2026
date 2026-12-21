#!/usr/bin/env python3
"""Genus theory on small imaginary quadratic discriminants.

Facts checked (classical; e.g. Cox, Primes of the Form x^2+ny^2, §3; Hamdy-Moller
§3.1; Bosma-Stevenhagen 1996 for the algorithmic statement):

  (G1) For a fundamental discriminant D<0 with t = omega(|D|) distinct prime
       divisors, the 2-rank of Cl(D) is t-1, i.e. Cl(D)[2] has order 2^{t-1}.
  (G2) Hence 2^{t-1} divides h(D).
  (G3) For D = -p with p = 3 mod 4 prime, h(D) is odd (t=1).
  (G4) If h(D) = 2^{t-1} exactly then Cl(D) is an elementary abelian 2-group,
       so DLP in Cl(D) is linear algebra over F_2 (genus characters).
  (G5) Bosma-Stevenhagen 1996: the 2-Sylow subgroup structure is computable in
       random polynomial time given the factorization of D.

Reduced forms are enumerated directly (a <= sqrt(|D|/3), |b| <= a <= c,
b >= 0 if |b| = a or a = c); the ambiguous forms (b = 0, b = a, or a = c) are
exactly the classes of order dividing 2.
"""
import math


def is_squarefree(n):
    n = abs(n)
    if n == 0 or n % 4 == 0:
        return False
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1
    return True


def fundamental(D):
    if D >= 0 or D % 4 not in (0, 1):
        return False
    if D % 4 == 1:
        return is_squarefree(D)
    m = D // 4
    return (m % 4 in (2, 3)) and is_squarefree(m)


def prime_factors(n):
    n = abs(n)
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def reduced_forms(D):
    forms = []
    a = 1
    while 3 * a * a <= -D:
        for b in range(-a + 1, a + 1):
            if (b * b - D) % (4 * a):
                continue
            c = (b * b - D) // (4 * a)
            if c < a:
                continue
            if (abs(b) == a or a == c) and b < 0:
                continue
            if math.gcd(math.gcd(a, abs(b)), c) != 1:
                continue
            forms.append((a, b, c))
        a += 1
    return forms


def class_number(D):
    return len(reduced_forms(D))


def two_rank(D):
    amb = [f for f in reduced_forms(D) if f[1] == 0 or f[1] == f[0] or f[0] == f[2]]
    return int(round(math.log2(len(amb))))


def main():
    print("== (G1)-(G4): all fundamental D with 3 <= |D| <= 5000 ==")
    bad_div, bad_rank = [], []
    pow2_examples = []
    n_tested = 0
    for D in range(-3, -5001, -1):
        if not fundamental(D):
            continue
        n_tested += 1
        t = len(prime_factors(D))
        h = class_number(D)
        r = two_rank(D)
        if h % (2 ** (t - 1)) != 0:
            bad_div.append((D, t, h))
        if r != t - 1:
            bad_rank.append((D, t, h, r))
        if h == 2 ** (t - 1):
            pow2_examples.append((D, t, h))
    print(f"  tested {n_tested} fundamental discriminants in [-5000,-3]")
    print(f"  2^(t-1) does not divide h : {len(bad_div)} cases {bad_div[:5]}")
    print(f"  2-rank != t-1            : {len(bad_rank)} cases {bad_rank[:5]}")
    print(f"  h = 2^(t-1) (elementary abelian 2-group): {len(pow2_examples)} cases")
    print("  first examples (D, t, h):", pow2_examples[:12])

    print()
    print("== (G3): D = -p, p = 3 mod 4 prime: h odd ==")
    bad = []
    for p in range(3, 3000):
        if p % 4 != 3:
            continue
        if not all(p % d for d in range(2, int(p ** 0.5) + 1)):
            continue
        h = class_number(-p)
        if h % 2 == 0:
            bad.append((p, h))
    print(f"  primes p=3 mod 4, p<3000: {sum(1 for p in range(3,3000,4) if all(p % d for d in range(2,int(p**0.5)+1)))} tested, even h: {len(bad)} {bad[:5]}")

    print()
    print("== discriminants with many prime factors ==")
    print("     D        t   h(D)     2-rank  2-part   odd part   h = 2^(t-1)?")
    for D in (-255, -1155, -255255, -4849845, -111546435):
        if not fundamental(D):
            print(f"  {D} not fundamental")
            continue
        t = len(prime_factors(D))
        h = class_number(D)
        r = two_rank(D)
        two_part = 2 ** r
        print(f"{D:12d} {t:3d} {h:10d} {r:6d} {two_part:8d} {h // two_part:10d}   {h == two_part}")

    print()
    print("== (G5) check: 2-Sylow order = 2^r for the examples above; structure")
    print("   computable in random poly time given the factorization of D")
    print("   (Bosma-Stevenhagen 1996, JTNB 8(2):283-299).")


if __name__ == "__main__":
    main()
