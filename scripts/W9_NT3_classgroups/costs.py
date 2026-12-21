#!/usr/bin/env python3
"""Costs (log2 bits) of class-group DLP attacks, and the corpus's subfamily
constants mapped onto them.

Class-group state of the art (all L_{|D|}[1/2, kappa], |D| = 2^lambda):
  Hafner-McCurley 1989 (class group / DL, rigorous under ERH): kappa = sqrt(2)
  Vollmer 2000 (as quoted by Hamdy-Moller 2000 §3.2):          kappa = (3/4) sqrt(2)
  Jacobson 2000 Cl-MPQS (empirical, Hamdy-Moller §3.2):        kappa = 1
  generic rho:                                                 sqrt(h) = 2^(lambda/4)

Corpus subfamily constants (time 2^{(c+o(1)) X}, X = sqrt(n log2 n), n = bit
length of the group order; H3 §7, G4, G5, G1):
  invariant-sampling  c = sqrt(3/sqrt(e)) = 1.3489225  (positive density, CONDITIONAL (Z))
  three-quarter       c = sqrt(3)          = 1.7320508  (unconditional, density -> 0)
  hasse-products      c = 3/sqrt(2)        = 2.1213203
  general fallback    c = sqrt(12)         = 3.4641016

Mapping: a class group of order h = 2^{lambda/2} has n = lambda/2, so
  corpus bits = c * sqrt((lambda/2) log2(lambda/2)),
  index-calculus bits = kappa * sqrt(ln|D| ln ln|D|) / ln 2.
The asymptotic ratio of the two per-kappa scales is c/sqrt(2); at finite
lambda the exact effective kappa is computed below.
"""
import math

LAMBDAS = [1024, 1665, 1827, 2048, 3072, 3400, 4096, 6784]

C_CORPUS = [
    ("invariant-sampling (Z)", math.sqrt(3 / math.sqrt(math.e))),
    ("three-quarter", math.sqrt(3)),
    ("hasse-products", 3 / math.sqrt(2)),
    ("sqrt12", math.sqrt(12)),
]
K_INDEX = [
    ("Hafner-McCurley", math.sqrt(2)),
    ("Vollmer", 0.75 * math.sqrt(2)),
    ("Jacobson empirical", 1.0),
]


def L_bits(lam, kappa):
    """log2 of L_{|D|}[1/2, kappa] for |D| = 2^lam."""
    lnD = lam * math.log(2)
    return kappa * math.sqrt(lnD * math.log(lnD)) / math.log(2)


def corpus_bits(lam, c):
    """log2 of 2^{(c+o(1)) X}, n = lam/2, X = sqrt(n log2 n)."""
    n = lam / 2.0
    return c * math.sqrt(n * math.log2(n))


def eff_kappa(lam, c):
    """kappa with the same bit cost as corpus_bits(lam, c)."""
    return corpus_bits(lam, c) / L_bits(lam, 1.0)


def main():
    print("== 1. class-group attack costs (log2 bits) ==")
    hdr = " lambda  generic   " + "  ".join(f"{n:>18s}" for n, _ in K_INDEX)
    print(hdr)
    for lam in LAMBDAS:
        row = f"{lam:7d} {lam/4:8.1f}   "
        row += "  ".join(f"{L_bits(lam, k):18.2f}" for _, k in K_INDEX)
        print(row)

    print()
    print("== 2. the corpus's subfamily constants, if the thresholds were granted ==")
    print(" lambda   " + "  ".join(f"{n:>28s}" for n, _ in C_CORPUS))
    for lam in LAMBDAS:
        row = f"{lam:7d}   "
        row += "  ".join(f"{corpus_bits(lam, c):14.2f} (k={eff_kappa(lam, c):.3f})" for _, c in C_CORPUS)
        print(row)

    print()
    print("== 3. effective kappa vs the asymptotic c/sqrt(2) ==")
    for name, c in C_CORPUS:
        print(f"  {name:24s} c={c:.4f}  c/sqrt2={c/math.sqrt(2):.4f}  "
              f"eff kappa(1024)={eff_kappa(1024, c):.4f}  eff kappa(3072)={eff_kappa(3072, c):.4f}"
              f"  eff kappa(6784)={eff_kappa(6784, c):.4f}")

    print()
    print("== 4. prize / loss at lambda = 1024, 1827, 2048, 3072 (bits vs index calculus) ==")
    for lam in (1024, 1827, 2048, 3072):
        base = L_bits(lam, 1.0)
        print(f"  lambda={lam}: Jacobson(1.0)={base:.2f}")
        for name, c in C_CORPUS:
            b = corpus_bits(lam, c)
            print(f"    {name:24s} {b:8.2f} bits   delta vs Jacobson = {base-b:+7.2f}"
                  f"   delta vs HM(sqrt2) = {L_bits(lam, math.sqrt(2))-b:+7.2f}")
        print(f"    {'Hamdy-Moller optimum':24s} (see smooth_attack.py)")

    print()
    print("== 5. asymptotic mapping ==")
    print("  corpus time 2^{(c+o(1))X}, X = sqrt(n log2 n), n = log2 h = (1/2) log2|D|:")
    print("  => exponent constant = c/sqrt(2) in the L_{|D|}[1/2, kappa] normalisation.")
    for name, c in C_CORPUS:
        print(f"    {name:24s}: c/sqrt2 = {c/math.sqrt(2):.4f}   (vs 1.0 empirical, 1.061 rigorous, 1.414 HM)")


if __name__ == "__main__":
    main()
