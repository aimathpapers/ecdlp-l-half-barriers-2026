#!/usr/bin/env python3
"""ks2_cite_check.py -- every quotation in report.md occurs at the cited line of
kiltz.txt (../B5-glv-kiltz/kiltz.txt).

Each entry is (line_number, phrase, section_label).  The phrase is matched as a
substring of that single line, after collapsing internal runs of blanks to one
space (the PDF text has column padding).

Exit code 0 iff all pass.
"""
import re
import sys

KILTZ = "../B5-glv-kiltz/kiltz.txt"

CITES = [
    # --- the degeneration: Sec.12 and downstream -------------------------
    (1104, "near a degeneration at which the inverse images of a projected", "Sec.12"),
    (1120, "Lemma 12.1. Fix any finite list of projected values", "Lemma 12.1"),
    (1122, "branches for small nonzero t", "Lemma 12.1"),
    (1133, "the Segre embedding of", "Lemma 12.1 proof"),
    (1188, "The orders are determined by the charts alone", "Sec.13.1"),
    (1256, "The initial values of the", "Sec.13.2"),
    (1361, "D2 = M + Emax +", "Sec.14.3"),
    (1375, "The number of calls to Lemma 2.1 is bounded by", "Sec.14.3"),
    (1419, "Their intersection number on the Segre fourfold", "Sec.15.1"),
    (1425, "Lemma 12.1 applies to", "Sec.15.1"),
    (359, "fixed degree", "Sec.3.1"),
    # --- the auxiliary-prime CRT: Lemma 2.1 ------------------------------
    (286, "auxiliary primes b exceeding twice the sum of the base degrees", "Lemma 2.1"),
    (290, "Use signed Chinese remaindering before reducing the defining", "Lemma 2.1"),
    (292, "At a good node in", "Lemma 2.1"),
    (300, "The number of nodes and the remaining exact arithmetic cost at most", "Lemma 2.1"),
    (1525, "Run Lemma 2.1 successively at the required nodes", "Sec.15.2"),
    (3270, "stopping threshold of at most", "App. J.3"),
    (2529, "Recovery at an auxiliary prime", "App. B.2"),
    (2531, "auxiliary prime b", "App. B.2"),
    # --- the cheap Sec.21 CRT --------------------------------------------
    (2010, "We recover the integer polynomial", "Sec.21"),
    (2022, "by the Chinese remainder theorem", "Sec.21"),
    (2023, "(1 + 4ℓ)4", "Sec.21"),
    (2024, "primes exceeding twice this quantity suffices", "Sec.21"),
    (2006, "Any other hyperplane", "Sec.21"),
    (2008, "A projective normal w determines the polynomial", "Sec.21"),
    (2034, "Thus the nonleading coefficients vanish simultaneously exactly at x", "Sec.21"),
    # --- what does NOT use either device ---------------------------------
    (1563, "The algorithm does not know M", "Sec.16"),
    (1586, "Choose Pe with [ℓ] Pe = P. It belongs to K", "Sec.17.1"),
    (1595, "It follows that Aw", "Sec.17.1"),
    (1607, "on both geometric fibers", "Prop 17.1"),
    (1609, "for at least one i", "(17.3)"),
    (1630, "constructions commute with reduction", "Prop 17.1 proof"),
    (1652, "We work with one lift for each auxiliary prime", "Sec.18"),
    (1660, "We take r = O(n) as in Section 21", "Sec.18.1"),
    (1865, "With e = v p ( Dw ) the", "Sec.19.1"),
    (1982, "and the argument is 4ℓ MZ", "Sec.20.3"),
    (1984, "The final series is therefore a product of four odd theta functions", "Sec.20.3"),
    (1988, "equivalently", "Sec.20.3"),
    (2159, "without extracting any ℓth root", "Lemma 23.1"),
    (2173, "and ℓ + 4 are coprime", "Lemma 23.1 proof"),
    (1548, "no auxiliary point such as", "Sec.16"),
]


def norm(s):
    return re.sub(r"\s+", " ", s).strip()


def scope_check():
    """Word-count checks behind the claim 'neither device occurs in Sec.16-21'."""
    with open(KILTZ, encoding="utf-8", errors="replace") as f:
        raw = f.read().split("\n")
    low = [x.lower() for x in raw]
    print("\n== scope checks (whole file / Sec.16-21 = l.1532-2036) ==")
    nod = [i + 1 for i, x in enumerate(low) if "nodal" in x]
    deg = [i + 1 for i, x in enumerate(low) if "degenerat" in x]
    crt = [i + 1 for i, x in enumerate(low) if "chinese remainder" in x]
    aux = [i + 1 for i, x in enumerate(low) if "auxiliar" in x]
    print(f"'nodal'      : {len(nod)} lines {nod}")
    print(f"'degenerat'  : {len(deg)} lines {deg}")
    print(f"'chinese rem': {len(crt)} lines {crt}")
    print(f"'auxiliar'   : {len(aux)} lines {aux}")
    in16 = [i for i in deg if 1532 <= i <= 2036]
    crt16 = [i for i in crt if 1532 <= i <= 2036]
    aux16 = [i for i in aux if 1532 <= i <= 2036]
    print(f"in Sec.16-21: degenerat {in16}, chinese-remainder {crt16}, auxiliary {aux16}")
    ok = (len(nod) == 0 and not in16 and crt16 == [2022]
          and aux16 == [1548, 1575, 1652, 1653, 1994])
    print("  (2404 = 'nondegenerate'; 3328 = Faltings-Chai title; 84/290/2065 are")
    print("   outside Sec.16-21; the 5 'auxiliar' hits in Sec.16-21 are auxiliary")
    print("   torsion/fields, not a CRT)")
    print("scope claim holds:", ok)
    return ok


def main():
    with open(KILTZ, encoding="utf-8", errors="replace") as f:
        lines = [norm(x) for x in f.read().split("\n")]
    ok = True
    for (n, phrase, label) in CITES:
        got = lines[n - 1] if 1 <= n <= len(lines) else "<out of range>"
        hit = norm(phrase) in got
        ok = ok and hit
        print(f"{'PASS' if hit else 'FAIL'} l.{n:<5d} {label:<22s} {phrase[:60]!r}")
        if not hit:
            print(f"        line {n}: {got[:120]!r}")
    print(f"\n{sum(1 for n,p,l in CITES)} citations, {'all PASS' if ok else 'FAILURES'}")
    ok = scope_check() and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
