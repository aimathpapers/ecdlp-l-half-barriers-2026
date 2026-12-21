#!/usr/bin/env python3
"""H3 thresholds (H3-thresholds/report.md) in the class-group parameter.

H3 gives the best threshold of the four-sevenths engine as
    L = log P >= 10^17.35          (eventual, k0 = 69, sharp C),
with L = log q for a q-bit field and n = log_2 q bits (H3 §7: a 256-bit group
has L = 177.45).  All-shaved constants give 10^13.97 (H3 §5).

For an imaginary quadratic order of discriminant D with |D| = 2^lambda:
  * Brauer-Siegel: log h ~ log sqrt|D|  =>  the group order h has lambda/2 bits
    (Dobson-Galbraith-Smith §3.1, Eq. (1));  we call that n_h = lambda/2.
  * the supplement's n is the bit length of the ambient group order, so the
    class-group analogue of L is L_h = n_h ln 2 = (lambda/2) ln 2.
  * the alternative (identifying the field size with |D|) is L_D = lambda ln 2.
Nothing here is a claim about the supplement; this is a parameter comparison.
"""
import math

BEST = 17.35        # H3 §4, §7: best threshold, log10 L
SHAVED = 13.97      # H3 §5: all constants shaved (k0 = 100)
AS_STATED = 27.47   # H3 §0: G1 as stated
K0 = 69             # H3 §2.2: smallest admissible k
C6 = 6e16           # H3 §5: 4 * 1500 * 1e5 * 1e8

LAMBDAS = [1024, 1665, 1827, 2048, 3072, 3400, 4096, 6784]
C_BEST = math.sqrt(3 / math.sqrt(math.e))   # 1.3489225, invariant-sampling bound (G5 §1.1)
C_TQ = math.sqrt(3)                         # 1.7320508, three-quarter (G4 §1)
C_HP = 3 / math.sqrt(2)                     # 2.1213203, hasse-products
C_GEN = math.sqrt(12)                       # 3.4641016, general fallback


def main():
    print("== 1. H3 threshold in the class-group parameter ==")
    print(" lambda   n_h    L_h      log10 L_h   gap_h   L_D      log10 L_D   gap_D   gap_h(13.97)")
    for lam in LAMBDAS:
        nh = lam / 2
        Lh = nh * math.log(2)
        LD = lam * math.log(2)
        print(f"{lam:7d} {nh:6.0f} {Lh:9.2f} {math.log10(Lh):10.4f} {BEST-math.log10(Lh):7.2f}"
              f" {LD:9.2f} {math.log10(LD):10.4f} {BEST-math.log10(LD):7.2f}"
              f" {SHAVED-math.log10(Lh):8.2f}")

    print()
    print("== 2. what the threshold requires ==")
    bits_req = 10 ** 17.51          # H3 §7: log2 q >= 10^17.51 bits
    print(f"log2 q >= 10^17.51 = {bits_req:.3e} bits  (H3 §7)")
    print(f"  if q is the group order (n_h = log2 h):  lambda = 2*10^17.51 = {2*bits_req:.3e} bits")
    print(f"  if q is the field size (n = log2 |D|):   lambda = 10^17.51   = {bits_req:.3e} bits")
    for lam in (1024, 2048, 3072):
        print(f"  ratio to lambda={lam}: {bits_req/lam:.2e} (field identification),"
              f" {2*bits_req/lam:.2e} (group-order identification)")
    # the window condition of H3 §3.1 / §5: C6 * k0^{7/2} <= L^{3/2}
    print()
    print("== 3. window condition C6*k0^(7/2) <= L^(3/2) at cryptographic lambda ==")
    for lam in (1024, 1827, 2048, 3072):
        Lh = (lam / 2) * math.log(2)
        lhs = C6 * K0 ** 3.5
        rhs = Lh ** 1.5
        print(f"  lambda={lam:5d}: L_h={Lh:8.2f}  L_h^(3/2)={rhs:10.3f}"
              f"  C6*k0^(7/2)={lhs:.3e}  factor={lhs/rhs:.3e}"
              f"  (constant must be <= {rhs/K0**3.5:.3e})")
    # cost at the threshold itself
    print()
    print("== 4. cost at the threshold (H3 §7: n = 10^17.51 bits) ==")
    n = bits_req
    X = math.sqrt(n * math.log2(n))
    print(f"  n = {n:.3e} bits, X = sqrt(n log2 n) = {X:.3e}")
    for name, c in (("invariant-sampling (Z)", C_BEST), ("three-quarter", C_TQ),
                    ("hasse-products", C_HP), ("sqrt12", C_GEN)):
        bits = c * X
        print(f"  c={c:.4f} ({name}): log2 T = {bits:.3e} bits  (log10 = {math.log10(bits):.3f})")
    print("  => at the threshold the attack cost is 2^(~10^9.6) operations: galactic.")


if __name__ == "__main__":
    main()
