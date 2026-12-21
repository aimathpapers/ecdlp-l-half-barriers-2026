"""QR-1: what exactly does (Z) need?  Width and range arithmetic.

(Z) (auxiliary-orders.md, line 26): there is a fixed 0 < delta <= 1/2 such that
zeta(s) != 0 for Re s > 1 - delta.  This script records the three quantitative
uses of (Z) in auxiliary-orders.md Sec. 5 and G6 (Z12), and checks that the
delta values delivered by the two preprints (1/8 and 1/12) satisfy all of them.

All logs are natural logarithms.  Run:  python3 check_z_needs.py
"""
import math

print("=" * 78)
print("A. (Z) as stated, and the delta values on offer")
print("=" * 78)
for name, delta, src in [
    ("RH", 0.5, "auxiliary-orders.md l.26 (ordinary RH suffices)"),
    ("Sept 30 preprint Thm 1.1", 1 / 8, "zero-free Re s > 7/8"),
    ("Oct 5 preprint Thm 1.1", 1 / 12, "zero-free Re s > 11/12"),
]:
    print(f"  {name:28s} delta = {delta:.6f}  (1-delta = {1-delta:.6f})  "
          f"0<delta<=1/2: {0 < delta <= 0.5}   [{src}]")

print()
print("=" * 78)
print("B. Use 1: delta <= 1/2 is needed for the prime-power term (auxiliary-orders l.123)")
print("=" * 78)
print("  prime powers contribute O(Y^{-1/2}); the target error is W^2 Y^{-delta}.")
print("  Y^{-1/2} <= Y^{-delta}  <=>  delta <= 1/2.  All three deltas pass:",
      all(0 < d <= 0.5 for d in (0.5, 1 / 8, 1 / 12)))

print()
print("=" * 78)
print("C. Use 2: the error in (7), eps = W^2 Y^{-delta}, must be << L^{-30}")
print("=" * 78)
print("  Form (2): k = floor(sqrt(L/log L)), W = (L-log 2)/k, Y = e^W.")
print(f"  {'L':>10s} {'k':>10s} {'W':>14s} {'W/sqrt(L log L)':>16s} "
      f"{'delta*W-30 log L':>18s} {'delta=1/8':>10s} {'delta=1/12':>11s}")
for L in [10**3, 10**6, 10**9, 10**12, 10**18]:
    k = int(math.floor(math.sqrt(L / math.log(L))))
    W = (L - math.log(2)) / k
    dW = W / math.sqrt(L * math.log(L))
    need = 30 * math.log(L)
    e8 = 0.125 * W - need
    e12 = (1 / 12) * W - need
    print(f"  {L:10.0e} {k:10d} {W:14.4f} {dW:16.6f} {0.125*W-30*math.log(L):18.2f} "
          f"{e8:10.2f} {e12:11.2f}")
print("  (columns 'delta*W-30 log L' give the exponent margin; positive means")
print("   W^2 e^{-delta W} << L^{-30}.  delta=1/8 column is for the same test.)")
print("  limit W/sqrt(L log L) -> 1, as (2) claims; all margins -> +infinity.")


def margin(L, delta):
    k = math.floor(math.sqrt(L / math.log(L)))
    W = (L - math.log(2)) / k
    return delta * W - 30 * math.log(L) - 2 * math.log(W)


def first_L(delta):
    lo, hi = 10.0, 1e12
    while margin(hi, delta) <= 0:
        hi *= 10
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if margin(mid, delta) > 0:
            hi = mid
        else:
            lo = mid
    return hi


print("  first L with W^2 e^{-delta W} <= L^{-30} (asymptotic threshold, not used by the note):")
for delta in (1 / 8, 1 / 12):
    print(f"    delta = {delta:.6f}: L ~ {first_L(delta):.3e}")

print()
print("=" * 78)
print("D. Use 3: the crude sup x length bound would need an explicit lower bound delta>0.35")
print("=" * 78)
print("  On L^40 < |t| <= P^{7/10}, |A_1(t)| <= 4/t^2 + eps <= L^{-80} + eps,")
print("  eps = L^4 e^{-delta W}.  Crude integral <= P^{7/10} (eps + L^{-80})^{2k}.")
print("  Log of that bound: 0.7 L - 2 delta W k + o(L) = (0.7 - 2 delta) L + o(L),")
print("  since W k = L - log 2.  Negative iff delta > 0.35.")
for delta in (0.35, 1 / 8, 1 / 12, 0.5):
    print(f"    delta = {delta:.6f}: 0.7 - 2 delta = {0.7 - 2*delta:+.4f}  "
          f"-> {'negative' if 0.7 - 2*delta < 0 else 'NOT negative (crude bound fails)'}")
print("  The note's moment bound (6) is exactly what removes this requirement (l.130).")

print()
print("=" * 78)
print("E. Use 4: G6 polynomial-time subfamily uses (Z12), delta = 1/12, explicitly")
print("=" * 78)
print("  G6 Sec.2: eps = L_0^4 e^{-W/12}, W = C l^2/log l, C = 10^8; needs W >> log L_0.")
print("  delta=1/8 gives e^{-W/8} <= e^{-W/12}, so the Sept 30 theorem also covers (Z12).")
print("  Check 1/8 >= 1/12:", 1 / 8 >= 1 / 12)
for l in (10, 40, 100):
    C = 1e8
    W = C * l * l / math.log(l)
    L0 = 10.0 * l  # L_0 = C*l^2/log l in G6; order of magnitude only
    print(f"    l={l:4d}: W={W:.3e}, 12 log L_0 ~ {12*math.log(L0):.1f}, "
          f"W/(12 log L_0)={W/(12*math.log(L0)):.3e}")

print()
print("=" * 78)
print("F. Use 5: the range in P unlocked by (Z) (auxiliary-orders Sec. 6)")
print("=" * 78)
print("  With (Z): 2P <= q^{1/1000}.  Then log(2P) <= (1/1000) log q and")
print("  W/V <= 1/sqrt(1000) = %.6f < 1/16 = %.6f  (threshold margin 1.98)."
      % (1 / math.sqrt(1000), 1 / 16))
print("  Without (Z): log(2P) <= 1e-6 (log q)^{3/4}(log log q)^{1/4}.")
print("  So (Z) widens the usable P-range from q^{(log q)^{-1/4}-ish} to q^{1/1000}.")
