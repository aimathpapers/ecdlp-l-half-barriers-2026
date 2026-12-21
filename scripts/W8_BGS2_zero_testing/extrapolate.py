#!/usr/bin/env python3
"""
extrapolate.py -- numbers at the cryptographic size n = 259 (l a 256-bit prime).

Uses:
  M = 591283 bits (B2-explicit-dstar/report.md sec. 3.5 item 13)
  M_min(t,l,r) = (pi t / ln2) l + 4 log2(1/sin(pi/r)) - 4 + log2 H(t) + o(1)
  H(t) = lim_l max_z sum_w |T_w(z)| / l^2  (measured, r=5, h_fixed.log:
         H(0.2)=0.9636, H(0.5)=0.5206, H(0.866)=0.1739, H(1.0)=0.1145)
  kappa_zero^*(r) = min_c kappa_zero(c,r)   (t = c/l)
  r = O(n) ~ 5..61 (r=5 used for the quoted optimum)
"""
import math

n = 259
log2l = 256.0
l = 2.0 ** log2l
M = 591283
ln2 = math.log(2)
H = {0.2: 0.9636, 0.5: 0.5206, 0.8660254: 0.1739, 1.0: 0.1145}

print(f"n={n}, log2 l={log2l}, l=2^{log2l}, M={M} bits (log2 M={math.log2(M):.2f})")
print()
print("fixed tau = i t:  M_min = (pi t / ln2) l + const(t),  r=5")
print("  const(t) = 4 log2(1/sin(pi/5)) - 4 + log2 H(t) = -0.934 + log2 H(t)")
for t in (0.2, 0.5, 0.8660254, 1.0):
    lead = (math.pi * t / ln2) * l
    const = 4 * math.log2(1 / math.sin(math.pi / 5)) - 4 + math.log2(H[t])
    k = lead * 2 ** const
    print(f"  t={t:5.3f}: leading term = 2^{math.log2(lead):.2f} bits, "
          f"const={const:+.2f}, M_min = 2^{math.log2(k):.2f} bits; "
          f"log2(M_min/M) = {math.log2(k/M):.2f}")
print()
print("optimized tau = i c/l (r=5):  kappa_zero min = 2.17 bits at c = 0.40")
print("  floating-point relative precision:  ~2.2 bits (+2 guard = 4.2)")
print("  fixed-point absolute precision per term: kappa_zero + log2(max|T|/avg|T|) + O(1)")
print("    at c=0.40, max|T|/avg|T| = O(l^2) -> 2.17 + 2 log2 l + O(1) = "
      f"{2.17 + 2*log2l:.1f} bits")
print("  direct sum cost l^2 = 2^512 terms; leading term 2^108.09")
print()
print("comparison: M_min(fixed t=1) / M = 2^{:.1f}; M_min(fixed t=0.2) / M = 2^{:.1f}".format(
    math.log2((math.pi / ln2) * l * 2 ** (4 * math.log2(1 / math.sin(math.pi / 5)) - 4 + math.log2(H[1.0])) / M),
    math.log2((math.pi * 0.2 / ln2) * l * 2 ** (4 * math.log2(1 / math.sin(math.pi / 5)) - 4 + math.log2(H[0.2])) / M)))
print()
print("F7 threshold check: M_min at fixed tau is Omega(l) = Omega(2^n) >> M = Theta(n^2);")
print("at optimized tau the zero-test precision is O(log r) bits (floating point) or")
print("O(log l)=O(n) bits (fixed-point absolute), but the evaluation still needs l^2")
print("terms or the rank-429 Gaussian machinery whose precision M is set by the")
print("rational weights W.")
