#!/usr/bin/env python3
"""ks2_numbers.py -- reproduces every number quoted in report.md.

Sources: B2-explicit-dstar/report.md Sec.3.2 (items 1-4), Sec.3.3 (items 5-8),
Sec.3.7 (the 15-row core table), Sec.4; Kiltz Sec.21 (the cheap CRT);
F6 Sec.2 (|V| = l^2 terms); Kiltz Sec.3.1 (delta = 4! 4^4).
"""
import math

n = 259  # the reference size of B2 / F7 (log2 l ~ 256)
log2 = math.log2


def hdr(s):
    print("\n== " + s + " ==")


# ---------------------------------------------------------------- B2 Sec.3.2
hdr("B2 Sec.3.2: table length, weights, denominators")
Hd = (11 * (4 * 65537) ** 2) // 12
print(f"H_d = {Hd}   log2 H_d = {log2(Hd):.3f}  (B2: 62,994,776,078 ; 35.875)")

d = 11  # d = 11 in B2; B = A_rad^2 + 1 = 65537
Arad = 2 ** 16
B = Arad ** 2 + 1
print(f"B = A_rad^2+1 = {B}  (B2 uses B = 65537)")

coef_bits = 2 * d * log2(1 + 2 * math.sqrt(Hd))
print(f"coefficient bits 2d log2(1+2 sqrt(H_d)) = {coef_bits:.2f}  (B2: 416.62)")

log2_LA = (Hd + 1) * (coef_bits + 0.5 * log2(Hd + 1))
print(f"log2 L_A = {log2_LA:.3e} = 2^{log2(log2_LA):.2f}  (B2: 2.737e13 = 2^44.64)")

hprime = 12
Lw = hprime * log2_LA + hprime * log2(hprime)
print(f"L_w = {Lw:.3e} bits = 2^{log2(Lw):.2f}  (B2: 3.285e14 = 2^48.22)")

# ---------------------------------------------------------------- B2 Sec.3.3
hdr("B2 Sec.3.3 items 5-7: D1, auxiliary prime b, number of primes")
cD, s, h = 8, 55, 40
log2_kh = 2 * (h + 1) + cD * s + 2
E1 = 10 ** 4
log2_D1 = log2(2 * s) + 2 * log2(E1) + log2_kh
print(f"log2 k_h = 2(h+1)+cD s+2 = {log2_kh}   (B2: 524)")
print(f"log2 D1  = log2(2s)+2log2 E1+log2 k_h = {log2_D1:.2f}  (B2: 557.36)")

log2_b = log2_D1 + log2(24) + 2
print(f"log2 b   = log2 D1 + log2 24 + 2 = {log2_b:.2f}  (B2: 563.94)")

npr = (Lw + 1) / log2_b
print(f"#primes  = (L_w+1)/log2 b = {npr:.3e} = 2^{log2(npr):.2f}  (B2: 5.83e11 = 2^39.08)")

hdr("B2 Sec.3.7: the 15 core rows (log2, bits)")
rows = {
    "frequency polynomial overhead": 87.9,
    "frequency D_*: generator period b-1, extra tables": 563.9,
    "interval expansion N_G": 117.2,
    "auxiliary prime count": 39.1,
    "nodes (at most D_*)": 557.4,
    "short-box paths N_p": 718.5,
    "Gaussian 2^{14r}, r=429": 6006.0,
    "polynomial arithmetic factor L_w^10": 482.2,
    "workspace scan": 6006.0,
    "Sec.23 numerical calls": 557.4,
    "additional balls/radii": 48.2,
    "Sec.15 markings": 557.4,
    "algebra rank 24^55": 252.2,
    "number of monomials <= D_*": 557.4,
    "chart tuples 4^220": 440.0,
}
total = sum(rows.values())
gauss = rows["Gaussian 2^{14r}, r=429"] + rows["workspace scan"]
rest13 = total - gauss
rest12 = rest13 - rows["short-box paths N_p"]
print(f"sum of 15 rows          = {total:.1f}   (B2: core total 16 991)")
print(f"sum of 13 non-Gaussian  = {rest13:.1f}")
print(f"sum of 12 (drop N_p)    = {rest12:.1f}   <- the '4,261' of the plan")
print(f"16 991 - 2*6006 - 718.5 = {16991 - 2*6006 - 718.5:.1f}")
print(f"check 24^55 = 2^{55*log2(24):.1f} (row 252.2); 4^220 = 2^{220*2:.0f} (row 440.0);"
      f" 2^(14*429) = 2^{14*429} (row 6006.0)")

hdr("B2 Sec.4: Gaussian share of the core total")
print(f"2*6006 / 16991 = {2*6006/16991:.3f}  (B2: 71%)")
print(f"log2 D_* >= 429 bits -> K = 429/16.0935 = {429/16.0935:.2f}  (B2: 26.7 sqrt n)")

# ---------------------------------------------------------------- Kiltz Sec.21
hdr("Kiltz Sec.21: the cheap CRT (compare with Lemma 2.1's)")
ell_bits = 256
log2_bound = 4 * log2(1 + 4 * 2 ** ell_bits) + 1  # twice ||F||_1
print(f"log2(2 (1+4l)^4) at l = 2^256 = {log2_bound:.1f} bits  (B2-style: 4 log2 l + 4)")
log2_r = log2(n)
print(f"log2 r ~ log2 n = {log2_r:.2f};  #primes ~ {log2_bound/log2_r:.0f}"
      f"  vs  Lemma 2.1's {npr:.2e}  (ratio {npr/(log2_bound/log2_r):.2e})")

# ---------------------------------------------------------------- skeleton size
hdr("skeleton: |V| and the direct-evaluation cost")
for l in (5, 13, 41):
    print(f"l={l:3d}: |V| = l^2 = {l*l}")
print("at l = 2^256: |V| = 2^512;  rho = 2^128;  ratio = 2^384")
print(f"delta = 4! * 4^4 = {math.factorial(4) * 4**4}  (Kiltz Sec.3.1 l.359: 6 144)")

hdr("precision p^{1+2e}: e = v_p(D_w) <= bit length of D_w")
print(f"e <= L_A = 2^{log2(log2_LA):.2f} bits -> precision p^(2^{log2(log2_LA):.2f})")
print(f"  (log2 of the precision exponent = {log2(log2_LA):.2f} bits)")
