#!/usr/bin/env python3
"""IX-1 exp4: the curve-membership sequence and its additive Fourier cost.

For E: y^2 = x^3 + A x + B over F_p and a box [0,Bx]:
  h(x) = 1_{0<=x<=Bx} * chi(f(x)),   chi = Legendre symbol (chi(0)=0).
Measure the additive DFT over F_p:
  * flatness / participation ratio (effective number of frequencies);
  * fraction of frequencies carrying energy (K for 75%/90% energy);
  * Weil bound on the complete sequence chi(f(x)): max_k |sum_x chi(f(x)) e_p(kx)|
    <= 2 sqrt(p), typical size ~ sqrt(p);
  * the uncertainty-principle lower bound: any exact additive-character
    representation of h needs >= p/(Bx+1) frequencies (|supp h| * |supp h_hat| >= p).
"""
import numpy as np

import common as C


def qr_table(p):
    qr = np.zeros(p, dtype=bool)
    for y in range(1, (p - 1) // 2 + 1):
        qr[(y * y) % p] = True
    return qr


def chi_sequence(p, A, B):
    qr = qr_table(p)
    xs = np.arange(p)
    fv = (xs * xs % p * xs + A * xs + B) % p
    chi = np.where(qr[fv], 1.0, 0.0) - np.where((fv != 0) & (~qr[fv]), 1.0, 0.0)
    return chi


print("== complete character sequence chi(f(x)) over F_p: Weil bound ==")
for p, A, B in [(1009, 3, 5), (10007, 3, 5), (65521, 3, 5)]:
    chi = chi_sequence(p, A, B)
    H = np.fft.fft(chi)
    mag = np.abs(H)
    # k=0 is sum chi(f(x)); exclude k=0 for Weil
    nz = np.delete(mag, 0)
    print(f"p={p:6d}: max|H|={nz.max():.2f}  2sqrt(p)={2*np.sqrt(p):.2f}  "
          f"mean|H|={nz.mean():.2f} sqrt(p)={np.sqrt(p):.2f}  "
          f"max/2sqrt(p)={nz.max()/(2*np.sqrt(p)):.3f}  "
          f"frac(|H|>0.5*sqrt(p))={np.mean(nz>0.5*np.sqrt(p)):.3f}  "
          f"PR/p={np.sum(mag**2)**2/np.sum(mag**4)/p:.4f}")

print("\n== box-restricted h(x)=1_{x<=Bx} chi(f(x)): DFT flatness ==")
for p, Bx in [(1009, 10), (10007, 21), (65521, 40), (65521, 128)]:
    A, B = 3, 5
    chi = chi_sequence(p, A, B)
    h = chi.copy()
    h[Bx + 1:] = 0.0
    H = np.fft.fft(h) / p
    mag = np.abs(H)
    energy = np.sum(mag ** 2)
    pr = energy ** 2 / np.sum(mag ** 4)
    order = np.argsort(-(mag ** 2))
    cum = np.cumsum(mag[order] ** 2)
    K75 = int(np.searchsorted(cum, 0.75 * energy)) + 1
    K90 = int(np.searchsorted(cum, 0.90 * energy)) + 1
    # l_inf truncation errors
    idx = np.arange(p)
    linf = {}
    for frac in [0.25, 0.5, 0.75, 0.9]:
        K = int(frac * p)
        Htr = np.zeros_like(H)
        Htr[order[:K]] = H[order[:K]]
        htr = np.fft.ifft(Htr) * p
        linf[frac] = float(np.max(np.abs(h - htr)))
    unc = p / (Bx + 1)
    print(f"p={p:6d} Bx={Bx:3d}: max|H|={mag.max():.4e} mean|H|={mag.mean():.4e} "
          f"max/mean={mag.max()/mag.mean():.2f} PR={pr:.1f} PR/p={pr/p:.4f}")
    print(f"        K75/p={K75/p:.3f} K90/p={K90/p:.3f} "
          f"l_inf err at K/p=.25,.5,.75,.9: {linf[0.25]:.3f},{linf[0.5]:.3f},"
          f"{linf[0.75]:.3f},{linf[0.9]:.3f}  "
          f"uncertainty lower bound p/(Bx+1)={unc:.1f} (vs p={p})")
