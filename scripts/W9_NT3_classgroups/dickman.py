#!/usr/bin/env python3
"""Dickman rho(u):  u*rho'(u) = -rho(u-1), rho = 1 on [0,1].

Method of steps with Chebyshev series on each unit interval (mpmath, 100 digits).
On [n, n+1]:
    rho(u) = rho(n) - int_n^u rho(t-1)/t dt.
The Chebyshev coefficients of h(t) = rho(t-1)/t on [n,n+1] are computed from
the Chebyshev approximation formula (c_j = (2/N) sum_k f(cos(pi(k-1/2)/N))
cos(pi j (k-1/2)/N), c_0 halved); the integral is then exact termwise
(int T_k = (T_{k+1}/(k+1) - T_{k-1}/(k-1))/2 for k>=2, T_2/4 for k=1, T_1 for
k=0).  Chebyshev interpolation converges geometrically, so the relative error
per interval stays far below the amplification factor prod_{k<=n} k log k
(~1e24 at n=20) of the forward recursion.

Check values (NumberDB T433 / Wikipedia): rho(2)=0.3068528194,
rho(3)=0.0486083883, rho(4)=0.0049109256, rho(5)=3.5472470e-4,
rho(6)=1.9649696e-5, rho(8)=3.2320693e-8, rho(10)=2.7701718e-11,
rho(2.5)=0.1303195618, rho(3.5)=0.01622959324, rho(20)=2.4618e-29.
"""
import mpmath as mp

mp.mp.dps = 100
_M = 36          # Chebyshev terms per unit interval
_UMAX = 30


def chebval(x, c):
    """Clenshaw evaluation of sum c_k T_k(x)."""
    b1 = mp.mpf(0)
    b2 = mp.mpf(0)
    for ck in reversed(c[1:]):
        b0 = ck + 2 * x * b1 - b2
        b2 = b1
        b1 = b0
    return c[0] + x * b1 - b2


def cheb_coeffs(f, a, b, N):
    """c_0..c_{N-1} with f(x) ~ sum c_k T_k(2(x-a)/(b-a)-1)."""
    c = []
    for j in range(N):
        s = mp.mpf(0)
        for k in range(1, N + 1):
            th = mp.pi * (k - mp.mpf(1) / 2) / N
            x = mp.cos(th) * (b - a) / 2 + (a + b) / 2
            s += f(x) * mp.cos(j * th)
        c.append(2 * s / N)
    c[0] /= 2
    return c


def _integrate_cheb(h):
    """Coefficients a with A(s) = sum a_k T_k(s), A(-1) = 0, A' = sum h_k T_k."""
    M = len(h)
    a = [mp.mpf(0)] * (M + 1)
    a[1] += h[0]                       # int T_0 = T_1
    if M > 1:
        a[2] += h[1] / 4               # int T_1 = T_2/4
    for k in range(2, M):
        a[k + 1] += h[k] / (2 * (k + 1))
        a[k - 1] -= h[k] / (2 * (k - 1))
    A_minus1 = sum(a[k] * (mp.mpf(-1) ** k) for k in range(M + 1))
    a[0] -= A_minus1
    return a


def _build(umax=_UMAX, M=_M):
    coeffs = [None] * (umax + 1)      # coeffs[n] on [n, n+1]
    coeffs[0] = [mp.mpf(1)]           # rho = 1 on [0,1]
    vals = {0: mp.mpf(1), 1: mp.mpf(1)}
    for n in range(1, umax):
        prev = coeffs[n - 1]

        def prev_eval(x):
            return chebval(2 * (x - (n - 1)) - 1, prev)

        def h(t):
            return prev_eval(t - 1) / t

        hc = cheb_coeffs(h, n, n + 1, M)         # h(s) = sum hc_k T_k(s)
        a = _integrate_cheb(hc)                  # int h ds = A(s), A(-1)=0
        c = [mp.mpf(-0.5) * a[k] for k in range(M + 1)]
        c[0] += vals[n]
        coeffs[n] = c
        vals[n + 1] = sum(c)                     # s = 1: T_k(1) = 1
    return coeffs, vals


_coeffs, _values = _build()


def rho(u):
    u = mp.mpf(u)
    if u <= 1:
        return 1.0
    n = int(mp.floor(u))
    if n >= _UMAX:
        n = _UMAX - 1
    s = 2 * (u - n) - 1
    return float(chebval(s, _coeffs[n]))


if __name__ == "__main__":
    print("Dickman rho (Chebyshev method of steps, 100 dps):")
    for u in (2.0, 2.6385, 3.0, 3.9216, 4.0, 5.0, 6.0, 6.25, 7.0, 8.0,
              10.0, 12.0, 15.0, 20.0, 26.5):
        r = rho(u)
        print(f"  rho({u:7.4f}) = {r:.6e}")
