"""H3 — exact exponent checks for the threshold formulas.

Exponents of L, l, C in B/A (the (9) ratio) and j/r, as rationals; numeric
spot-checks of the leading-order formulas against the exact parameter map.
"""
from fractions import Fraction as F
from mpmath import mp, mpf, log as mlog, exp as mexp, ceil as mceil

mp.dps = 50
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.append(s)


def add(*vs):
    r = [F(0), F(0), F(0)]
    for v in vs:
        r = [r[i] + v[i] for i in range(3)]
    return tuple(r)


def mul(v, c):
    return tuple(c * x for x in v)


def show(v):
    return 'L^(%s) l^(%s) C^(%s)' % v


say('== (A) exponents in the (9) ratio B/A and in j/r, with j=k/4 ==')
# k = L^(1-w) l^(w-1) C^-1 ; W = (L-log2)/k ; j = k/4 ; r = 1e5 L l^(1/2) W^(-3/2)
# B/A = 1e-8 j W^3/L^2 / (1500 r l) = L^(3/2) / (6e16 k^(7/2) l^(3/2))   (exact, up to (1-log2/L))
# k^(7/2) = L^(7(1-w)/2) l^(7(w-1)/2) C^(-7/2)
# => B/A = C^(7/2) L^(7w/2-2) l^(2-7w/2) / 6e16
# j/r = (k/4)/r = sqrt(C) (L/l)^(w/2) / (4e5)
for w in [F(4, 7), F(29, 50), F(3, 5), F(31, 50), F(13, 20), F(7, 10), F(3, 4), F(4, 5), F(7, 8)]:
    BA = (F(7, 2) * w - 2, F(2) - F(7, 2) * w, F(7, 2))
    jr = (w / 2, -w / 2, F(1, 2))
    # recompute from the k-form: B/A = L^(3/2) l^(-3/2) k^(-7/2) ; k = L^(1-w) l^(w-1) C^-1
    kexp = (1 - w, w - 1, F(-1))
    BA2 = add((F(3, 2), F(-3, 2), F(0)), mul(kexp, F(-7, 2)))
    assert BA == BA2, (w, BA, BA2)
    say('   w=%-5s  B/A = L^(%s) l^(%s) C^(%s) /6e16   j/r = L^(%s) l^(%s) C^(%s) /(4e5)'
        % (w, BA[0], BA[1], BA[2], jr[0], jr[1], jr[2]))
say('   (at w=4/7: B/A = C^(7/2)/6e16, independent of L; j/r = sqrt(C) (L/l)^(2/7)/4e5)')

say('')
say('== (B) the (L,k) window: at fixed (L,k), B/A and j/r are independent of w ==')
say('   B/A = L^(3/2)/(6e16 k^(7/2) l^(3/2));  j/r = sqrt(L)/(4e5 sqrt(l) sqrt(k))')
say('   (so (w,C) only reparametrise k via k = L^(1-w) l^(w-1)/C)')
for w in [F(4, 7), F(3, 5), F(3, 4), F(7, 8)]:
    for L in [mpf(10) ** 30, mpf(10) ** 60]:
        l = mlog(L)
        C = mpf(10) ** 6
        k = L ** (1 - mpf(w.numerator) / w.denominator) * l ** (mpf(w.numerator) / w.denominator - 1) / C
        BA_k = L ** mpf('1.5') / (6 * mpf(10) ** 16 * k ** mpf('3.5') * l ** mpf('1.5'))
        BA_w = C ** mpf('3.5') * L ** (mpf(7) / 2 * mpf(w.numerator) / w.denominator - 2) * l ** (2 - mpf(7) / 2 * mpf(w.numerator) / w.denominator) / (6 * mpf(10) ** 16)
        jr_k = mp.sqrt(L) / (4 * mpf(10) ** 5 * mp.sqrt(l) * mp.sqrt(k))
        jr_w = mp.sqrt(C) * (L / l) ** (mpf(w.numerator) / w.denominator / 2) / (4 * mpf(10) ** 5)
        say('   w=%-4s L=1e%-3d  B/A: k-form %.6e  w-form %.6e  ratio %.6f ;  j/r ratio %.6f'
            % (w, int(mp.log10(L)), float(BA_k), float(BA_w), float(BA_k / BA_w), float(jr_k / jr_w)))

say('')
say('== (C) the crossing that defines the threshold ==')
say('   k>=k0  <=>  C <= L^(3/7) l^(-3/7) / k0')
say('   B/A>=1 <=>  k <= L^(3/7) l^(-3/7) / (6e16)^(2/7)')
say('   non-empty iff k0 <= L^(3/7)l^(-3/7)/(6e16)^(2/7)  <=>  L^(3/2) >= 6e16 k0^(7/2)')
say('   <=>  L >= (6e16)^(2/3) k0^(7/3)  (times l)')
say('   (C_* = (6e16)^(2/7) = %.6g ; asymptotic optimal C at omega=4/7)' % float((6 * mpf(10) ** 16) ** (mpf(2) / 7)))
for k0 in [1000, 129, 100, 50, 40]:
    Lstar = (6 * mpf(10) ** 16) ** (mpf(2) / 3) * mpf(k0) ** (mpf(7) / 3)
    say('   k0=%-5d  L*=%.4e  log10 L* = %.3f   (without the l factor)' % (k0, float(Lstar), float(mp.log10(Lstar))))
say('   with L = L0 * l (fixed point):')
for k0 in [1000, 100, 50]:
    L0 = (6 * mpf(10) ** 16) ** (mpf(2) / 3) * mpf(k0) ** (mpf(7) / 3)
    L = L0 * 45
    for _ in range(80):
        L = L0 * mlog(L)
    say('   k0=%-5d  log10 L* = %.3f' % (k0, float(mp.log10(L))))

say('')
say('== (D) j/r at the window threshold: j/r = k0^(2/3) (6e16)^(1/3) / (4e5) ==')
for k0 in [1000, 129, 100, 69, 50, 40]:
    v = mpf(k0) ** (mpf(2) / 3) * (6 * mpf(10) ** 16) ** (mpf(1) / 3) / (4 * mpf(10) ** 5)
    say('   k0=%-5d  j/r = %.1f   (need >= 15)' % (k0, float(v)))

say('')
say('== (E) where the constants sit ==')
for name, v in [('10^-8 (3)', mpf(10) ** -8), ('1500 (9)', 1500), ('1e5 (r)', mpf(10) ** 5), ('4 (j=k/4)', 4)]:
    say('   %-12s  contributes (2/3)log10 = %.3f' % (name, float(2 / 3 * mp.log10(v))))
say('   product 6e16 -> (2/3)log10(6e16) = %.3f' % float(2 / 3 * mp.log10(6 * mpf(10) ** 16)))

say('')
say('== (F) the k-admissibility condition a-ceil(0.71k) >= 0.03k (a = k - floor(k/4)) ==')
from mpmath import ceil as mceil
bad = []
for k in range(20, 5001):
    a = k - k // 4
    if a - int(mceil(mpf('0.71') * k)) < mpf('0.03') * k:
        bad.append(k)
say('   bad k in [20,5000]: %s' % bad)
say('   holds for every k >= 50 except %s' % [k for k in bad if k >= 50])
say('   smallest k with C4 (j >= 17, i.e. floor(k/4) >= 17): 68 ; k=68 fails the a0 step, k=69 passes:')
for k in [68, 69]:
    a = k - k // 4
    say('      k=%d: a=%d a0=%d a-a0=%d 0.03k=%.2f  ok=%s'
        % (k, a, int(mceil(mpf('0.71') * k)), a - int(mceil(mpf('0.71') * k)),
           float(mpf('0.03') * k), bool(a - int(mceil(mpf('0.71') * k)) >= mpf('0.03') * k)))

open(__file__.replace('.py', '.out'), 'w').write('\n'.join(OUT) + '\n')
