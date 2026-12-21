"""H3 — threshold analysis of the four-sevenths candidate theorem.

Every quantity is computed from the definitions of four-sevenths.md:

    l = log L,  W0 = C L^omega l^(1-omega),  k = floor((L-log2)/W0),
    W = (L-log2)/k,  Y = e^W,
    j = floor(k/4) (omega=4/7) or floor(k/l^3) (omega>4/7),
    r = ceil(1e5 L sqrt(l) / W^(3/2)).

The proof's conditions (report.md section 2) are evaluated exactly
(mpmath, 60 dps); the threshold L_min(omega,C) is the smallest L such that
every condition holds for all larger L (verified by a scan).
"""
from fractions import Fraction as F
from mpmath import mp, mpf, log as mlog, ceil as mceil, floor as mfloor, nstr

mp.dps = 60
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.append(s)


def is47(om):
    return isinstance(om, F) and om == F(4, 7)


def omf(om):
    return mpf(om.numerator) / om.denominator if isinstance(om, F) else mpf(om)


def params(L, om, C, jmode='note'):
    """Exact parameter map of four-sevenths.md."""
    l = mlog(L)
    o = omf(om)
    W0 = mpf(C) * L ** o * l ** (1 - o)
    k = int(mfloor((L - mlog(2)) / W0))
    if k < 1:
        return dict(l=l, W0=W0, k=k, W=mpf(0), j=0, a=0, r=0, rcont=mpf(0))
    W = (L - mlog(2)) / k
    if jmode == 'note':
        j = k // 4 if is47(om) else int(mfloor(k / l ** 3))
    else:                       # jmode == 'k4': j=k/4 for every omega
        j = k // 4
    a = k - j
    rcont = mpf(10) ** 5 * L * mp.sqrt(l) / W ** mpf('1.5')
    if rcont < mpf(10) ** 18:
        r = max(1, int(mceil(rcont)))
    else:
        r = rcont
    return dict(l=l, W0=W0, k=k, W=W, j=j, a=a, r=r, rcont=rcont)


def conds(L, om, C, k0=1000, j0=10, jmode='note', a0mode='written'):
    """The proof's conditions at (L, omega, C).  Returns (dict, params, B, A)."""
    p = params(L, om, C, jmode)
    k, W, j, r, l = p['k'], p['W'], p['j'], p['r'], p['l']
    if k < 1:
        return None
    B = mpf('1e-8') * j * W ** 3 / L ** 2          # exponent in (9), first term
    A = 1500 * r * l                               # exponent in (9), prefactor
    if a0mode == 'written':                        # note section 4
        a0 = int(mceil(mpf('0.71') * k))
        save = mpf('0.03') * k
    else:                                          # tweak: a0=0.72k, saving 0.01k
        a0 = int(mceil(mpf('0.72') * k))
        save = mpf('0.01') * k
    c = {
        'k>=k0':        k >= k0,
        'j>=j0':        j >= j0,
        '(9a) B>=A+100l': B >= A + 100 * l + mlog(2),
        '(9b) j>=15r+1':  100 * j * l >= 1500 * r * l + 100 * l + mlog(2),
        'ford2 lam=1':  W / mpf('133.66') - mpf('1e-8') * W ** 3 / L ** 2 >= mlog(mpf('9.463')),
        'a0 step':      (p['a'] - a0) >= save,
        'W>=100l':      W >= 100 * l,
        'rW<=L/10':     r * W <= L / 10,
    }
    return c, p, B, A


def allok(L, om, C, k0=1000, j0=10, jmode='note', a0mode='written'):
    c = conds(L, om, C, k0, j0, jmode, a0mode)
    return c is not None and all(c[0].values())


def Lmin_bisect(om, C, k0=1000, j0=10, jmode='note', a0mode='written',
                xlo=1.0, xhi=320.0, iters=55):
    """Smallest log10 L with all conditions; None if never up to 10^xhi."""
    if not allok(mpf(10) ** mpf(xhi), om, C, k0, j0, jmode, a0mode):
        return None
    lo, hi = mpf(xlo), mpf(xhi)
    for _ in range(iters):
        mid = (lo + hi) / 2
        if allok(mpf(10) ** mid, om, C, k0, j0, jmode, a0mode):
            hi = mid
        else:
            lo = mid
    return hi


def binding(om, C, k0=1000, j0=10, jmode='note', a0mode='written'):
    """Which conditions are violated just below the threshold."""
    x = Lmin_bisect(om, C, k0, j0, jmode, a0mode)
    if x is None:
        return None, None
    c = conds(mpf(10) ** (x - mpf('0.02')), om, C, k0, j0, jmode, a0mode)[0]
    return x, [k for k, v in c.items() if not v]


def best_C(om, k0=1000, jmode='note', a0mode='written', lo=-2.0, hi=12.0, step=0.05):
    """Coarse scan + local fine scan of log10 C; returns (x, log10 C, binding)."""
    cand = []
    n = int((hi - lo) / step) + 1
    for i in range(n):
        lc = mpf(lo) + mpf(step) * i
        x = Lmin_bisect(om, mpf(10) ** lc, k0, 10, jmode, a0mode, iters=45)
        if x is not None:
            cand.append((x, lc))
    cand.sort()
    best = None
    for x0, lc0 in cand[:4]:
        for i in range(-20, 21):
            lc = lc0 + mpf('0.005') * i
            x = Lmin_bisect(om, mpf(10) ** lc, k0, 10, jmode, a0mode, iters=55)
            if x is not None and (best is None or x < best[0]):
                best = (x, lc)
    if best is None:
        return None
    x, lc = best
    _, bd = binding(om, mpf(10) ** lc, k0, 10, jmode, a0mode)
    return x, lc, bd


# ----------------------------------------------------------------------------
def check_monotone():
    say('== (0) monotonicity of the condition set in L (scan, step 0.05 in log10) ==')
    bad = 0
    for om, C in [(F(4, 7), 6.8e4), (F(4, 7), 1e8), (F(3, 5), 1e6), (F(3, 4), 200), (F(7, 8), 1)]:
        prev = False
        for i in range(0, 4000):
            x = mpf(3) + mpf(i) * mpf('0.05')
            ok = allok(mpf(10) ** x, om, C)
            if prev and not ok:
                bad += 1
                say('   non-monotone at omega=%s C=%s L=1e%s' % (om, C, nstr(x, 5)))
            prev = ok
    say('   non-monotone points:', bad)


def g1_validation():
    say('')
    say('== (1) reproduction of G1 check_constants.out section (2) ==')
    say('   criterion: k>=1000 AND j>=10 AND B/A>=10  (G1 conjunction)')
    for om, C in [(F(4, 7), 1e8), (F(3, 5), 1), (F(7, 10), 1), (F(3, 4), 1), (F(7, 8), 1)]:
        def ok(L):
            c = conds(L, om, C)
            if c is None:
                return False
            k, W, j, r, l = c[1]['k'], c[1]['W'], c[1]['j'], c[1]['r'], c[1]['l']
            B = mpf('1e-8') * j * W ** 3 / L ** 2
            A = 1500 * r * l
            return k >= 1000 and j >= 10 and B >= 10 * A
        if not ok(mpf(10) ** 3000):
            say('   omega=%-5s C=%-10s : never up to 1e3000' % (om, C))
            continue
        lo, hi = mpf(2), mpf(3000)
        for _ in range(60):
            mid = (lo + hi) / 2
            if ok(mpf(10) ** mid):
                hi = mid
            else:
                lo = mid
        say('   omega=%-5s C=%-10s : L >= 1e%s' % (om, C, nstr(hi, 5)))


def thresholds_aswritten():
    say('')
    say('== (2) threshold with the exact (9) conditions, k0=1000, j0=10 ==')
    say('   omega  C            log10 L_min   binding at L_min')
    for om, C in [(F(4, 7), 1e8), (F(4, 7), 1.2e5), (F(4, 7), 1e5), (F(4, 7), 7e4),
                  (F(4, 7), 6.3e4), (F(3, 5), 1), (F(3, 5), 1e6), (F(7, 10), 1),
                  (F(3, 4), 1), (F(7, 8), 1)]:
        x, b = binding(om, C)
        say('   %-6s %-12s %s   %s' % (om, C, 'never' if x is None else '%.3f' % float(x), b))


def optimize():
    say('')
    say('== (3) optimisation over C at fixed omega (exact conditions, k0=1000, j=k/4 at 4/7, j=k/l^3 else) ==')
    say('   omega  best log10 C   log10 L_min   binding')
    best = {}
    for om in [F(4, 7), F(29, 50), F(3, 5), F(31, 50), F(13, 20), F(7, 10), F(3, 4), F(4, 5), F(7, 8)]:
        x, lc, bd = best_C(om)
        best[om] = (lc, x)
        say('   %-6s %.3f          %.3f         %s' % (om, float(lc), float(x), bd))
    return best


def optimize_k0():
    say('')
    say('== (4) the effect of k0 at omega=4/7 (C optimised for each k0) ==')
    for k0, a0m in [(1000, 'written'), (200, 'written'), (129, 'written'), (100, 'written'),
                    (69, 'written'), (68, 'written'), (64, 'written'), (50, 'tweak')]:
        x, lc, bd = best_C(F(4, 7), k0=k0, a0mode=a0m)
        l = 2.302585 * float(x)
        Lw = (k0 * (mpf(6) * mpf(10) ** 16) ** (mpf(2) / 7)) ** (mpf(7) / 3) * l
        say('   k0=%-5d (%-7s) log10 C=%.3f  log10 L_min=%.3f  window formula=%.3f  binding %s'
            % (k0, a0m, float(lc), float(x), float(mlog(Lw) / mlog(10)), bd))


def window_check():
    say('')
    say('== (5) the (L,k) window at omega=4/7: k0 <= k <= L^(3/7)/((6e16)^(2/7) l^(3/7)) ==')
    say('   L=10^x, k0=1000: upper bound from (9a) B/A>=1')
    for x in [18.0, 19.0, 19.5, 19.93, 20.0, 21.0, 22.0, 25.0, 27.5]:
        L = mpf(10) ** mpf(x)
        l = mlog(L)
        kup = L ** (mpf(3) / 7) / ((mpf(6) * mpf(10) ** 16) ** (mpf(2) / 7) * l ** (mpf(3) / 7))
        say('   x=%-6s  k_upper=%.4e   window open: %s' % (x, float(kup), bool(kup >= 1000)))
    say('   window opens at L = (k0 (6e16)^(2/7))^(7/3) l :')
    for k0 in [1000, 100, 50]:
        L0 = (k0 * (mpf(6) * mpf(10) ** 16) ** (mpf(2) / 7)) ** (mpf(7) / 3)
        L = L0 * 45
        for _ in range(80):
            L = L0 * mlog(L)
        say('   k0=%-5d  L*=%.4e   log10 L*=%.3f' % (k0, float(L), float(mlog(L) / mlog(10))))


def jmode_k4():
    say('')
    say('== (6) variant j=k/4 at every omega (R=O(k l^2) instead of (1+o(1))kl) ==')
    say('   the conditions are a function of (L,k) only; omega,C only reparametrise k')
    say('   omega  best log10 C   log10 L_min   binding')
    for om in [F(4, 7), F(29, 50), F(3, 5), F(31, 50), F(13, 20), F(7, 10), F(3, 4), F(7, 8), F(9, 10)]:
        x, lc, bd = best_C(om, jmode='k4')
        say('   %-6s %.3f          %.3f         %s' % (om, float(lc), float(x), bd))


def budget():
    say('')
    say('== (7) constant budget at the optimum (omega=4/7, k0=1000) ==')
    x = 19.84
    l = 2.302585 * x
    terms = [
        ('(2/3) log10(4)          [j=k/4]', 2 / 3 * mp.log10(4)),
        ('(2/3) log10(1500)       [e^{1500 r l}]', 2 / 3 * mp.log10(1500)),
        ('(2/3) log10(1e5)        [r = 1e5 L sqrt(l)/W^(3/2)]', 2 / 3 * 5),
        ('(2/3) log10(1e8)        [10^-8 in (3)]', 2 / 3 * 8),
        ('(7/3) log10(1000)       [k >= 1000]', 7 / 3 * 3),
        ('log10(l)                [the l factor]', mp.log10(l)),
    ]
    tot = 0
    for name, v in terms:
        tot += v
        say('   %-55s %.2f' % (name, float(v)))
    say('   %-55s %.2f   (numerical optimum 19.93)' % ('total', float(tot)))
    say('')
    say('   k0=100 (the proof\'s own requirement): total = %.2f' % float(tot - 7 / 3 * 3 + 7 / 3 * 2))
    say('')
    say('   shaved constants: 1e-8 -> 2.04e-5 (the (5) chain gives 2.04e-5), 1e5 -> 1e3 (r):')
    const = 4 * 1500 * 1e3 / 2.04e-5
    say('   new constant = %.3e  (was 6.0e16), (2/3)log10 = %.2f'
        % (const, float(2 / 3 * mp.log10(const))))
    for k0 in [1000, 100, 50]:
        v = 2 / 3 * mp.log10(const) + 7 / 3 * mp.log10(k0) + mp.log10(l)
        say('   k0=%-5d  log10 L_min (shaved) = %.2f' % (k0, float(v)))


def crypto():
    say('')
    say('== (8) distance to cryptographic sizes ==')
    say('   bits   L=log q   log10 L   gap in log10 L to 10^17.35 (best as-written)  to 10^13.97 (all shaved)')
    for bits in [80, 128, 192, 256, 384, 512]:
        L = bits * mp.log(2)
        log10L = float(mlog(L) / mlog(10))
        say('   %-6d %-9.2f %.3f     %.2f                                        %.2f'
            % (bits, float(L), log10L, 17.35 - log10L, 13.97 - log10L))
    say('')
    say('   thresholds in bits of q (log2 q = L/ln2):')
    for name, x in [('G1 as stated (k0=1000,C=1e8)', 27.47), ('C=1e8, k0=100', 25.10),
                    ('sharp C, k0=1000 (eventual)', 19.94), ('sharp C, k0=100', 17.68),
                    ('sharp C, k0=69 (floor: (9b)+a0)', 17.35),
                    ('all constants shaved, k0=100', 13.97)]:
        say('   %-38s L=1e%-6s  log2 q = 10^%.2f bits' % (name, x, x - float(mp.log10(mp.log(2)))))
    say('   256-bit group: L = %.2f, log10 L = %.3f' % (float(256 * mp.log(2)), float(mp.log10(256 * mp.log(2)))))


def ladder():
    say('')
    say('== (9) reduction ladder and what would be needed for L = 177 ==')
    rows = [
        ('G1 as stated: k>=1000, C=1e8', 27.47),
        ('same C=1e8, k>=100 (a0 step only)', 25.10),
        ('C=C_*=6.8e4 (sharp), k>=1000', 19.94),
        ('sharp C, k>=100', 17.68),
        ('sharp C, k>=69 (floor: (9b) j>=17, a0 step)', 17.35),
        ('all constants shaved (1e-8->2e-5, 1e5->1e3), k>=100', 13.97),
    ]
    for name, x in rows:
        say('   %-52s log10 L = %.2f' % (name, x))
    L = 256 * mp.log(2)
    say('   L(256-bit) = %.2f ; (6e16) k0^(7/2) <= L^(3/2) = %.4g' % (float(L), float(L ** mpf('1.5'))))
    say('   => k0^(7/2) <= %.3e : impossible for any integer k0 >= 1' % float(L ** mpf('1.5') / (6 * mpf(10) ** 16)))
    say('   => the (9) constant would have to be <= L^(3/2)/k0^(7/2) = %.3e for k0=100 (now 6e16)' % float(L ** mpf('1.5') / mpf(100) ** mpf('3.5')))
    say('   (i.e. a factor %.1e smaller)' % float(6 * mpf(10) ** 16 / (L ** mpf('1.5') / mpf(100) ** mpf('3.5'))))


if __name__ == '__main__':
    check_monotone()
    g1_validation()
    thresholds_aswritten()
    optimize()
    optimize_k0()
    window_check()
    jmode_k4()
    budget()
    crypto()
    ladder()
    open(__file__.replace('.py', '.out'), 'w').write('\n'.join(OUT) + '\n')
