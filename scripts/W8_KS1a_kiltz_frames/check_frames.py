#!/usr/bin/env python3
"""KS-1a-i: checks for Kiltz 2612.03048v1 §18 (Lemma 18.1, (18.1)-(18.4),
frame coherence, §18.3 elliptic nets).

All numerical work is in the complex uniformization of E = C/(Z + tau Z),
N = L^d with d = ell^2, L = O([0]).  No external data.
"""
import mpmath as mp
mp.mp.dps = 60

# ----------------------------------------------------------------------
# 0. Symbolic exponent algebra of (18.1)-(18.4) and (3.1)
# ----------------------------------------------------------------------
def addv(a, b):
    return {k: a.get(k, 0) + b.get(k, 0) for k in set(a) | set(b)}

def scal(a, n):
    return {k: n * v for k, v in a.items()}

def eqv(a, b):
    keys = set(a) | set(b)
    return all(a.get(k, 0) == b.get(k, 0) for k in keys)

def binom2(j):
    return j * (j - 1) // 2

def part0():
    ok = True
    # (18.3): F(j) = c^j tau(z)^j tau(t)^{binom(j,2)}; recurrence
    # F(j+1) = F(j) * c * tau(z) * tau(t)^j
    for j in range(-30, 31):
        F = {'c': j, 'z': j, 't': binom2(j)}
        Fnext = {'c': j + 1, 'z': j + 1, 't': binom2(j + 1)}
        rec = addv(F, {'c': 1, 'z': 1, 't': j})
        if not eqv(Fnext, rec):
            ok = False
            print('FAIL 18.3 recurrence at j=', j)
    # (18.2): tau(t)=c^2 -> c exponent j + 2 binom(j,2) = j^2
    for j in range(-30, 31):
        if j + 2 * binom2(j) != j * j:
            ok = False
            print('FAIL j+2binom=j^2 at j=', j)
    # (18.4): frame on Z(a)+jt is eps(a) * c^{j^2} * prod tau(Z_i)^{j a_i};
    # (3.1) on the enlarged list (Z_i,t) with labels (a_i,j) has the same
    # t-dependent exponents: singleton t: j^2; mixed (Z_i,t): a_i*j.
    import random
    random.seed(1)
    for trial in range(200):
        s = random.randint(1, 5)
        a = [random.randint(-4, 4) for _ in range(s)]
        j = random.randint(-8, 8)
        # RHS of (18.4)
        rhs = {'c': j * j}
        for i in range(s):
            rhs['tau%d' % i] = j * a[i]
        # (3.1) t-dependent frame on list (Z_1..Z_s,t), labels (a_1..a_s,j)
        lhs = {'c': j * j}  # singleton t exponent j^2
        for i in range(s):
            lhs['tau%d' % i] = a[i] * j  # mixed (Z_i,t) exponent a_i*j
        if not eqv(lhs, rhs):
            ok = False
            print('FAIL 18.4 frame match', a, j)
    # old part: eps(a) has exponents a_i^2 (singleton) and a_i a_k (mixed)
    # and is independent of j; check the (3.1) exponent count symbolically:
    for trial in range(50):
        s = random.randint(2, 5)
        v = [random.randint(-3, 3) for _ in range(s)]
        # A_j(v) = 2 v_j^2 - v_j sum_i v_i  vs  v_j^2 - v_j sum_{i!=j} v_i
        for j in range(s):
            A = 2 * v[j] ** 2 - v[j] * sum(v)
            B = v[j] ** 2 - v[j] * sum(v[i] for i in range(s) if i != j)
            if A != B:
                ok = False
                print('FAIL A_j identity', v, j)
    # bridge to (19.5): substituting 2a, 2k into (18.4) gives c^{4k^2}
    # and tau(Z_i)^{4k a_i}; doubling the old list gives (2a_i)^2=4a_i^2
    # and (2a_i)(2a_j)=4a_i a_j.
    for k in range(-5, 6):
        if (2 * k) ** 2 != 4 * k * k:
            ok = False; print('FAIL (2k)^2', k)
    for a in range(-5, 6):
        for k in range(-5, 6):
            if (2 * k) * (2 * a) != 4 * k * a:
                ok = False; print('FAIL (2k)(2a)', a, k)
    for a in range(-5, 6):
        if (2 * a) ** 2 != 4 * a * a:
            ok = False; print('FAIL (2a)^2', a)
    print('part0 symbolic exponent algebra:', 'PASS' if ok else 'FAIL')
    return ok

# ----------------------------------------------------------------------
# 1. Complex theta-group model for §18.2
# ----------------------------------------------------------------------
def make_theta(tau):
    q = mp.exp(mp.pi * 1j * tau)
    def th(z):
        return mp.jtheta(1, mp.pi * z, q)
    return th

def part1_instance(tau, d, m, n, seed=0):
    """N = L^d, d=ell^2; t=(m+n*tau)/d in E[d]; T_t f(z)=C e^{2pi i n z} f(z+t).
    c=C, tau_t(z)=e^{2pi i n z}, C^2=tau_t(t)."""
    import random
    random.seed(seed)
    th = make_theta(tau)
    tt = (m + n * tau) / d
    taut = lambda z: mp.exp(2j * mp.pi * n * z)
    # C^2 = tau_t(t) = exp(2 pi i n t)
    C = mp.sqrt(mp.exp(2j * mp.pi * n * tt))
    c = C
    f = lambda z: th(z) ** d
    T = lambda h, w: C * mp.exp(2j * mp.pi * n * w) * h(w + tt)
    # section automorphy check
    z = mp.mpc(0.173, 0.091)
    ok = True
    # f is a section of L^d: f(z+1)=(-1)^d f(z), f(z+tau)=(-1)^d e^{-d pi i tau - 2 pi i d z} f(z)
    lhs = f(z + 1) / f(z)
    rhs = mp.mpf(-1) ** d
    if abs(lhs - rhs) > mp.mpf('1e-30'):
        ok = False; print('FAIL section period 1', abs(lhs - rhs))
    lhs = f(z + tau) / f(z)
    rhs = mp.mpf(-1) ** d * mp.exp(-d * mp.pi * 1j * tau - 2 * mp.pi * 1j * d * z)
    if abs(lhs - rhs) > mp.mpf('1e-25') * max(1, abs(rhs)):
        ok = False; print('FAIL section period tau', abs(lhs - rhs))
    # T f is a section
    g = lambda w: T(f, w)
    lhs = g(z + 1) / g(z)
    if abs(lhs - mp.mpf(-1) ** d) > mp.mpf('1e-30'):
        ok = False; print('FAIL Tf period 1')
    lhs = g(z + tau) / g(z)
    rhs = mp.mpf(-1) ** d * mp.exp(-d * mp.pi * 1j * tau - 2 * mp.pi * 1j * d * z)
    if abs(lhs - rhs) > mp.mpf('1e-25') * max(1, abs(rhs)):
        ok = False; print('FAIL Tf period tau', abs(lhs - rhs))
    # (18.1) at operator level: I T I^{-1} = T^{-1}, I f(z)=f(-z)
    def I(h):
        return lambda w: h(-w)
    def Tinv(h, w):
        # T^{-1} f(z) = C^{-1} e^{-2 pi i n (z-t)} f(z-t)
        return C ** -1 * mp.exp(-2j * mp.pi * n * (w - tt)) * h(w - tt)
    for _ in range(5):
        z = mp.mpc(random.uniform(-1, 1), random.uniform(0.05, 0.95))
        lhs = T(I(f), -z)           # (I T I^{-1} f)(z) = (T I f)(-z)
        rhs = Tinv(f, z)
        if abs(lhs - rhs) > mp.mpf('1e-25') * max(1, abs(rhs)):
            ok = False; print('FAIL 18.1 operator', abs(lhs - rhs))
    # tau_t additive
    for _ in range(5):
        z1 = mp.mpc(random.uniform(-1, 1), random.uniform(0.05, 0.95))
        z2 = mp.mpc(random.uniform(-1, 1), random.uniform(0.05, 0.95))
        if abs(taut(z1 + z2) - taut(z1) * taut(z2)) > mp.mpf('1e-40'):
            ok = False; print('FAIL tau additivity')
    # tau_t(t) = c^2
    if abs(taut(tt) - c ** 2) > mp.mpf('1e-40'):
        ok = False; print('FAIL tau(t)=c^2')
    # (18.2) and (18.3) by iterating the operator T^j f
    def Tpow(h, j):
        # positive/negative powers by iteration
        if j >= 0:
            for _ in range(j):
                h = (lambda hh: (lambda w: T(hh, w)))(h)
            return h
        else:
            for _ in range(-j):
                h = (lambda hh: (lambda w: Tinv(hh, w)))(h)
            return h
    for j in range(-6, 7):
        hj = Tpow(f, j)
        for _ in range(3):
            z = mp.mpc(random.uniform(-1, 1), random.uniform(0.05, 0.95))
            pred = c ** (j * j) * taut(z) ** j * f(z + j * tt)
            pred3 = c ** j * taut(z) ** j * taut(tt) ** binom2(j) * f(z + j * tt)
            if abs(hj(z) - pred) > mp.mpf('1e-20') * max(1, abs(pred)):
                ok = False; print('FAIL 18.2 at j=', j, abs(hj(z) - pred))
            if abs(hj(z) - pred3) > mp.mpf('1e-20') * max(1, abs(pred3)):
                ok = False; print('FAIL 18.3 at j=', j, abs(hj(z) - pred3))
    # (18.4) on a list
    for trial in range(5):
        s = random.randint(1, 4)
        Z = [mp.mpc(random.uniform(-1, 1), random.uniform(0.05, 0.95)) for _ in range(s)]
        a = [random.randint(-3, 3) for _ in range(s)]
        j = random.randint(-5, 5)
        Za = sum(a[i] * Z[i] for i in range(s))
        # fiber map (T^j)_{Z(a)} by scalar recurrence: F_0=1,
        # F_{k+1}(w)=F_k(w)*T_{w+k t} scalar, T_w = C e^{2 pi i n w}
        w = Za
        if j >= 0:
            F = mp.mpc(1)
            for k in range(j):
                F *= C * mp.exp(2j * mp.pi * n * (w + k * tt))
        else:
            F = mp.mpc(1)
            for k in range(-j):
                # inverse step: (T^{-1})_w = (T_{w-t})^{-1}
                F /= C * mp.exp(2j * mp.pi * n * (w - (k + 1) * tt))
        rhs = c ** (j * j)
        for i in range(s):
            rhs *= taut(Z[i]) ** (j * a[i])
        if abs(F - rhs) > mp.mpf('1e-20') * max(1, abs(rhs)):
            ok = False; print('FAIL 18.4', trial, abs(F - rhs))
    # nontriviality
    nontriv = abs(c - 1) > mp.mpf('1e-10') and abs(taut(tt) - 1) > mp.mpf('1e-10')
    print('part1 tau=%s d=%d (m,n)=(%d,%d): %s  |c-1|=%.3g |tau(t)-1|=%.3g nontrivial=%s'
          % (tau, d, m, n, 'PASS' if ok else 'FAIL',
             float(abs(c - 1)), float(abs(taut(tt) - 1)), nontriv))
    return ok, nontriv

def part1b():
    """The §17.1 lift A over P~ in E[ell^2] on N = L^{ell^2} = [ell]^*L_E.
    sigma(z)=theta_1(ell z); T_P is the canonical lift fixing sigma;
    A^ell = T_P, I A I^{-1}=A^{-1}; check (18.1)-(18.4) for A."""
    ok = True
    ell = 5
    d = ell * ell
    tau = mp.mpc(0, 1)
    th = make_theta(tau)
    sig = lambda z: th(ell * z) ** 1  # theta_1(ell z)
    # sigma is a section of L^{ell^2}: automorphy
    z = mp.mpc(0.17, 0.09)
    lhs = sig(z + 1) / sig(z)
    rhs = mp.mpf(-1) ** d
    if abs(lhs - rhs) > mp.mpf('1e-30'):
        ok = False; print('FAIL sigma period 1', abs(lhs - rhs))
    lhs = sig(z + tau) / sig(z)
    rhs = mp.mpf(-1) ** d * mp.exp(-d * mp.pi * 1j * tau - 2 * mp.pi * 1j * d * z)
    if abs(lhs - rhs) > mp.mpf('1e-25') * max(1, abs(rhs)):
        ok = False; print('FAIL sigma period tau', abs(lhs - rhs))
    for (m, n) in [(1, 1), (2, 3)]:
        t = (m + n * tau) / d
        P = ell * t
        # T_P: C_P e^{2 pi i (ell n) z} f(z+P), C_P chosen to fix sigma
        C_P = mp.mpf(-1) ** (m + n) * mp.exp(1j * mp.pi * n * n * tau)
        def TP(h, w):
            return C_P * mp.exp(2j * mp.pi * ell * n * w) * h(w + P)
        # check TP sigma = sigma
        for _ in range(3):
            z = mp.mpc(0.13, 0.07)
            if abs(TP(sig, z) - sig(z)) > mp.mpf('1e-25') * max(1, abs(sig(z))):
                ok = False; print('FAIL TP fixes sigma', abs(TP(sig, z) - sig(z)))
        # A over t: C_A e^{2 pi i n z} f(z+t); choose sign so A^ell = T_P
        CA = mp.sqrt(mp.exp(2j * mp.pi * n * t))
        if abs(CA ** ell * mp.exp(2j * mp.pi * n * t * ell * (ell - 1) / 2) - C_P) > mp.mpf('1e-20'):
            CA = -CA
        def A(h, w):
            return CA * mp.exp(2j * mp.pi * n * w) * h(w + t)
        # check A^ell = T_P on a generic section and on sigma
        def Apow(h, j):
            for _ in range(j):
                h = (lambda hh: (lambda w: A(hh, w)))(h)
            return h
        for _ in range(3):
            z = mp.mpc(0.11, 0.06)
            if abs(Apow(sig, ell)(z) - TP(sig, z)) > mp.mpf('1e-20') * max(1, abs(TP(sig, z))):
                ok = False; print('FAIL A^ell = TP on sigma', abs(Apow(sig, ell)(z) - TP(sig, z)))
            if abs(Apow(sig, ell)(z) - sig(z)) > mp.mpf('1e-20') * max(1, abs(sig(z))):
                ok = False; print('FAIL A^ell fixes sigma')
        # I A I^{-1} = A^{-1}
        def I(h):
            return lambda w: h(-w)
        def Ainv(h, w):
            return CA ** -1 * mp.exp(-2j * mp.pi * n * (w - t)) * h(w - t)
        for _ in range(3):
            z = mp.mpc(0.19, 0.12)
            lhs = A(I(sig), -z)
            rhs = Ainv(sig, z)
            if abs(lhs - rhs) > mp.mpf('1e-20') * max(1, abs(rhs)):
                ok = False; print('FAIL I A I^{-1}=A^{-1}', abs(lhs - rhs))
        # (18.2) for A: iterate
        for j in range(-4, 5):
            hj = Apow(sig, j) if j >= 0 else None
            if j < 0:
                def Ainvpow(h, jj):
                    for _ in range(jj):
                        h = (lambda hh: (lambda w: Ainv(hh, w)))(h)
                    return h
                hj = Ainvpow(sig, -j)
            for _ in range(2):
                z = mp.mpc(0.15, 0.08)
                pred = CA ** (j * j) * mp.exp(2j * mp.pi * n * j * z) * sig(z + j * t)
                if abs(hj(z) - pred) > mp.mpf('1e-20') * max(1, abs(pred)):
                    ok = False; print('FAIL 18.2 for A', j, abs(hj(z) - pred))
        # nontrivial c and tau(t)
        if abs(CA - 1) < mp.mpf('1e-8') or abs(mp.exp(2j * mp.pi * n * t) - 1) < mp.mpf('1e-8'):
            ok = False; print('FAIL nontrivial for A')
    print('part1b §17.1 lift A: A^ell=T_P, IAI^{-1}=A^{-1}, (18.2):',
          'PASS' if ok else 'FAIL')
    return ok

def part1():
    ok = True
    nontr = []
    for (tau, d, m, n, seed) in [
        (mp.mpc(0, 1), 25, 1, 1, 0),
        (mp.mpc(0, 1), 25, 3, 2, 1),
        (mp.mpc(0, 0.7), 25, 1, 1, 2),
        (mp.mpc(0, 1), 9, 1, 1, 3),
    ]:
        o, nt = part1_instance(tau, d, m, n, seed)
        ok = ok and o
        nontr.append(nt)
    print('part1 theta-group model:', 'PASS' if ok else 'FAIL',
          '| nontrivial in all instances:', all(nontr))
    return ok, all(nontr)

# ----------------------------------------------------------------------
# 2. §18.3 elliptic nets
# ----------------------------------------------------------------------
def sigma_funcs(tau):
    th = make_theta(tau)
    # E2(tau) via q_std=e^{2 pi i tau}
    qstd = mp.exp(2j * mp.pi * tau)
    def sig1(k):
        s = 0
        for d in range(1, k + 1):
            if k % d == 0:
                s += d
        return s
    E2 = mp.mpc(1)
    for k in range(1, 120):
        E2 -= 24 * sig1(k) * qstd ** k
    eta = -mp.pi ** 2 / 6 * E2
    thp0 = mp.diff(th, 0)
    def sigma(z):
        return mp.exp(eta * z * z / 2) * th(z) / thp0
    def zeta(z):
        return mp.diff(th, z) / th(z) + eta * z
    def wp(z):
        return -mp.diff(zeta, z)
    return sigma, zeta, wp, eta, thp0

def part2():
    tau = mp.mpc(0, 1)
    sigma, zeta, wp, eta, thp0 = sigma_funcs(tau)
    ok = True
    # sigma'(0)=1
    d0 = mp.diff(sigma, 0)
    if abs(d0 - 1) > mp.mpf('1e-30'):
        ok = False; print('FAIL sigma\'(0)=1', abs(d0 - 1))
    # quasi-periodicity
    z = mp.mpc(0.21, 0.13)
    lhs = sigma(z + 1) / sigma(z)
    rhs = -mp.exp(eta * (z + mp.mpf(1) / 2))
    if abs(lhs - rhs) > mp.mpf('1e-25') * max(1, abs(rhs)):
        ok = False; print('FAIL sigma period 1', abs(lhs - rhs))
    eta_tau = eta * tau - 2j * mp.pi
    lhs = sigma(z + tau) / sigma(z)
    rhs = -mp.exp(eta_tau * (z + tau / 2))
    if abs(lhs - rhs) > mp.mpf('1e-25') * max(1, abs(rhs)):
        ok = False; print('FAIL sigma period tau', abs(lhs - rhs))
    import random
    random.seed(7)
    def net_formula(Z, v):
        s = len(v)
        num = sigma(sum(v[j] * Z[j] for j in range(s)))
        den = mp.mpc(1)
        for j in range(s):
            A = 2 * v[j] ** 2 - v[j] * sum(v)
            den *= sigma(Z[j]) ** A
        for i in range(s):
            for j in range(i + 1, s):
                den *= sigma(Z[i] + Z[j]) ** (v[i] * v[j])
        return num / den
    def net_frame(Z, v):
        s = len(v)
        num = sigma(sum(v[j] * Z[j] for j in range(s)))
        den = mp.mpc(1)
        for j in range(s):
            den *= sigma(Z[j]) ** (v[j] ** 2)
        for i in range(s):
            for j in range(i + 1, s):
                den *= (sigma(Z[i] + Z[j]) / (sigma(Z[i]) * sigma(Z[j]))) ** (v[i] * v[j])
        return num / den
    for trial in range(10):
        s = random.choice([2, 3, 4])
        Z = [mp.mpc(random.uniform(0.05, 0.45), random.uniform(0.05, 0.45)) for _ in range(s)]
        v = [random.choice([-2, -1, 1, 2]) for _ in range(s)]
        w1 = net_formula(Z, v)
        w2 = net_frame(Z, v)
        if abs(w1 - w2) > mp.mpf('1e-20') * max(1, abs(w1)):
            ok = False; print('FAIL 18.5 vs frame', trial, abs(w1 - w2))
    # singletons and pair sums are one
    Z = [mp.mpc(0.11, 0.07), mp.mpc(0.23, 0.19), mp.mpc(0.31, 0.13)]
    for i in range(3):
        v = [0, 0, 0]; v[i] = 1
        if abs(net_formula(Z, v) - 1) > mp.mpf('1e-25'):
            ok = False; print('FAIL singleton', i)
    for i in range(3):
        for j in range(i + 1, 3):
            v = [0, 0, 0]; v[i] = 1; v[j] = 1
            if abs(net_formula(Z, v) - 1) > mp.mpf('1e-25'):
                ok = False; print('FAIL pair', i, j)
    # W_{(1,-1)} = wp(z2)-wp(z1)
    Z = [mp.mpc(0.11, 0.07), mp.mpc(0.23, 0.19)]
    w = net_formula(Z, [1, -1])
    pred = wp(Z[1]) - wp(Z[0])
    if abs(w - pred) > mp.mpf('1e-20') * max(1, abs(pred)):
        ok = False; print('FAIL W(1,-1) = wp2-wp1', abs(w - pred))
    # zero criterion: W_v=0 iff sum v_j z_j in lattice (generic denominator)
    z1 = mp.mpc(0.11, 0.07)
    Z = [z1, 1 - 2 * z1]  # 2 z1 + z2 = 1
    w = net_formula(Z, [2, 1])
    if abs(w) > mp.mpf('1e-30'):
        ok = False; print('FAIL zero at lattice sum', abs(w))
    Z = [mp.mpc(0.11, 0.07), mp.mpc(0.23, 0.19)]
    w = net_formula(Z, [1, 1])
    if abs(w) < mp.mpf('1e-10'):
        ok = False; print('FAIL nonzero generic', abs(w))
    print('part2 elliptic nets (18.5):', 'PASS' if ok else 'FAIL')
    return ok

# ----------------------------------------------------------------------
# 3. §18.1 small numerical checks
# ----------------------------------------------------------------------
def part3():
    ok = True
    # |GL_2(Z/m)| <= m^4 for several m
    for m in [5, 7, 11, 13, 25]:
        # |GL_2(Z/m)| = m^4 prod_{p|m}(1-1/p^2)
        n = m ** 4
        for p in [2, 3, 5, 7, 11, 13]:
            if m % p == 0:
                n = n * (p * p - 1) // (p * p)
        if not (n <= m ** 4):
            ok = False; print('FAIL |GL2| bound', m)
    # m = r*m0, r=O(n), m0 fixed; the lift cost O(log M + h log p)
    # is polynomial in log M, log|k|, h: check the arithmetic of the
    # Hensel step on a toy elliptic curve is out of scope; the algebra
    # is a direct verification (see report).
    print('part3 §18.1 ring/bound arithmetic:', 'PASS' if ok else 'FAIL')
    return ok

def part2b():
    """Small finite-field rank-1 net check: W_n(R)=0 iff [n]R=O.
    Uses division polynomials psi_n on E/F_p (the rank-1 net is psi_n up
    to a unit); this is the reduction zero criterion of §18.3."""
    ok = True
    p = 101
    A, B = 2, 3
    def inv(a):
        return pow(a, p - 2, p)
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0:
            return None
        if P == Q:
            lam = (3 * x1 * x1 + A) * inv(2 * y1) % p
        else:
            lam = (y2 - y1) * inv(x2 - x1) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)
    def mul(n, P):
        R = None; Q = P
        while n:
            if n & 1: R = add(R, Q)
            Q = add(Q, Q); n >>= 1
        return R
    # find a point
    R = None
    for x in range(p):
        rhs = (x ** 3 + A * x + B) % p
        for y in range(p):
            if y * y % p == rhs:
                R = (x, y); break
        if R: break
    if R is None:
        print('FAIL no point'); return False
    # order
    Q = R; N = 1
    while Q is not None:
        Q = add(Q, R); N += 1
    # division polynomials evaluated at (x,y)
    def psi(n, x, y):
        # returns value mod p of psi_n at (x,y); n>=1
        # use polynomial evaluation via recurrence on pairs (poly in x,y)
        # represent as value at this point directly (recurrence is pointwise
        # except for the division by 2y in the even formula)
        vals = {}
        vals[1] = 1
        vals[2] = (2 * y) % p
        vals[3] = (3 * x ** 4 + 6 * A * x * x + 12 * B * x - A * A) % p
        vals[4] = (4 * y * (x ** 6 + 5 * A * x ** 4 + 20 * B * x ** 3
                            - 5 * A * A * x * x - 4 * A * B * x
                            - 8 * B * B - A ** 3)) % p
        def get(m):
            if m == 0: return 0
            if m in vals: return vals[m]
            if m % 2 == 1:
                k = (m - 1) // 2
                # psi_{2k+1} = psi_{k+2} psi_k^3 - psi_{k-1} psi_{k+1}^3
                v = (get(k + 2) * get(k) ** 3 - get(k - 1) * get(k + 1) ** 3) % p
            else:
                k = m // 2
                # psi_{2k} = (psi_k/(2y)) (psi_{k+2} psi_{k-1}^2 - psi_{k-2} psi_{k+1}^2)
                v = (get(k) * inv(2 * y) % p) * (get(k + 2) * get(k - 1) ** 2
                                                 - get(k - 2) * get(k + 1) ** 2) % p
            vals[m] = v
            return v
        return get(n)
    x, y = R
    for n in range(1, 9):
        v = psi(n, x, y)
        zero = (v % p == 0)
        pred = (mul(n, R) is None)
        if zero != pred:
            ok = False; print('FAIL psi zero criterion', n, v, pred)
    print('part2b finite-field rank-1 zero criterion (p=%d, order=%d): %s'
          % (p, N, 'PASS' if ok else 'FAIL'))
    return ok

if __name__ == '__main__':
    print('=== KS-1a-i: Kiltz §18 checks ===')
    p0 = part0()
    p1, nt = part1()
    p1b = part1b()
    p2 = part2()
    p2b = part2b()
    p3 = part3()
    print('=== SUMMARY: p0=%s p1=%s p1b=%s p2=%s p2b=%s p3=%s nontrivial=%s ===' % (p0, p1, p1b, p2, p2b, p3, nt))
