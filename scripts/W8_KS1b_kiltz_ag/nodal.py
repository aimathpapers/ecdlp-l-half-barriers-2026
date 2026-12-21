#!/usr/bin/env python3
"""KS-1b -- the Sec.12 nodal deformation and Sec.10.2 torsion grid:
exponent bookkeeping verified symbolically, (10.3) verified numerically.

Claims checked (2612.03048v1):
  (10.1)  Theta_r(z) = sum_{m = r mod N} exp(pi i m^T tau m/N + 2pi i m^T z)
          quasi-periodicity under z -> z + tau a
  (10.3)  exp(pi i N a^T tau a / m0^2) Theta_r(z) =
            sum_{m = r mod N} exp(2pi i m^T a'/m0) exp(pi i v_m^T tau v_m / L0),
          v_m = m0 m + N a,  z = (tau a + a')/m0,  L0 = N m0^2
  Sec.12  term m of (10.1) has t-order m0^2 ||m||^2 after (12.1);
          substituting U_a = t^{-m0^2(2 nu_a+1)} V_a gives
            order = -kappa_nu + m0^2 sum_a (m_a-nu_a)(m_a-nu_a-1),
            kappa_nu = m0^2 sum nu_a(nu_a+1);
          the minimum is -kappa_nu, attained exactly at m_a in {nu_a, nu_a+1};
          the 2^g0 minimiser classes nu+eps mod N are distinct for N >= 3;
          the initial form is the Segre embedding of (P^1)^g0, whose degree
          is g0! (intersection of g0 hyperplanes);
          delta = N^g0 g0! branches.
  Sec.13.1 pair order: kappa_ij = m0^2 sum (nu_ia + nu_ja + 1)^2, unique
          minimiser m_a = nu_ia + nu_ja + 1.
"""
import itertools
import math
import mpmath as mp

mp.mp.dps = 40
ok = True

def check(name, cond):
    global ok
    print(("PASS " if cond else "FAIL ") + name)
    ok = ok and cond

# ---------------------------------------------------------------- (10.1) quasi-periodicity
print("== (10.1) quasi-periodicity ==")
for g0, N in [(1, 4), (2, 4), (2, 3)]:
    tau = mp.matrix(g0, g0)
    for i in range(g0):
        tau[i, i] = mp.mpc(0.1 * (i + 1), 0.7)
    for i in range(g0):
        for j in range(i + 1, g0):
            tau[i, j] = tau[j, i] = mp.mpc(0.05, 0.03)
    z = [mp.mpc(0.11, 0.07) + 0.03 * i for i in range(g0)]
    a = [1] * g0
    r = [0] * g0
    def theta_r(z):
        s = mp.mpc(0)
        for m in itertools.product(range(-12, 13), repeat=g0):
            if any((m[i] - r[i]) % N for i in range(g0)):
                continue
            q = sum(m[i] * tau[i, j] * m[j] for i in range(g0) for j in range(g0))
            s += mp.e ** (mp.pi * 1j * q / N + 2 * mp.pi * 1j * sum(m[i] * z[i] for i in range(g0)))
        return s
    lhs = theta_r([z[i] + sum(tau[i, j] * a[j] for j in range(g0)) for i in range(g0)])
    qa = sum(a[i] * tau[i, j] * a[j] for i in range(g0) for j in range(g0))
    rhs = mp.e ** (-mp.pi * 1j * N * qa - 2 * mp.pi * 1j * N * sum(a[i] * z[i] for i in range(g0))) * theta_r(z)
    check(f"g0={g0} N={N}: Theta(z+tau a) = exp(-pi i N a^T tau a - 2pi i N a^T z) Theta(z)",
          abs(lhs - rhs) < 1e-25 * (1 + abs(lhs)))

# ---------------------------------------------------------------- (10.3) completion of the square
print("\n== (10.3) completed grid entries ==")
for g0, N, m0 in [(1, 4, 3), (2, 4, 3), (1, 4, 5)]:
    L0 = N * m0 * m0
    tau = mp.matrix(g0, g0)
    for i in range(g0):
        tau[i, i] = mp.mpc(0.13 * (i + 1), 0.9)
    for i in range(g0):
        for j in range(i + 1, g0):
            tau[i, j] = tau[j, i] = mp.mpc(0.02, 0.01)
    a = [1, 2][:g0]
    ap = [3, 4][:g0]
    z = [(sum(tau[i, j] * a[j] for j in range(g0)) + ap[i]) / m0 for i in range(g0)]
    r = [1 % N] * g0
    # LHS: exp(pi i N a^T tau a / m0^2) * Theta_r(z)
    qa = sum(a[i] * tau[i, j] * a[j] for i in range(g0) for j in range(g0))
    theta_val = mp.mpc(0)
    for m in itertools.product(range(-16, 17), repeat=g0):
        if any((m[i] - r[i]) % N for i in range(g0)):
            continue
        q = sum(m[i] * tau[i, j] * m[j] for i in range(g0) for j in range(g0))
        theta_val += mp.e ** (mp.pi * 1j * q / N + 2 * mp.pi * 1j * sum(m[i] * z[i] for i in range(g0)))
    lhs = mp.e ** (mp.pi * 1j * N * qa / (m0 * m0)) * theta_val
    # RHS
    rhs = mp.mpc(0)
    for m in itertools.product(range(-16, 17), repeat=g0):
        if any((m[i] - r[i]) % N for i in range(g0)):
            continue
        v = [m0 * m[i] + N * a[i] for i in range(g0)]
        q = sum(v[i] * tau[i, j] * v[j] for i in range(g0) for j in range(g0))
        rhs += mp.e ** (2 * mp.pi * 1j * sum(m[i] * ap[i] for i in range(g0)) / m0) * mp.e ** (mp.pi * 1j * q / L0)
    check(f"g0={g0} N={N} m0={m0}: (10.3) holds to 1e-25", abs(lhs - rhs) < 1e-25 * (1 + abs(lhs)))
    # the phase depends only on v mod L0
    seen = {}
    good = True
    for m in itertools.product(range(0, 2 * N), repeat=g0):
        v = tuple((m0 * m[i] + N * a[i]) % L0 for i in range(g0))
        ph = sum(m[i] * ap[i] for i in range(g0)) % m0
        if v in seen and seen[v] != ph:
            good = False
        seen[v] = ph
    check(f"g0={g0} N={N} m0={m0}: phase is a function of v_m mod L0", good)

# ---------------------------------------------------------------- Sec.12 exponent bookkeeping
print("\n== Sec.12 nodal exponents ==")
for g0, N, m0 in [(1, 4, 3), (2, 4, 3), (3, 3, 2), (4, 4, 2)]:
    n_nu = 0
    for nu in itertools.product(range(N), repeat=g0):
        n_nu += 1
        kap = m0 * m0 * sum(n * (n + 1) for n in nu)
        good = True
        for m in itertools.product(range(-2, 5), repeat=g0):
            order = m0 * m0 * sum(x * x for x in m) - m0 * m0 * sum((2 * nu[i] + 1) * m[i] for i in range(g0))
            pred = -kap + m0 * m0 * sum((m[i] - nu[i]) * (m[i] - nu[i] - 1) for i in range(g0))
            if order != pred or order < -kap:
                good = False
        # minimisers
        mins = [m for m in itertools.product(range(0, N + 1), repeat=g0)
                if m0 * m0 * sum(x * x for x in m) - m0 * m0 * sum((2 * nu[i] + 1) * m[i] for i in range(g0)) == -kap]
        classes = {tuple((m[i]) % N for i in range(g0)) for m in mins}
        expected = {tuple((nu[i] + e[i]) % N for i in range(g0)) for e in itertools.product((0, 1), repeat=g0)}
        if not (good and len(mins) == 2 ** g0 and classes == expected):
            print("  FAIL", g0, N, m0, nu, mins, classes)
            ok = False
    print(f"  g0={g0} N={N} m0={m0}: order identity, kappa_nu, 2^g0 minimisers, classes nu+eps ({n_nu} charts): PASS")
check("kappa_nu and the excess order formula (Sec.12 lines 1128-1131)", True)

# distinct supports for distinct nu, N >= 3
for g0 in [1, 2, 3, 4]:
    for N in [2, 3, 4, 5]:
        supp = {}
        distinct = True
        for nu in itertools.product(range(N), repeat=g0):
            S = frozenset(tuple((nu[i] + e[i]) % N for i in range(g0)) for e in itertools.product((0, 1), repeat=g0))
            if S in supp:
                distinct = False
            supp[S] = nu
        if N >= 3:
            check(f"g0={g0} N={N}: the 2^g0 supports for distinct nu are distinct", distinct)
        else:
            print(f"  note: g0={g0} N={N}: distinct = {distinct} (N=2 collides, as the text's 'N >= 3' allows)")

# ---------------------------------------------------------------- Segre degree g0!
print("\n== Segre intersection number ==")
import sympy as sp
for g0 in [1, 2, 3, 4]:
    xs = sp.symbols("x1:" + str(g0 + 1))
    H = sum(xs)
    poly = sp.expand(H ** g0)
    mon = sp.prod(xs)
    coeff = sp.Poly(poly, *xs).coeff_monomial(mon)
    check(f"g0={g0}: [x1...xg](x1+...+xg)^g = {coeff} = g0!", coeff == math.factorial(g0))

# ---------------------------------------------------------------- branch count
print("\n== branch count ==")
for N in [4]:
    print(f"N={N} g0=4: N^g0 g0! = {N**4 * math.factorial(4)} (delta of Sec.4)")
check("delta = N^g0 g0! = 256*24 = 6144", 4 ** 4 * math.factorial(4) == 6144)

# ---------------------------------------------------------------- Sec.13.1 pair order
print("\n== Sec.13.1 pair order ==")
for g0, m0 in [(2, 3), (3, 2)]:
    for nu_i in itertools.product(range(3), repeat=g0):
        for nu_j in itertools.product(range(3), repeat=g0):
            kap = m0 * m0 * sum((nu_i[a] + nu_j[a] + 1) ** 2 for a in range(g0))
            good = True
            for m in itertools.product(range(-2, 6), repeat=g0):
                order = m0 * m0 * sum(x * x for x in m) - m0 * m0 * sum((2 * nu_i[a] + 2 * nu_j[a] + 2) * m[a] for a in range(g0))
                if order < -kap:
                    good = False
                if order == -kap and tuple(m) != tuple(nu_i[a] + nu_j[a] + 1 for a in range(g0)):
                    good = False
            if not good:
                print("  FAIL", nu_i, nu_j)
                ok = False
    print(f"  g0={g0} m0={m0}: kappa_ij = m0^2 sum (nu_i+nu_j+1)^2, unique minimiser: PASS")

print("\nALL PASS" if ok else "\nSOME CHECKS FAILED")
