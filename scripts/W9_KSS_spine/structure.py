#!/usr/bin/env python3
"""KSS-spine: structural checks.
1. F6 plane weights: is the first call's direction u(X) ever coordinate?
2. A_1 = E^4/K_U: period matrix Omega_U = tau B_U^T B_U is not diagonal.
3. Diagonal sum vs factorwise product (complex toy model).
4. Congruence-tuple counts for the rank-4 Tate expansion.
"""
import math, json, os, sys
from itertools import product

# ---------- 1. F6 instances: weights of u, v ----------
def inv(a, m):
    return pow(a, -1, m)

def sqrt_minus_one(l):
    for a in range(1, l):
        if (a * a + 1) % l == 0:
            return a
    return None

def kiltz_a0b0(l):
    if l % 4 == 1:
        return sqrt_minus_one(l), 0
    for a in range(1, l):
        for b in range(1, l):
            if (a * a + b * b + 1) % l == 0:
                return a, b
    return None

def all_a0b0(l, limit=8):
    out = [kiltz_a0b0(l)]
    for a in range(0, l):
        for b in range(0, l):
            if (a * a + b * b + 1) % l == 0 and (a, b) not in out:
                out.append((a, b))
                if len(out) >= limit:
                    return out
    return out

def basis_vectors(l, a0, b0):
    i2 = inv(2, l)
    e1 = (1, 0, a0, b0)
    e2 = (0, 1, (-b0) % l, a0)
    d1 = tuple((i2 * c) % l for c in (1, 0, -a0, -b0))
    d2 = tuple((i2 * c) % l for c in (0, 1, b0, -a0))
    return e1, e2, d1, d2

def plane_basis(l, X, a0, b0):
    e1, e2, d1, d2 = basis_vectors(l, a0, b0)
    U = tuple((e1[i] + X * d2[i]) % l for i in range(4))
    V = tuple((e2[i] - X * d1[i]) % l for i in range(4))
    return U, V

primes = [5, 13, 17, 29, 37, 41, 53, 61]
Xs = [2, 3, 1, 2, 4, 5, 2, 7]  # not used; use 3 X values per (l,a0,b0)
hist_u = {}
hist_v = {}
n_inst = 0
u1_always_1 = True
for l in primes:
    for (a0, b0) in all_a0b0(l, limit=4):
        for X in [1, 2, 3]:
            U, V = plane_basis(l, X, a0, b0)
            wu = sum(1 for c in U if c % l != 0)
            wv = sum(1 for c in V if c % l != 0)
            hist_u[wu] = hist_u.get(wu, 0) + 1
            hist_v[wv] = hist_v.get(wv, 0) + 1
            n_inst += 1
            if U[0] % l != 1:
                u1_always_1 = False
print("=== 1. F6 plane directions ===")
print("instances (8 primes x 4 (a0,b0) x 3 X):", n_inst)
print("u weight histogram:", dict(sorted(hist_u.items())))
print("v weight histogram:", dict(sorted(hist_v.items())))
print("u_1 == 1 in all instances:", u1_always_1)
print("min u weight:", min(hist_u), " min v weight:", min(hist_v))
print("fraction u weight 4:", hist_u.get(4, 0) / n_inst)

# ---------- 2. A_1 period matrix ----------
print()
print("=== 2. A_1 = E^4/K_U, U=<u>, period matrix ===")
l, a0, b0, X = 13, 5, 0, 3
U, V = plane_basis(l, X, a0, b0)
print("l,a0,b0,X =", l, a0, b0, X)
print("u =", U, " v =", V)
# Lambda_U = {n in Z^4 : n.u = 0 mod l}; u_1 = 1, so basis rows:
# B = [[l,0,0,0], [-u2,1,0,0], [-u3,0,1,0], [-u4,0,0,1]]
B = [[l, 0, 0, 0],
     [(-U[1]) % l, 1, 0, 0],
     [(-U[2]) % l, 0, 1, 0],
     [(-U[3]) % l, 0, 0, 1]]
print("B_U =", B)
# det
def det4(A):
    import itertools
    s = 0
    for perm in itertools.permutations(range(4)):
        invs = sum(1 for i in range(4) for j in range(i+1, 4) if perm[i] > perm[j])
        prod = 1
        for i in range(4):
            prod *= A[i][perm[i]]
        s += (-1)**invs * prod
    return s
print("det B_U =", det4(B))
# Gram G = B B^T
G = [[sum(B[i][k]*B[j][k] for k in range(4)) for j in range(4)] for i in range(4)]
print("B_U B_U^T =")
for row in G:
    print("  ", row)
offdiag = [G[i][j] for i in range(4) for j in range(4) if i != j]
print("all off-diagonal zero?", all(x == 0 for x in offdiag))
print("diagonal entries:", [G[i][i] for i in range(4)])

# ---------- 3. diagonal sum vs factorwise product (complex toy) ----------
print()
print("=== 3. complex toy: diagonal sum != product of 1-D sums ===")
try:
    import mpmath as mp
    mp.mp.dps = 40
    tau = 0.2j
    def theta(y, N=60):
        s = mp.mpc(0)
        for n in range(-N, N+1):
            s += (-1)**n * mp.e**(mp.pi*1j*tau*(n+mp.mpf('0.5'))**2 + mp.pi*1j*(2*n+1)*y)
        return s
    l = 5
    u = [1, 2, 3, 4]  # all nonzero
    W = [mp.mpf(1)/7, mp.mpf(2)/7, mp.mpf(3)/7, mp.mpf(4)/7]
    Sdiag = mp.mpc(0)
    for j in range(l):
        prodv = mp.mpc(1)
        for i in range(4):
            prodv *= theta(2*W[i] + 2*j*mp.mpf(u[i])/l)
        Sdiag += prodv
    Sprod = mp.mpc(1)
    for i in range(4):
        s1 = mp.mpc(0)
        for j in range(l):
            s1 += theta(2*W[i] + 2*j*mp.mpf(u[i])/l)
        Sprod *= s1
    print("l=5, u=(1,2,3,4), W=(1,2,3,4)/7, tau=0.2i")
    print("S_diag =", mp.nstr(Sdiag, 12))
    print("S_prod =", mp.nstr(Sprod, 12))
    print("|S_diag - S_prod| =", mp.nstr(abs(Sdiag-Sprod), 8))
    print("|S_diag| =", mp.nstr(abs(Sdiag), 8), " |S_prod| =", mp.nstr(abs(Sprod), 8))
except Exception as e:
    print("mpmath test failed:", repr(e))

# ---------- 4. congruence tuple counts ----------
print()
print("=== 4. rank-4 congruence sum: # tuples |l_i|<=N, sum l_i u_i = 0 mod l ===")
def count_congruence(l, u, N):
    cnt = 0
    for l1 in range(-N, N+1):
        for l2 in range(-N, N+1):
            for l3 in range(-N, N+1):
                # solve l4*u4 = -(l1 u1 + l2 u2 + l3 u3) mod l
                # u4 nonzero (generic)
                rhs = (-(l1*u[0] + l2*u[1] + l3*u[2])) % l
                l4 = (rhs * inv(u[3], l)) % l
                # representatives in [-N,N]
                for cand in (l4, l4 - l, l4 + l):
                    if -N <= cand <= N:
                        cnt += 1
    return cnt

for (l, u, Ns) in [(13, [1, 8, 5, 12], [1, 2, 3, 5]),
                   (5, [1, 2, 3, 4], [1, 2, 3])]:
    print("l=", l, "u=", u)
    for N in Ns:
        c = count_congruence(l, u, N)
        tot = (2*N+1)**4
        print(f"  N={N}: count={c}  total={tot}  ratio={c/tot:.4f}  1/l={1/l:.4f}")

print()
print("=== 5. asymptotic tuple counts at n=259 (l=2^256) ===")
ell = 2**256
for log2K in [178, 244, 557, 1844]:
    N = 2**(log2K/2)
    print(f"log2K={log2K}: N=2^{log2K/2:.0f}; N^4/l ~ 2^{2*log2K-256:.0f}; "
          f"if N<l then N^3 ~ 2^{1.5*log2K:.0f}")
