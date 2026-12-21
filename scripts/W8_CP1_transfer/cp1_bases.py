#!/usr/bin/env python3
"""CP-1: structural checks behind the §5 enumeration claim (line 183).

(1) #{theta symplectic basis of F_ell^2 : sigma theta = theta g} is either 0 or a coset of
    the centralizer of g in GL_2(F_ell); in particular <= |GL_2(F_ell)|.
    Brute force for ell = 3,5,7 over all h in GL_2 with det h = det g.
(2) For E/F_3 and ell = 5,7: the field of definition of E[ell] is F_{3^d} with
    d = ord(rho(sigma)) dividing |GL_2(F_ell)|.  Checked via d = least d with ell^2 | #E(F_{3^d}),
    using #E(F_{3^d}) = 3^d+1-(alpha^d+beta^d) from a = 3+1-#E(F_3).
(3) #symplectic bases with a fixed pairing value = |SL_2(F_ell)| = ell(ell^2-1) = M.
"""
import itertools

def det2(A, l): return (A[0]*A[3]-A[1]*A[2]) % l
def mul2(A, B, l):
    return ((A[0]*B[0]+A[1]*B[2])%l, (A[0]*B[1]+A[1]*B[3])%l,
            (A[2]*B[0]+A[3]*B[2])%l, (A[2]*B[1]+A[3]*B[3])%l)

def gl2(l):
    for a,b,c,d in itertools.product(range(l), repeat=4):
        if (a*d-b*c) % l: yield (a,b,c,d)

def check1():
    for l in (3,5,7):
        GL = list(gl2(l))
        z = next(a for a in range(2,l) if len({pow(a,i,l) for i in range(l-1)}) == l-1)
        gs = [((z,0,0,pow(z,l-2,l)), 'diag(z,z^-1)'),
              ((l-1,0,0,l-1), '-I'),
              ((1,1,0,1), 'unipotent')]
        for g, tag in gs:
            C = sum(1 for T in GL if mul2(g,T,l) == mul2(T,g,l))
            ok, nconj, ntot = True, 0, 0
            for h in GL:
                if det2(h,l) != det2(g,l): continue
                ntot += 1
                cnt = sum(1 for T in GL if mul2(h,T,l) == mul2(T,g,l))
                conj = cnt > 0
                nconj += conj
                ok &= (cnt == C) if conj else (cnt == 0)
            print(f"  ell={l} g={tag:12s} |C(g)|={C:4d}  #h~g={nconj:4d}/{ntot:4d}  counts OK={ok}")

def check3():
    for l in (3,5,7):
        n = sum(1 for v in itertools.product(range(l), repeat=2) if v != (0,0)
                  for w in itertools.product(range(l), repeat=2)
                  if (v[0]*w[1]-v[1]*w[0]) % l == 1)
        print(f"  ell={l}: #symplectic bases = {n}; |SL_2|={l*(l*l-1)}; M={l*(l*l-1)}; match={n==l*(l*l-1)}")

# ---- (2) torsion field degree ----
def ec_add(P, Q, a, p):
    if P is None: return Q
    if Q is None: return P
    (x1,y1),(x2,y2) = P,Q
    if x1 == x2 and (y1 + y2) % p == 0: return None
    if P == Q: lam = (3*x1*x1 + a) * pow(2*y1 % p, p-2, p) % p
    else: lam = (y2-y1) * pow((x2-x1) % p, p-2, p) % p
    x3 = (lam*lam - x1 - x2) % p
    return (x3, (lam*(x1-x3) - y1) % p)

def ec_mul(k, P, a, p):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, a, p)
        P = ec_add(P, P, a, p); k >>= 1
    return R

def count_curve(a, b, p):
    n = 1
    for x in range(p):
        rhs = (x*x*x + a*x + b) % p
        n += sum(1 for y in range(p) if (y*y - rhs) % p == 0)
    return n

def frob_pow_sum(a_trace, p, d):
    """alpha^d + beta^d for alpha,beta roots of T^2 - a T + p"""
    S = [2, a_trace]
    for i in range(2, d+1):
        S.append(a_trace*S[i-1] - p*S[i-2])
    return S[d]

def check2():
    for (a4,a6) in [(1,1),(2,1),(1,2),(2,2)]:
        p = 3
        # y^2 = x^3 + a4 x + a6
        n1 = count_curve(a4,a6,p)
        tr = p + 1 - n1
        if tr*tr == 4*p: continue
        for l in (5,7):
            GL2 = l*(l-1)**2*(l+1)
            d = 1
            while True:
                nd = 3**d + 1 - frob_pow_sum(tr, p, d)
                if nd % (l*l) == 0: break
                d += 1
                if d > 5000: break
            print(f"  E/F_3: y^2=x^3+{a4}x+{a6}  #E(F_3)={n1} trace={tr}  ell={l}: "
                  f"d={d} |GL_2|={GL2}  d|GL2={GL2 % d == 0}")

if __name__ == "__main__":
    print("(1) centralizer counts for #{theta : sigma theta = theta g}")
    check1()
    print("(3) symplectic basis count")
    check3()
    print("(2) torsion field degree for E/F_3, ell=5,7")
    check2()
