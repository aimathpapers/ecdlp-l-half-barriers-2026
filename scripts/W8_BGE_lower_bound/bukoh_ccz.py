#!/usr/bin/env python3
"""
bukoh_ccz.py -- build the Bu-Koh gadget circuit for one CCZ gate (3 qubits)
from the circuit identity in arXiv:1812.00224v2 Sec. 4.2 (Lemma 6.1 of
Barenco et al.), extract its phase polynomial f on the segment variables,
and verify amplitude = 2^{-h/2} Z_{1/2}(2,f).  Also computes the rank of
the quadratic coefficient matrix of f over Q and over F_p.

The identity (verified by unitary multiplication in scratch_gadget.py):
  CCZ_{123} = CS_{2->3} . CNOT_{1->2} . CS^dag_{2->3} . CNOT_{1->2} . CS_{1->3}
with CNOT_{1->2} = H_2 CZ_{12} H_2, CZ = (CS)^2, CS^dag = (CS)^3.
"""

import numpy as np
import itertools

# ---------- 3-qubit unitary simulation ----------
def op_CS(c, t, phase=1j, n=3):
    M = np.eye(1 << n, dtype=complex)
    for idx in range(1 << n):
        bits = [(idx >> (n - 1 - q)) & 1 for q in range(n)]
        if bits[c] == 1 and bits[t] == 1:
            M[idx, idx] = phase
    return M

def op_H(q, n=3):
    H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
    M = np.eye(1, dtype=complex)
    for j in range(n):
        M = np.kron(M, H if j == q else np.eye(2))
    return M

def op_CNOT(c, t, n=3):
    M = np.zeros((1 << n, 1 << n), dtype=complex)
    for idx in range(1 << n):
        bits = [(idx >> (n - 1 - q)) & 1 for q in range(n)]
        bits[t] ^= bits[c]
        idx2 = 0
        for q in range(n):
            idx2 = (idx2 << 1) | bits[q]
        M[idx2, idx] = 1
    return M

def circuit_unitary(n=3):
    """C_G = H^{x3} C'_G H^{x3}, with C'_G = CS23 CNOT12 CSd23 CNOT12 CS13
    and CNOT12 = H2 (CS12)^2 H2."""
    H = [op_H(q, n) for q in range(n)]
    H2 = op_H(1, n)
    CS23 = op_CS(1, 2, 1j, n)
    CSd23 = op_CS(1, 2, -1j, n)
    CS13 = op_CS(0, 2, 1j, n)
    CS12 = op_CS(0, 1, 1j, n)
    CNOT12 = H2 @ (CS12 @ CS12) @ H2
    Cprime = CS23 @ CNOT12 @ CSd23 @ CNOT12 @ CS13   # column order: col1..col5
    U = H[0] @ H[1] @ H[2] @ Cprime @ H[0] @ H[1] @ H[2]
    return U

# ---------- phase polynomial from the segment bookkeeping ----------
class Seg:
    def __init__(self):
        self.n = 0
    def new(self):
        self.n += 1
        return self.n - 1

def build_phase_poly():
    """Simulate the internal circuit symbolically: each wire carries a current
    segment variable.  Return (N, terms, h, n_wires) where terms is a list of
    (coeff, tuple_of_variable_indices) for f."""
    nw = 3
    seg = Seg()
    cur = [seg.new() for _ in range(nw)]  # segments after the first H layer
    terms = []  # (coeff mod 4, tuple of vars)
    h = nw  # first outer H layer
    # We apply C'_G = CS23, CNOT12, CSd23, CNOT12, CS13,
    # with CNOT12 = H2 (CS12)^2 H2.
    # helper: apply CS gate between wires u,v
    def cs(u, v, mult=1):
        terms.append((mult % 4, (cur[u], cur[v])))
    def hgate(q):
        nonlocal h
        old = cur[q]
        new = seg.new()
        terms.append((2, (old, new)))  # 2 * old * new
        cur[q] = new
        h += 1
    # CS23
    cs(1, 2, 1)
    # CNOT12 = H2 (CS12)^2 H2
    hgate(1)
    cs(0, 1, 1); cs(0, 1, 1)
    hgate(1)
    # CSd23 = (CS23)^3
    cs(1, 2, 3)
    # CNOT12
    hgate(1)
    cs(0, 1, 1); cs(0, 1, 1)
    hgate(1)
    # CS13
    cs(0, 2, 1)
    # final outer H layer on all wires (counts in h; no phase terms)
    h += nw
    N = seg.n
    return N, terms, h, nw

def eval_f(terms, x):
    s = 0
    for c, vs in terms:
        prod = 1
        for v in vs:
            prod *= x[v]
        s += c * prod
    return s % 4

def main():
    N, terms, h, nw = build_phase_poly()
    print("N (segments) =", N, " h (H gates) =", h, " n_wires =", nw)
    print("terms (coeff, vars):", terms)
    print("number of terms:", len(terms))
    # amplitude via statevector
    U = circuit_unitary(3)
    amp = U[0, 0]
    print("amplitude <0|C_G|0> =", amp)
    # Z_{1/2}(2,f) = sum_{x in {0,1}^N} i^{f(x)}
    Z = 0j
    vals = []
    for x in itertools.product((0, 1), repeat=N):
        fx = eval_f(terms, x)
        vals.append(fx)
        Z += 1j ** fx
    print("Z_{1/2}(2,f) =", Z)
    print("2^{-h/2} Z =", 2 ** (-h / 2) * Z, " vs amplitude", amp,
          " |diff| =", abs(2 ** (-h / 2) * Z - amp))
    # rank of the quadratic coefficient matrix over Q (symmetric, with
    # b^T M b = f(b) mod 4, so off-diagonal entries get half the coeff).
    # Build a rational symmetric matrix M with M_ii = coeff of x_i^2,
    # M_ij = (coeff of x_i x_j)/2 for i<j.
    from fractions import Fraction
    M = [[Fraction(0) for _ in range(N)] for _ in range(N)]
    for c, vs in terms:
        if len(vs) == 1:
            M[vs[0]][vs[0]] += c
        elif len(vs) == 2:
            i, j = vs
            M[i][j] += Fraction(c, 2)
            M[j][i] += Fraction(c, 2)
    # rank over Q via sympy
    import sympy as sp
    Ms = sp.Matrix([[sp.Rational(int(M[i][j].numerator), int(M[i][j].denominator))
                     for j in range(N)] for i in range(N)])
    print("rank over Q of the quadratic coefficient matrix =", Ms.rank())
    # rank over F_p for a few primes
    for p in [3, 5, 7, 101]:
        A = np.array([[int(M[i][j].numerator) * pow(int(M[i][j].denominator), -1, p) % p
                       for j in range(N)] for i in range(N)], dtype=object)
        # gaussian elimination mod p
        rank = 0
        A = A.copy()
        rows, cols = A.shape
        r = 0
        for c in range(cols):
            piv = None
            for i in range(r, rows):
                if A[i, c] % p != 0:
                    piv = i; break
            if piv is None:
                continue
            A[[r, piv]] = A[[piv, r]]
            inv = pow(int(A[r, c]), -1, p)
            A[r] = (A[r] * inv) % p
            for i in range(rows):
                if i != r and A[i, c] % p != 0:
                    A[i] = (A[i] - A[i, c] * A[r]) % p
            r += 1
        print(f"rank over F_{p} = {r}")

if __name__ == "__main__":
    main()
