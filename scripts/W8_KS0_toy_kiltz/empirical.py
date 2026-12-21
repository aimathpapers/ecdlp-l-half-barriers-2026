#!/usr/bin/env python3
"""Empirical sizes at n=16: integer polynomial F(Y,Z) 1-norm, CRT primes,
structural lower bound on D_*, and measured bit lengths of pipeline objects."""
import json
import math
import sympy

import plane
import phase as ph

insts = json.load(open("instances_run.json"))


def poly_F_norm(M):
    """Exact 1-norm of F(Y,Z) = prod_i (Y - (m_i.Z)^2) as an integer polynomial
    in Y and Z_1..Z_4."""
    Y, Z1, Z2, Z3, Z4 = sympy.symbols("Y Z1 Z2 Z3 Z4")
    Zs = [Z1, Z2, Z3, Z4]
    F = sympy.Integer(1)
    for row in M:
        lin = sum(row[k] * Zs[k] for k in range(4))
        F *= (Y - lin * lin)
    P = sympy.Poly(F, Y, Z1, Z2, Z3, Z4)
    coeffs = P.coeffs()
    norm = sum(abs(int(c)) for c in coeffs)
    return norm, len(coeffs), int(max(abs(int(c)) for c in coeffs))


def crt_primes(threshold, exclude):
    """Smallest list of odd primes (not in exclude) whose product > threshold."""
    prod = 1
    ps = []
    q = 5
    while prod <= threshold:
        if sympy.isprime(q) and q not in exclude:
            ps.append(q)
            prod *= q
        q += 2
    return ps, prod


out = []
for inst in insts:
    ell, p = inst["ell"], inst["p"]
    M = inst["M"]
    norm, nterms, maxc = poly_F_norm(M)
    bound = (1 + 4 * ell) ** 4
    ps, prod = crt_primes(2 * norm, {2, 3, p, ell})
    max_M = max(abs(x) for row in M for x in row)
    det_bits = math.log2(abs(int(inst["det_M"])))
    out.append(dict(
        id=inst["id"], ell=ell, p=p,
        norm_F=norm, log2_norm_F=math.log2(norm),
        bound_F=bound, log2_bound_F=math.log2(bound),
        n_terms=nterms, max_coeff=maxc,
        crt_primes=ps, n_crt=len(ps), log2_crt_prod=math.log2(prod),
        max_crt_prime=max(ps), ratio_bound_actual=bound / norm,
        max_M_entry=max_M, max_M_entry_bits=math.log2(max_M),
        log2_det_M=det_bits, p_bits=math.log2(p),
    ))
    print(f"{inst['id']}: |F|_1={norm} (log2 {math.log2(norm):.2f}), bound={bound:.3g} "
          f"(log2 {math.log2(bound):.2f}), ratio={bound/norm:.1f}, "
          f"CRT primes={ps}, log2 prod={math.log2(prod):.2f}, max prime={max(ps)}, "
          f"max|M|={max_M} ({math.log2(max_M):.1f} bits), log2|det M|={det_bits:.1f}")

# lower bound on the proof's algorithm at n=16 (B2 §5 style)
d, g, hp = 4, 1, 11
Hd = 1541
s, m, k, r = 12, 8, 8, 148
Nf_lower_bits = g * math.log2(8 * hp * (Hd + 1))
lead16 = 2 * math.log2(17) + (d / 2) * math.log2(16)
lb_bits = Nf_lower_bits + r - lead16
print()
print(f"n=16 lower bound (B2 §5 style): N_f >= (8 h' (Hd+1))^g = 2^{Nf_lower_bits:.2f}, "
      f"+ rank {r} - leading {lead16:.2f} = {lb_bits:.2f} bits")
print(f"n=16 leading term = {lead16:.3f} bits; Pollard rho at 13-bit ell = {math.log2(ell)/2:.2f} bits")

with open("empirical.json", "w") as f:
    json.dump(dict(instances=out, lower_bound_bits=lb_bits,
                   lower_bound_Nf_bits=Nf_lower_bits, lead16=lead16), f, indent=1)
print("wrote empirical.json")
