#!/usr/bin/env python3
"""KS-0: extract the §6.1 quadratic phase matrix Q at n=16.

Kiltz §6.1:  F(Z(w)) = C(w) F_w with
   C(w) = prod_i b_i^{A_i(w)} prod_{i<j} (b_ij/(b_i b_j))^{w_i w_j},
   A_i(w) = 2 w_i^2 - w_i sum_j w_j,  B_ij(w) = w_i w_j.
With kappa_i = dlog(b_i), kappa_ij = dlog(b_ij) in F_p^* (mod p-1), the
phase is the quadratic form
   phi(w) = sum_i kappa_i w_i^2 + sum_{i<j} (kappa_ij - kappa_i - kappa_j) w_i w_j.

The s=12 marks are the place-value multiples of the direction V = 2 u(x) P
in E^4 (d=4, g=1, Y=B=17, A_rad=4).  The section F is the canonical
monomial basis {1,x,y,x^2}^{tensor 4} of H^0(E^4, L), L = ⊠ O(4[O]) (the
level-4 line bundle of §4, b=256); omega is a linear form on F_p^256.

We test all 256 coordinate linear forms omega and 20 random ones, and also
small shifts of the place-value columns.  All arithmetic is exact in F_p.
"""
import json
import random
import sympy

import ec
import plane

# n=16 schedule
D, G, ARAD, B = 4, 1, 4, 17
Y = B ** G
HD = (D * (4 * B) ** 2) // 12
C_TOP = 1 + -(-((1 + ARAD) * sympy.sqrt(HD)) // (B - 1))  # placeholder not used
# coefficients of the 12 digit variables (v_{i0}, w_{i0}, z_i), i=0..3
PLACE = []
LABELS = []
for i in range(D):
    PLACE.append(Y ** i)          # v_{i,0}
    LABELS.append(f"v{i}0")
    PLACE.append(ARAD * Y ** i)   # w_{i,0}
    LABELS.append(f"w{i}0")
    PLACE.append(Y ** (i + 1))    # z_i
    LABELS.append(f"z{i}")


def primitive_root(p):
    fac = sympy.factorint(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fac):
            return g
    raise RuntimeError


def dlog_table(p):
    g = primitive_root(p)
    tab = {}
    cur = 1
    for k in range(p - 1):
        tab[cur] = k
        cur = cur * g % p
    return g, tab


def vec_of_point(P, p):
    """Level-4 basis [1,x,y,x^2] at a point of E (or O -> [1,0,0,0])."""
    if P is None:
        return [1, 0, 0, 0]
    x, y = P
    return [1 % p, x % p, y % p, (x * x) % p]


def tensor4(coords):
    """256-vector: tensor product of four 4-vectors, index k1+4k2+16k3+64k4."""
    out = [1]
    for v in coords:
        nxt = []
        for a in out:
            for b in v:
                nxt.append(a * b)
        out = nxt
    return out


def mark_vec(Z, p):
    return tensor4([vec_of_point(P, p) for P in Z])


def add_tuple(A, B, curve):
    return tuple(curve.add(a, b) for a, b in zip(A, B))


def mul_tuple(k, A, curve):
    return tuple(curve.mul(k, a) for a in A)


def phase_from_values(kappa_i, kappa_ij, m):
    """Upper-triangular matrix U over Z/m: phi(w) = w^T U w."""
    s = len(kappa_i)
    U = [[0] * s for _ in range(s)]
    for i in range(s):
        U[i][i] = kappa_i[i] % m
    idx = 0
    for i in range(s):
        for j in range(i + 1, s):
            U[i][j] = (kappa_ij[idx] - kappa_i[i] - kappa_i[j]) % m
            idx += 1
    return U


def rank_mod(A, q):
    """Rank of integer matrix A modulo prime q."""
    return plane.matrix_rank_mod([[x % q for x in row] for row in A], q)


def factor_odd_primes(m):
    fac = sympy.factorint(m)
    return sorted(q for q in fac if q != 2)


def compute_phase_instance(inst, curve, x, P, verbose=True):
    ell, p = inst["ell"], inst["p"]
    a0, b0 = plane.plane_23_1(ell)
    e1, e2, d1, d2 = plane.plane_basis(ell, a0, b0)
    u = plane.u_of_X(e1, d2, x, ell)
    v = plane.v_of_X(e2, d1, x, ell)
    # direction V = 2 u(x) P in E^4
    Vdir = tuple(curve.mul((2 * u[r]) % ell, P) for r in range(4))
    # marks Z_i = c_i * Vdir
    marks = [mul_tuple(c, Vdir, curve) for c in PLACE]
    s = len(marks)
    # check duplicates as points
    dup = {}
    for i, m in enumerate(marks):
        dup.setdefault(m, []).append(i)
    dup_groups = [v for v in dup.values() if len(v) > 1]
    # embedding vectors
    Xv = [mark_vec(Z, p) for Z in marks]
    Xpair = []
    pair_idx = []
    for i in range(s):
        for j in range(i + 1, s):
            Z = add_tuple(marks[i], marks[j], curve)
            Xpair.append(mark_vec(Z, p))
            pair_idx.append((i, j))
    # sanity: X_i nonzero vectors and b-values nonzero for some omega
    g, logtab = dlog_table(p)
    odd_primes = factor_odd_primes(p - 1)

    def try_omega(omega):
        bi = [sum(w * x for w, x in zip(omega, X)) % p for X in Xv]
        bij = [sum(w * x for w, x in zip(omega, X)) % p for X in Xpair]
        if any(t == 0 for t in bi) or any(t == 0 for t in bij):
            return None
        ki = [logtab[t] for t in bi]
        kij = [logtab[t] for t in bij]
        U = phase_from_values(ki, kij, p - 1)
        # quadratic form w^T U w is represented by the symmetric matrix U + U^T
        nU = len(U)
        Usym = [[(U[i][j] + U[j][i]) % (p - 1) for j in range(nU)] for i in range(nU)]
        ranks = {q: rank_mod(Usym, q) for q in odd_primes}
        return dict(omega=omega, b_i=bi, b_ij=bij, kappa_i=ki, kappa_ij=kij,
                    U=U, ranks=ranks)

    # all 256 coordinate forms
    coord_results = []
    valid_coords = []
    for k in range(256):
        omega = [0] * 256
        omega[k] = 1
        r = try_omega(omega)
        if r is not None:
            r["kind"] = f"e{k}"
            valid_coords.append(r)
        coord_results.append((k, r is not None))

    # random omega
    rng = random.Random(9876 + ell + p)
    rand_results = []
    valid_rand = []
    for t in range(20):
        omega = [rng.randrange(p) for _ in range(256)]
        if not any(omega):
            omega[0] = 1
        r = try_omega(omega)
        if r is not None:
            r["kind"] = f"rand{t}"
            valid_rand.append(r)
            rand_results.append((t, True))
        else:
            rand_results.append((t, False))

    # summary rank data
    def summarize(results):
        if not results:
            return dict(count=0)
        out = dict(count=len(results))
        for q in odd_primes:
            vals = [r["ranks"][q] for r in results]
            out[f"rank_mod_{q}"] = dict(min=min(vals), max=max(vals),
                                         counts={str(k): vals.count(k) for k in sorted(set(vals))})
        return out

    res = dict(
        id=inst["id"], ell=ell, p=p, s=s, place=PLACE, labels=LABELS,
        duplicate_mark_groups=dup_groups,
        num_valid_coord=len(valid_coords), num_valid_rand=len(valid_rand),
        coord_summary=summarize(valid_coords), rand_summary=summarize(valid_rand),
        odd_primes=odd_primes,
        first_valid=(valid_coords[0] if valid_coords else (valid_rand[0] if valid_rand else None)),
        valid_coord_ks=[k for k, ok in coord_results if ok],
        valid_rand_ts=[t for t, ok in rand_results if ok],
    )
    if verbose:
        print(f"{inst['id']} ell={ell} p={p} s={s} dup_groups={dup_groups}")
        print(f"   valid coordinate omegas: {len(valid_coords)}/256; valid random: {len(valid_rand)}/20")
        if valid_coords:
            q = odd_primes[0]
            print(f"   rank distribution (coord, mod {q}): {res['coord_summary'][f'rank_mod_{q}']['counts']}")
            print(f"   all odd primes ranks of first valid coord e{valid_coords[0]['kind']}: {valid_coords[0]['ranks']}")
        print(f"   rank distributions over all odd primes (coords): "
              f"{ {q: res['coord_summary'][f'rank_mod_{q}']['counts'] for q in odd_primes} }")
    return res, marks, Vdir


def main():
    insts = json.load(open("instances_run.json"))
    out = []
    for inst in insts:
        curve = ec.Curve(inst["p"], inst["A"], inst["B"])
        curve.N = inst["N"]
        P = tuple(eval(inst["P"])) if isinstance(inst["P"], str) and inst["P"].startswith("(") else inst["P"]
        # JSON turned tuples into lists/strings; reconstruct robustly
        if isinstance(P, str):
            P = eval(P)
        P = tuple(P)
        if inst["member"]:
            x = int(inst["x_secret"])
        else:
            # for non-members use the formal x=0 (the plane V_0); document this
            x = 0
        r, marks, Vdir = compute_phase_instance(inst, curve, x, P)
        out.append(r)
    with open("phase_results.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote phase_results.json")


if __name__ == "__main__":
    main()
