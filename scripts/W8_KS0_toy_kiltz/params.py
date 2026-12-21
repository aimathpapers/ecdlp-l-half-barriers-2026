#!/usr/bin/env python3
"""KS-0: Kiltz L[1/2,2] parameter schedule at n=16 (and B2 reproduction at n=259).

Implements Kiltz 2612.03048v1 (2.1), (2.2), App. A, B, C, D, E, I.1, J.1-J.3
and the explicit B2-explicit-dstar/bound_table.py chain.

Outputs: M (precision), k (short-box depth), r (lattice rank), D_* core/full,
N_f, N_p, and every intermediate quantity.  Pure stdlib.
"""
import json
import math


def schedule(n, verbose=True):
    sn = math.sqrt(n)
    l2n = math.log2(n)
    a = math.ceil(sn)
    d = math.ceil(math.sqrt(4 * n / math.ceil(l2n)))
    g = math.ceil(a / d)
    Arad = 2 ** math.ceil(n / (2 * a))
    B = Arad**2 + 1
    Y = B**g
    l2Y = g * math.log2(B)
    s = 2 * g * d + d
    hp = g + 10

    Hd = (d * (4 * B) ** 2) // 12
    coeff_bits = 2 * d * math.log2(1 + 2 * math.sqrt(Hd))
    LA = (Hd + 1) * (coeff_bits + 0.5 * math.log2(Hd + 1))
    Lw = hp * LA + hp * math.log2(hp)
    C = 1 + math.ceil((1 + Arad) * math.sqrt(Hd) / (B - 1))
    top = d * C * C
    Qmax = max(Hd, top)

    cD = 8
    h = 40
    E0 = 1000
    cE = 10
    E1 = cE * E0
    k0_bits = cD * s
    kh_bits = 2 * (h + 1) + cD * s + 2
    D1_bits = math.log2(2 * s) + 2 * math.log2(E1) + kh_bits
    log2_b = D1_bits + math.log2(2 * hp) + 2
    nprimes = math.log2(Lw / log2_b)

    freq_h = hp * math.log2(8 * hp)
    freq_d = g * (1 + math.log2(d))

    U = 2 * (Hd + 1)
    Bstar = s * math.log2(1 + math.ceil(math.sqrt(U)))
    P0 = 10 + 2 * math.ceil(log2_b)
    Pf = P0 + math.ceil(Bstar) + hp * math.ceil(log2_b) + 12
    atab = hp + 1
    sumlogm = g * math.log2(Hd + 1) + (hp - g) * max(math.log2(Hd + 1), math.log2(top + 1))
    log2W = sumlogm + atab * math.ceil(log2_b) + 5 * atab * Pf
    log2Nf = 2 * l2Y + freq_h + freq_d + log2_b
    M = P0 + 8 + log2Nf + Bstar + log2W
    A0 = 1 + math.sqrt(M + log2_b + d + 20)
    Ji = math.ceil(A0 + 1 + math.log2(Y))
    NG = d * math.log2(1 + 2 * Ji)

    R = M + Bstar + 20 * d + 40
    J = 8 * R * R
    l1 = 8 * (M + Bstar + d * math.ceil(math.log2(8 * J)) + 40)
    A1 = 64 * J + 4 * l1
    B0 = max(J, A1)
    k = 0
    while (0.6**k) * math.ceil(math.log2(2 * B0)) > 1:
        k += 1
    m = 2 * d
    rank = s + m + 2 * m * k
    cF = 6
    cG = 2 + 2 * cF
    gauss = cG * rank
    Wk = 2 * (41**2.5)
    Np = m * math.log2(2 * (3**k) * math.ceil(24 * (1 + Wk)))

    p = 70000
    degDelta = D1_bits + math.log2(1 + s * s)
    side = degDelta + 2
    grid = p * side
    poly = 10 * math.log2(Lw)

    terms = [
        ("frequency polynomial overhead (8h')^{h'} and 2^g d^g", freq_h + freq_d, "eq. (J.1), §1.3"),
        ("frequency D_*: generator period b-1 and extra tables", log2_b, "§2.2, (B.5), (J.1)"),
        ("interval expansion N_G", NG, "Thm C.1, (C.3), §J.2"),
        ("auxiliary prime count", nprimes, "Lemma 2.1 proof, App. B"),
        ("nodes (at most D_*)", D1_bits, "Lemma 2.1 proof, §15"),
        ("short-box paths N_p", Np, "App. E"),
        ("Gaussian 2^{O(r)} at r=s+2d+4dk", gauss, "Thm C.1, App. E, F, G, H"),
        ("polynomial arithmetic factor L_w^{10}", poly, "App. I, J, §14.2"),
        ("workspace scan factor (same order as Gaussian)", gauss, "§J.3"),
        ("§23 numerical calls", D1_bits, "§23.5, §J.4"),
        ("additional balls radii", math.log2(Lw), "Lemma 2.1 statement"),
        ("§15 markings", D1_bits, "§15"),
        ("algebra rank (g0!)^s", s * math.log2(24), "§14.1"),
        ("number of monomials ≤ D_*", D1_bits, "§9, §15"),
        ("chart tuples 4^{4s}", s * 4 * 2, "§14.1"),
        ("§15 specialization grid p*(deg bound)", grid, "§15"),
    ]
    tot_core = sum(t[1] for t in terms[:-1])
    tot_full = tot_core + grid
    lead = 2 * l2Y + (d / 2) * l2n

    out = dict(
        n=n, sqrt_n=sn, a=a, d=d, g=g, Arad=Arad, B=B, Y=Y, log2Y=l2Y, s=s,
        hp=hp, Hd=Hd, log2Hd=math.log2(Hd), coeff_bits=coeff_bits, LA=LA,
        log2LA=math.log2(LA), Lw=Lw, log2Lw=math.log2(Lw), C=C, top=top,
        Qmax=Qmax, D1_bits=D1_bits, log2_b=log2_b, nprimes=nprimes,
        freq_h=freq_h, freq_d=freq_d, U=U, Bstar=Bstar, P0=P0, Pf=Pf, atab=atab,
        sumlogm=sumlogm, log2W=log2W, log2Nf=log2Nf, M=M, A0=A0, Ji=Ji, NG=NG,
        R=R, J=J, log2J=math.log2(J), l1=l1, log2l1=math.log2(l1), A1=A1,
        log2A1=math.log2(A1), B0=B0, log2B0=math.log2(B0), k=k, m=m, rank=rank,
        cF=cF, cG=cG, gauss=gauss, Wk=Wk, Np=Np, degDelta=degDelta, side=side,
        grid=grid, poly=poly, tot_core=tot_core, tot_full=tot_full, lead=lead,
        terms=[(t[0], t[1], t[2]) for t in terms],
    )
    if verbose:
        print(f"=== n={n} ===")
        print(f"sqrt n={sn:.4f} a={a} d={d} g={g} A_rad={Arad} B={B} Y={Y} log2Y={l2Y:.4f} s={s} h'={hp}")
        print(f"Hd={Hd} log2Hd={math.log2(Hd):.3f} coeff_bits={coeff_bits:.3f}")
        print(f"LA={LA:.6g} log2LA={math.log2(LA):.3f} Lw={Lw:.6g} log2Lw={math.log2(Lw):.3f}")
        print(f"C={C} top={top} Qmax={Qmax:.6g}")
        print(f"D1_bits={D1_bits:.3f} log2b={log2_b:.3f} nprimes={nprimes:.3f}")
        print(f"Bstar={Bstar:.2f} P0={P0} Pf={Pf} sumlogm={sumlogm:.2f} log2W={log2W:.2f}")
        print(f"log2Nf={log2Nf:.2f} M={M:.2f} A0={A0:.2f} Ji={Ji} NG={NG:.2f}")
        print(f"R={R:.2f} log2J={math.log2(J):.3f} log2l1={math.log2(l1):.3f} log2A1={math.log2(A1):.3f} log2B0={math.log2(B0):.3f}")
        print(f"k={k} m={m} rank r={rank} cG={cG} gauss_bits={gauss:.1f} log2Np={Np:.2f}")
        print(f"leading term 2log2Y+(d/2)log2n = {lead:.3f} bits")
        print(f"core D_* = {tot_core:.1f} bits (C={tot_core/sn:.1f}), full = {tot_full:.1f}")
        print(f"core log2T = {lead+tot_core:.2f}, threshold budget 128-lead = {128-lead:.2f}")
        print()
    return out


if __name__ == "__main__":
    o259 = schedule(259)
    o16 = schedule(16)
    # consistency check against B2 report
    assert abs(o259["tot_core"] - 16990.676) < 1.0, o259["tot_core"]
    assert o259["rank"] == 429 and o259["k"] == 8
    with open("params.json", "w") as f:
        json.dump({"n259": o259, "n16": o16}, f, indent=1, default=float)
    print("wrote params.json; B2 n=259 core reproduction OK (16,991 bits, r=429, k=8)")
