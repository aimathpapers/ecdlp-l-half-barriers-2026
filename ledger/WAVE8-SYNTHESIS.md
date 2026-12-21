# Wave-8 synthesis (KS-0, KS-1a/b, KS-2, BG-S1/S2, BG-E, CP-1, IX-1, NT-1)

**Date:** 2026-12-20/21 · **Audited and corrected 2026-12-21** (independent
audit) · **Inputs:** `KS0-toy-kiltz/`, `KS1a-kiltz-frames/`,
`KS1b-kiltz-ag/`, `KS2-skeleton/`, `BGS1-q-structure/`, `BGS2-zero-testing/`,
`BGE-lower-bound/`, `CP1-transfer/`, `IX1-s3-boxsum/`, `NT1-pairing-curves/`

Three of the ten first attempts (KS-1a, KS-2, CP-1) died by output-token
exhaustion and were re-dispatched narrowed: KS-2 and CP-1 completed, and KS-1a
was split into KS-1a-i (§18) and KS-1a-ii (§23 + mod-p Prop 17.1), both of
which then completed PASS. All ten items have a verdict.

**This file is the corrected record** — the verdicts below already incorporate
the audit. §0 lists what the audit changed; nothing further down needs a
banner. The source reports carry their own correction banners.

---

## 0. What the independent audit changed (2026-12-21)

- **KS-1b G1 — RETRACTED (false positive).** Kiltz §19 does not apply Thm 3.2
  to a level-ℓ² bundle: it applies it to the product principal section on E⁴
  with offset [ℓ]Z(a)+kvP (a pullback by [ℓ] of the principal polarization
  L_E^{⊠4}); both calls are principal, level 4, b = 256, δ = 6144
  (`kiltz_layout.txt` 1729–1731, 1790–1793, 1810–1811, 1846–1848). G1 was a
  misidentification of the section being summed (a pdftotext flattening of
  calligraphic ℒ vs L was a side note, not the gap). Kiltz's L[1/2,2] is
  untouched.
- **KS-1b G2 — recharacterised, and larger than reported.** Not an asymptotic
  gap in Kiltz (M = |ℬ|+b+1 is an absolute constant, so
  (D1+M)^M = 2^{O(√n)} = D_*); it is a correction to B2's explicit table.
  KS-1b also missed the §5.2–§5.3 triple-sum tensor
  (R_triple = 4¹²·132500⁴ ≈ 5.17e27): |ℬ| ≥ 7.14e64 (log₂ 215.4) in the
  per-factor basis, or 4.41e208 (log₂ 693.1) literally per coordinate
  monomial, so log₂(#unknowns) ≈ 10^67–10^170 bits. And §15 is **not**
  avoidable at runtime: §13–§14 works only on the formal nodal degeneration
  over ℂ.
- **BG-S1 — the withdrawal is withdrawn; F2's kill criterion is RESTORED.**
  The true Poisson ratio is |det(2B)| = 2^m|det B|; F2's null model sampled
  A/N with entries in [0,1) (the off-diagonal marginals of 2B), and BG-S1
  fixed only the marginals while keeping F2's missing 2^m. With |det(2B)|:
  generic median 0.179 (m=8) → 63.6 (m=32) → 1.87e6 (m=48); Kiltz's structured
  Q 0.124, 0.095, 0.135, 0.537 at m=8,12,16,22 (blow-up near m≈25–30).
  Asymptotic constant 12e (Wigner, σ²=1/12), not 48e. Also H_ij = h(c_i+c_j)
  is not Hankel (place values geometric; antidiagonals disagree); rank
  H = m−d+1 is from the d−1 duplicate place values; and inside §13–§14
  Lemma 2.1 runs mod an auxiliary prime at a Kronecker node on polynomial
  lifts, not on a 1-D elliptic net mod p.
- **BG-S2 — solid kill.** Caveat: τ' = ic/ℓ is not SL₂(ℤ)-equivalent to i; a γ
  preserving ⟨P⟩ = ⟨1/ℓ⟩ lies in Γ₀(ℓ) and forces Im τ' ≤ 1/(ℓ² Im τ), not
  c/ℓ. This only strengthens the kill.
- **IX-1 — kill stands; the Θ(p) figure was a normalisation bug.** exp6
  divided the K-term sum by p instead of K. The unbiased estimator reaches
  error < 0.5 at K = 2M = 98 = 0.024p; true cost Θ(M) = Θ(B²) = Θ(p^{2/3})
  (deterministically K = M+1 via Newton identities). The route stays closed
  because Θ(B²) ≫ O(B).
- **KS-0 — two bugs in phase.py, now fixed and re-run.** (i) (6.1)'s "=" was
  read as a sum: U_ij = κ_ij − 2κ_i − 2κ_j instead of κ_ij − κ_i − κ_j;
  (ii) rank_mod was taken of the upper-triangular U instead of U+Uᵀ. Both are
  fixed (docstring too); phase.py and phase_full.py were re-run and
  phase_full.json regenerated.
- **KS-1a-ii — its two "harmless slips" in (23.3) are false positives.**
  Kiltz's Γ_B^{ℓ+2j} = W_j(B)/W_{ℓ+j}(B) is exact and the second (23.3)
  formula is exact (KS-1a-ii fell for the OCR misprint of (18.2) that KS-1a-i
  caught). §18/§23 PASS stands.
- **Solid as reported:** KS-2, CP-1, BG-E (CCZ gadget verified to 3.1e-16),
  NT-1 (30/30), KS-1a-i.

**Process rule:** never declare a gap from pdftotext alone — check the PDF
layout (`pdftohtml -xml`) for math symbols.

---

## 1. Verdicts

| id | question | verdict | the number |
|---|---|---|---|
| KS-0 | end-to-end n=16 toy Kiltz solver; extract the phase matrix Q | **built; Q extracted (phase.py fixed and re-run); pipeline only partly executed** | M = 179,116.34 bits, k = 8, r = 148 (s=12, m=8), B2 core log₂D_* = 5,962.1 bits, full 15,429,783 bits; leading term 16.175 bits; structural lower bound 148.9 bits; B2's n=259 chain reproduced exactly (16,990.7 bits, k=8, r=429); 6 instances pass (§23.1 plane, §16 lattice MMᵀ=ℓI₄, §21 recovery); Q is 12×12; corrected ranks of Q: I0 {31:12, 131:12}, I1 {3:11, 17:12, 79:12}, I2 {3:10, 13:11, 53:12}, I3 {3:10, 19:12, 71:12}, I4 {8093:12}, I5 {3:11, 5:11, 541:12}; executed recovery/phase layers need only 56.5 bits (‖F‖₁=2^54.20) |
| KS-1a-i | Kiltz §18: Lemma 18.1, frame coherence (18.1)–(18.4) | **PASS — no GAP** | (18.1)⇒τ_t(t)=c²; (18.3) iteration and (18.2) exponents correct; (18.4) is the (3.1) frame on the enlarged list (Z_i,t); verified symbolically and in a theta-group model N=L^{ℓ²} (d=25,9) with genuinely nontrivial c, τ_t (|c−1|≤0.70, |τ_t(t)−1|≤1.04); §18.1, §18.3 PASS; "frames=1 w.l.o.g." is not literal for Lemma 18.1 (c=τ_t=1 falsifies (18.2)) but justified for F6's K8/K9 scalar identities; OCR caveat: (18.2) is c^{j²}⊗τ_t(z)^j |
| KS-1a-ii | Kiltz §23 (23.1–23.5) + mod-p reduction of Prop 17.1 | **PASS — no blocking gap** | 23.1: a₀²+b₀²=−1 makes e₁,e₂,d₁,d₂ symplectic and V_X isotropic; ℓ≡3 mod 4 doubling loop reimplemented (N(z)=1, z_new²=z); 23.2: (23.1) exact, (23.2) is (3.1) on the 4-column list, (23.4) exponent identity; 23.3 descent; 23.4 auxiliary torsion (rank (m²−1)²); 23.5: log₂D_*/X_n≤0.05, T+D_*T+D_*²=2^{(2+o(1))X_n}; mod-p reduction of Prop 17.1 SOUND (distinct characters + nonzero translates, ℓ≠p) |
| KS-1b | §4–§15 audit + §15 grid | **algebra PASS (69/69); G1 RETRACTED (false positive); G2 recharacterised — not a gap in Kiltz, a B2 undercount** | G1 retracted: §19 pulls back by [ℓ] to the principal polarization L_E^{⊠4}; both Thm 3.2 calls are level 4 (b=256, δ=6144). G2: not an asymptotic gap (M=|ℬ|+b+1 absolute, (D1+M)^M=2^{O(√n)}), but B2's explicit table is wrong: |ℬ| ≥ 7.14e64 (per-factor basis; log₂ 215.4) or 4.41e208 literal (log₂ 693.1) once the §5.2–§5.3 triple-sum tensor R_triple=4¹²·132500⁴≈5.17e27 is included; log₂(#unknowns) ≈ 10^67–10^170 bits; §15 is executed at runtime. §15 grid arithmetic reproduces (67,339 primes, 39,964,624 bits, 99.9575% of B2's total); four further terms B2 omits: markings 2^{4031}, m₀-grid 2^{504}, §7.1 search 2^{8,920}, K₀≈2^{1844} |
| KS-2 | can S_V(Z) be evaluated directly in F_q or Z_p without nodal degeneration and the 2^564-bit CRT? | **BLOCKED as a route to sub-ℓ² cost; statement layer clean** | neither device occurs in §16–§21; direct evaluation needs P̃∈E[ℓ²] with [ℓ]P̃=P, non-rational in general (0 of 169 abstract lifts are F_157-rational; 6/32 toy curves with (Z/ℓ)² torsion have zero rational lifts); §16–§21 is algebraic; the algorithm avoids P̃ only through Lemma 23.1 on the product (19.1) |
| BG-S1 | does Kiltz's actual Q inherit F2's |det B| blow-up, or have exploitable structure? | **F2's |det(2B)| blow-up kill criterion RESTORED; "no shortcut" stands** | structure: S′ = H − h1ᵀ − 1hᵀ + 2diag(d), H_ij=h(c_i+c_j) (not Hankel — geometric place values; rank H=m−d+1 from the d−1 duplicate place values); diagonal is pure gauge; true Poisson ratio |det(2B)|=2^m|det B|: generic mean 0.179 (m=8) → 63.6 (m=32) → 1.87e6 (m=48); Kiltz's Q 0.124, 0.095, 0.135, 0.537 at m=8,12,16,22 (blow-up near m≈25–30); constant 12e (Wigner σ²=1/12), not 48e; inside §13–§14 Lemma 2.1 runs mod an auxiliary prime at a Kronecker node on polynomial lifts |
| BG-S2 | can the zero test on S_V(Z) be done with far less than M≈5.9e5 bits? | **KILLED as a precision lever** | exact grid factorization S_V(z/r)=±ℓ²∏θ₁(ℓ(Mz)_i/r | iℓt); min_nz/max_nz → (sin(π/r)/cos(π/2r))⁴ = 0.14590 (r=5), independent of ℓ,τ; F6's 40-order separation is a small-ℓ artifact (2^{−0.906·2^256} at ℓ=2^256); M_min = (πt/ln2)ℓ+O(1) bits → 2^254–2^255 at n=259 vs M=2^19.17: Ω(ℓ)=2^{Ω(n)}; at Im τ=c/ℓ (c≈0.40) M_min is ℓ-independent (2.17 bits r=5; 4.29 r=7; 6.98 r=11) but the sum still has ℓ²=2^512 terms and M is dominated by W≈2^588,407; nonzero grid values are p-adic units, v_p∈{0,∞} (mod-p zero test exact with O(log p) bits); MC exponential at fixed τ, N=Θ(ℓ²) at optimal τ; caveat: τ'=ic/ℓ is not SL₂(ℤ)-equivalent to i (Γ₀(ℓ) forces Im τ' ≤ 1/(ℓ² Im τ)) |
| BG-E | #SAT → BoxGauss lower bound with d=Θ(n/log log L), or unconditional (log L)^{Ω(d)} | **no reduction; no unconditional bound; algebraic routes no-go** | barrier arithmetic confirmed (d*=n/log₂U: Θ(n/log log n) at L=poly(n), Θ(n/log n) at L=2^{Θ(n)}); affine/digit maps rank ≤ d vs phase rank Ω(n); new one-quaternary-coordinate CCZ gadget: Σ_{y=0}^3 e^{iπq(y,x)/4}=2e^{iπ/4}(−1)^{x₁x₂x₃}, q=y²+y(3x₁+4x₂+4x₃)+7x₁+4x₂+4x₃+6x₁x₂+6x₁x₃ mod 8 (hits only at N=8,L=4, 384 tuples), d≈19n vs 37n; trace identity verified ≤2.1e−15; unconditional bound implies FP≠#P |
| CP-1 | §5 enumeration gap of transfer.md (ℓ≥3.3e6, g_*≈10^22) | **GAP — verification/feasibility, not counting** | ℓ=3322441, s=106, Q=3^106≈3.76e50 (log₂=168.01), g_*=4.88e22, R_*=5.10e23, inequality holds ×49.6; #C(k)=Q+1+O(g_*√Q)≈3.76e50, NOT of order g_* (g_* is the genus bound only); cost polynomial with absolute exponent (Q⁵N²|GL₂|=(p^amNH)^{50.0} at minimal row, ≤168 uniformly); vacuous: 5-bit input, 2^934 candidates, no smaller instance |
| IX-1 | m=3 index-calculus bridge: quadratic-phase box sum over the lifted region | **KILLED — kill stands (Θ(B²), not Θ(p))** | S₃ quadratic part rank 1: (x₃e₁−e₂)²; disc_{x₂}S₃=16f(x₁)f(x_R) ⇒ curve membership is redundant (0 off-curve triples of 4465/61260/63180 at p=101,1009); squareness costs Θ(B²) frequencies (K_75=0.404q, K_90=0.613q; exact encoding needs q=Θ(B²)); region is not a box (rank 2B, fooling set 2B−1); zero detection needs Θ(B²) frequencies (unbiased estimator reaches err<0.5 at K=2M=98=0.024p; deterministic K=M+1 by Newton identities); single T₁ has no signal (AUC 0.45–0.51, |ρ|≤0.03); m=4 not quadratic |
| NT-1 | do Zhang P1 or Kiltz accelerate STNFS descent/relations on BN254/BLS12-381? | **no improvement** | Zhang P1 Thm 1.1 at n=12: 2^1059.8 on BN254 F_{p^12} (+964.4 bits), 2^1325.8 BLS12-381; Kiltz headline 2^86.98 is inside 2^68–2^95 but suppresses D_*: with rule (2.1) 2^108.03 (+12.6), with explicit D_* ≥2^508.74 (B2 §5) / ≥2^1046.6 (F7 §1.4); descent is only 8.5% of the 2^95.43 ledger, a free descent saves 0.128 bits; relation collection 83.4%; bar for "yes": c≤2.19 at F_p, c≤0.52 at F_{p^12} (P1 c=4.899, Kiltz c=2) |

## 2. What wave 8 says

- **The Kiltz pipeline is now instantiated end to end at n=16** (KS-0): the
  schedule reproduces B2's n=259 chain exactly, six prime-order instances pass
  the plane/lattice/recovery checks, and the phase matrix Q is an explicit
  12×12 object (corrected ranks 10–12; 12 at the node primes). The executed
  layers need only 56.5 bits; the gap to the scheduled 179k bits is the
  unexecuted §4–§15 interpolation and the 2^{14r} Gaussian sum. n=16 is not
  computationally toy (k=8, r=148).
- **The §4–§15 algebra is audited clean (69/69)** (KS-1b). No surviving gap
  in Kiltz. What the audit did find is a correction to B2's explicit D_*
  table: §9's "≤D_* monomials" entry is wrong because the §5.2–§5.3
  triple-sum tensor (R_triple = 4¹²·132500⁴ ≈ 5.17e27) contributes
  |ℬ| ≥ 7.14e64 per-factor or 4.41e208 literally, so the literal
  interpolation system has log₂(#unknowns) ≈ 10^67–10^170 bits (still
  2^{O(√n)} asymptotically), and §15 is executed at runtime. B2's 16,991-bit
  core is an undercount.
- **The skeleton is clean but the direct-evaluation route is blocked** (KS-2):
  §16–§21 is purely algebraic; nodal degeneration and the 2^564-bit CRT live
  only in §12–§15 and Lemma 2.1. Direct F_q/Z_p evaluation would need a
  non-rational lift P̃∈E[ℓ²] (0/169 rational on F6's curve).
- **Kiltz's Q has no exploitable structure and the |det(2B)| blow-up stands**
  (BG-S1): the Poisson ratio is |det(2B)| = 2^m|det B| (not |det B|); with it,
  Kiltz's structured Q blows up around m ≈ 25–30 (0.124, 0.095, 0.135, 0.537
  at m=8,12,16,22), asymptotic constant 12e. F2's kill criterion is restored.
  The form is H + rank-2 + diagonal with H_ij = h(c_i+c_j) (not Hankel).
- **Precision is not a lever** (BG-S2): the zero test needs Ω(ℓ)=2^{Ω(n)}
  bits at any fixed τ; conditioning can be made O(log r) only by degenerating
  the torus, which leaves the ℓ²-sum and the 2^588,407-bit rational-weight
  product untouched. The p-adic test is already the paper's special-fibre test.
- **The BoxGauss lower bound remains open but the algebraic routes are dead**
  (BG-E): no reduction, no unconditional bound; the new quaternary CCZ gadget
  cuts d≈37n to d≈19n but not to n/log log n.
- **The analytic m=3 index-calculus bridge is closed** (IX-1): curve
  membership is implied by S₃=0; squareness costs Θ(B²) frequencies; zero
  detection costs Θ(B²) (not Θ(p)); a single quadratic-phase sum has no signal.
- **No pairing-curve acceleration** (NT-1): Zhang P1 is +964 bits on BN254's
  F_{p^12}; Kiltz's headline is inside the range only after suppressing D_*.
- **CP-1**: the §5 enumeration is finite, complete and polynomial-cost, but
  vacuous (5-bit input, 2^934 candidates) — and #C(k)≈Q, not ≈g_*.
- **§18 and §23 PASS** (KS-1a-i, KS-1a-ii): Lemma 18.1 quadratic transport and
  the frames (18.1)–(18.4) hold with genuinely nontrivial c, τ_t (verified in a
  theta-group model at d=25,9); "frames = 1 w.l.o.g." is not literal for Lemma
  18.1 but is justified for F6's scalar identities; §23.1–§23.5 all check;
  the mod-p reduction of Prop 17.1 is sound. No blocking gap.

## 3. Closed by wave 8

- BG-S2 (zero-test precision as a lever on M or the k=8/r=429 tower).
- IX-1 (the analytic m=3 index-calculus bridge).
- NT-1 (pairing curves, BN254/BLS12-381).
- KS-2 (direct F_q/Z_p evaluation of S_V(Z) without nodal degeneration/CRT).
- BG-S1 (the multivariate Poisson/Hiary route: |det(2B)| blow-up, F2's kill
  criterion restored).
- CP-1 (as a counting gap; it is a verification gap only).

## 4. Still open after wave 8

- BG-E: the #SAT → BoxGauss lower bound at d=Θ(n/log log L), still open.
- KS-0's unexecuted §4–§15 interpolation and the actual S_V(Z) Gaussian sum.
- The explicit D_* table (B2) needs redoing with the triple-sum tensor
  (log₂ #unknowns ≈ 10^67–10^170 bits); the asymptotic 2^{O(√n)} is unaffected.

## 5. Files

- `KS0-toy-kiltz/report.md` — n=16 solver, Q (corrected), instances.
- `KS1b-kiltz-ag/report.md` — §4–§15 audit, G1 retracted, G2 recharacterised.
- `KS2-skeleton/report.md` — skeleton, direct-evaluation obstruction.
- `BGS1-q-structure/report.md` — Q structure, |det(2B)| blow-up restored.
- `BGS2-zero-testing/report.md` — precision kill.
- `BGE-lower-bound/report.md` — no reduction, CCZ gadget.
- `CP1-transfer/report.md` — §5 enumeration.
- `IX1-s3-boxsum/report.md` — m=3 bridge kill.
- `NT1-pairing-curves/report.md` — STNFS verdict.
- `KS1a-kiltz-frames/report.md` (KS-1a-i, §18), `report_23.md` (KS-1a-ii, §23).
