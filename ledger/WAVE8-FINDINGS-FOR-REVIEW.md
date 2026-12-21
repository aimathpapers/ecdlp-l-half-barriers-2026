# Wave 8 — findings for external review (corrected 2026-12-21)

**Purpose of this file.** A self-contained packet for another model to check:
what wave 8 found, how strong each claim is, where the evidence is, and which
specific steps are worth attacking.

**Status.** This is the **post-audit** version. An independent audit of
2026-12-21 re-read the primary text and the scripts and corrected several
wave-8 verdicts; those corrections are folded into the findings below (not
carried as a banner). The audit itself was spot-checked: Kiltz §19's pullback
language, the IX-1 estimator bug, the KS-0 phase.py bugs, and the 2^m factor
in |det(2B)| were re-verified from source before rewriting.

**Provenance caveat.** Most of the numbers are the output of subagents in a
fan-out; the orchestrator has read the reports and re-run only the checks
named above. Each report's own labels are used: VERIFIED = computed by a
script in the same directory; DERIVED = argument written out in the report;
CONDITIONAL = depends on a stated assumption; ASSUMED = cited result not
checked.

---

## 1. The corpus in one paragraph

The folder `Astra_Developments/` audits two December-2026 ECDLP preprints:
Zhang `2612.02490v1` (deterministic L[1/2, √12] ECDLP, with a machine-checked
∃c version) and Kiltz `2612.03048v1` (L[1/2, 2]), plus a supplement of research
notes claiming sub-L[1/2] bounds on sparse subfamilies of curves. Eight waves
of subagent audit (57 runs) have examined the proofs numerically and
symbolically. Wave 8 was the "extend / attack" wave: ten tasks — KS-0, KS-1a
(split into KS-1a-i and KS-1a-ii), KS-1b, KS-2, BG-S1, BG-S2, BG-E, CP-1, IX-1,
NT-1.

---

## 2. Headline findings, ranked

### F1. Kiltz §4–§15: algebra audited clean; B2's explicit D_* table is wrong (KS-1b, corrected)

Status: **algebra PASS 69/69** (script checks across `algebra.py`, `nodal.py`,
`grid15.py`); no surviving gap in Kiltz. One substantive finding remains: a
correction to **B2's explicit constant**, much larger than previously
reported.

- **G1 (level mismatch) — RETRACTED, false positive.** Kiltz §19 does not
  apply Thm 3.2 to a level-ℓ² bundle. It applies it to the product principal
  section on E⁴ with offset `[ℓ]Z(a) + kvP` — a pullback by [ℓ] of the
  principal polarization `L_E^{⊠4}` — and both calls are principal, level 4,
  `b = 256`, `δ = 6144` (`kiltz_layout.txt` 1729–1731, 1790–1793, 1810–1811,
  1846–1848). The "level ℓ²" reading came from a pdftotext flattening
  (calligraphic ℒ vs L). Kiltz's L[1/2,2] is untouched.
- **G2 (§9's "at most D_* monomials") — real, but not an asymptotic gap.**
  The unknown vector of (15.1) has one entry per monomial of degree ≤ D1 in
  `B, ω, ξ`, where `B` is the structural list of §8.1. Since `M = |B|+b+1` is
  an absolute constant and `D1 = 2^{O(√n)}`, `(D1+M)^M = 2^{O(√n)} = D_*` —
  asymptotically fine. What is wrong is the **explicit** count that B2
  charged at 557.4 bits: with the §5.2–§5.3 triple-sum tensor
  (`R_triple = 4¹²·132500⁴ ≈ 5.17e27`) included,
  `|B| ≥ 7.14×10^64` (log₂ 215.4) in the per-factor basis, or `4.41×10^208`
  (log₂ 693.1) literally per coordinate monomial, so
  `log₂(#unknowns) ≈ 10^67–10^170` bits.
- **§15 is executed at runtime** (not avoidable): §13–§14 works only on the
  formal nodal degeneration over ℂ; the algorithm runs the §15 grid + HNF
  solve to get `R^∘ ∈ ℤ[B,ω,ξ]` for the input.
- **Consequence for B2.** B2's 16,991-bit core is an undercount; its "§15 grid
  is 99.96 % of the literal bound" is an artefact of charging monomials 557
  bits. Four further terms B2 omits: markings 2^{4031}, m0-grid 2^{504}, §7.1
  search 2^{8,920}, K0 ≈ 2^{1844}.

**What would refute F1:** a smaller per-factor basis or a proof that the
triple-sum tensor's monomials are not independent unknowns; or a reading of
§8.1 where |B| is not the coefficient list.

### F2. The |det(2B)| blow-up stands — F2's kill criterion restored (BG-S1, corrected)

Status: **correction of a wave-8 correction**; the multivariate Poisson/Hiary
route is dead again.

- The true one-step Poisson ratio is `|det(2B)| = 2^m |det B|`, not `|det B|`
  (1-D analogue: `Σ_{k≤K} e(bk²)` has dual length 2|b|K). F2's null model
  sampled `A/N` with entries in [0,1) — the off-diagonal marginals of `2B` —
  and BG-S1 fixed only the marginals while keeping F2's missing 2^m.
- With the true ratio: generic median 0.179 (m=8) → 63.6 (m=32) → 1.87×10^6
  (m=48); Kiltz's structured Q: 0.124, 0.095, 0.135, 0.537 at m=8,12,16,22 —
  blowing up around m ≈ 25–30. Asymptotic constant 12e (Wigner, σ² = 1/12),
  not 48e.
- Structure of Q: `S′ = H − h1ᵀ − 1hᵀ + 2diag(d)` with `H_ij = h(c_i+c_j)`.
  H is **not** Hankel (place values are geometric; antidiagonals disagree);
  `rank H = m−d+1` comes from the d−1 duplicate place values; the diagonal is
  pure gauge. Inside §13–§14, Lemma 2.1 runs mod an auxiliary prime at a
  Kronecker node on polynomial lifts `b_i(ξ₀)`, `b_ij(ξ₀)`, not on a 1-D
  elliptic net mod p — so the real phase matrix has even less structure.

**What would refute F2:** a Kiltz-specific structure that survives the true
normalisation (e.g. a transformation of Q outside the tested gauge group).

### F3. Zero-test precision is not a lever (BG-S2) — KILLED

- Exact grid factorization (verified to 50 digits; matches Kiltz §20.3):
  `S_V(z/r) = ±ℓ² ∏_i θ₁(ℓ(Mz)_i/r | iℓt)`; zeros exact.
- Separation `min_nz/max_nz → (sin(π/r)/cos(π/(2r)))^4 = 0.14590` (r = 5),
  independent of ℓ, τ. F6's 40-order separation is a small-ℓ artifact: at
  ℓ = 2^256 it is `2^{−0.906·2^256}` (t = 0.2) to `2^{−4.53·2^256}` (t = 1).
- Minimum precision at fixed τ = it: `M_min = (πt/ln2)ℓ + O(1)` bits (slope
  4.53236t verified for ℓ = 13…1021, r = 5) → 2^254–2^255 bits at n = 259 vs
  M = 2^19.17: `M_min = Ω(ℓ) = 2^{Ω(n)}` → kill.
- τ-degeneration (`Im τ = c/ℓ`, c ≈ 0.40) makes M_min ℓ-independent (2.17 bits
  r = 5; 4.29 r = 7; 6.98 r = 11), but the direct sum still has ℓ² = 2^512
  terms and M is dominated by the rational-weight product W ≈ 2^588,407
  (B2 §3.5); k = 8 / r = 429 untouched. Caveat: τ' = ic/ℓ is not
  SL₂(ℤ)-equivalent to i; a γ preserving ⟨P⟩ = ⟨1/ℓ⟩ lies in Γ₀(ℓ) and forces
  Im τ' ≤ 1/(ℓ² Im τ) — this only strengthens the kill.
- p-adic: nonzero grid values are p-adic units, `v_p(S_V) ∈ {0,∞}`; mod-p
  evaluation is an exact zero test with O(log p) bits (DERIVED; cyclotomic
  factor verified exhaustively mod p for r = 5,7,11,13, 0/46,228 errors).
  ℓ-adic is useless: rank(M mod ℓ) = 2 and an explicit ℓ² scalar.
- Monte Carlo: `log₂N = 2M_min + 2log₂(1+CV²) + O(1)` (verified < 1.5 bits);
  exponential at fixed τ; at optimal τ CV ≈ 0.64–0.85ℓ so N = Θ(ℓ²).

**What would refute F3:** a zero test that does not resolve the full
separation (e.g. a different algebraic criterion than "value ≠ 0"), or a
non-trivial use of the τ-degeneration that also reduces the ℓ²-sum.

### F4. The analytic m = 3 index-calculus bridge is closed (IX-1) — KILLED

- `S₃` is biquadratic in (x₁,x₂) but quadratic in (e₁,e₂) = (x₁+x₂, x₁x₂);
  quadratic part **rank 1**: `(x₃e₁ − e₂)²`. With `u = x₃e₁ − e₂`,
  `S₃ = u² + (4x₃²+2A)u − 4f(x₃)e₁ + (A² − 4B_crv x₃)`.
- Curve membership is redundant: `disc_{x₂} S₃ = 16 f(x₁) f(x_R)`; for
  `f(x_R) ≠ 0`, `S₃ = 0` forces `x₁, x₂ ∈ E` (0 off-curve triples over
  4465/61260/63180 triples at p = 101, 1009).
- Squareness costs Θ(B²) quadratic-phase frequencies: DFT of `1_{n=□}` on
  Z/q, q > 8B², is flat (K_75 = 0.404q, K_90 = 0.613q for B = 8…128); exact
  encoding needs all q = Θ(B²) = Θ(p^{2/3}).
- The region is not a box: exact image of [0,B]² has (B+1)(B+2)/2 points;
  box+squareness has (B+1)² (ratio → 2, explicit spurious witnesses); region
  indicator rectangle rank 2B, fooling set 2B−1. No coordinates give box
  region + quadratic phase.
- Zero detection costs Θ(B²), not Θ(p) (a 1/p-vs-1/K normalisation bug in
  exp6): the unbiased estimator `N̂_K = (1/K)Σ_{t<K} T(t)` reaches error < 0.5
  at K = 2M = 98 = 0.024p; deterministically K = M+1 via Newton identities.
  The route stays closed because Θ(B²) ≫ O(B).
- Single quadratic-phase sum T₁ has no signal (AUC 0.45–0.51, |ρ| ≤ 0.03 at
  p = 4099, 32771, 262147).
- m = 4: S₄ has degree 4 in each x_i (not quadratic in e₁,e₂,e₃); split-set
  density ~ 1/(54B³).

**What would refute F4:** a non-analytic way to use S₃ (e.g. sparse
polynomial system solving with the quadratic form), or an encoding not tested
(the report's list of coordinates is finite: (x₁,x₂), (e₁,e₂), (e₁,s)).

### F5. Direct F_q / Z_p evaluation of S_V(Z) is blocked (KS-2)

- Neither nodal degeneration nor the 2^564-bit auxiliary-prime CRT occurs in
  §16–§21 (they live in §12–§15 and Lemma 2.1 / App. B.2; §20 reproves (17.3)
  analytically with no degeneration). Statement layer clean.
- Direct evaluation would need `P̃ ∈ E[ℓ²]` with `[ℓ]P̃ = P`, non-rational in
  general (degree ℓ or ≤ ℓ²): on F6's curve E: y² = x³ + 15 / F_157,
  P = (1,4), 0 of 169 abstract lifts are F_157-rational (π = 1 + 13M, det M = 1
  → degree 13 = ℓ); 6/32 toy curves with (Z/ℓ)² torsion have zero rational
  lifts. The algorithm avoids P̃ only through Lemma 23.1 on the product (19.1).

**What would refute F5:** a rational section of the relevant bundle over F_q
(or a way to average over the Galois orbit of lifts that recovers S_V).

### F6. The Kiltz pipeline is instantiated at n = 16 (KS-0)

- Schedule: M = 179,116.34 bits, k = 8, r = 148 (s = 12, m = 8, 2mk = 128),
  B2 core log₂D_* = 5,962.1 bits, full 15,429,783 bits, leading term 16.175
  bits, structural lower bound 148.9 bits. B2's n = 259 chain reproduced
  exactly (16,990.7 bits, k = 8, r = 429).
- 6 instances (13-bit ℓ; ℓ ≡ 1,3 mod 4; h = 1,2): I0–I2 Q ∈ ⟨P⟩, I3–I5
  Q ∉ ⟨P⟩; §23.1 plane (a0,b0), §16 lattice M (exactly 8 norm-ℓ vectors,
  MMᵀ = ℓI₄, det = ±ℓ², rank mod ℓ = 2), §21 recovery all pass.
- Phase matrix Q: two bugs in phase.py were found and fixed (off-diagonal
  `κ_ij − κ_i − κ_j`, not `κ_ij − 2κ_i − 2κ_j`; rank of `U + Uᵀ`, not the
  upper-triangular U). `phase.py` and `phase_full.py` were re-run and
  `phase_full.json` regenerated. Corrected ranks of Q: I0 {31:12, 131:12},
  I1 {3:11, 17:12, 79:12}, I2 {3:10, 13:11, 53:12}, I3 {3:10, 19:12, 71:12},
  I4 {8093:12}, I5 {3:11, 5:11, 541:12} (U13: +1 each). The matrix printed
  in §5.3 of the report is the old one.
- Executed recovery/phase layers need max 56.5 bits (CRT product; ‖F‖₁ =
  2^54.20) vs scheduled M = 179k and B2 core 5,962 bits; the gap is the
  unexecuted §4–§15 interpolation and the 2^{14r} = 2^{2,072} Gaussian sum.
- Gaps: n = 16 is not computationally toy (k = 8, r = 148); Q ∉ ⟨P⟩ needs
  cofactor h > 1; §6.1 unit test admits trivial constant ω; ℓ ≡ 1 mod 4 makes
  (a·b)/ℓ vanish with natural lifts.

**What would refute F6:** an arithmetic error in the schedule, or an instance
that passes the plane/lattice checks but fails §21 recovery (none did).

### F7. BoxGauss lower bound: no reduction, no unconditional bound; new CCZ gadget (BG-E)

- No #3SAT → BoxGauss reduction at d = Θ(n/log log L); no unconditional
  (log L)^{Ω(d)} bound; barrier arithmetic confirmed (d* = n/log₂U gives
  Θ(n/log log n) at L = poly(n), Θ(n/log n) at L = 2^{Θ(n)}; both at the
  #ETH boundary).
- Linear/digit encodings ruled out: affine pullbacks rank ≤ d vs Bu–Koh/
  Montanaro phase rank Ω(n) (CCZ gadget rank 6/7; random sparse forms rank
  n−o(n)). Digit class tiny (256 vs 4^11 at d = 2,k = 2,N = 4).
- New one-quaternary-coordinate CCZ gadget:
  `Σ_{y=0}^3 e^{iπq(y,x)/4} = 2e^{iπ/4}(−1)^{x₁x₂x₃}`,
  `q = y² + y(3x₁+4x₂+4x₃) + 7x₁+4x₂+4x₃+6x₁x₂+6x₁x₃ mod 8`.
  Exhaustive search N ∈ {4,5,7,8}, L ≤ 8 finds hits only at N = 8, L = 4
  (384 tuples). Replaces 7 Boolean ancillas per CCZ by one quaternary
  coordinate → d ≈ 19n instead of 37n, but not n/log log n. (Independently
  verified to 3.1e−16.)
- Trace identity `Tr(S) = N·#{x∈B: Q(x)≡0 mod N} − |B|` verified ≤ 2.1e−15
  (N = 5,7). Generic incomplete sums are high-degree cyclotomic numbers
  (degrees 4,6,10 for 1+ζ_N at N = 5,7,11); complete periods are degree-2
  Gauss sums and poly-time.

**What would refute F7:** a gadget with d = o(n) (the search was finite), or a
non-algebraic reduction.

### F8. No pairing-curve acceleration (NT-1)

- Zhang P1 Thm 1.1 at n = 12: 2^1059.8 on BN254's F_{p^12} (+964.4 bits over
  the ledger), 2^1325.8 on BLS12-381; on F_p 2^262.1.
- Kiltz's headline 2^86.98 is inside 2^68–2^95 only after suppressing D_*:
  with rule (2.1) 2^108.03 (+12.6 bits); with explicit D_* ≥ 2^508.74
  (B2 §5), ≥ 2^1046.6 (F7 §1.4).
- Descent is 8.5 % of the 2^95.43 Ir ledger (BLS12: 7.1 % of 2^120.36); a free
  descent saves 0.128 bits; relation collection is 83.4 %.
- Bar for "yes": c ≤ 2.19 at F_p, c ≤ 0.52 at F_{p^12} (P1 c = 4.899, Kiltz
  c = 2). 30/30 checks pass.

### F9. transfer.md §5 enumeration: verification gap only (CP-1)

- ℓ = 3322441, s = 106, Q = 3^106 ≈ 3.76×10^50 (log₂ = 168.01),
  g_* = 4.88×10^22, R_* = 5.10×10^23; inequality holds ×49.6.
- **Premise correction:** #C(k) = Q + 1 + O(g_*√Q) ≈ 3.76×10^50, **not** of
  order g_* — g_* is the genus bound only.
- Cost polynomial with absolute exponent (Q⁵N²|GL₂| = (p^a mNH)^{50.0} at the
  minimal row, ≤ 168 uniformly); vacuous: 5-bit input, 2^934 candidates, no
  smaller instance exists.

### F10. Kiltz §18 and §23 PASS; "frames = 1" is not literal (KS-1a-i/ii)

- §18.1, §18.2 Lemma 18.1 (quadratic transport), §18.3 PASS; verified
  symbolically and in a theta-group model (d = 25, 9) with genuinely
  nontrivial c, τ_t (|c−1| ≤ 0.70, |τ_t(t)−1| ≤ 1.04), plus the §17.1 lift A.
- "frames = 1 w.l.o.g." is not literal for Lemma 18.1 (setting c = τ_t = 1
  falsifies (18.2) and conflicts with c² = τ_t(t)); it is justified only for
  F6's K8/K9 scalar identities. OCR caveat: (18.2) is `c^{j²}⊗τ_t(z)^j`.
- §23.1–§23.5 PASS (a0²+b0² = −1 makes e₁,e₂,d₁,d₂ symplectic and V_X
  isotropic; log₂D_*/X_n ≤ 0.05; T + D_*T + D_*² = 2^{(2+o(1))X_n}); mod-p
  reduction of Prop 17.1 SOUND. (The "two slips in (23.3)" once reported here
  are false positives and are retracted.)

---

## 3. What is closed (do not re-spend effort)

| route | verdict |
|---|---|
| BG-S2 — zero-test precision as a lever on M | KILLED (M_min = Ω(ℓ)) |
| IX-1 — analytic m = 3 index-calculus bridge | KILLED (Θ(B²) frequencies) |
| NT-1 — Zhang/Kiltz on BN254, BLS12-381 | no improvement |
| KS-2 — direct F_q/Z_p evaluation without nodal degeneration/CRT | BLOCKED |
| BG-S1 — multivariate Poisson/Hiary on BoxGauss | KILLED (|det(2B)| blow-up; F2's kill criterion restored) |
| CP-1 — §5 enumeration as a counting gap | verification gap only |

## 4. Questions for the reviewer

1. **F1/G2.** Is `|B| ≥ 7.14×10^64` (per-factor basis) the right count once
   the §5.2–§5.3 triple-sum tensor is included — and is `4.41×10^208` the right
   literal count? Is the per-factor basis the right one to charge?
2. **F2.** Is `|det(2B)| = 2^m|det B|` the right one-step Poisson ratio (check
   against the 1-D Hiary normalisation)? Does Kiltz's structured Q really blow
   up near m ≈ 25–30?
3. **F3.** Is `M_min = (πt/ln2)ℓ + O(1)` correct? Does the p-adic unit
   argument really give an exact zero test with O(log p) bits?
4. **F4.** Is the Fourier flatness of `1_{n=□}` (K_75 = 0.404q) right? Is
   Θ(B²) the true zero-detection cost (unbiased estimator, Newton identities)?
   Is there an encoding not in the report's list?
5. **F5.** Is the count "0 of 169 abstract lifts are F_157-rational" right,
   and does it generalise? Is Lemma 23.1 on the product (19.1) the only
   avoidance of P̃?
6. **F6.** Check the n = 16 schedule arithmetic (M = 179,116.34 bits, k = 8,
   r = 148) and the corrected phase-matrix ranks.
7. **F7.** Verify the CCZ gadget identity at N = 8, L = 4 and whether a
   d = o(n) gadget exists (search was finite: N ≤ 64, L ≤ 32 for the
   injective variant).
8. **F9.** Is #C(k) = Q + 1 + O(g_*√Q) with Q = 3^106 the right count, and is
   the "g_* is the genus bound only" correction right?

## 5. Where the evidence is

All under `Astra_Developments/explorations/`:

| id | report | scripts / outputs |
|---|---|---|
| KS-0 | `KS0-toy-kiltz/report.md` | 18 scripts, `instances_run.json`, `phase_full.json` (regenerated), `run_all.sh` |
| KS-1a-i | `KS1a-kiltz-frames/report.md` | `check_frames.py`, `run.log` |
| KS-1a-ii | `KS1a-kiltz-frames/report_23.md` | `plane_check.py`, `sums_check.py` (+ `.json`) |
| KS-1b | `KS1b-kiltz-ag/report.md` | `algebra.py` (35/35), `nodal.py` (34/34), `grid15.py` |
| KS-2 | `KS2-skeleton/report.md` | `ks2_cite_check.py`, `ks2_numbers.py`, `ks2_lift_obstruction.py` |
| BG-S1 | `BGS1-q-structure/report.md` | `kiltz_phase.py`, `det_scan.py`, `matched_m.py`, `baselines.py`, `structure_tests.py` |
| BG-S2 | `BGS2-zero-testing/report.md` | 12 scripts, `scan_full.csv` |
| BG-E | `BGE-lower-bound/report.md` | `barrier.py`, `digit_map.py`, `ccz_gadget.py`, `gadget_search.py`, `field_check.py`, `gadget_count.py` |
| CP-1 | `CP1-transfer/report.md` | `cp1_enum.py`, `cp1_bases.py`, `cp1_enum_out.json` |
| IX-1 | `IX1-s3-boxsum/report.md` | `exp1_algebra.py` … `exp8_partial_detection.py`, `check_equivalence.py` |
| NT-1 | `NT1-pairing-curves/report.md` | `costs.py`, `checks.py` (30 PASS) |

Synthesis: `explorations/WAVE8-SYNTHESIS.md` (corrected). Ledger:
`explorations/README.md` (wave-8 table). Consolidated findings:
`explorations/FINDINGS.md` (F10).

## 6. What the reviewer should not assume

- That any number has been independently re-derived: "VERIFIED" means a script
  in that directory printed it. (Only the audit's own corrections were
  spot-checked: G1, the IX-1 estimator, the KS-0 phase.py bugs, the 2^m
  factor.)
- That the subagents' readings of Kiltz's line numbers are correct: the text
  used is `B5-glv-kiltz/kiltz.txt` (a pdftotext extraction; the KS-1a-i report
  flags one OCR superscript error at line 1701).
- That the audit's corrections are final: they are claims to check too.
