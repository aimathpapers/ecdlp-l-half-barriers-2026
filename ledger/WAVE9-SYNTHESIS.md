# Wave-9 synthesis (BG-L, BG-FUSE, BG-TN, KS-SPINE, QR-1, NT-2, NT-3, CP-2)

**Date:** 2026-12-21 · **corrected 2026-12-21 (independent review)** ·
**Inputs:** `BGL-trace-lower/`, `BGF-fusion/`, `BGTN-tensor/`, `KSS-spine/`,
`QR1-quasirh/`, `NT2-binary/`, `NT3-classgroups/`, `CP2-lift/`

BG-L failed its first attempt (output-token exhaustion, skeleton only) and was
re-dispatched as a one-question task; the retry completed. The other seven
completed first time.

**Corrections from the independent review (folded in below):** CP-2's §3
"discrepancy" was a bug in `cp2_bounded.py` — transfer.md §8 matches 8/8 after
the fix (verified by re-run); KS-SPINE's Call-1 analysis had a fourth-power
bug and a wrong Ω(ℓ³) claim — Call 1 is reducible to 1-D Tate, Call 2 stands
as the obstruction; BG-TN's exponent-vs-cost ratio typo fixed.

---

## 1. Verdicts

| id | question | verdict | the number |
|---|---|---|---|
| BG-L | does the trace identity give a native integer-box reduction #SubsetSum/#Knapsack → counting zeros of a quadratic form mod N in a box [0,L)^d? | **NO-GO for the compressed target; only the trivial d = n reduction** | BoxGauss computes Z = #{x∈B: Q(x)≡0 mod N} (prime N; Möbius for composite, verified); Q(x)=(a·x−t)² at d=n, L=2 reproduces #SubsetSum but lands in the known L=2 regime; for d<n the digit route is blocked (bit_i(y) not quadratic; degree-2 forms vanishing on {0,1}^d are only penalties) and d log log L = o(n) is impossible under #ETH; boundary d=Θ(n/log log L) open; trace identity verified to 9.7e-15 over 200 instances |
| BG-FUSE | fuse the frequency loop and the lattice sum into one lattice Gaussian sum in rank s+2d at n=16 | **FUSION FAILS (kill criterion met)** | toy n=16/n=32: table-frequency loop reproduces the direct sum to 1.2e-14 / 2.2e-15; fused phase Φ=Q+bJ(z)/L′ is **cubic** (Δ_bΔ_v²Φ=2/L′=1/67,848 at n=16); support {J≡j₀ mod L′} is a non-lattice quadric (closure fails; Θ(L′^{s−1}) cosets, 2^187.6 vs L′=2^17.05); finite-group mismatch removable (Gaussian window, e^{−π/δ′}), cubic phase not; control: linear invariant fuses fine; fusion would have saved 2log₂Y=8.175 leading bits and N_f (5.0% of 5978.2 at n=16) — cost stays |
| BG-TN | tensor-network contraction / randomised sketching on Kiltz's digit-chain sum (TN-1) | **FAILS (kill criterion met)** | exact Schmidt rank across the best balanced cut is maximal, χ=min(#A,#B): 2^34.74 at n=16, 2^416.6 at n=259, 2^{n(1+O(1/√log n))} asymptotically; exact contraction = #D = 2^{2n(1+o(1))}, worse than Kiltz's 2^{2X_n} by 2^49.6 (n=16) / 2^791 (n=259); carry DP 2^{n+X_n} also worse (and ignores the all-to-all quadratic coupling); only the weights are low-rank (ball rank H_d+1=1542), and their Fourier expansion is Kiltz's algorithm; sketching fails (random-projection error √(1−χ′/N_amb); SVD needs 72% of the rank for 10% error); Akshima BTN route: O(n)-edge encoding contracts in 2^{O(n/√log n)}, crosses 2X_n at n≈256, asymptotically worse by 2^{n/√(log₂ n) − 2√(n log₂ n)} = 2^{Θ(n/√log n)} (exponent ratio √n/(2 log₂ n)) |
| KS-SPINE | bypass/simplify the §4–§15 spine (first call splits into 4 elliptic curves; second on A₁=E⁴/K_U) | **Call 1 reducible to 1-D Tate; Call 2 is the obstruction** | **Call 1**: four factorwise 1-D Tate expansions on Zhang's 1-parameter family E_S, inside Kiltz's base-Y digit chain (j=Σc_r w_r, precomputed marks Z_r=[c_r]V) and Lemma 2.1, keep K₀ ≤ D_* = 2^{O(√n)} and bypass the b=256 embedding, the δ=6144 projection, the a*=49 tensor and the 67,339-parameter §15 grid; the 4-dim a*=49 tensor becomes four 1-D a*=13 tensors, the single 1-D tensor has |B| = 7.67e12 (log₂ 42.8) → **|B| 2^215.4 → 2^42.8 per-factor** (not 2^171.2 — fourth-power bug); **Call 2**: X ≢ 0 mod ℓ ⇒ wt(u(X)) ≥ 3 (never 1 or 2); the short-vector non-orthogonality graph in Λ_U has 1 connected component for ℓ=13,17,29 → A₁=E⁴/K_U is an indecomposable 4-fold; Ω_U=τB_UᵀB_U non-diagonal; true |B| = 7.1387e64 (log₂ 215.44) per-factor / 4.4141e208 (log₂ 693.10) literal; R_triple=4¹²·132500⁴=5.1711e27; §15 runtime; p=67,339 grid = 38,445,182 bits (99.9558% of core+grid); log₂(#unknowns)=2^223.9–2^564.5 bits |
| QR-1 | do the two OpenAI quasi-RH preprints (30 Sep, 5 Oct 2026) prove the fixed-width zero-free half-plane (Z)? | **(Z) IS PROVED** (not refuted, not open) | P1 Thm 1.1: ζ and every Dirichlet L-function (and finite-order Hecke L over Q(√−3)) zero-free in Re s > 7/8 → δ=1/8; P2 Thm 1.1: 11/12 → δ=1/12; both uniform in height; the 7/8 theorem for ζ and all Dirichlet L is Lean-verified in openai/math (2,924 modules, 0 sorry/axiom tokens; bare Mathlib definitions, no wrappers; independent rebuild 2,924 modules 0 errors; two-kernel check); 11/12 independently formalized; P2 §3 Mellin and §5.5–5.6 induction, P1 Prop 2.1 audited, Lemma 20.2 certificate re-derived (min 2.28e-4 ≥ 49/440640); not done: Lean rebuild (~4 h), Hecke Lean challenge, prose line-by-line |
| NT-2 | binary curves B-233, B-283, K-283 vs Zhang's 14 Dec binary-field DLP | **no impact** | P2 solves DLP only in F_{2^n}^×, not E(F_{2^m}); matrix scale n⁴≈2^31.5–2^32.6; no MOV bridge (curves ordinary, 2^{mk} ≢ 1 mod r for k ≤ 200,000; any MOV field has n > 46.6M/56.6M, where P2 costs >2^246.1); conditional char-2 EC L[1/2,√6] leading terms 2^104.8/2^117.6, worse than Kiltz (2^85.6/2^96.0); Pollard rho remains best: 2^116.0/2^141.0/2^140.5 |
| NT-3 | class groups: can smooth-order subfamilies be made practical for imaginary-quadratic class-group DLP? | **no impact** | the class-group analogue of the predicate needs h(−D) (or its smooth part), itself L_{|D|}[1/2,√2]; Cohen–Lenstra density gives only the classical (p−1)-like + PH attack, L[1/2,1]: 2^84.1 at λ=1024, 2^119.7 at 1827, 2^128.2 at 2048, 2^163.3 at 3072; thresholds L ≥ 10^17.35; even granted, the corpus (Z)-conditional bound 2^91.57 at λ=1024 is worse than 2^84.12; 2-part only (genus theory, 2-rank = t−1 on 1524 discriminants) |
| CP-2 | separable endomorphism / Serre–Tate p-adic lift over F_p (bypass s ≥ p)? + transfer.md obligations | **(a) OBSTRUCTION; (b) deleted-point lemma closed; (c) §3 passes 8/8 after a bug fix in cp2_bounded.py** | (a) §1's residue bound needs g_i∘σ an s-th power ⇒ σ* k̄(C) ⊆ k̄(C)^s ⇒ α factors through relative Frobenius ⇒ deg α = s deg β, so s>1 forces s ≥ p; separable endomorphism fails (verified: [2] on E/F_7, ord_V(g∘α)=1 ∤ 4); no mod-d digit extraction; Serre–Tate preserves End and degrees; (b) modular-generators.md §6 proved uniformly in g; at g_*, R_*: (Q+1−2R_*)² > (8g_*−2)²Q with margin 49.63×; (c) the earlier nullity-0 was a bug: bad-reduction Hecke recurrence at p=11 (a₁₂₁=−10 instead of +1) and too small a truncation margin (needs ≥1112); fixed (`cp2_bounded_fix.py`, `cp2_bounded_p_fix.py` + `_y`), re-run gives nullities **(82,81)** over F_{10⁹+7} and **(129,131),(124,124),(118,117),(116,115)** mod 2,3,5,7 — exact 8/8 match to §8 |

## 2. What wave 9 says

- **(Z) is proved** (QR-1). The two OpenAI preprints deliver the fixed-width
  zero-free half-plane with δ=1/8 (P1) and δ=1/12 (P2), Lean-verified for ζ
  and all Dirichlet L-functions. The subfamily layer's conditional status
  changes: `auxiliary-orders` (2), (7), G5's counting and G6's (Z12) theorem
  lose the (Z) hypothesis; the handwritten `joint-windows` lemmas were audited
  PASS in JW-1 (2026-12-21), so the note's sketch of (7) is the only remaining
  unproved input on that line.
- **Fusion fails** (BG-FUSE): the fused phase is cubic and the support is a
  non-lattice quadric; the cost stays at Y^κ X_n^d. A linear invariant would
  fuse, so the failure is specific to the quadratic one.
- **Tensor networks fail** (BG-TN): the Schmidt rank across the best balanced
  cut is maximal; exact contraction is 2^{2n(1+o(1))}, worse than Kiltz's
  2^{2X_n}. Sketching fails too.
- **Call 1 of the spine is reducible to 1-D Tate; Call 2 is the obstruction**
  (KS-SPINE, corrected). Four factorwise 1-D Tate expansions inside the digit
  chain keep K₀ ≤ D_* and bypass the b=256 embedding, the δ=6144 projection,
  the a*=49 tensor and the §15 grid; |B| drops 2^215.4 → 2^42.8 per-factor
  (the single 1-D tensor). Call 2: wt(u) ≥ 3 for X ≢ 0 mod ℓ and A₁ is an
  indecomposable 4-fold, so the full 4-D spine is still needed there.
- **s ≥ p cannot be bypassed** (CP-2a); the deleted-point lemma is closed
  (margin 49.63×); transfer.md §8 now matches 8/8 (the discrepancy was a bug
  in cp2_bounded.py — bad-prime recurrence at p=11 and truncation).
- **No impact on binary curves or class groups** (NT-2, NT-3).
- **BG-L**: the trace identity gives no compressed reduction; only the
  trivial d = n encoding.

## 3. Closed by wave 9

- BG-FUSE (fusion into a rank-(s+2d) lattice Gaussian sum).
- BG-TN (tensor-network contraction / sketching).
- BG-L (native integer-box reduction from #SubsetSum).
- CP-2(a) (separable endomorphism / Serre–Tate bypass of s ≥ p).
- NT-2 (binary curves B-233, B-283, K-283).
- NT-3 (class groups).

## 4. Still open after wave 9

- BoxGauss (F3 / BG-E): the only remaining worst-case lever; d=Θ(n/log log L)
  open.
- KS-SPINE's Call-1 1-D reduction (needs a written proof; conditional on the
  digit-chain bookkeeping).
- CP-1's remaining obligations (the §5 enumeration is vacuous-scale).
- ~~`joint-windows`~~ — audited PASS in JW-1 (2026-12-21).

## 5. Files

- `BGL-trace-lower/report.md` — trace identity, no-go.
- `BGF-fusion/report.md` — fusion fails.
- `BGTN-tensor/report.md` — tensor networks fail.
- `KSS-spine/report.md` — Call 1 reducible to 1-D Tate; Call 2 obstruction.
- `QR1-quasirh/report.md` — (Z) proved.
- `NT2-binary/report.md` — no impact.
- `NT3-classgroups/report.md` — no impact.
- `CP2-lift/report.md` — obstruction; deleted-point lemma closed; §3 passes 8/8
  (fixed scripts `cp2_bounded_fix.py`, `cp2_bounded_p_fix.py`, `_y` variants).
