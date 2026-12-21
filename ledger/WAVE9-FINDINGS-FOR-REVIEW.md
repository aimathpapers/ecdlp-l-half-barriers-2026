# Wave 9 — findings for external review

**Purpose of this file.** A self-contained packet for another model to check:
what wave 9 found, how strong each claim is, where the evidence is, and which
specific steps are worth attacking.

**Status.** Post-audit text (written 2026-12-21; corrected 2026-12-21 after
independent review: F1 definitional-fidelity note, F2 Call-1/|B| correction,
F4 exponent typo, F5 resolved). The wave-8 packet is
`WAVE8-FINDINGS-FOR-REVIEW.md` (corrected version); the full ledger is
`FINDINGS.md`; the wave-9 synthesis is `WAVE9-SYNTHESIS.md`.

**Provenance caveat.** These are subagent reports; the orchestrator has read
them but not re-run their scripts. Labels: VERIFIED = computed by a script in
the same directory (or read directly in the named source); DERIVED = argument
written out in the report; CONDITIONAL = depends on a stated assumption;
HEURISTIC; SPECULATIVE.

---

## 1. The corpus in one paragraph

The folder `Astra_Developments/` audits two December-2026 ECDLP preprints:
Zhang `2612.02490v1` (deterministic L[1/2, √12] ECDLP, with a machine-checked
∃c version) and Kiltz `2612.03048v1` (L[1/2, 2]), plus a supplement of research
notes claiming sub-L[1/2] bounds on sparse subfamilies of curves. Nine waves
of subagent audit (66 runs) have examined the proofs numerically and
symbolically. Wave 9 was the first "after the corrections" wave: eight tasks —
BG-L, BG-FUSE, BG-TN, KS-SPINE, QR-1, NT-2, NT-3, CP-2. BG-L failed its first
attempt (output-token exhaustion) and was re-dispatched as a one-question
task; the retry completed.

---

## 2. Headline findings, ranked

### F1. (Z) is proved (QR-1)

- P1 (30 Sep 2026), **Theorem 1.1**: ζ and every Dirichlet L-function (and
  every finite-order Hecke L-function over Q(√−3)) have no zero in Re s > 7/8
  — this is (Z) with **δ = 1/8**, uniformly in height.
- P2 (5 Oct 2026), **Theorem 1.1**: the same families at 11/12 — δ = 1/12.
  Since 1/8 > 1/12, P1 implies P2.
- The 7/8 theorem for ζ and all Dirichlet L-functions is Lean-verified in
  `openai/math` (2,924 modules, 0 sorry/axiom tokens; an independent rebuild
  reports 0 errors and standard axioms; a second check ran two kernels).
  11/12 was independently formalized. The comparator statements use bare
  Mathlib definitions (`riemannZeta s ≠ 0`, `DirichletCharacter.LFunction χ s ≠ 0`
  for `(7/8 : ℝ) < s.re`) with no wrapper definitions or hidden hypotheses
  (independent review of the Lean files).
- Audited: P2 §3 Mellin deduction and §5.5–5.6 induction; P1 Prop 2.1 (Part II
  uses Part I, no circularity); Lemma 20.2's certificate re-derived exactly
  (min 2.28e-4 ≥ 49/440640, margin 2.05×).
- Not done: Lean rebuild (~4 h), the Hecke Lean challenge, prose line-by-line.
- **Consequence for the corpus**: `auxiliary-orders` (2), (7), G5's counting
  statements and G6's (Z12) theorem lose the (Z) hypothesis. **Caveat
  (2026-12-21 review):** this discharges the external hypothesis, not the
  internal gaps. The polynomial-time line additionally needs (7)'s implied
  constant extracted and checked against the C = 10^8 budget (H1 §2.12 verified
  the contour argument itself — explicit Borel–Carathéodory radii, residues
  ≤ 9e-16; the O(·) constant is not on the page); G5's time bound still needs
  the handwritten `joint-windows` lemmas. Until that constant is written, do
  not state "the subfamily theorems are unconditional" — only form (2) is.

**What would refute F1:** an error in the preprints' statements or proofs that
the audit missed; a mismatch between the Lean statement and (Z) as used.

### F2. Kiltz's §4–§15 spine: Call 1 reducible to 1-D Tate; Call 2 obstruction (KS-SPINE, corrected)

- **Call 1 is bypassable by 1-D machinery.** Four factorwise 1-D Tate
  expansions on Zhang's 1-parameter family E_S, inside Kiltz's base-Y digit
  chain (j = Σ c_r w_r, fixed precomputed marks Z_r = [c_r]V) and Lemma 2.1,
  keep K₀ ≤ D_* = 2^{O(√n)} and bypass the b = 256 embedding, the δ = 6144
  projection, the a*=49 tensor and the 67,339-parameter §15 grid. (The
  earlier "Ω(ℓ³) terms" claim is withdrawn.)
- The 4-dim a*=49 triple-sum tensor becomes four 1-D a*=13 tensors; the single
  1-D tensor has |B| = 7.67e12 (log₂ 42.8), so |B| drops 2^215.4 → 2^42.8
  per-factor (not 2^171.2 — that was a fourth-power bug; the fourth power is
  only the identity check R_triple(4-dim) = R_triple(1-dim)^4).
- **Call 2 is still an obstruction**: for X ≢ 0 mod ℓ, wt(u(X)) ≥ 3
  algebraically (never 1 or 2), and the non-orthogonality graph of short
  vectors in Λ_U has 1 connected component for ℓ = 13, 17, 29, so
  A₁ = E⁴/K_U is an indecomposable 4-fold (doesn't even split into two abelian
  surfaces). A₁ is only (ℓ,ℓ,ℓ,ℓ)-isogenous to (E′)⁴, not a product ppav
  (Ω_U = τ B_Uᵀ B_U non-diagonal; no norm-1 vectors). **Provenance caveat
  (2026-12-21 review): this Call-2 verification is prose-only — no landed
  script computes wt(u(X)) or the connectedness check
  (`structure.py`/`kss_numbers.py` contain neither); write one before citing
  it as VERIFIED.**
- True |B|: 7.1387e64 (log₂ 215.44) per-factor / 4.4141e208 (log₂ 693.10)
  literal; R_triple = 4¹²·132500⁴ = 5.1711e27.
- §15 is executed at runtime; p = 67,339 grid = 38,445,182 bits (99.9558 % of
  core+grid); log₂(#unknowns) = 2^223.9–2^564.5 bits.

**What would refute F2:** a splitting of Call 2 (a product polarization on A₁,
or wt(u) ≤ 2 for some X ≢ 0), or an error in the digit-chain 1-D reduction.

### F3. FUSE fails (BG-FUSE)

- Toy implementation at n=16 (B=17, A_rad=4, H₁=385, s=3) and n=32 (B=65,
  A_rad=8, H₁=5633): the table-frequency loop (Kiltz (B.2)–(B.4)) reproduces
  the direct sum to 1.2e-14 / 2.2e-15; the half-grid interval sum to
  1.8e-14 / 1.8e-15.
- Fusion attempt: with b as a lattice coordinate the fused phase
  Φ = Q + bJ(z)/L′ is **cubic** (Δ_bΔ_v²Φ = 2/L′ = 1/67,848 at n=16), so it is
  not a lattice Gaussian sum; the support {J ≡ j₀ mod L′} is a **non-lattice
  quadric** (closure fails; Θ(L′^{s−1}) cosets, 2^187.6 vs L′ = 2^17.05). The
  finite-group mismatch is removable (Gaussian window, error e^{−π/δ′}); the
  cubic phase is not. Control: a linear invariant fuses fine.
- Fusion would have saved 2 log₂Y = 8.175 leading bits and N_f (5.0 % of
  5978.2 at n=16) — the cost stays.
- Caveat: failure is established for the natural fused object (frequency
  variable as a coordinate), not for arbitrary rank-(s+2d) Gaussian sums.

**What would refute F3:** a different fused object (not with b as a coordinate)
that is a genuine lattice Gaussian sum.

### F4. Tensor networks fail (BG-TN)

- Exact Schmidt rank across the best balanced cut is maximal, χ = min(#A,#B):
  2^34.74 at n=16, 2^416.6 at n=259, asymptotically 2^{n(1+O(1/√log n))}
  (verified on the n=16 phase matrix on small boxes: rank 405 = 5·81 at
  R=3, k=6).
- Exact contraction = #D = 2^{2n(1+o(1))}: worse than Kiltz's 2^{2X_n} by
  2^49.6 (n=16) / 2^791 (n=259); the carry DP 2^{n+X_n} is also worse.
- Only the weights are low-rank (ball rank H_d+1 = 1542); their Fourier
  expansion is Kiltz's algorithm (bond dimension N_F = 2^{2X_n+O(d log log n)}).
- Sketching fails: random-projection error √(1−χ′/N_amb); SVD truncation needs
  72 % of the rank for 10 % error; Monte-Carlo domain sampling needs
  ≥ 10^6–10^103 samples. Akshima et al.'s BTN route: an O(n)-edge encoding
  contracts in 2^{O(n/√log n)}, crossing 2X_n at n≈256 and asymptotically
  worse by 2^{n/√(log₂ n) − 2√(n log₂ n)} = 2^{Θ(n/√log n)} (the exponent
  ratio is √n/(2 log₂ n)); the sum is ring-valued, not a Boolean count.
  The carry DP ignores the all-to-all quadratic phase coupling across rows,
  so even 2^{n+X_n} is not achieved — the FAILS verdict is only strengthened.

**What would refute F4:** a non-product tensor-network decomposition that
beats the Schmidt-rank bound (e.g. using the weight structure differently).

### F5. CP-2: s ≥ p cannot be bypassed; deleted-point lemma closed; §3 now passes 8/8

- (a) `frobenius-graphs.md` §1's residue bound needs each g_i∘σ an s-th power
  ⇒ σ*k̄(C) ⊆ k̄(C)^s ⇒ α factors through relative Frobenius ⇒ deg α = s deg β;
  if s > 1 then s ≥ p. A separable endomorphism fails this (verified: [2] on
  E/F₇, ord_V(g∘α) = 1 ∤ 4). Serre–Tate preserves End and degrees. No bypass.
- (b) `modular-generators.md` §6 is proved uniformly in g; at the actual
  g_*, R_*: (Q+1−2R_*)² > (8g_*−2)² Q with margin 49.63× (exact integers). No
  obstruction.
- (c) **RESOLVED — the discrepancy was a bug in `cp2_bounded.py`, not in
  transfer.md.** (i) the good-reduction Hecke recurrence was applied at the
  bad multiplicative prime p = 11 (a₁₂₁ = −10 instead of a₁₁² = +1);
  (ii) the truncation margin was too small (needs ≥ 3h_D + 11(μ−1) + D + 3 =
  1112). Fixed in `cp2_bounded_fix.py` / `cp2_bounded_p_fix.py` (+ `_y`).
  Re-run at D=16, μ=12: nullities **(82, 81)** over F_{10⁹+7} (exact
  Riemann–Roch) and **(129,131), (124,124), (118,117), (116,115)** mod
  2,3,5,7 — the exact 8/8 match to transfer.md §8. (Verified by the
  orchestrator: x 82, y 81 over P; x 129/124/118/116 and y 131/124/117/115
  mod p.)

**What would refute F5(a):** a separable isogeny satisfying the residue
condition. F5(b),(c) now pass.

### F6. No impact on binary curves or class groups (NT-2, NT-3)

- NT-2: Zhang's 14 Dec binary-field DLP solves DLP only in F_{2^n}^×, not in
  E(F_{2^m}); matrix scale n⁴ ≈ 2^31.5–2^32.6. No MOV bridge (curves ordinary;
  2^{mk} ≢ 1 mod r for k ≤ 200,000; any MOV field has n > 46.6M/56.6M where P2
  costs > 2^246.1). Conditional char-2 EC L[1/2,√6] leading terms
  2^104.8/2^117.6, worse than Kiltz (2^85.6/2^96.0). Pollard rho remains best:
  2^116.0 / 2^141.0 / 2^140.5 group ops.
- NT-3: the class-group analogue of the smooth-order predicate needs h(−D) (or
  its smooth part), itself L_{|D|}[1/2,√2]. Cohen–Lenstra density gives only
  the classical (p−1)-like + Pohlig–Hellman attack, L[1/2,1]: 2^84.1 at
  λ=1024, 2^119.7 at 1827, 2^128.2 at 2048, 2^163.3 at 3072. Thresholds
  L ≥ 10^17.35. Even granted, the corpus (Z)-conditional bound 2^91.57 at
  λ=1024 is worse than 2^84.12. Only the 2-part is poly-time (genus theory,
  2-rank = t−1 on 1524 discriminants).

### F7. BG-L: no compressed integer-box reduction

- The trace identity gives Z = #{x∈B: Q(x)≡0 mod N} (prime N; Möbius for
  composite, verified; trace identity verified to 9.7e-15 over 200 instances).
- Q(x) = (a·x−t)² at d = n, L = 2 reproduces #SubsetSum exactly — the known
  L=2 regime. For d < n the digit route is blocked (bit_i(y) not quadratic;
  degree-2 forms vanishing on {0,1}^d are only the penalties) and
  d log log L = o(n) is impossible under #ETH; boundary d = Θ(n/log log L)
  open.

---

## 3. What is closed (do not re-spend effort)

| route | verdict |
|---|---|
| BG-FUSE — fusion into a rank-(s+2d) lattice Gaussian sum | FUSION FAILS |
| BG-TN — tensor-network contraction / sketching | FAILS |
| BG-L — native integer-box reduction from #SubsetSum | NO-GO (compressed) |
| CP-2(a) — separable endomorphism / Serre–Tate bypass of s ≥ p | OBSTRUCTION |
| NT-2 — binary curves B-233, B-283, K-283 | no impact |
| NT-3 — class groups | no impact |

## 4. Questions for the reviewer

1. **F1 (QR-1).** Are P1/P2's statements exactly (Z) as `auxiliary-orders` §1
   uses it (fixed δ, all heights, ζ alone)? Is the Lean statement faithful
   (definitional fidelity)? Does the 7/8 theorem really cover all Dirichlet
   L-functions?
2. **F1 consequence.** With (Z) proved, does `auxiliary-orders` (2), (7), G5's
   counting and G6's (Z12) theorem now go through with no other analytic
   input? Is the `joint-windows` dependency the only thing left in that line?
3. **F2 (KS-SPINE).** Call 1's 1-D reduction: does the digit-chain 1-D Tate
   expansion really keep K₀ ≤ D_*? Is Call 2's indecomposability (wt(u) ≥ 3,
   one connected component of the short-vector graph for ℓ = 13, 17, 29) right?
4. **F3 (BG-FUSE).** Is Δ_bΔ_v²Φ = 2/L′ the right obstruction (i.e. is the
   fused phase really cubic)? Is the support really a non-lattice quadric?
5. **F4 (BG-TN).** Is the Schmidt rank really maximal across the best balanced
   cut? Is the Akshima BTN comparison right (2^{O(n/√log n)} crossing 2X_n at
   n≈256)?
6. **F5 (CP-2).** Is the residue-bound argument for s ≥ p airtight? (The §3
   bounded-degree discrepancy is resolved — bug in cp2_bounded.py; see F5(c).)
7. **F6/F7.** Any missed impact on binary curves / class groups; any
   compressed integer-box reduction that evades the digit obstruction?

## 5. Where the evidence is

All under `Astra_Developments/explorations/`:

| id | report | scripts / outputs |
|---|---|---|
| BG-L | `BGL-trace-lower/report.md` | `trace_check.py`, `subset_sum_check.py`, `native_reduction_check.py` |
| BG-FUSE | `BGF-fusion/report.md` | `schedule.py`, `toy.py`, `obstruction.py` (+ JSON) |
| BG-TN | `BGTN-tensor/report.md` | 17 files incl. scripts + JSON |
| KS-SPINE | `KSS-spine/report.md` | `kss_numbers.py`, `structure.py` (+ logs) |
| QR-1 | `QR1-quasirh/report.md` | `check_z_needs.py`, `check_preprint_arithmetic.py`, `check_lean_closure.py`, `src/` |
| NT-2 | `NT2-binary/report.md` | `costs.py`, `costs_output.txt` |
| NT-3 | `NT3-classgroups/report.md` | 7 scripts + logs (52 assertions) |
| CP-2 | `CP2-lift/report.md` | `cp2_obstruction.py`, `cp2_deleted.py`, `cp2_bounded.py`, `cp2_bounded_p.py` |

Synthesis: `WAVE9-SYNTHESIS.md`. Notes: `WAVE9-NOTES.md`. Ledger:
`README.md` (wave-9 table). Consolidated findings: `FINDINGS.md` (F11).

## 6. What the reviewer should not assume

- That any number has been independently re-derived: "VERIFIED" means a script
  in that directory printed it (or the statement was read in the source).
- That the wave-8 corrections carry over cleanly: the wave-8 packet is
  corrected, but its claims were themselves only spot-checked by the
  orchestrator.
- That the (Z) proof is complete: the audit read statements, the Lean closure
  and the reported rebuilds; it did not rebuild Lean itself.
