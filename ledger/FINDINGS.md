# Extending the Astra ECDLP results — consolidated findings (waves 1–9)

**Date:** 2026-12-19 (wave 8 added 2026-12-21; wave 9 added 2026-12-21) · **Plan:** [PLAN.md](PLAN.md) · **Ledger:** [README.md](README.md)
**Nine waves, 66 subagent runs.** All numbers below are in the directory named
and come from scripts left there. Wave syntheses: WAVE1 … WAVE9.

---

## 1. The question

The `Astra_Developments/` folder holds four Zhang preprints (13–16 Dec 2026)
and Kiltz's improvement (16 Dec): a deterministic $L[1/2,\sqrt{12}]$ ECDLP
algorithm, a machine-checked $\exists c>0$ version, a polynomial-time
binary-field DLP algorithm, a general-field $L[1/2,2\sqrt6]$ algorithm, and
Kiltz's $L[1/2,2]$. The task was to plan extensions of these results that make
further progress on elliptic curve cryptography, and to start exploring with
subagents.

## 2. What was found — worst case

**F1 — Theorem 1.2 (the explicit √12 bound) is machine-checked.** [C1, VERIFIED]
The 85-module `Sqrt12/` Lean tree was built with Lean v4.30.0-rc2 (elan 4.5.0,
Mathlib rev 5450b53e, 12 missing ECIdentity modules copied in):
`lake build Sqrt12` 85/85 modules exit 0, 0 warnings, 32m45s;
`leanchecker --verbose --fresh Sqrt12.Theorem12` exit 0 (10m42s);
`#print axioms` of `SearchAt √12`, `OrderAndSearchAt √12`, `AllFieldsAt √12` =
[propext, Classical.choice, Quot.sound].

**F2 — The algebraic core is empirically sound.** [A2, B3, F6, F10, VERIFIED on small cases]
20/20 PASS (nets, weights, isolation); 32/32 PASS (Tate/theta, shells,
lifting, arithmetic, windows, Gaussian); 19/19 PASS (Kiltz §16–§21);
P1 27/27 PASS, P2 17/17 PASS.

**F3 — The constant 2 is the floor of the Zhang–Kiltz architecture.** [A3, B1, C2, E1, F1, F5]
Cost $Y^\kappa n^{\beta d}$ with $\kappa=2$, $\beta=\tfrac12$ pinned:
the $\kappa$ side is closed by B1 (radial weights), E1 (non-radial quadratic
statistics) and F1 (Fourier-side: $|S|=\dim V_d=\Theta(B^2)$, full rank at
Kiltz's parameters); the $\beta$ side by C2; higher complete sums (F5) leave
$\kappa=2$; the box-Gauss-sum route stays open (F2/F3).

**F4 — The hidden constant is explicit and enormous.** [B2, C4, F7, DERIVED]
$\log_2 D_*\le1056\sqrt n=16{,}991$ bits at $n=259$; structural lower bounds
$\ge400.6$ bits (B2), $\ge610$ bits from the short-box path count (C4); F7: the
19.9-bit threshold is unreachable (best $K\approx265$; the proof's own
algorithm $\ge2^{938.5}$ at $n=259$). The explicit bound crosses rho only at
$n\approx4.55$ million bits.

> **Corrected 2026-12-21 (wave-8 audit; WAVE8-SYNTHESIS §0):** the crossover is
> superseded. G2's structural list is larger than B2 and KS-1b counted (the
> §5.2–§5.3 triple-sum tensor, rank $4^{12}\cdot132500^4\approx5.17\times10^{27}$,
> was charged as $b^4$): $|\mathcal B|\ge7.14\times10^{64}$ per-factor basis or
> $4.41\times10^{208}$ literally, so $\log_2(\#\text{unknowns})\approx10^{67}$–
> $10^{170}$ and the beats-rho crossover moves to $\gtrsim10^{134}$ bits
> (per-factor) / $\sim10^{421}$ (literal). B2's 16,991-bit core and the
> "grid = 99.96 %" claim are invalid as explicit accounting. The asymptotic
> $2^{O(\sqrt n)}$ form survives (the hidden constant inflates). Also: KS-1b's
> G1 "level mismatch" was retracted as a false positive (a misidentification of
> the section being summed; both Thm 3.2 calls are level 4). The crossover
> recompute should be rerun once the $|\mathcal B|$ derivation has a script in
> the ledger.

**F5 — Other directions closed.** $L[1/3]$ blocked inside the architecture (A4);
preprocessing negative (A7); √6 only for j=0 curves (A6, F8); GLV × Kiltz not
real (B5); box-Gauss-sum OPEN, narrowed: settled at $L=O(1)$, open only for
$L\gg\log n$ (E3, F2, F3).

**F6 — The char-3 candidate: §1–§9 verified on small cases; §10 conditional.**
[B4, C3, E2, F4] The "two Frobenius graphs" lemma is re-derived and tested;
the decoder runs end-to-end in char 3 at $q=6561$ (9/9); §5–§9 pass on 10
instances; §10 is a conditional pass; transfer.md §1–§5 audited — every
checkable step correct, none false.

## 3. What was found — average case (the new advance)

**F7 — The supplement's sub-L[1/2] average-case claims survive audit.**
[G1–G10, conditional] The P3 supplement's research notes claim, for ordinary
curves over finite fields:

- $L_q[16/49, O(1)]$ for $q^{1-o(1)}$ classes over almost all prime and
  prime-square fields (G2) — $16/49=0.327<1/3$;
- $L_q[2/5, O(1)]$ for $q\exp(-(2/5+o(1))V)$ classes (G3);
- $c\le\sqrt3$ for $q\exp(-10^9 S)$ classes in every large field (G4);
- $c<1.35$ (exact $\sqrt{3/\sqrt e}=1.3489225$) for a fixed positive
  proportion, under a fixed-width zero-free band (Z) (G5);
- conditional polynomial time for $q^{1-o(1)}$ classes under (Z12) (G6);
- per-curve randomized √6 when $\log_2 p=O(\sqrt n)$ (G8).

All pass their audits: the engine (four-sevenths.md) is a correct proof
conditional only on Ford's Thm 2, Thm 3, Lemma 5.1 (G1); every derivation
checks (64/64 arithmetic checks in G2); the hypotheses (Z), (Z12) enter only
the counting, never the time bound. Caveats: the thresholds are astronomical
($L=\log P\ge10^{27.5}$ at best, $10^{257.7}$ in the comparison step) — a
theoretical advance on average-case DLP, not a practical attack. The single
most vulnerable step is `auxiliary-orders.md` §1 (G9).

**F8 — G10's reported error was a false positive.** [G10, H4] large-pairings.md
§5's "$a>b$: at most two directions" holds under the note's own restriction
$\tau_\ell(V_\ell,A_\ell)=1$ (H4 reproduced the $p=19$ counterexample but only
2 of 26 $A_3$ have $\tau=1$); the LP-2 $q^{2/3+o(1)}$, LP-3 $q^{1/2+o(1)}$,
trace-two and §9 counts stand. G10's $q^{3/4}$ corrections are withdrawn.

**F9 — Wave 7: the average-case layer is audited end to end and does not
upgrade.** [H1–H5] auxiliary-orders §1 passes (the only gap is the external
(Z)); the good set is a sparse union of isogeny classes (density ≤ ρ(2.6385) =
0.1007 for all six checks combined, → 0 for L[16/49]) and no operation moves a
bad curve into it (isogeny transfer vacuous, self-reduction inapplicable, twists
and base change do not help); thresholds reduced from 10^27.5 to 10^17.35 but
still 15 orders above cryptographic size; the standard curves (P-256, P-384,
secp256k1, Curve25519) are outside the good set (prime group order or N = 8ℓ).

## 4. What this means for ECC

**F10 — Wave 8: the Kiltz pipeline instantiated; three routes closed; two
audit claims retracted on review.** [KS-0, KS-1b, KS-2, BG-S1, BG-S2, BG-E,
CP-1, IX-1, NT-1; corrected 2026-12-21] The n=16 toy solver runs and
reproduces B2's n=259 chain exactly (M=179,116 bits, k=8, r=148); its phase
matrix Q needs the two phase.py fixes (U_ij = κ_ij − κ_i − κ_j; rank of
U+Uᵀ) — with those the rank of Q is 12 at the node primes (10–11 at the
small ones). §4–§15 algebra is clean
(69/69). An independent audit retracted the "G1 level mismatch" (Kiltz §19
pulls back along [ℓ] to the principal polarization L_E^{⊠4}; both Thm 3.2
calls are level 4) and recharacterised G2: not an asymptotic gap, but a
correction to B2's explicit table — and larger than KS-1b said, because the
§5.2–§5.3 triple-sum tensor gives |ℬ| ≥ 7.14e64 (per-factor basis) or
4.41e208 (literal), so log₂(#unknowns) ≈ 10^67–10^170 bits; §15 is not
avoidable at runtime. The |det B| blow-up kill criterion stands (true Poisson
ratio |det(2B)| = 2^m|det B|; constant 12e): F2 was right, BG-S1's withdrawal
is withdrawn. Zero-test precision is killed (M_min = Ω(ℓ) = 2^{Ω(n)}); the
analytic m=3 index-calculus bridge is killed (squareness Θ(B²); zero detection
Θ(B²), not Θ(p) — a 1/p-vs-1/K bug); no pairing-curve acceleration (Zhang
+964 bits); BoxGauss still open (CCZ gadget d≈19n); §5 enumeration vacuous
(#C(k)≈Q); §18/§23 PASS.

**F11 — Wave 9: (Z) is proved; fusion, tensor networks and the p-adic lift
closed.** [QR-1, BG-L, BG-FUSE, BG-TN, KS-SPINE, CP-2, NT-2, NT-3] QR-1: the
two OpenAI quasi-RH preprints prove (Z) — P1 Thm 1.1 gives δ=1/8
(Lean-verified for ζ and all Dirichlet L-functions: 2,924 modules, 0
sorry/axiom tokens), P2 gives δ=1/12 — so the subfamily layer loses the (Z)
hypothesis (the handwritten joint-windows lemmas were audited PASS in JW-1,
2026-12-21; the note's sketch of (7) is the only remaining unproved input on
that line). BG-FUSE: the fused phase is cubic and the support a
non-lattice quadric → fusion fails. BG-TN: Schmidt rank maximal (2^416.6 at
n=259), exact contraction worse than Kiltz's 2^{2X_n}. KS-SPINE (corrected):
Call 1 is reducible to 1-D Tate — four factorwise 1-D Tate expansions inside
Kiltz's base-Y digit chain keep K₀ ≤ D_* and bypass the b=256 embedding, the
δ=6144 projection, the a*=49 tensor and the §15 grid (|B| 2^215.4→2^42.8
per-factor, the single 1-D tensor); Call 2 is the obstruction (wt(u) ≥ 3 for
X ≢ 0 mod ℓ; A₁ = E⁴/K_U is an indecomposable 4-fold). CP-2: s ≥ p cannot be
bypassed; deleted-point lemma closed (margin 49.63×); §3 passes 8/8 after a
bug fix in cp2_bounded.py (nullities (82,81) over F_{10⁹+7} and
(129,131),(124,124),(118,117),(116,115) mod 2,3,5,7). BG-L: no compressed
integer-box reduction. NT-2, NT-3: no impact.

- Worst case: the L[1/2] results remain asymptotic with a sharp constant-2
  barrier. The explicit D_* is astronomically larger than B2's table (F10:
  literal log₂ #unknowns ≈ 10^67–10^170 bits, still 2^{O(√n)}); either way
  the hidden constant is far above rho at 256 bits. No practical attack
  exists in this architecture.
- Subfamily layer (not average case): a sparse q^{1−o(1)} set of curves over
  almost all prime/prime-square fields has a claimed sub-L[1/2] bound (16/49),
  conditional on four-sevenths and the handwritten inputs; density zero, no
  worst-case upgrade.
- The √12 theorem is formally verified; the audit surface is essentially clean.

## 5. What remains open

1. The box-Gauss-sum question (2^O(d) ⇒ constant 0).
2. The char-3 transfer line: the deleted-point lemma is closed (CP-2, margin
   49.63×) and §3 passes 8/8 after the cp2_bounded.py fix; what remains is the
   vacuous-scale §5 enumeration (CP-1: 2^934 candidates at a 5-bit input) and
   the deep cited theorems.
3. ~~The external fixed-width zero-free hypothesis (Z)~~ — **proved in wave 9**
   (QR-1): P1 Thm 1.1 δ=1/8 (Lean-verified for ζ and Dirichlet L), P2 δ=1/12.
   What remains of that line is the note's sketch of (7); the handwritten
   joint-windows lemmas were audited PASS in JW-1 (2026-12-21: S1–S5 correct,
   12/12 numeric checks, inputs used as declared black boxes).
4. A Lean formalization of Kiltz's L[1/2,2] (none exists).
5. Whether the subfamily thresholds can be brought down from 10^17.35 to
   cryptographic size (H3: structural constants, no known route).
6. ~~Audit `joint-windows.md`~~ — **done (JW-1, 2026-12-21): PASS** (theorem
   (2) holds; S1–S5 correct; 12/12 numeric checks). The G6 absorption of
   (7)'s O(·) constant into L₀⁴ is verified (check_absorb.py). Optional: a
   local `lake build` of `OAI.NumberTheory.DirichletL.Nonvanishing` (~4 h on
   8 cores) for a first-hand kernel check of (Z).

## 6. Files

- `PLAN.md` — the plan and the six directions.
- `WAVE1-SYNTHESIS.md` … `WAVE6-SYNTHESIS.md` — per-wave verdicts.
- `README.md` — the ledger.
- `A1…A8/`, `B1…B6/`, `C1…C4/`, `E1…E3/`, `F1…F10/`, `G1…G10/` — one directory
  per task, each with its report and scripts.
- `C1-lean-build/logs/` — the build and kernel-check logs.

## 7. v2.0 packaging (2026-12-21)

- Paper: `paper/ecdlp-l-half-barriers-and-verification-2026-12-20.md` is now
  v2.0 — date line, abstract additions, new §8 (post-publication audit),
  §7 status annotations, refs 18–20; `.tex`, `.docx`, `.pdf` regenerated
  (25 pp.). §8 is `WAVE8-SYNTHESIS.md` + `WAVE9-SYNTHESIS.md` + `JW1-joint-windows/`.
- Lean: `lean/ECDLPBarriers.lean` now has 18 theorems (13 + `kiltz_plane_direction_weight`,
  `fused_phase_third_difference`, `triple_sum_B_49`, `triple_sum_B_49_gt`,
  `ccz_gadget_identity`); build + kernel replay in `lean/verification.log`.
- Blog: `blog/2026-12-20-smooth-order-ecdlp-sub-half.md` v4 (v4 note added);
  docx regenerated.
- Release: `release/ecdlp-l-half-barriers-2026/` refreshed; tarball rebuilt.
