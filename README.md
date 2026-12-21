# Barriers, Concrete Costs, and Formal Verification in the December 2026 $L[1/2]$ ECDLP Algorithms

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25470259.svg)](https://doi.org/10.5281/zenodo.25470259)

Companion paper, Lean 4 formalization, `Sqrt12` kernel-replay reproduction kit, and Python verification scripts for:

> **Barriers, Concrete Costs, and Formal Verification in the December 2026 $L[1/2]$ Elliptic-Curve Discrete Logarithm Algorithms** (December 21, 2026, v2.0; v1.0 December 20, 2026)  
> **Author:** John Savva (`aimathpapers@gmail.com`)  
> **DOI:** [10.5281/zenodo.25470259](https://doi.org/10.5281/zenodo.25470259) (latest version)

**v2.0 (December 21, 2026).** Adds §8 (post-publication audit, waves 8–9): full-proof audit of Kiltz `2612.03048v1` (§4–§23, no surviving gap), the true triple-sum $|\mathcal B| = 7.1387\times10^{64}$ and the §15 runtime status, closure of every natural worst-case speedup route, the discharge of (Z) by the OpenAI quasi-Riemann-Hypothesis preprints, the `transfer.md`/`joint-windows.md` audit status, and five new Lean 4 theorems (`lean/ECDLPBarriers.lean`, now 18).

## Repository Structure

```text
.
├── paper/
│   ├── ecdlp-l-half-barriers-and-verification-2026-12-20.pdf
│   ├── ecdlp-l-half-barriers-and-verification-2026-12-20.docx
│   ├── ecdlp-l-half-barriers-and-verification-2026-12-20.tex
│   └── ecdlp-l-half-barriers-and-verification-2026-12-20.md
├── lean/
│   ├── ECDLPBarriers.lean       # Lean 4 formalization of our paper's main theorems (18 theorems; 0 sorry, standard 3 axioms)
│   ├── lakefile.toml            # Standalone Lake package (Mathlib rev 5450b53e)
│   ├── lean-toolchain           # leanprover/lean4:v4.30.0-rc2
│   ├── check_local.sh           # Fast local check against prebuilt Mathlib
│   └── verification.log         # Clean build + leanchecker --fresh + #print axioms log
├── sqrt12-verification/
│   ├── README.md                # Full description of the 12-module Sqrt12 build fix
│   ├── reproduce_sqrt12.sh      # Reproduces lake build Sqrt12 + leanchecker --fresh Sqrt12.Theorem12
│   ├── lakefile.toml            # Patched Lakefile closing the 547-module import graph
│   ├── 09-copied-sha256.txt     # SHA-256 manifest of the 12 rescued ECIdentity modules
│   └── logs/                    # Clean build, leanchecker --fresh, and #print axioms logs
└── scripts/
    ├── run_all.sh               # Runs fast Python checks across Sections 2–6
    ├── A4_rigidity/             # Theorem 2.1 checks & shell-span rigidity
    ├── B1_lemma_a1/             # H_min(d, B) counterexample (H_min(1, 52901) = 53329 > B)
    ├── B2_F7_dstar/             # Proposition 3.1 concrete n=259 lower bound & 13-term D_* anatomy
    ├── E1_nonradial/            # Non-radial positive-definite quadratic statistics
    ├── F1_fourier/              # Exact modular DFT frequency support & Kiltz full-rank budget
    ├── F2_F3_boxgauss/          # BoxGauss |det B| medians, #ETH checks, Kronecker pullback
    ├── F5_higher_sums/          # Theorem 2.2 checks & unimodular lattice census for 2k <= 16
    ├── F6_kiltz_audit/          # 19/19 numerical checks of Kiltz §16–§21 & tau-conditioning
    ├── H2_H3_H4_H5_supplement/  # Smooth-order supplement thresholds, Tate directions, standard curves
    ├── W8_*/                    # v2.0 §8: wave-8 audit scripts (KS-0/1a/1b/2, BG-S1/S2, BG-E, CP-1, IX-1, NT-1)
    ├── W9_*/                    # v2.0 §8: wave-9 audit scripts (QR-1, KS-SPINE, BG-FUSE, BG-TN, NT-2/3, CP-2, BG-L)
    └── JW1_joint_windows/       # v2.0 §8: joint-windows.md theorem checks and the G6 absorption
├── ledger/                      # v2.0 §8 audit ledger: WAVE8/9-SYNTHESIS, FINDINGS, *-FINDINGS-FOR-REVIEW, JW1
```

## Main Results Verified Here

1. **Concrete 256-bit operation counts for Kiltz's written algorithm (§3, Proposition 3.1):** For Kiltz's explicitly specified algorithm using Theorem G.1's $J_0 = 2^r$ parity classes, the precision floor locks $k \ge 8 \implies$ lattice rank $r \ge 429$, giving **$> 2^{508}$ operations** ($N_f \cdot 2^{429}$, ignoring paths), **$> 2^{729}$** ($W_8$-free, if all $2^m \cdot 3^{mk}$ patterns are enumerated), and **$> 2^{869}$** (at the exact stalled App. E radius $W_8 \approx 81.5$). Separately, in an estimated instantiation of unspecified $O(\cdot)$ terms (`B2` §8), the 13 non-Gaussian residual terms total $\approx 4{,}261$ bits.
2. **Architectural rigidity of $c = 2$ and $L[1/2]$ (§2, Theorems 2.1–2.2):**
   - Refutes $H_{\min}(d, B) = O(dB)$ for Zhang Lemma 6.1 / Kiltz Lemma A.1: $H_{\min}(1, 52901) = 53329 > B$ ($0.30\,B\sqrt{\ln B}$ by Landau–Ramanujan sparsity), and $\dim V_d = \Theta_d(B^2)$ for $d \ge 2$ (`scripts/B1_lemma_a1/probe.py`).
   - Fourier-side frequency support is full rank at Kiltz's parameters (`scripts/F1_fourier/probe.py`), and all tested positive-definite quadratic statistics remain $\Theta(B^2)$ (`scripts/E1_nonradial/probe_q.py`).
   - Generalizing Kiltz's $E^4$ affine isotropic pencil to $E^{2k}$ exists **if and only if $k$ is even** (`lean/ECDLPBarriers.lean`, `isotropic_pencil_requires_even_k` and `even_isotropic_pencil_exists`), leaving $\kappa = 2$ and $c = 2$ invariant.
   - AM–GM / additive-splitting floors (`lean/ECDLPBarriers.lean`, `am_gm_floor`, `additive_splitting_floor`) block $L[1/3]$ inside the deterministic covering architecture.
3. **Parameterized complexity of $\mathrm{BoxGauss}(d, L, N, M)$ (§4, Theorems 4.1–4.3):** $\mathrm{FP}^{\#\mathrm{P}}$-complete; exact $2^{\Theta(d)}$ complexity at $L = 2$ under `#ETH`; compression barrier $d'\log_2(1 + \log_2(2L') + \log_2(n'+2)) = \Omega(d)$; Kronecker digit-compression obstruction proved over every nontrivial commutative ring (`lean/ECDLPBarriers.lean`, `kronecker_misses_b00_b01`).
4. **Independent Lean 4 kernel check of Zhang's `Sqrt12` tree (§5.1):** `sqrt12-verification/reproduce_sqrt12.sh` repairs Zhang's broken `build_sqrt12.sh` with the 12 missing `ECIdentity` modules and replays `leanchecker --verbose --fresh Sqrt12.Theorem12` with standard axioms `[propext, Classical.choice, Quot.sound]`.
5. **Audit of Zhang's Chinese smooth-order supplement (§6):** Places $L_q[16/49, O(1)]$ accurately in the Pohlig–Hellman (1978) + Lenstra ECM (1987) + Harman (1999) pipeline (density zero; engine threshold $L \ge 10^{17.35}$, two-layer `nested-blocks` §2 threshold $L \ge 10^{29.86}$ as written / $10^{27.24}$ sharpened; standard prime-order curves fail every non-vacuous check).
6. **v2.0 additions (§8):** Kiltz's proof audited end to end (§4–§23, no surviving gap; the §19 "level mismatch" was a PDF-extraction artifact); the triple-sum tensor gives $|\mathcal B| = 7.1387\times10^{64}$ (formalized: `triple_sum_B_49`); every natural worst-case speedup route closed (zero-test precision $\Omega(\ell)$, cubic fused phase, maximal Schmidt rank, $|\det(2B)|$ blow-up, $m=3$ Semaev, separable endomorphisms, trace identity, deployed targets); (Z) proved by the OpenAI quasi-RH preprints; `transfer.md` §1–§8 passes 8/8 and `joint-windows.md` passes audit. New Lean 4 theorems: `kiltz_plane_direction_weight`, `fused_phase_third_difference`, `triple_sum_B_49` / `triple_sum_B_49_gt`, `ccz_gadget_identity`.

## Quick Start

### Verify our Lean 4 companion proofs (`lean/ECDLPBarriers.lean`)
```bash
cd lean
lake exe cache get
lake build ECDLPBarriers
lake env leanchecker --verbose --fresh ECDLPBarriers
```
All 18 theorems compile with `-DwarningAsError=true`, zero `sorry`, and standard axioms `[propext, Classical.choice, Quot.sound]` (recorded in `lean/verification.log`). Note scope: `ECDLPBarriers.lean` formalizes the abstract AM–GM inequalities, the normalized affine pencil $P(X) = [I_k + XC \mid XD]$, the exact $n=259$ arithmetic inequalities, and the Kronecker pullback; Theorems 4.1–4.3 (BoxGauss) are prose only.

### Run the Python verification suite
```bash
cd scripts
./run_all.sh
```
*(Requires Python 3; `F6_kiltz_audit/audit.py` requires `mpmath`, `H5` requires `sympy`. For the explicit $B = 52901$ counterexample, run `python3 B1_lemma_a1/probe.py --big --big2`.)*

### Reproduce Zhang's `Sqrt12.Theorem12` Lean 4 kernel check
```bash
cd sqrt12-verification
./reproduce_sqrt12.sh /path/to/zhang-math-repo /tmp/sqrt12-work
```
