import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

/-!
# Formalized Barriers for the December 2026 L[1/2] ECDLP Algorithms

Companion Lean 4 formalization for:
*Barriers, Concrete Costs, and Formal Verification in the December 2026 L[1/2]
Elliptic-Curve Discrete Logarithm Algorithms* (December 20, 2026; v2.0 December 21, 2026).

This file provides zero-`sorry`, standard-axiom Lean 4 proofs of five groups of
results from the paper:

1. **Theorem 2.1 (`am_gm_floor`, `additive_splitting_floor`, `equal_split_degradation`):**
   AM–GM and subadditivity floors showing why deterministic covering
   (`∑ d_i u_i ≥ n`) with product-form cost `Y^κ n^{d/2}` cannot beat
   `√(2 κ_min n λ)` via mixed-radix or additive decompositions.
2. **Theorem 2.2 (`isotropic_pencil_requires_even_k`, `even_isotropic_pencil_exists`):**
   Over any field `F` with `2 ≠ 0`, an affine 1-parameter family
   `V_X = rowspace(P(X)) ⊂ F^{2k}` (`P(X) = [I_k + X C | X D]`) of maximal
   isotropic `k`-planes with `V_{X_0} ∩ V_0 = {0}` exists **if and only if `k` is even**
   (proving Kiltz's `E^4` construction is minimal and `E^6, E^{10}` are impossible).
3. **Proposition 3.1 (`kiltz_259_Hd`, `kiltz_259_k_ge_8`, `kiltz_259_rank`,
   `kiltz_259_freq_parity_gt_2_508`, `kiltz_259_work_no_W8_gt_2_729`,
   `kiltz_259_work_conservative_gt_2_869`):**
   Exact integer arithmetic establishing Kiltz's precision lock `k ≥ 8`,
   lattice rank `r = 429`, and operation-count inequalities for Kiltz's written
   algorithm (assuming full enumeration of Theorem G.1's `2^r` parity classes
   and, for the path counts, all `2^m · 3^{mk}` endpoint/difference patterns) at `n = 259`.
4. **Corollary 4.4(2) (`kronecker_digit_pullback`, `kronecker_misses_b00_b01`):**
   The exact Kronecker-product pullback of base-`2^k` digit quadratics and an
   unconditional proof over every nontrivial commutative ring `R` that the
   single monomial `b_{0,0} b_{0,1}` cannot be represented in base-`4` digit form.
5. **v2.0 additions (§8 of the paper):** `kiltz_plane_direction_weight` (the
   Call-2 weight lemma: `u₂ = X/2 ≠ 0` and `u₃ = u₄ = 0` would force `a₀² + b₀² = 0`,
   contradicting `a₀² + b₀² = −1`), `fused_phase_third_difference`
   (`Δ_b Δ_v² Φ = 2/L ≠ 0` — the fused frequency–lattice phase is cubic),
   `triple_sum_B_49` / `triple_sum_B_49_gt` (the triple-sum tensor: target-space rank
   `R_triple = 4¹²·132500⁴ = 5.1711×10²⁷`, structural coefficient count
   `|B| = 7.1387×10⁶⁴ > 7×10⁶⁴`, and the identity `one_d⁴ = |B|`), and `ccz_gadget_identity` (the one-quaternary-coordinate
   CCZ gadget: with `ω = e^{πi/4}`, `∑_{y<4} ω^{q(y,x)} = 2ω(−1)^{x₁x₂x₃}`).

*Scope note:* `am_gm_floor` and `additive_splitting_floor` formalize the abstract
inequalities; `isotropic_pencil_requires_even_k` formalizes the normalized pencil
`P(X) = [I_k + X C | X D]` (the `O^+(2k, ℓ)` transitivity reduction is prose).
Theorems 4.1–4.3 (BoxGauss) are not formalized here.
-/

open scoped BigOperators
open Matrix

namespace ECDLPBarriers

/-! ## Section 1: Theorem 2.1 — Architectural L[1/2] Floors -/

/-- Elementary AM–GM step: `√(2 κ u d λ) ≤ κ u + (d / 2) λ` for nonnegative reals. -/
lemma single_coord_am_gm {κ u d lam : ℝ}
    (hκ : 0 ≤ κ) (hu : 0 ≤ u) (hd : 0 ≤ d) (hlam : 0 ≤ lam) :
    Real.sqrt (2 * κ * u * d * lam) ≤ κ * u + (d / 2) * lam := by
  have h1 : 0 ≤ κ * u := mul_nonneg hκ hu
  have h2 : 0 ≤ (d / 2) * lam := mul_nonneg (by linarith) hlam
  have hsum : 0 ≤ κ * u + (d / 2) * lam := add_nonneg h1 h2
  rw [Real.sqrt_le_iff]
  refine ⟨hsum, ?_⟩
  have hsq : 0 ≤ (κ * u - (d / 2) * lam) ^ 2 := sq_nonneg _
  nlinarith

/-- Subadditivity of `Real.sqrt` over finite sums of nonnegative reals. -/
lemma sqrt_sum_le_sum_sqrt {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) :
    Real.sqrt (∑ i ∈ s, f i) ≤ ∑ i ∈ s, Real.sqrt (f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    have hfa : 0 ≤ f a := hf a (Finset.mem_insert_self a s)
    have hfs : ∀ i ∈ s, 0 ≤ f i := fun i hi => hf i (Finset.mem_insert_of_mem hi)
    have hsum_s : 0 ≤ ∑ i ∈ s, f i := Finset.sum_nonneg hfs
    rw [Finset.sum_insert ha, Finset.sum_insert ha]
    have h_step : Real.sqrt (f a + ∑ i ∈ s, f i) ≤
        Real.sqrt (f a) + Real.sqrt (∑ i ∈ s, f i) := by
      rw [Real.sqrt_le_iff]
      refine ⟨add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _), ?_⟩
      have hsq : (Real.sqrt (f a) + Real.sqrt (∑ i ∈ s, f i)) ^ 2 =
          f a + ∑ i ∈ s, f i + 2 * Real.sqrt (f a) * Real.sqrt (∑ i ∈ s, f i) := by
        nlinarith [Real.sq_sqrt hfa, Real.sq_sqrt hsum_s]
      have hcross : 0 ≤ 2 * Real.sqrt (f a) * Real.sqrt (∑ i ∈ s, f i) := by
        positivity
      linarith
    linarith [ih hfs]

/-- **Theorem 2.1(1) (AM–GM floor).** Any product-form query cost
`∑ (κ_i u_i + (d_i / 2) λ)` covering `∑ d_i u_i ≥ n` satisfies
`√(2 κ_min n λ) ≤ ∑ (κ_i u_i + (d_i / 2) λ)`. -/
theorem am_gm_floor {ι : Type*} (s : Finset ι)
    (κ u d : ι → ℝ) (κ_min n lam : ℝ)
    (hκ_min : 0 ≤ κ_min) (hlam : 0 ≤ lam)
    (hκ : ∀ i ∈ s, κ_min ≤ κ i)
    (hu : ∀ i ∈ s, 0 ≤ u i)
    (hd : ∀ i ∈ s, 0 ≤ d i)
    (hcov : n ≤ ∑ i ∈ s, d i * u i) :
    Real.sqrt (2 * κ_min * n * lam) ≤ ∑ i ∈ s, (κ i * u i + (d i / 2) * lam) := by
  have hterm : ∀ i ∈ s,
      Real.sqrt (2 * κ_min * (d i * u i) * lam) ≤ κ i * u i + (d i / 2) * lam := by
    intro i hi
    have hκi : 0 ≤ κ i := le_trans hκ_min (hκ i hi)
    have h1 : Real.sqrt (2 * κ_min * (d i * u i) * lam) ≤
        Real.sqrt (2 * κ i * u i * d i * lam) := by
      apply Real.sqrt_le_sqrt
      have hdu : 0 ≤ d i * u i := mul_nonneg (hd i hi) (hu i hi)
      have h2l : 0 ≤ 2 * lam := by linarith
      nlinarith [mul_nonneg hdu h2l, hκ i hi]
    exact le_trans h1 (single_coord_am_gm hκi (hu i hi) (hd i hi) hlam)
  have hsum1 : ∑ i ∈ s, Real.sqrt (2 * κ_min * (d i * u i) * lam) ≤
      ∑ i ∈ s, (κ i * u i + (d i / 2) * lam) := Finset.sum_le_sum hterm
  have hnonneg : ∀ i ∈ s, 0 ≤ 2 * κ_min * (d i * u i) * lam := by
    intro i hi
    have := mul_nonneg (hd i hi) (hu i hi)
    positivity
  have hsub := sqrt_sum_le_sum_sqrt s (fun i => 2 * κ_min * (d i * u i) * lam) hnonneg
  have hfactor : ∑ i ∈ s, 2 * κ_min * (d i * u i) * lam =
      2 * κ_min * (∑ i ∈ s, d i * u i) * lam := by
    have : ∀ i ∈ s, 2 * κ_min * (d i * u i) * lam = (2 * κ_min * lam) * (d i * u i) := by
      intro i _; ring
    rw [Finset.sum_congr rfl this, ← Finset.mul_sum]
    ring
  have hcov_scaled : 2 * κ_min * n * lam ≤ 2 * κ_min * (∑ i ∈ s, d i * u i) * lam := by
    have hcoeff : 0 ≤ 2 * κ_min * lam := by positivity
    nlinarith
  have hfinal : Real.sqrt (2 * κ_min * n * lam) ≤
      Real.sqrt (∑ i ∈ s, 2 * κ_min * (d i * u i) * lam) := by
    rw [hfactor]
    exact Real.sqrt_le_sqrt hcov_scaled
  exact le_trans hfinal (le_trans hsub hsum1)

/-- **Theorem 2.1(2) (Additive splitting is useless).** Splitting `n ≤ ∑ m_i`
into independent positional expansions yields cost at least `√(2 κ_min n λ)`. -/
theorem additive_splitting_floor {ι : Type*} (s : Finset ι)
    (κ m : ι → ℝ) (κ_min n lam : ℝ)
    (hκ_min : 0 ≤ κ_min) (hlam : 0 ≤ lam)
    (hκ : ∀ i ∈ s, κ_min ≤ κ i)
    (hm : ∀ i ∈ s, 0 ≤ m i)
    (hcov : n ≤ ∑ i ∈ s, m i) :
    Real.sqrt (2 * κ_min * n * lam) ≤ ∑ i ∈ s, Real.sqrt (2 * κ i * m i * lam) := by
  have hmono : ∑ i ∈ s, Real.sqrt (2 * κ_min * m i * lam) ≤
      ∑ i ∈ s, Real.sqrt (2 * κ i * m i * lam) := by
    apply Finset.sum_le_sum
    intro i hi
    apply Real.sqrt_le_sqrt
    have hml : 0 ≤ 2 * m i * lam := by have := hm i hi; positivity
    nlinarith [hκ i hi]
  have hnonneg : ∀ i ∈ s, 0 ≤ 2 * κ_min * m i * lam := by
    intro i hi; have := hm i hi; positivity
  have hsub := sqrt_sum_le_sum_sqrt s (fun i => 2 * κ_min * m i * lam) hnonneg
  have hfactor : ∑ i ∈ s, 2 * κ_min * m i * lam = 2 * κ_min * (∑ i ∈ s, m i) * lam := by
    have : ∀ i ∈ s, 2 * κ_min * m i * lam = (2 * κ_min * lam) * m i := fun i _ => by ring
    rw [Finset.sum_congr rfl this, ← Finset.mul_sum]; ring
  have hcov_scaled : 2 * κ_min * n * lam ≤ ∑ i ∈ s, 2 * κ_min * m i * lam := by
    rw [hfactor]
    have : 0 ≤ 2 * κ_min * lam := by positivity
    nlinarith
  exact le_trans (Real.sqrt_le_sqrt hcov_scaled) (le_trans hsub hmono)

/-- Forced equal split into `r ≥ 1` blocks degrades the constant by `√r`. -/
theorem equal_split_degradation {r : ℕ} (hr : 0 < r) {κ n lam : ℝ}
    (hκ : 0 ≤ κ) (hn : 0 ≤ n) (hlam : 0 ≤ lam) :
    ∑ _i : Fin r, Real.sqrt (2 * κ * (n / (r : ℝ)) * lam) =
      Real.sqrt (r : ℝ) * Real.sqrt (2 * κ * n * lam) := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr
  have hterm : 2 * κ * (n / (r : ℝ)) * lam = (2 * κ * n * lam) / (r : ℝ) := by ring
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, hterm,
      Real.sqrt_div (by positivity : 0 ≤ 2 * κ * n * lam)]
  have hsqrt_ne : Real.sqrt (r : ℝ) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hr_pos)
  field_simp [hsqrt_ne]
  rw [Real.sq_sqrt (le_of_lt hr_pos)]
  ring

/-! ## Section 2: Theorem 2.2 — Affine Isotropic Pencil Parity Obstruction -/

/-- The hyperbolic split bilinear Gram matrix `G = [[0, I_k], [I_k, 0]]` on `Fin k ⊕ Fin k`. -/
def hyperbolicGram (F : Type*) [Semiring F] (k : ℕ) :
    Matrix (Fin k ⊕ Fin k) (Fin k ⊕ Fin k) F :=
  Matrix.fromBlocks 0 (1 : Matrix (Fin k) (Fin k) F) (1 : Matrix (Fin k) (Fin k) F) 0

/-- Normalized affine pencil matrix `P(X) = [I_k + X C | X D]` with `V_0 = rowspace([I_k | 0])`. -/
def pencilMatrix {F : Type*} [CommRing F] {k : ℕ}
    (C D : Matrix (Fin k) (Fin k) F) (X : F) :
    Matrix (Fin k) (Fin k ⊕ Fin k) F :=
  Matrix.of fun i => Sum.elim ((1 + X • C) i) ((X • D) i)

/-- Explicit Gram product of `P(X)` with `hyperbolicGram`:
`P(X) G P(X)ᵀ = X (D + Dᵀ) + X² (C Dᵀ + D Cᵀ)`. -/
lemma pencil_gram_eq {F : Type*} [CommRing F] {k : ℕ}
    (C D : Matrix (Fin k) (Fin k) F) (X : F) :
    pencilMatrix C D X * hyperbolicGram F k * (pencilMatrix C D X)ᵀ =
      X • (D + Dᵀ) + (X * X) • (C * Dᵀ + D * Cᵀ) := by
  ext i j
  have hPG_inl : ∀ x : Fin k,
      (pencilMatrix C D X * hyperbolicGram F k) i (Sum.inl x) = X * D i x := by
    intro x
    simp only [Matrix.mul_apply, Fintype.sum_sum_type, pencilMatrix, hyperbolicGram,
      Matrix.of_apply, Sum.elim_inl, Sum.elim_inr,
      Matrix.fromBlocks_apply₁₁, Matrix.fromBlocks_apply₂₁,
      Matrix.zero_apply, Matrix.one_apply, Matrix.smul_apply, smul_eq_mul,
      mul_zero, Finset.sum_const_zero, zero_add, mul_ite, mul_one,
      Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
  have hPG_inr : ∀ x : Fin k,
      (pencilMatrix C D X * hyperbolicGram F k) i (Sum.inr x) =
        (if i = x then 1 else 0) + X * C i x := by
    intro x
    simp only [Matrix.mul_apply, Fintype.sum_sum_type, pencilMatrix, hyperbolicGram,
      Matrix.of_apply, Sum.elim_inl, Sum.elim_inr,
      Matrix.fromBlocks_apply₁₂, Matrix.fromBlocks_apply₂₂,
      Matrix.zero_apply, Matrix.one_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
      mul_zero, Finset.sum_const_zero, add_zero, mul_ite, mul_one,
      Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
  rw [Matrix.mul_apply, Fintype.sum_sum_type]
  simp_rw [hPG_inl, hPG_inr]
  simp only [Matrix.transpose_apply, pencilMatrix, Matrix.of_apply, Sum.elim_inl, Sum.elim_inr,
    Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, Matrix.mul_apply, smul_eq_mul]
  have hS1 : ∑ x : Fin k, X * D i x * ((if j = x then 1 else 0) + X * C j x) =
      X * D i j + (X * X) * ∑ x : Fin k, D i x * C j x := by
    have hsplit : ∀ x : Fin k, X * D i x * ((if j = x then 1 else 0) + X * C j x) =
        (if j = x then X * D i x else 0) + (X * X) * (D i x * C j x) := by
      intro x; split_ifs <;> ring
    simp_rw [hsplit, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ← Finset.mul_sum]
    simp
  have hS2 : ∑ x : Fin k, ((if i = x then 1 else 0) + X * C i x) * (X * D j x) =
      X * D j i + (X * X) * ∑ x : Fin k, C i x * D j x := by
    have hsplit : ∀ x : Fin k, ((if i = x then 1 else 0) + X * C i x) * (X * D j x) =
        (if i = x then X * D j x else 0) + (X * X) * (C i x * D j x) := by
      intro x; split_ifs <;> ring
    simp_rw [hsplit, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ← Finset.mul_sum]
    simp
  rw [hS1, hS2]
  ring

/-- Isotropy of `V_X` at `X = 1` and `X = -1` forces `D` to be skew-symmetric (`Dᵀ = -D`)
whenever `2 ≠ 0` in `F`. -/
lemma skew_of_isotropic_pencil {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) {k : ℕ}
    (C D : Matrix (Fin k) (Fin k) F)
    (h1 : pencilMatrix C D 1 * hyperbolicGram F k * (pencilMatrix C D 1)ᵀ = 0)
    (hm1 : pencilMatrix C D (-1) * hyperbolicGram F k * (pencilMatrix C D (-1))ᵀ = 0) :
    Dᵀ = -D := by
  rw [pencil_gram_eq] at h1 hm1
  ext i j
  have h1' := congr_fun (congr_fun h1 i) j
  have hm1' := congr_fun (congr_fun hm1 i) j
  simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.zero_apply, smul_eq_mul,
    one_mul, neg_mul, neg_neg, Matrix.transpose_apply] at h1' hm1'
  have hsum : (2 : F) * (D i j + D j i) = 0 := by linear_combination h1' - hm1'
  have hzero : D i j + D j i = 0 := (mul_eq_zero.mp hsum).resolve_left h2
  simp only [Matrix.transpose_apply, Matrix.neg_apply]
  exact eq_neg_of_add_eq_zero_right hzero

/-- Over a field with `2 ≠ 0`, any skew-symmetric `k × k` matrix of odd size is singular. -/
lemma det_skew_odd_eq_zero {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) {k : ℕ}
    (hk : Odd k) (D : Matrix (Fin k) (Fin k) F) (hD : Dᵀ = -D) :
    D.det = 0 := by
  have hdet : D.det = -D.det := by
    calc D.det = Dᵀ.det := (Matrix.det_transpose D).symm
      _ = (-D).det := by rw [hD]
      _ = (-1 : F) ^ k * D.det := by
          rw [Matrix.det_neg, Fintype.card_fin]
      _ = -D.det := by rw [hk.neg_one_pow, neg_one_mul]
  have h2det : (2 : F) * D.det = 0 := by linear_combination hdet
  exact (mul_eq_zero.mp h2det).resolve_left h2

/-- **Theorem 2.2(a) (Isotropic Pencil Parity Obstruction).**
Let `F` be a field with `2 ≠ 0`. If `P(X) = [I_k + X C | X D]` is isotropic at
`X = ±1`, and at some `X_0 ∈ F` the subspaces `V_{X_0} = rowspace(P(X_0))` and
`V_0 = rowspace(P(0))` satisfy `V_{X_0} ∩ V_0 = {0}` with `P(X_0)` full row rank
(formalized as `v ᵥ* P(X_0) = w ᵥ* P(0) → v = 0`), then **`k` is even**. -/
theorem isotropic_pencil_requires_even_k {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) {k : ℕ}
    (C D : Matrix (Fin k) (Fin k) F)
    (h1 : pencilMatrix C D 1 * hyperbolicGram F k * (pencilMatrix C D 1)ᵀ = 0)
    (hm1 : pencilMatrix C D (-1) * hyperbolicGram F k * (pencilMatrix C D (-1))ᵀ = 0)
    {X₀ : F}
    (hdisj : ∀ v w : Fin k → F, v ᵥ* pencilMatrix C D X₀ = w ᵥ* pencilMatrix C D 0 → v = 0) :
    Even k := by
  by_contra hnot
  have hodd : Odd k := Nat.not_even_iff_odd.mp hnot
  have hskew : Dᵀ = -D := skew_of_isotropic_pencil h2 C D h1 hm1
  have hdet0 : D.det = 0 := det_skew_odd_eq_zero h2 hodd D hskew
  have hdetT0 : Dᵀ.det = 0 := by rw [Matrix.det_transpose]; exact hdet0
  obtain ⟨v, hv_ne, hv_mul⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdetT0
  let w : Fin k → F := v ᵥ* ((1 : Matrix (Fin k) (Fin k) F) + X₀ • C)
  have hvw : v ᵥ* pencilMatrix C D X₀ = w ᵥ* pencilMatrix C D 0 := by
    ext idx
    cases idx with
    | inl j =>
      simp only [Matrix.vecMul, dotProduct, pencilMatrix, Matrix.of_apply, Sum.elim_inl,
        zero_smul, add_zero, Matrix.one_apply, mul_ite, mul_one, mul_zero,
        Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte, w]
    | inr j =>
      have hj := congr_fun hv_mul j
      simp only [Matrix.mulVec, dotProduct, Matrix.transpose_apply, Pi.zero_apply] at hj
      simp only [Matrix.vecMul, dotProduct, pencilMatrix, Matrix.of_apply, Sum.elim_inr,
        Matrix.smul_apply, smul_eq_mul, zero_mul, mul_zero, Finset.sum_const_zero]
      calc ∑ i : Fin k, v i * (X₀ * D i j)
          = X₀ * ∑ i : Fin k, D i j * v i := by
              rw [Finset.mul_sum]; refine Finset.sum_congr rfl (fun i _ => by ring)
        _ = X₀ * 0 := by rw [hj]
        _ = 0 := mul_zero X₀
  exact hv_ne (hdisj v w hvw)

/-- Explicit symplectic block matrix `J_{2m}` swapping `(2b, 2b+1)` with opposite signs. -/
def blockSkew (F : Type*) [CommRing F] (m : ℕ) : Matrix (Fin (2 * m)) (Fin (2 * m)) F :=
  Matrix.of fun i j =>
    if i.val % 2 = 0 ∧ j.val = i.val + 1 then -1
    else if i.val % 2 = 1 ∧ j.val + 1 = i.val then 1
    else 0

lemma blockSkew_apply_even {F : Type*} [CommRing F] {m : ℕ} (i j : Fin (2 * m))
    (hi : i.val % 2 = 0) :
    blockSkew F m i j = if j.val = i.val + 1 then -1 else 0 := by
  simp only [blockSkew, Matrix.of_apply]
  by_cases hj : j.val = i.val + 1 <;> simp [hi, hj]

lemma blockSkew_apply_odd {F : Type*} [CommRing F] {m : ℕ} (i j : Fin (2 * m))
    (hi : i.val % 2 = 1) :
    blockSkew F m i j = if j.val + 1 = i.val then 1 else 0 := by
  simp only [blockSkew, Matrix.of_apply]
  by_cases hj : j.val + 1 = i.val <;> simp [hi, hj]

lemma blockSkew_transpose (F : Type*) [CommRing F] (m : ℕ) :
    (blockSkew F m)ᵀ = -blockSkew F m := by
  ext i j
  simp only [Matrix.transpose_apply, Matrix.neg_apply]
  rcases Nat.mod_two_eq_zero_or_one i.val with hi | hi <;>
  rcases Nat.mod_two_eq_zero_or_one j.val with hj | hj
  · rw [blockSkew_apply_even j i hj, blockSkew_apply_even i j hi]
    have h1 : i.val ≠ j.val + 1 := by omega
    have h2 : j.val ≠ i.val + 1 := by omega
    simp [h1, h2]
  · rw [blockSkew_apply_odd j i hj, blockSkew_apply_even i j hi]
    have heq : (i.val + 1 = j.val) ↔ (j.val = i.val + 1) := eq_comm
    by_cases h : j.val = i.val + 1 <;> simp [heq, h]
  · rw [blockSkew_apply_even j i hj, blockSkew_apply_odd i j hi]
    have heq : (i.val = j.val + 1) ↔ (j.val + 1 = i.val) := eq_comm
    by_cases h : j.val + 1 = i.val <;> simp [heq, h]
  · rw [blockSkew_apply_odd j i hj, blockSkew_apply_odd i j hi]
    have h1 : i.val + 1 ≠ j.val := by omega
    have h2 : j.val + 1 ≠ i.val := by omega
    simp [h1, h2]

lemma blockSkew_mul_self (F : Type*) [CommRing F] (m : ℕ) :
    blockSkew F m * blockSkew F m = -(1 : Matrix (Fin (2 * m)) (Fin (2 * m)) F) := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.neg_apply, Matrix.one_apply]
  rcases Nat.mod_two_eq_zero_or_one i.val with hi | hi
  · let i' : Fin (2 * m) := ⟨i.val + 1, by omega⟩
    have hi' : i'.val % 2 = 1 := by simp [i']; omega
    rw [Finset.sum_eq_single i']
    · rw [blockSkew_apply_even i i' hi, blockSkew_apply_odd i' j hi']
      have h1 : i'.val = i.val + 1 := rfl
      by_cases hij : i = j
      · subst hij
        have h2 : i.val + 1 = i'.val := rfl
        rw [if_pos h1, if_pos h2, if_pos rfl]
        ring
      · have h2 : j.val + 1 ≠ i'.val := fun h => hij (Fin.ext (by simp [i'] at h; omega))
        rw [if_pos h1, if_neg h2, if_neg hij]
        ring
    · intro b _ hb
      rw [blockSkew_apply_even i b hi]
      have hne : b.val ≠ i.val + 1 := fun h => hb (Fin.ext h)
      simp [hne]
    · intro h; exact absurd (Finset.mem_univ i') h
  · let i' : Fin (2 * m) := ⟨i.val - 1, by omega⟩
    have hi' : i'.val % 2 = 0 := by simp [i']; omega
    rw [Finset.sum_eq_single i']
    · rw [blockSkew_apply_odd i i' hi, blockSkew_apply_even i' j hi']
      have h1 : i'.val + 1 = i.val := by simp [i']; omega
      by_cases hij : i = j
      · subst hij
        have h2 : i.val = i'.val + 1 := h1.symm
        rw [if_pos h1, if_pos h2, if_pos rfl]
        ring
      · have h2 : j.val ≠ i'.val + 1 := fun h => hij (Fin.ext (by omega))
        rw [if_pos h1, if_neg h2, if_neg hij]
        ring
    · intro b _ hb
      rw [blockSkew_apply_odd i b hi]
      have hne : b.val + 1 ≠ i.val := fun h => hb (Fin.ext (by simp [i']; omega))
      simp [hne]
    · intro h; exact absurd (Finset.mem_univ i') h

/-- **Theorem 2.2(b) (Existence for every even `k = 2m`).**
With `C = 0` and `D = blockSkew F m`, `V_X = rowspace(P(X))` is isotropic for all `X ∈ F`
and satisfies `V_X ∩ V_{X'} = {0}` for all `X ≠ X'`. -/
theorem even_isotropic_pencil_exists (F : Type*) [Field F] (m : ℕ) :
    (∀ X : F,
      pencilMatrix (0 : Matrix (Fin (2 * m)) (Fin (2 * m)) F) (blockSkew F m) X *
      hyperbolicGram F (2 * m) *
      (pencilMatrix (0 : Matrix (Fin (2 * m)) (Fin (2 * m)) F) (blockSkew F m) X)ᵀ = 0) ∧
    (∀ X X' : F, X ≠ X' →
      ∀ v w : Fin (2 * m) → F,
        v ᵥ* pencilMatrix (0 : Matrix (Fin (2 * m)) (Fin (2 * m)) F) (blockSkew F m) X =
        w ᵥ* pencilMatrix (0 : Matrix (Fin (2 * m)) (Fin (2 * m)) F) (blockSkew F m) X' →
        v = 0 ∧ w = 0) := by
  refine ⟨?_, ?_⟩
  · intro X
    rw [pencil_gram_eq, blockSkew_transpose]
    simp
  · intro X X' hne v w hvw
    have hinl : v = w := by
      ext j
      have hj := congr_fun hvw (Sum.inl j)
      simp only [Matrix.vecMul, dotProduct, pencilMatrix, Matrix.of_apply, Sum.elim_inl,
        smul_zero, add_zero, Matrix.one_apply, mul_ite, mul_one, mul_zero,
        Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte] at hj
      exact hj
    subst hinl
    have hinr : (X - X') • (v ᵥ* blockSkew F m) = 0 := by
      ext j
      have hj := congr_fun hvw (Sum.inr j)
      simp only [Matrix.vecMul, dotProduct, pencilMatrix, Matrix.of_apply, Sum.elim_inr,
        Matrix.smul_apply, smul_eq_mul, Pi.smul_apply, Pi.zero_apply] at hj ⊢
      have h1 : ∑ i : Fin (2 * m), v i * (X * blockSkew F m i j) =
          X * ∑ i : Fin (2 * m), v i * blockSkew F m i j := by
        rw [Finset.mul_sum]; refine Finset.sum_congr rfl (fun i _ => by ring)
      have h2 : ∑ i : Fin (2 * m), v i * (X' * blockSkew F m i j) =
          X' * ∑ i : Fin (2 * m), v i * blockSkew F m i j := by
        rw [Finset.mul_sum]; refine Finset.sum_congr rfl (fun i _ => by ring)
      rw [h1, h2] at hj
      linear_combination hj
    have hdiff : X - X' ≠ 0 := sub_ne_zero.mpr hne
    have hvJ : v ᵥ* blockSkew F m = 0 := (smul_eq_zero.mp hinr).resolve_left hdiff
    have hv : v = 0 := by
      have hneg : -v = 0 := by
        calc -v = v ᵥ* -(1 : Matrix (Fin (2 * m)) (Fin (2 * m)) F) := by
              rw [Matrix.vecMul_neg, Matrix.vecMul_one]
          _ = v ᵥ* (blockSkew F m * blockSkew F m) := by rw [blockSkew_mul_self]
          _ = (v ᵥ* blockSkew F m) ᵥ* blockSkew F m := (Matrix.vecMul_vecMul v _ _).symm
          _ = 0 ᵥ* blockSkew F m := by rw [hvJ]
          _ = 0 := Matrix.zero_vecMul _
      exact neg_eq_zero.mp hneg
    exact ⟨hv, hv⟩

/-! ## Section 3: Proposition 3.1 — Concrete n = 259 Lower-Bound Arithmetic for Kiltz -/

/-- At `n = 259` (`a = 17, d = 11, g = 2, B = 65537`), `H_d = ⌊11 (4 B)^2 / 12⌋ = 62,994,776,078`. -/
theorem kiltz_259_Hd : (11 * (4 * 65537) ^ 2) / 12 = 62994776078 := by norm_num

/-- App. I.1 precision floor: with `a_tab ≥ 3` tables, `P_0 = 1138`, `b_B = 1014`, `b_A = 564`,
`P ≥ 5 * 3 * (1138 + 1014 + 3 * 564 + 12) = 57,840`, so `2 B_0 ≥ 1024 P^2 > 2^{35}`,
which prevents `(3/5)^7 · ⌈log_2(2 B_0)⌉ ≤ 1` (`3^7 · 36 > 5^7`) and locks `k ≥ 8`. -/
theorem kiltz_259_k_ge_8 :
    1024 * (5 * 3 * (1138 + 1014 + 3 * 564 + 12)) ^ 2 > 2 ^ 35 ∧
    3 ^ 7 * 36 > 5 ^ 7 := by
  constructor <;> norm_num

/-- Exact unrestricted Gaussian lattice rank `r = s + m + 2 m k = 429` at `s = 55, m = 22, k = 8`. -/
theorem kiltz_259_rank : 55 + 22 + 2 * 22 * 8 = 429 := by norm_num

/-- Without any assumption on the final radius `W_8`, enumerating all `2^m · 3^{mk}` endpoint
and difference patterns times Theorem G.1's `2^r` parity classes exceeds `2^{729}`
operations at `m = 22, k = 8, r = 429` (`2^22 · 3^176 · 2^429 = 2^{729.95}`). -/
theorem kiltz_259_work_no_W8_gt_2_729 :
    2 ^ 22 * 3 ^ (22 * 8) * 2 ^ 429 > 2 ^ 729 := by
  have h1 : 100 * 3 ^ 16 > 2 ^ 32 := by norm_num
  have hpow : (100 * 3 ^ 16) ^ 11 > (2 ^ 32) ^ 11 :=
    Nat.pow_lt_pow_left h1 (by norm_num)
  have h2 : 2 ^ 74 > 100 ^ 11 := by norm_num
  have h3 : 100 ^ 11 * 3 ^ (22 * 8) > 100 ^ 11 * 2 ^ 278 := by
    have hexp : (3 ^ 16) ^ 11 = 3 ^ (22 * 8) := by rw [← pow_mul]
    calc 100 ^ 11 * 3 ^ (22 * 8)
        = 100 ^ 11 * (3 ^ 16) ^ 11 := by rw [hexp]
      _ = (100 * 3 ^ 16) ^ 11 := (mul_pow _ _ _).symm
      _ > (2 ^ 32) ^ 11 := hpow
      _ = 2 ^ 74 * 2 ^ 278 := by rw [← pow_mul, ← pow_add]
      _ > 100 ^ 11 * 2 ^ 278 := Nat.mul_lt_mul_of_pos_right h2 (by positivity)
  have h3_176 : 3 ^ (22 * 8) > 2 ^ 278 := lt_of_mul_lt_mul_left h3 (Nat.zero_le _)
  calc 2 ^ 22 * 3 ^ (22 * 8) * 2 ^ 429
      = 3 ^ (22 * 8) * (2 ^ 22 * 2 ^ 429) := by rw [mul_comm (2 ^ 22) (3 ^ (22 * 8)), mul_assoc]
    _ > 2 ^ 278 * (2 ^ 22 * 2 ^ 429) := Nat.mul_lt_mul_of_pos_right h3_176 (by positivity)
    _ = 2 ^ 729 := by rw [← pow_add, ← pow_add]

/-- Using the exact stalled App. E recurrence radius `W_8 ≈ 81.5` (cube `{0,…,81}^m`),
enumerating all `2^m · 3^{mk} · 82^m` patterns times `2^r` parity classes exceeds `2^{869}`
operations (`2^{869.82}`). -/
theorem kiltz_259_work_conservative_gt_2_869 :
    2 ^ 22 * 3 ^ (22 * 8) * (81 + 1) ^ 22 * 2 ^ 429 > 2 ^ 869 := by
  have hbase : 2 ^ 22 * 3 ^ (22 * 8) * (81 + 1) ^ 22 = 1076004 ^ 22 := by
    have h1 : 3 ^ (22 * 8) = (3 ^ 8) ^ 22 := by rw [← pow_mul, mul_comm]
    rw [h1, ← mul_pow, ← mul_pow]
    norm_num
  have h1 : 1076004 > 2 ^ 20 := by norm_num
  have h : 2 ^ 22 * 3 ^ (22 * 8) * (81 + 1) ^ 22 > 2 ^ 440 := by
    rw [hbase]
    calc 1076004 ^ 22 > (2 ^ 20) ^ 22 := Nat.pow_lt_pow_left h1 (by norm_num)
      _ = 2 ^ 440 := by rw [← pow_mul]
  calc 2 ^ 22 * 3 ^ (22 * 8) * (81 + 1) ^ 22 * 2 ^ 429
      > 2 ^ 440 * 2 ^ 429 := Nat.mul_lt_mul_of_pos_right h (by positivity)
    _ = 2 ^ 869 := by rw [← pow_add]

/-- Even ignoring the short-box path count `N_p` completely, enumerating the `g = 2` digit-table
frequencies `(16 (H_d + 1))^2` times `2^{429}` parity classes exceeds `2^{508}` operations. -/
theorem kiltz_259_freq_parity_gt_2_508 :
    (16 * (62994776078 + 1)) ^ 2 * 2 ^ 429 > 2 ^ 508 := by
  have h : (16 * (62994776078 + 1)) ^ 2 > 2 ^ 79 := by norm_num
  have hpos : 0 < 2 ^ 429 := by positivity
  calc (16 * (62994776078 + 1)) ^ 2 * 2 ^ 429
      > 2 ^ 79 * 2 ^ 429 := Nat.mul_lt_mul_of_pos_right h hpos
    _ = 2 ^ 508 := by rw [← pow_add]

/-! ## Section 4: Corollary 4.4(2) — Kronecker Digit-Compression Obstruction -/

/-- **Corollary 4.4(2a) (Kronecker pullback identity).**
Writing `y_a = ∑_{j < k} 2^j b_{a,j}` pulls any quadratic form `∑ A_{a,c} y_a y_c`
back to the Kronecker-product form `∑ (A_{a,c} 2^{j+j'}) b_{a,j} b_{c,j'}`. -/
theorem kronecker_digit_pullback {R : Type*} [CommRing R] {d k : ℕ}
    (A : Matrix (Fin d) (Fin d) R) (b : Fin d → Fin k → R) :
    (∑ a : Fin d, ∑ c : Fin d,
        A a c * (∑ j : Fin k, (2 : R) ^ j.val * b a j) *
                (∑ j' : Fin k, (2 : R) ^ j'.val * b c j')) =
    ∑ a : Fin d, ∑ c : Fin d, ∑ j : Fin k, ∑ j' : Fin k,
        (A a c * (2 : R) ^ (j.val + j'.val)) * b a j * b c j' := by
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun c _ => ?_
  rw [Finset.mul_sum]
  simp_rw [Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun j' _ => ?_
  rw [pow_add]
  ring

/-- **Corollary 4.4(2b) (Non-representability of `b_{0,0} b_{0,1}`).**
Over **every** nontrivial commutative ring `R` (in particular `ZMod N` for every `N ≥ 2`),
no quadratic polynomial `Q(y) = ∑ A_{a,c} y_a y_c + ∑ L_a y_a + c_0` in base-`4` digits
`y_a = b_{a,0} + 2 b_{a,1}` can equal the single monomial `b_{0,0} b_{0,1}` on `{0,1}^{2d}`. -/
theorem kronecker_misses_b00_b01 {R : Type*} [CommRing R] [Nontrivial R] {d : ℕ} (hd : 0 < d) :
    ¬ ∃ (A : Matrix (Fin d) (Fin d) R) (L : Fin d → R) (c₀ : R),
      ∀ b : Fin d → Fin 2 → R,
        (∀ a j, b a j = 0 ∨ b a j = 1) →
        (∑ a : Fin d, ∑ c : Fin d,
            A a c * (b a 0 + 2 * b a 1) * (b c 0 + 2 * b c 1)) +
          (∑ a : Fin d, L a * (b a 0 + 2 * b a 1)) + c₀ =
        b ⟨0, hd⟩ 0 * b ⟨0, hd⟩ 1 := by
  rintro ⟨A, L, c₀, hQ⟩
  let z0 : Fin d := ⟨0, hd⟩
  let mkB (x y : R) : Fin d → Fin 2 → R :=
    fun a j => if a = z0 then (if j = 0 then x else y) else 0
  have eval_mkB : ∀ (x y : R),
      (x = 0 ∨ x = 1) → (y = 0 ∨ y = 1) →
      A z0 z0 * (x + 2 * y) * (x + 2 * y) + L z0 * (x + 2 * y) + c₀ = x * y := by
    intro x y hx hy
    have hbin : ∀ a j, mkB x y a j = 0 ∨ mkB x y a j = 1 := by
      intro a j
      simp only [mkB]
      split_ifs <;> simp [hx, hy]
    have h := hQ (mkB x y) hbin
    have hsum1 : ∑ a : Fin d, ∑ c : Fin d,
        A a c * (mkB x y a 0 + 2 * mkB x y a 1) * (mkB x y c 0 + 2 * mkB x y c 1) =
        A z0 z0 * (x + 2 * y) * (x + 2 * y) := by
      rw [Finset.sum_eq_single z0]
      · rw [Finset.sum_eq_single z0]
        · simp [mkB]
        · intro c _ hc; simp [mkB, hc]
        · intro hmem; exact absurd (Finset.mem_univ z0) hmem
      · intro a _ ha
        refine Finset.sum_eq_zero fun c _ => ?_
        simp [mkB, ha]
      · intro hmem; exact absurd (Finset.mem_univ z0) hmem
    have hsum2 : ∑ a : Fin d, L a * (mkB x y a 0 + 2 * mkB x y a 1) =
        L z0 * (x + 2 * y) := by
      rw [Finset.sum_eq_single z0]
      · simp [mkB]
      · intro a _ ha; simp [mkB, ha]
      · intro hmem; exact absurd (Finset.mem_univ z0) hmem
    rw [hsum1, hsum2] at h
    simpa [mkB] using h
  have h00 := eval_mkB 0 0 (Or.inl rfl) (Or.inl rfl)
  have h10 := eval_mkB 1 0 (Or.inr rfl) (Or.inl rfl)
  have h01 := eval_mkB 0 1 (Or.inl rfl) (Or.inr rfl)
  have h11 := eval_mkB 1 1 (Or.inr rfl) (Or.inr rfl)
  have hzero : (1 : R) = 0 := by
    linear_combination -h11 + 3 * h01 - 3 * h10 + h00
  exact one_ne_zero hzero

/-! ## Section 7: Wave-9 additions — Call-2 weight, CCZ gadget, cubic phase, triple-sum |B| -/

/-- **Call 2 weight lemma (KS-SPINE).** In Kiltz's `E^4` plane basis the direction is
`u(X) = e₁ + X d₂ = (1, X/2, a₀ + X b₀/2, b₀ − X a₀/2)` with `a₀² + b₀² = −1`.
For `X ≠ 0` the direction has weight `≥ 3`: `u₂ = X/2 ≠ 0` (and `u₁ = 1`), while
`u₃ = u₄ = 0` would force `2(a₀² + b₀²) = 0`, hence `−2 = 0`, a contradiction. -/
theorem kiltz_plane_direction_weight {F : Type*} [Field F] (h2 : (2 : F) ≠ 0)
    (a0 b0 X : F) (h : a0 ^ 2 + b0 ^ 2 = -1) (hX : X ≠ 0) :
    X / 2 ≠ 0 ∧ ¬ (a0 + X * b0 / 2 = 0 ∧ b0 - X * a0 / 2 = 0) := by
  constructor
  · exact div_ne_zero hX h2
  · rintro ⟨h3, h4⟩
    have h3' : 2 * a0 + X * b0 = 0 := by
      have hh := h3
      field_simp at hh
      linear_combination hh
    have h4' : 2 * b0 - X * a0 = 0 := by
      have hh := h4
      field_simp at hh
      linear_combination hh
    have hsum : (2 : F) * (a0 ^ 2 + b0 ^ 2) = 0 := by
      linear_combination a0 * h3' + b0 * h4'
    rw [h] at hsum
    have hzero : (2 : F) = 0 := by linear_combination -hsum
    exact h2 hzero

/-- **Fused phase is cubic (BG-FUSE).** For `Φ(b,v,w) = a v² + c v + e + b(v² + w²)/L`
with `Q(v) = a v² + c v + e` an arbitrary quadratic, the mixed third difference
`Δ_b Δ_v² Φ = 2/L ≠ 0`. The Hessian `∂²Φ/∂b∂v = 2v/L` is not constant, so no affine
change of coordinates makes `Φ` a quadratic form. -/
theorem fused_phase_third_difference {F : Type*} [Field F] (L : F) (hL : L ≠ 0)
    (a c e b v w : F) :
    let Φ : F → F → F → F := fun b v w => a * v ^ 2 + c * v + e + b * (v ^ 2 + w ^ 2) / L
    (Φ (b + 1) (v + 2) w - 2 * Φ (b + 1) (v + 1) w + Φ (b + 1) v w)
      - (Φ b (v + 2) w - 2 * Φ b (v + 1) w + Φ b v w) = 2 / L := by
  dsimp only
  field_simp
  ring

/-- **The §5.2–§5.3 triple-sum tensor (KS-1b / KS-SPINE).** At `a* = 49`, `b = 256`,
`det = (a+4)(a+1)² = 132500`: the rank-4 triple-sum tensor has target-space rank
(dimension) `R_triple = 4¹² · det⁴ = 5.1711×10²⁷`; the structural coefficient count is
`|B| = R_triple · b⁴ · ((a*)⁴ b)³ = 7.1387×10⁶⁴` (the unknowns of (15.1) are the
`C(D₁ + M, M)` monomials with `M = |B|`); and the 1-D replacement tensor
`4³·det·4⁴·(4a)³` satisfies `one_d⁴ = |B|` (the fourth-power identity check). -/
theorem triple_sum_B_49 :
    (4 ^ 12 * 132500 ^ 4) = 5171105628160000000000000000 ∧
    (4 ^ 12 * 132500 ^ 4) * 256 ^ 4 * (49 ^ 4 * 256) ^ 3
      = 71386506088817947455212037321241132684206156021760000000000000000 ∧
    (4 ^ 3 * 132500 * 4 ^ 4 * (4 * 49) ^ 3) ^ 4
      = (4 ^ 12 * 132500 ^ 4) * 256 ^ 4 * (49 ^ 4 * 256) ^ 3 := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num

/-- The same bound as an inequality: `|B| > 7 × 10⁶⁴` at `a* = 49`. -/
theorem triple_sum_B_49_gt :
    (71386506088817947455212037321241132684206156021760000000000000000 : ℕ) > 7 * 10 ^ 64 := by
  norm_num

/-- The eighth root of unity `ω = e^{πi/4}`. -/
noncomputable def omega8 : ℂ := Complex.exp (Real.pi * Complex.I / 4)

lemma omega8_pow_four : omega8 ^ 4 = -1 := by
  unfold omega8
  rw [← Complex.exp_nat_mul]
  have h : ((4 : ℕ) : ℂ) * (Real.pi * Complex.I / 4) = Real.pi * Complex.I := by
    ring
  rw [h, Complex.exp_pi_mul_I]

/-- The CCZ gadget phase `q(y,x) mod 8`: a quadratic form on one 4-valued coordinate
`y ∈ {0,1,2,3}` and three Boolean inputs `x ∈ {0,1}³`. -/
def cczQ (y x1 x2 x3 : ℕ) : ℕ :=
  (y ^ 2 + y * (3 * x1 + 4 * x2 + 4 * x3) + 7 * x1 + 4 * x2 + 4 * x3
    + 6 * x1 * x2 + 6 * x1 * x3) % 8

/-- **The one-quaternary-coordinate CCZ gadget (BG-E).** With `ω = e^{πi/4}`, for every
`x ∈ {0,1}³`, `∑_{y=0}^{3} ω^{q(y,x)} = 2 ω (−1)^{x₁x₂x₃}`: one 4-valued coordinate
with a quadratic phase represents the cubic Boolean phase `(−1)^{x₁x₂x₃}`. -/
theorem ccz_gadget_identity (x1 x2 x3 : ℕ)
    (h1 : x1 = 0 ∨ x1 = 1) (h2 : x2 = 0 ∨ x2 = 1) (h3 : x3 = 0 ∨ x3 = 1) :
    ∑ y ∈ Finset.range 4, omega8 ^ (cczQ y x1 x2 x3)
      = 2 * omega8 * (-1) ^ (x1 * x2 * x3) := by
  have h4 : omega8 ^ 4 = -1 := omega8_pow_four
  have h5 : omega8 ^ 5 = -omega8 := by
    rw [show (5 : ℕ) = 4 + 1 by norm_num, pow_add, h4]; ring
  have h7 : omega8 ^ 7 = -(omega8 ^ 3) := by
    rw [show (7 : ℕ) = 4 + 3 by norm_num, pow_add, h4]; ring
  rcases h1 with rfl | rfl <;> rcases h2 with rfl | rfl <;> rcases h3 with rfl | rfl <;>
    simp [cczQ, Finset.sum_range_succ, h4, h5, h7] <;> ring


/-! ## Audit Checks -/

#print axioms am_gm_floor
#print axioms additive_splitting_floor
#print axioms equal_split_degradation
#print axioms isotropic_pencil_requires_even_k
#print axioms even_isotropic_pencil_exists
#print axioms kiltz_259_Hd
#print axioms kiltz_259_k_ge_8
#print axioms kiltz_259_rank
#print axioms kiltz_259_work_no_W8_gt_2_729
#print axioms kiltz_259_work_conservative_gt_2_869
#print axioms kiltz_259_freq_parity_gt_2_508
#print axioms kronecker_digit_pullback
#print axioms kronecker_misses_b00_b01

#print axioms kiltz_plane_direction_weight
#print axioms fused_phase_third_difference
#print axioms triple_sum_B_49
#print axioms triple_sum_B_49_gt
#print axioms ccz_gadget_identity

end ECDLPBarriers
