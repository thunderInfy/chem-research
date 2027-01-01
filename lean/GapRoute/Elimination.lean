import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic

/-!
# The two eliminations of Lemma 6 of `notes/gap-route.md`

The variables are `x` on `J` and `y` on `I`, both finite, and `w` on `Q`, in any real inner product space `F`. So `Q` may be
infinite. `F` is not assumed complete: the square is completed with a given `w`, and no minimiser over `F` is used. Nor is `A`
inverted: `y` is compared with `-X x`.
-/

namespace GapRoute

open Matrix Finset

variable {J I N : Type*} [Fintype J] [Fintype I] [Fintype N]

/-- The square of the Frobenius norm. -/
def frobSq (R : Matrix I J ℝ) : ℝ := ∑ i, ∑ j, R i j ^ 2

theorem dotProduct_self_eq (x : J → ℝ) : x ⬝ᵥ x = ∑ j, x j ^ 2 := by simp [dotProduct, sq]

theorem dotProduct_self_nonneg' (x : J → ℝ) : 0 ≤ x ⬝ᵥ x := by
  rw [dotProduct_self_eq]
  positivity

theorem mulVec_sq_le (R : Matrix I J ℝ) (x : J → ℝ) : (R *ᵥ x) ⬝ᵥ (R *ᵥ x) ≤ frobSq R * (x ⬝ᵥ x) := by
  rw [dotProduct_self_eq, dotProduct_self_eq, frobSq, sum_mul]
  exact sum_le_sum fun i _ => sum_mul_sq_le_sq_mul_sq univ (R i) x

theorem dotProduct_transpose_mulVec (M : Matrix I J ℝ) (x : J → ℝ) (y : I → ℝ) : x ⬝ᵥ (Mᵀ *ᵥ y) = y ⬝ᵥ (M *ᵥ x) := by
  rw [mulVec_transpose, dotProduct_comm, ← dotProduct_mulVec]

/-- What is left on `J` after `y` is eliminated with the help of a matrix `X`, before the last estimate. -/
theorem eliminate_finite [DecidableEq J] (A : Matrix I I ℝ) (B X : Matrix I J ℝ) {a : ℝ} (ha : 0 < a) (hsymm : A.IsSymm)
    (hA : ∀ y : I → ℝ, a * (y ⬝ᵥ y) ≤ y ⬝ᵥ A *ᵥ y) (x : J → ℝ) (y : I → ℝ) :
    -(x ⬝ᵥ (Xᵀ * B + Bᵀ * X - Xᵀ * A * X + (frobSq (B - A * X) / a) • (1 : Matrix J J ℝ)) *ᵥ x)
      ≤ y ⬝ᵥ A *ᵥ y + 2 * (y ⬝ᵥ B *ᵥ x) := by
  obtain ⟨z, hz⟩ : ∃ z, z = X *ᵥ x := ⟨_, rfl⟩
  obtain ⟨u, hu⟩ : ∃ u, u = y + z := ⟨_, rfl⟩
  obtain ⟨r, hr⟩ : ∃ r, r = (B - A * X) *ᵥ x := ⟨_, rfl⟩
  have hy : y = u - z := by rw [hu]; abel
  have hBx : B *ᵥ x = r + A *ᵥ z := by
    rw [hr, hz, sub_mulVec, mulVec_mulVec]
    abel
  have hAs : u ⬝ᵥ A *ᵥ z = z ⬝ᵥ A *ᵥ u := by
    have := dotProduct_transpose_mulVec A z u
    rw [hsymm.eq] at this
    exact this.symm
  have hform : x ⬝ᵥ (Xᵀ * B + Bᵀ * X - Xᵀ * A * X + (frobSq (B - A * X) / a) • (1 : Matrix J J ℝ)) *ᵥ x
      = 2 * (z ⬝ᵥ B *ᵥ x) - z ⬝ᵥ A *ᵥ z + frobSq (B - A * X) / a * (x ⬝ᵥ x) := by
    have e1 : x ⬝ᵥ (Xᵀ * B) *ᵥ x = z ⬝ᵥ B *ᵥ x := by
      rw [← mulVec_mulVec, dotProduct_transpose_mulVec, hz, dotProduct_comm]
    have e2 : x ⬝ᵥ (Bᵀ * X) *ᵥ x = z ⬝ᵥ B *ᵥ x := by
      rw [← mulVec_mulVec, dotProduct_transpose_mulVec, hz]
    have e3 : x ⬝ᵥ (Xᵀ * A * X) *ᵥ x = z ⬝ᵥ A *ᵥ z := by
      rw [Matrix.mul_assoc, ← mulVec_mulVec, dotProduct_transpose_mulVec, ← mulVec_mulVec, hz, dotProduct_comm]
    rw [add_mulVec, sub_mulVec, add_mulVec, smul_mulVec, one_mulVec, dotProduct_add, dotProduct_sub, dotProduct_add, e1, e2, e3,
      dotProduct_smul, smul_eq_mul]
    ring
  have hr2 : r ⬝ᵥ r ≤ frobSq (B - A * X) * (x ⬝ᵥ x) := by rw [hr]; exact mulVec_sq_le _ _
  -- the square `a |u + r/a|²`
  have hsq : 0 ≤ a * (u ⬝ᵥ u) + 2 * (u ⬝ᵥ r) + r ⬝ᵥ r / a := by
    have := dotProduct_self_nonneg' (a • u + r)
    simp only [add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul, smul_eq_mul, dotProduct_comm r u] at this
    have h2 : a * (u ⬝ᵥ u) + 2 * (u ⬝ᵥ r) + r ⬝ᵥ r / a
        = (a * (a * (u ⬝ᵥ u)) + a * (u ⬝ᵥ r) + (a * (u ⬝ᵥ r) + r ⬝ᵥ r)) / a := by
      field_simp
      ring
    rw [h2]
    exact div_nonneg (by linarith) ha.le
  have hdiv : r ⬝ᵥ r / a ≤ frobSq (B - A * X) / a * (x ⬝ᵥ x) := by
    rw [div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right hr2 ha.le
  have hAu := hA u
  rw [hform, hy, hBx]
  simp only [mulVec_sub, sub_dotProduct, dotProduct_sub, dotProduct_add, hAs]
  linarith

/-- **Both eliminations.** `D₀`, `B₀`, `A₀` are the blocks `JJ`, `IJ`, `II` of `H - β`, `q` is the form of the block `QQ`, and
`C₁`, `C₂` couple `J` and `I` to `Q`. `E₁₁`, `E₂₁`, `E₂₂` are the blocks of a matrix whose form is at least that of the coupling.
If the matrix on `J` is nonnegative, so is the whole form where `Tᵀ x = 0`. -/
theorem two_eliminations [DecidableEq J] {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F]
    (D₀ E₁₁ : Matrix J J ℝ) (B₀ E₂₁ X : Matrix I J ℝ) (A₀ E₂₂ : Matrix I I ℝ) (T : Matrix J N ℝ)
    (C₁ : (J → ℝ) →ₗ[ℝ] F) (C₂ : (I → ℝ) →ₗ[ℝ] F) (q : F → ℝ) {c a : ℝ} (hc : 0 < c) (ha : 0 < a)
    (hq : ∀ w, c * ‖w‖ ^ 2 ≤ q w)
    (hE : ∀ x y, ‖C₁ x + C₂ y‖ ^ 2 ≤ x ⬝ᵥ E₁₁ *ᵥ x + 2 * (y ⬝ᵥ E₂₁ *ᵥ x) + y ⬝ᵥ E₂₂ *ᵥ y)
    (hsymm : (A₀ - c⁻¹ • E₂₂).IsSymm)
    (hA : ∀ y : I → ℝ, a * (y ⬝ᵥ y) ≤ y ⬝ᵥ (A₀ - c⁻¹ • E₂₂) *ᵥ y)
    (hW : (D₀ - c⁻¹ • E₁₁ + (1 / 2 : ℝ) • (T * Tᵀ)
      - (Xᵀ * (B₀ - c⁻¹ • E₂₁) + (B₀ - c⁻¹ • E₂₁)ᵀ * X - Xᵀ * (A₀ - c⁻¹ • E₂₂) * X)
      - (frobSq (B₀ - c⁻¹ • E₂₁ - (A₀ - c⁻¹ • E₂₂) * X) / a) • (1 : Matrix J J ℝ)).PosSemidef)
    {x : J → ℝ} (hx : Tᵀ *ᵥ x = 0) (y : I → ℝ) (w : F) :
    0 ≤ x ⬝ᵥ D₀ *ᵥ x + 2 * (y ⬝ᵥ B₀ *ᵥ x) + y ⬝ᵥ A₀ *ᵥ y + 2 * inner ℝ w (C₁ x + C₂ y) + q w := by
  have h1 := eliminate_finite _ (B₀ - c⁻¹ • E₂₁) X ha hsymm hA x y
  have h2 := hW.dotProduct_mulVec_nonneg x
  have hT : x ⬝ᵥ (T * Tᵀ) *ᵥ x = 0 := by rw [← mulVec_mulVec, hx, mulVec_zero, dotProduct_zero]
  simp only [star_trivial, sub_mulVec, add_mulVec, smul_mulVec, dotProduct_sub, dotProduct_add, dotProduct_smul, hT,
    smul_eq_mul] at h1 h2
  -- the square `c |w + C/c|²`
  have hsq : 0 ≤ c * ‖w‖ ^ 2 + 2 * inner ℝ w (C₁ x + C₂ y) + c⁻¹ * ‖C₁ x + C₂ y‖ ^ 2 := by
    have h3 : c * ‖w‖ ^ 2 + 2 * inner ℝ w (C₁ x + C₂ y) + c⁻¹ * ‖C₁ x + C₂ y‖ ^ 2
        = c * ‖w + c⁻¹ • (C₁ x + C₂ y)‖ ^ 2 := by
      rw [norm_add_sq_real w, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
      field_simp
    rw [h3]
    positivity
  have h4 := mul_le_mul_of_nonneg_left (hE x y) (inv_nonneg.2 hc.le)
  have h5 := hq w
  linarith

end GapRoute
