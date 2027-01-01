import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Algebra.Order.Chebyshev
import Mathlib.Tactic

/-!
# The loss of the mesh step of `notes/gap-route.md`, section 5

Weights `t i` with sum 1 and points `p i` in a real inner product space. The loss at the mean `k = ∑ t i • p i` is
`∑ t i * ‖p i - k‖ ^ 2`. This file has the two identities for it, the bound from the distances of the points, the bound from a ball
that contains them, and that the losses of a product add.
-/

namespace GapRoute

open Finset

variable {K : Type*} [NormedAddCommGroup K] [InnerProductSpace ℝ K] {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The mean of the points with the given weights. -/
def mean (t : ι → ℝ) (p : ι → K) : K := ∑ i, t i • p i

/-- The loss: the weighted mean of the squared distances from the mean. -/
noncomputable def variance (t : ι → ℝ) (p : ι → K) : ℝ := ∑ i, t i * ‖p i - mean t p‖ ^ 2

/-- `∑ tᵢ|kᵢ - c|² = ∑ tᵢ|kᵢ - k|² + |k - c|²`, for every `c`. The weights may be negative. -/
theorem variance_center {t : ι → ℝ} (ht : ∑ i, t i = 1) (p : ι → K) (c : K) :
    ∑ i, t i * ‖p i - c‖ ^ 2 = variance t p + ‖mean t p - c‖ ^ 2 := by
  have h0 : ∑ i, t i * inner ℝ (p i - mean t p) (mean t p - c) = 0 := by
    have : ∑ i, t i • (p i - mean t p) = 0 := by
      simp only [smul_sub, sum_sub_distrib, ← sum_smul, ht, one_smul]
      exact sub_self _
    calc _ = inner ℝ (∑ i, t i • (p i - mean t p)) (mean t p - c) := by
            simp only [sum_inner, real_inner_smul_left]
      _ = 0 := by rw [this, inner_zero_left]
  have h1 : ∀ i, t i * ‖p i - c‖ ^ 2 = t i * ‖p i - mean t p‖ ^ 2
      + 2 * (t i * inner ℝ (p i - mean t p) (mean t p - c)) + t i * ‖mean t p - c‖ ^ 2 := by
    intro i
    have : p i - c = (p i - mean t p) + (mean t p - c) := by abel
    rw [this, norm_add_sq_real]
    ring
  simp only [h1, sum_add_distrib, ← mul_sum, h0, ← sum_mul, ht]
  simp [variance]

/-- `∑ tᵢ|kᵢ - k|² = ½ ∑ tᵢtⱼ|kᵢ - kⱼ|²`. -/
theorem variance_pairs {t : ι → ℝ} (ht : ∑ i, t i = 1) (p : ι → K) :
    variance t p = 1 / 2 * ∑ i, ∑ j, t i * t j * ‖p i - p j‖ ^ 2 := by
  have h : ∑ i, ∑ j, t i * t j * ‖p i - p j‖ ^ 2 = 2 * variance t p := by
    calc _ = ∑ j, t j * ∑ i, t i * ‖p i - p j‖ ^ 2 := by
            rw [sum_comm]
            refine sum_congr rfl fun j _ => ?_
            rw [mul_sum]
            exact sum_congr rfl fun i _ => by ring
      _ = ∑ j, (t j * variance t p + t j * ‖p j - mean t p‖ ^ 2) := by
            refine sum_congr rfl fun j _ => ?_
            rw [variance_center ht, norm_sub_rev (mean t p)]
            ring
      _ = 2 * variance t p := by
            rw [sum_add_distrib, ← sum_mul, ht, two_mul, one_mul]
            rfl
  rw [h]
  ring

theorem variance_nonneg {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (p : ι → K) : 0 ≤ variance t p :=
  sum_nonneg fun i _ => mul_nonneg (ht0 i) (sq_nonneg _)

/-- The constant of the note: points at distances at most `ℓ`, `p` of them, lose at most `½ℓ²(1 - 1/p)`. -/
theorem variance_le_of_dist_le {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) {p : ι → K} {ℓ : ℝ}
    (hℓ : ∀ i j, ‖p i - p j‖ ≤ ℓ) : variance t p ≤ 1 / 2 * ℓ ^ 2 * (1 - 1 / Fintype.card ι) := by
  classical
  have hcard : (0 : ℝ) < Fintype.card ι := by
    have : Nonempty ι := by
      by_contra h
      rw [not_nonempty_iff] at h
      simp at ht
    exact_mod_cast Fintype.card_pos
  have hsq : 1 / (Fintype.card ι : ℝ) ≤ ∑ i, t i ^ 2 := by
    have := sq_sum_le_card_mul_sum_sq (s := (univ : Finset ι)) (f := t)
    rw [ht, card_univ] at this
    rw [div_le_iff₀ hcard]
    linarith
  have hpair : ∑ i, ∑ j, t i * t j * ‖p i - p j‖ ^ 2 ≤ ∑ i, ∑ j, (t i * t j * ℓ ^ 2 - if i = j then t i * t j * ℓ ^ 2 else 0) := by
    refine sum_le_sum fun i _ => sum_le_sum fun j _ => ?_
    by_cases hij : i = j
    · subst hij
      simp
    · rw [if_neg hij, sub_zero]
      exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) (hℓ i j) 2) (mul_nonneg (ht0 i) (ht0 j))
  have hsum : ∑ i, ∑ j, (t i * t j * ℓ ^ 2 - if i = j then t i * t j * ℓ ^ 2 else 0) = ℓ ^ 2 * (1 - ∑ i, t i ^ 2) := by
    simp only [sum_sub_distrib, sum_ite_eq, mem_univ, if_true, ← sum_mul, ← mul_sum, ht]
    rw [show ∑ i, t i * t i = ∑ i, t i ^ 2 from sum_congr rfl fun i _ => (sq _).symm]
    ring
  rw [variance_pairs ht]
  nlinarith [mul_le_mul_of_nonneg_left hsq (sq_nonneg ℓ)]

/-- Four points, the tetrahedra of the note: `(3/8)ℓ²`. -/
theorem variance_le_tetrahedron {t : Fin 4 → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) {p : Fin 4 → K} {ℓ : ℝ}
    (hℓ : ∀ i j, ‖p i - p j‖ ≤ ℓ) : variance t p ≤ 3 / 8 * ℓ ^ 2 := by
  have := variance_le_of_dist_le ht0 ht hℓ
  norm_num at this
  linarith

/-- If a ball with centre `c` and radius `R` contains the points, the loss is at most `R²`. -/
theorem variance_le_of_ball {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) {p : ι → K} {c : K} {R : ℝ}
    (hR : ∀ i, ‖p i - c‖ ≤ R) : variance t p ≤ R ^ 2 := by
  have h := variance_center ht p c
  have h1 : ∑ i, t i * ‖p i - c‖ ^ 2 ≤ ∑ i, t i * R ^ 2 :=
    sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) (hR i) 2) (ht0 i)
  rw [← sum_mul, ht, one_mul] at h1
  nlinarith [sq_nonneg ‖mean t p - c‖]

theorem mean_prod {t : ι → ℝ} {s : κ → ℝ} (ht : ∑ i, t i = 1) (hs : ∑ j, s j = 1) (a : ι → K) (b : κ → K) :
    mean (fun x : ι × κ => t x.1 * s x.2) (fun x => a x.1 + b x.2) = mean t a + mean s b := by
  simp only [mean, Fintype.sum_prod_type, smul_add, sum_add_distrib]
  congr 1
  · refine sum_congr rfl fun i _ => ?_
    rw [← sum_smul, ← mul_sum, hs, mul_one]
  · rw [sum_comm]
    refine sum_congr rfl fun j _ => ?_
    rw [← sum_smul, ← sum_mul, ht, one_mul]

/-- The losses add for points `aᵢ + bⱼ` with weights `tᵢsⱼ`, as for a prism over a triangle. No orthogonality is needed. -/
theorem variance_prod {t : ι → ℝ} {s : κ → ℝ} (ht : ∑ i, t i = 1) (hs : ∑ j, s j = 1) (a : ι → K) (b : κ → K) :
    variance (fun x : ι × κ => t x.1 * s x.2) (fun x => a x.1 + b x.2) = variance t a + variance s b := by
  have hj : ∀ j, ∑ i, t i * ‖a i + b j - (mean t a + mean s b)‖ ^ 2 = variance t a + ‖b j - mean s b‖ ^ 2 := by
    intro j
    have h := variance_center ht a (mean t a + mean s b - b j)
    have e1 : ∀ i, a i - (mean t a + mean s b - b j) = a i + b j - (mean t a + mean s b) := fun i => by abel
    have e2 : mean t a - (mean t a + mean s b - b j) = b j - mean s b := by abel
    simpa only [e1, e2] using h
  calc _ = ∑ j, s j * ∑ i, t i * ‖a i + b j - (mean t a + mean s b)‖ ^ 2 := by
          rw [variance, mean_prod ht hs, Fintype.sum_prod_type, sum_comm]
          refine sum_congr rfl fun j _ => ?_
          rw [mul_sum]
          exact sum_congr rfl fun i _ => by ring
    _ = variance t a + variance s b := by
          simp only [hj, mul_add, sum_add_distrib, ← sum_mul, hs, one_mul]
          rfl

/-- The prism of the note: a triangle with edges at most `ℓ` times an interval of length `h`. The loss is `ℓ²/3 + (h/2)²`, and
`h = π/(c m_z)` gives the second term there. -/
theorem variance_le_prism {t : Fin 3 → ℝ} {s : Fin 2 → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) (hs0 : ∀ i, 0 ≤ s i)
    (hs : ∑ i, s i = 1) {a : Fin 3 → K} {b : Fin 2 → K} {ℓ h : ℝ} (hℓ : ∀ i j, ‖a i - a j‖ ≤ ℓ)
    (hh : ∀ i j, ‖b i - b j‖ ≤ h) :
    variance (fun x : Fin 3 × Fin 2 => t x.1 * s x.2) (fun x => a x.1 + b x.2) ≤ 1 / 3 * ℓ ^ 2 + (h / 2) ^ 2 := by
  rw [variance_prod ht hs]
  have h1 := variance_le_of_dist_le ht0 ht hℓ
  have h2 := variance_le_of_dist_le hs0 hs hh
  norm_num at h1 h2
  linarith

/-- `|G+k|² ≥ x_G + |k|²` on the convex hull of the points, for `x_G = |G|² + 2 min G·kᵢ` or less. -/
theorem le_norm_add_sq {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) {p : ι → K} {G : K} {x : ℝ}
    (hx : ∀ i, x ≤ ‖G‖ ^ 2 + 2 * inner ℝ G (p i)) : x + ‖mean t p‖ ^ 2 ≤ ‖G + mean t p‖ ^ 2 := by
  have h : x ≤ ‖G‖ ^ 2 + 2 * inner ℝ G (mean t p) := by
    calc x = ∑ i, t i * x := by rw [← sum_mul, ht, one_mul]
      _ ≤ ∑ i, t i * (‖G‖ ^ 2 + 2 * inner ℝ G (p i)) := sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hx i) (ht0 i)
      _ = ‖G‖ ^ 2 + 2 * inner ℝ G (mean t p) := by
          simp only [mul_add, sum_add_distrib, ← sum_mul, ht, one_mul, mean, inner_sum, real_inner_smul_right, mul_sum]
          congr 1
          exact sum_congr rfl fun i _ => by ring
  rw [norm_add_sq_real]
  linarith

end GapRoute
