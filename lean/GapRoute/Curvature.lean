import GapRoute.PlaneWave
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.Convex.Jensen

/-!
# Lemma 6' of `notes/gap-route-general.md`: the mesh step with curvature

With a nonlocal potential that depends on `k` the blocks are no longer affine plus `|k|²`. What is used instead is a bound `C₂|f|²` on
the second derivative of `⟨f, V_nl(k) f⟩` along segments. The loss is then `(1 + C₂/2) L` in place of `L`.

The bound on the second derivative is a hypothesis here. So is the bound of the form at the vertices. What the conclusion says about
the levels of `H(k)` is min-max and not in Lean.
-/

namespace GapRoute

open Finset

variable {K Λ ι : Type*} [NormedAddCommGroup K] [InnerProductSpace ℝ K] [Fintype ι]

/-! ## Concavity -/

/-- `φ` is continuous on `D`, and inside every segment of `D` it has a second derivative along the segment, at most `M`. Nothing is
asked of derivatives at the ends of a segment, or across it. -/
def CurvatureLE (φ : K → ℝ) (D : Set K) (M : ℝ) : Prop :=
  ContinuousOn φ D ∧ ∀ k ∈ D, ∀ ξ : K, ‖ξ‖ = 1 → ∀ s > 0, k + s • ξ ∈ D → ∃ φ' φ'' : ℝ → ℝ, ∀ t ∈ Set.Ioo 0 s,
    HasDerivAt (fun t : ℝ => φ (k + t • ξ)) (φ' t) t ∧ HasDerivAt φ' (φ'' t) t ∧ φ'' t ≤ M

/-- The step from the concave function `φ - C|k|²` to `φ`: the loss is `C ∑ tᵢ|kᵢ - k|²`. -/
theorem mean_ge_of_concave {φ : K → ℝ} {C : ℝ} {p : ι → K}
    (h : ConcaveOn ℝ (convexHull ℝ (Set.range p)) fun k => φ k - C * ‖k‖ ^ 2)
    {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) : ∑ i, t i * φ (p i) - C * variance t p ≤ φ (mean t p) := by
  have h1 := h.le_map_sum (t := Finset.univ) (w := t) (p := p) (fun i _ => ht0 i) ht
    fun i _ => subset_convexHull ℝ _ (Set.mem_range_self i)
  have h2 := variance_center ht p 0
  simp only [sub_zero] at h2
  have h3 : ∑ i, t i • (φ (p i) - C * ‖p i‖ ^ 2) = ∑ i, t i * φ (p i) - C * ∑ i, t i * ‖p i‖ ^ 2 := by
    rw [mul_sum, ← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by rw [smul_eq_mul]; ring
  rw [h3, h2] at h1
  change _ ≤ φ (mean t p) - C * ‖mean t p‖ ^ 2 at h1
  linarith

/-- A second derivative at most `M` inside every segment, and continuity, make `φ - (M/2)|k|²` concave, ends of segments included. -/
theorem concaveOn_of_curvature {φ : K → ℝ} {D : Set K} {M : ℝ} (hD : Convex ℝ D) (h : CurvatureLE φ D M) :
    ConcaveOn ℝ D fun k => φ k - M / 2 * ‖k‖ ^ 2 := by
  refine ⟨hD, fun x hx y hy a b ha hb hab => ?_⟩
  rcases eq_or_ne x y with rfl | hxy
  · rw [← add_smul, ← add_smul, hab, one_smul, one_smul]
  obtain ⟨s, hs⟩ : ∃ s, s = ‖y - x‖ := ⟨_, rfl⟩
  have hs0 : 0 < s := by rw [hs]; exact norm_pos_iff.2 (sub_ne_zero.2 hxy.symm)
  obtain ⟨ξ, hξ⟩ : ∃ ξ, ξ = s⁻¹ • (y - x) := ⟨_, rfl⟩
  have hξ1 : ‖ξ‖ = 1 := by rw [hξ, norm_smul, ← hs, norm_inv, Real.norm_of_nonneg hs0.le, inv_mul_cancel₀ hs0.ne']
  have hsξ : s • ξ = y - x := by rw [hξ, smul_smul, mul_inv_cancel₀ hs0.ne', one_smul]
  have hy' : x + s • ξ = y := by rw [hsξ]; abel
  have hmem : ∀ t ∈ Set.Icc 0 s, x + t • ξ ∈ D := fun t ht => by
    have := hD hx hy (a := 1 - t / s) (b := t / s) (sub_nonneg.2 ((div_le_one hs0).2 ht.2)) (div_nonneg ht.1 hs0.le) (by ring)
    convert this using 1
    rw [hξ, smul_smul, sub_smul, one_smul, smul_sub, div_eq_mul_inv]
    abel
  obtain ⟨φ', φ'', hφ⟩ := h.2 x hx ξ hξ1 s hs0 (by rwa [hy'])
  -- `|x + tξ|²` is a polynomial in `t`
  have hsq : ∀ t : ℝ, ‖x + t • ξ‖ ^ 2 = ‖x‖ ^ 2 + 2 * inner ℝ x ξ * t + t ^ 2 := fun t => by
    rw [norm_add_sq_real, inner_smul_right, norm_smul, hξ1, mul_one, Real.norm_eq_abs, sq_abs]
    ring
  have hc : ConcaveOn ℝ (Set.Icc 0 s) fun t : ℝ => φ (x + t • ξ) - M / 2 * (‖x‖ ^ 2 + 2 * inner ℝ x ξ * t + t ^ 2) := by
    refine concaveOn_of_hasDerivWithinAt2_nonpos (f' := fun t => φ' t - M / 2 * (2 * inner ℝ x ξ + 2 * t))
      (f'' := fun t => φ'' t - M) (convex_Icc 0 s) ?_ (fun t ht => ?_) (fun t ht => ?_) fun t ht => ?_
    · refine ContinuousOn.sub (h.1.comp (by fun_prop) hmem) (by fun_prop)
    · rw [interior_Icc] at ht
      have h1 : HasDerivAt (fun t : ℝ => ‖x‖ ^ 2 + 2 * inner ℝ x ξ * t + t ^ 2) (2 * inner ℝ x ξ + 2 * t) t := by
        have := (((hasDerivAt_id t).const_mul (2 * inner ℝ x ξ)).const_add (‖x‖ ^ 2)).add (hasDerivAt_pow 2 t)
        simpa using this
      exact ((hφ t ht).1.sub (h1.const_mul (M / 2))).hasDerivWithinAt
    · rw [interior_Icc] at ht
      have h1 : HasDerivAt (fun t : ℝ => M / 2 * (2 * inner ℝ x ξ + 2 * t)) M t := by
        have := (((hasDerivAt_id t).const_mul 2).const_add (2 * inner ℝ x ξ)).const_mul (M / 2)
        simpa using this
      exact ((hφ t ht).2.1.sub h1).hasDerivWithinAt
    · rw [interior_Icc] at ht
      exact sub_nonpos.2 (hφ t ht).2.2
  have key := hc.2 (Set.left_mem_Icc.2 hs0.le) (Set.right_mem_Icc.2 hs0.le) ha hb hab
  simp only [← hsq, smul_eq_mul, mul_zero, zero_add, zero_smul, add_zero, hy', ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    zero_pow] at key
  have hpt : x + (b * s) • ξ = a • x + b • y := by
    rw [mul_smul, hsξ, smul_sub, ← sub_eq_of_eq_add hab.symm, sub_smul, one_smul]
    abel
  rw [hpt] at key
  simpa only [smul_eq_mul] using key

/-! ## The form -/

omit [InnerProductSpace ℝ K] in
/-- The form domain does not depend on `k`. -/
theorem InDomain.of_point {g : Λ → K} {k : K} {f : Λ → ℂ} (h : InDomain g k f) (k' : K) : InDomain g k' f := by
  refine ⟨h.1, Summable.of_nonneg_of_le (fun G => by positivity) (fun G => ?_) ((h.2.mul_left 2).add (h.1.mul_left (2 * ‖k' - k‖ ^ 2)))⟩
  have h1 : ‖g G + k'‖ ≤ ‖g G + k‖ + ‖k' - k‖ := by
    have : g G + k' = (g G + k) + (k' - k) := by abel
    rw [this]
    exact norm_add_le _ _
  have h2 : ‖g G + k'‖ ^ 2 ≤ 2 * ‖g G + k‖ ^ 2 + 2 * ‖k' - k‖ ^ 2 := by
    nlinarith [sq_nonneg (‖g G + k‖ - ‖k' - k‖), norm_nonneg (g G + k')]
  nlinarith [mul_le_mul_of_nonneg_right h2 (sq_nonneg ‖f G‖)]

/-- For the local form nothing but the variance is lost, and exactly that. -/
theorem form_mean [AddCommGroup Λ] {t : ι → ℝ} (ht : ∑ i, t i = 1) (p : ι → K) {g : Λ → K} {v : Λ → ℝ} {f : Λ → ℂ}
    (hdom : InDomain g (mean t p) f) :
    form g v (mean t p) f = ∑ i, t i * form g v (p i) f - variance t p * ∑' G, ‖f G‖ ^ 2 := by
  have h1 : ∀ G, ‖g G + mean t p‖ ^ 2 * ‖f G‖ ^ 2 = ∑ i, t i * (‖g G + p i‖ ^ 2 * ‖f G‖ ^ 2) - variance t p * ‖f G‖ ^ 2 := fun G => by
    have := variance_center ht p (-g G)
    simp only [sub_neg_eq_add, add_comm _ (g G)] at this
    simp only [← mul_assoc, ← sum_mul]
    rw [this]
    ring
  have h2 : HasSum (fun G => ∑ i, t i * (‖g G + p i‖ ^ 2 * ‖f G‖ ^ 2)) (∑ i, t i * ∑' G, ‖g G + p i‖ ^ 2 * ‖f G‖ ^ 2) :=
    hasSum_sum fun i _ => (hdom.of_point (p i)).2.hasSum.mul_left _
  have h3 := (h2.sub (hdom.1.hasSum.mul_left (variance t p))).tsum_eq
  simp only [form, h1]
  rw [h3]
  simp only [mul_add, sum_add_distrib, ← sum_mul, ht, one_mul]
  ring

/-- **Lemma 6', without min-max.** `𝒯` is one set of functions for the whole cell, and `V k f` stands for `⟨f, V_nl(k) f⟩`. Both
hypotheses are asked for `f ∈ 𝒯` in the form domain only. -/
theorem form_ge_of_curvature [AddCommGroup Λ] {g : Λ → K} {v : Λ → ℝ} {V : K → (Λ → ℂ) → ℝ} {𝒯 : Set (Λ → ℂ)} {p : ι → K} {β' C₂ L : ℝ}
    (hC : 0 ≤ C₂)
    (hcurv : ∀ f ∈ 𝒯, InDomain g 0 f → CurvatureLE (fun k => V k f) (convexHull ℝ (Set.range p)) (C₂ * ∑' G, ‖f G‖ ^ 2))
    (hp : ∀ f ∈ 𝒯, InDomain g 0 f → ∀ i, (β' + (1 + C₂ / 2) * L) * ∑' G, ‖f G‖ ^ 2 ≤ form g v (p i) f + V (p i) f)
    {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) (hL : variance t p ≤ L) {f : Λ → ℂ} (hf : f ∈ 𝒯)
    (hdom : InDomain g (mean t p) f) : β' * ∑' G, ‖f G‖ ^ 2 ≤ form g v (mean t p) f + V (mean t p) f := by
  have hdom' : InDomain g 0 f := hdom.of_point 0
  have h1 := mean_ge_of_concave (concaveOn_of_curvature (convex_convexHull ℝ _) (hcurv f hf hdom')) ht0 ht
  have h2 := form_mean ht p (v := v) hdom
  have h3 := sum_le_sum fun i (_ : i ∈ Finset.univ) => mul_le_mul_of_nonneg_left (hp f hf hdom' i) (ht0 i)
  rw [← sum_mul, ht, one_mul] at h3
  simp only [mul_add, sum_add_distrib] at h3
  have hN : 0 ≤ ∑' G, ‖f G‖ ^ 2 := tsum_nonneg fun G => sq_nonneg _
  have h4 : (1 + C₂ / 2) * variance t p * ∑' G, ‖f G‖ ^ 2 ≤ (1 + C₂ / 2) * L * ∑' G, ‖f G‖ ^ 2 :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hL (by positivity)) hN
  rw [h2]
  linarith

end GapRoute
