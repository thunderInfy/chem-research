import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace
import Mathlib.Tactic

/-!
# The hydrogen inequality on `ℝ³`, for P7 of `notes/h2-well-depth.md`

For `φ` in `C¹` with compact support, `a` in `ℝ³` and `lam ≥ 0`:

    lam ∫ φ² / |x - a| ≤ ½ ∫ |∇φ|² + ½ lam² ∫ φ².

`lam = 1` is `-Δ/2 - 1/r ≥ -1/2`. The proof is the square `|∇φ + lam φ F|² ≥ 0` and one integration by parts. `F` is the field
`(x - a) / √(|x - a|² + ε²)`: it is smooth, `|F| ≤ 1` and `div F ≥ 2 / √(|x - a|² + ε²)`. Then `ε → 0`. So the singular point
needs no care, and the integral with `1 / |x - a|` is proved to be finite.
-/

open MeasureTheory Filter Topology

namespace H2Depth

/-- Space. -/
abbrev E3 := EuclideanSpace ℝ (Fin 3)

variable {φ : E3 → ℝ} {a x : E3} {ε : ℝ}

/-- `√(|x - a|² + ε²)`, a smooth stand-in for the distance. -/
noncomputable def soft (a : E3) (ε : ℝ) (x : E3) : ℝ := √(‖x - a‖ ^ 2 + ε ^ 2)

theorem soft_pos (hε : 0 < ε) : 0 < soft a ε x := Real.sqrt_pos.2 (by positivity)

theorem soft_sq : soft a ε x ^ 2 = ‖x - a‖ ^ 2 + ε ^ 2 := Real.sq_sqrt (by positivity)

theorem norm_le_soft : ‖x - a‖ ≤ soft a ε x := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg ε])

theorem hasFDerivAt_soft (hε : 0 < ε) :
    HasFDerivAt (soft a ε) ((soft a ε x)⁻¹ • innerSL ℝ (x - a)) x := by
  have h : HasFDerivAt (fun y : E3 => ‖y - a‖ ^ 2 + ε ^ 2) (2 • innerSL ℝ (x - a)) x := by
    simpa using (((hasFDerivAt_id x).sub_const a).norm_sq).add_const (ε ^ 2)
  have h' := h.sqrt (by positivity)
  convert h' using 1
  ext v
  have := (soft_pos (a := a) (x := x) hε).ne'
  simp [soft] at this ⊢
  field_simp

theorem contDiff_soft (hε : 0 < ε) : ContDiff ℝ 1 (soft a ε) :=
  (((contDiff_id.sub contDiff_const).norm_sq ℝ).add contDiff_const).sqrt fun _ => by positivity

/-- Component `i` of the field `F`. -/
noncomputable def field (a : E3) (ε : ℝ) (i : Fin 3) (x : E3) : ℝ :=
  inner ℝ (x - a) (EuclideanSpace.basisFun (Fin 3) ℝ i) / soft a ε x

theorem contDiff_field (hε : 0 < ε) (i : Fin 3) : ContDiff ℝ 1 (field a ε i) :=
  ((contDiff_id.sub contDiff_const).inner ℝ contDiff_const).div (contDiff_soft hε) fun _ => (soft_pos hε).ne'

theorem fderiv_field (hε : 0 < ε) (i : Fin 3) :
    fderiv ℝ (field a ε i) x (EuclideanSpace.basisFun (Fin 3) ℝ i) =
      1 / soft a ε x - inner ℝ (x - a) (EuclideanSpace.basisFun (Fin 3) ℝ i) ^ 2 / soft a ε x ^ 3 := by
  set b := EuclideanSpace.basisFun (Fin 3) ℝ i with hb
  have h1 : HasFDerivAt (fun y : E3 => inner ℝ (y - a) b) (innerSL ℝ b) x := by
    have := (innerSL ℝ b).hasFDerivAt.comp x ((hasFDerivAt_id x).sub_const a)
    refine (this.congr_of_eventuallyEq (Eventually.of_forall fun y => ?_)).congr_fderiv ?_
    · simp [real_inner_comm]
    · ext v; simp
  have hs := (soft_pos (a := a) (x := x) hε).ne'
  have h2 := h1.mul ((hasFDerivAt_inv hs).comp x (hasFDerivAt_soft hε))
  have h3 : field a ε i = fun y => inner ℝ (y - a) b * (soft a ε y)⁻¹ := by
    funext y; simp [field, div_eq_mul_inv, hb]
  have hbb : inner ℝ b b = (1 : ℝ) := by
    rw [real_inner_self_eq_norm_sq, hb, OrthonormalBasis.norm_eq_one]; norm_num
  rw [h3]
  refine (congrArg (fun L : E3 →L[ℝ] ℝ => L b) h2.fderiv).trans ?_
  simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.toSpanSingleton_apply, innerSL_apply_apply, smul_eq_mul, hbb, Function.comp_apply]
  field_simp
  ring

/-- `div F ≥ 2 / √(|x - a|² + ε²)`. -/
theorem div_field (hε : 0 < ε) :
    2 / soft a ε x ≤ ∑ i, fderiv ℝ (field a ε i) x (EuclideanSpace.basisFun (Fin 3) ℝ i) := by
  have hs := soft_pos (a := a) (x := x) hε
  have h : ∑ i, inner ℝ (x - a) (EuclideanSpace.basisFun (Fin 3) ℝ i) ^ 2 = ‖x - a‖ ^ 2 :=
    (EuclideanSpace.basisFun (Fin 3) ℝ).sum_sq_inner_left (x - a)
  simp only [fderiv_field hε, Finset.sum_sub_distrib, ← Finset.sum_div, h]
  have h3 : ‖x - a‖ ^ 2 / soft a ε x ^ 3 ≤ 1 / soft a ε x := by
    rw [div_le_div_iff₀ (by positivity) hs]
    nlinarith [soft_sq (a := a) (x := x) (ε := ε), sq_nonneg ε, mul_nonneg hs.le (sq_nonneg ε)]
  have h4 : (∑ _i : Fin 3, (1 : ℝ)) / soft a ε x = 1 / soft a ε x + 2 / soft a ε x := by
    simp; ring
  rw [h4]; linarith

/-- A linear functional applied to `F` is at most its norm, since `|F| ≤ 1`. -/
theorem abs_apply_field (hε : 0 < ε) (L : E3 →L[ℝ] ℝ) :
    |∑ i, L (EuclideanSpace.basisFun (Fin 3) ℝ i) * field a ε i x| ≤ ‖L‖ := by
  have hs := soft_pos (a := a) (x := x) hε
  have h : ∑ i, L (EuclideanSpace.basisFun (Fin 3) ℝ i) * field a ε i x = L (x - a) / soft a ε x := by
    conv_rhs => rw [← (EuclideanSpace.basisFun (Fin 3) ℝ).sum_repr (x - a)]
    rw [map_sum, Finset.sum_div]
    refine Finset.sum_congr rfl fun i _ => ?_
    have c : inner ℝ (EuclideanSpace.basisFun (Fin 3) ℝ i) (x - a) = inner ℝ (x - a) (EuclideanSpace.basisFun (Fin 3) ℝ i) :=
      real_inner_comm _ _
    rw [map_smul, OrthonormalBasis.repr_apply_apply, field, smul_eq_mul]
    erw [c]
    ring
  rw [h, abs_div, abs_of_pos hs, div_le_iff₀ hs]
  exact (L.le_opNorm _).trans (mul_le_mul_of_nonneg_left norm_le_soft (norm_nonneg _))

section Integrals
variable (hφ : ContDiff ℝ 1 φ) (hc : HasCompactSupport φ)
include hφ hc

theorem integrable_sq : Integrable fun x => φ x ^ 2 :=
  (hφ.continuous.pow 2).integrable_of_hasCompactSupport (hc.comp_left (g := fun t : ℝ => t ^ 2) (by simp))

theorem integrable_fderiv_sq : Integrable fun x => ‖fderiv ℝ φ x‖ ^ 2 :=
  ((hφ.continuous_fderiv one_ne_zero).norm.pow 2).integrable_of_hasCompactSupport
    ((hc.fderiv ℝ).comp_left (g := fun L : E3 →L[ℝ] ℝ => ‖L‖ ^ 2) (by simp))

/-- The inequality with the smooth stand-in for the distance. -/
theorem hydrogen_soft (hε : 0 < ε) {lam : ℝ} (hl : 0 ≤ lam) :
    lam * ∫ x, φ x ^ 2 / soft a ε x ≤ 1 / 2 * (∫ x, ‖fderiv ℝ φ x‖ ^ 2) + lam ^ 2 / 2 * ∫ x, φ x ^ 2 := by
  let b := EuclideanSpace.basisFun (Fin 3) ℝ
  have hφ2 : ContDiff ℝ 1 fun x => φ x ^ 2 := hφ.pow 2
  have hc2 : HasCompactSupport fun x => φ x ^ 2 := hc.comp_left (g := fun t : ℝ => t ^ 2) (by simp)
  have hD : ∀ x v, fderiv ℝ (fun x => φ x ^ 2) x v = 2 * φ x * fderiv ℝ φ x v := by
    intro x v
    rw [((hφ.differentiable one_ne_zero x).hasFDerivAt.pow 2).fderiv]
    simp
  have hF := fun i => contDiff_field (a := a) hε i
  have hcD : ∀ v, Continuous fun x => fderiv ℝ (fun x => φ x ^ 2) x v :=
    fun v => (hφ2.continuous_fderiv one_ne_zero).clm_apply continuous_const
  have hcF : ∀ i, Continuous fun x => fderiv ℝ (field a ε i) x (b i) :=
    fun i => ((hF i).continuous_fderiv one_ne_zero).clm_apply continuous_const
  have hsD : ∀ v, HasCompactSupport fun x => fderiv ℝ (fun x => φ x ^ 2) x v :=
    fun v => (hc2.fderiv ℝ).comp_left (g := fun L : E3 →L[ℝ] ℝ => L v) (by simp)
  have i1 : ∀ i, Integrable fun x => fderiv ℝ (fun x => φ x ^ 2) x (b i) * field a ε i x :=
    fun i => ((hcD _).mul (hF i).continuous).integrable_of_hasCompactSupport (hsD _).mul_right
  have i2 : ∀ i, Integrable fun x => φ x ^ 2 * fderiv ℝ (field a ε i) x (b i) :=
    fun i => (hφ2.continuous.mul (hcF i)).integrable_of_hasCompactSupport hc2.mul_right
  have i3 : ∀ i, Integrable fun x => φ x ^ 2 * field a ε i x :=
    fun i => (hφ2.continuous.mul (hF i).continuous).integrable_of_hasCompactSupport hc2.mul_right
  have parts : ∫ x, φ x ^ 2 * ∑ i, fderiv ℝ (field a ε i) x (b i) =
      -∫ x, ∑ i, fderiv ℝ (fun x => φ x ^ 2) x (b i) * field a ε i x := by
    simp only [Finset.mul_sum]
    rw [integral_finset_sum _ fun i _ => i2 i, integral_finset_sum _ fun i _ => i1 i, ← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun i _ => integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (i1 i) (i2 i) (i3 i)
      (fun x _ => hφ2.differentiable one_ne_zero x) (fun x _ => (hF i).differentiable one_ne_zero x)
  have is : Integrable fun x => φ x ^ 2 / soft a ε x :=
    (hφ2.continuous.div (contDiff_soft hε).continuous fun _ => (soft_pos hε).ne').integrable_of_hasCompactSupport
      (by simpa only [div_eq_mul_inv] using hc2.mul_right)
  have step1 : 2 * ∫ x, φ x ^ 2 / soft a ε x ≤ ∫ x, φ x ^ 2 * ∑ i, fderiv ℝ (field a ε i) x (b i) := by
    rw [← integral_const_mul]
    refine integral_mono (is.const_mul 2) ?_ fun x => ?_
    · simp only [Finset.mul_sum]; exact integrable_finset_sum _ fun i _ => i2 i
    · have := mul_le_mul_of_nonneg_left (div_field (a := a) (x := x) hε) (sq_nonneg (φ x))
      calc 2 * (φ x ^ 2 / soft a ε x) = φ x ^ 2 * (2 / soft a ε x) := by ring
        _ ≤ _ := this
  have step2 : lam * (-∫ x, ∑ i, fderiv ℝ (fun x => φ x ^ 2) x (b i) * field a ε i x) ≤
      ∫ x, (‖fderiv ℝ φ x‖ ^ 2 + lam ^ 2 * φ x ^ 2) := by
    rw [← integral_neg, ← integral_const_mul]
    refine integral_mono (((integrable_finset_sum _ fun i _ => i1 i).neg).const_mul lam)
      ((integrable_fderiv_sq hφ hc).add ((integrable_sq hφ hc).const_mul _)) fun x => ?_
    have h := abs_apply_field (a := a) (x := x) hε (fderiv ℝ φ x)
    have h' : ∑ i, fderiv ℝ (fun x => φ x ^ 2) x (b i) * field a ε i x =
        2 * φ x * ∑ i, fderiv ℝ φ x (b i) * field a ε i x := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by rw [hD]; ring
    show lam * -(∑ i, fderiv ℝ (fun x => φ x ^ 2) x (b i) * field a ε i x) ≤ _
    rw [h']
    set S := ∑ i, fderiv ℝ φ x (b i) * field a ε i x
    have hS : S ^ 2 ≤ ‖fderiv ℝ φ x‖ ^ 2 := sq_le_sq' (abs_le.1 h).1 (abs_le.1 h).2
    nlinarith [sq_nonneg (S + lam * φ x)]
  rw [integral_add (integrable_fderiv_sq hφ hc) ((integrable_sq hφ hc).const_mul _), integral_const_mul] at step2
  have := mul_le_mul_of_nonneg_left (step1.trans_eq parts) hl
  linarith

/-- Fatou: a bound for the smooth stand-ins, uniform in `ε`, passes to `1 / |x - a|`. -/
theorem coulomb_of_soft {C : ℝ} (h : ∀ ε : ℝ, 0 < ε → ∫ x, φ x ^ 2 / soft a ε x ≤ C) :
    Integrable (fun x => φ x ^ 2 / ‖x - a‖) ∧ ∫ x, φ x ^ 2 / ‖x - a‖ ≤ C := by
  have hm : Measurable φ := hφ.continuous.measurable
  have hC : 0 ≤ C := (integral_nonneg fun x => div_nonneg (sq_nonneg (φ x)) (soft_pos one_pos).le).trans (h 1 one_pos)
  let e : ℕ → ℝ := fun n => 1 / ((n : ℝ) + 1)
  have he : ∀ n, 0 < e n := fun n => by positivity
  have hlim : ∀ᵐ x : E3, Tendsto (fun n => ENNReal.ofReal (φ x ^ 2 / soft a (e n) x)) atTop
      (𝓝 (ENNReal.ofReal (φ x ^ 2 / ‖x - a‖))) := by
    filter_upwards [compl_mem_ae_iff.2 (measure_singleton a)] with x hx
    have hx' : ‖x - a‖ ≠ 0 := norm_ne_zero_iff.2 (sub_ne_zero.2 hx)
    refine (ENNReal.continuous_ofReal.tendsto _).comp (tendsto_const_nhds.div ?_ hx')
    have h0 : Tendsto e atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
    have h1 := ((h0.pow 2).const_add (‖x - a‖ ^ 2)).sqrt
    simpa [soft, Real.sqrt_sq (norm_nonneg _)] using h1
  have hlint : ∫⁻ x, ENNReal.ofReal (φ x ^ 2 / ‖x - a‖) ≤ ENNReal.ofReal C := by
    calc ∫⁻ x, ENNReal.ofReal (φ x ^ 2 / ‖x - a‖)
        = ∫⁻ x, liminf (fun n => ENNReal.ofReal (φ x ^ 2 / soft a (e n) x)) atTop :=
          lintegral_congr_ae (hlim.mono fun x hx => hx.liminf_eq.symm)
      _ ≤ liminf (fun n => ∫⁻ x, ENNReal.ofReal (φ x ^ 2 / soft a (e n) x)) atTop :=
          lintegral_liminf_le fun n => ((hm.pow_const 2).div (contDiff_soft (he n)).continuous.measurable).ennreal_ofReal
      _ ≤ ENNReal.ofReal C := by
          refine liminf_le_of_le (by isBoundedDefault) fun b hb => ?_
          obtain ⟨n, hn⟩ := hb.exists
          refine hn.trans ?_
          rw [← ofReal_integral_eq_lintegral_ofReal]
          · exact ENNReal.ofReal_le_ofReal (h _ (he n))
          · exact ((hφ.continuous.pow 2).div (contDiff_soft (he n)).continuous
              fun _ => (soft_pos (he n)).ne').integrable_of_hasCompactSupport
              (by simpa only [div_eq_mul_inv] using (hc.comp_left (g := fun t : ℝ => t ^ 2) (by simp)).mul_right)
          · exact Eventually.of_forall fun x => div_nonneg (sq_nonneg _) (soft_pos (he n)).le
  have hmeas : AEStronglyMeasurable (fun x => φ x ^ 2 / ‖x - a‖) :=
    ((hm.pow_const 2).div (measurable_id.sub_const a).norm).aestronglyMeasurable
  have hnn : 0 ≤ᵐ[volume] fun x => φ x ^ 2 / ‖x - a‖ := Eventually.of_forall fun x => by positivity
  refine ⟨⟨hmeas, (hasFiniteIntegral_iff_ofReal hnn).2 (hlint.trans_lt ENNReal.ofReal_lt_top)⟩, ?_⟩
  rw [integral_eq_lintegral_of_nonneg_ae hnn hmeas]
  exact ENNReal.toReal_le_of_le_ofReal hC hlint

theorem integrable_coulomb (a : E3) : Integrable fun x => φ x ^ 2 / ‖x - a‖ :=
  (coulomb_of_soft hφ hc fun ε hε => by simpa using hydrogen_soft (a := a) hφ hc hε zero_le_one).1

/-- **Hydrogen**: `lam ∫ φ²/|x - a| ≤ ½ ∫ |∇φ|² + ½ lam² ∫ φ²`. -/
theorem hydrogen (a : E3) {lam : ℝ} (hl : 0 ≤ lam) :
    lam * ∫ x, φ x ^ 2 / ‖x - a‖ ≤ 1 / 2 * (∫ x, ‖fderiv ℝ φ x‖ ^ 2) + lam ^ 2 / 2 * ∫ x, φ x ^ 2 := by
  rcases hl.eq_or_lt with rfl | hl
  · have : 0 ≤ ∫ x, ‖fderiv ℝ φ x‖ ^ 2 := integral_nonneg fun x => by positivity
    simpa using this
  · rw [← le_div_iff₀' hl]
    refine (coulomb_of_soft hφ hc fun ε hε => ?_).2
    rw [le_div_iff₀' hl]
    exact hydrogen_soft hφ hc hε hl.le

end Integrals

end H2Depth
