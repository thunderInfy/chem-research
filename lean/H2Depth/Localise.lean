import H2Depth.Hydrogen
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# P7 of `notes/h2-well-depth.md` for one electron

Two nuclei at `∓ (D/2) e`, `e` a unit vector, each with charge `lam`. For `φ` in `C¹` with compact support and `0 < w < D/2`:

    ½ ∫ |∇φ|² - lam ∫ φ² (1/r_A + 1/r_B) ≥ -(lam²/2 + lam/(D/2 - w) + π²/(32 w²)) ∫ φ².

`lam = 1` and `D = R` is P7. The note's angle `θ` has corners. Here it is `C¹` with a slope up to `π/(4w')` for any `w' < w`, and
`w' → w` in the final inequality gives the note's constant.
-/

open MeasureTheory Filter Topology

namespace H2Depth

/-! ### The angle -/

/-- 1 on `[-w', w']`, 0 outside `[-w, w]`, linear between. -/
noncomputable def ramp (w' w t : ℝ) : ℝ := max 0 (min 1 ((w - |t|) / (w - w')))

theorem continuous_ramp (w' w : ℝ) : Continuous (ramp w' w) := by
  unfold ramp; fun_prop

/-- A `C¹` angle that is 0 up to `-w` and `π/2` from `w` on, with slope at most `π / (4 w')`. -/
theorem exists_angle {w' w : ℝ} (h0 : 0 < w') (h1 : w' < w) :
    ∃ θ : ℝ → ℝ, ContDiff ℝ 1 θ ∧ (∀ z, |deriv θ z| ≤ Real.pi / (4 * w')) ∧
      (∀ z ≤ -w, θ z = 0) ∧ ∀ z, w ≤ z → θ z = Real.pi / 2 := by
  have hc := continuous_ramp w' w
  have hd : 0 < w - w' := sub_pos.2 h1
  have hint : ∀ a b : ℝ, IntervalIntegrable (ramp w' w) volume a b := fun a b => hc.intervalIntegrable a b
  have hnn : ∀ t, 0 ≤ ramp w' w t := fun t => le_max_left _ _
  have hle : ∀ t, ramp w' w t ≤ 1 := fun t => max_le zero_le_one (min_le_left _ _)
  have hone : ∀ t, |t| ≤ w' → ramp w' w t = 1 := by
    intro t ht
    have : 1 ≤ (w - |t|) / (w - w') := by rw [le_div_iff₀ hd]; linarith
    rw [ramp, min_eq_left this, max_eq_right zero_le_one]
  have hzero : ∀ t, w ≤ |t| → ramp w' w t = 0 := by
    intro t ht
    have : (w - |t|) / (w - w') ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) hd.le
    exact max_eq_left ((min_le_right _ _).trans this)
  set I := ∫ t in (-w)..w, ramp w' w t with hI
  have hI2 : 2 * w' ≤ I := by
    have e1 : ∫ t in (-w')..w', ramp w' w t = 2 * w' := by
      rw [intervalIntegral.integral_congr (g := fun _ => (1 : ℝ))]
      · simp; ring
      · intro t ht
        rw [Set.uIcc_of_le (by linarith)] at ht
        exact hone t (abs_le.2 ht)
    rw [← e1]
    exact intervalIntegral.integral_mono_interval (by linarith) (by linarith) h1.le
      (Eventually.of_forall hnn) (hint _ _)
  have hIpos : 0 < I := by linarith
  have hder : ∀ z, HasDerivAt (fun z => Real.pi / 2 / I * ∫ t in (-w)..z, ramp w' w t)
      (Real.pi / 2 / I * ramp w' w z) z := fun z =>
    (intervalIntegral.integral_hasDerivAt_right (hint _ _) (hc.stronglyMeasurableAtFilter _ _) hc.continuousAt).const_mul _
  have hder' := funext fun z => (hder z).deriv
  refine ⟨fun z => Real.pi / 2 / I * ∫ t in (-w)..z, ramp w' w t, ?_, ?_, ?_, ?_⟩
  · rw [contDiff_one_iff_deriv]
    exact ⟨fun z => (hder z).differentiableAt, by rw [hder']; exact continuous_const.mul hc⟩
  · intro z
    rw [(hder z).deriv, abs_of_nonneg (by have := hnn z; positivity)]
    calc Real.pi / 2 / I * ramp w' w z ≤ Real.pi / 2 / I * 1 := by gcongr; exact hle z
      _ ≤ Real.pi / 2 / (2 * w') := by rw [mul_one]; gcongr
      _ = Real.pi / (4 * w') := by field_simp; norm_num
  · intro z hz
    have : ∫ t in (-w)..z, ramp w' w t = 0 := by
      rw [intervalIntegral.integral_congr (g := fun _ => (0 : ℝ))]
      · simp
      · intro t ht
        rw [Set.uIcc_of_ge hz] at ht
        exact hzero t (by rw [abs_of_nonpos (by linarith [ht.2])]; linarith [ht.2])
    simp [this]
  · intro z hz
    have h2 : ∫ t in w..z, ramp w' w t = 0 := by
      rw [intervalIntegral.integral_congr (g := fun _ => (0 : ℝ))]
      · simp
      · intro t ht
        rw [Set.uIcc_of_le hz] at ht
        exact hzero t (ht.1.trans (le_abs_self t))
    show Real.pi / 2 / I * ∫ t in (-w)..z, ramp w' w t = Real.pi / 2
    rw [← intervalIntegral.integral_add_adjacent_intervals (hint (-w) w) (hint w z), h2, add_zero, ← hI]
    field_simp

/-! ### The localisation identity -/

/-- The identity behind `|∇φ|² = |∇(J_A φ)|² + |∇(J_B φ)|² - θ'² φ²`, for functionals on `ℝ³`. -/
theorem norm_sq_rotate (L M : E3 →L[ℝ] ℝ) {c s : ℝ} (t : ℝ) (h : c ^ 2 + s ^ 2 = 1) :
    ‖c • L - (s * t) • M‖ ^ 2 + ‖s • L + (c * t) • M‖ ^ 2 = ‖L‖ ^ 2 + t ^ 2 * ‖M‖ ^ 2 := by
  let T := (InnerProductSpace.toDual ℝ E3).symm
  have hT : ∀ N : E3 →L[ℝ] ℝ, ‖N‖ = ‖T N‖ := fun N => (T.norm_map N).symm
  rw [hT (_ - _), hT (_ + _), hT L, hT M, map_sub, map_add]
  have e : ∀ (r : ℝ) (N : E3 →L[ℝ] ℝ), T (r • N) = r • T N := fun r N => by simp [T]
  simp only [e]
  rw [norm_sub_sq_real, norm_add_sq_real]
  simp only [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, real_inner_smul_left, real_inner_smul_right]
  linear_combination (‖T L‖ ^ 2 + t ^ 2 * ‖T M‖ ^ 2) * h

/-! ### The bound -/

section One
variable {φ : E3 → ℝ} (hφ : ContDiff ℝ 1 φ) (hc : HasCompactSupport φ) {e : E3} (he : ‖e‖ = 1)
include hφ hc he

omit hφ hc in
theorem abs_inner_le (x : E3) : |inner ℝ e x| ≤ ‖x‖ := by
  simpa [he] using abs_real_inner_le_norm e x

/-- The bound with an angle that is given. -/
theorem one_electron_angle {θ : ℝ → ℝ} {K D w lam : ℝ} (hl : 0 ≤ lam) (hw : w < D / 2) (hθ : ContDiff ℝ 1 θ)
    (hK : ∀ z, |deriv θ z| ≤ K) (hA : ∀ z ≤ -w, θ z = 0) (hB : ∀ z, w ≤ z → θ z = Real.pi / 2) :
    lam * ((∫ x, φ x ^ 2 / ‖x - (-(D / 2)) • e‖) + ∫ x, φ x ^ 2 / ‖x - (D / 2) • e‖) ≤
      1 / 2 * (∫ x, ‖fderiv ℝ φ x‖ ^ 2) + (lam ^ 2 / 2 + lam / (D / 2 - w) + K ^ 2 / 2) * ∫ x, φ x ^ 2 := by
  have hd : 0 < D / 2 - w := sub_pos.2 hw
  let z : E3 → ℝ := fun x => inner ℝ e x
  have hz : ContDiff ℝ 1 z := contDiff_const.inner ℝ contDiff_id
  let α : E3 → ℝ := fun x => Real.cos (θ (z x)) * φ x
  let β : E3 → ℝ := fun x => Real.sin (θ (z x)) * φ x
  have hα : ContDiff ℝ 1 α := (Real.contDiff_cos.comp (hθ.comp hz)).mul hφ
  have hβ : ContDiff ℝ 1 β := (Real.contDiff_sin.comp (hθ.comp hz)).mul hφ
  have cα : HasCompactSupport α := hc.mul_left
  have cβ : HasCompactSupport β := hc.mul_left
  have hsq : ∀ x, α x ^ 2 + β x ^ 2 = φ x ^ 2 := fun x => by
    have := Real.sin_sq_add_cos_sq (θ (z x))
    simp only [α, β]; linear_combination φ x ^ 2 * this
  -- the kinetic energy
  have hgrad : ∀ x, ‖fderiv ℝ α x‖ ^ 2 + ‖fderiv ℝ β x‖ ^ 2 ≤ ‖fderiv ℝ φ x‖ ^ 2 + K ^ 2 * φ x ^ 2 := by
    intro x
    have dz : HasFDerivAt z (innerSL ℝ e) x := (innerSL ℝ e).hasFDerivAt
    have dθ : HasFDerivAt (fun y => θ (z y)) (deriv θ (z x) • innerSL ℝ e) x :=
      (hθ.differentiable one_ne_zero (z x)).hasDerivAt.comp_hasFDerivAt x dz
    have dφ := (hφ.differentiable one_ne_zero x).hasFDerivAt
    have dα : fderiv ℝ α x = Real.cos (θ (z x)) • fderiv ℝ φ x -
        (Real.sin (θ (z x)) * (φ x * deriv θ (z x))) • innerSL ℝ e := by
      refine (dθ.cos.mul dφ).fderiv.trans ?_; ext v; simp; ring
    have dβ : fderiv ℝ β x = Real.sin (θ (z x)) • fderiv ℝ φ x +
        (Real.cos (θ (z x)) * (φ x * deriv θ (z x))) • innerSL ℝ e := by
      refine (dθ.sin.mul dφ).fderiv.trans ?_; ext v; simp; ring
    rw [dα, dβ, norm_sq_rotate _ _ _ (by linarith [Real.sin_sq_add_cos_sq (θ (z x))])]
    have hn : ‖innerSL ℝ e‖ = 1 := by rw [innerSL_apply_norm, he]
    have hk : deriv θ (z x) ^ 2 ≤ K ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (hK _) 2
    rw [hn]
    nlinarith [mul_le_mul_of_nonneg_left hk (sq_nonneg (φ x))]
  have hkin : (∫ x, ‖fderiv ℝ α x‖ ^ 2) + ∫ x, ‖fderiv ℝ β x‖ ^ 2 ≤
      (∫ x, ‖fderiv ℝ φ x‖ ^ 2) + K ^ 2 * ∫ x, φ x ^ 2 := by
    rw [← integral_add (integrable_fderiv_sq hα cα) (integrable_fderiv_sq hβ cβ), ← integral_const_mul,
      ← integral_add (integrable_fderiv_sq hφ hc) ((integrable_sq hφ hc).const_mul _)]
    exact integral_mono ((integrable_fderiv_sq hα cα).add (integrable_fderiv_sq hβ cβ))
      ((integrable_fderiv_sq hφ hc).add ((integrable_sq hφ hc).const_mul _)) hgrad
  have hmass : (∫ x, α x ^ 2) + ∫ x, β x ^ 2 = ∫ x, φ x ^ 2 := by
    rw [← integral_add (integrable_sq hα cα) (integrable_sq hβ cβ)]
    exact integral_congr_ae (Eventually.of_forall hsq)
  -- the attraction by the far nucleus
  have far : ∀ (c : E3) (u v : E3 → ℝ), ContDiff ℝ 1 u → HasCompactSupport u → ContDiff ℝ 1 v → HasCompactSupport v →
      (∀ x, u x ^ 2 + v x ^ 2 = φ x ^ 2) → (∀ x, v x ≠ 0 → D / 2 - w ≤ ‖x - c‖) →
      ∫ x, φ x ^ 2 / ‖x - c‖ ≤ (∫ x, u x ^ 2 / ‖x - c‖) + (∫ x, v x ^ 2) / (D / 2 - w) := by
    intro c u v hu cu hv cv huv hfar
    rw [← integral_div, ← integral_add (integrable_coulomb hu cu c) ((integrable_sq hv cv).div_const _)]
    refine integral_mono (integrable_coulomb hφ hc c)
      ((integrable_coulomb hu cu c).add ((integrable_sq hv cv).div_const _)) fun x => ?_
    show φ x ^ 2 / ‖x - c‖ ≤ u x ^ 2 / ‖x - c‖ + v x ^ 2 / (D / 2 - w)
    rw [← huv x, add_div]
    by_cases h : v x = 0
    · simp [h]
    · gcongr; exact hfar x h
  have inner_smul_e : ∀ (r : ℝ) x, inner ℝ e (x - r • e) = z x - r := fun r x => by
    rw [inner_sub_right, real_inner_smul_right, real_inner_self_eq_norm_sq, he]; simp [z]
  have farA := far ((-(D / 2)) • e) α β hα cα hβ cβ hsq fun x hx => by
    have hzx : -w < z x := by
      by_contra h
      exact hx (by simp [β, hA _ (not_lt.1 h)])
    have := (le_abs_self _).trans (abs_inner_le he (x - (-(D / 2)) • e))
    rw [inner_smul_e] at this; linarith
  have farB := far ((D / 2) • e) β α hβ cβ hα cα (fun x => by rw [add_comm]; exact hsq x) fun x hx => by
    have hzx : z x < w := by
      by_contra h
      exact hx (by simp [α, hB _ (not_lt.1 h)])
    have := (neg_le_abs _).trans (abs_inner_le he (x - (D / 2) • e))
    rw [inner_smul_e] at this; linarith
  have hydA := hydrogen hα cα ((-(D / 2)) • e) hl
  have hydB := hydrogen hβ cβ ((D / 2) • e) hl
  have h1 := mul_le_mul_of_nonneg_left (add_le_add farA farB) hl
  have h2 : lam * ((∫ x, β x ^ 2) / (D / 2 - w)) + lam * ((∫ x, α x ^ 2) / (D / 2 - w)) =
      lam / (D / 2 - w) * ∫ x, φ x ^ 2 := by rw [← hmass]; ring
  have h3 : lam ^ 2 / 2 * (∫ x, α x ^ 2) + lam ^ 2 / 2 * (∫ x, β x ^ 2) = lam ^ 2 / 2 * ∫ x, φ x ^ 2 := by
    rw [← hmass]; ring
  linarith

/-- **P7 for one electron**, with charges `lam` at the distance `D`. The constant is the one of the note. -/
theorem one_electron {D w lam : ℝ} (hl : 0 ≤ lam) (h0 : 0 < w) (hw : w < D / 2) :
    lam * ((∫ x, φ x ^ 2 / ‖x - (-(D / 2)) • e‖) + ∫ x, φ x ^ 2 / ‖x - (D / 2) • e‖) ≤
      1 / 2 * (∫ x, ‖fderiv ℝ φ x‖ ^ 2) +
        (lam ^ 2 / 2 + lam / (D / 2 - w) + Real.pi ^ 2 / (32 * w ^ 2)) * ∫ x, φ x ^ 2 := by
  have h : ∀ᶠ w' in 𝓝[<] w, lam * ((∫ x, φ x ^ 2 / ‖x - (-(D / 2)) • e‖) + ∫ x, φ x ^ 2 / ‖x - (D / 2) • e‖) ≤
      1 / 2 * (∫ x, ‖fderiv ℝ φ x‖ ^ 2) +
        (lam ^ 2 / 2 + lam / (D / 2 - w) + (Real.pi / (4 * w')) ^ 2 / 2) * ∫ x, φ x ^ 2 := by
    filter_upwards [Ioo_mem_nhdsLT h0] with w' hw'
    obtain ⟨θ, h1, h2, h3, h4⟩ := exists_angle hw'.1 hw'.2
    exact one_electron_angle hφ hc he hl hw h1 h2 h3 h4
  have hcont : ContinuousAt (fun w' : ℝ => 1 / 2 * (∫ x, ‖fderiv ℝ φ x‖ ^ 2) +
      (lam ^ 2 / 2 + lam / (D / 2 - w) + (Real.pi / (4 * w')) ^ 2 / 2) * ∫ x, φ x ^ 2) w := by
    have : 4 * w ≠ 0 := by positivity
    fun_prop (disch := assumption)
  have := ge_of_tendsto (hcont.tendsto.mono_left nhdsWithin_le_nhds) h
  convert this using 4
  field_simp; norm_num

end One

end H2Depth
