import Mathlib.Analysis.Calculus.BumpFunction.Convolution
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension
import Mathlib.Analysis.Calculus.ContDiff.Convolution
import Mathlib.MeasureTheory.Function.ConvergenceInMeasure
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.Tactic

/-!
# Smooth functions of compact support are dense in `H¹`

`V` is a real space of finite dimension with a Haar measure. `u` is in `L²(V)` and `G` in `L²` is its weak derivative. Then there are
`C¹` functions of compact support near `u` in `L²` whose derivatives are near `G` in `L²` (`exists_near`).

First mollify: `ρ ⋆ u` is smooth with derivative `ρ ⋆ G`. Mathlib has the convergence `ρₙ ⋆ u → u` almost everywhere (Lebesgue's
differentiation theorem). Since `∫ ‖ρ ⋆ u‖² ≤ ∫ ‖u‖²`, Fatou's lemma turns it into convergence in `L²`. Then cut off.
-/

open MeasureTheory Filter Topology Convolution ContDiff

namespace H2Depth

section Measure
variable {α : Type*} [MeasurableSpace α] {μ : Measure α}

/-- Fatou's lemma for real integrals. The limit is integrable; that is part of the conclusion. -/
theorem fatou {f : ℕ → α → ℝ} {g : α → ℝ} {C : ℝ} (hi : ∀ n, Integrable (f n) μ) (h0 : ∀ n x, 0 ≤ f n x)
    (hlim : ∀ᵐ x ∂μ, Tendsto (fun n => f n x) atTop (𝓝 (g x))) (hC : ∃ᶠ n in atTop, ∫ x, f n x ∂μ ≤ C) :
    Integrable g μ ∧ ∫ x, g x ∂μ ≤ C := by
  have hm : AEStronglyMeasurable g μ := aestronglyMeasurable_of_tendsto_ae atTop (fun n => (hi n).1) hlim
  have hnn : 0 ≤ᵐ[μ] g := hlim.mono fun x hx => ge_of_tendsto' hx fun n => h0 n x
  have hC0 : 0 ≤ C := by
    obtain ⟨n, hn⟩ := hC.exists
    exact (integral_nonneg (h0 n)).trans hn
  have hl : ∫⁻ x, ENNReal.ofReal (g x) ∂μ ≤ ENNReal.ofReal C := by
    calc ∫⁻ x, ENNReal.ofReal (g x) ∂μ = ∫⁻ x, liminf (fun n => ENNReal.ofReal (f n x)) atTop ∂μ :=
          lintegral_congr_ae (hlim.mono fun x hx => ((ENNReal.continuous_ofReal.tendsto _).comp hx).liminf_eq.symm)
      _ ≤ liminf (fun n => ∫⁻ x, ENNReal.ofReal (f n x) ∂μ) atTop :=
          lintegral_liminf_le' fun n => (hi n).1.aemeasurable.ennreal_ofReal
      _ ≤ ENNReal.ofReal C := by
          refine liminf_le_of_frequently_le' (hC.mono fun n hn => ?_)
          rw [← ofReal_integral_eq_lintegral_ofReal (hi n) (Eventually.of_forall (h0 n))]
          exact ENNReal.ofReal_le_ofReal hn
  refine ⟨⟨hm, (hasFiniteIntegral_iff_ofReal hnn).2 (hl.trans_lt ENNReal.ofReal_lt_top)⟩, ?_⟩
  rw [integral_eq_lintegral_of_nonneg_ae hnn hm]
  exact ENNReal.toReal_le_of_le_ofReal hC0 hl

variable {F : Type*} [NormedAddCommGroup F]

theorem sq_norm_sub_le (a b : F) : ‖a - b‖ ^ 2 ≤ 2 * ‖a‖ ^ 2 + 2 * ‖b‖ ^ 2 := by
  have := pow_le_pow_left₀ (norm_nonneg _) (norm_sub_le a b) 2
  nlinarith [sq_nonneg (‖a‖ - ‖b‖)]

theorem integrable_sq_norm {f : α → F} (hf : MemLp f 2 μ) : Integrable (fun x => ‖f x‖ ^ 2) μ :=
  (memLp_two_iff_integrable_sq_norm hf.1).1 hf

theorem sq_triangle {a b c : α → F} (ha : MemLp a 2 μ) (hb : MemLp b 2 μ) (hc : MemLp c 2 μ) {ε : ℝ}
    (h : ∫ x, ‖a x - b x‖ ^ 2 ∂μ < ε / 4) (h' : ∫ x, ‖b x - c x‖ ^ 2 ∂μ < ε / 4) : ∫ x, ‖a x - c x‖ ^ 2 ∂μ < ε := by
  have i1 : Integrable (fun x => ‖a x - b x‖ ^ 2) μ := integrable_sq_norm (ha.sub hb)
  have i2 : Integrable (fun x => ‖b x - c x‖ ^ 2) μ := integrable_sq_norm (hb.sub hc)
  have : ∫ x, ‖a x - c x‖ ^ 2 ∂μ ≤ ∫ x, (2 * ‖a x - b x‖ ^ 2 + 2 * ‖b x - c x‖ ^ 2) ∂μ :=
    integral_mono (integrable_sq_norm (ha.sub hc)) ((i1.const_mul 2).add (i2.const_mul 2)) fun x => by
      have := sq_norm_sub_le (a x - b x) (-(b x - c x))
      rw [norm_neg, sub_neg_eq_add, sub_add_sub_cancel] at this
      exact this
  rw [integral_add (i1.const_mul 2) (i2.const_mul 2), integral_const_mul, integral_const_mul] at this
  linarith

/-- Convergence almost everywhere without gain of norm is convergence in `L²`. -/
theorem tendsto_sq_of_ae {f : ℕ → α → F} {g : α → F} (hf : ∀ n, MemLp (f n) 2 μ) (hg : MemLp g 2 μ)
    (hlim : ∀ᵐ x ∂μ, Tendsto (fun n => f n x) atTop (𝓝 (g x)))
    (hle : ∀ n, ∫ x, ‖f n x‖ ^ 2 ∂μ ≤ ∫ x, ‖g x‖ ^ 2 ∂μ) :
    Tendsto (fun n => ∫ x, ‖f n x - g x‖ ^ 2 ∂μ) atTop (𝓝 0) := by
  have h0 : ∀ n, 0 ≤ ∫ x, ‖f n x - g x‖ ^ 2 ∂μ := fun n => integral_nonneg fun x => by positivity
  refine Metric.tendsto_atTop'.2 ?_
  by_contra hcon
  push Not at hcon
  obtain ⟨ε, hε, hcon⟩ := hcon
  have hfr : ∃ᶠ n in atTop, ε ≤ ∫ x, ‖f n x - g x‖ ^ 2 ∂μ := by
    refine frequently_atTop.2 fun N => ?_
    obtain ⟨n, hn, h⟩ := hcon N
    refine ⟨n, hn.le, ?_⟩
    rwa [Real.dist_eq, sub_zero, abs_of_nonneg (h0 n)] at h
  have i1 := fun n => integrable_sq_norm (hf n)
  have i2 := integrable_sq_norm hg
  have i3 : ∀ n, Integrable (fun x => ‖f n x - g x‖ ^ 2) μ := fun n => integrable_sq_norm ((hf n).sub hg)
  have i4 : ∀ n, Integrable (fun x => 2 * ‖f n x‖ ^ 2 + 2 * ‖g x‖ ^ 2) μ := fun n => ((i1 n).const_mul 2).add (i2.const_mul 2)
  have key := fatou (μ := μ) (f := fun n x => 2 * ‖f n x‖ ^ 2 + 2 * ‖g x‖ ^ 2 - ‖f n x - g x‖ ^ 2)
    (g := fun x => 4 * ‖g x‖ ^ 2) (C := 4 * (∫ x, ‖g x‖ ^ 2 ∂μ) - ε)
    (fun n => (i4 n).sub (i3 n))
    (fun n x => sub_nonneg.2 (sq_norm_sub_le _ _))
    (hlim.mono fun x hx => by
      have := (((hx.norm.pow 2).const_mul 2).add_const (2 * ‖g x‖ ^ 2)).sub ((hx.sub_const (g x)).norm.pow 2)
      convert this using 2
      simp; ring)
    (hfr.mono fun n hn => by
      have e : ∫ x, (2 * ‖f n x‖ ^ 2 + 2 * ‖g x‖ ^ 2 - ‖f n x - g x‖ ^ 2) ∂μ =
          2 * (∫ x, ‖f n x‖ ^ 2 ∂μ) + 2 * (∫ x, ‖g x‖ ^ 2 ∂μ) - ∫ x, ‖f n x - g x‖ ^ 2 ∂μ := by
        rw [integral_sub (i4 n) (i3 n),
          integral_add ((i1 n).const_mul 2) (i2.const_mul 2), integral_const_mul, integral_const_mul]
      rw [e]; linarith [hle n])
  rw [integral_const_mul] at key
  linarith [key.2]

/-- If `∫ w ‖fₙ - g‖² → 0` then `∫ w ‖fₙ‖² → ∫ w ‖g‖²`, for a weight `w ≥ 0`. All integrals are assumed finite. -/
theorem tendsto_weighted {w : α → ℝ} (hw : ∀ x, 0 ≤ w x) {f : ℕ → α → F} {g : α → F}
    (hf : ∀ n, Integrable (fun x => w x * ‖f n x‖ ^ 2) μ) (hg : Integrable (fun x => w x * ‖g x‖ ^ 2) μ)
    (hd : ∀ n, Integrable (fun x => w x * ‖f n x - g x‖ ^ 2) μ)
    (h : Tendsto (fun n => ∫ x, w x * ‖f n x - g x‖ ^ 2 ∂μ) atTop (𝓝 0)) :
    Tendsto (fun n => ∫ x, w x * ‖f n x‖ ^ 2 ∂μ) atTop (𝓝 (∫ x, w x * ‖g x‖ ^ 2 ∂μ)) := by
  set A := ∫ x, w x * ‖g x‖ ^ 2 ∂μ with hA
  have hA0 : 0 ≤ A := integral_nonneg fun x => mul_nonneg (hw x) (sq_nonneg _)
  have bound : ∀ s : ℝ, 0 < s → ∀ n, |(∫ x, w x * ‖f n x‖ ^ 2 ∂μ) - A| ≤
      (1 + 1 / s) * (∫ x, w x * ‖f n x - g x‖ ^ 2 ∂μ) + s * A := by
    intro s hs n
    rw [hA, ← integral_sub (hf n) hg, ← integral_const_mul, ← integral_const_mul,
      ← integral_add ((hd n).const_mul _) (hg.const_mul _)]
    refine abs_integral_le_integral_abs.trans (integral_mono ((hf n).sub hg).abs
      (((hd n).const_mul _).add (hg.const_mul _)) fun x => ?_)
    show |w x * ‖f n x‖ ^ 2 - w x * ‖g x‖ ^ 2| ≤ (1 + 1 / s) * (w x * ‖f n x - g x‖ ^ 2) + s * (w x * ‖g x‖ ^ 2)
    have h1 := abs_le.1 (abs_norm_sub_norm_le (f n x) (g x))
    set a := ‖f n x‖
    set b := ‖g x‖ with hb
    set d := ‖f n x - g x‖
    have ha0 : 0 ≤ a := norm_nonneg _
    have hb0 : 0 ≤ b := norm_nonneg _
    have hd0 : 0 ≤ d := norm_nonneg _
    have h2 : 2 * b * d ≤ 1 / s * d ^ 2 + s * b ^ 2 := by
      have : 1 / s * d ^ 2 + s * b ^ 2 - 2 * b * d = 1 / s * (d - s * b) ^ 2 := by field_simp; ring
      have h3 : 0 ≤ 1 / s * (d - s * b) ^ 2 := by positivity
      linarith
    have h3 : |a ^ 2 - b ^ 2| ≤ (1 + 1 / s) * d ^ 2 + s * b ^ 2 := by
      rw [abs_le]
      constructor <;> nlinarith [h1.1, h1.2]
    rw [← mul_sub, abs_mul, abs_of_nonneg (hw x)]
    calc w x * |a ^ 2 - b ^ 2| ≤ w x * ((1 + 1 / s) * d ^ 2 + s * b ^ 2) := mul_le_mul_of_nonneg_left h3 (hw x)
      _ = _ := by ring
  refine Metric.tendsto_nhds.2 fun ε hε => ?_
  have hs : 0 < ε / (2 * (A + 1)) := by positivity
  have h0 := h.const_mul (1 + 1 / (ε / (2 * (A + 1))))
  rw [mul_zero] at h0
  have h1 := h0.eventually_lt_const (half_pos hε)
  filter_upwards [h1] with n hn
  rw [Real.dist_eq]
  have h2 : ε / (2 * (A + 1)) * A ≤ ε / 2 := by
    rw [div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) two_pos]
    nlinarith
  linarith [bound _ hs n]

/-- The case without a weight. -/
theorem tendsto_sq_norm {f : ℕ → α → F} {g : α → F} (hf : ∀ n, MemLp (f n) 2 μ) (hg : MemLp g 2 μ)
    (h : Tendsto (fun n => ∫ x, ‖f n x - g x‖ ^ 2 ∂μ) atTop (𝓝 0)) :
    Tendsto (fun n => ∫ x, ‖f n x‖ ^ 2 ∂μ) atTop (𝓝 (∫ x, ‖g x‖ ^ 2 ∂μ)) := by
  have := tendsto_weighted (μ := μ) (w := fun _ => 1) (fun _ => zero_le_one) (f := f) (g := g)
    (by simpa using fun n => integrable_sq_norm (hf n)) (by simpa using integrable_sq_norm hg)
    (by simpa using fun n => integrable_sq_norm ((hf n).sub hg)) (by simpa using h)
  simpa using this

/-- Convergence in `L²` gives a subsequence that converges almost everywhere. -/
theorem exists_subseq_ae {f : ℕ → α → F} {g : α → F} (hf : ∀ n, MemLp (f n) 2 μ) (hg : MemLp g 2 μ)
    (h : Tendsto (fun n => ∫ x, ‖f n x - g x‖ ^ 2 ∂μ) atTop (𝓝 0)) :
    ∃ ns : ℕ → ℕ, StrictMono ns ∧ ∀ᵐ x ∂μ, Tendsto (fun i => f (ns i) x) atTop (𝓝 (g x)) := by
  refine (tendstoInMeasure_of_tendsto_eLpNorm (p := 2) two_ne_zero (fun n => (hf n).1) hg.1 ?_).exists_seq_tendsto_ae
  have e : ∀ n, eLpNorm (f n - g) 2 μ = ENNReal.ofReal ((∫ x, ‖f n x - g x‖ ^ 2 ∂μ) ^ (2⁻¹ : ℝ)) := fun n => by
    rw [((hf n).sub hg).eLpNorm_eq_integral_rpow_norm two_ne_zero ENNReal.ofNat_ne_top]
    simp
  simp only [e]
  have h1 := ENNReal.tendsto_ofReal (h.rpow_const (p := (2⁻¹ : ℝ)) (Or.inr (by norm_num)))
  simpa using h1

end Measure

section Space
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [FiniteDimensional ℝ V] [MeasurableSpace V] [BorelSpace V]
  {μ : Measure V} [μ.IsAddHaarMeasure]
  {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] [CompleteSpace F]

omit [BorelSpace V] [NormedSpace ℝ F] [CompleteSpace F] in
theorem locallyIntegrable_of_memLp {g : V → F} (hg : MemLp g 2 μ) : LocallyIntegrable g μ :=
  hg.locallyIntegrable one_le_two

omit [CompleteSpace F] in
/-- Mollifying does not increase the `L²` norm. -/
theorem mollify_sq_le (ρ : ContDiffBump (0 : V)) {g : V → F} (hg : MemLp g 2 μ) :
    MemLp (ρ.normed μ ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] g) 2 μ ∧
      ∫ x, ‖(ρ.normed μ ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] g) x‖ ^ 2 ∂μ ≤ ∫ x, ‖g x‖ ^ 2 ∂μ := by
  set r := ρ.normed μ with hr
  have r0 : ∀ x, 0 ≤ r x := fun x => ρ.nonneg_normed x
  have ri : Integrable r μ := ρ.integrable_normed
  have r1 : ∫ x, r x ∂μ = 1 := ρ.integral_normed
  have rc : Continuous r := ρ.continuous_normed
  have rs : HasCompactSupport r := ρ.hasCompactSupport_normed
  have hs := integrable_sq_norm hg
  have hcont : Continuous (r ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] g) :=
    rs.continuous_convolution_left _ rc (locallyIntegrable_of_memLp hg)
  have iconv := ri.integrable_convolution (ContinuousLinearMap.lsmul ℝ ℝ) hs
  have hpt : ∀ x, ‖(r ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] g) x‖ ^ 2 ≤
      (r ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] fun y => ‖g y‖ ^ 2) x := by
    intro x
    have j2 : Integrable (fun t => r t * ‖g (x - t)‖ ^ 2) μ :=
      (rs.convolutionExists_left (ContinuousLinearMap.lsmul ℝ ℝ) rc hs.locallyIntegrable x)
    have j1 : Integrable (fun t => r t * ‖g (x - t)‖) μ :=
      (Integrable.norm (rs.convolutionExists_left (ContinuousLinearMap.lsmul ℝ ℝ) rc (locallyIntegrable_of_memLp hg) x)).congr
        (Eventually.of_forall fun t => by simp [norm_smul, abs_of_nonneg (r0 t)])
    have j3 : ∀ k : ℝ, Integrable (fun t => r t * ‖g (x - t)‖ ^ 2 - k * (r t * ‖g (x - t)‖)) μ := fun k => j2.sub (j1.const_mul k)
    set m := ∫ t, r t * ‖g (x - t)‖ ∂μ with hm
    have a1 : ‖(r ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] g) x‖ ≤ m := by
      refine (norm_integral_le_integral_norm _).trans (le_of_eq (integral_congr_ae (Eventually.of_forall fun t => ?_)))
      simp [norm_smul, abs_of_nonneg (r0 t)]
    have a2 : m ^ 2 ≤ ∫ t, r t * ‖g (x - t)‖ ^ 2 ∂μ := by
      have h0 : 0 ≤ ∫ t, (r t * ‖g (x - t)‖ ^ 2 - 2 * m * (r t * ‖g (x - t)‖) + m ^ 2 * r t) ∂μ :=
        integral_nonneg fun t => by
          have := mul_nonneg (r0 t) (sq_nonneg (‖g (x - t)‖ - m))
          show 0 ≤ r t * ‖g (x - t)‖ ^ 2 - 2 * m * (r t * ‖g (x - t)‖) + m ^ 2 * r t
          linarith
      rw [integral_add (j3 _) (ri.const_mul _), integral_sub j2 (j1.const_mul _), integral_const_mul,
        integral_const_mul, r1, ← hm] at h0
      linarith
    exact (pow_le_pow_left₀ (norm_nonneg _) a1 2).trans a2
  have hi : Integrable (fun x => ‖(r ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] g) x‖ ^ 2) μ :=
    iconv.mono' (hcont.norm.pow 2).aestronglyMeasurable (Eventually.of_forall fun x => by
      rw [Real.norm_of_nonneg (by positivity)]; exact hpt x)
  refine ⟨(memLp_two_iff_integrable_sq_norm hcont.aestronglyMeasurable).2 hi, (integral_mono hi iconv hpt).trans ?_⟩
  rw [integral_convolution (ContinuousLinearMap.lsmul ℝ ℝ) ri hs, r1]
  simp

/-- `G` is the weak derivative of `u`: integration by parts holds against every smooth function of compact support. -/
def IsWeakDeriv (μ : Measure V) (u : V → ℝ) (G : V → V →L[ℝ] ℝ) : Prop :=
  ∀ φ : V → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∀ v, ∫ x, u x * fderiv ℝ φ x v ∂μ = -∫ x, G x v * φ x ∂μ

/-- The derivative of the mollified function is the mollified weak derivative. -/
theorem hasFDerivAt_mollify (ρ : ContDiffBump (0 : V)) {u : V → ℝ} {G : V → V →L[ℝ] ℝ} (hu : MemLp u 2 μ)
    (hG : MemLp G 2 μ) (hw : IsWeakDeriv μ u G) (x : V) :
    HasFDerivAt (ρ.normed μ ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] u)
      ((ρ.normed μ ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] G) x) x := by
  have rs : HasCompactSupport (ρ.normed μ) := ρ.hasCompactSupport_normed
  have rd : ContDiff ℝ ∞ (ρ.normed μ) := ρ.contDiff_normed
  have rd1 : ContDiff ℝ 1 (ρ.normed μ) := rd.of_le (by exact_mod_cast le_top)
  have h := rs.hasFDerivAt_convolution_left (ContinuousLinearMap.lsmul ℝ ℝ) rd1 (locallyIntegrable_of_memLp hu) x
  refine h.congr_fderiv ?_
  ext v
  have e1 := rs.fderiv ℝ |>.convolutionExists_left ((ContinuousLinearMap.lsmul ℝ ℝ : ℝ →L[ℝ] ℝ →L[ℝ] ℝ).precompL V)
    (rd1.continuous_fderiv one_ne_zero) (locallyIntegrable_of_memLp hu) x
  have e2 := rs.convolutionExists_left (ContinuousLinearMap.lsmul ℝ ℝ) rd1.continuous (locallyIntegrable_of_memLp hG) x
  rw [convolution_eq_swap, convolution_eq_swap, ContinuousLinearMap.integral_apply e1.integrable_swap,
    ContinuousLinearMap.integral_apply e2.integrable_swap]
  have hφ : ContDiff ℝ ∞ fun t => ρ.normed μ (x - t) := rd.comp (contDiff_const.sub contDiff_id)
  have hφs : HasCompactSupport fun t => ρ.normed μ (x - t) := rs.comp_homeomorph (Homeomorph.subLeft x)
  have hd : ∀ t, fderiv ℝ (fun t => ρ.normed μ (x - t)) t v = -fderiv ℝ (ρ.normed μ) (x - t) v := fun t => by
    have h1 : HasFDerivAt (fun t : V => x - t) (-ContinuousLinearMap.id ℝ V) t := (hasFDerivAt_id t).const_sub x
    have h2 := ((rd1.differentiable one_ne_zero (x - t)).hasFDerivAt.comp t h1).fderiv
    refine (congrArg (fun L : V →L[ℝ] ℝ => L v) h2).trans ?_
    simp
  have key := hw _ hφ hφs v
  simp only [hd, mul_neg, integral_neg, neg_inj] at key
  calc _ = ∫ t, u t * fderiv ℝ (ρ.normed μ) (x - t) v ∂μ :=
        integral_congr_ae (Eventually.of_forall fun t => by simp [ContinuousLinearMap.precompL_apply, mul_comm])
    _ = ∫ t, G t v * ρ.normed μ (x - t) ∂μ := key
    _ = _ := integral_congr_ae (Eventually.of_forall fun t => by simp [mul_comm])

omit [μ.IsAddHaarMeasure] in
/-- Cutting off a `C¹` function that lies in `L²` with its derivative. -/
theorem exists_cutoff {u : V → ℝ} (hu : ContDiff ℝ 1 u) (h2 : MemLp u 2 μ) (h2' : MemLp (fderiv ℝ u) 2 μ) {ε : ℝ} (hε : 0 < ε) :
    ∃ v : V → ℝ, ContDiff ℝ 1 v ∧ HasCompactSupport v ∧ ∫ x, ‖v x - u x‖ ^ 2 ∂μ < ε ∧
      ∫ x, ‖fderiv ℝ v x - fderiv ℝ u x‖ ^ 2 ∂μ < ε := by
  let f : ContDiffBump (0 : V) := ⟨1, 2, one_pos, one_lt_two⟩
  have hf : ContDiff ℝ 1 f := f.contDiff
  obtain ⟨C, hC⟩ := (f.hasCompactSupport.fderiv ℝ).exists_bound_of_continuous (hf.continuous_fderiv one_ne_zero)
  have hC0 : 0 ≤ C := (norm_nonneg _).trans (hC 0)
  let s : ℕ → ℝ := fun n => 1 / ((n : ℝ) + 1)
  have s0 : ∀ n, 0 < s n := fun n => by positivity
  have s1 : ∀ n, s n ≤ 1 := fun n => by
    rw [div_le_one (by positivity)]; linarith [Nat.cast_nonneg (α := ℝ) n]
  have slim : Tendsto s atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  let χ : ℕ → V → ℝ := fun n x => f (s n • x)
  have χd : ∀ n, ContDiff ℝ 1 (χ n) := fun n => hf.comp (contDiff_const_smul (s n))
  have χs : ∀ n, HasCompactSupport (χ n) := fun n =>
    f.hasCompactSupport.comp_homeomorph (Homeomorph.smulOfNeZero (s n) (s0 n).ne')
  have χ0 : ∀ n x, 0 ≤ χ n x := fun n x => f.nonneg
  have χ1 : ∀ n x, χ n x ≤ 1 := fun n x => f.le_one
  have χ' : ∀ n x, ‖fderiv ℝ (χ n) x‖ ≤ s n * C := fun n x => by
    have h1 : HasFDerivAt (fun x : V => s n • x) (s n • ContinuousLinearMap.id ℝ V) x := (hasFDerivAt_id x).const_smul (s n)
    have h2 := ((hf.differentiable one_ne_zero (s n • x)).hasFDerivAt.comp x h1).fderiv
    have h3 : fderiv ℝ (χ n) x = s n • fderiv ℝ f (s n • x) := by
      refine Eq.trans h2 ?_
      ext v; simp
    rw [h3, norm_smul, Real.norm_of_nonneg (s0 n).le]
    exact mul_le_mul_of_nonneg_left (hC _) (s0 n).le
  have χlim : ∀ x, Tendsto (fun n => χ n x) atTop (𝓝 1) := fun x => by
    have h1 : Tendsto (fun n => s n • x) atTop (𝓝 0) := by simpa using slim.smul_const x
    have h2 := (f.continuous.tendsto 0).comp h1
    rwa [f.one_of_mem_closedBall (by simp [f])] at h2
  let v : ℕ → V → ℝ := fun n x => χ n x * u x
  have vd : ∀ n, ContDiff ℝ 1 (v n) := fun n => (χd n).mul hu
  have vs : ∀ n, HasCompactSupport (v n) := fun n => (χs n).mul_right
  have v' : ∀ n x, fderiv ℝ (v n) x - fderiv ℝ u x = (χ n x - 1) • fderiv ℝ u x + u x • fderiv ℝ (χ n) x := fun n x => by
    have := (((χd n).differentiable one_ne_zero x).hasFDerivAt.mul (hu.differentiable one_ne_zero x).hasFDerivAt).fderiv
    refine (congrArg (· - fderiv ℝ u x) this).trans ?_
    rw [sub_smul, one_smul]; abel
  have c1 : ∀ n x, (χ n x - 1) ^ 2 ≤ 1 := fun n x => by nlinarith [χ0 n x, χ1 n x]
  have l1 : Tendsto (fun n => ∫ x, ‖v n x - u x‖ ^ 2 ∂μ) atTop (𝓝 0) := by
    have := tendsto_integral_of_dominated_convergence (μ := μ) (F := fun n x => ‖v n x - u x‖ ^ 2) (f := fun _ => (0 : ℝ))
      (fun x => ‖u x‖ ^ 2) (fun n => (((vd n).continuous.sub hu.continuous).norm.pow 2).aestronglyMeasurable)
      (integrable_sq_norm h2) (fun n => Eventually.of_forall fun x => ?_) (Eventually.of_forall fun x => ?_)
    · simpa using this
    · show ‖‖v n x - u x‖ ^ 2‖ ≤ ‖u x‖ ^ 2
      have e : v n x - u x = (χ n x - 1) * u x := by simp only [v]; ring
      rw [Real.norm_of_nonneg (by positivity), e, norm_mul, mul_pow, Real.norm_eq_abs (χ n x - 1), sq_abs]
      exact mul_le_of_le_one_left (by positivity) (c1 n x)
    · have := (((χlim x).mul_const (u x)).sub_const (u x)).norm.pow 2
      simpa using this
  have l2 : Tendsto (fun n => ∫ x, ‖fderiv ℝ (v n) x - fderiv ℝ u x‖ ^ 2 ∂μ) atTop (𝓝 0) := by
    have := tendsto_integral_of_dominated_convergence (μ := μ) (F := fun n x => ‖fderiv ℝ (v n) x - fderiv ℝ u x‖ ^ 2)
      (f := fun _ => (0 : ℝ)) (fun x => 2 * ‖fderiv ℝ u x‖ ^ 2 + 2 * C ^ 2 * ‖u x‖ ^ 2)
      (fun n => ((((vd n).continuous_fderiv one_ne_zero).sub (hu.continuous_fderiv one_ne_zero)).norm.pow 2).aestronglyMeasurable)
      (((integrable_sq_norm h2').const_mul 2).add ((integrable_sq_norm h2).const_mul _))
      (fun n => Eventually.of_forall fun x => ?_) (Eventually.of_forall fun x => ?_)
    · simpa using this
    · show ‖‖fderiv ℝ (v n) x - fderiv ℝ u x‖ ^ 2‖ ≤ 2 * ‖fderiv ℝ u x‖ ^ 2 + 2 * C ^ 2 * ‖u x‖ ^ 2
      rw [Real.norm_of_nonneg (by positivity), v']
      have h1 := sq_norm_sub_le ((χ n x - 1) • fderiv ℝ u x) (-(u x • fderiv ℝ (χ n) x))
      rw [sub_neg_eq_add, norm_neg, norm_smul, norm_smul, mul_pow, mul_pow, Real.norm_eq_abs (χ n x - 1), sq_abs] at h1
      have h3 : ‖fderiv ℝ (χ n) x‖ ^ 2 ≤ C ^ 2 := pow_le_pow_left₀ (norm_nonneg _)
        ((χ' n x).trans (mul_le_of_le_one_left hC0 (s1 n))) 2
      nlinarith [mul_le_mul_of_nonneg_right (c1 n x) (sq_nonneg ‖fderiv ℝ u x‖),
        mul_le_mul_of_nonneg_left h3 (sq_nonneg ‖u x‖)]
    · have t1 : Tendsto (fun n => fderiv ℝ (χ n) x) atTop (𝓝 0) :=
        squeeze_zero_norm (fun n => χ' n x) (by simpa using slim.mul_const C)
      have := ((((χlim x).sub_const 1).smul_const (fderiv ℝ u x)).add (t1.const_smul (u x))).norm.pow 2
      simp only [v']
      simpa using this
  obtain ⟨n, h3, h4⟩ := ((l1.eventually_lt_const hε).and (l2.eventually_lt_const hε)).exists
  exact ⟨v n, vd n, vs n, h3, h4⟩

/-- **Density.** A function in `L²` with a weak derivative in `L²` has `C¹` functions of compact support near it, in the norm of `H¹`. -/
theorem exists_near {u : V → ℝ} {G : V → V →L[ℝ] ℝ} (hu : MemLp u 2 μ) (hG : MemLp G 2 μ) (hw : IsWeakDeriv μ u G)
    {ε : ℝ} (hε : 0 < ε) :
    ∃ v : V → ℝ, ContDiff ℝ 1 v ∧ HasCompactSupport v ∧ ∫ x, ‖v x - u x‖ ^ 2 ∂μ < ε ∧ ∫ x, ‖fderiv ℝ v x - G x‖ ^ 2 ∂μ < ε := by
  let ρ : ℕ → ContDiffBump (0 : V) := fun n =>
    ⟨1 / ((n : ℝ) + 1), 2 * (1 / ((n : ℝ) + 1)), by positivity, by
      have : 0 < 1 / ((n : ℝ) + 1) := by positivity
      linarith⟩
  have r0 : Tendsto (fun n => (ρ n).rOut) atTop (𝓝 0) := by
    have := (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).const_mul 2
    rwa [mul_zero] at this
  have rK : ∀ᶠ n in atTop, (ρ n).rOut ≤ 2 * (ρ n).rIn := Eventually.of_forall fun n => le_rfl
  have l1 := tendsto_sq_of_ae (fun n => (mollify_sq_le (ρ n) hu).1) hu
    (ContDiffBump.ae_convolution_tendsto_right_of_locallyIntegrable r0 rK (locallyIntegrable_of_memLp hu))
    fun n => (mollify_sq_le (ρ n) hu).2
  have l2 := tendsto_sq_of_ae (fun n => (mollify_sq_le (ρ n) hG).1) hG
    (ContDiffBump.ae_convolution_tendsto_right_of_locallyIntegrable r0 rK (locallyIntegrable_of_memLp hG))
    fun n => (mollify_sq_le (ρ n) hG).2
  have hε4 : 0 < ε / 4 := by positivity
  obtain ⟨n, h1, h2⟩ := ((l1.eventually_lt_const hε4).and (l2.eventually_lt_const hε4)).exists
  set m := (ρ n).normed μ ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] u with hm
  have md : fderiv ℝ m = (ρ n).normed μ ⋆[ContinuousLinearMap.lsmul ℝ ℝ, μ] G :=
    funext fun x => (hasFDerivAt_mollify (ρ n) hu hG hw x).fderiv
  have mc : ContDiff ℝ 1 m := by
    have hs : HasCompactSupport ((ρ n).normed μ) := (ρ n).hasCompactSupport_normed
    have hd : ContDiff ℝ (1 : ℕ∞) ((ρ n).normed μ) := (ρ n).contDiff_normed
    exact_mod_cast hs.contDiff_convolution_left (ContinuousLinearMap.lsmul ℝ ℝ) hd (locallyIntegrable_of_memLp hu)
  have m2 : MemLp m 2 μ := (mollify_sq_le (ρ n) hu).1
  have m2' : MemLp (fderiv ℝ m) 2 μ := by rw [md]; exact (mollify_sq_le (ρ n) hG).1
  rw [← md] at h2
  obtain ⟨v, vc, vs, h3, h4⟩ := exists_cutoff mc m2 m2' hε4
  have v2 : MemLp v 2 μ := vc.continuous.memLp_of_hasCompactSupport vs
  have v2' : MemLp (fderiv ℝ v) 2 μ := (vc.continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport (vs.fderiv ℝ)
  exact ⟨v, vc, vs, sq_triangle v2 m2 hu h3 h1, sq_triangle v2' m2' hG h4 h2⟩

end Space

end H2Depth
