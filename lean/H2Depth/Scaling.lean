import H2Depth.Trial
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar

/-!
# Translation and dilation of both electrons, and the scaling in P1

`moved s c ψ (x, y) = s³ ψ (s x + c, s y + c)` for `s > 0` and `c` in `ℝ³`. One change of variables on `ℝ³ × ℝ³` gives both motions.
`moved` maps `Trial` to itself. It multiplies the kinetic energy by `s²`, and for the Coulomb terms by `s` it moves a nucleus from
`s a + c` to `a`. With `s = 1/R` and `c = 0` this is the scaling of P1: `energy trialT (trialV e) R` is the infimum of the energy with
the nuclei at the distance `R`.
-/

open MeasureTheory

namespace H2Depth

/-- Both electrons moved in the same way, with the factor that keeps the norm. -/
noncomputable def moved (s : ℝ) (c : E3) (ψ : E3 × E3 → ℝ) (p : E3 × E3) : ℝ := s ^ 3 * ψ (s • p.1 + c, s • p.2 + c)

/-- The change of variables. `f` need not be integrable. -/
theorem integral_comp_move {s : ℝ} (hs : 0 < s) (c : E3) (f : E3 × E3 → ℝ) :
    ∫ p : E3 × E3, f (s • p.1 + c, s • p.2 + c) = (s ^ 6)⁻¹ * ∫ p, f p := by
  haveI : (volume : Measure (E3 × E3)).IsAddHaarMeasure := by
    rw [Measure.volume_eq_prod]; exact Measure.prod.instIsAddHaarMeasure _ _
  have h1 := Measure.integral_comp_smul (volume : Measure (E3 × E3)) (fun p => f (p + (c, c))) s
  have h2 := integral_add_right_eq_self (μ := (volume : Measure (E3 × E3))) f (c, c)
  have h3 : Module.finrank ℝ (E3 × E3) = 6 := by simp [Module.finrank_prod]
  rw [h2, h3, abs_of_pos (by positivity), smul_eq_mul] at h1
  exact h1

theorem fderiv_comp_move {g : E3 → ℝ} (hg : ContDiff ℝ 1 g) (k s : ℝ) (c x : E3) :
    fderiv ℝ (fun x => k * g (s • x + c)) x = (k * s) • fderiv ℝ g (s • x + c) := by
  have h1 : HasFDerivAt (fun x : E3 => s • x + c) (s • ContinuousLinearMap.id ℝ E3) x :=
    ((hasFDerivAt_id x).const_smul s).add_const c
  have h2 := ((hg.differentiable one_ne_zero (s • x + c)).hasFDerivAt.comp x h1).const_mul k
  refine h2.fderiv.trans ?_
  ext v
  simp [mul_assoc]

section Moved
variable {ψ : E3 × E3 → ℝ} (hψ : ContDiff ℝ 1 ψ) {s : ℝ} (hs : 0 < s) (c : E3)

include hψ in
theorem contDiff_moved : ContDiff ℝ 1 (moved s c ψ) :=
  contDiff_const.mul (hψ.comp (((contDiff_fst.const_smul s).add contDiff_const).prodMk
    ((contDiff_snd.const_smul s).add contDiff_const)))

include hs in
theorem hasCompactSupport_moved (hc : HasCompactSupport ψ) : HasCompactSupport (moved s c ψ) :=
  (hc.comp_homeomorph ((Homeomorph.smulOfNeZero s hs.ne').trans (Homeomorph.addRight ((c, c) : E3 × E3)))).mul_left

include hs in
theorem integral_moved_sq : ∫ p, moved s c ψ p ^ 2 = ∫ p, ψ p ^ 2 := by
  simp only [moved, mul_pow]
  rw [integral_const_mul, integral_comp_move hs c fun q => ψ q ^ 2]
  field_simp

include hψ hs in
theorem gradSq₁_moved : gradSq₁ (moved s c ψ) = s ^ 2 * gradSq₁ ψ := by
  have h : ∀ p : E3 × E3, ‖fderiv ℝ (fun x => moved s c ψ (x, p.2)) p.1‖ ^ 2 =
      s ^ 8 * (fun q : E3 × E3 => ‖fderiv ℝ (fun x => ψ (x, q.2)) q.1‖ ^ 2) (s • p.1 + c, s • p.2 + c) := fun p => by
    refine (congrArg (‖·‖ ^ 2) (fderiv_comp_move (contDiff_section hψ (s • p.2 + c)) (s ^ 3) s c p.1)).trans ?_
    rw [norm_smul, Real.norm_of_nonneg (by positivity)]
    ring
  simp only [gradSq₁, h]
  rw [integral_const_mul, integral_comp_move hs c fun q : E3 × E3 => ‖fderiv ℝ (fun x => ψ (x, q.2)) q.1‖ ^ 2]
  field_simp

include hψ hs in
theorem gradSq₂_moved : gradSq₂ (moved s c ψ) = s ^ 2 * gradSq₂ ψ := by
  have h : ∀ p : E3 × E3, ‖fderiv ℝ (fun y => moved s c ψ (p.1, y)) p.2‖ ^ 2 =
      s ^ 8 * (fun q : E3 × E3 => ‖fderiv ℝ (fun y => ψ (q.1, y)) q.2‖ ^ 2) (s • p.1 + c, s • p.2 + c) := fun p => by
    refine (congrArg (‖·‖ ^ 2) (fderiv_comp_move (g := fun y => ψ (s • p.1 + c, y))
      (hψ.comp (contDiff_const.prodMk contDiff_id)) (s ^ 3) s c p.2)).trans ?_
    rw [norm_smul, Real.norm_of_nonneg (by positivity)]
    ring
  simp only [gradSq₂, h]
  rw [integral_const_mul, integral_comp_move hs c fun q : E3 × E3 => ‖fderiv ℝ (fun y => ψ (q.1, y)) q.2‖ ^ 2]
  field_simp

include hψ hs in
/-- The kinetic energy: translation keeps it, dilation multiplies it by `s²`. -/
theorem kinetic_moved : kinetic (moved s c ψ) = s ^ 2 * kinetic ψ := by
  rw [kinetic, kinetic, gradSq₁_moved hψ hs, gradSq₂_moved hψ hs]; ring

include hs in
/-- A potential `V` with `V p = s W (s p + c)`, as Coulomb terms have. -/
theorem integral_potential_moved {V W : E3 × E3 → ℝ} (h : ∀ p, V p = s * W (s • p.1 + c, s • p.2 + c)) :
    ∫ p, V p * moved s c ψ p ^ 2 = s * ∫ p, W p * ψ p ^ 2 := by
  have e : ∀ p : E3 × E3, V p * moved s c ψ p ^ 2 =
      s ^ 7 * (fun q => W q * ψ q ^ 2) (s • p.1 + c, s • p.2 + c) := fun p => by
    simp only [h p, moved]; ring
  simp only [e]
  rw [integral_const_mul, integral_comp_move hs c fun q => W q * ψ q ^ 2]
  field_simp

end Moved

/-- `moved` on unit functions. -/
noncomputable def Trial.move (s : ℝ) (hs : 0 < s) (c : E3) (ψ : Trial) : Trial :=
  ⟨moved s c ψ.1, contDiff_moved ψ.2.1 c, hasCompactSupport_moved hs c ψ.2.2.1, (integral_moved_sq hs c).trans ψ.2.2.2⟩

/-- The distance from `s x + c` to `s a + c`. It holds at `x = a` too, as `1 / 0 = 0` in Lean. -/
theorem one_div_norm_move {s : ℝ} (hs : 0 < s) (x a b c : E3) (hb : b = s • a + c) :
    1 / ‖x - a‖ = s * (1 / ‖s • x + c - b‖) := by
  have : s • x + c - b = s • (x - a) := by rw [hb, smul_sub]; abel
  rw [this, norm_smul, Real.norm_of_nonneg hs.le]
  field_simp

/-- The energy of `ψ` for H2 with the nuclei at `∓ (R/2) e`, `1/R` included. Nothing is scaled here. -/
noncomputable def h2Energy (e : E3) (R : ℝ) (ψ : Trial) : ℝ := kinetic ψ.1 + ∫ p, coulomb e R p * ψ.1 p ^ 2

/-- Dilation by `R`: the energy at the distance `R` of the dilated function. -/
theorem h2Energy_move (e : E3) {R : ℝ} (hR : 0 < R) (ψ : Trial) :
    h2Energy e R (ψ.move R⁻¹ (inv_pos.2 hR) 0) = trialT ψ / R ^ 2 + trialV e ψ / R := by
  have hs := inv_pos.2 hR
  have hV : ∀ p, coulomb e R p = R⁻¹ * coulomb e 1 (R⁻¹ • p.1 + 0, R⁻¹ • p.2 + 0) := fun p => by
    have hA : (-(1 / 2 : ℝ)) • e = R⁻¹ • ((-(R / 2)) • e) + 0 := by
      rw [add_zero, smul_smul]; congr 1; field_simp
    have hB : (1 / 2 : ℝ) • e = R⁻¹ • ((R / 2) • e) + 0 := by
      rw [add_zero, smul_smul]; congr 1; field_simp
    have h12 := one_div_norm_move hs p.1 p.2 _ 0 rfl
    simp only [coulomb]
    rw [one_div_norm_move hs p.1 _ _ 0 hA, one_div_norm_move hs p.1 _ _ 0 hB, one_div_norm_move hs p.2 _ _ 0 hA,
      one_div_norm_move hs p.2 _ _ 0 hB, h12]
    ring
  rw [h2Energy, Trial.move, kinetic_moved ψ.2.1 hs, integral_potential_moved hs 0 hV, trialT, trialV]
  field_simp

theorem move_surjective {R : ℝ} (hR : 0 < R) : Function.Surjective (Trial.move R⁻¹ (inv_pos.2 hR) 0) := fun ψ => by
  refine ⟨ψ.move R hR 0, Subtype.ext (funext fun p => ?_)⟩
  simp only [Trial.move, moved, add_zero, smul_smul, mul_inv_cancel₀ hR.ne', one_smul]
  field_simp

/-- **The scaling of P1**, for the functions in `Trial`: `energy` is the infimum of the energies with the nuclei at the distance `R`. -/
theorem energy_eq_iInf (e : E3) {R : ℝ} (hR : 0 < R) : energy trialT (trialV e) R = ⨅ ψ, h2Energy e R ψ :=
  (move_surjective hR).iInf_congr _ fun ψ => h2Energy_move e hR ψ

end H2Depth
