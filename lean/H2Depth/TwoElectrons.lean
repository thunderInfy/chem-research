import H2Depth.Localise
import Mathlib.MeasureTheory.Integral.Prod

/-!
# P7 of `notes/h2-well-depth.md` for two electrons

`ψ` is a real `C¹` function with compact support on `ℝ³ × ℝ³`. The bound for one electron holds for `x ↦ ψ (x, y)` at every `y`,
and Fubini adds it up. The same is done with the electrons exchanged. The repulsion is dropped, but its integral is proved to be
finite first: it is a Coulomb integral in `x` with the centre `y`.
-/

open MeasureTheory Filter Topology

namespace H2Depth

/-- `∫ |∇₁ψ|²`. -/
noncomputable def gradSq₁ (ψ : E3 × E3 → ℝ) : ℝ := ∫ p : E3 × E3, ‖fderiv ℝ (fun x => ψ (x, p.2)) p.1‖ ^ 2

/-- `∫ |∇₂ψ|²`. -/
noncomputable def gradSq₂ (ψ : E3 × E3 → ℝ) : ℝ := ∫ p : E3 × E3, ‖fderiv ℝ (fun y => ψ (p.1, y)) p.2‖ ^ 2

/-- The kinetic energy of two electrons, `⟨ψ, Tψ⟩`. -/
noncomputable def kinetic (ψ : E3 × E3 → ℝ) : ℝ := 1 / 2 * (gradSq₁ ψ + gradSq₂ ψ)

/-- All Coulomb terms of H2 with the nuclei at `∓ (D/2) e`, `1/D` included. -/
noncomputable def coulomb (e : E3) (D : ℝ) (p : E3 × E3) : ℝ :=
  -(1 / ‖p.1 - (-(D / 2)) • e‖) - 1 / ‖p.1 - (D / 2) • e‖ - 1 / ‖p.2 - (-(D / 2)) • e‖ - 1 / ‖p.2 - (D / 2) • e‖
    + 1 / ‖p.1 - p.2‖ + 1 / D

/-- The integral of the potential, term by term, for any `ψ` for which every term is finite. -/
theorem integral_coulomb_of {ψ : E3 × E3 → ℝ} (e : E3) (D : ℝ)
    (i1 : Integrable fun p : E3 × E3 => ψ p ^ 2 / ‖p.1 - (-(D / 2)) • e‖)
    (i2 : Integrable fun p : E3 × E3 => ψ p ^ 2 / ‖p.1 - (D / 2) • e‖)
    (i3 : Integrable fun p : E3 × E3 => ψ p ^ 2 / ‖p.2 - (-(D / 2)) • e‖)
    (i4 : Integrable fun p : E3 × E3 => ψ p ^ 2 / ‖p.2 - (D / 2) • e‖)
    (i5 : Integrable fun p : E3 × E3 => ψ p ^ 2 / ‖p.1 - p.2‖) (i0 : Integrable fun p => ψ p ^ 2) :
    Integrable (fun p => coulomb e D p * ψ p ^ 2) ∧ ∫ p, coulomb e D p * ψ p ^ 2 =
      -(∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - (-(D / 2)) • e‖) - (∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - (D / 2) • e‖)
      - (∫ p : E3 × E3, ψ p ^ 2 / ‖p.2 - (-(D / 2)) • e‖) - (∫ p : E3 × E3, ψ p ^ 2 / ‖p.2 - (D / 2) • e‖)
      + (∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - p.2‖) + 1 / D * ∫ p, ψ p ^ 2 := by
  have i6 := i0.const_mul (1 / D)
  have e1 : (fun p => coulomb e D p * ψ p ^ 2) = fun p : E3 × E3 =>
      -(ψ p ^ 2 / ‖p.1 - (-(D / 2)) • e‖) - ψ p ^ 2 / ‖p.1 - (D / 2) • e‖ - ψ p ^ 2 / ‖p.2 - (-(D / 2)) • e‖
        - ψ p ^ 2 / ‖p.2 - (D / 2) • e‖ + ψ p ^ 2 / ‖p.1 - p.2‖ + 1 / D * ψ p ^ 2 := by
    funext p; simp only [coulomb]; ring
  rw [e1]
  refine ⟨((((i1.neg.sub i2).sub i3).sub i4).add i5).add i6, ?_⟩
  refine (integral_add ((((i1.neg.sub i2).sub i3).sub i4).add i5) i6).trans ?_
  rw [integral_const_mul]
  refine congrArg (· + _) ((integral_add (((i1.neg.sub i2).sub i3).sub i4) i5).trans (congrArg (· + _) ?_))
  refine (integral_sub ((i1.neg.sub i2).sub i3) i4).trans (congrArg (· - _) ?_)
  refine (integral_sub (i1.neg.sub i2) i3).trans (congrArg (· - _) ?_)
  exact (integral_sub i1.neg i2).trans (congrArg (· - _) (integral_neg _))

section Two
variable {ψ : E3 × E3 → ℝ} (hψ : ContDiff ℝ 1 ψ) (hc : HasCompactSupport ψ)
include hψ hc

omit hc in
theorem contDiff_swap : ContDiff ℝ 1 fun p : E3 × E3 => ψ p.swap := hψ.comp (contDiff_snd.prodMk contDiff_fst)

omit hψ in
theorem hasCompactSupport_swap : HasCompactSupport fun p : E3 × E3 => ψ p.swap :=
  hc.comp_homeomorph (Homeomorph.prodComm E3 E3)

omit hc in
theorem contDiff_section (y : E3) : ContDiff ℝ 1 fun x => ψ (x, y) := hψ.comp (contDiff_id.prodMk contDiff_const)

omit hψ in
theorem hasCompactSupport_section (y : E3) : HasCompactSupport fun x => ψ (x, y) := by
  refine HasCompactSupport.intro (hc.isCompact.image continuous_fst) fun x hx => ?_
  by_contra h
  exact hx ⟨(x, y), subset_tsupport _ h, rfl⟩

omit hc in
theorem fderiv_section (p : E3 × E3) :
    fderiv ℝ (fun x => ψ (x, p.2)) p.1 = (fderiv ℝ ψ p).comp (ContinuousLinearMap.inl ℝ E3 E3) :=
  ((hψ.differentiable one_ne_zero p).hasFDerivAt.comp p.1 (hasFDerivAt_prodMk_left p.1 p.2)).fderiv

theorem integrable_sq₂ : Integrable fun p => ψ p ^ 2 :=
  (hψ.continuous.pow 2).integrable_of_hasCompactSupport (hc.comp_left (g := fun t : ℝ => t ^ 2) (by simp))

theorem integrable_gradSq₁ : Integrable fun p : E3 × E3 => ‖fderiv ℝ (fun x => ψ (x, p.2)) p.1‖ ^ 2 := by
  simp only [fderiv_section hψ]
  exact (((hψ.continuous_fderiv one_ne_zero).clm_comp continuous_const).norm.pow 2).integrable_of_hasCompactSupport
    ((hc.fderiv ℝ).comp_left (g := fun L : E3 × E3 →L[ℝ] ℝ => ‖L.comp (ContinuousLinearMap.inl ℝ E3 E3)‖ ^ 2) (by simp))

/-- `ψ² / |x - c(y)|` is integrable on `ℝ⁶`: `c` constant is a nucleus, `c y = y` the other electron. -/
theorem integrable_coulomb₁ {c : E3 → E3} (hcm : Measurable c) :
    Integrable fun p : E3 × E3 => ψ p ^ 2 / ‖p.1 - c p.2‖ := by
  have hm : AEStronglyMeasurable (fun p : E3 × E3 => ψ p ^ 2 / ‖p.1 - c p.2‖) (volume.prod volume) :=
    ((hψ.continuous.measurable.pow_const 2).div
      (measurable_fst.sub (hcm.comp measurable_snd)).norm).aestronglyMeasurable
  refine (integrable_prod_iff' hm).2 ⟨Eventually.of_forall fun y =>
    integrable_coulomb (contDiff_section hψ y) (hasCompactSupport_section hc y) (c y), ?_⟩
  refine Integrable.mono' (((integrable_gradSq₁ hψ hc).integral_prod_right.const_mul (1 / 2)).add
    ((integrable_sq₂ hψ hc).integral_prod_right.const_mul (1 / 2))) hm.norm.prod_swap.integral_prod_right'
    (Eventually.of_forall fun y => ?_)
  have h := hydrogen (contDiff_section hψ y) (hasCompactSupport_section hc y) (c y) zero_le_one
  have e : ∀ x, ‖ψ (x, y) ^ 2 / ‖x - c y‖‖ = ψ (x, y) ^ 2 / ‖x - c y‖ := fun x =>
    Real.norm_of_nonneg (by positivity)
  simp only [e, Pi.add_apply]
  rw [Real.norm_of_nonneg (integral_nonneg fun x => by positivity)]
  simpa using h

/-- The bound for the first electron, on `ℝ⁶`. -/
theorem first_electron {e : E3} (he : ‖e‖ = 1) {D w lam : ℝ} (hl : 0 ≤ lam) (h0 : 0 < w) (hw : w < D / 2) :
    lam * ((∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - (-(D / 2)) • e‖) + ∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - (D / 2) • e‖) ≤
      1 / 2 * gradSq₁ ψ + (lam ^ 2 / 2 + lam / (D / 2 - w) + Real.pi ^ 2 / (32 * w ^ 2)) * ∫ p, ψ p ^ 2 := by
  have iA := integrable_coulomb₁ hψ hc (c := fun _ => (-(D / 2)) • e) measurable_const
  have iB := integrable_coulomb₁ hψ hc (c := fun _ => (D / 2) • e) measurable_const
  have iG := integrable_gradSq₁ hψ hc
  have iS := integrable_sq₂ hψ hc
  rw [gradSq₁, Measure.volume_eq_prod, integral_prod_symm _ iA, integral_prod_symm _ iB, integral_prod_symm _ iG,
    integral_prod_symm _ iS, ← integral_add iA.integral_prod_right iB.integral_prod_right, ← integral_const_mul,
    ← integral_const_mul, ← integral_const_mul,
    ← integral_add (iG.integral_prod_right.const_mul _) (iS.integral_prod_right.const_mul _)]
  exact integral_mono ((iA.integral_prod_right.add iB.integral_prod_right).const_mul _)
    ((iG.integral_prod_right.const_mul _).add (iS.integral_prod_right.const_mul _)) fun y =>
      one_electron (contDiff_section hψ y) (hasCompactSupport_section hc y) he hl h0 hw

theorem integrable_coulomb₂ (c : E3) : Integrable fun p : E3 × E3 => ψ p ^ 2 / ‖p.2 - c‖ :=
  (integrable_coulomb₁ (contDiff_swap hψ) (hasCompactSupport_swap hc) (c := fun _ => c) measurable_const).swap

/-- The integral of the potential, term by term. Every term is finite. -/
theorem integral_coulomb (e : E3) (D : ℝ) :
    Integrable (fun p => coulomb e D p * ψ p ^ 2) ∧ ∫ p, coulomb e D p * ψ p ^ 2 =
      -(∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - (-(D / 2)) • e‖) - (∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - (D / 2) • e‖)
      - (∫ p : E3 × E3, ψ p ^ 2 / ‖p.2 - (-(D / 2)) • e‖) - (∫ p : E3 × E3, ψ p ^ 2 / ‖p.2 - (D / 2) • e‖)
      + (∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - p.2‖) + 1 / D * ∫ p, ψ p ^ 2 :=
  integral_coulomb_of e D (integrable_coulomb₁ hψ hc (c := fun _ => (-(D / 2)) • e) measurable_const)
    (integrable_coulomb₁ hψ hc (c := fun _ => (D / 2) • e) measurable_const) (integrable_coulomb₂ hψ hc _)
    (integrable_coulomb₂ hψ hc _) (integrable_coulomb₁ hψ hc (c := fun y => y) measurable_id) (integrable_sq₂ hψ hc)

/-- **P7 for two electrons**, with every Coulomb term multiplied by `lam`. -/
theorem two_electrons {e : E3} (he : ‖e‖ = 1) {D w lam : ℝ} (hl : 0 ≤ lam) (h0 : 0 < w) (hw : w < D / 2) :
    -(lam ^ 2 + 2 * (lam / (D / 2 - w)) + Real.pi ^ 2 / (16 * w ^ 2) - lam / D) * ∫ p, ψ p ^ 2 ≤
      kinetic ψ + lam * ∫ p, coulomb e D p * ψ p ^ 2 := by
  have h1 := first_electron hψ hc he hl h0 hw
  have h2 := first_electron (contDiff_swap hψ) (hasCompactSupport_swap hc) he hl h0 hw
  have sw : ∀ f : E3 × E3 → ℝ, ∫ p : E3 × E3, f p.swap = ∫ p, f p := fun f => by
    rw [Measure.volume_eq_prod]; exact integral_prod_swap f
  have g : gradSq₁ (fun p : E3 × E3 => ψ p.swap) = gradSq₂ ψ :=
    sw fun p => ‖fderiv ℝ (fun y => ψ (p.1, y)) p.2‖ ^ 2
  have a1 : ∫ p : E3 × E3, ψ p.swap ^ 2 / ‖p.1 - (-(D / 2)) • e‖ = ∫ p : E3 × E3, ψ p ^ 2 / ‖p.2 - (-(D / 2)) • e‖ :=
    sw fun p => ψ p ^ 2 / ‖p.2 - (-(D / 2)) • e‖
  have a2 : ∫ p : E3 × E3, ψ p.swap ^ 2 / ‖p.1 - (D / 2) • e‖ = ∫ p : E3 × E3, ψ p ^ 2 / ‖p.2 - (D / 2) • e‖ :=
    sw fun p => ψ p ^ 2 / ‖p.2 - (D / 2) • e‖
  rw [g, sw fun p => ψ p ^ 2, a1, a2] at h2
  have h3 : 0 ≤ lam * ∫ p : E3 × E3, ψ p ^ 2 / ‖p.1 - p.2‖ :=
    mul_nonneg hl (integral_nonneg fun p => by positivity)
  rw [(integral_coulomb hψ hc e D).2, kinetic]
  have h4 : Real.pi ^ 2 / (16 * w ^ 2) = 2 * (Real.pi ^ 2 / (32 * w ^ 2)) := by field_simp; norm_num
  rw [h4]
  have h5 : lam * (1 / D * ∫ p, ψ p ^ 2) = lam / D * ∫ p, ψ p ^ 2 := by ring
  linarith

/-- The form in the note: nuclei at the distance `R`, `w = R/6`. -/
theorem large_distance {e : E3} (he : ‖e‖ = 1) {R : ℝ} (hR : 0 < R) :
    (-1 - 5 / R - 9 * Real.pi ^ 2 / (4 * R ^ 2)) * ∫ p, ψ p ^ 2 ≤
      kinetic ψ + ∫ p, coulomb e R p * ψ p ^ 2 := by
  have h := two_electrons hψ hc he zero_le_one (show 0 < R / 6 by positivity) (show R / 6 < R / 2 by linarith)
  rw [one_mul] at h
  refine (le_of_eq ?_).trans h
  congr 1
  have : R / 2 - R / 6 = R / 3 := by ring
  rw [this]; field_simp; ring

end Two

end H2Depth
