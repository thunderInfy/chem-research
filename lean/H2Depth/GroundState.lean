import H2Depth.Density
import H2Depth.Helium
import Mathlib.Analysis.Calculus.Gradient.Basic

/-!
# The ground-state energy `E₀(R)`: from smooth trial functions to `H¹(ℝ³ × ℝ³)`

`Trial` holds `C¹` functions of compact support. The ground-state energy is the infimum over a larger set, the unit functions in `H¹`:
`ψ` in `L²` with weak gradients in `L²` (`H1`, `E₀`). Here the two infima are proved to be equal (`E₀_eq_energy`). So the lower bound of
`Helium.lean` is a lower bound for `E₀(R)` (`ground_state_lower_bound`).

The steps. `C¹` functions of compact support are dense in `H¹` (`Density.lean`). A Coulomb integral is at most
`½ ∫ |∇ψ|² + ½ ∫ ψ²`. This is the hydrogen inequality for `C¹` functions, and Fatou's lemma carries it to `H¹`, finiteness included. Applied
to a difference, it shows that the Coulomb terms converge along the sequence. The kinetic energy and the norm converge by density.

`H1` has real functions of two positions. That complex values, spin and antisymmetry do not lower the infimum is not proved in Lean;
`notes/lean.md` gives the argument.
-/

open MeasureTheory Filter Topology ContDiff

namespace H2Depth

/-! ### Definitions -/

/-- A function in `H¹(ℝ³ × ℝ³)` with its weak gradients: `ψ`, `g₁` and `g₂` are in `L²`, and integration by parts holds against every
smooth function `φ` of compact support, in every direction `v` of the first electron (`g₁`) and of the second (`g₂`). -/
structure H1 where
  ψ : E3 × E3 → ℝ
  g₁ : E3 × E3 → E3
  g₂ : E3 × E3 → E3
  memLp : MemLp ψ 2
  memLp₁ : MemLp g₁ 2
  memLp₂ : MemLp g₂ 2
  weak₁ : ∀ φ : E3 × E3 → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∀ v : E3,
    ∫ p, ψ p * fderiv ℝ φ p (v, 0) = -∫ p, inner ℝ (g₁ p) v * φ p
  weak₂ : ∀ φ : E3 × E3 → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∀ v : E3,
    ∫ p, ψ p * fderiv ℝ φ p (0, v) = -∫ p, inner ℝ (g₂ p) v * φ p

/-- The energy of H2 with the nuclei at `∓ (R/2) e`, `1/R` included: `½ ∫ |∇₁ψ|² + ½ ∫ |∇₂ψ|² + ∫ V ψ²`. -/
noncomputable def H1.energy (e : E3) (R : ℝ) (u : H1) : ℝ :=
  1 / 2 * ((∫ p, ‖u.g₁ p‖ ^ 2) + ∫ p, ‖u.g₂ p‖ ^ 2) + ∫ p, coulomb e R p * u.ψ p ^ 2

/-- The unit functions in `H¹`. -/
def UnitH1 : Type := {u : H1 // ∫ p, u.ψ p ^ 2 = 1}

/-- **The ground-state energy** of H2 at the distance `R`: the infimum of the energy over the unit functions in `H¹`. -/
noncomputable def E₀ (e : E3) (R : ℝ) : ℝ := ⨅ u : UnitH1, u.1.energy e R

/-! ### Weak derivatives on `ℝ³ × ℝ³` -/

instance isAddHaar_pair : (volume : Measure (E3 × E3)).IsAddHaarMeasure := by
  rw [Measure.volume_eq_prod]; exact Measure.prod.instIsAddHaarMeasure _ _

section Weak
variable {u v : E3 × E3 → ℝ} {G H : E3 × E3 → E3 × E3 →L[ℝ] ℝ}

theorem integrable_mul_test {f φ : E3 × E3 → ℝ} (hf : MemLp f 2) (hφ : Continuous φ) (hs : HasCompactSupport φ) :
    Integrable fun p => f p * φ p := hf.integrable_mul (hφ.memLp_of_hasCompactSupport (p := 2) hs)

theorem memLp_apply (hG : MemLp G 2) (w : E3 × E3) : MemLp (fun p => G p w) 2 :=
  (ContinuousLinearMap.apply ℝ ℝ w).comp_memLp' hG

theorem test_deriv {φ : E3 × E3 → ℝ} (hφ : ContDiff ℝ ∞ φ) (hs : HasCompactSupport φ) (w : E3 × E3) :
    Continuous (fun p => fderiv ℝ φ p w) ∧ HasCompactSupport fun p => fderiv ℝ φ p w :=
  ⟨(hφ.continuous_fderiv (by simp)).clm_apply continuous_const,
    (hs.fderiv ℝ).comp_left (g := fun L : E3 × E3 →L[ℝ] ℝ => L w) (by simp)⟩

/-- For a `C¹` function of compact support the derivative is a weak derivative. -/
theorem isWeakDeriv_fderiv (hv : ContDiff ℝ 1 v) (hc : HasCompactSupport v) : IsWeakDeriv volume v (fderiv ℝ v) := by
  intro φ hφ hs w
  have h2 := memLp_apply ((hv.continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport (hc.fderiv ℝ)) w
  have h1 : MemLp v 2 := hv.continuous.memLp_of_hasCompactSupport hc
  exact integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (integrable_mul_test h2 hφ.continuous hs)
    (integrable_mul_test h1 (test_deriv hφ hs w).1 (test_deriv hφ hs w).2) (integrable_mul_test h1 hφ.continuous hs)
    (fun x _ => hv.differentiable one_ne_zero x) (fun x _ => hφ.differentiable (by simp) x)

theorem IsWeakDeriv.sub (hu : MemLp u 2) (hG : MemLp G 2) (hv : MemLp v 2) (hH : MemLp H 2)
    (h : IsWeakDeriv volume u G) (h' : IsWeakDeriv volume v H) :
    IsWeakDeriv volume (fun p => u p - v p) fun p => G p - H p := by
  intro φ hφ hs w
  have t := test_deriv hφ hs w
  simp only [sub_mul, ContinuousLinearMap.sub_apply]
  rw [integral_sub (integrable_mul_test hu t.1 t.2) (integrable_mul_test hv t.1 t.2),
    integral_sub (integrable_mul_test (memLp_apply hG w) hφ.continuous hs) (integrable_mul_test (memLp_apply hH w) hφ.continuous hs),
    h φ hφ hs w, h' φ hφ hs w]
  ring

/-- The approximating sequence, from `exists_near`. -/
theorem exists_seq (hu : MemLp u 2) (hG : MemLp G 2) (hw : IsWeakDeriv volume u G) :
    ∃ v : ℕ → E3 × E3 → ℝ, (∀ n, ContDiff ℝ 1 (v n)) ∧ (∀ n, HasCompactSupport (v n)) ∧
      Tendsto (fun n => ∫ p, ‖v n p - u p‖ ^ 2) atTop (𝓝 0) ∧
      Tendsto (fun n => ∫ p, ‖fderiv ℝ (v n) p - G p‖ ^ 2) atTop (𝓝 0) := by
  have h := fun n : ℕ => exists_near hu hG hw (show 0 < 1 / ((n : ℝ) + 1) by positivity)
  choose v h1 h2 h3 h4 using h
  have l : Tendsto (fun n : ℕ => 1 / ((n : ℝ) + 1)) atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  exact ⟨v, h1, h2, squeeze_zero (fun n => integral_nonneg fun p => by positivity) (fun n => (h3 n).le) l,
    squeeze_zero (fun n => integral_nonneg fun p => by positivity) (fun n => (h4 n).le) l⟩

/-! ### Coulomb integrals -/

/-- `d` is a distance for which the hydrogen inequality holds on `C¹` functions of compact support, finiteness included. -/
def CoulombLike (d : E3 × E3 → ℝ) : Prop := (∀ p, 0 ≤ d p) ∧ ∀ v : E3 × E3 → ℝ, ContDiff ℝ 1 v → HasCompactSupport v →
  Integrable (fun p => v p ^ 2 / d p) ∧ ∫ p, v p ^ 2 / d p ≤ 1 / 2 * (∫ p, ‖fderiv ℝ v p‖ ^ 2) + 1 / 2 * ∫ p, v p ^ 2

/-- The distance of the first electron from `c`: a nucleus (`c` constant) or the other electron (`c y = y`). -/
theorem coulombLike₁ {c : E3 → E3} (hcm : Measurable c) : CoulombLike fun p => ‖p.1 - c p.2‖ := by
  refine ⟨fun p => norm_nonneg _, fun v hv hc => ⟨integrable_coulomb₁ hv hc hcm, ?_⟩⟩
  have iA := integrable_coulomb₁ hv hc hcm
  have iG := integrable_gradSq₁ hv hc
  have iS := integrable_sq₂ hv hc
  have h1 : ∫ p : E3 × E3, v p ^ 2 / ‖p.1 - c p.2‖ ≤ 1 / 2 * gradSq₁ v + 1 / 2 * ∫ p, v p ^ 2 := by
    rw [gradSq₁, Measure.volume_eq_prod, integral_prod_symm _ iA, integral_prod_symm _ iG, integral_prod_symm _ iS,
      ← integral_const_mul, ← integral_const_mul,
      ← integral_add (iG.integral_prod_right.const_mul _) (iS.integral_prod_right.const_mul _)]
    refine integral_mono iA.integral_prod_right
      ((iG.integral_prod_right.const_mul _).add (iS.integral_prod_right.const_mul _)) fun y => ?_
    simpa using hydrogen (contDiff_section hv y) (hasCompactSupport_section hc y) (c y) zero_le_one
  have h2 : gradSq₁ v ≤ ∫ p, ‖fderiv ℝ v p‖ ^ 2 := by
    refine integral_mono iG (integrable_sq_norm ((hv.continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport (hc.fderiv ℝ)))
      fun p => ?_
    simp only [fderiv_section hv]
    refine pow_le_pow_left₀ (norm_nonneg _) ((ContinuousLinearMap.opNorm_comp_le _ _).trans ?_) 2
    exact mul_le_of_le_one_right (norm_nonneg _) (ContinuousLinearMap.norm_inl_le_one ℝ E3 E3)
  linarith

theorem integral_swap (f : E3 × E3 → ℝ) : ∫ p : E3 × E3, f p.swap = ∫ p, f p := by
  rw [Measure.volume_eq_prod]; exact integral_prod_swap f

/-- The distance of the second electron from a nucleus. -/
theorem coulombLike₂ (c : E3) : CoulombLike fun p => ‖p.2 - c‖ := by
  refine ⟨fun p => norm_nonneg _, fun v hv hc => ⟨integrable_coulomb₂ hv hc c, ?_⟩⟩
  have h := ((coulombLike₁ (c := fun _ => c) measurable_const).2 _ (contDiff_swap hv) (hasCompactSupport_swap hc)).2
  have hn : ∀ p : E3 × E3, ‖fderiv ℝ (fun p : E3 × E3 => v p.swap) p‖ ≤ ‖fderiv ℝ v p.swap‖ := fun p => by
    let s : E3 × E3 →L[ℝ] E3 × E3 := (ContinuousLinearMap.snd ℝ E3 E3).prod (ContinuousLinearMap.fst ℝ E3 E3)
    have e : fderiv ℝ (fun p : E3 × E3 => v p.swap) p = (fderiv ℝ v p.swap).comp s :=
      ((hv.differentiable one_ne_zero p.swap).hasFDerivAt.comp p s.hasFDerivAt).fderiv
    rw [e]
    refine (ContinuousLinearMap.opNorm_comp_le _ _).trans (mul_le_of_le_one_right (norm_nonneg _) ?_)
    refine ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun q => ?_
    rw [one_mul]
    exact max_le (norm_snd_le q) (norm_fst_le q)
  have m : ∫ p, ‖fderiv ℝ (fun p : E3 × E3 => v p.swap) p‖ ^ 2 ≤ ∫ p, ‖fderiv ℝ v p‖ ^ 2 := by
    rw [← integral_swap fun p => ‖fderiv ℝ v p‖ ^ 2]
    have i := integrable_sq_norm (((contDiff_swap hv).continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport (μ := volume) (p := 2)
      ((hasCompactSupport_swap hc).fderiv ℝ))
    have j := integrable_sq_norm ((hv.continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport (μ := volume) (p := 2) (hc.fderiv ℝ))
    exact integral_mono i j.swap fun p => pow_le_pow_left₀ (norm_nonneg _) (hn p) 2
  have a := integral_swap fun p => v p ^ 2 / ‖p.2 - c‖
  have b := integral_swap fun p => v p ^ 2
  simp only [Prod.snd_swap] at a
  rw [a, b] at h
  linarith

/-- The hydrogen inequality on `H¹`. The Coulomb integral is finite; that is part of the conclusion. -/
theorem CoulombLike.weak {d : E3 × E3 → ℝ} (hd : CoulombLike d) (hu : MemLp u 2) (hG : MemLp G 2) (hw : IsWeakDeriv volume u G) :
    Integrable (fun p => u p ^ 2 / d p) ∧ ∫ p, u p ^ 2 / d p ≤ 1 / 2 * (∫ p, ‖G p‖ ^ 2) + 1 / 2 * ∫ p, u p ^ 2 := by
  obtain ⟨v, vc, vs, l1, l2⟩ := exists_seq hu hG hw
  have v2 : ∀ n, MemLp (v n) 2 := fun n => (vc n).continuous.memLp_of_hasCompactSupport (vs n)
  have v2' : ∀ n, MemLp (fderiv ℝ (v n)) 2 := fun n =>
    ((vc n).continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport ((vs n).fderiv ℝ)
  obtain ⟨ns, hns, hae⟩ := exists_subseq_ae v2 hu l1
  have t1 := tendsto_sq_norm v2 hu l1
  have t2 := tendsto_sq_norm v2' hG l2
  simp only [Real.norm_eq_abs, sq_abs] at t1
  have t := (((t2.const_mul (1 / 2)).add (t1.const_mul (1 / 2))).comp hns.tendsto_atTop)
  have key : ∀ δ : ℝ, 0 < δ → Integrable (fun p => u p ^ 2 / d p) ∧
      ∫ p, u p ^ 2 / d p ≤ 1 / 2 * (∫ p, ‖G p‖ ^ 2) + 1 / 2 * (∫ p, u p ^ 2) + δ := fun δ hδ =>
    fatou (f := fun i p => v (ns i) p ^ 2 / d p) (fun i => (hd.2 _ (vc _) (vs _)).1)
      (fun i p => div_nonneg (sq_nonneg _) (hd.1 p)) (hae.mono fun p hp => (hp.pow 2).div_const _)
      ((t.eventually_lt_const (lt_add_of_pos_right _ hδ)).mono fun i hi => ((hd.2 _ (vc _) (vs _)).2).trans hi.le).frequently
  exact ⟨(key 1 one_pos).1, le_of_forall_pos_le_add fun δ hδ => (key δ hδ).2⟩

/-- Coulomb integrals converge along a sequence that converges in `H¹`. -/
theorem CoulombLike.tendsto {d : E3 × E3 → ℝ} (hd : CoulombLike d) (hu : MemLp u 2) (hG : MemLp G 2) (hw : IsWeakDeriv volume u G)
    {v : ℕ → E3 × E3 → ℝ} (vc : ∀ n, ContDiff ℝ 1 (v n)) (vs : ∀ n, HasCompactSupport (v n))
    (l1 : Tendsto (fun n => ∫ p, ‖v n p - u p‖ ^ 2) atTop (𝓝 0))
    (l2 : Tendsto (fun n => ∫ p, ‖fderiv ℝ (v n) p - G p‖ ^ 2) atTop (𝓝 0)) :
    Tendsto (fun n => ∫ p, v n p ^ 2 / d p) atTop (𝓝 (∫ p, u p ^ 2 / d p)) := by
  have v2 : ∀ n, MemLp (v n) 2 := fun n => (vc n).continuous.memLp_of_hasCompactSupport (vs n)
  have v2' : ∀ n, MemLp (fderiv ℝ (v n)) 2 := fun n =>
    ((vc n).continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport ((vs n).fderiv ℝ)
  have hdiff := fun n => hd.weak ((v2 n).sub hu) ((v2' n).sub hG)
    ((isWeakDeriv_fderiv (vc n) (vs n)).sub (v2 n) (v2' n) hu hG hw)
  have e : ∀ (f : E3 × E3 → ℝ) p, 1 / d p * ‖f p‖ ^ 2 = f p ^ 2 / d p := fun f p => by
    rw [Real.norm_eq_abs, sq_abs]; ring
  have e' : ∀ n p, 1 / d p * ‖v n p - u p‖ ^ 2 = (v n p - u p) ^ 2 / d p := fun n p => e (fun p => v n p - u p) p
  have := tendsto_weighted (w := fun p => 1 / d p) (f := v) (g := u) (μ := volume) (fun p => one_div_nonneg.2 (hd.1 p))
    (by simpa only [e] using fun n => (hd.2 _ (vc n) (vs n)).1) (by simpa only [e] using (hd.weak hu hG hw).1)
    (by simpa only [e'] using fun n => (hdiff n).1) (by
      simp only [e']
      refine squeeze_zero (fun n => integral_nonneg fun p => div_nonneg (sq_nonneg _) (hd.1 p)) (fun n => (hdiff n).2) ?_
      have := (l2.const_mul (1 / 2)).add (l1.const_mul (1 / 2))
      simpa only [Real.norm_eq_abs, sq_abs, mul_zero, add_zero, Pi.sub_apply] using this)
  simpa only [e] using this

/-! ### The kinetic energy -/

theorem memLp_comp (hG : MemLp G 2) {j : E3 →L[ℝ] E3 × E3} (hj : ‖j‖ ≤ 1) : MemLp (fun p => (G p).comp j) 2 :=
  hG.mono ((continuous_id.clm_comp continuous_const).comp_aestronglyMeasurable hG.1) (Eventually.of_forall fun _ =>
    (ContinuousLinearMap.opNorm_comp_le _ _).trans (mul_le_of_le_one_right (norm_nonneg _) hj))

/-- One electron's part of the derivative converges with the whole. -/
theorem tendsto_comp (hG : MemLp G 2) {D : ℕ → E3 × E3 → E3 × E3 →L[ℝ] ℝ} (hD : ∀ n, MemLp (D n) 2)
    (h : Tendsto (fun n => ∫ p, ‖D n p - G p‖ ^ 2) atTop (𝓝 0)) {j : E3 →L[ℝ] E3 × E3} (hj : ‖j‖ ≤ 1) :
    Tendsto (fun n => ∫ p, ‖(D n p).comp j‖ ^ 2) atTop (𝓝 (∫ p, ‖(G p).comp j‖ ^ 2)) := by
  refine tendsto_sq_norm (fun n => memLp_comp (hD n) hj) (memLp_comp hG hj)
    (squeeze_zero (fun n => integral_nonneg fun p => by positivity) (fun n => ?_) h)
  refine integral_mono (integrable_sq_norm ((memLp_comp (hD n) hj).sub (memLp_comp hG hj))) (integrable_sq_norm ((hD n).sub hG))
    fun p => pow_le_pow_left₀ (norm_nonneg _) ?_ 2
  rw [← ContinuousLinearMap.sub_comp]
  exact (ContinuousLinearMap.opNorm_comp_le _ _).trans (mul_le_of_le_one_right (norm_nonneg _) hj)

theorem fderiv_section₂ (hv : ContDiff ℝ 1 v) (p : E3 × E3) :
    fderiv ℝ (fun y => v (p.1, y)) p.2 = (fderiv ℝ v p).comp (ContinuousLinearMap.inr ℝ E3 E3) :=
  ((hv.differentiable one_ne_zero p).hasFDerivAt.comp p.2 (hasFDerivAt_prodMk_right p.1 p.2)).fderiv

end Weak

/-! ### The two infima -/

/-- The weak gradients of both electrons as one linear functional. -/
noncomputable def H1.deriv (u : H1) (p : E3 × E3) : E3 × E3 →L[ℝ] ℝ :=
  (innerSL ℝ (u.g₁ p)).comp (ContinuousLinearMap.fst ℝ E3 E3) + (innerSL ℝ (u.g₂ p)).comp (ContinuousLinearMap.snd ℝ E3 E3)

theorem H1.deriv_apply (u : H1) (p w : E3 × E3) : u.deriv p w = inner ℝ (u.g₁ p) w.1 + inner ℝ (u.g₂ p) w.2 := by
  simp [H1.deriv]

theorem H1.norm_deriv_inl (u : H1) (p : E3 × E3) : ‖(u.deriv p).comp (ContinuousLinearMap.inl ℝ E3 E3)‖ = ‖u.g₁ p‖ := by
  have : (u.deriv p).comp (ContinuousLinearMap.inl ℝ E3 E3) = innerSL ℝ (u.g₁ p) := by ext v; simp [H1.deriv_apply]
  rw [this, innerSL_apply_norm]

theorem H1.norm_deriv_inr (u : H1) (p : E3 × E3) : ‖(u.deriv p).comp (ContinuousLinearMap.inr ℝ E3 E3)‖ = ‖u.g₂ p‖ := by
  have : (u.deriv p).comp (ContinuousLinearMap.inr ℝ E3 E3) = innerSL ℝ (u.g₂ p) := by ext v; simp [H1.deriv_apply]
  rw [this, innerSL_apply_norm]

theorem H1.memLp_deriv (u : H1) : MemLp u.deriv 2 := by
  have c := (innerSL ℝ (E := E3)).continuous
  refine (u.memLp₁.norm.add u.memLp₂.norm).mono' ?_ (Eventually.of_forall fun p => ?_)
  · exact ((c.clm_comp continuous_const).comp_aestronglyMeasurable u.memLp₁.1).add
      ((c.clm_comp continuous_const).comp_aestronglyMeasurable u.memLp₂.1)
  · refine ContinuousLinearMap.opNorm_le_bound _ (add_nonneg (norm_nonneg _) (norm_nonneg _)) fun w => ?_
    show _ ≤ (‖u.g₁ p‖ + ‖u.g₂ p‖) * ‖w‖
    rw [H1.deriv_apply, add_mul]
    exact (norm_add_le _ _).trans (add_le_add
      ((norm_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left (norm_fst_le w) (norm_nonneg _)))
      ((norm_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left (norm_snd_le w) (norm_nonneg _))))

theorem H1.isWeakDeriv (u : H1) : IsWeakDeriv volume u.ψ u.deriv := by
  intro φ hφ hs w
  have a := test_deriv hφ hs (w.1, 0)
  have b := test_deriv hφ hs (0, w.2)
  have e : ∀ p, fderiv ℝ φ p w = fderiv ℝ φ p (w.1, 0) + fderiv ℝ φ p (0, w.2) := fun p => by rw [← map_add]; simp
  have m₁ : MemLp (fun p => inner ℝ (u.g₁ p) w.1) 2 := by simpa [H1.deriv_apply] using memLp_apply u.memLp_deriv (w.1, 0)
  have m₂ : MemLp (fun p => inner ℝ (u.g₂ p) w.2) 2 := by simpa [H1.deriv_apply] using memLp_apply u.memLp_deriv (0, w.2)
  simp only [e, mul_add, H1.deriv_apply, add_mul]
  rw [integral_add (integrable_mul_test u.memLp a.1 a.2) (integrable_mul_test u.memLp b.1 b.2),
    integral_add (integrable_mul_test m₁ hφ.continuous hs) (integrable_mul_test m₂ hφ.continuous hs), u.weak₁ φ hφ hs, u.weak₂ φ hφ hs]
  ring

/-- The integral of the potential on `H¹`: finite, and term by term. -/
theorem H1.integral_coulomb (u : H1) (e : E3) (D : ℝ) :
    Integrable (fun p => coulomb e D p * u.ψ p ^ 2) ∧ ∫ p, coulomb e D p * u.ψ p ^ 2 =
      -(∫ p : E3 × E3, u.ψ p ^ 2 / ‖p.1 - (-(D / 2)) • e‖) - (∫ p : E3 × E3, u.ψ p ^ 2 / ‖p.1 - (D / 2) • e‖)
      - (∫ p : E3 × E3, u.ψ p ^ 2 / ‖p.2 - (-(D / 2)) • e‖) - (∫ p : E3 × E3, u.ψ p ^ 2 / ‖p.2 - (D / 2) • e‖)
      + (∫ p : E3 × E3, u.ψ p ^ 2 / ‖p.1 - p.2‖) + 1 / D * ∫ p, u.ψ p ^ 2 :=
  have h {d : E3 × E3 → ℝ} (hd : CoulombLike d) := (hd.weak u.memLp u.memLp_deriv u.isWeakDeriv).1
  integral_coulomb_of e D (h (coulombLike₁ (c := fun _ => _) measurable_const)) (h (coulombLike₁ (c := fun _ => _) measurable_const))
    (h (coulombLike₂ _)) (h (coulombLike₂ _)) (h (coulombLike₁ (c := fun y => y) measurable_id))
    ((memLp_two_iff_integrable_sq u.memLp.1).1 u.memLp)

/-- The bound on `Trial` for functions that are not normalised. -/
theorem energy_mul_le {e : E3} (he : ‖e‖ = 1) {R : ℝ} (hR : 0 < R) {v : E3 × E3 → ℝ} (hv : ContDiff ℝ 1 v) (hc : HasCompactSupport v)
    (hpos : 0 < ∫ p, v p ^ 2) :
    energy trialT (trialV e) R * ∫ p, v p ^ 2 ≤ kinetic v + ∫ p, coulomb e R p * v p ^ 2 := by
  set N := ∫ p, v p ^ 2 with hN
  set k := (√N)⁻¹ with hk
  have hk2 : k ^ 2 = N⁻¹ := by rw [hk, inv_pow, Real.sq_sqrt hpos.le]
  have h1 : ∫ p, (k * v p) ^ 2 = 1 := by
    simp only [mul_pow]; rw [integral_const_mul, hk2, ← hN, inv_mul_cancel₀ hpos.ne']
  let ψ : Trial := ⟨fun p => k * v p, contDiff_const.mul hv, hc.mul_left, h1⟩
  have g1 : gradSq₁ (fun p => k * v p) = k ^ 2 * gradSq₁ v := by
    rw [gradSq₁, gradSq₁, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun p => ?_)
    show ‖fderiv ℝ (fun x => k * v (x, p.2)) p.1‖ ^ 2 = k ^ 2 * ‖fderiv ℝ (fun x => v (x, p.2)) p.1‖ ^ 2
    rw [fderiv_const_mul ((contDiff_section hv p.2).differentiable one_ne_zero p.1), norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
  have g2 : gradSq₂ (fun p => k * v p) = k ^ 2 * gradSq₂ v := by
    rw [gradSq₂, gradSq₂, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun p => ?_)
    show ‖fderiv ℝ (fun y => k * v (p.1, y)) p.2‖ ^ 2 = k ^ 2 * ‖fderiv ℝ (fun y => v (p.1, y)) p.2‖ ^ 2
    have hd : ContDiff ℝ 1 fun y => v (p.1, y) := hv.comp (contDiff_const.prodMk contDiff_id)
    rw [fderiv_const_mul (hd.differentiable one_ne_zero p.2), norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
  have hE : h2Energy e R ψ = N⁻¹ * (kinetic v + ∫ p, coulomb e R p * v p ^ 2) := by
    have : ∫ p, coulomb e R p * (k * v p) ^ 2 = k ^ 2 * ∫ p, coulomb e R p * v p ^ 2 := by
      rw [← integral_const_mul]; exact integral_congr_ae (Eventually.of_forall fun p => by simp only; ring)
    show kinetic (fun p => k * v p) + ∫ p, coulomb e R p * (k * v p) ^ 2 = _
    rw [this, kinetic, kinetic, g1, g2, hk2]; ring
  have hb : energy trialT (trialV e) R ≤ h2Energy e R ψ := by
    obtain ⟨φ, hφ⟩ := move_surjective hR ψ
    rw [← hφ, h2Energy_move e hR φ]
    exact ciInf_le (trial_bddBelow he R hR) φ
  rw [hE, inv_mul_eq_div, le_div_iff₀ hpos] at hb
  exact hb

/-- **From smooth functions to `H¹`**: the infimum over `Trial` is a lower bound for the energy of every unit function in `H¹`. -/
theorem energy_le_H1 {e : E3} (he : ‖e‖ = 1) {R : ℝ} (hR : 0 < R) (u : UnitH1) : energy trialT (trialV e) R ≤ u.1.energy e R := by
  obtain ⟨u, hu1⟩ := u
  obtain ⟨v, vc, vs, l1, l2⟩ := exists_seq u.memLp u.memLp_deriv u.isWeakDeriv
  have v2 : ∀ n, MemLp (v n) 2 := fun n => (vc n).continuous.memLp_of_hasCompactSupport (vs n)
  have v2' : ∀ n, MemLp (fderiv ℝ (v n)) 2 := fun n =>
    ((vc n).continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport ((vs n).fderiv ℝ)
  have tN := tendsto_sq_norm v2 u.memLp l1
  simp only [Real.norm_eq_abs, sq_abs] at tN
  have t1 := tendsto_comp u.memLp_deriv v2' l2 (ContinuousLinearMap.norm_inl_le_one ℝ E3 E3)
  have t2 := tendsto_comp u.memLp_deriv v2' l2 (ContinuousLinearMap.norm_inr_le_one ℝ E3 E3)
  simp only [H1.norm_deriv_inl] at t1
  simp only [H1.norm_deriv_inr] at t2
  have tK : Tendsto (fun n => kinetic (v n)) atTop (𝓝 (1 / 2 * ((∫ p, ‖u.g₁ p‖ ^ 2) + ∫ p, ‖u.g₂ p‖ ^ 2))) := by
    simp only [kinetic, gradSq₁, gradSq₂, fderiv_section (vc _), fderiv_section₂ (vc _)]
    exact (t1.add t2).const_mul _
  have tC {d : E3 × E3 → ℝ} (hd : CoulombLike d) := hd.tendsto u.memLp u.memLp_deriv u.isWeakDeriv vc vs l1 l2
  have tV : Tendsto (fun n => ∫ p, coulomb e R p * v n p ^ 2) atTop (𝓝 (∫ p, coulomb e R p * u.ψ p ^ 2)) := by
    rw [(u.integral_coulomb e R).2]
    simp only [(integral_coulomb (vc _) (vs _) e R).2]
    exact (((((tC (coulombLike₁ (c := fun _ => _) measurable_const)).neg.sub
      (tC (coulombLike₁ (c := fun _ => _) measurable_const))).sub (tC (coulombLike₂ _))).sub (tC (coulombLike₂ _))).add
      (tC (coulombLike₁ (c := fun y => y) measurable_id))).add (tN.const_mul _)
  have hpos : ∀ᶠ n in atTop, 0 < ∫ p, v n p ^ 2 := tN.eventually_const_lt (by rw [hu1]; exact one_pos)
  have := le_of_tendsto_of_tendsto (tN.const_mul (energy trialT (trialV e) R)) (tK.add tV)
    (hpos.mono fun n hn => energy_mul_le he hR (vc n) (vs n) hn)
  rwa [hu1, mul_one] at this

/-- A function in `Trial` is in `H¹`, with its ordinary gradients. -/
noncomputable def Trial.toH1 (ψ : Trial) : UnitH1 :=
  have hv := ψ.2.1
  have hD : MemLp (fderiv ℝ ψ.1) 2 := (hv.continuous_fderiv one_ne_zero).memLp_of_hasCompactSupport (ψ.2.2.1.fderiv ℝ)
  have i (L : E3 →L[ℝ] ℝ) (v : E3) : inner ℝ ((InnerProductSpace.toDual ℝ E3).symm L) v = L v := InnerProductSpace.toDual_symm_apply
  ⟨{ ψ := ψ.1
     g₁ := fun p => gradient (fun x => ψ.1 (x, p.2)) p.1
     g₂ := fun p => gradient (fun y => ψ.1 (p.1, y)) p.2
     memLp := hv.continuous.memLp_of_hasCompactSupport ψ.2.2.1
     memLp₁ := by
      simp only [gradient, fderiv_section hv]
      exact (memLp_comp hD (ContinuousLinearMap.norm_inl_le_one ℝ E3 E3)).mono
        ((InnerProductSpace.toDual ℝ E3).symm.continuous.comp_aestronglyMeasurable
          (memLp_comp hD (ContinuousLinearMap.norm_inl_le_one ℝ E3 E3)).1) (Eventually.of_forall fun p => by simp)
     memLp₂ := by
      simp only [gradient, fderiv_section₂ hv]
      exact (memLp_comp hD (ContinuousLinearMap.norm_inr_le_one ℝ E3 E3)).mono
        ((InnerProductSpace.toDual ℝ E3).symm.continuous.comp_aestronglyMeasurable
          (memLp_comp hD (ContinuousLinearMap.norm_inr_le_one ℝ E3 E3)).1) (Eventually.of_forall fun p => by simp)
     weak₁ := fun φ hφ hs v => by
      simp only [gradient, fderiv_section hv, i]
      simpa using isWeakDeriv_fderiv hv ψ.2.2.1 φ hφ hs (v, 0)
     weak₂ := fun φ hφ hs v => by
      simp only [gradient, fderiv_section₂ hv, i]
      simpa using isWeakDeriv_fderiv hv ψ.2.2.1 φ hφ hs (0, v) }, ψ.2.2.2⟩

theorem energy_toH1 (e : E3) (R : ℝ) (ψ : Trial) : ψ.toH1.1.energy e R = h2Energy e R ψ := by
  simp [H1.energy, Trial.toH1, h2Energy, kinetic, gradSq₁, gradSq₂, gradient]

/-- The set over which `E₀` is the infimum is not empty. -/
instance : Nonempty UnitH1 := ⟨(Classical.arbitrary Trial).toH1⟩

/-- The energies over which `E₀` is the infimum are bounded below. Without this, `⨅` would be `0` in Lean. -/
theorem H1_bddBelow {e : E3} (he : ‖e‖ = 1) {R : ℝ} (hR : 0 < R) : BddBelow (Set.range fun u : UnitH1 => u.1.energy e R) :=
  ⟨energy trialT (trialV e) R, by rintro _ ⟨u, rfl⟩; exact energy_le_H1 he hR u⟩

/-- **The infimum over `H¹` is the infimum over smooth functions.** -/
theorem E₀_eq_energy {e : E3} (he : ‖e‖ = 1) {R : ℝ} (hR : 0 < R) : E₀ e R = energy trialT (trialV e) R := by
  refine le_antisymm ?_ (le_ciInf (energy_le_H1 he hR))
  rw [energy_eq_iInf e hR]
  exact le_ciInf fun ψ => (ciInf_le (H1_bddBelow he hR) ψ.toH1).trans_eq (energy_toH1 e R ψ)

/-- **The lower bound for the ground-state energy** `E₀(R)` of H2, at every distance `R > 0`. The two hypotheses are those of
`lower_bound_of_trial`, unchanged: the bound for helium, and the bounds at the 19 distances between the ends. Each is a number from a
Python checker. Nothing in Lean shows that they hold. -/
theorem ground_state_lower_bound {e : E3} (he : ‖e‖ = 1) (hHe : HeliumBound (-2.903759580))
    (hpoints : ∀ x ∈ table.tail.dropLast, (x.2 : ℝ) ≤ energy trialT (trialV e) x.1) : ∀ R : ℝ, 0 < R → -1.174564753 ≤ E₀ e R :=
  fun R hR => (lower_bound_of_trial he hHe hpoints R hR).trans_eq (E₀_eq_energy he hR).symm

/-- The same with the 19 bounds stated for `E₀`, which is what the checkers bound. -/
theorem ground_state_lower_bound_of_points {e : E3} (he : ‖e‖ = 1) (hHe : HeliumBound (-2.903759580))
    (hpoints : ∀ x ∈ table.tail.dropLast, (x.2 : ℝ) ≤ E₀ e x.1) : ∀ R : ℝ, 0 < R → -1.174564753 ≤ E₀ e R := by
  have hpos : ∀ x ∈ table.tail.dropLast, 0 < x.1 := by decide +kernel
  exact ground_state_lower_bound he hHe fun x hx => (hpoints x hx).trans_eq (E₀_eq_energy he (by exact_mod_cast hpos x hx))

end H2Depth
