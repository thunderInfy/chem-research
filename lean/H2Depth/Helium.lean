import H2Depth.Scaling

/-!
# P3 of `notes/h2-well-depth.md`: small distances, from a bound for the helium atom

The potential of H2 is the mean of two helium potentials, one centred at each nucleus, plus `1/D`. So a lower bound `E` for helium
gives `E + 1/R` for H2 at every distance `R`. `HeliumBound E` is the only thing taken from outside, and it is about helium alone.
-/

open MeasureTheory

namespace H2Depth

/-- The Coulomb terms of the helium atom: a nucleus of charge 2 at `0` and two electrons. -/
noncomputable def heliumCoulomb (p : E3 × E3) : ℝ := -(2 / ‖p.1‖) - 2 / ‖p.2‖ + 1 / ‖p.1 - p.2‖

/-- `E` is a lower bound for the energy of helium, over the unit functions in `Trial`. -/
def HeliumBound (E : ℝ) : Prop := ∀ ψ : Trial, E ≤ kinetic ψ.1 + ∫ p, heliumCoulomb p * ψ.1 p ^ 2

/-- The same atom with its nucleus at `c`. -/
noncomputable def heliumAt (c : E3) (p : E3 × E3) : ℝ := -(2 / ‖p.1 - c‖) - 2 / ‖p.2 - c‖ + 1 / ‖p.1 - p.2‖

theorem integrable_heliumAt (c : E3) (ψ : Trial) : Integrable fun p => heliumAt c p * ψ.1 p ^ 2 := by
  have i1 := (integrable_coulomb₁ ψ.2.1 ψ.2.2.1 (c := fun _ => c) measurable_const).const_mul 2
  have i2 := (integrable_coulomb₂ ψ.2.1 ψ.2.2.1 c).const_mul 2
  have i3 := integrable_coulomb₁ ψ.2.1 ψ.2.2.1 (c := fun y => y) measurable_id
  refine ((i1.neg.sub i2).add i3).congr (Filter.Eventually.of_forall fun p => ?_)
  simp only [Pi.add_apply, Pi.sub_apply, Pi.neg_apply, heliumAt]
  ring

/-- The potential of H2 as a mean of two helium atoms. -/
theorem coulomb_eq_mean (e : E3) (D : ℝ) (p : E3 × E3) :
    coulomb e D p = 1 / 2 * heliumAt ((-(D / 2)) • e) p + 1 / 2 * heliumAt ((D / 2) • e) p + 1 / D := by
  simp only [coulomb, heliumAt]; ring

/-- Translation by `c` and dilation: helium with the nucleus at `c`, at the scale `R`. -/
theorem HeliumBound.scaled {E : ℝ} (h : HeliumBound E) (c : E3) {R : ℝ} (hR : 0 < R) (ψ : Trial) :
    E ≤ trialT ψ / R ^ 2 + (∫ p, heliumAt c p * ψ.1 p ^ 2) / R := by
  have hs := inv_pos.2 hR
  have hV : ∀ p, heliumCoulomb p = R⁻¹ * heliumAt c (R⁻¹ • p.1 + c, R⁻¹ • p.2 + c) := fun p => by
    have h1 := one_div_norm_move hs p.1 0 c c (by simp)
    have h2 := one_div_norm_move hs p.2 0 c c (by simp)
    have h12 := one_div_norm_move hs p.1 p.2 _ c rfl
    rw [sub_zero] at h1 h2
    simp only [heliumCoulomb, heliumAt]
    rw [h12]
    linear_combination (-2) * h1 - 2 * h2
  have := h (ψ.move R⁻¹ hs c)
  rw [Trial.move, kinetic_moved ψ.2.1 hs, integral_potential_moved hs c hV] at this
  refine this.trans (le_of_eq ?_)
  rw [trialT]; field_simp

/-- **P3**, with any lower bound `E` for helium: `E + 1/R` is a lower bound for H2 at every distance `R > 0`. -/
theorem small_distance {E : ℝ} (h : HeliumBound E) (e : E3) (R : ℝ) (hR : 0 < R) :
    E + 1 / R ≤ energy trialT (trialV e) R := by
  refine le_ciInf fun ψ => ?_
  have iA := (integrable_heliumAt ((-(1 / 2 : ℝ)) • e) ψ).const_mul (1 / 2)
  have iB := (integrable_heliumAt ((1 / 2 : ℝ) • e) ψ).const_mul (1 / 2)
  have hV : trialV e ψ = 1 / 2 * (∫ p, heliumAt ((-(1 / 2 : ℝ)) • e) p * ψ.1 p ^ 2)
      + 1 / 2 * (∫ p, heliumAt ((1 / 2 : ℝ) • e) p * ψ.1 p ^ 2) + 1 := by
    have iAB : Integrable fun p => 1 / 2 * (heliumAt ((-(1 / 2 : ℝ)) • e) p * ψ.1 p ^ 2)
        + 1 / 2 * (heliumAt ((1 / 2 : ℝ) • e) p * ψ.1 p ^ 2) := iA.add iB
    refine Eq.trans ?_ (congrArg (_ + ·) ψ.2.2.2)
    rw [← integral_const_mul, ← integral_const_mul, ← integral_add iA iB,
      ← integral_add iAB (integrable_sq₂ ψ.2.1 ψ.2.2.1), trialV]
    refine integral_congr_ae (Filter.Eventually.of_forall fun p => ?_)
    simp only [coulomb_eq_mean]; ring
  have hA := h.scaled ((-(1 / 2 : ℝ)) • e) hR ψ
  have hB := h.scaled ((1 / 2 : ℝ) • e) hR ψ
  have key : trialT ψ / R ^ 2 + trialV e ψ / R =
      1 / 2 * (trialT ψ / R ^ 2 + (∫ p, heliumAt ((-(1 / 2 : ℝ)) • e) p * ψ.1 p ^ 2) / R)
      + 1 / 2 * (trialT ψ / R ^ 2 + (∫ p, heliumAt ((1 / 2 : ℝ) • e) p * ψ.1 p ^ 2) / R) + 1 / R := by
    rw [hV]; ring
  rw [key]; linarith

/-- The lower bound for every distance. Concavity, finiteness, P3 and P7 are proved. Two hypotheses are left: the bound for helium,
and the bounds at the 19 distances between the ends. Each is a number from a Python checker. Nothing in Lean shows that they hold. -/
theorem lower_bound_of_trial {e : E3} (he : ‖e‖ = 1) (hHe : HeliumBound (-2.903759580))
    (hpoints : ∀ x ∈ table.tail.dropLast, (x.2 : ℝ) ≤ energy trialT (trialV e) x.1) :
    ∀ R : ℝ, 0 < R → -1.174564753 ≤ energy trialT (trialV e) R :=
  lower_bound_of_energy trialT (trialV e) (trial_bddBelow he) hpoints (small_distance hHe e) (trial_large_distance he)

/-- The same without `energy` and its scaling: every energy that occurs has the nuclei at the distance it speaks of. -/
theorem lower_bound_of_h2Energy {e : E3} (he : ‖e‖ = 1) (hHe : HeliumBound (-2.903759580))
    (hpoints : ∀ x ∈ table.tail.dropLast, ∀ ψ : Trial, (x.2 : ℝ) ≤ h2Energy e x.1 ψ) :
    ∀ R : ℝ, 0 < R → ∀ ψ : Trial, -1.174564753 ≤ h2Energy e R ψ := by
  have hpos : ∀ x ∈ table.tail.dropLast, 0 < x.1 := by decide +kernel
  intro R hR ψ
  have h := lower_bound_of_trial he hHe (fun x hx => by
    rw [energy_eq_iInf e (by exact_mod_cast hpos x hx)]
    exact le_ciInf (hpoints x hx)) R hR
  obtain ⟨φ, rfl⟩ := move_surjective hR ψ
  rw [h2Energy_move e hR φ]
  exact h.trans (ciInf_le (trial_bddBelow he R hR) φ)

/-! ### `HeliumBound` is not empty of content, and not contradictory -/

/-- Without the repulsion, from `hydrogen` with charge 2: helium is above `-4`. So `HeliumBound` holds for some number. -/
theorem heliumBound_neg_four : HeliumBound (-4) := by
  intro ψ
  have one : ∀ φ : E3 × E3 → ℝ, ContDiff ℝ 1 φ → HasCompactSupport φ →
      2 * ∫ p : E3 × E3, φ p ^ 2 / ‖p.1 - 0‖ ≤ 1 / 2 * gradSq₁ φ + 2 * ∫ p, φ p ^ 2 := fun φ hφ hc => by
    have iA := integrable_coulomb₁ hφ hc (c := fun _ => 0) measurable_const
    have iG := integrable_gradSq₁ hφ hc
    have iS := integrable_sq₂ hφ hc
    rw [gradSq₁, Measure.volume_eq_prod, integral_prod_symm _ iA, integral_prod_symm _ iG, integral_prod_symm _ iS,
      ← integral_const_mul, ← integral_const_mul, ← integral_const_mul,
      ← integral_add (iG.integral_prod_right.const_mul _) (iS.integral_prod_right.const_mul _)]
    refine integral_mono (iA.integral_prod_right.const_mul _)
      ((iG.integral_prod_right.const_mul _).add (iS.integral_prod_right.const_mul _)) fun y => ?_
    have := hydrogen (contDiff_section hφ y) (hasCompactSupport_section hc y) 0 zero_le_two
    norm_num at this ⊢
    exact this
  have sw : ∀ f : E3 × E3 → ℝ, ∫ p : E3 × E3, f p.swap = ∫ p, f p := fun f => by
    rw [Measure.volume_eq_prod]; exact integral_prod_swap f
  have h1 := one ψ.1 ψ.2.1 ψ.2.2.1
  have h2 := one _ (contDiff_swap ψ.2.1) (hasCompactSupport_swap ψ.2.2.1)
  have g : gradSq₁ (fun p : E3 × E3 => ψ.1 p.swap) = gradSq₂ ψ.1 := sw fun p => ‖fderiv ℝ (fun y => ψ.1 (p.1, y)) p.2‖ ^ 2
  have a : ∫ p : E3 × E3, ψ.1 p.swap ^ 2 / ‖p.1 - 0‖ = ∫ p : E3 × E3, ψ.1 p ^ 2 / ‖p.2 - 0‖ :=
    sw fun p => ψ.1 p ^ 2 / ‖p.2 - 0‖
  rw [g, a, sw fun p => ψ.1 p ^ 2, ψ.2.2.2] at h2
  rw [ψ.2.2.2] at h1
  have i1 := (integrable_coulomb₁ ψ.2.1 ψ.2.2.1 (c := fun _ => 0) measurable_const).const_mul 2
  have i2 := (integrable_coulomb₂ ψ.2.1 ψ.2.2.1 0).const_mul 2
  have h3 : -(2 * ∫ p : E3 × E3, ψ.1 p ^ 2 / ‖p.1 - 0‖) - 2 * ∫ p : E3 × E3, ψ.1 p ^ 2 / ‖p.2 - 0‖ ≤
      ∫ p, heliumCoulomb p * ψ.1 p ^ 2 := by
    have i1' : Integrable fun p : E3 × E3 => -(2 * (ψ.1 p ^ 2 / ‖p.1 - 0‖)) := i1.neg
    rw [← integral_const_mul, ← integral_const_mul, ← integral_neg, ← integral_sub i1' i2]
    refine integral_mono (i1.neg.sub i2)
      ((integrable_heliumAt 0 ψ).congr (Filter.Eventually.of_forall fun p => by simp [heliumAt, heliumCoulomb])) fun p => ?_
    have : 0 ≤ 1 / ‖p.1 - p.2‖ * ψ.1 p ^ 2 := by positivity
    simp only [heliumCoulomb, sub_zero]
    calc _ = -(2 / ‖p.1‖ * ψ.1 p ^ 2) - 2 / ‖p.2‖ * ψ.1 p ^ 2 := by ring
      _ ≤ _ := by linarith
  rw [kinetic]; linarith

end H2Depth
