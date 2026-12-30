import H2Depth.Table
import H2Depth.TwoElectrons
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.MeasureTheory.Measure.OpenPos

/-!
# P7 for the `energy` of P1

`energy t v R` in `Concave.lean` takes any family of pairs `(t, v)`. Here the family is that of H2: `t` the kinetic energy and `v`
all the Coulomb terms at distance 1, over the unit functions in `C¹` with compact support on `ℝ³ × ℝ³`. For it, two hypotheses
of `lower_bound_of_energy` are theorems: `hb` (finite energies) and `hP7`. The points of the table and P3 stay hypotheses.
-/

open MeasureTheory

namespace H2Depth

/-- Unit functions, real, in `C¹` with compact support. No symmetry is asked for, so the bounds hold for either spin. -/
def Trial : Type := {ψ : E3 × E3 → ℝ // ContDiff ℝ 1 ψ ∧ HasCompactSupport ψ ∧ ∫ p, ψ p ^ 2 = 1}

/-- There are such functions, so no statement about all of them is empty. -/
instance : Nonempty Trial := by
  let f : ContDiffBump (0 : E3 × E3) := ⟨1, 2, one_pos, one_lt_two⟩
  have hf : ContDiff ℝ 1 f := f.contDiff
  have hpos : 0 < ∫ p, f p ^ 2 := by
    refine (hf.continuous.pow 2).integral_pos_of_hasCompactSupport_nonneg_nonzero (x := 0)
      (f.hasCompactSupport.comp_left (g := fun t : ℝ => t ^ 2) (by simp)) (fun p => sq_nonneg _) ?_
    have : f 0 = 1 := f.one_of_mem_closedBall (by simp [f])
    simp [this]
  refine ⟨⟨fun p => (√(∫ p, f p ^ 2))⁻¹ * f p, contDiff_const.mul hf, f.hasCompactSupport.mul_left, ?_⟩⟩
  simp only [mul_pow]
  rw [integral_const_mul, inv_pow, Real.sq_sqrt hpos.le, inv_mul_cancel₀ hpos.ne']

/-- `⟨ψ, Tψ⟩`. -/
noncomputable def trialT (ψ : Trial) : ℝ := kinetic ψ.1

/-- `⟨ψ, Vψ⟩` with the nuclei at distance 1, at `∓ e/2`. -/
noncomputable def trialV (e : E3) (ψ : Trial) : ℝ := ∫ p, coulomb e 1 p * ψ.1 p ^ 2

variable {e : E3} (he : ‖e‖ = 1)
include he

theorem trial_term (ψ : Trial) {R : ℝ} (hR : 0 < R) :
    -1 - 5 / R - 9 * Real.pi ^ 2 / (4 * R ^ 2) ≤ trialT ψ / R ^ 2 + trialV e ψ / R := by
  have h := two_electrons ψ.2.1 ψ.2.2.1 he hR.le (show (0 : ℝ) < 1 / 6 by norm_num) (show (1 / 6 : ℝ) < 1 / 2 by norm_num)
  rw [ψ.2.2.2, mul_one] at h
  have e1 : -1 - 5 / R - 9 * Real.pi ^ 2 / (4 * R ^ 2) =
      -(R ^ 2 + 2 * (R / (1 / 2 - 1 / 6)) + Real.pi ^ 2 / (16 * (1 / 6) ^ 2) - R / 1) / R ^ 2 := by
    field_simp; ring
  have e2 : trialT ψ / R ^ 2 + trialV e ψ / R = (trialT ψ + R * trialV e ψ) / R ^ 2 := by field_simp
  rw [e1, e2]
  exact div_le_div_of_nonneg_right h (by positivity)

/-- `hb` of `lower_bound_of_energy`: the energies at each `R` are bounded below. -/
theorem trial_bddBelow (R : ℝ) (hR : 0 < R) : BddBelow (Set.range fun ψ => trialT ψ / R ^ 2 + trialV e ψ / R) := by
  refine ⟨-1 - 5 / R - 9 * Real.pi ^ 2 / (4 * R ^ 2), ?_⟩
  rintro _ ⟨ψ, rfl⟩
  exact trial_term he ψ hR

/-- `hP7` of `lower_bound_of_energy`. -/
theorem trial_large_distance (R : ℝ) (hR : 0 < R) :
    -1 - 5 / R - 9 * Real.pi ^ 2 / (4 * R ^ 2) ≤ energy trialT (trialV e) R := le_ciInf fun ψ => trial_term he ψ hR

/-- From `R = 33` on, the energy is above the constant `-1.174564753` of `Table.lean`. -/
theorem trial_from_33 {R : ℝ} (hR : 33 ≤ R) :
    -1.171906897 ≤ energy trialT (trialV e) R ∧ (-1.174564753 : ℝ) < -1.171906897 := by
  refine ⟨?_, by norm_num⟩
  have h0 : Real.pi ^ 2 ≤ 3.14159265358979323847 ^ 2 := pow_le_pow_left₀ Real.pi_pos.le Real.pi_lt_d20.le 2
  have h1 : 5 / R ≤ 5 / 33 := div_le_div_of_nonneg_left (by norm_num) (by norm_num) hR
  have h2 : 9 * Real.pi ^ 2 / (4 * R ^ 2) ≤ 9 * 3.14159265358979323847 ^ 2 / (4 * 33 ^ 2) :=
    div_le_div₀ (by positivity) (by linarith) (by norm_num) (by nlinarith)
  have h3 := trial_large_distance he R (by linarith)
  norm_num at h1 h2 h3 ⊢
  linarith

/-- `lower_bound_of_energy` for this family: concavity, finiteness and P7 are proved. What is left as a hypothesis is the 19 points
between the ends, which come from the Python checkers, and P3 with the bound for helium. Nothing in Lean shows that those two hold. -/
theorem lower_bound_of_trial
    (hpoints : ∀ x ∈ table.tail.dropLast, (x.2 : ℝ) ≤ energy trialT (trialV e) x.1)
    (hP3 : ∀ R : ℝ, 0 < R → -2.903759580 + 1 / R ≤ energy trialT (trialV e) R) :
    ∀ R : ℝ, 0 < R → -1.174564753 ≤ energy trialT (trialV e) R :=
  lower_bound_of_energy trialT (trialV e) (trial_bddBelow he) hpoints hP3 (trial_large_distance he)

omit he in
/-- The other hypotheses, on `e`, `lam`, `w` and `D`, can be met. -/
theorem trial_example : ∃ e : E3, ‖e‖ = 1 ∧ (0 : ℝ) ≤ 1 ∧ (0 : ℝ) < 33 / 6 ∧ (33 / 6 : ℝ) < 33 / 2 :=
  ⟨EuclideanSpace.single 0 1, by simp, by norm_num, by norm_num, by norm_num⟩

end H2Depth
