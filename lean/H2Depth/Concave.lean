import Mathlib.Analysis.Convex.Function
import Mathlib.Data.Real.Archimedean
import Mathlib.Tactic

/-!
# P1 of `notes/h2-well-depth.md`: an infimum of affine functions is concave

`i` stands for a unit vector `φ`, `t i` for `⟨φ, Tφ⟩` and `v i` for `⟨φ, Vφ⟩`, the potential energy at distance 1.
That the energy at distance `R` is `energy t v R` is the unitary scaling of the note. For the functions in `Trial` it is proved in `Scaling.lean`.
-/

namespace H2Depth

variable {ι : Type*}

/-- P1, abstract form. -/
theorem concaveOn_iInf_affine [Nonempty ι] (t v : ι → ℝ)
    (hb : ∀ R : ℝ, 0 < R → BddBelow (Set.range fun i => t i + R * v i)) :
    ConcaveOn ℝ (Set.Ioi 0) (fun R : ℝ => ⨅ i, (t i + R * v i)) := by
  refine ⟨convex_Ioi 0, ?_⟩
  intro x hx y hy a b ha hb' hab
  simp only [smul_eq_mul]
  refine le_ciInf fun i => ?_
  have h1 := mul_le_mul_of_nonneg_left (ciInf_le (hb x hx) i) ha
  have h2 := mul_le_mul_of_nonneg_left (ciInf_le (hb y hy) i) hb'
  have h3 : t i + (a * x + b * y) * v i = a * (t i + x * v i) + b * (t i + y * v i) := by
    linear_combination (-(t i)) * hab
  rw [h3]
  exact add_le_add h1 h2

/-- The energy at distance `R` after scaling to distance 1: the infimum of `t / R² + v / R`. -/
noncomputable def energy (t v : ι → ℝ) (R : ℝ) : ℝ := ⨅ i, (t i / R ^ 2 + v i / R)

/-- `R² E(R)` is the infimum of the affine functions `t + R v`. -/
theorem sq_mul_energy (t v : ι → ℝ) {R : ℝ} (hR : 0 < R) :
    R ^ 2 * energy t v R = ⨅ i, (t i + R * v i) := by
  rw [energy, Real.mul_iInf_of_nonneg (by positivity)]
  congr 1
  funext i
  field_simp

/-- P1: `R² E(R)` is concave on `(0, ∞)`, if the energies at each `R > 0` are bounded below. -/
theorem concaveOn_sq_mul_energy [Nonempty ι] (t v : ι → ℝ)
    (hb : ∀ R : ℝ, 0 < R → BddBelow (Set.range fun i => t i / R ^ 2 + v i / R)) :
    ConcaveOn ℝ (Set.Ioi 0) (fun R : ℝ => R ^ 2 * energy t v R) := by
  refine (concaveOn_iInf_affine t v fun R hR => ?_).congr fun R hR => (sq_mul_energy t v hR).symm
  obtain ⟨m, hm⟩ := hb R hR
  refine ⟨R ^ 2 * m, ?_⟩
  rintro _ ⟨i, rfl⟩
  have h := mul_le_mul_of_nonneg_left (hm ⟨i, rfl⟩) (sq_nonneg R)
  have h' : R ^ 2 * (t i / R ^ 2 + v i / R) = t i + R * v i := by field_simp
  simpa [h'] using h

end H2Depth
