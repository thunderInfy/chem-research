import Mathlib.Analysis.Convex.Function
import Mathlib.Tactic

/-!
# P2 of `notes/h2-well-depth.md`: chords

The line `A + B R` goes through `(R₁, R₁² L₁)` and `(R₂, R₂² L₂)`. The definitions make sense in every ordered field:
over `ℚ` they are what the kernel computes, over `ℝ` they are what the theorems speak about.
-/

namespace H2Depth

section Defs
variable {K : Type*} [Field K] [LinearOrder K]

/-- Slope of the line. -/
def chordB (R₁ L₁ R₂ L₂ : K) : K := (R₂ ^ 2 * L₂ - R₁ ^ 2 * L₁) / (R₂ - R₁)

/-- Value of the line at 0. -/
def chordA (R₁ L₁ R₂ L₂ : K) : K := R₁ ^ 2 * L₁ - chordB R₁ L₁ R₂ L₂ * R₁

/-- The minimum over `[R₁, R₂]` of `A / R² + B / R`, by the rule in P2. -/
def chordMin (R₁ L₁ R₂ L₂ : K) : K :=
  let A := chordA R₁ L₁ R₂ L₂
  let B := chordB R₁ L₁ R₂ L₂
  if 0 < A ∧ 1 / R₂ < -B / (2 * A) ∧ -B / (2 * A) < 1 / R₁ then -B ^ 2 / (4 * A) else min L₁ L₂

end Defs

/-- The rule computed in `ℚ` is the rule in `ℝ`. -/
theorem chordMin_cast (R₁ L₁ R₂ L₂ : ℚ) :
    ((chordMin R₁ L₁ R₂ L₂ : ℚ) : ℝ) = chordMin (R₁ : ℝ) L₁ R₂ L₂ := by
  have hB : ((chordB R₁ L₁ R₂ L₂ : ℚ) : ℝ) = chordB (R₁ : ℝ) L₁ R₂ L₂ := by simp [chordB]
  have hA : ((chordA R₁ L₁ R₂ L₂ : ℚ) : ℝ) = chordA (R₁ : ℝ) L₁ R₂ L₂ := by simp [chordA, hB]
  simp only [chordMin, ← hA, ← hB]
  split_ifs with h h' h'
  · push_cast; ring
  · exact absurd (by exact_mod_cast h) h'
  · exact absurd (by exact_mod_cast h') h
  · push_cast; rfl

variable {R₁ L₁ R₂ L₂ : ℝ}

theorem chord_left (h1 : 0 < R₁) :
    chordA R₁ L₁ R₂ L₂ / R₁ ^ 2 + chordB R₁ L₁ R₂ L₂ / R₁ = L₁ := by
  rw [chordA]; field_simp; ring

theorem chord_right (h1 : 0 < R₁) (h12 : R₁ < R₂) :
    chordA R₁ L₁ R₂ L₂ / R₂ ^ 2 + chordB R₁ L₁ R₂ L₂ / R₂ = L₂ := by
  have h2 : R₂ ≠ 0 := (h1.trans h12).ne'
  have h3 : R₂ - R₁ ≠ 0 := (sub_pos.2 h12).ne'
  rw [chordA, chordB]; field_simp; ring

/-- P2, the bound: `E(R) ≥ A / R² + B / R` for every `R` in `[R₁, R₂]`. -/
theorem chord_le {E : ℝ → ℝ} (hE : ConcaveOn ℝ (Set.Ioi 0) fun R => R ^ 2 * E R)
    (h1 : 0 < R₁) (h12 : R₁ < R₂) (hL1 : L₁ ≤ E R₁) (hL2 : L₂ ≤ E R₂)
    {R : ℝ} (hR1 : R₁ ≤ R) (hR2 : R ≤ R₂) :
    chordA R₁ L₁ R₂ L₂ / R ^ 2 + chordB R₁ L₁ R₂ L₂ / R ≤ E R := by
  have hR : 0 < R := h1.trans_le hR1
  have hd : 0 < R₂ - R₁ := sub_pos.2 h12
  have ha : 0 ≤ (R₂ - R) / (R₂ - R₁) := div_nonneg (sub_nonneg.2 hR2) hd.le
  have hb : 0 ≤ (R - R₁) / (R₂ - R₁) := div_nonneg (sub_nonneg.2 hR1) hd.le
  have hab : (R₂ - R) / (R₂ - R₁) + (R - R₁) / (R₂ - R₁) = 1 := by field_simp; ring
  have hc := hE.2 (Set.mem_Ioi.2 h1) (Set.mem_Ioi.2 (h1.trans h12)) ha hb hab
  simp only [smul_eq_mul] at hc
  have hx : (R₂ - R) / (R₂ - R₁) * R₁ + (R - R₁) / (R₂ - R₁) * R₂ = R := by field_simp; ring
  rw [hx] at hc
  have e1 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hL1 (sq_nonneg R₁)) ha
  have e2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hL2 (sq_nonneg R₂)) hb
  have hline : (R₂ - R) / (R₂ - R₁) * (R₁ ^ 2 * L₁) + (R - R₁) / (R₂ - R₁) * (R₂ ^ 2 * L₂)
      = chordA R₁ L₁ R₂ L₂ + chordB R₁ L₁ R₂ L₂ * R := by
    rw [chordA, chordB]; field_simp; ring
  have hval : chordA R₁ L₁ R₂ L₂ / R ^ 2 + chordB R₁ L₁ R₂ L₂ / R
      = (chordA R₁ L₁ R₂ L₂ + chordB R₁ L₁ R₂ L₂ * R) / R ^ 2 := by field_simp
  rw [hval, div_le_iff₀ (by positivity), ← hline]
  linarith

/-- P2, the minimum: `chordMin` is attained on `[R₁, R₂]` and nothing there is smaller, in both cases of the rule. -/
theorem chordMin_isLeast (h1 : 0 < R₁) (h12 : R₁ < R₂) :
    IsLeast ((fun R => chordA R₁ L₁ R₂ L₂ / R ^ 2 + chordB R₁ L₁ R₂ L₂ / R) '' Set.Icc R₁ R₂)
      (chordMin R₁ L₁ R₂ L₂) := by
  have h2 : 0 < R₂ := h1.trans h12
  have hl := chord_left (L₁ := L₁) (R₂ := R₂) (L₂ := L₂) h1
  have hr := chord_right (L₁ := L₁) (L₂ := L₂) h1 h12
  simp only [chordMin]
  generalize chordA R₁ L₁ R₂ L₂ = A at *
  generalize chordB R₁ L₁ R₂ L₂ = B at *
  have key : ∀ R : ℝ, A / R ^ 2 + B / R = A * (1 / R) ^ 2 + B * (1 / R) := fun R => by ring
  simp only [key] at *
  have hx : ∀ R ∈ Set.Icc R₁ R₂, 1 / R₂ ≤ 1 / R ∧ 1 / R ≤ 1 / R₁ := fun R hR =>
    ⟨one_div_le_one_div_of_le (h1.trans_le hR.1) hR.2, one_div_le_one_div_of_le h1 hR.1⟩
  split_ifs with h
  · obtain ⟨hA, hv2, hv1⟩ := h
    have hx2 : 0 < 1 / R₂ := by positivity
    have hB : 0 < -B / (2 * A) := hx2.trans hv2
    constructor
    · refine ⟨1 / (-B / (2 * A)), ⟨?_, ?_⟩, ?_⟩
      · simpa using one_div_le_one_div_of_le hB hv1.le
      · simpa using one_div_le_one_div_of_le hx2 hv2.le
      · simp only [one_div_one_div]; field_simp; ring
    · rintro _ ⟨R, _, rfl⟩
      show -B ^ 2 / (4 * A) ≤ A * (1 / R) ^ 2 + B * (1 / R)
      generalize 1 / R = y
      have h4 : A * y ^ 2 + B * y - -B ^ 2 / (4 * A) = (2 * A * y + B) ^ 2 / (4 * A) := by field_simp; ring
      have h5 : 0 ≤ (2 * A * y + B) ^ 2 / (4 * A) := by positivity
      linarith
  · constructor
    · rcases min_choice L₁ L₂ with hm | hm <;> rw [hm]
      · exact ⟨R₁, ⟨le_rfl, h12.le⟩, hl⟩
      · exact ⟨R₂, ⟨h12.le, le_rfl⟩, hr⟩
    · rintro _ ⟨R, hR, rfl⟩
      show min L₁ L₂ ≤ A * (1 / R) ^ 2 + B * (1 / R)
      obtain ⟨hy2, hy1⟩ := hx R hR
      generalize 1 / R = y at *
      generalize 1 / R₁ = x₁ at *
      generalize 1 / R₂ = x₂ at *
      by_cases hA : 0 < A
      · by_cases hv : x₂ < -B / (2 * A)
        · -- the vertex is at or to the right of `x₁`: the parabola decreases
          have hv' : x₁ ≤ -B / (2 * A) := not_lt.1 fun h' => h ⟨hA, hv, h'⟩
          rw [le_div_iff₀ (by positivity)] at hv'
          refine (min_le_left _ _).trans ?_
          rw [← hl]
          nlinarith [mul_nonneg (sub_nonneg.2 hy1) hA.le,
            mul_nonneg (sub_nonneg.2 hy1) (show 0 ≤ -B - A * (x₁ + y) by nlinarith)]
        · have hv' := not_lt.1 hv
          rw [div_le_iff₀ (by positivity)] at hv'
          refine (min_le_right _ _).trans ?_
          rw [← hr]
          nlinarith [mul_nonneg (sub_nonneg.2 hy2) (show 0 ≤ B + A * (x₂ + y) by nlinarith)]
      · -- `A ≤ 0`: concave in `1/R`, so the minimum is at an end
        have hA' : A ≤ 0 := not_lt.1 hA
        by_cases hs : 0 ≤ B + A * (x₂ + y)
        · refine (min_le_right _ _).trans ?_
          rw [← hr]
          nlinarith [mul_nonneg (sub_nonneg.2 hy2) hs]
        · refine (min_le_left _ _).trans ?_
          rw [← hl]
          have hs' : 0 ≤ -(B + A * (x₁ + y)) := by nlinarith
          nlinarith [mul_nonneg (sub_nonneg.2 hy1) hs']

/-- P2 as it is used: `chordMin` bounds `E` on `[R₁, R₂]`. -/
theorem chordMin_le {E : ℝ → ℝ} (hE : ConcaveOn ℝ (Set.Ioi 0) fun R => R ^ 2 * E R)
    (h1 : 0 < R₁) (h12 : R₁ < R₂) (hL1 : L₁ ≤ E R₁) (hL2 : L₂ ≤ E R₂)
    {R : ℝ} (hR1 : R₁ ≤ R) (hR2 : R ≤ R₂) : chordMin R₁ L₁ R₂ L₂ ≤ E R :=
  ((chordMin_isLeast h1 h12).2 ⟨R, ⟨hR1, hR2⟩, rfl⟩).trans (chord_le hE h1 h12 hL1 hL2 hR1 hR2)

end H2Depth
