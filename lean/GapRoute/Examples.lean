import GapRoute.Lehmann
import GapRoute.PlaneWave

/-!
# The hypotheses can hold together

Two small instances, with no crystal behind them: one of all hypotheses of `form_ge_on_cell`, one of those of `lehmann_sum`.
-/

namespace GapRoute

open Matrix Finset

/-- `v_G = 1/16` at `G = ±1`, else 0. -/
noncomputable def exV (G : ℤ) : ℝ := if G = 1 ∨ G = -1 then 1 / 16 else 0

/-- A lower bound of `|G+k|²` for `|k| ≤ 1/4`, off `G = 0`. -/
noncomputable def exX (G : ℤ) : ℝ := if G = 1 ∨ G = -1 then 1 / 2 else 3

theorem exV_hasSum : HasSum exV (1 / 8) := by
  have h : HasSum exV (∑ G ∈ ({1, -1} : Finset ℤ), exV G) := hasSum_sum_of_ne_finset_zero fun G hG => by
    simp only [mem_insert, mem_singleton] at hG
    simp [exV, hG]
  have h2 : ∑ G ∈ ({1, -1} : Finset ℤ), exV G = 1 / 8 := by
    rw [sum_pair (by decide)]
    norm_num [exV]
  rwa [h2] at h

theorem exV_nonneg (G : ℤ) : 0 ≤ exV G := by
  unfold exV
  split_ifs <;> norm_num

/-- `E` is not zero: it is `1/256` at `(1, 1)` and `(-1, -1)`. -/
theorem ex_coupling {G G' : ℤ} (hG : G ∈ ({0} ∪ {1, -1} : Finset ℤ)) (hG' : G' ∈ ({0} ∪ {1, -1} : Finset ℤ)) :
    coupling exV ({0} ∪ {1, -1}) G G' = if G = G' ∧ G ≠ 0 then 1 / 256 else 0 := by
  have h : ∑' H, exV (G - H) * exV (H - G') = ∑ H ∈ ({0} ∪ {1, -1}) ∪ ({2, -2} : Finset ℤ), exV (G - H) * exV (H - G') := by
    refine tsum_eq_sum fun H hH => ?_
    simp only [mem_insert, mem_singleton, mem_union, not_or] at hH hG
    have : ¬(G - H = 1 ∨ G - H = -1) := by omega
    simp [exV, this]
  rw [coupling, h, sum_union (by decide), add_sub_cancel_left, sum_pair (by decide)]
  simp only [mem_insert, mem_singleton, mem_union] at hG hG'
  rcases hG with rfl | rfl | rfl <;> rcases hG' with rfl | rfl | rfl <;> norm_num [exV]

/-- One wave in `J`, two in `I`, all other integers in `Q`, a potential that is not zero, one functional, and a cell with the
vertices `±1/4`. All hypotheses of `form_ge_on_cell` hold, for every `k` of the cell and some `f ≠ 0`. -/
theorem elimination_example : ∃ (v x : ℤ → ℝ) (β b XQ c a L : ℝ) (J I : Finset ℤ) (T : Matrix J (Fin 1) ℝ) (X : Matrix I J ℝ)
    (p : Fin 2 → ℝ) (f : ℤ → ℂ), v ≠ 0 ∧ 0 < β ∧ p 0 ≠ p 1 ∧ f ≠ 0 ∧ Admissible v x β b XQ c a J I ∧
      (∀ G, G ∉ J → ∀ i, x G ≤ ‖(G : ℝ)‖ ^ 2 + 2 * inner ℝ (G : ℝ) (p i)) ∧
      (∀ i, (Wmat (fun G : ℤ => (G : ℝ)) v x β c a J I T X (p i) - L • (1 : Matrix J J ℝ)).PosSemidef) ∧
      (∀ t : Fin 2 → ℝ, (∀ i, 0 ≤ t i) → ∑ i, t i = 1 → variance t p ≤ L) ∧
      (∀ k, InDomain (fun G : ℤ => (G : ℝ)) k f) ∧ ∀ n, ∑ j : J, (T j n : ℂ) * f j = 0 := by
  have hA : ∀ i i' : ({1, -1} : Finset ℤ), Amat exV exX (1 / 4) (21 / 8) {0} {1, -1} i i'
      = if i = i' then 1 / 4 - 1 / 672 else 0 := by
    intro i i'
    simp only [Amat, sub_apply, add_apply, smul_apply, of_apply, diagonal_apply,
      ex_coupling (mem_union_right _ i.2) (mem_union_right _ i'.2)]
    obtain ⟨i, hi⟩ := i
    obtain ⟨i', hi'⟩ := i'
    simp only [mem_insert, mem_singleton] at hi hi'
    rcases hi with rfl | rfl <;> rcases hi' with rfl | rfl <;> norm_num [exV, exX]
  have hB : ∀ (i : ({1, -1} : Finset ℤ)) (j : ({0} : Finset ℤ)), Bmat exV (21 / 8) {0} {1, -1} i j = 1 / 16 := by
    intro i j
    simp only [Bmat, sub_apply, smul_apply, of_apply, ex_coupling (mem_union_right _ i.2) (mem_union_left _ j.2)]
    obtain ⟨i, hi⟩ := i
    obtain ⟨j, hj⟩ := j
    simp only [mem_insert, mem_singleton] at hi hj
    subst hj
    rcases hi with rfl | rfl <;> norm_num [exV]
  refine ⟨exV, exX, 1 / 4, 1 / 8, 3, 21 / 8, 1 / 8, 1 / 16, {0}, {1, -1}, fun _ _ => 1, 0, ![1 / 4, -1 / 4], Pi.single 1 1,
    fun h => ?_, by norm_num, by norm_num, fun h => ?_, ⟨by decide, fun G => ?_, exV_hasSum.summable, ?_, fun G hG => ?_,
      by norm_num, by norm_num, by norm_num, ?_⟩, fun G hG i => ?_, fun i => ?_, fun t ht0 ht => ?_, fun k => ⟨?_, ?_⟩, fun n => ?_⟩
  · have := congrFun h 1
    norm_num [exV] at this
  · have := congrFun h 1
    simp at this
  · have : (-G = 1 ∨ -G = -1) ↔ (G = 1 ∨ G = -1) := by omega
    simp only [exV, this]
  · simp only [abs_of_nonneg (exV_nonneg _)]
    exact exV_hasSum.tsum_eq.le
  · simp only [mem_insert, mem_singleton, mem_union, not_or] at hG
    simp [exX, hG]
  · have : Amat exV exX (1 / 4) (21 / 8) {0} {1, -1} - (1 / 8 : ℝ) • (1 : Matrix ({1, -1} : Finset ℤ) ({1, -1} : Finset ℤ) ℝ)
        = (1 / 8 - 1 / 672 : ℝ) • 1 := by
      ext i i'
      rw [sub_apply, hA, smul_apply, smul_apply, one_apply]
      split_ifs <;> norm_num
    rw [this]
    exact PosSemidef.one.smul (by norm_num)
  · have hG0 : G ≠ 0 := by simpa using hG
    have hin : inner ℝ (G : ℝ) ((![1 / 4, -1 / 4] : Fin 2 → ℝ) i) = (![1 / 4, -1 / 4] : Fin 2 → ℝ) i * G := rfl
    rw [hin, Real.norm_eq_abs, sq_abs]
    by_cases h1 : G = 1 ∨ G = -1
    · rcases h1 with rfl | rfl <;> fin_cases i <;> norm_num [exX]
    · have hx : exX G = 3 := by simp [exX, h1]
      rw [hx]
      have h2 : 2 ≤ G ∨ G ≤ -2 := by omega
      rcases h2 with h2 | h2
      · have h3 : (2 : ℝ) ≤ G := by exact_mod_cast h2
        fin_cases i <;> simp <;> nlinarith
      · have h3 : (G : ℝ) ≤ -2 := by exact_mod_cast h2
        fin_cases i <;> simp <;> nlinarith
  · have h0 : (0 : ℤ) ∈ ({0} ∪ {1, -1} : Finset ℤ) := by decide
    have hW : Wmat (fun G : ℤ => (G : ℝ)) exV exX (1 / 4) (21 / 8) (1 / 8) {0} {1, -1} (fun _ _ => 1 : Matrix _ (Fin 1) ℝ) 0
        ((![1 / 4, -1 / 4] : Fin 2 → ℝ) i) - (1 / 16 : ℝ) • (1 : Matrix ({0} : Finset ℤ) ({0} : Finset ℤ) ℝ)
        = (3 / 16 : ℝ) • 1 := by
      have hfrob : frobSq (Bmat exV (21 / 8) {0} {1, -1}) = 1 / 128 := by
        have h2 : #({1, -1} : Finset ℤ) = 2 := by decide
        simp only [frobSq, hB, sum_const, card_univ, Fintype.card_coe, card_singleton, h2]
        norm_num
      ext ⟨j, hj⟩ ⟨j', hj'⟩
      obtain rfl : j = 0 := by simpa using hj
      obtain rfl : j' = 0 := by simpa using hj'
      simp only [Wmat, Matrix.mul_zero, Matrix.transpose_zero, Matrix.zero_mul, sub_zero, add_zero, hfrob, sub_apply, add_apply,
        smul_apply, of_apply, diagonal_apply, one_apply, ex_coupling h0 h0, mul_apply, transpose_apply]
      fin_cases i <;> norm_num [exV]
    rw [hW]
    exact PosSemidef.one.smul (by norm_num)
  · have h := variance_le_of_ball ht0 ht (p := (![1 / 4, -1 / 4] : Fin 2 → ℝ)) (c := 0) (R := 1 / 4) fun i => by
      fin_cases i <;> norm_num
    norm_num at h ⊢
    exact h
  · exact summable_of_ne_finset_zero (s := {1}) fun G hG => by simp [mem_singleton.not.1 hG]
  · exact summable_of_ne_finset_zero (s := {1}) fun G hG => by simp [mem_singleton.not.1 hG]
  · refine sum_eq_zero fun j _ => ?_
    have : (j : ℤ) ≠ 1 := by
      have := mem_singleton.1 j.2
      omega
    simp [this]

/-- The plane. -/
local notation "E2" => EuclideanSpace ℝ (Fin 2)

/-- `H = diag(0, 2)` in the plane, `β = 1`, and the trial vector `(4/5, 3/5)`. Its residual is not zero. -/
theorem lehmann_example : ∃ (H : E2 →ₗ.[ℝ] E2) (β : ℝ) (u y : Fin 1 → H.domain) (lam : Fin 1 → ℝ),
    (∀ x y : H.domain, inner ℝ (H x) (y : E2) = inner ℝ (x : E2) (H y)) ∧ Orthonormal ℝ (fun i => (u i : E2)) ∧
      (∀ i, H (u i) = lam i • (u i : E2)) ∧ (∀ i, lam i < β) ∧
      (∀ z : H.domain, (∀ i, inner ℝ (u i : E2) (z : E2) = 0) → β * ‖(z : E2)‖ ^ 2 ≤ inner ℝ (z : E2) (H z)) ∧
      Orthonormal ℝ (fun i => (y i : E2)) ∧ (β • (1 : Matrix (Fin 1) (Fin 1) ℝ) - ritz H y).PosDef ∧ residual H y ≠ 0 := by
  let L : E2 →ₗ[ℝ] E2 := Matrix.toEuclideanLin !![0, 0; 0, 2]
  have hL : ∀ x, L x = !₂[0, 2 * x 1] := fun x => by
    ext i
    fin_cases i <;> simp [L, Matrix.toLpLin_apply, dotProduct, Fin.sum_univ_two]
  let H : E2 →ₗ.[ℝ] E2 := L.toPMap ⊤
  have hH : ∀ x : H.domain, H x = !₂[0, 2 * (x : E2) 1] := fun x => hL x
  have hinner : ∀ x y : E2, inner ℝ x y = x 0 * y 0 + x 1 * y 1 := fun x y => by
    rw [PiLp.inner_apply, Fin.sum_univ_two]
    change y 0 * x 0 + y 1 * x 1 = _
    ring
  have hone : ∀ w : E2, w 0 * w 0 + w 1 * w 1 = 1 → Orthonormal ℝ fun _ : Fin 1 => w := fun w hw => by
    refine orthonormal_iff_ite.2 fun i j => ?_
    rw [hinner, hw, if_pos (Subsingleton.elim i j)]
  refine ⟨H, 1, fun _ => ⟨!₂[1, 0], trivial⟩, fun _ => ⟨!₂[4 / 5, 3 / 5], trivial⟩, fun _ => 0, fun x y => ?_, hone _ (by simp),
    fun i => ?_, fun i => one_pos, fun z hz => ?_, hone _ (by norm_num), ?_, fun h => ?_⟩
  · rw [hH, hH, hinner, hinner]
    simp
    ring
  · rw [hH]
    ext j
    fin_cases j <;> simp
  · have h0 := hz 0
    rw [hinner] at h0
    simp at h0
    rw [hH, hinner, ← real_inner_self_eq_norm_sq, hinner, h0]
    simp
    nlinarith [mul_self_nonneg ((z : E2) 1)]
  · have : (1 : ℝ) • (1 : Matrix (Fin 1) (Fin 1) ℝ) - ritz H (fun _ => ⟨!₂[4 / 5, 3 / 5], trivial⟩) = (7 / 25 : ℝ) • 1 := by
      ext i j
      obtain rfl : i = 0 := Subsingleton.elim _ _
      obtain rfl : j = 0 := Subsingleton.elim _ _
      simp only [ritz, sub_apply, smul_apply, of_apply, hH, hinner, one_apply]
      norm_num
    rw [this]
    exact PosDef.one.smul (by norm_num)
  · have := congrFun (congrFun h 0) 0
    simp only [residual, of_apply, hH, hinner, Fin.sum_univ_one] at this
    norm_num at this

end GapRoute
