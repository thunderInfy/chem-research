import GapRoute.Examples
import GapRoute.Nonlocal

/-!
# Lemmas 6' and 7: an instance, and a counterexample without a common subspace

`nonlocal_example` satisfies all hypotheses of `form_ge_on_cell_nonlocal` and `exists_form_ge_nonlocal` with a nonlocal part that is not
zero and depends on `k`. There is no crystal behind it. `no_common_subspace` is the example after Lemma 7 in
`notes/gap-route-general.md`.
-/

namespace GapRoute

open Matrix Finset

/-! ## The instance -/

/-- The column of `V₊`: `1/4` at `0`, in `J`, and `k/4` at `2`, in `Q`. -/
noncomputable def exP (k : ℝ) (_ : Fin 1) (G : ℤ) : ℝ := if G = 0 then 1 / 4 else if G = 2 then k / 4 else 0

/-- The column of `V₋`: `1/4` at `1`, in `I`, and `k/4` at `-2`, in `Q`. -/
noncomputable def exM (k : ℝ) (_ : Fin 1) (G : ℤ) : ℝ := if G = 1 then 1 / 4 else if G = -2 then k / 4 else 0

/-- The vertices `±1/4` of the cell. -/
noncomputable def exQ : Fin 2 → ℝ := ![1 / 4, -1 / 4]

/-- A quadratic polynomial has the second derivative one expects. -/
theorem curvature_quadratic {A B C M : ℝ} (h : 2 * C ≤ M) (D : Set ℝ) : CurvatureLE (fun k : ℝ => A + B * k + C * k ^ 2) D M := by
  refine ⟨by fun_prop, fun k _ ξ hξ s _ _ => ⟨fun t => B * ξ + C * (2 * (k + t * ξ) * ξ), fun _ => 2 * C, fun t _ => ⟨?_, ?_, h⟩⟩⟩
  · have h1 : HasDerivAt (fun t : ℝ => k + t • ξ) ξ t := by
      simpa using ((hasDerivAt_id t).mul_const ξ).const_add k
    have h2 := ((h1.const_mul B).const_add A).add ((h1.pow 2).const_mul C)
    simpa using h2
  · have hξ2 : ξ * ξ = 1 := by
      rw [Real.norm_eq_abs] at hξ
      rw [← abs_mul_abs_self, hξ, one_mul]
    have h1 : HasDerivAt (fun t : ℝ => k + t * ξ) ξ t := by
      simpa using ((hasDerivAt_id t).mul_const ξ).const_add k
    have h2 := (((h1.const_mul 2).mul_const ξ).const_mul C).const_add (B * ξ)
    convert h2 using 1
    linear_combination (-2 * C) * hξ2

theorem ex_nonlocal (k : ℝ) (f : ℤ → ℂ) : nonlocal (exP k) (exM k) f
    = ‖(1 / 4 : ℂ) * f 0 + (k / 4 : ℂ) * f 2‖ ^ 2 - ‖(1 / 4 : ℂ) * f 1 + (k / 4 : ℂ) * f (-2)‖ ^ 2 := by
  have h1 : ∑' G, (exP k 0 G : ℂ) * f G = (1 / 4 : ℂ) * f 0 + (k / 4 : ℂ) * f 2 := by
    rw [tsum_eq_sum (s := {0, 2}) fun G hG => ?_, sum_pair (by decide)]
    · simp [exP]
    · simp only [mem_insert, mem_singleton, not_or] at hG
      simp [exP, hG]
  have h2 : ∑' G, (exM k 0 G : ℂ) * f G = (1 / 4 : ℂ) * f 1 + (k / 4 : ℂ) * f (-2) := by
    rw [tsum_eq_sum (s := {1, -2}) fun G hG => ?_, sum_pair (by decide)]
    · simp [exM]
    · simp only [mem_insert, mem_singleton, not_or] at hG
      simp [exM, hG]
  simp only [nonlocal, Fin.sum_univ_one, h1, h2]

/-- `C₂ = 1/8` bounds the second derivative for every `f` in `ℓ²`. -/
theorem ex_curvature {f : ℤ → ℂ} (hf : Summable fun G => ‖f G‖ ^ 2) (D : Set ℝ) :
    CurvatureLE (fun k => nonlocal (exP k) (exM k) f) D (1 / 8 * ∑' G, ‖f G‖ ^ 2) := by
  have hsq : ∀ (k : ℝ) (y z : ℂ), ‖(1 / 4 : ℂ) * y + (k / 4 : ℂ) * z‖ ^ 2
      = ‖y‖ ^ 2 / 16 + (y.re * z.re + y.im * z.im) / 8 * k + ‖z‖ ^ 2 / 16 * k ^ 2 := fun k y z => by
    have e : (1 / 4 : ℂ) * y + (k / 4 : ℂ) * z = ((1 / 4 : ℝ) : ℂ) * y + ((k / 4 : ℝ) : ℂ) * z := by push_cast; ring
    rw [e]
    simp only [Complex.sq_norm, Complex.normSq_apply, Complex.add_re, Complex.add_im, Complex.re_ofReal_mul, Complex.im_ofReal_mul]
    ring
  have h1 : (fun k => nonlocal (exP k) (exM k) f) = fun k : ℝ => (‖f 0‖ ^ 2 / 16 - ‖f 1‖ ^ 2 / 16)
      + (((f 0).re * (f 2).re + (f 0).im * (f 2).im) / 8 - ((f 1).re * (f (-2)).re + (f 1).im * (f (-2)).im) / 8) * k
      + (‖f 2‖ ^ 2 / 16 - ‖f (-2)‖ ^ 2 / 16) * k ^ 2 := by
    funext k
    rw [ex_nonlocal, hsq, hsq]
    ring
  rw [h1]
  have h2 : ‖f 2‖ ^ 2 ≤ ∑' G, ‖f G‖ ^ 2 := hf.le_tsum 2 fun _ _ => sq_nonneg _
  exact curvature_quadratic (by linarith [sq_nonneg ‖f (-2)‖]) D

/-- A column with one entry outside `P`. -/
theorem outerNormLE_single {q : Fin 1 → ℤ → ℝ} {P : Finset ℤ} {H : ℤ} {ρ : ℝ} (hq : ∀ G, G ∉ P → G ≠ H → q 0 G = 0)
    (hρ : q 0 H ^ 2 ≤ ρ) : OuterNormLE q P ρ := fun R hR w => by
  have hρ0 : 0 ≤ ρ := (sq_nonneg _).trans hρ
  have hN : 0 ≤ ∑ G ∈ R, w G ^ 2 := sum_nonneg fun _ _ => sq_nonneg _
  rw [Fin.sum_univ_one]
  by_cases hH : H ∈ R
  · rw [sum_eq_single_of_mem H hH fun G hG hne => by rw [hq G (disjoint_right.1 hR hG) hne, zero_mul], mul_pow]
    exact mul_le_mul hρ (single_le_sum (f := fun G => w G ^ 2) (fun _ _ => sq_nonneg _) hH) (sq_nonneg _) hρ0
  · rw [sum_eq_zero fun G hG => by rw [hq G (disjoint_right.1 hR hG) fun h => hH (h ▸ hG), zero_mul]]
    simpa using mul_nonneg hρ0 hN

theorem ex_cell : CellData exV exX (1 / 8) 3 {0} {1, -1} := by
  refine CellData.of_sum_le (by decide) (fun G => ?_) exV_hasSum.summable ?_ fun G hG => ?_
  · have : (-G = 1 ∨ -G = -1) ↔ (G = 1 ∨ G = -1) := by omega
    simp only [exV, this]
  · simp only [abs_of_nonneg (exV_nonneg _)]
    exact exV_hasSum.tsum_eq.le
  · simp only [mem_insert, mem_singleton, mem_union, not_or] at hG
    simp [exX, hG]

/-- `Z` on `J ∪ I`: `1/32` at `0`, `-1/8` at `1`, and nothing else. -/
theorem ex_Zker (k : ℝ) {G G' : ℤ} (hG : G ∈ ({0} ∪ {1, -1} : Finset ℤ)) (hG' : G' ∈ ({0} ∪ {1, -1} : Finset ℤ)) :
    Zker (exP k) (exM k) (1 / 2) 1 G G' = if G = G' then (if G = 0 then 1 / 32 else if G = 1 then -1 / 8 else 0) else 0 := by
  simp only [mem_insert, mem_singleton, mem_union] at hG hG'
  rcases hG with rfl | rfl | rfl <;> rcases hG' with rfl | rfl | rfl <;> norm_num [Zker, exP, exM]

/-- All hypotheses at a vertex, with `α = 1/4`. -/
theorem ex_point {k : ℝ} (hk : k = 1 / 4 ∨ k = -1 / 4) :
    PointData (fun G : ℤ => (G : ℝ)) exV exX (exP k) (exM k) (1 / 4) (1 / 8) 3 {0} {1, -1}
      (fun _ _ => 1 : Matrix _ (Fin 1) ℝ) 0 k (1 / 2) 1 (1 / 16) (1 / 16) (39 / 16) (1 / 16) := by
  have hk2 : k ^ 2 = 1 / 16 := by rcases hk with rfl | rfl <;> norm_num
  have hA : ∀ i i' : ({1, -1} : Finset ℤ), AmatZ exV exX (Zker (exP k) (exM k) (1 / 2) 1) (1 / 4) (39 / 16) {0} {1, -1} i i'
      = if i = i' then (if (i : ℤ) = 1 then 1 / 8 - 1 / 624 else 1 / 4 - 1 / 624) else 0 := by
    intro i i'
    simp only [AmatZ, sub_apply, add_apply, smul_apply, of_apply, diagonal_apply,
      ex_coupling (mem_union_right _ i.2) (mem_union_right _ i'.2), ex_Zker k (mem_union_right _ i.2) (mem_union_right _ i'.2)]
    obtain ⟨i, hi⟩ := i
    obtain ⟨i', hi'⟩ := i'
    simp only [mem_insert, mem_singleton] at hi hi'
    rcases hi with rfl | rfl <;> rcases hi' with rfl | rfl <;> norm_num [exV, exX]
  have hB : ∀ (i : ({1, -1} : Finset ℤ)) (j : ({0} : Finset ℤ)),
      BmatZ exV (Zker (exP k) (exM k) (1 / 2) 1) (39 / 16) {0} {1, -1} i j = 1 / 16 := by
    intro i j
    simp only [BmatZ, sub_apply, add_apply, smul_apply, of_apply, ex_coupling (mem_union_right _ i.2) (mem_union_left _ j.2),
      ex_Zker k (mem_union_right _ i.2) (mem_union_left _ j.2)]
    obtain ⟨i, hi⟩ := i
    obtain ⟨j, hj⟩ := j
    simp only [mem_insert, mem_singleton] at hi hj
    subst hj
    rcases hi with rfl | rfl <;> norm_num [exV]
  refine ⟨fun G hG => ?_, fun c => ?_, fun d => ?_, by norm_num, by norm_num, by norm_num, ?_, ?_, by norm_num, by norm_num, by norm_num,
    ?_, ?_⟩
  · have hG0 : G ≠ 0 := by simpa using hG
    rw [Real.norm_eq_abs, sq_abs]
    by_cases h1 : G = 1 ∨ G = -1
    · rcases h1 with rfl | rfl <;> rcases hk with rfl | rfl <;> norm_num [exX]
    · have hx : exX G = 3 := by simp [exX, h1]
      rw [hx]
      have h2 : 2 ≤ G ∨ G ≤ -2 := by omega
      rcases h2 with h2 | h2
      · have h3 : (2 : ℝ) ≤ G := by exact_mod_cast h2
        rcases hk with rfl | rfl <;> nlinarith
      · have h3 : (G : ℝ) ≤ -2 := by exact_mod_cast h2
        rcases hk with rfl | rfl <;> nlinarith
  · refine summable_of_ne_finset_zero (s := {0, 2}) fun G hG => ?_
    simp only [mem_insert, mem_singleton, not_or] at hG
    simp [exP, hG]
  · refine summable_of_ne_finset_zero (s := {1, -2}) fun G hG => ?_
    simp only [mem_insert, mem_singleton, not_or] at hG
    simp [exM, hG]
  · refine outerNormLE_single (H := 2) (fun G hG hne => ?_) ?_
    · simp only [mem_insert, mem_singleton, mem_union, not_or] at hG
      simp [exP, hG, hne]
    · norm_num [exP, div_pow, hk2]
  · refine outerNormLE_single (H := -2) (fun G hG hne => ?_) ?_
    · simp only [mem_insert, mem_singleton, mem_union, not_or] at hG
      simp [exM, hG, hne]
    · norm_num [exM, div_pow, hk2]
  · have : AmatZ exV exX (Zker (exP k) (exM k) (1 / 2) 1) (1 / 4) (39 / 16) {0} {1, -1}
        - (1 / 16 : ℝ) • (1 : Matrix ({1, -1} : Finset ℤ) ({1, -1} : Finset ℤ) ℝ)
        = diagonal fun i : ({1, -1} : Finset ℤ) => if (i : ℤ) = 1 then 1 / 16 - 1 / 624 else 3 / 16 - 1 / 624 := by
      ext i i'
      rw [sub_apply, hA, smul_apply, one_apply, diagonal_apply]
      split_ifs <;> norm_num
    rw [this]
    exact PosSemidef.diagonal fun i => by dsimp only [Pi.zero_apply]; split_ifs <;> norm_num
  · have h0 : (0 : ℤ) ∈ ({0} ∪ {1, -1} : Finset ℤ) := by decide
    have hW : WmatZ (fun G : ℤ => (G : ℝ)) exV exX (Zker (exP k) (exM k) (1 / 2) 1) (1 / 4) (39 / 16) (1 / 16) {0} {1, -1}
        (fun _ _ => 1 : Matrix _ (Fin 1) ℝ) 0 k = (7 / 32 : ℝ) • 1 := by
      have hfrob : frobSq (BmatZ exV (Zker (exP k) (exM k) (1 / 2) 1) (39 / 16) {0} {1, -1}) = 1 / 128 := by
        have h2 : #({1, -1} : Finset ℤ) = 2 := by decide
        simp only [frobSq, hB, sum_const, card_univ, Fintype.card_coe, card_singleton, h2]
        norm_num
      ext ⟨j, hj⟩ ⟨j', hj'⟩
      obtain rfl : j = 0 := by simpa using hj
      obtain rfl : j' = 0 := by simpa using hj'
      simp only [WmatZ, Matrix.mul_zero, Matrix.transpose_zero, Matrix.zero_mul, sub_zero, add_zero, hfrob, sub_apply, add_apply,
        smul_apply, of_apply, diagonal_apply, one_apply, ex_coupling h0 h0, ex_Zker k h0 h0, mul_apply, transpose_apply]
      norm_num [exV, hk2]
    rw [hW]
    exact PosSemidef.one.smul (by norm_num)

/-- **All hypotheses of Lemmas 6' and 7 together**, with `C₂ = 1/8`, `L = 1/16` and `β' = 47/256`, so that `α = 1/4`. The bound on the
second derivative holds for every `f` of the form domain. Some `f ≠ 0` satisfies the condition, and for it the nonlocal form is not zero
at a vertex and has another value at `k = 0`. -/
theorem nonlocal_example :
    CellData exV exX (1 / 8) 3 {0} {1, -1} ∧
      (∀ i, PointData (fun G : ℤ => (G : ℝ)) exV exX (exP (exQ i)) (exM (exQ i)) (47 / 256 + (1 + (1 / 8) / 2) * (1 / 16)) (1 / 8) 3
        {0} {1, -1} (fun _ _ => 1 : Matrix _ (Fin 1) ℝ) 0 (exQ i) (1 / 2) 1 (1 / 16) (1 / 16) (39 / 16) (1 / 16)) ∧
      (∀ t : Fin 2 → ℝ, (∀ i, 0 ≤ t i) → ∑ i, t i = 1 → variance t exQ ≤ 1 / 16) ∧
      (∀ f, InDomain (fun G : ℤ => (G : ℝ)) 0 f →
        CurvatureLE (fun k => nonlocal (exP k) (exM k) f) (convexHull ℝ (Set.range exQ)) (1 / 8 * ∑' G, ‖f G‖ ^ 2)) ∧
      ∃ f : ℤ → ℂ, f ≠ 0 ∧ (∀ k, InDomain (fun G : ℤ => (G : ℝ)) k f) ∧
        (∀ n : Fin 1, ∑ j : ({0} : Finset ℤ), (((fun _ _ => 1 : Matrix ({0} : Finset ℤ) (Fin 1) ℝ) j n : ℝ) : ℂ) * f j = 0) ∧
        nonlocal (exP (exQ 0)) (exM (exQ 0)) f ≠ 0 ∧ nonlocal (exP (exQ 0)) (exM (exQ 0)) f ≠ nonlocal (exP 0) (exM 0) f := by
  have hα : (47 / 256 + (1 + (1 / 8) / 2) * (1 / 16) : ℝ) = 1 / 4 := by norm_num
  rw [hα]
  refine ⟨ex_cell, fun i => ex_point ?_, fun t ht0 ht => ?_, fun f hf => ex_curvature hf.1 _, Pi.single 2 1, fun h => ?_,
    fun k => ⟨?_, ?_⟩, fun n => ?_, ?_, ?_⟩
  · fin_cases i <;> simp [exQ]
  · have h := variance_le_of_ball ht0 ht (p := exQ) (c := 0) (R := 1 / 4) fun i => by fin_cases i <;> norm_num [exQ]
    norm_num at h ⊢
    exact h
  · have := congrFun h 2
    simp at this
  · exact summable_of_ne_finset_zero (s := {2}) fun G hG => by simp [mem_singleton.not.1 hG]
  · exact summable_of_ne_finset_zero (s := {2}) fun G hG => by simp [mem_singleton.not.1 hG]
  · refine sum_eq_zero fun j _ => ?_
    have : (j : ℤ) ≠ 2 := by
      have := mem_singleton.1 j.2
      omega
    simp [this]
  · rw [ex_nonlocal]
    norm_num [exQ]
  · rw [ex_nonlocal, ex_nonlocal]
    norm_num [exQ]

/-! ## Without a common subspace -/

theorem form_free {K Λ : Type*} [NormedAddCommGroup K] [AddCommGroup Λ] (g : Λ → K) (k : K) (f : Λ → ℂ) :
    form g 0 k f = ∑' G, ‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 := by simp [form]

/-- **Lemma 6' needs one subspace for the whole cell.** Free waves on `ℤ`, the cell `[-a, a]`, `L = a²`, `β' = 1 + 2a`, two functionals.
At each end the form is at least `β' + L` on a space of codimension 2, but it is not the same space: `f₀ = f₋₁ = 0` at `a`, and
`f₀ = f₁ = 0` at `-a`. At `k = 0` the form is below `β'` on a space of dimension 3. -/
theorem no_common_subspace {a : ℝ} (h0 : 0 < a) (h1 : a < 1 / 2) :
    (∀ t : Fin 2 → ℝ, (∀ i, 0 ≤ t i) → ∑ i, t i = 1 → variance t ![a, -a] ≤ a ^ 2) ∧
      (∀ f, InDomain (fun G : ℤ => (G : ℝ)) a f → f 0 = 0 → f (-1) = 0 →
        (1 + 2 * a + a ^ 2) * ∑' G, ‖f G‖ ^ 2 ≤ form (fun G : ℤ => (G : ℝ)) 0 a f) ∧
      (∀ f, InDomain (fun G : ℤ => (G : ℝ)) (-a) f → f 0 = 0 → f 1 = 0 →
        (1 + 2 * a + a ^ 2) * ∑' G, ‖f G‖ ^ 2 ≤ form (fun G : ℤ => (G : ℝ)) 0 (-a) f) ∧
      ∀ f : ℤ → ℂ, (∀ G, G ∉ ({0, 1, -1} : Finset ℤ) → f G = 0) → f ≠ 0 →
        form (fun G : ℤ => (G : ℝ)) 0 0 f < (1 + 2 * a) * ∑' G, ‖f G‖ ^ 2 := by
  have key : ∀ (k : ℝ) (f : ℤ → ℂ), InDomain (fun G : ℤ => (G : ℝ)) k f →
      (∀ G : ℤ, f G = 0 ∨ 1 + 2 * a + a ^ 2 ≤ ((G : ℝ) + k) ^ 2) →
      (1 + 2 * a + a ^ 2) * ∑' G, ‖f G‖ ^ 2 ≤ form (fun G : ℤ => (G : ℝ)) 0 k f := fun k f hd h => by
    rw [form_free, ← tsum_mul_left]
    refine (hd.1.mul_left _).tsum_le_tsum (fun G => ?_) hd.2
    rcases h G with h | h
    · simp [h]
    · rw [Real.norm_eq_abs, sq_abs]
      exact mul_le_mul_of_nonneg_right h (sq_nonneg _)
  refine ⟨fun t ht0 ht => ?_, fun f hd hf0 hf1 => key a f hd fun G => ?_, fun f hd hf0 hf1 => key (-a) f hd fun G => ?_,
    fun f hf hne => ?_⟩
  · have h := variance_le_of_ball ht0 ht (p := ![a, -a]) (c := 0) (R := a) fun i => by fin_cases i <;> simp [abs_of_pos h0]
    exact h
  · by_cases hG : G = 0 ∨ G = -1
    · rcases hG with rfl | rfl
      · exact Or.inl hf0
      · exact Or.inl hf1
    · right
      have h2 : 1 ≤ G ∨ G ≤ -2 := by omega
      rcases h2 with h2 | h2
      · have h3 : (1 : ℝ) ≤ G := by exact_mod_cast h2
        nlinarith
      · have h3 : (G : ℝ) ≤ -2 := by exact_mod_cast h2
        nlinarith
  · by_cases hG : G = 0 ∨ G = 1
    · rcases hG with rfl | rfl
      · exact Or.inl hf0
      · exact Or.inl hf1
    · right
      have h2 : 2 ≤ G ∨ G ≤ -1 := by omega
      rcases h2 with h2 | h2
      · have h3 : (2 : ℝ) ≤ G := by exact_mod_cast h2
        nlinarith
      · have h3 : (G : ℝ) ≤ -1 := by exact_mod_cast h2
        nlinarith
  · have hs : Summable fun G => ‖f G‖ ^ 2 := summable_of_ne_finset_zero (s := {0, 1, -1}) fun G hG => by simp [hf G hG]
    have hs2 : Summable fun G : ℤ => ‖(G : ℝ) + 0‖ ^ 2 * ‖f G‖ ^ 2 :=
      summable_of_ne_finset_zero (s := {0, 1, -1}) fun G hG => by simp [hf G hG]
    obtain ⟨H, hH⟩ : ∃ H, f H ≠ 0 := Function.ne_iff.1 hne
    have hpos : 0 < ∑' G, ‖f G‖ ^ 2 := hs.tsum_pos (fun _ => sq_nonneg _) H (by positivity)
    have hle : form (fun G : ℤ => (G : ℝ)) 0 0 f ≤ ∑' G, ‖f G‖ ^ 2 := by
      rw [form_free]
      refine hs2.tsum_le_tsum (fun G => ?_) hs
      by_cases hG : G ∈ ({0, 1, -1} : Finset ℤ)
      · simp only [mem_insert, mem_singleton] at hG
        rcases hG with rfl | rfl | rfl <;> simp
      · simp [hf G hG]
    nlinarith

end GapRoute
