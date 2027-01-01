import GapRoute.Elimination
import GapRoute.Mesh
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Normed.Group.InfiniteSum
import Mathlib.Analysis.Normed.Ring.InfiniteSum
import Mathlib.Data.Real.StarOrdered

/-!
# Lemma 6 of `notes/gap-route.md` in plane waves, and the step to every `k` of a cell

`Λ` is the index set of the plane waves, an arbitrary commutative group, and `g G` the vector of `G`. `J` and `I` are finite and `Q`
is all the rest. `E`, `A`, `B` and `W(k)` are defined as in the note. The theorems are about the form

  `∑ |G+k|² |f_G|² + ∑ v_{G-G'} Re(conj f_G * f_G')`

for complex `f` with `∑ |f_G|²` and `∑ |G+k|² |f_G|²` finite. That this is the form of `H(k)` and what it says about the levels
of `H(k)` is not in Lean.
-/

namespace GapRoute

open Matrix Finset Filter Topology

variable {K Λ N ι : Type*} [NormedAddCommGroup K] [InnerProductSpace ℝ K] [AddCommGroup Λ] [DecidableEq Λ] [Fintype N] [Fintype ι]

/-! ## The blocks -/

/-- `E = (v²)_PP - v_PP²` of the note, with `v²` the convolution square. -/
noncomputable def coupling (v : Λ → ℝ) (P : Finset Λ) (G G' : Λ) : ℝ :=
  ∑' H, v (G - H) * v (H - G') - ∑ H ∈ P, v (G - H) * v (H - G')

/-- `A = diag(x_G - β)_I + v_II - E_II/c`. -/
noncomputable def Amat (v x : Λ → ℝ) (β c : ℝ) (J I : Finset Λ) : Matrix I I ℝ :=
  diagonal (fun i : I => x i - β) + of (fun i i' : I => v (i - i')) - c⁻¹ • of (fun i i' : I => coupling v (J ∪ I) i i')

/-- `B = v_IJ - E_IJ/c`. -/
noncomputable def Bmat (v : Λ → ℝ) (c : ℝ) (J I : Finset Λ) : Matrix I J ℝ :=
  of (fun (i : I) (j : J) => v (i - j)) - c⁻¹ • of (fun (i : I) (j : J) => coupling v (J ∪ I) i j)

/-- `W(k)` of Lemma 6. -/
noncomputable def Wmat (g : Λ → K) (v x : Λ → ℝ) (β c a : ℝ) (J I : Finset Λ) (T : Matrix J N ℝ) (X : Matrix I J ℝ) (k : K) :
    Matrix J J ℝ :=
  diagonal (fun j : J => ‖g j + k‖ ^ 2 - β) + of (fun j j' : J => v (j - j')) - c⁻¹ • of (fun j j' : J => coupling v (J ∪ I) j j')
    + (1 / 2 : ℝ) • (T * Tᵀ)
    - (Xᵀ * Bmat v c J I + (Bmat v c J I)ᵀ * X - Xᵀ * Amat v x β c J I * X)
    - (frobSq (Bmat v c J I - Amat v x β c J I * X) / a) • (1 : Matrix J J ℝ)

/-- `A` with a further block: `diag(x_G - α)_I + v_II + Z_II - E_II/c`. Lemma 7 of `notes/gap-route-general.md` needs it. -/
noncomputable def AmatZ (v x : Λ → ℝ) (z : Λ → Λ → ℝ) (α c : ℝ) (J I : Finset Λ) : Matrix I I ℝ :=
  diagonal (fun i : I => x i - α) + of (fun i i' : I => v (i - i')) + of (fun i i' : I => z i i')
    - c⁻¹ • of (fun i i' : I => coupling v (J ∪ I) i i')

/-- `B` with a further block: `v_IJ + Z_IJ - E_IJ/c`. -/
noncomputable def BmatZ (v : Λ → ℝ) (z : Λ → Λ → ℝ) (c : ℝ) (J I : Finset Λ) : Matrix I J ℝ :=
  of (fun (i : I) (j : J) => v (i - j)) + of (fun (i : I) (j : J) => z i j) - c⁻¹ • of (fun (i : I) (j : J) => coupling v (J ∪ I) i j)

/-- `W(k)` with a further block, `W` of Lemma 7. -/
noncomputable def WmatZ (g : Λ → K) (v x : Λ → ℝ) (z : Λ → Λ → ℝ) (α c a : ℝ) (J I : Finset Λ) (T : Matrix J N ℝ) (X : Matrix I J ℝ)
    (k : K) : Matrix J J ℝ :=
  diagonal (fun j : J => ‖g j + k‖ ^ 2 - α) + of (fun j j' : J => v (j - j')) + of (fun j j' : J => z j j')
    - c⁻¹ • of (fun j j' : J => coupling v (J ∪ I) j j')
    + (1 / 2 : ℝ) • (T * Tᵀ)
    - (Xᵀ * BmatZ v z c J I + (BmatZ v z c J I)ᵀ * X - Xᵀ * AmatZ v x z α c J I * X)
    - (frobSq (BmatZ v z c J I - AmatZ v x z α c J I * X) / a) • (1 : Matrix J J ℝ)

/-- The hypotheses of Lemma 6 that do not contain `k`. -/
structure Admissible (v x : Λ → ℝ) (β b XQ c a : ℝ) (J I : Finset Λ) : Prop where
  disjoint : Disjoint J I
  even : ∀ G, v (-G) = v G
  summable : Summable v
  sum_le : ∑' G, |v G| ≤ b
  le_x : ∀ G, G ∉ J ∪ I → XQ ≤ x G
  c_eq : c = XQ - b - β
  c_pos : 0 < c
  a_pos : 0 < a
  le_A : (Amat v x β c J I - a • (1 : Matrix I I ℝ)).PosSemidef

/-! ## The form -/

/-- `∑ |f_G|²` and `∑ |G+k|² |f_G|²` are finite. -/
def InDomain (g : Λ → K) (k : K) (f : Λ → ℂ) : Prop :=
  Summable (fun G => ‖f G‖ ^ 2) ∧ Summable (fun G => ‖g G + k‖ ^ 2 * ‖f G‖ ^ 2)

/-- The form `∑ |G+k|² |f_G|² + ∑ v_{G-G'} Re(conj f_G * f_G')`. -/
noncomputable def form (g : Λ → K) (v : Λ → ℝ) (k : K) (f : Λ → ℂ) : ℝ :=
  ∑' G, ‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 + ∑' p : Λ × Λ, v (p.1 - p.2) * (starRingEnd ℂ (f p.1) * f p.2).re

/-! ## Facts on the potential -/

section potential

variable {v : Λ → ℝ}

omit [DecidableEq Λ] in
theorem even_sub (hv : ∀ G, v (-G) = v G) (G G' : Λ) : v (G - G') = v (G' - G) := by rw [← hv, neg_sub]

omit [DecidableEq Λ] in
theorem summable_mul (hs : Summable v) (G G' : Λ) : Summable fun H => v (G - H) * v (H - G') := by
  have h1 : Summable fun H => v (G - H) := (Equiv.subLeft G).summable_iff.2 hs
  have h2 : Summable fun H => |v (H - G')| := ((Equiv.subRight G').summable_iff.2 hs).abs
  refine Summable.of_norm_bounded (h2.mul_left (∑' H, |v (G - H)|)) fun H => ?_
  rw [norm_mul]
  exact mul_le_mul_of_nonneg_right (h1.abs.le_tsum H fun _ _ => abs_nonneg _) (abs_nonneg _)

omit [DecidableEq Λ] in
theorem coupling_symm (hv : ∀ G, v (-G) = v G) (P : Finset Λ) (G G' : Λ) : coupling v P G G' = coupling v P G' G := by
  have h : ∀ H, v (G - H) * v (H - G') = v (G' - H) * v (H - G) := fun H => by
    rw [even_sub hv G H, even_sub hv H G', mul_comm]
  simp only [coupling, h]

/-- The coupling of `P` to finitely many `G` outside is at most the form of `E`. -/
theorem coupling_form (hv : ∀ G, v (-G) = v G) (hs : Summable v) {P R : Finset Λ} (hPR : Disjoint P R) (u : Λ → ℝ) :
    ∑ H ∈ R, (∑ G ∈ P, v (H - G) * u G) ^ 2 ≤ ∑ G ∈ P, ∑ G' ∈ P, coupling v P G G' * u G * u G' := by
  have hsq : ∀ H, (∑ G ∈ P, v (H - G) * u G) ^ 2 = ∑ G ∈ P, ∑ G' ∈ P, v (G - H) * v (H - G') * (u G * u G') := by
    intro H
    rw [sq, sum_mul_sum]
    refine sum_congr rfl fun G _ => sum_congr rfl fun G' _ => ?_
    rw [even_sub hv G H]
    ring
  have hsum : HasSum (fun H => (∑ G ∈ P, v (H - G) * u G) ^ 2)
      (∑ G ∈ P, ∑ G' ∈ P, (∑' H, v (G - H) * v (H - G')) * (u G * u G')) := by
    simp only [hsq]
    exact hasSum_sum fun G _ => hasSum_sum fun G' _ => (summable_mul hs G G').hasSum.mul_right _
  have h := sum_le_hasSum (P ∪ R) (fun H _ => sq_nonneg _) hsum
  rw [sum_union hPR] at h
  have hP : ∑ H ∈ P, (∑ G ∈ P, v (H - G) * u G) ^ 2
      = ∑ G ∈ P, ∑ G' ∈ P, (∑ H ∈ P, v (G - H) * v (H - G')) * (u G * u G') := by
    simp only [hsq, sum_mul]
    rw [sum_comm]
    exact sum_congr rfl fun G _ => sum_comm
  have hE : ∑ G ∈ P, ∑ G' ∈ P, coupling v P G G' * u G * u G'
      = ∑ G ∈ P, ∑ G' ∈ P, (∑' H, v (G - H) * v (H - G')) * (u G * u G')
        - ∑ G ∈ P, ∑ G' ∈ P, (∑ H ∈ P, v (G - H) * v (H - G')) * (u G * u G') := by
    simp only [← sum_sub_distrib, coupling]
    exact sum_congr rfl fun G _ => sum_congr rfl fun G' _ => by ring
  rw [hE, ← hP]
  linarith

omit [DecidableEq Λ] in
/-- `v ≥ -b` as a form, on functions with finite support. -/
theorem potential_ge (hv : ∀ G, v (-G) = v G) (hs : Summable v) {b : ℝ} (hb : ∑' G, |v G| ≤ b) (R : Finset Λ) (f : Λ → ℝ) :
    -(b * ∑ G ∈ R, f G ^ 2) ≤ ∑ G ∈ R, ∑ G' ∈ R, v (G - G') * f G * f G' := by
  have hrow : ∀ G, ∑ G' ∈ R, |v (G - G')| ≤ b := fun G => by
    have h1 : Summable fun H => |v (G - H)| := ((Equiv.subLeft G).summable_iff.2 hs).abs
    have h2 : ∑' H, |v (G - H)| = ∑' H, |v H| := (Equiv.subLeft G).tsum_eq fun H => |v H|
    exact (h1.sum_le_tsum R fun _ _ => abs_nonneg _).trans (h2.trans_le hb)
  have h1 : ∑ G ∈ R, ∑ G' ∈ R, |v (G - G')| * f G ^ 2 ≤ b * ∑ G ∈ R, f G ^ 2 := by
    rw [mul_sum]
    refine sum_le_sum fun G _ => ?_
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hrow G) (sq_nonneg _)
  have h2 : ∑ G ∈ R, ∑ G' ∈ R, |v (G - G')| * f G' ^ 2 = ∑ G ∈ R, ∑ G' ∈ R, |v (G - G')| * f G ^ 2 := by
    rw [sum_comm]
    exact sum_congr rfl fun G _ => sum_congr rfl fun G' _ => by rw [even_sub hv]
  have h3 : ∑ G ∈ R, ∑ G' ∈ R, -(1 / 2 * (|v (G - G')| * f G ^ 2) + 1 / 2 * (|v (G - G')| * f G' ^ 2))
      ≤ ∑ G ∈ R, ∑ G' ∈ R, v (G - G') * f G * f G' := by
    refine sum_le_sum fun G _ => sum_le_sum fun G' _ => ?_
    have h4 : |v (G - G') * f G * f G'| ≤ |v (G - G')| * (1 / 2 * (f G ^ 2 + f G' ^ 2)) := by
      rw [mul_assoc, abs_mul]
      refine mul_le_mul_of_nonneg_left (abs_le.2 ⟨?_, ?_⟩) (abs_nonneg _)
      · nlinarith [sq_nonneg (f G + f G')]
      · nlinarith [sq_nonneg (f G - f G')]
    have := (abs_le.1 h4).1
    linarith
  simp only [sum_neg_distrib, sum_add_distrib, ← mul_sum, h2] at h3
  linarith

end potential

/-! ## Lemma 6 -/

omit [AddCommGroup Λ] [DecidableEq Λ] in
theorem dot_of_mulVec (I J : Finset Λ) (m : Λ → Λ → ℝ) (u : Λ → ℝ) :
    (fun i : I => u i) ⬝ᵥ (of fun (i : I) (j : J) => m i j) *ᵥ (fun j : J => u j) = ∑ i ∈ I, ∑ j ∈ J, m i j * u i * u j := by
  simp only [dotProduct, mulVec, of_apply, mul_sum]
  rw [← sum_coe_sort I]
  refine sum_congr rfl fun i _ => ?_
  rw [← sum_coe_sort J]
  exact sum_congr rfl fun j _ => by ring

omit [AddCommGroup Λ] in
theorem dot_diagonal_mulVec (I : Finset Λ) (d u : Λ → ℝ) :
    (fun i : I => u i) ⬝ᵥ (diagonal fun i : I => d i) *ᵥ (fun j : I => u j) = ∑ i ∈ I, d i * u i ^ 2 := by
  simp only [dotProduct, mulVec_diagonal]
  rw [← sum_coe_sort I]
  exact sum_congr rfl fun i _ => by ring

theorem AmatZ_isSymm {v x : Λ → ℝ} {z : Λ → Λ → ℝ} {α c : ℝ} {J I : Finset Λ} (hv : ∀ G, v (-G) = v G) (hz : ∀ G G', z G G' = z G' G) :
    (AmatZ v x z α c J I).IsSymm := by
  ext i i'
  simp only [AmatZ, hz (i' : Λ) i, transpose_apply, sub_apply, add_apply, smul_apply, of_apply, even_sub hv (i' : Λ) i,
    coupling_symm hv _ (i' : Λ) i, diagonal_apply, eq_comm (a := i') (b := i)]
  by_cases h : i = i'
  · subst h; rfl
  · simp [h]

omit [InnerProductSpace ℝ K] in
/-- The common core of Lemmas 6 and 7, for real functions on a finite set `S` that contains `J` and `I`. `z` is a further block on
`J ∪ I`, and `ρ` a further loss outside. -/
theorem finite_form_core {g : Λ → K} {v x : Λ → ℝ} {z : Λ → Λ → ℝ} {α b ρ XQ c a : ℝ} {J I : Finset Λ} (hJI : Disjoint J I)
    (hv : ∀ G, v (-G) = v G) (hs : Summable v) (hz : ∀ G G', z G G' = z G' G)
    (hb : ∀ R : Finset Λ, Disjoint (J ∪ I) R → ∀ w : Λ → ℝ, -(b * ∑ G ∈ R, w G ^ 2) ≤ ∑ G ∈ R, ∑ G' ∈ R, v (G - G') * w G * w G')
    (hXQ : ∀ G, G ∉ J ∪ I → XQ ≤ x G) (hc : c = XQ - b - α - ρ) (hc0 : 0 < c) (ha : 0 < a)
    (hA : (AmatZ v x z α c J I - a • (1 : Matrix I I ℝ)).PosSemidef)
    {T : Matrix J N ℝ} {X : Matrix I J ℝ} {k : K} (hx : ∀ G, G ∉ J → x G ≤ ‖g G + k‖ ^ 2)
    (hW : (WmatZ g v x z α c a J I T X k).PosSemidef) {S : Finset Λ} (hS : J ∪ I ⊆ S) {f : Λ → ℝ}
    (hf : Tᵀ *ᵥ (fun j : J => f j) = 0) :
    0 ≤ ∑ G ∈ S, (‖g G + k‖ ^ 2 - α) * f G ^ 2 + ∑ G ∈ S, ∑ G' ∈ S, v (G - G') * f G * f G'
      + ∑ G ∈ J ∪ I, ∑ G' ∈ J ∪ I, z G G' * f G * f G' - ρ * ∑ G ∈ S \ (J ∪ I), f G ^ 2 := by
  obtain ⟨R, hR⟩ : ∃ R, R = S \ (J ∪ I) := ⟨_, rfl⟩
  have hPR : Disjoint (J ∪ I) R := by rw [hR]; exact disjoint_sdiff
  have hSR : S = (J ∪ I) ∪ R := by rw [hR, union_sdiff_of_subset hS]
  let s : Finset Λ → Finset Λ → (Λ → ℝ) → ℝ := fun P P' u => ∑ G ∈ P, ∑ G' ∈ P', v (G - G') * u G * u G'
  have hsc : ∀ P P' u, s P P' u = s P' P u := fun P P' u => by
    simp only [s]
    rw [sum_comm]
    exact sum_congr rfl fun G _ => sum_congr rfl fun G' _ => by rw [even_sub hv]; ring
  -- the coupling maps into the functions on `R`
  let C : ∀ P : Finset Λ, (P → ℝ) →ₗ[ℝ] EuclideanSpace ℝ R := fun P =>
    (WithLp.linearEquiv 2 ℝ (R → ℝ)).symm.toLinearMap ∘ₗ Matrix.mulVecLin (of fun (r : R) (p : P) => v (r - p))
  have hC : ∀ P (u : Λ → ℝ) (r : R), C P (fun p : P => u p) r = ∑ G ∈ P, v (r - G) * u G := fun P u r => by
    rw [← sum_coe_sort P]
    rfl
  let q : EuclideanSpace ℝ R → ℝ := fun w =>
    ∑ r : R, (‖g r + k‖ ^ 2 - α) * w r ^ 2 + ∑ r : R, ∑ r' : R, v (r - r') * w r * w r' - ρ * ∑ r : R, w r ^ 2
  have hext : ∀ w : R → ℝ, ∃ u : Λ → ℝ, ∀ r : R, u r = w r := fun w =>
    ⟨fun G => if h : G ∈ R then w ⟨G, h⟩ else 0, fun r => by simp⟩
  have hqf : ∀ w : EuclideanSpace ℝ R, ∀ u : Λ → ℝ, (∀ r : R, u r = w r) →
      q w = ∑ G ∈ R, (‖g G + k‖ ^ 2 - α) * u G ^ 2 + s R R u - ρ * ∑ G ∈ R, u G ^ 2 := fun w u hu => by
    simp only [q, s, ← hu]
    rw [← sum_coe_sort R, ← sum_coe_sort R, ← sum_coe_sort R]
    congr 2
    refine sum_congr rfl fun r _ => ?_
    rw [← sum_coe_sort R]
  have hq : ∀ w, c * ‖w‖ ^ 2 ≤ q w := fun w => by
    obtain ⟨u, hu⟩ := hext w
    have hn : ‖w‖ ^ 2 = ∑ G ∈ R, u G ^ 2 := by
      rw [EuclideanSpace.real_norm_sq_eq, ← sum_coe_sort R]
      simp only [hu]
    have h1 := hb R hPR u
    have h2 : (XQ - α) * ∑ G ∈ R, u G ^ 2 ≤ ∑ G ∈ R, (‖g G + k‖ ^ 2 - α) * u G ^ 2 := by
      rw [mul_sum]
      refine sum_le_sum fun G hG => mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)
      have hGP : G ∉ J ∪ I := fun h' => disjoint_left.1 hPR h' hG
      have := hXQ G hGP
      have := hx G fun h' => hGP (mem_union_left _ h')
      linarith
    rw [hqf w u hu, hn, hc]
    simp only [s]
    linarith
  have hext2 : ∀ (x' : J → ℝ) (y : I → ℝ), ∃ u : Λ → ℝ, x' = (fun j : J => u j) ∧ y = fun i : I => u i := fun x' y => by
    refine ⟨fun G => if h : G ∈ J then x' ⟨G, h⟩ else if h : G ∈ I then y ⟨G, h⟩ else 0, ?_, ?_⟩
    · funext j
      simp
    · funext i
      have : (i : Λ) ∉ J := fun h' => disjoint_left.1 hJI h' i.2
      simp [this]
  have hE : ∀ (x' : J → ℝ) (y : I → ℝ), ‖C J x' + C I y‖ ^ 2
      ≤ x' ⬝ᵥ (of fun j j' : J => coupling v (J ∪ I) j j') *ᵥ x'
        + 2 * (y ⬝ᵥ (of fun (i : I) (j : J) => coupling v (J ∪ I) i j) *ᵥ x')
        + y ⬝ᵥ (of fun i i' : I => coupling v (J ∪ I) i i') *ᵥ y := fun x' y => by
    obtain ⟨u, rfl, rfl⟩ := hext2 x' y
    rw [dot_of_mulVec, dot_of_mulVec, dot_of_mulVec]
    have h1 := coupling_form hv hs hPR u
    have h2 : ‖C J (fun j : J => u j) + C I (fun i : I => u i)‖ ^ 2 = ∑ H ∈ R, (∑ G ∈ J ∪ I, v (H - G) * u G) ^ 2 := by
      rw [EuclideanSpace.real_norm_sq_eq, ← sum_coe_sort R]
      refine sum_congr rfl fun r _ => ?_
      rw [PiLp.add_apply, hC, hC, sum_union hJI]
    have h3 : ∑ G ∈ J, ∑ G' ∈ I, coupling v (J ∪ I) G G' * u G * u G'
        = ∑ G ∈ I, ∑ G' ∈ J, coupling v (J ∪ I) G G' * u G * u G' := by
      rw [sum_comm]
      exact sum_congr rfl fun G _ => sum_congr rfl fun G' _ => by rw [coupling_symm hv]; ring
    rw [h2]
    refine h1.trans (le_of_eq ?_)
    simp only [sum_union hJI, sum_add_distrib, h3]
    ring
  have hA' : ∀ y : I → ℝ, a * (y ⬝ᵥ y) ≤ y ⬝ᵥ AmatZ v x z α c J I *ᵥ y := fun y => by
    have := hA.dotProduct_mulVec_nonneg y
    simp only [star_trivial, sub_mulVec, smul_mulVec, one_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul] at this
    linarith
  have key := two_eliminations (diagonal (fun j : J => ‖g j + k‖ ^ 2 - α) + of (fun j j' : J => v (j - j'))
      + of (fun j j' : J => z j j'))
    (of fun j j' : J => coupling v (J ∪ I) j j') (of (fun (i : I) (j : J) => v (i - j)) + of fun (i : I) (j : J) => z i j)
    (of fun (i : I) (j : J) => coupling v (J ∪ I) i j) X
    (diagonal (fun i : I => x i - α) + of (fun i i' : I => v (i - i')) + of (fun i i' : I => z i i')) (of fun i i' : I => coupling v (J ∪ I) i i')
    T (C J) (C I) q hc0 ha hq hE (AmatZ_isSymm hv hz) hA' hW hf (fun i : I => f i)
    (WithLp.toLp 2 fun r : R => f r)
  have hin : inner ℝ (WithLp.toLp 2 fun r : R => f r : EuclideanSpace ℝ R) (C J (fun j : J => f j) + C I (fun i : I => f i))
      = s R J f + s R I f := by
    rw [inner_add_right]
    have : ∀ P, inner ℝ (WithLp.toLp 2 fun r : R => f r : EuclideanSpace ℝ R) (C P (fun p : P => f p)) = s R P f := fun P => by
      rw [PiLp.inner_apply]
      simp only [s]
      rw [← sum_coe_sort R]
      refine sum_congr rfl fun r _ => ?_
      rw [hC]
      change (∑ G ∈ P, v (r - G) * f G) * f r = _
      rw [sum_mul]
      exact sum_congr rfl fun G _ => by ring
    rw [this, this]
  rw [hin, hqf _ f fun r => rfl] at key
  simp only [add_mulVec, dotProduct_add] at key
  rw [dot_diagonal_mulVec J (fun G => ‖g G + k‖ ^ 2 - α),
    dot_diagonal_mulVec I (fun G => x G - α), dot_of_mulVec J J (fun G G' => v (G - G')), dot_of_mulVec I I (fun G G' => v (G - G')),
    dot_of_mulVec I J (fun G G' => v (G - G')), dot_of_mulVec J J z, dot_of_mulVec I I z, dot_of_mulVec I J z] at key
  have hI : ∑ i ∈ I, (x i - α) * f i ^ 2 ≤ ∑ i ∈ I, (‖g i + k‖ ^ 2 - α) * f i ^ 2 :=
    sum_le_sum fun i hi => mul_le_mul_of_nonneg_right
      (by linarith [hx i fun h' => disjoint_left.1 hJI h' hi]) (sq_nonneg _)
  have hsplit : ∑ G ∈ S, ∑ G' ∈ S, v (G - G') * f G * f G'
      = s J J f + s I I f + s R R f + 2 * s I J f + 2 * (s R J f + s R I f) := by
    have e1 := hsc J I f
    have e2 := hsc J R f
    have e3 := hsc I R f
    rw [hSR]
    simp only [sum_union hPR, sum_union hJI, sum_add_distrib]
    simp only [s] at e1 e2 e3 ⊢
    linarith
  have hzs : ∑ G ∈ J ∪ I, ∑ G' ∈ J ∪ I, z G G' * f G * f G' = ∑ G ∈ J, ∑ G' ∈ J, z G G' * f G * f G'
      + ∑ G ∈ I, ∑ G' ∈ I, z G G' * f G * f G' + 2 * ∑ G ∈ I, ∑ G' ∈ J, z G G' * f G * f G' := by
    have e : ∑ G ∈ J, ∑ G' ∈ I, z G G' * f G * f G' = ∑ G ∈ I, ∑ G' ∈ J, z G G' * f G * f G' := by
      rw [sum_comm]
      exact sum_congr rfl fun G _ => sum_congr rfl fun G' _ => by rw [hz]; ring
    simp only [sum_union hJI, sum_add_distrib, e]
    ring
  rw [hsplit, hzs, ← hR, hSR, sum_union hPR, sum_union hJI]
  simp only [s] at key ⊢
  linarith

theorem AmatZ_zero (v x : Λ → ℝ) (β c : ℝ) (J I : Finset Λ) : AmatZ v x (fun _ _ => 0) β c J I = Amat v x β c J I := by
  ext i i'
  simp [AmatZ, Amat]

theorem BmatZ_zero (v : Λ → ℝ) (c : ℝ) (J I : Finset Λ) : BmatZ v (fun _ _ => 0) c J I = Bmat v c J I := by
  ext i j
  simp [BmatZ, Bmat]

theorem Amat_isSymm {v x : Λ → ℝ} {β c : ℝ} {J I : Finset Λ} (hv : ∀ G, v (-G) = v G) : (Amat v x β c J I).IsSymm := by
  rw [← AmatZ_zero]
  exact AmatZ_isSymm hv fun _ _ => rfl

omit [InnerProductSpace ℝ K] in
theorem WmatZ_zero (g : Λ → K) (v x : Λ → ℝ) (β c a : ℝ) (J I : Finset Λ) (T : Matrix J N ℝ) (X : Matrix I J ℝ) (k : K) :
    WmatZ g v x (fun _ _ => 0) β c a J I T X k = Wmat g v x β c a J I T X k := by
  rw [WmatZ, Wmat, AmatZ_zero, BmatZ_zero]
  ext j j'
  simp

omit [InnerProductSpace ℝ K] in
/-- Lemma 6 for real functions on a finite set `S` that contains `J` and `I`. -/
theorem finite_form_nonneg {g : Λ → K} {v x : Λ → ℝ} {β b XQ c a : ℝ} {J I : Finset Λ} (h : Admissible v x β b XQ c a J I)
    {T : Matrix J N ℝ} {X : Matrix I J ℝ} {k : K} (hx : ∀ G, G ∉ J → x G ≤ ‖g G + k‖ ^ 2)
    (hW : (Wmat g v x β c a J I T X k).PosSemidef) {S : Finset Λ} (hS : J ∪ I ⊆ S) {f : Λ → ℝ}
    (hf : Tᵀ *ᵥ (fun j : J => f j) = 0) :
    0 ≤ ∑ G ∈ S, (‖g G + k‖ ^ 2 - β) * f G ^ 2 + ∑ G ∈ S, ∑ G' ∈ S, v (G - G') * f G * f G' := by
  have h1 := finite_form_core (z := fun _ _ => 0) (ρ := 0) h.disjoint h.even h.summable (fun _ _ => rfl)
    (fun R _ w => potential_ge h.even h.summable h.sum_le R w) h.le_x (by rw [h.c_eq, sub_zero]) h.c_pos h.a_pos
    (by rw [AmatZ_zero]; exact h.le_A) hx (by rw [WmatZ_zero]; exact hW) hS hf
  simpa using h1

omit [DecidableEq Λ] in
/-- The double series of the form converges, for `f` in `ℓ²` and `v` summable. -/
theorem summable_potential {v : Λ → ℝ} (hs : Summable v) {f : Λ → ℂ} (hf : Summable fun G => ‖f G‖ ^ 2) :
    Summable fun p : Λ × Λ => v (p.1 - p.2) * (starRingEnd ℂ (f p.1) * f p.2).re := by
  have h0 : Summable fun p : Λ × Λ => |v p.1| * ‖f p.2‖ ^ 2 :=
    hs.abs.mul_of_nonneg hf (fun _ => abs_nonneg _) fun _ => sq_nonneg _
  have h1 : Summable fun p : Λ × Λ => |v (p.1 - p.2)| * ‖f p.1‖ ^ 2 :=
    h0.comp_injective (i := fun p : Λ × Λ => (p.1 - p.2, p.1)) fun p p' e => by
      simp only [Prod.mk.injEq] at e
      obtain ⟨e1, e2⟩ := e
      rw [e2] at e1
      exact Prod.ext e2 (sub_right_injective e1)
  have h2 : Summable fun p : Λ × Λ => |v (p.1 - p.2)| * ‖f p.2‖ ^ 2 :=
    h0.comp_injective (i := fun p : Λ × Λ => (p.1 - p.2, p.2)) fun p p' e => by
      simp only [Prod.mk.injEq] at e
      obtain ⟨e1, e2⟩ := e
      rw [e2] at e1
      exact Prod.ext (sub_left_injective e1) e2
  refine Summable.of_norm_bounded (h1.add h2) fun p => ?_
  have h3 : |(starRingEnd ℂ (f p.1) * f p.2).re| ≤ ‖f p.1‖ * ‖f p.2‖ := by
    refine (Complex.abs_re_le_norm _).trans (le_of_eq ?_)
    rw [norm_mul, RCLike.norm_conj]
  rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, ← mul_add]
  refine mul_le_mul_of_nonneg_left (h3.trans ?_) (abs_nonneg _)
  nlinarith [sq_nonneg (‖f p.1‖ - ‖f p.2‖), sq_nonneg ‖f p.1‖, sq_nonneg ‖f p.2‖]

omit [AddCommGroup Λ] in
theorem tendsto_product_self : Tendsto (fun S : Finset Λ => S ×ˢ S) atTop atTop :=
  tendsto_atTop_atTop_of_monotone (fun _ _ h => product_subset_product h h) fun U =>
    ⟨U.image Prod.fst ∪ U.image Prod.snd, fun _ hp => mem_product.2
      ⟨mem_union_left _ (mem_image_of_mem _ hp), mem_union_right _ (mem_image_of_mem _ hp)⟩⟩

omit [InnerProductSpace ℝ K] in
/-- **Lemma 6, without min-max.** If `W(k) ≥ 0`, then `H(k) ≥ β` as a form on the `f` with `Tᵀ f_J = 0`. `Q` may be infinite. -/
theorem form_ge_of_W_nonneg {g : Λ → K} {v x : Λ → ℝ} {β b XQ c a : ℝ} {J I : Finset Λ} (h : Admissible v x β b XQ c a J I)
    {T : Matrix J N ℝ} {X : Matrix I J ℝ} {k : K} (hx : ∀ G, G ∉ J → x G ≤ ‖g G + k‖ ^ 2)
    (hW : (Wmat g v x β c a J I T X k).PosSemidef) {f : Λ → ℂ} (hdom : InDomain g k f)
    (hf : ∀ n, ∑ j : J, (T j n : ℂ) * f j = 0) : β * ∑' G, ‖f G‖ ^ 2 ≤ form g v k f := by
  have hre : Tᵀ *ᵥ (fun j : J => (f j).re) = 0 := by
    funext n
    have := congrArg Complex.re (hf n)
    simpa [mulVec, dotProduct] using this
  have him : Tᵀ *ᵥ (fun j : J => (f j).im) = 0 := by
    funext n
    have := congrArg Complex.im (hf n)
    simpa [mulVec, dotProduct] using this
  have hfin : ∀ S : Finset Λ, J ∪ I ⊆ S → 0 ≤ ∑ G ∈ S, (‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 - β * ‖f G‖ ^ 2)
      + ∑ p ∈ S ×ˢ S, v (p.1 - p.2) * (starRingEnd ℂ (f p.1) * f p.2).re := fun S hS => by
    have h1 := finite_form_nonneg h hx hW hS (f := fun G => (f G).re) hre
    have h2 := finite_form_nonneg h hx hW hS (f := fun G => (f G).im) him
    have e1 : ∑ G ∈ S, (‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 - β * ‖f G‖ ^ 2)
        = ∑ G ∈ S, (‖g G + k‖ ^ 2 - β) * (f G).re ^ 2 + ∑ G ∈ S, (‖g G + k‖ ^ 2 - β) * (f G).im ^ 2 := by
      rw [← sum_add_distrib]
      refine sum_congr rfl fun G _ => ?_
      rw [Complex.sq_norm, Complex.normSq_apply]
      ring
    have e2 : ∑ p ∈ S ×ˢ S, v (p.1 - p.2) * (starRingEnd ℂ (f p.1) * f p.2).re
        = ∑ G ∈ S, ∑ G' ∈ S, v (G - G') * (f G).re * (f G').re + ∑ G ∈ S, ∑ G' ∈ S, v (G - G') * (f G).im * (f G').im := by
      rw [sum_product, ← sum_add_distrib]
      refine sum_congr rfl fun G _ => ?_
      rw [← sum_add_distrib]
      refine sum_congr rfl fun G' _ => ?_
      simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im]
      ring
    rw [e1, e2]
    linarith
  have l1 : Tendsto (fun S : Finset Λ => ∑ G ∈ S, (‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 - β * ‖f G‖ ^ 2)) atTop
      (𝓝 (∑' G, ‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 - β * ∑' G, ‖f G‖ ^ 2)) :=
    hdom.2.hasSum.sub (hdom.1.hasSum.mul_left β)
  have l2 := (summable_potential h.summable hdom.1).hasSum.comp tendsto_product_self
  have := ge_of_tendsto (l1.add l2) ((eventually_ge_atTop (J ∪ I)).mono fun S hS => hfin S hS)
  rw [form]
  linarith

omit [AddCommGroup Λ] [DecidableEq Λ] in
/-- `n` linear conditions on the coordinates in `J` leave a vector `≠ 0` in every space of dimension above `n`. -/
theorem exists_mem_ne_zero_of_card_lt {J : Finset Λ} (T : Matrix J N ℝ) (U : Submodule ℂ (Λ → ℂ))
    (hdim : Fintype.card N < Module.finrank ℂ U) : ∃ f ∈ U, f ≠ 0 ∧ ∀ n, ∑ j : J, (T j n : ℂ) * f j = 0 := by
  have : FiniteDimensional ℂ U := Module.finite_of_finrank_pos (by omega)
  let L : U →ₗ[ℂ] (N → ℂ) := (Matrix.mulVecLin (of fun n (j : J) => (T j n : ℂ)))
    ∘ₗ (LinearMap.funLeft ℂ ℂ (fun j : J => (j : Λ))) ∘ₗ U.subtype
  have hker : LinearMap.ker L ≠ ⊥ := LinearMap.ker_ne_bot_of_finrank_lt (by rwa [Module.finrank_fintype_fun_eq_card])
  obtain ⟨f, hf, hf0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hker
  exact ⟨f, f.2, fun h0 => hf0 (Subtype.ext h0), fun n => congrFun (LinearMap.mem_ker.1 hf) n⟩

omit [InnerProductSpace ℝ K] in
/-- **Lemma 6, the half of min-max that is a count of dimensions.** With `n` columns in `T`, every space of functions in the
domain of dimension above `n` contains some `f ≠ 0` with `⟨f, H(k) f⟩ ≥ β |f|²`. -/
theorem exists_form_ge {g : Λ → K} {v x : Λ → ℝ} {β b XQ c a : ℝ} {J I : Finset Λ} (h : Admissible v x β b XQ c a J I)
    {T : Matrix J N ℝ} {X : Matrix I J ℝ} {k : K} (hx : ∀ G, G ∉ J → x G ≤ ‖g G + k‖ ^ 2)
    (hW : (Wmat g v x β c a J I T X k).PosSemidef) (U : Submodule ℂ (Λ → ℂ)) (hU : ∀ f ∈ U, InDomain g k f)
    (hdim : Fintype.card N < Module.finrank ℂ U) : ∃ f ∈ U, f ≠ 0 ∧ β * ∑' G, ‖f G‖ ^ 2 ≤ form g v k f := by
  obtain ⟨f, hfU, hf0, hf⟩ := exists_mem_ne_zero_of_card_lt T U hdim
  exact ⟨f, hfU, hf0, form_ge_of_W_nonneg h hx hW (hU f hfU) hf⟩

/-! ## From points to every `k` -/

/-- `W(k) = ∑ tᵢ W(kᵢ) - (∑ tᵢ|kᵢ - k|²) · 1`. -/
theorem W_convex {t : ι → ℝ} (ht : ∑ i, t i = 1) (p : ι → K) (g : Λ → K) (v x : Λ → ℝ) (β c a : ℝ) (J I : Finset Λ)
    (T : Matrix J N ℝ) (X : Matrix I J ℝ) :
    Wmat g v x β c a J I T X (mean t p)
      = ∑ i, t i • Wmat g v x β c a J I T X (p i) - variance t p • (1 : Matrix J J ℝ) := by
  obtain ⟨M, hM⟩ : ∃ M : Matrix J J ℝ, ∀ k, Wmat g v x β c a J I T X k = diagonal (fun j : J => ‖g j + k‖ ^ 2) + M := by
    refine ⟨Wmat g v x β c a J I T X 0 - diagonal (fun j : J => ‖g j + 0‖ ^ 2), fun k => ?_⟩
    simp only [Wmat]
    ext j j'
    by_cases hj : j = j'
    · subst hj
      simp
      ring
    · simp [hj]
  have hd : ∀ j : J, ‖g j + mean t p‖ ^ 2 = ∑ i, t i * ‖g j + p i‖ ^ 2 - variance t p := fun j => by
    have := variance_center ht p (-g j)
    simp only [sub_neg_eq_add, add_comm _ (g j)] at this
    linarith
  simp only [hM, smul_add, sum_add_distrib, ← sum_smul, ht, one_smul]
  ext j j'
  by_cases hj : j = j'
  · subst hj
    simp [hd, Matrix.sum_apply]
    ring
  · simp [hj, Matrix.sum_apply]

/-- If `W(kᵢ) ≥ L` at the vertices and the loss at `k` is at most `L`, then `W(k) ≥ 0`. -/
theorem W_nonneg_of_vertices {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) {p : ι → K} {g : Λ → K} {v x : Λ → ℝ}
    {β c a L : ℝ} {J I : Finset Λ} {T : Matrix J N ℝ} {X : Matrix I J ℝ} (hL : variance t p ≤ L)
    (hW : ∀ i, (Wmat g v x β c a J I T X (p i) - L • (1 : Matrix J J ℝ)).PosSemidef) :
    (Wmat g v x β c a J I T X (mean t p)).PosSemidef := by
  have h1 : Wmat g v x β c a J I T X (mean t p)
      = ∑ i, t i • (Wmat g v x β c a J I T X (p i) - L • (1 : Matrix J J ℝ)) + (L - variance t p) • (1 : Matrix J J ℝ) := by
    rw [W_convex ht]
    simp only [smul_sub, sum_sub_distrib, ← sum_smul, ht, one_smul, sub_smul]
    abel
  rw [h1]
  exact (posSemidef_sum _ fun i _ => (hW i).smul (ht0 i)).add (PosSemidef.one.smul (sub_nonneg.2 hL))

/-- **Lemma 6 and the mesh step together.** The blocks at the vertices of a cell give the bound of the form at every `k` of the
cell. `x_G` is at most `|G|² + 2 G·kᵢ` at each vertex. -/
theorem form_ge_on_cell {g : Λ → K} {v x : Λ → ℝ} {β b XQ c a L : ℝ} {J I : Finset Λ} (h : Admissible v x β b XQ c a J I)
    {T : Matrix J N ℝ} {X : Matrix I J ℝ} {p : ι → K} (hx : ∀ G, G ∉ J → ∀ i, x G ≤ ‖g G‖ ^ 2 + 2 * inner ℝ (g G) (p i))
    (hW : ∀ i, (Wmat g v x β c a J I T X (p i) - L • (1 : Matrix J J ℝ)).PosSemidef)
    {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) (hL : variance t p ≤ L) {f : Λ → ℂ}
    (hdom : InDomain g (mean t p) f) (hf : ∀ n, ∑ j : J, (T j n : ℂ) * f j = 0) :
    β * ∑' G, ‖f G‖ ^ 2 ≤ form g v (mean t p) f :=
  form_ge_of_W_nonneg h (fun G hG => by nlinarith [le_norm_add_sq ht0 ht (hx G hG), sq_nonneg ‖mean t p‖])
    (W_nonneg_of_vertices ht0 ht hL hW) hdom hf

end GapRoute
