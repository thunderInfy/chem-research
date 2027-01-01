import Mathlib.Analysis.InnerProductSpace.LinearPMap
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.Positive
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic

/-!
# Lemma 2 of `notes/gap-route.md`, the block inequality

`H` is a symmetric operator, defined on a subspace of a real inner product space. Mathlib has no min-max principle and no spectral
theorem for such operators, so what the note takes from them is a hypothesis here: eigenvectors `u i` for the levels below `β`, and
`⟨z, H z⟩ ≥ β |z|²` for `z` orthogonal to them.
-/

namespace GapRoute

open Matrix Finset

/-! ## Matrices -/

section matrices

variable {n : Type*} [Fintype n] [DecidableEq n]

omit [DecidableEq n] in
theorem trace_mul_nonneg {P M : Matrix n n ℝ} (hP : P.PosSemidef) (hM : M.PosSemidef) : 0 ≤ (P * M).trace := by
  obtain ⟨m, w, rfl⟩ := Matrix.posSemidef_iff_eq_sum_vecMulVec.1 hP
  rw [Matrix.sum_mul, trace_sum]
  refine sum_nonneg fun i _ => ?_
  rw [vecMulVec_mul, trace_vecMulVec, dotProduct_comm, ← dotProduct_mulVec]
  exact hM.dotProduct_mulVec_nonneg (w i)

/-- `s·D⁻¹s ≥ 2 s·y - y·Dy` for every `y`. -/
theorem inv_form_ge {D : Matrix n n ℝ} (hD : D.PosDef) (s y : n → ℝ) :
    2 * (s ⬝ᵥ y) - y ⬝ᵥ D *ᵥ y ≤ s ⬝ᵥ D⁻¹ *ᵥ s := by
  have hu : IsUnit D.det := (Matrix.isUnit_iff_isUnit_det D).1 hD.isUnit
  obtain ⟨z, hz⟩ : ∃ z, z = D⁻¹ *ᵥ s := ⟨_, rfl⟩
  have hs : s = D *ᵥ z := by rw [hz, mulVec_mulVec, mul_nonsing_inv D hu, one_mulVec]
  have h := hD.posSemidef.dotProduct_mulVec_nonneg (y - z)
  have hsymm : y ⬝ᵥ D *ᵥ z = z ⬝ᵥ D *ᵥ y := by
    have hT : Dᵀ = D := by simpa using hD.isHermitian.eq
    rw [dotProduct_mulVec, ← mulVec_transpose, hT, dotProduct_comm]
  simp only [star_trivial, mulVec_sub, sub_dotProduct, dotProduct_sub] at h
  rw [← hz, hs, dotProduct_comm (D *ᵥ z) y, dotProduct_comm (D *ᵥ z) z]
  linarith

/-- The inequality between traces in the proof of Lemma 2: `0 < D ≤ XᵀΛX` and `M ≥ XᵀΛ²X` give `Tr D⁻¹M ≥ Tr Λ`. The note inverts
`XᵀΛX`; here each diagonal entry is estimated with a `y` such that `X y` is the unit vector. -/
theorem trace_inv_mul_ge {D M X : Matrix n n ℝ} {α : n → ℝ} (hD : D.PosDef)
    (h1 : (Xᵀ * diagonal α * X - D).PosSemidef) (h2 : (M - Xᵀ * diagonal (fun i => α i ^ 2) * X).PosSemidef) :
    ∑ i, α i ≤ (D⁻¹ * M).trace := by
  have hform : ∀ y, y ⬝ᵥ D *ᵥ y ≤ y ⬝ᵥ (Xᵀ * diagonal α * X) *ᵥ y := fun y => by
    have := h1.dotProduct_mulVec_nonneg y
    simp only [star_trivial, sub_mulVec, dotProduct_sub] at this
    linarith
  have hXform : ∀ y, y ⬝ᵥ (Xᵀ * diagonal α * X) *ᵥ y = (X *ᵥ y) ⬝ᵥ diagonal α *ᵥ (X *ᵥ y) := fun y => by
    rw [Matrix.mul_assoc, ← mulVec_mulVec, mulVec_transpose, dotProduct_comm, ← dotProduct_mulVec, dotProduct_comm,
      ← mulVec_mulVec, dotProduct_comm]
  have hinj : Function.Injective X.mulVec := by
    intro y y' hyy
    by_contra hne
    have h0 : X *ᵥ (y - y') = 0 := by
      have : X *ᵥ y = X *ᵥ y' := hyy
      rw [mulVec_sub, this, sub_self]
    have h3 := hD.dotProduct_mulVec_pos (sub_ne_zero.2 hne)
    have h4 := hform (y - y')
    rw [hXform, h0, zero_dotProduct] at h4
    simp only [star_trivial] at h3
    linarith
  have hsurj : Function.Surjective X.mulVec := (LinearMap.injective_iff_surjective (f := X.mulVecLin)).1 hinj
  have h3 := trace_mul_nonneg hD.inv.posSemidef h2
  rw [Matrix.mul_sub, trace_sub] at h3
  have h4 : (D⁻¹ * (Xᵀ * diagonal (fun i => α i ^ 2) * X)).trace = ∑ i, α i ^ 2 * (X i ⬝ᵥ D⁻¹ *ᵥ X i) := by
    have : (D⁻¹ * (Xᵀ * diagonal (fun i => α i ^ 2) * X)).trace = (diagonal (fun i => α i ^ 2) * (X * D⁻¹ * Xᵀ)).trace := by
      rw [← Matrix.mul_assoc, Matrix.trace_mul_comm, ← Matrix.mul_assoc, ← Matrix.mul_assoc, Matrix.trace_mul_comm,
        ← Matrix.mul_assoc]
    rw [this, trace]
    refine sum_congr rfl fun i _ => ?_
    rw [diag_apply, diagonal_mul, Matrix.mul_assoc]
    rfl
  have h5 : ∀ i, α i ≤ α i ^ 2 * (X i ⬝ᵥ D⁻¹ *ᵥ X i) := fun i => by
    obtain ⟨y, hy⟩ := hsurj (Pi.single i 1)
    have h6 := inv_form_ge hD (α i • X i) y
    have h7 := hform y
    have h8 : X i ⬝ᵥ y = 1 := by
      have := congrFun hy i
      simpa [mulVec] using this
    have hy' : X *ᵥ y = Pi.single i 1 := hy
    rw [hXform, hy'] at h7
    simp only [smul_dotProduct, mulVec_smul, dotProduct_smul, smul_eq_mul, h8] at h6
    simp at h7
    nlinarith
  have h9 : ∑ i, α i ≤ ∑ i, α i ^ 2 * (X i ⬝ᵥ D⁻¹ *ᵥ X i) := sum_le_sum fun i _ => h5 i
  linarith

end matrices

/-! ## The operator -/

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m]
  [DecidableEq n]

/-- `Yᵀ H Y`. -/
noncomputable def ritz (H : V →ₗ.[ℝ] V) (y : n → H.domain) : Matrix n n ℝ := of fun i j => inner ℝ (y i : V) (H (y j))

/-- `Yᵀ H (1 - Y Yᵀ) H Y`. -/
noncomputable def residual (H : V →ₗ.[ℝ] V) (y : n → H.domain) : Matrix n n ℝ :=
  of fun i j => inner ℝ (H (y i)) (H (y j)) - ∑ l, inner ℝ (H (y i)) (y l : V) * inner ℝ (y l : V) (H (y j))

/-- **Lemma 2.** `H` is symmetric on its domain. The `u i` are orthonormal eigenvectors with values `lam i`, at most as many as
there are `y j`, and `H ≥ β` as a form on the vectors of the domain orthogonal to them. The `y j` are orthonormal in the domain and
`D = β - Yᵀ H Y` is positive definite. Then there are as many `u i` as `y j`, and the sum of the `lam i` has the bound of the note. The note has
`lam i < β`; that is not needed as a hypothesis. -/
theorem lehmann_sum (H : V →ₗ.[ℝ] V) (hH : ∀ x y : H.domain, inner ℝ (H x) (y : V) = inner ℝ (x : V) (H y)) {β : ℝ}
    (u : m → H.domain) (hu : Orthonormal ℝ fun i => (u i : V)) (lam : m → ℝ) (hlam : ∀ i, H (u i) = lam i • (u i : V))
    (hcard : Fintype.card m ≤ Fintype.card n)
    (hgap : ∀ z : H.domain, (∀ i, inner ℝ (u i : V) (z : V) = 0) → β * ‖(z : V)‖ ^ 2 ≤ inner ℝ (z : V) (H z))
    (y : n → H.domain) (hy : Orthonormal ℝ fun j => (y j : V)) (hD : (β • (1 : Matrix n n ℝ) - ritz H y).PosDef) :
    Fintype.card m = Fintype.card n ∧
      (ritz H y).trace - ((β • (1 : Matrix n n ℝ) - ritz H y)⁻¹ * residual H y).trace ≤ ∑ i, lam i := by
  obtain ⟨D, hDdef⟩ : ∃ D, D = β • (1 : Matrix n n ℝ) - ritz H y := ⟨_, rfl⟩
  rw [← hDdef] at hD ⊢
  -- a combination of the `y j`, its components along the `u i`, and the rest
  let Y : (n → ℝ) → H.domain := fun c => ∑ j, c j • y j
  have hYV : ∀ c, (Y c : V) = ∑ j, c j • (y j : V) := fun c => by simp [Y]
  have hHY : ∀ c, H (Y c) = ∑ j, c j • H (y j) := fun c => by
    simp only [Y, ← LinearPMap.toFun_eq_coe, map_sum, map_smul]
  let X : Matrix m n ℝ := of fun i j => inner ℝ (u i : V) (y j : V)
  have hX : ∀ c i, inner ℝ (u i : V) (Y c : V) = (X *ᵥ c) i := fun c i => by
    rw [hYV, inner_sum]
    exact sum_congr rfl fun j _ => by rw [real_inner_smul_right, mul_comm]; rfl
  have huu : ∀ i i', inner ℝ (u i : V) (u i' : V) = if i = i' then (1 : ℝ) else 0 := fun i i' =>
    orthonormal_iff_ite.1 hu i i'
  -- the two facts on the components, for a vector of the domain
  have hsplit : ∀ w : H.domain,
      β * ‖(w : V)‖ ^ 2 - inner ℝ (w : V) (H w) ≤ ∑ i, (β - lam i) * inner ℝ (u i : V) (w : V) ^ 2 ∧
      ∑ i, (β - lam i) ^ 2 * inner ℝ (u i : V) (w : V) ^ 2 ≤ ‖β • (w : V) - H w‖ ^ 2 := by
    intro w
    obtain ⟨ξ, hξ⟩ : ∃ ξ : m → ℝ, ∀ i, ξ i = inner ℝ (u i : V) (w : V) := ⟨_, fun _ => rfl⟩
    let e : H.domain := ∑ i, ξ i • u i
    have heV : (e : V) = ∑ i, ξ i • (u i : V) := by simp [e]
    have hHe : H e = ∑ i, (ξ i * lam i) • (u i : V) := by
      simp only [e, ← LinearPMap.toFun_eq_coe, map_sum, map_smul]
      refine sum_congr rfl fun i _ => ?_
      rw [LinearPMap.toFun_eq_coe, hlam, smul_smul]
    have hz : ∀ i, inner ℝ (u i : V) ((w - e : H.domain) : V) = 0 := fun i => by
      rw [Submodule.coe_sub, inner_sub_right, heV, inner_sum]
      simp [real_inner_smul_right, huu, hξ]
    have hcomb : ∀ (ζ : m → ℝ) (z : V), (∀ i, inner ℝ (u i : V) z = 0) → inner ℝ (∑ i, ζ i • (u i : V)) z = 0 := by
      intro ζ z hz
      rw [sum_inner]
      exact sum_eq_zero fun i _ => by rw [real_inner_smul_left, hz, mul_zero]
    have hcc : ∀ ζ η : m → ℝ, inner ℝ (∑ i, ζ i • (u i : V)) (∑ i, η i • (u i : V)) = ∑ i, ζ i * η i := fun ζ η => by
      rw [sum_inner]
      refine sum_congr rfl fun i _ => ?_
      rw [real_inner_smul_left, inner_sum]
      simp [real_inner_smul_right, huu]
    have hHz : ∀ i, inner ℝ (u i : V) (H (w - e)) = 0 := fun i => by
      rw [← hH, hlam, real_inner_smul_left, hz, mul_zero]
    obtain ⟨z, hzd⟩ : ∃ z : H.domain, z = w - e := ⟨_, rfl⟩
    rw [← hzd] at hz hHz
    have hw : w = e + z := by rw [hzd]; abel
    have hwV : (w : V) = ∑ i, ξ i • (u i : V) + (z : V) := by rw [hw, Submodule.coe_add, heV]
    have hHw : H w = ∑ i, (ξ i * lam i) • (u i : V) + H z := by rw [hw, H.map_add, hHe]
    have hgz := hgap z hz
    constructor
    · have n1 : ‖(w : V)‖ ^ 2 = ∑ i, ξ i * ξ i + ‖(z : V)‖ ^ 2 := by
        rw [hwV, norm_add_sq_real, hcomb _ _ hz, ← real_inner_self_eq_norm_sq, hcc]
        ring
      have n2 : inner ℝ (w : V) (H w) = ∑ i, ξ i * (ξ i * lam i) + inner ℝ (z : V) (H z) := by
        rw [hwV, hHw, inner_add_left, inner_add_right, inner_add_right, hcc, hcomb _ _ hHz, real_inner_comm, hcomb _ _ hz]
        ring
      have n3 : ∑ i, (β - lam i) * inner ℝ (u i : V) (w : V) ^ 2 = β * ∑ i, ξ i * ξ i - ∑ i, ξ i * (ξ i * lam i) := by
        rw [mul_sum, ← sum_sub_distrib]
        exact sum_congr rfl fun i _ => by rw [← hξ]; ring
      rw [n1, n2, n3]
      linarith
    · have n1 : β • (w : V) - H w = ∑ i, ((β - lam i) * ξ i) • (u i : V) + (β • (z : V) - H z) := by
        rw [hwV, hHw, smul_add, smul_sum, add_sub_add_comm, ← sum_sub_distrib]
        congr 1
        exact sum_congr rfl fun i _ => by rw [smul_smul, ← sub_smul]; congr 1; ring
      have hAz : ∀ i, inner ℝ (u i : V) (β • (z : V) - H z) = 0 := fun i => by
        rw [inner_sub_right, real_inner_smul_right, hz, hHz]
        ring
      rw [n1, norm_add_sq_real, hcomb _ _ hAz, ← real_inner_self_eq_norm_sq (∑ i, _), hcc]
      have : ∑ i, (β - lam i) ^ 2 * inner ℝ (u i : V) (w : V) ^ 2 = ∑ i, (β - lam i) * ξ i * ((β - lam i) * ξ i) :=
        sum_congr rfl fun i _ => by rw [← hξ]; ring
      rw [this]
      nlinarith [sq_nonneg ‖β • (z : V) - H z‖]
  -- forms of the matrices as inner products
  have hyy : ∀ i j, inner ℝ (y i : V) (y j : V) = if i = j then (1 : ℝ) else 0 := fun i j => orthonormal_iff_ite.1 hy i j
  have hritz : ∀ i j, ritz H y i j = ritz H y j i := fun i j => by
    simp only [ritz, of_apply]
    rw [← hH, real_inner_comm]
  have hDform : ∀ c, c ⬝ᵥ D *ᵥ c = β * ‖(Y c : V)‖ ^ 2 - inner ℝ (Y c : V) (H (Y c)) := fun c => by
    have e1 : ‖(Y c : V)‖ ^ 2 = c ⬝ᵥ c := by
      rw [← real_inner_self_eq_norm_sq, hYV, sum_inner]
      refine sum_congr rfl fun i _ => ?_
      rw [real_inner_smul_left, inner_sum]
      simp [real_inner_smul_right, hyy]
    have e2 : inner ℝ (Y c : V) (H (Y c)) = c ⬝ᵥ ritz H y *ᵥ c := by
      rw [hHY, hYV, sum_inner]
      refine sum_congr rfl fun i _ => ?_
      rw [real_inner_smul_left, inner_sum]
      congr 1
      exact sum_congr rfl fun j _ => by rw [real_inner_smul_right, mul_comm]; rfl
    rw [hDdef, sub_mulVec, smul_mulVec, one_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul, e1, e2]
  have hcomp : ∀ (α : m → ℝ) c, c ⬝ᵥ (Xᵀ * diagonal α * X) *ᵥ c = ∑ i, α i * inner ℝ (u i : V) (Y c : V) ^ 2 := fun α c => by
    rw [Matrix.mul_assoc, ← mulVec_mulVec, mulVec_transpose, dotProduct_comm, ← dotProduct_mulVec, ← mulVec_mulVec]
    simp only [dotProduct, mulVec_diagonal, hX]
    exact sum_congr rfl fun i _ => by ring
  have hherm : ∀ α : m → ℝ, (Xᵀ * diagonal α * X).IsHermitian := fun α => by
    rw [IsHermitian, conjTranspose_eq_transpose_of_trivial, transpose_mul, transpose_mul, transpose_transpose, diagonal_transpose,
      Matrix.mul_assoc]
  have h1 : (Xᵀ * diagonal (fun i => β - lam i) * X - D).PosSemidef := by
    refine PosSemidef.of_dotProduct_mulVec_nonneg ((hherm _).sub hD.isHermitian) fun c => ?_
    rw [star_trivial, sub_mulVec, dotProduct_sub, hcomp, hDform]
    linarith [(hsplit (Y c)).1]
  -- the count: `X` is injective
  have hinj : Function.Injective X.mulVecLin := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro c hc
    by_contra hne
    have h3 := hD.dotProduct_mulVec_pos hne
    have h4 := (hsplit (Y c)).1
    have h5 : ∀ i, inner ℝ (u i : V) (Y c : V) = 0 := fun i => by rw [hX]; exact congrFun hc i
    rw [← hDform] at h4
    simp only [h5, star_trivial] at h3 h4
    simp at h4
    linarith
  have hcard' : Fintype.card n ≤ Fintype.card m := by
    have := LinearMap.finrank_le_finrank_of_injective hinj
    simpa using this
  have hcardeq := le_antisymm hcard hcard'
  refine ⟨hcardeq, ?_⟩
  obtain ⟨M, hMdef⟩ : ∃ M : Matrix n n ℝ, M = of fun i j => inner ℝ (β • (y i : V) - H (y i)) (β • (y j : V) - H (y j)) := ⟨_, rfl⟩
  have hMform : ∀ c, c ⬝ᵥ M *ᵥ c = ‖β • (Y c : V) - H (Y c)‖ ^ 2 := fun c => by
    have e1 : β • (Y c : V) - H (Y c) = ∑ j, c j • (β • (y j : V) - H (y j)) := by
      rw [hYV, hHY, smul_sum, ← sum_sub_distrib]
      exact sum_congr rfl fun j _ => by rw [smul_sub, smul_comm]
    rw [e1, ← real_inner_self_eq_norm_sq, sum_inner, hMdef]
    refine sum_congr rfl fun i _ => ?_
    rw [real_inner_smul_left, inner_sum]
    congr 1
    exact sum_congr rfl fun j _ => by rw [real_inner_smul_right, mul_comm]; rfl
  have hMherm : M.IsHermitian := by
    ext i j
    rw [hMdef, conjTranspose_apply, star_trivial, of_apply, of_apply, real_inner_comm]
  have h2 : (M - Xᵀ * diagonal (fun i => (β - lam i) ^ 2) * X).PosSemidef := by
    refine PosSemidef.of_dotProduct_mulVec_nonneg (hMherm.sub (hherm _)) fun c => ?_
    rw [star_trivial, sub_mulVec, dotProduct_sub, hcomp, hMform]
    linarith [(hsplit (Y c)).2]
  -- `M = D² + Yᵀ H (1 - Y Yᵀ) H Y`
  have hM : M = D * D + residual H y := by
    have hDD : D * D = (β ^ 2) • (1 : Matrix n n ℝ) - (2 * β) • ritz H y + ritz H y * ritz H y := by
      rw [hDdef, Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_sub, smul_mul_assoc, one_mul, smul_mul_assoc, one_mul, mul_smul_comm,
        mul_one]
      module
    ext i j
    have e1 : ∑ l, inner ℝ (H (y i)) (y l : V) * inner ℝ (y l : V) (H (y j)) = (ritz H y * ritz H y) i j := by
      rw [mul_apply]
      exact sum_congr rfl fun l _ => by rw [hH]; rfl
    have e2 : inner ℝ (H (y i)) (y j : V) = ritz H y i j := by rw [hH]; rfl
    have e3 : inner ℝ (y i : V) (H (y j)) = ritz H y i j := rfl
    rw [hDD, hMdef]
    simp only [residual, of_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, e1, inner_sub_left, inner_sub_right,
      real_inner_smul_left, real_inner_smul_right, hyy, e2, e3, Matrix.one_apply, smul_eq_mul]
    ring
  -- square the matrix `X` up with a bijection of the index sets
  let σ : n ≃ m := (Fintype.equivOfCardEq hcardeq).symm
  have hre : ∀ α : m → ℝ, Xᵀ * diagonal α * X = (X.submatrix σ id)ᵀ * diagonal (fun j => α (σ j)) * X.submatrix σ id := fun α => by
    ext i j
    rw [mul_apply, mul_apply]
    simp only [mul_diagonal, transpose_apply, submatrix_apply, id]
    exact (σ.sum_comp fun l => X l i * α l * X l j).symm
  rw [hre] at h1 h2
  have h3 := trace_inv_mul_ge hD h1 h2
  rw [σ.sum_comp fun i => β - lam i, sum_sub_distrib, sum_const, card_univ, nsmul_eq_mul, hM, Matrix.mul_add, trace_add,
    ← Matrix.mul_assoc, nonsing_inv_mul D ((Matrix.isUnit_iff_isUnit_det D).1 hD.isUnit), one_mul] at h3
  have h4 : D.trace = Fintype.card n * β - (ritz H y).trace := by
    rw [hDdef, trace_sub, trace_smul, trace_one, smul_eq_mul, mul_comm]
  rw [h4, hcardeq] at h3
  linarith

end GapRoute
