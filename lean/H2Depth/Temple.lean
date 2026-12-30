import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic

/-!
# P5 of `notes/h2-well-depth.md`: Temple's bound with a weaker repulsion, for quadratic forms

`V` is a real inner product space, not assumed complete: the symmetric real functions in the form domain, with the inner product
of `L²`. `h` is the form of `H₀`, `w` the form of `1/r12`. Nothing is bounded and no operator occurs.

The proof is not the one in the note. It uses no spectral theorem, no inverse and no eigenvalue, only the plane through `u` and
the vector that is tested.
-/

namespace H2Depth

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- The inequality between numbers behind the bound. `x = c u + d` with `d ⟂ u`, `ρ = A(u,d)`, `D = A(d,d)`, `n = |d|²`. -/
theorem temple_scalar {a ν q ρ D n : ℝ} (c : ℝ) (ha : 0 < a) (haν : a < ν) (hq : 0 ≤ q) (hD : 0 ≤ D)
    (h1 : (a + q) * ρ ^ 2 ≤ q * a * D) (h2 : ν * (ν - a) * n ≤ (ν - a) * D + ρ ^ 2) :
    a ^ 2 * (ν - a) / (a * (ν - a) + ν * q) * (c ^ 2 + n) ≤ c ^ 2 * a + 2 * c * ρ + D := by
  have hν : 0 < ν := ha.trans haν
  have hg : 0 < ν - a := sub_pos.2 haν
  have hS : 0 < a * (ν - a) + ν * q := by positivity
  rw [div_mul_eq_mul_div, div_le_iff₀ hS]
  have hn := mul_le_mul_of_nonneg_left h2 (sq_nonneg a)
  -- it is enough to show this after multiplication by `ν`, with `n` replaced by its bound
  suffices h : 0 ≤ a * ν ^ 2 * q * c ^ 2 + 2 * (a * (ν - a) + ν * q) * ν * c * ρ
      + (a * (ν - a) ^ 2 + ν ^ 2 * q) * D - a ^ 2 * ρ ^ 2 by
    refine le_of_mul_le_mul_left ?_ hν
    nlinarith
  rcases hq.eq_or_lt with rfl | hq'
  · have hρ : ρ = 0 := by
      have : a * ρ ^ 2 ≤ 0 := by linarith
      have : ρ ^ 2 ≤ 0 := by by_contra h; nlinarith [mul_pos ha (not_le.1 h)]
      exact pow_eq_zero_iff (two_ne_zero) |>.1 (le_antisymm this (sq_nonneg ρ))
    subst hρ
    have : 0 ≤ a * (ν - a) ^ 2 * D := by positivity
    linarith
  · have hK : 0 ≤ a * (ν - a) ^ 2 + ν ^ 2 * q := by positivity
    have hid : a * q * (a * ν ^ 2 * q * c ^ 2 + 2 * (a * (ν - a) + ν * q) * ν * c * ρ
        + (a * (ν - a) ^ 2 + ν ^ 2 * q) * D - a ^ 2 * ρ ^ 2)
        = (a * ν * q * c + (a * (ν - a) + ν * q) * ρ) ^ 2
          + (a * (ν - a) ^ 2 + ν ^ 2 * q) * (q * a * D - (a + q) * ρ ^ 2) := by ring
    have hpos : 0 ≤ a * q * (a * ν ^ 2 * q * c ^ 2 + 2 * (a * (ν - a) + ν * q) * ν * c * ρ
        + (a * (ν - a) ^ 2 + ν ^ 2 * q) * D - a ^ 2 * ρ ^ 2) := by
      rw [hid]
      exact add_nonneg (sq_nonneg _) (mul_nonneg hK (sub_nonneg.2 h1))
    exact nonneg_of_mul_nonneg_right hpos (by positivity)

/-- Temple's bound for a symmetric form `A ≥ 0`. `hcodim`: `A ≥ ν` on the kernel of one linear functional. `hres`: the residual of
`u`, as a functional, is at most `√q` in the norm of `A`. -/
theorem temple_form (A : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (hsymm : ∀ x y, A x y = A y x) (hpos : ∀ x, 0 ≤ A x x)
    {ν q : ℝ} (hq : 0 ≤ q) (ℓ : V →ₗ[ℝ] ℝ) (hcodim : ∀ x, ℓ x = 0 → ν * ‖x‖ ^ 2 ≤ A x x)
    {u : V} (hu : ‖u‖ = 1) (ha : 0 < A u u) (haν : A u u < ν)
    (hres : ∀ x, (A u x - A u u * inner ℝ u x) ^ 2 ≤ q * A x x) (x : V) :
    A u u ^ 2 * (ν - A u u) / (A u u * (ν - A u u) + ν * q) * ‖x‖ ^ 2 ≤ A x x := by
  obtain ⟨c, hc⟩ : ∃ c : ℝ, c = inner ℝ u x := ⟨_, rfl⟩
  obtain ⟨d, hd⟩ : ∃ d : V, d = x - c • u := ⟨_, rfl⟩
  have hx : x = c • u + d := by rw [hd]; abel
  have huu : inner ℝ u u = (1 : ℝ) := by rw [real_inner_self_eq_norm_sq, hu]; norm_num
  have hud : inner ℝ u d = (0 : ℝ) := by
    rw [hd, inner_sub_right, real_inner_smul_right, huu, ← hc]; ring
  -- norm and form of `α u + β d`
  have hnorm : ∀ α β : ℝ, ‖α • u + β • d‖ ^ 2 = α ^ 2 + β ^ 2 * ‖d‖ ^ 2 := fun α β => by
    rw [norm_add_sq_real, real_inner_smul_left, real_inner_smul_right, hud, norm_smul, norm_smul, hu]
    simp [mul_pow, sq_abs]
  have hform : ∀ α β : ℝ,
      A (α • u + β • d) (α • u + β • d) = α ^ 2 * A u u + 2 * α * β * A u d + β ^ 2 * A d d := fun α β => by
    simp only [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul, hsymm d u]
    ring
  have hν : 0 < ν := ha.trans haν
  -- the residual condition at `d - (ρ/a) u`
  have h1 : (A u u + q) * A u d ^ 2 ≤ q * A u u * A d d := by
    have h := hres ((-(A u d / A u u)) • u + (1 : ℝ) • d)
    rw [hform] at h
    simp only [map_add, map_smul, smul_eq_mul, inner_add_right, real_inner_smul_right, huu, hud] at h
    have e1 : (-(A u d / A u u) * A u u + 1 * A u d - A u u * (-(A u d / A u u) * 1 + 1 * 0)) ^ 2 = A u d ^ 2 := by
      field_simp; ring
    have e2 : q * ((-(A u d / A u u)) ^ 2 * A u u + 2 * -(A u d / A u u) * 1 * A u d + 1 ^ 2 * A d d)
        = q * (A u u * A d d - A u d ^ 2) / A u u := by field_simp; ring
    rw [e1, e2, le_div_iff₀ ha] at h
    linarith
  -- a vector of the plane in the kernel of `ℓ`
  have h2 : ν * (ν - A u u) * ‖d‖ ^ 2 ≤ (ν - A u u) * A d d + A u d ^ 2 := by
    have hg : 0 < ν - A u u := sub_pos.2 haν
    have hℓu : ℓ u ≠ 0 := fun h => by
      have := hcodim u h
      rw [hu] at this; linarith
    have h := hcodim ((-(ℓ d / ℓ u)) • u + (1 : ℝ) • d) (by simp [hℓu])
    rw [hform, hnorm] at h
    generalize -(ℓ d / ℓ u) = α at h
    nlinarith [sq_nonneg ((ν - A u u) * α - A u d)]
  have h := temple_scalar c ha haν hq (hpos d) h1 h2
  have e1 := hnorm c 1
  have e2 := hform c 1
  rw [one_smul, ← hx] at e1 e2
  rw [e1, e2]
  convert h using 1 <;> ring

/-- P5. `e₀` and `ρ` bound `H₀` below: everywhere, and on the kernel of one linear functional. `E` is the energy of the unit vector
`u` with the repulsion `s w`; `τ` bounds the residual: `⟨(H_s - E) u, x⟩² ≤ τ ⟨x, x / r12⟩`, which is Cauchy-Schwarz for
`τ = ∫ r12 |(H_s - E) u|²`. The bound holds for the full repulsion, on all of `V`. -/
theorem temple_weaker_repulsion (h w : V →ₗ[ℝ] V →ₗ[ℝ] ℝ)
    (hsymm : ∀ x y, h x y = h y x) (wsymm : ∀ x y, w x y = w y x) (wpos : ∀ x, 0 ≤ w x x)
    {s e₀ ρ τ E : ℝ} (hs : 0 < s) (hs1 : s ≤ 1) (hτ : 0 ≤ τ)
    (he₀ : ∀ x, e₀ * ‖x‖ ^ 2 ≤ h x x) (ℓ : V →ₗ[ℝ] ℝ) (hρ : ∀ x, ℓ x = 0 → ρ * ‖x‖ ^ 2 ≤ h x x)
    {u : V} (hu : ‖u‖ = 1) (hE : E = h u u + s * w u u) (h0 : e₀ < E) (h1 : E < ρ)
    (hres : ∀ x, (h u x + s * w u x - E * inner ℝ u x) ^ 2 ≤ τ * w x x) (x : V) (hx : ‖x‖ = 1) :
    e₀ + (E - e₀) ^ 2 * ((ρ - e₀) - (E - e₀)) / ((E - e₀) * ((ρ - e₀) - (E - e₀)) + (ρ - e₀) * (τ / s))
      ≤ h x x + w x x := by
  -- the form of `H_s - e₀`
  let A : V →ₗ[ℝ] V →ₗ[ℝ] ℝ := h + s • w - e₀ • (innerₗ V)
  have hA : ∀ x y, A x y = h x y + s * w x y - e₀ * inner ℝ x y := fun x y => by simp [A]
  have hAx : ∀ x, A x x = h x x + s * w x x - e₀ * ‖x‖ ^ 2 := fun x => by rw [hA, real_inner_self_eq_norm_sq]
  have hAu : A u u = E - e₀ := by rw [hAx, hu, hE]; ring
  have hsw : ∀ x, s * w x x ≤ A x x := fun x => by rw [hAx]; linarith [he₀ x]
  have key := temple_form A (fun x y => by rw [hA, hA, hsymm, wsymm, real_inner_comm])
    (fun x => (mul_nonneg hs.le (wpos x)).trans (hsw x)) (ν := ρ - e₀) (q := τ / s) (by positivity) ℓ
    (fun x hx => by rw [hAx]; nlinarith [hρ x hx, mul_nonneg hs.le (wpos x)]) hu
    (by rw [hAu]; linarith) (by rw [hAu]; linarith)
    (fun x => by
      have e : A u x - A u u * inner ℝ u x = h u x + s * w u x - E * inner ℝ u x := by rw [hAu, hA]; ring
      rw [e]
      refine (hres x).trans ?_
      rw [div_mul_eq_mul_div, le_div_iff₀ hs]
      nlinarith [mul_le_mul_of_nonneg_left (hsw x) hτ]) x
  rw [hAu, hAx, hx] at key
  have : s * w x x ≤ w x x := by nlinarith [wpos x]
  linarith

/-! ### The hypotheses can be met, with a residual that is not zero

`V = ℝ²`, `H₀ = diag(0, 3)`, `1/r12` replaced by the identity, `s = 1`, `u = (4/5, 3/5)`, `τ = 1296/625`. -/

/-- The form `p x₀ y₀ + r x₁ y₁` on the plane. -/
noncomputable def diagForm (p r : ℝ) :
    EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] ℝ :=
  LinearMap.mk₂ ℝ (fun x y => p * (x 0 * y 0) + r * (x 1 * y 1))
    (fun x y z => by simp; ring) (fun c x y => by simp; ring)
    (fun x y z => by simp; ring) (fun c x y => by simp; ring)

theorem temple_example : ∃ (h w : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] ℝ)
    (ℓ : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] ℝ) (u : EuclideanSpace ℝ (Fin 2)) (s e₀ ρ τ E : ℝ),
    (∀ x y, h x y = h y x) ∧ (∀ x y, w x y = w y x) ∧ (∀ x, 0 ≤ w x x) ∧ 0 < s ∧ s ≤ 1 ∧ 0 < τ ∧
    (∀ x, e₀ * ‖x‖ ^ 2 ≤ h x x) ∧ (∀ x, ℓ x = 0 → ρ * ‖x‖ ^ 2 ≤ h x x) ∧ ‖u‖ = 1 ∧
    E = h u u + s * w u u ∧ e₀ < E ∧ E < ρ ∧
    ∀ x, (h u x + s * w u x - E * inner ℝ u x) ^ 2 ≤ τ * w x x := by
  have hn : ∀ x : EuclideanSpace ℝ (Fin 2), ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 := fun x => by
    simp [EuclideanSpace.norm_sq_eq, Fin.sum_univ_two]
  refine ⟨diagForm 0 3, diagForm 1 1, (EuclideanSpace.proj (𝕜 := ℝ) (0 : Fin 2)).toLinearMap,
    !₂[4/5, 3/5], 1, 0, 3, 1296/625, 52/25, ?_, ?_, ?_, by norm_num, le_rfl, by norm_num, ?_, ?_, ?_, ?_,
    by norm_num, by norm_num, ?_⟩
  · intro x y; simp [diagForm]; ring
  · intro x y; simp [diagForm]; ring
  · intro x; simp [diagForm]; nlinarith [sq_nonneg (x 0), sq_nonneg (x 1)]
  · intro x; simp [diagForm]; nlinarith [sq_nonneg (x 1)]
  · intro x hx
    have hx' : x 0 = 0 := by simpa using hx
    rw [hn, hx']; simp [diagForm]; nlinarith
  · refine (pow_eq_one_iff_of_nonneg (norm_nonneg _) two_ne_zero).1 ?_
    rw [hn]; norm_num
  · norm_num [diagForm]
  · intro x
    have hi : ∀ a b : ℝ, inner ℝ a b = b * a := fun _ _ => rfl
    simp [diagForm, PiLp.inner_apply, Fin.sum_univ_two, hi]
    nlinarith [sq_nonneg (4 * x 0 + 3 * x 1)]

end H2Depth
