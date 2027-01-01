import GapRoute.Curvature

/-!
# Lemma 7 of `notes/gap-route-general.md`: from blocks to the form, with a nonlocal potential

`V_nl = V₊ - V₋`, and each part is a finite sum of squares of functionals with real coefficients in `ℓ²`:

  `⟨f, V₊ f⟩ = ∑_c |∑_G p_c(G) f_G|²`,   `⟨f, V₋ f⟩ = ∑_d |∑_G m_d(G) f_G|²`.

`P h Pᵀ` has this form, for a real `P` with finitely many columns in `ℓ²` and a real symmetric `h = S Sᵀ - R Rᵀ`: take the columns of
`P S` and of `P R` (`nonlocal_eq_of_factor`). `f` is complex. A `V_nl` with a complex Hermitian matrix is not covered.
-/

namespace GapRoute

open Matrix Finset Filter Topology

variable {K Λ N ι γ δ : Type*} [NormedAddCommGroup K] [InnerProductSpace ℝ K] [Fintype N] [Fintype ι] [Fintype γ] [Fintype δ]

/-! ## The nonlocal form -/

/-- `⟨f, V_nl f⟩ = ∑_c |⟨p_c, f⟩|² - ∑_d |⟨m_d, f⟩|²`. -/
noncomputable def nonlocal (p : γ → Λ → ℝ) (m : δ → Λ → ℝ) (f : Λ → ℂ) : ℝ :=
  ∑ c, ‖∑' G, (p c G : ℂ) * f G‖ ^ 2 - ∑ d, ‖∑' G, (m d G : ℂ) * f G‖ ^ 2

/-- `Z = (1-η) V₊ - (1+ζ) V₋`, entry by entry. -/
def Zker (p : γ → Λ → ℝ) (m : δ → Λ → ℝ) (η ζ : ℝ) (G G' : Λ) : ℝ :=
  (1 - η) * ∑ c, p c G * p c G' - (1 + ζ) * ∑ d, m d G * m d G'

/-- `∑_c p_c p_cᵀ ≤ ρ` outside `P`: the norm of the block of `V₊` on the complement of `P` is at most `ρ`. It is stated on functions with
finite support. -/
def OuterNormLE [DecidableEq Λ] (p : γ → Λ → ℝ) (P : Finset Λ) (ρ : ℝ) : Prop :=
  ∀ R : Finset Λ, Disjoint P R → ∀ w : Λ → ℝ, ∑ c, (∑ G ∈ R, p c G * w G) ^ 2 ≤ ρ * ∑ G ∈ R, w G ^ 2

omit [Fintype γ] in
theorem summable_column {q : Λ → ℝ} (hq : Summable fun G => q G ^ 2) {f : Λ → ℂ} (hf : Summable fun G => ‖f G‖ ^ 2) :
    Summable fun G => (q G : ℂ) * f G := by
  refine Summable.of_norm_bounded ((hq.add hf).mul_left (1 / 2)) fun G => ?_
  rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, ← sq_abs (q G)]
  nlinarith [sq_nonneg (|q G| - ‖f G‖)]

omit [Fintype δ] in
theorem sum_mul_transpose {κ : Type*} [Fintype κ] (M : Matrix κ γ ℝ) (e : κ → κ → ℝ) :
    ∑ c, ∑ i, ∑ j, M i c * M j c * e i j = ∑ i, ∑ j, (M * Mᵀ) i j * e i j := by
  rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun j _ => ?_
  rw [Matrix.mul_apply, sum_mul]
  rfl

/-- The case of the programs. `P h Pᵀ` with real columns `P_i` in `ℓ²` and `h = S Sᵀ - R Rᵀ` is the form `nonlocal` of the columns of `P S`
and `P R`: with `a_i = ∑_G P_i(G) f_G` its value is `∑ h_ij Re(conj a_i * a_j)`. -/
theorem nonlocal_eq_of_factor {κ : Type*} [Fintype κ] {P : κ → Λ → ℝ} (hP : ∀ i, Summable fun G => P i G ^ 2) (S : Matrix κ γ ℝ)
    (R : Matrix κ δ ℝ) {f : Λ → ℂ} (hf : Summable fun G => ‖f G‖ ^ 2) :
    nonlocal (fun c G => ∑ i, P i G * S i c) (fun d G => ∑ i, P i G * R i d) f
      = ∑ i, ∑ j, (S * Sᵀ - R * Rᵀ) i j * (starRingEnd ℂ (∑' G, (P i G : ℂ) * f G) * ∑' G, (P j G : ℂ) * f G).re := by
  obtain ⟨a, ha⟩ : ∃ a : κ → ℂ, ∀ i, a i = ∑' G, (P i G : ℂ) * f G := ⟨_, fun _ => rfl⟩
  have h1 : ∀ s : κ → ℝ, ∑' G, ((∑ i, P i G * s i : ℝ) : ℂ) * f G = ∑ i, (s i : ℂ) * a i := fun s => by
    have : HasSum (fun G => ∑ i, (s i : ℂ) * ((P i G : ℂ) * f G)) (∑ i, (s i : ℂ) * a i) :=
      hasSum_sum fun i _ => by rw [ha]; exact (summable_column (hP i) hf).hasSum.mul_left _
    rw [← this.tsum_eq]
    refine tsum_congr fun G => ?_
    push_cast
    rw [sum_mul]
    exact sum_congr rfl fun i _ => by ring
  have h2 : ∀ s : κ → ℝ, ‖∑ i, (s i : ℂ) * a i‖ ^ 2 = ∑ i, ∑ j, s i * s j * (starRingEnd ℂ (a i) * a j).re := fun s => by
    have e1 : (∑ i, (s i : ℂ) * a i).re = ∑ i, s i * (a i).re := by simp
    have e2 : (∑ i, (s i : ℂ) * a i).im = ∑ i, s i * (a i).im := by simp
    rw [Complex.sq_norm, Complex.normSq_apply, e1, e2, sum_mul_sum, sum_mul_sum, ← sum_add_distrib]
    refine sum_congr rfl fun i _ => ?_
    rw [← sum_add_distrib]
    refine sum_congr rfl fun j _ => ?_
    simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im]
    ring
  simp only [nonlocal, h1, h2, ← ha, Matrix.sub_apply, sub_mul, sum_sub_distrib]
  rw [sum_mul_transpose S, sum_mul_transpose R]

/-! ## Lemma 7 at one point -/

/-- The data of Lemma 7 that belong to the cell. `b` bounds the norm of `v` on `Q`. -/
structure CellData [AddCommGroup Λ] [DecidableEq Λ] (v x : Λ → ℝ) (b XQ : ℝ) (J I : Finset Λ) : Prop where
  disjoint : Disjoint J I
  even : ∀ G, v (-G) = v G
  summable : Summable v
  norm_le : ∀ R : Finset Λ, Disjoint (J ∪ I) R → ∀ w : Λ → ℝ, -(b * ∑ G ∈ R, w G ^ 2) ≤ ∑ G ∈ R, ∑ G' ∈ R, v (G - G') * w G * w G'
  le_x : ∀ G, G ∉ J ∪ I → XQ ≤ x G

/-- The data of Lemma 7 that belong to one point `k`, which is a vertex in the application. `p` and `m` are the columns at `k`, and
`ρp`, `ρm` bound the norms of `V₊` and `V₋` on `Q`. `c` contains `α` and the remainder `r`. -/
structure PointData [AddCommGroup Λ] [DecidableEq Λ] (g : Λ → K) (v x : Λ → ℝ) (p : γ → Λ → ℝ) (m : δ → Λ → ℝ) (α b XQ : ℝ)
    (J I : Finset Λ) (T : Matrix J N ℝ) (X : Matrix I J ℝ) (k : K) (η ζ ρp ρm c a : ℝ) : Prop where
  le_kin : ∀ G, G ∉ J → x G ≤ ‖g G + k‖ ^ 2
  summable_p : ∀ c, Summable fun G => p c G ^ 2
  summable_m : ∀ d, Summable fun G => m d G ^ 2
  η_pos : 0 < η
  η_lt : η < 1
  ζ_pos : 0 < ζ
  norm_p : OuterNormLE p (J ∪ I) ρp
  norm_m : OuterNormLE m (J ∪ I) ρm
  c_eq : c = XQ - b - α - ((1 / η - 1) * ρp + (1 + 1 / ζ) * ρm)
  c_pos : 0 < c
  a_pos : 0 < a
  le_A : (AmatZ v x (Zker p m η ζ) α c J I - a • (1 : Matrix I I ℝ)).PosSemidef
  W_nonneg : (WmatZ g v x (Zker p m η ζ) α c a J I T X k).PosSemidef

/-- `∑ |v_G| ≤ b` is enough for the bound of `v` on `Q`. -/
theorem CellData.of_sum_le [AddCommGroup Λ] [DecidableEq Λ] {v x : Λ → ℝ} {b XQ : ℝ} {J I : Finset Λ} (hJI : Disjoint J I)
    (hv : ∀ G, v (-G) = v G) (hs : Summable v) (hb : ∑' G, |v G| ≤ b) (hx : ∀ G, G ∉ J ∪ I → XQ ≤ x G) : CellData v x b XQ J I :=
  ⟨hJI, hv, hs, fun R _ w => potential_ge hv hs hb R w, hx⟩

omit [Fintype δ] in
theorem sum_sq_columns (q : γ → Λ → ℝ) (P : Finset Λ) (u : Λ → ℝ) :
    ∑ c, (∑ G ∈ P, q c G * u G) ^ 2 = ∑ G ∈ P, ∑ G' ∈ P, (∑ c, q c G * q c G') * u G * u G' := by
  simp only [sq, sum_mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun G _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun G' _ => ?_
  rw [sum_mul, sum_mul]
  exact sum_congr rfl fun c _ => by ring

/-- The form of `Z` on finitely many coordinates. -/
theorem Zker_form (p : γ → Λ → ℝ) (m : δ → Λ → ℝ) (η ζ : ℝ) (P : Finset Λ) (u : Λ → ℝ) :
    ∑ G ∈ P, ∑ G' ∈ P, Zker p m η ζ G G' * u G * u G'
      = (1 - η) * ∑ c, (∑ G ∈ P, p c G * u G) ^ 2 - (1 + ζ) * ∑ d, (∑ G ∈ P, m d G * u G) ^ 2 := by
  rw [sum_sq_columns p, sum_sq_columns m]
  simp only [mul_sum, ← sum_sub_distrib]
  refine sum_congr rfl fun G _ => sum_congr rfl fun G' _ => ?_
  simp only [Zker]
  ring

/-- Step (1) of the proof: `V_nl ≥ Z` on `P` and `≥ -r` outside, for real functions on the finite set `S`. -/
theorem nonlocal_split [DecidableEq Λ] {p : γ → Λ → ℝ} {m : δ → Λ → ℝ} {η ζ ρp ρm : ℝ} (hη : 0 < η) (hη1 : η < 1) (hζ : 0 < ζ)
    {P S : Finset Λ} (hp : OuterNormLE p P ρp) (hm : OuterNormLE m P ρm) (hS : P ⊆ S) (f : Λ → ℝ) :
    ∑ G ∈ P, ∑ G' ∈ P, Zker p m η ζ G G' * f G * f G' - ((1 / η - 1) * ρp + (1 + 1 / ζ) * ρm) * ∑ G ∈ S \ P, f G ^ 2
      ≤ ∑ c, (∑ G ∈ S, p c G * f G) ^ 2 - ∑ d, (∑ G ∈ S, m d G * f G) ^ 2 := by
  have h1 : ∀ y z : ℝ, (1 - η) * y ^ 2 - (1 / η - 1) * z ^ 2 ≤ (y + z) ^ 2 := fun y z => by
    have e : (y + z) ^ 2 - ((1 - η) * y ^ 2 - (1 / η - 1) * z ^ 2) = (η * y + z) ^ 2 / η := by
      field_simp
      ring
    linarith [div_nonneg (sq_nonneg (η * y + z)) hη.le]
  have h2 : ∀ y z : ℝ, (y + z) ^ 2 ≤ (1 + ζ) * y ^ 2 + (1 + 1 / ζ) * z ^ 2 := fun y z => by
    have e : (1 + ζ) * y ^ 2 + (1 + 1 / ζ) * z ^ 2 - (y + z) ^ 2 = (ζ * y - z) ^ 2 / ζ := by
      field_simp
      ring
    linarith [div_nonneg (sq_nonneg (ζ * y - z)) hζ.le]
  have hsum : ∀ q : Λ → ℝ, ∑ G ∈ S, q G * f G = ∑ G ∈ P, q G * f G + ∑ G ∈ S \ P, q G * f G := fun q => by
    rw [add_comm, sum_sdiff hS]
  have h3 := sum_le_sum fun c (_ : c ∈ (Finset.univ : Finset γ)) => h1 (∑ G ∈ P, p c G * f G) (∑ G ∈ S \ P, p c G * f G)
  have h4 := sum_le_sum fun d (_ : d ∈ (Finset.univ : Finset δ)) => h2 (∑ G ∈ P, m d G * f G) (∑ G ∈ S \ P, m d G * f G)
  simp only [sum_sub_distrib, sum_add_distrib, ← mul_sum, ← hsum] at h3 h4
  have h5 := mul_le_mul_of_nonneg_left (hp (S \ P) disjoint_sdiff f) (sub_nonneg.2 ((one_le_div hη).2 hη1.le))
  have h6 := mul_le_mul_of_nonneg_left (hm (S \ P) disjoint_sdiff f) (by positivity : (0 : ℝ) ≤ 1 + 1 / ζ)
  rw [Zker_form]
  linarith

omit [InnerProductSpace ℝ K] in
/-- **Lemma 7 at one point, without min-max.** If `W ≥ 0` at `k`, then `⟨f, H(k) f⟩ ≥ α |f|²` for every complex `f` of the form domain
with `Tᵀ f_J = 0`. `Q` is the whole complement of `J ∪ I` and may be infinite. -/
theorem form_ge_of_Wnl_nonneg [AddCommGroup Λ] [DecidableEq Λ] {g : Λ → K} {v x : Λ → ℝ} {p : γ → Λ → ℝ} {m : δ → Λ → ℝ}
    {α b XQ : ℝ} {J I : Finset Λ} (h : CellData v x b XQ J I) {T : Matrix J N ℝ} {X : Matrix I J ℝ} {k : K} {η ζ ρp ρm c a : ℝ}
    (hk : PointData g v x p m α b XQ J I T X k η ζ ρp ρm c a) {f : Λ → ℂ} (hdom : InDomain g k f)
    (hf : ∀ n, ∑ j : J, (T j n : ℂ) * f j = 0) : α * ∑' G, ‖f G‖ ^ 2 ≤ form g v k f + nonlocal p m f := by
  have hre : Tᵀ *ᵥ (fun j : J => (f j).re) = 0 := by
    funext n
    have := congrArg Complex.re (hf n)
    simpa [mulVec, dotProduct] using this
  have him : Tᵀ *ᵥ (fun j : J => (f j).im) = 0 := by
    funext n
    have := congrArg Complex.im (hf n)
    simpa [mulVec, dotProduct] using this
  have hzs : ∀ G G', Zker p m η ζ G G' = Zker p m η ζ G' G := fun G G' => by
    simp only [Zker, mul_comm]
  -- the inequality for a real function on a finite set
  have hreal : ∀ S : Finset Λ, J ∪ I ⊆ S → ∀ u : Λ → ℝ, Tᵀ *ᵥ (fun j : J => u j) = 0 →
      0 ≤ ∑ G ∈ S, (‖g G + k‖ ^ 2 - α) * u G ^ 2 + ∑ G ∈ S, ∑ G' ∈ S, v (G - G') * u G * u G'
        + (∑ c, (∑ G ∈ S, p c G * u G) ^ 2 - ∑ d, (∑ G ∈ S, m d G * u G) ^ 2) := fun S hS u hu => by
    have h1 := finite_form_core h.disjoint h.even h.summable hzs h.norm_le h.le_x hk.c_eq hk.c_pos hk.a_pos hk.le_A hk.le_kin
      hk.W_nonneg hS hu
    have h2 := nonlocal_split hk.η_pos hk.η_lt hk.ζ_pos hk.norm_p hk.norm_m hS u
    linarith
  have hsq : ∀ (S : Finset Λ) (q : Λ → ℝ),
      ‖∑ G ∈ S, (q G : ℂ) * f G‖ ^ 2 = (∑ G ∈ S, q G * (f G).re) ^ 2 + (∑ G ∈ S, q G * (f G).im) ^ 2 := fun S q => by
    have e1 : (∑ G ∈ S, (q G : ℂ) * f G).re = ∑ G ∈ S, q G * (f G).re := by simp
    have e2 : (∑ G ∈ S, (q G : ℂ) * f G).im = ∑ G ∈ S, q G * (f G).im := by simp
    rw [Complex.sq_norm, Complex.normSq_apply, e1, e2]
    ring
  have hfin : ∀ S : Finset Λ, J ∪ I ⊆ S → 0 ≤ ∑ G ∈ S, (‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 - α * ‖f G‖ ^ 2)
      + ∑ q ∈ S ×ˢ S, v (q.1 - q.2) * (starRingEnd ℂ (f q.1) * f q.2).re
      + (∑ c, ‖∑ G ∈ S, (p c G : ℂ) * f G‖ ^ 2 - ∑ d, ‖∑ G ∈ S, (m d G : ℂ) * f G‖ ^ 2) := fun S hS => by
    have h1 := hreal S hS (fun G => (f G).re) hre
    have h2 := hreal S hS (fun G => (f G).im) him
    have e1 : ∑ G ∈ S, (‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 - α * ‖f G‖ ^ 2)
        = ∑ G ∈ S, (‖g G + k‖ ^ 2 - α) * (f G).re ^ 2 + ∑ G ∈ S, (‖g G + k‖ ^ 2 - α) * (f G).im ^ 2 := by
      rw [← sum_add_distrib]
      refine sum_congr rfl fun G _ => ?_
      rw [Complex.sq_norm, Complex.normSq_apply]
      ring
    have e2 : ∑ q ∈ S ×ˢ S, v (q.1 - q.2) * (starRingEnd ℂ (f q.1) * f q.2).re
        = ∑ G ∈ S, ∑ G' ∈ S, v (G - G') * (f G).re * (f G').re + ∑ G ∈ S, ∑ G' ∈ S, v (G - G') * (f G).im * (f G').im := by
      rw [sum_product, ← sum_add_distrib]
      refine sum_congr rfl fun G _ => ?_
      rw [← sum_add_distrib]
      refine sum_congr rfl fun G' _ => ?_
      simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im]
      ring
    simp only [hsq, sum_add_distrib]
    rw [e1, e2]
    linarith
  have l1 : Tendsto (fun S : Finset Λ => ∑ G ∈ S, (‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 - α * ‖f G‖ ^ 2)) atTop
      (𝓝 (∑' G, ‖g G + k‖ ^ 2 * ‖f G‖ ^ 2 - α * ∑' G, ‖f G‖ ^ 2)) :=
    hdom.2.hasSum.sub (hdom.1.hasSum.mul_left α)
  have l2 := (summable_potential h.summable hdom.1).hasSum.comp tendsto_product_self
  have l3 : Tendsto (fun S : Finset Λ => ∑ c, ‖∑ G ∈ S, (p c G : ℂ) * f G‖ ^ 2 - ∑ d, ‖∑ G ∈ S, (m d G : ℂ) * f G‖ ^ 2) atTop
      (𝓝 (nonlocal p m f)) :=
    (tendsto_finset_sum _ fun c _ => ((summable_column (hk.summable_p c) hdom.1).hasSum.norm).pow 2).sub
      (tendsto_finset_sum _ fun d _ => ((summable_column (hk.summable_m d) hdom.1).hasSum.norm).pow 2)
  have := ge_of_tendsto ((l1.add l2).add l3) ((eventually_ge_atTop (J ∪ I)).mono fun S hS => hfin S hS)
  rw [form]
  linarith

/-! ## Lemmas 6' and 7 together -/

/-- **Lemmas 6' and 7 together, without min-max.** `J`, `I` and `T` are fixed for the cell, everything else may differ between its
vertices `q i`. `p` and `m` are the columns as functions of `k`. The raised level `α = β' + (1 + C₂/2) L` stands in `A`, in `W` and in
`c`. The bound on the second derivative is asked only for this `f`. -/
theorem form_ge_on_cell_nonlocal [AddCommGroup Λ] [DecidableEq Λ] {g : Λ → K} {v x : Λ → ℝ} {p : K → γ → Λ → ℝ} {m : K → δ → Λ → ℝ}
    {β' C₂ L b XQ : ℝ} {J I : Finset Λ} (h : CellData v x b XQ J I) (hC : 0 ≤ C₂) {T : Matrix J N ℝ} {q : ι → K}
    {X : ι → Matrix I J ℝ} {η ζ ρp ρm c a : ι → ℝ}
    (hq : ∀ i, PointData g v x (p (q i)) (m (q i)) (β' + (1 + C₂ / 2) * L) b XQ J I T (X i) (q i) (η i) (ζ i) (ρp i) (ρm i) (c i) (a i))
    {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) (hL : variance t q ≤ L) {f : Λ → ℂ} (hdom : InDomain g (mean t q) f)
    (hf : ∀ n, ∑ j : J, (T j n : ℂ) * f j = 0)
    (hcurv : CurvatureLE (fun k => nonlocal (p k) (m k) f) (convexHull ℝ (Set.range q)) (C₂ * ∑' G, ‖f G‖ ^ 2)) :
    β' * ∑' G, ‖f G‖ ^ 2 ≤ form g v (mean t q) f + nonlocal (p (mean t q)) (m (mean t q)) f :=
  form_ge_of_curvature (V := fun k f => nonlocal (p k) (m k) f) (𝒯 := {f}) hC (fun f' hf' _ => by rw [hf']; exact hcurv)
    (fun f' hf' hd i => by rw [hf'] at hd ⊢; exact form_ge_of_Wnl_nonneg h (hq i) (hd.of_point _) hf) ht0 ht hL rfl hdom

/-- **The same, with the count of dimensions.** With `n` columns in `T`, at every `k` of the cell every space of functions in the form
domain of dimension above `n` contains some `f ≠ 0` with `⟨f, H(k) f⟩ ≥ β' |f|²`. -/
theorem exists_form_ge_nonlocal [AddCommGroup Λ] [DecidableEq Λ] {g : Λ → K} {v x : Λ → ℝ} {p : K → γ → Λ → ℝ} {m : K → δ → Λ → ℝ}
    {β' C₂ L b XQ : ℝ} {J I : Finset Λ} (h : CellData v x b XQ J I) (hC : 0 ≤ C₂) {T : Matrix J N ℝ} {q : ι → K}
    {X : ι → Matrix I J ℝ} {η ζ ρp ρm c a : ι → ℝ}
    (hq : ∀ i, PointData g v x (p (q i)) (m (q i)) (β' + (1 + C₂ / 2) * L) b XQ J I T (X i) (q i) (η i) (ζ i) (ρp i) (ρm i) (c i) (a i))
    (hcurv : ∀ f, InDomain g 0 f → (∀ n, ∑ j : J, (T j n : ℂ) * f j = 0) →
      CurvatureLE (fun k => nonlocal (p k) (m k) f) (convexHull ℝ (Set.range q)) (C₂ * ∑' G, ‖f G‖ ^ 2))
    {t : ι → ℝ} (ht0 : ∀ i, 0 ≤ t i) (ht : ∑ i, t i = 1) (hL : variance t q ≤ L)
    (U : Submodule ℂ (Λ → ℂ)) (hU : ∀ f ∈ U, InDomain g 0 f) (hdim : Fintype.card N < Module.finrank ℂ U) :
    ∃ f ∈ U, f ≠ 0 ∧ β' * ∑' G, ‖f G‖ ^ 2 ≤ form g v (mean t q) f + nonlocal (p (mean t q)) (m (mean t q)) f := by
  obtain ⟨f, hfU, hf0, hf⟩ := exists_mem_ne_zero_of_card_lt T U hdim
  exact ⟨f, hfU, hf0, form_ge_on_cell_nonlocal h hC hq ht0 ht hL ((hU f hfU).of_point _) hf (hcurv f (hU f hfU) hf)⟩

end GapRoute
