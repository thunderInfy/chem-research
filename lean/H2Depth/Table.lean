import H2Depth.Concave
import H2Depth.Chord
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# P8 of `notes/h2-well-depth.md`, with the table of its section 2

`table` holds the distances and the lower bounds printed there, rounded down to 9 digits. That they are lower bounds on the
energy of H2 is what the Python checkers prove. Here it is a hypothesis.
-/

namespace H2Depth

/-- For a list of two or more rows: the distances increase, the first is above 0, and `c` is at most every chord minimum.
A list with fewer than two rows has no chord, and then this is true for every `c`, also for `[(-1, 0)]`. So it says
something only with two rows or more; `le_of_chordsAbove` asks for two, and `table` has 21. -/
def ChordsAbove (c : ℚ) : List (ℚ × ℚ) → Prop
  | p :: q :: rest => 0 < p.1 ∧ p.1 < q.1 ∧ c ≤ chordMin p.1 p.2 q.1 q.2 ∧ ChordsAbove c (q :: rest)
  | _ => True

instance decidableChordsAbove (c : ℚ) : (l : List (ℚ × ℚ)) → Decidable (ChordsAbove c l)
  | [] => .isTrue trivial
  | [_] => .isTrue trivial
  | p :: q :: rest =>
    have := decidableChordsAbove c (q :: rest)
    inferInstanceAs (Decidable (0 < p.1 ∧ p.1 < q.1 ∧ c ≤ chordMin p.1 p.2 q.1 q.2 ∧ ChordsAbove c (q :: rest)))

/-- P8 between the first and the last distance, for every list. -/
theorem le_of_chordsAbove {E : ℝ → ℝ} (hE : ConcaveOn ℝ (Set.Ioi 0) fun R => R ^ 2 * E R) {c : ℚ} :
    ∀ (p q : ℚ × ℚ) (rest : List (ℚ × ℚ)), ChordsAbove c (p :: q :: rest) →
      (∀ x ∈ p :: q :: rest, (x.2 : ℝ) ≤ E x.1) →
      ∀ R : ℝ, (p.1 : ℝ) ≤ R → R ≤ ((q :: rest).getLast (List.cons_ne_nil _ _)).1 → (c : ℝ) ≤ E R := by
  intro p q rest
  induction rest generalizing p q with
  | nil =>
    intro h hL R h1 h2
    have hc : (c : ℝ) ≤ chordMin (p.1 : ℝ) p.2 q.1 q.2 := by
      rw [← chordMin_cast]; exact_mod_cast h.2.2.1
    exact hc.trans (chordMin_le hE (by exact_mod_cast h.1) (by exact_mod_cast h.2.1)
      (hL p (by simp)) (hL q (by simp)) h1 (by simpa using h2))
  | cons r rest ih =>
    intro h hL R h1 h2
    rcases le_total R q.1 with hR | hR
    · have hc : (c : ℝ) ≤ chordMin (p.1 : ℝ) p.2 q.1 q.2 := by
        rw [← chordMin_cast]; exact_mod_cast h.2.2.1
      exact hc.trans (chordMin_le hE (by exact_mod_cast h.1) (by exact_mod_cast h.2.1)
        (hL p (by simp)) (hL q (by simp)) h1 hR)
    · exact ih q r h.2.2.2 (fun x hx => hL x (List.mem_cons_of_mem _ hx)) R hR (by simpa using h2)

/-- Section 2: `(R, L)` with `L ≤ E₀(R)`. The first row comes from P3, the last one from P7. -/
def table : List (ℚ × ℚ) :=
  [(23/50, -729846537/10^9), (9/10, -1083717588/10^9), (6/5, -1164978765/10^9), (13/10, -1172388271/10^9),
   (27/20, -1174004669/10^9), (11/8, -1174387352/10^9), (7/5, -1174517191/10^9), (57/40, -1174414983/10^9),
   (29/20, -1174099870/10^9), (3/2, -1172900100/10^9), (8/5, -1168636230/10^9),
   (2, -1138243476/10^9), (3, -1093881923/10^9), (4, -1145324053/10^9), (5, -1163376296/10^9),
   (6, -1163544306/10^9), (7, -1154045233/10^9), (10, -1101177819/10^9), (16, -1062572751/10^9),
   (24, -1041680337/10^9), (33, -1171906897/10^9)]

/-- The arithmetic of the table, by reduction in the kernel. -/
theorem table_chordsAbove : ChordsAbove (-1174564753/10^9) table := by decide +kernel

/-- One unit more in the last digit is false: the constant is the best one with 9 digits that these chords give. -/
theorem table_sharp : ¬ ChordsAbove (-1174564752/10^9) table := by decide +kernel

/-- P8: the point bounds of the table and the two tail bounds give the bound for every `R > 0`. -/
theorem lower_bound_of_table {E : ℝ → ℝ} (hE : ConcaveOn ℝ (Set.Ioi 0) fun R => R ^ 2 * E R)
    (hpoints : ∀ x ∈ table, (x.2 : ℝ) ≤ E x.1)
    (hleft : ∀ R : ℝ, 0 < R → R ≤ 23/50 → -0.729846537 ≤ E R)
    (hright : ∀ R : ℝ, 33 ≤ R → -1.171906897 ≤ E R) :
    ∀ R : ℝ, 0 < R → -1.174564753 ≤ E R := by
  intro R hR
  rcases le_total R (23/50) with h1 | h1
  · linarith [hleft R hR h1]
  rcases le_total 33 R with h2 | h2
  · linarith [hright R h2]
  have h := le_of_chordsAbove hE _ _ _ table_chordsAbove hpoints R (by push_cast; linarith) (by simpa using h2)
  push_cast at h
  linarith

/-- The same for `energy`, where concavity is proved (P1), from the inequalities of P3 and P7 in place of the tail numbers.
`-2.903759580` is the bound for the helium atom. The 19 points between the ends stay hypotheses. -/
theorem lower_bound_of_energy {ι : Type*} [Nonempty ι] (t v : ι → ℝ)
    (hb : ∀ R : ℝ, 0 < R → BddBelow (Set.range fun i => t i / R ^ 2 + v i / R))
    (hpoints : ∀ x ∈ table.tail.dropLast, (x.2 : ℝ) ≤ energy t v x.1)
    (hP3 : ∀ R : ℝ, 0 < R → -2.903759580 + 1 / R ≤ energy t v R)
    (hP7 : ∀ R : ℝ, 0 < R → -1 - 5 / R - 9 * Real.pi ^ 2 / (4 * R ^ 2) ≤ energy t v R) :
    ∀ R : ℝ, 0 < R → -1.174564753 ≤ energy t v R := by
  have hleft : ∀ R : ℝ, 0 < R → R ≤ 23/50 → -0.729846537 ≤ energy t v R := by
    intro R hR h
    have h1 : 1 / (23/50 : ℝ) ≤ 1 / R := one_div_le_one_div_of_le hR h
    have h2 := hP3 R hR
    norm_num at h1 h2 ⊢
    linarith
  have hright : ∀ R : ℝ, 33 ≤ R → -1.171906897 ≤ energy t v R := by
    intro R h
    have hR : 0 < R := by linarith
    have hpi : Real.pi ^ 2 ≤ 3.14159265358979323847 ^ 2 :=
      pow_le_pow_left₀ Real.pi_pos.le Real.pi_lt_d20.le 2
    have h1 : 5 / R ≤ 5 / 33 := div_le_div_of_nonneg_left (by norm_num) (by norm_num) h
    have h2 : 9 * Real.pi ^ 2 / (4 * R ^ 2) ≤ 9 * 3.14159265358979323847 ^ 2 / (4 * 33 ^ 2) :=
      div_le_div₀ (by positivity) (by linarith) (by norm_num) (by nlinarith)
    have h3 := hP7 R hR
    norm_num at h1 h2 h3 ⊢
    linarith
  refine lower_bound_of_table (concaveOn_sq_mul_energy t v hb) ?_ hleft hright
  intro x hx
  have hsplit : table = (23/50, -729846537/10^9) :: (table.tail.dropLast ++ [(33, -1171906897/10^9)]) := by
    decide +kernel
  rw [hsplit, List.mem_cons, List.mem_append, List.mem_singleton] at hx
  rcases hx with rfl | hx | rfl
  · have := hleft (23/50) (by norm_num) le_rfl
    push_cast; norm_num at this ⊢; linarith
  · exact hpoints x hx
  · have := hright 33 le_rfl
    push_cast; norm_num at this ⊢; linarith

/-- The upper end of the interval for the well depth, `D_e = -1 - inf E`. -/
theorem depth_le {E : ℝ → ℝ} (h : ∀ R : ℝ, 0 < R → -1.174564753 ≤ E R) :
    -1 - (⨅ R : Set.Ioi (0 : ℝ), E R) ≤ 0.174564753 := by
  have : Nonempty (Set.Ioi (0 : ℝ)) := ⟨⟨1, by norm_num⟩⟩
  have := le_ciInf fun R : Set.Ioi (0 : ℝ) => h R R.2
  norm_num at this ⊢
  linarith

/-! ### The hypotheses can be met

`t a = a²`, `v a = 1 - 2a` for `a` in `ℝ` gives `energy = 1/R - 1`: two atoms that repel. It is not H2. It shows that the hypotheses
of `lower_bound_of_energy` do not contradict each other, and through its proof the same for `lower_bound_of_table`. -/

theorem example_term (a : ℝ) {R : ℝ} (hR : 0 < R) :
    a ^ 2 / R ^ 2 + (1 - 2 * a) / R = (1 / R - 1) + (a / R - 1) ^ 2 := by field_simp; ring

theorem example_bdd (R : ℝ) (hR : 0 < R) :
    BddBelow (Set.range fun a : ℝ => a ^ 2 / R ^ 2 + (1 - 2 * a) / R) := by
  refine ⟨1 / R - 1, ?_⟩
  rintro _ ⟨a, rfl⟩
  show 1 / R - 1 ≤ a ^ 2 / R ^ 2 + (1 - 2 * a) / R
  rw [example_term a hR]
  nlinarith [sq_nonneg (a / R - 1)]

theorem example_energy {R : ℝ} (hR : 0 < R) :
    energy (fun a : ℝ => a ^ 2) (fun a => 1 - 2 * a) R = 1 / R - 1 := by
  refine le_antisymm ?_ (le_ciInf fun a => ?_)
  · refine (ciInf_le (example_bdd R hR) R).trans (le_of_eq ?_)
    show R ^ 2 / R ^ 2 + (1 - 2 * R) / R = 1 / R - 1
    rw [example_term R hR, div_self hR.ne']; ring
  · show 1 / R - 1 ≤ a ^ 2 / R ^ 2 + (1 - 2 * a) / R
    rw [example_term a hR]
    nlinarith [sq_nonneg (a / R - 1)]

/-- Every hypothesis of `lower_bound_of_energy` holds for this family. -/
theorem example_hypotheses :
    (∀ R : ℝ, 0 < R → BddBelow (Set.range fun a : ℝ => a ^ 2 / R ^ 2 + (1 - 2 * a) / R)) ∧
    (∀ x ∈ table.tail.dropLast, (x.2 : ℝ) ≤ energy (fun a : ℝ => a ^ 2) (fun a => 1 - 2 * a) x.1) ∧
    (∀ R : ℝ, 0 < R → -2.903759580 + 1 / R ≤ energy (fun a : ℝ => a ^ 2) (fun a => 1 - 2 * a) R) ∧
    (∀ R : ℝ, 0 < R →
      -1 - 5 / R - 9 * Real.pi ^ 2 / (4 * R ^ 2) ≤ energy (fun a : ℝ => a ^ 2) (fun a => 1 - 2 * a) R) := by
  refine ⟨example_bdd, ?_, ?_, ?_⟩
  · have h : ∀ x ∈ table.tail.dropLast, 0 < x.1 ∧ x.2 ≤ 1 / x.1 - 1 := by decide +kernel
    intro x hx
    obtain ⟨h1, h2⟩ := h x hx
    rw [example_energy (by exact_mod_cast h1)]
    exact_mod_cast h2
  · intro R hR
    rw [example_energy hR]; norm_num; linarith
  · intro R hR
    rw [example_energy hR]
    have h1 : 0 < 5 / R := by positivity
    have h2 : 0 < 1 / R := by positivity
    have h3 : 0 ≤ 9 * Real.pi ^ 2 / (4 * R ^ 2) := by positivity
    linarith

end H2Depth
