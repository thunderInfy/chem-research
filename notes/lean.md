# The first argument in Lean: the well depth of H2

`lean/` proves in Lean 4 the short steps of [`h2-well-depth.md`](h2-well-depth.md), section 1: P1 (concavity), P2 (chords), P3 (small distances, from a bound for the helium atom), P5 (Temple's bound with a weaker repulsion), P7 (the bound at large distance) and P8 (the whole half line). P3, P7 and the scaling in P1 are proved for smooth functions of compact support, and the result is then carried to all of H¹. **The last theorem is about the ground-state energy E₀(R), the infimum of the energy over the unit functions in H¹: given two hypotheses, E₀(R) ≥ −1.174564753 for every R > 0.** **The well depth itself is not proved in Lean.** The energy is an integral over functions, not an operator or its spectrum. The bound for helium and the bounds at the 19 inner distances are hypotheses. They come from the Python checkers, whose proofs are on paper.

## What is proved

E stands for E₀(R); names are in the namespace `H2Depth`. No `sorry`, no `native_decide`, no axiom of our own: for all 37 theorems listed in `lean/H2Depth.lean` the build prints `propext`, `Classical.choice`, `Quot.sound`, the axioms of Lean itself.

| step | theorem | statement | difference from the note |
|---|---|---|---|
| P1 | `concaveOn_iInf_affine`, `concaveOn_sq_mul_energy` | inf (t + Rv) over any nonempty family of real pairs (t, v) is concave on (0, ∞) if finite at every R > 0. So R² E(R) is concave for E(R) = inf (t/R² + v/R) | In the note the family is t = ⟨φ,Tφ⟩, v = ⟨φ,Vφ⟩ over unit φ in H¹. For C¹ functions of compact support the scaling and finiteness are in Lean, and the infimum over them is E₀(R), see below |
| P2 | `chord_le`, `chordMin_isLeast` | If R² E(R) is concave, L₁ ≤ E(R₁), L₂ ≤ E(R₂), 0 < R₁ < R₂, then E(R) ≥ A/R² + B/R on [R₁, R₂]. The note's rule gives the least value of the right side there, in both cases | None. The estimate of the loss is left out |
| P8 | `lower_bound_of_table` | R² E(R) concave, E ≥ the 21 numbers of the table in section 2, E ≥ −0.729846537 on (0, 0.46], E ≥ −1.171906897 on [33, ∞) ⇒ **E(R) ≥ −1.174564753 for every R > 0** | The printed 9 digits suffice; the Python checker uses longer fractions |
| P8 | `lower_bound_of_energy` | The same for E = inf (t/R² + v/R), concavity now proved, from 19 points and the inequalities E ≥ −2.903759580 + 1/R (P3) and E ≥ −1 − 5/R − 9π²/(4R²) (P7). The two end numbers are derived, with Mathlib's bound for π | P3 and P7 are hypotheses here. For C¹ functions of compact support both are proved below |
| end | `depth_le` | then −1 − inf E ≤ 0.174564753 | The lower end, 0.174473699, is not treated |

The table's arithmetic is in exact fractions, done by the kernel (`table_chordsAbove`, `decide +kernel`). `table_sharp`: −1.174564752 fails, so these chords give no better number with 9 digits. `tests/test_lean_table.py` compares the table in Lean with the note's: equal. It failed when the note got three more distances (1.375, 1.425, 1.5), as it should; the table and the constant here were then brought up to date, and no proof had to change.

**P7, the bound at large distance [proven in Lean for the functions named here].** φ and ψ are real C¹ functions with compact support on ℝ³ and on ℝ³ × ℝ³, e is a unit vector, the nuclei sit at ∓(D/2)e, λ ≥ 0 multiplies every Coulomb term, and 0 < w < D/2. All integrals are Lebesgue's, and those with 1/r are proved to be finite.

| theorem | statement |
|---|---|
| `hydrogen` | λ ∫ φ²/\|x−a\| ≤ ½∫\|∇φ\|² + (λ²/2) ∫φ², for every point a |
| `one_electron` | ½∫\|∇φ\|² − λ∫φ²(1/r_A + 1/r_B) ≥ −(λ²/2 + λ/(D/2−w) + π²/(32w²)) ∫φ². With λ = 1, D = R this is the note's bound for e(R) |
| `two_electrons` | kinetic energy + λ∫Vψ² ≥ −(λ² + 2λ/(D/2−w) + π²/(16w²) − λ/D) ∫ψ², V with the repulsion and 1/D |
| `large_distance` | λ = 1, D = R, w = R/6: energy ≥ (−1 − 5/R − 9π²/(4R²)) ∫ψ² for every R > 0 |
| `trial_large_distance`, `trial_bddBelow` | The same for `energy` of P1, with t and v the kinetic and Coulomb energy at distance 1 of unit functions ψ: `hP7` and `hb` of `lower_bound_of_energy` are now theorems for this family |
| `trial_from_33` | This energy is ≥ −1.171906897 for all R ≥ 33, which is above −1.174564753 |

The constants are the note's; nothing was weakened. Differences from the note:
- *The functions.* The note has H¹, Lean has C¹ with compact support. That both infima are the same is now in Lean too: `E₀_eq_energy`, below.
- *The scaling.* Lean uses the form t/R² + v/R with the nuclei at distance 1, and proves P7 for it directly. That its infimum is that of the energy with the nuclei at distance R is now also in Lean: `energy_eq_iInf`, below. `large_distance` has the nuclei at R and needs no scaling.
- *The angle.* The note's θ is linear with corners. Lean takes a C¹ angle with slope at most π/(4w′), w′ < w, and lets w′ go to w.
- *Hydrogen* is not looked up. It is the square |∇φ + λφF|² ≥ 0 and an integration by parts, with F = (x−a)/√(|x−a|²+ε²); then ε → 0 by Fatou's lemma.
- Real functions, no symmetry under exchange, no spin. A bound for all of them holds for those with a symmetry. Complex functions and spin: on paper, below.

**P3 and the scaling [proven in Lean for the functions named here].** `Trial` is the set of real C¹ functions ψ on ℝ³ × ℝ³ with compact support and ∫ψ² = 1. No symmetry is asked for. The energy of H2 is `h2Energy e R ψ` = kinetic energy + ∫Vψ², with the nuclei at ∓(R/2)e and 1/R in V. Nothing is scaled in this definition.

    HeliumBound E :  for every ψ in Trial,  E ≤ kinetic energy + ∫ (−2/|x| − 2/|y| + 1/|x−y|) ψ²

This is a statement about helium alone: charge 2, nucleus at 0, no R and no factor.

| theorem | statement |
|---|---|
| `kinetic_moved`, `integral_potential_moved` | Let s > 0, c in ℝ³ and χ(x, y) = s³ψ(sx + c, sy + c). Then χ is in `Trial`, its kinetic energy is s² times that of ψ, and a Coulomb term with its nucleus at a becomes s times the one with its nucleus at sa + c. The repulsion gets the factor s |
| `h2Energy_move`, `energy_eq_iInf` | P1's scaling: t/R² + v/R is the energy at distance R of the dilated function, and inf (t/R² + v/R) = inf `h2Energy e R` over `Trial`, for every R > 0 |
| `small_distance` | P3: `HeliumBound E` ⇒ inf (t/R² + v/R) ≥ E + 1/R for every R > 0 and every number E |
| `lower_bound_of_trial` | **`HeliumBound (−2.903759580)` and the 19 inner points ⇒ inf (t/R² + v/R) ≥ −1.174564753 for every R > 0** |
| `lower_bound_of_h2Energy` | The same in terms of `h2Energy` alone, in the hypotheses and in the conclusion |
| `heliumBound_neg_four` | `HeliumBound (−4)`, with no hypothesis. So `HeliumBound` is not contradictory in itself. It does not show that −2.903759580 is right |

*Route.* Translation and dilation are one change of variables on ℝ³ × ℝ³ (`integral_comp_move`), from Mathlib's rule for the Haar measure in dimension 6. P3 uses it twice, with s = 1/R and c at each nucleus. No constant was weakened.

**From smooth functions to H¹ [proven in Lean].** The definitions, word for word from `GroundState.lean` (E3 is ℝ³, `MemLp _ 2` means in L², `∞` smooth, `fderiv ℝ φ p (v, 0)` the derivative of φ at p when the first electron moves along v):

    structure H1 where
      ψ : E3 × E3 → ℝ
      g₁ : E3 × E3 → E3
      g₂ : E3 × E3 → E3
      memLp : MemLp ψ 2
      memLp₁ : MemLp g₁ 2
      memLp₂ : MemLp g₂ 2
      weak₁ : ∀ φ : E3 × E3 → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∀ v : E3,
        ∫ p, ψ p * fderiv ℝ φ p (v, 0) = -∫ p, inner ℝ (g₁ p) v * φ p
      weak₂ : ∀ φ : E3 × E3 → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → ∀ v : E3,
        ∫ p, ψ p * fderiv ℝ φ p (0, v) = -∫ p, inner ℝ (g₂ p) v * φ p

    noncomputable def H1.energy (e : E3) (R : ℝ) (u : H1) : ℝ :=
      1 / 2 * ((∫ p, ‖u.g₁ p‖ ^ 2) + ∫ p, ‖u.g₂ p‖ ^ 2) + ∫ p, coulomb e R p * u.ψ p ^ 2

    def UnitH1 : Type := {u : H1 // ∫ p, u.ψ p ^ 2 = 1}

    noncomputable def E₀ (e : E3) (R : ℝ) : ℝ := ⨅ u : UnitH1, u.1.energy e R

An element of `H1` is a function together with its weak gradients. They are unique up to a set of measure zero, a standard fact that is not proved in Lean and not used.

| theorem | statement |
|---|---|
| `exists_near` | Density. If u and its weak derivative G are in L², then for every ε > 0 there is a C¹ function v of compact support with ∫\|v−u\|² < ε and ∫\|∇v−G\|² < ε. On any real space of finite dimension |
| `CoulombLike.weak`, with `coulombLike₁`, `coulombLike₂` | For u in H¹ and d the distance of an electron from a nucleus or from the other electron: ∫u²/d is finite and ≤ ½∫\|∇u\|² + ½∫u² |
| `CoulombLike.tendsto` | ∫v_n²/d → ∫u²/d if v_n → u and ∇v_n → G in L² |
| `energy_le_H1` | The infimum over `Trial` is a lower bound for the energy of every unit function in H¹, for every R > 0 |
| `H1_bddBelow`, `Nonempty UnitH1` | The infimum E₀(R) is over a nonempty set of numbers that is bounded below. Otherwise Lean's infimum could be 0 without meaning |
| `E₀_eq_energy` | **E₀(R) = inf (t/R² + v/R) over `Trial`, for every R > 0** |
| `ground_state_lower_bound` | **`HeliumBound (−2.903759580)` and the 19 inner points ⇒ E₀(R) ≥ −1.174564753 for every R > 0.** The hypotheses are those of `lower_bound_of_trial`, unchanged |
| `ground_state_lower_bound_of_points` | The same with the 19 bounds stated for E₀(R), as the checkers have them |

*Route.* Density: cut off a smoothed function; smoothing does not increase the L² norm. Coulomb terms: `hydrogen` with λ = 1 for one electron, integrated over the other, then Fatou's lemma along a sequence. Applied to v_n − u it gives the convergence. So Hardy's inequality is not needed. No constant was weakened.

*Complex functions, spin and exchange [on paper].* `H1` has real functions without spin.
- Complex: let ψ = a + ib with a, b real in H¹. Then |∇ψ|² = |∇a|² + |∇b|² and |ψ|² = a² + b², and V is real. So the energy of ψ is that of a plus that of b, at least E₀(R)(∫a² + ∫b²) = E₀(R)∫|ψ|².
- Spin: the energy does not act on spin. A function with spin has four components, and its energy is the sum of theirs. So it is at least E₀(R) times its squared norm.
- Antisymmetry under exchange makes the set smaller, and an infimum over a smaller set is not lower. That it is not higher either is P4 of the note. The lower bound does not need it.

**The two hypotheses left, and where they come from.** Each is a printed number of a checker. That the checker's statement implies the Lean one is on paper.

| hypothesis | checker | certificate, in `src/chemcert/twoel/certificates/` |
|---|---|---|
| `HeliumBound (−2.903759580)` | `he_check.py` | `he-2.json` |
| the 15 points R = 0.9, 1.2, 1.3, 1.35, 1.375, 1.4, 1.425, 1.45, 1.5, 1.6, 2, 3, 4, 5, 6 | `h2_check.py` (P5) | `h2-depth-R0.9.json` to `h2-depth-R6.json` |
| the 4 points R = 7, 10, 16, 24 | `h2plus_check.py` (P6) | `h2plus-depth-R7.json` to `h2plus-depth-R24.json` |

`h2_depth_check.py` with `h2-depth.json` runs them all.

*Helium [on paper].* [`two-electron-helium.md`](two-electron-helium.md) bounds the bottom E of the spectrum of H on all of L²(ℝ⁶). Its count of the levels below −5/2 uses no symmetry, so this E is not one for symmetric functions only. H is self-adjoint and bounded below, and its form domain is H¹(ℝ⁶), since the Coulomb terms are form bounded with bound 0 (Hardy, as in P0). So ⟨ψ,Hψ⟩ ≥ E for every unit ψ in H¹.
A function in `Trial` is one of these: its derivatives are continuous with compact support, so they are its weak derivatives and lie in L². Its energy form is the expression in `HeliumBound`. The number is the checker's lower end, rounded down. Hence `HeliumBound (−2.903759580)` for all of `Trial`; neither |ψ| nor symmetrising is needed.

*The 19 points [on paper].* The same argument with P0: the checkers bound E₀(R), the infimum over H¹, and `Trial` lies in the unit functions of H¹. The checkers fix one direction of the axis, Lean has any unit vector e; a rotation of both electrons takes one to the other. For P5 the step from the symmetric functions to all is P4. That a bound for E₀(R) is one for `Trial` is now in Lean, which is why `ground_state_lower_bound_of_points` can take the points for E₀.

**P5, `temple_weaker_repulsion`.** V is a real inner product space, h and w symmetric bilinear forms on it, w ≥ 0, 0 < s ≤ 1, τ ≥ 0. Let h(x,x) ≥ e₀|x|² on V and h(x,x) ≥ ρ|x|² on the kernel of one linear functional; u a unit vector, E = h(u,u) + s w(u,u), e₀ < E < ρ; and (h(u,x) + s w(u,x) − E⟨u,x⟩)² ≤ τ w(x,x) for all x. Then for every unit vector x

    h(x,x) + w(x,x) ≥ e₀ + a²(ν−a)/(a(ν−a) + ντ/s),    a = E − e₀, ν = ρ − e₀.

The task was the bounded or finite-dimensional case; this is more general, as V need not be complete and nothing is assumed bounded. Differences from the note:
- *Another proof.* It looks only at the plane through u and x: no spectral theorem, no inverse, and no eigenvalue is needed or shown to exist.
- Real functions only. The condition on the second min-max value becomes one on the kernel of a functional; the note's version (at most one dimension below ρ) implies it, on paper.
- τ enters by the inequality above, which follows from τ = ∫ r₁₂ |(H_s − E)u|² by Cauchy-Schwarz, on paper.
- The conclusion is about unit vectors of V. That it bounds inf spec H for V = H¹ ∩ S needs P0 and P4, on paper.

**The hypotheses can be met.** `example_hypotheses`: t = a², v = 1 − 2a, a real, gives E = 1/R − 1 and satisfies those of `lower_bound_of_energy`. It is not H2 and only shows that they are consistent. `temple_example`: a case of P5 in the plane, with a nonzero residual. For P7: `Nonempty Trial` gives a unit function ψ from a smooth bump, its sections in x are functions φ, and `trial_example` gives e, λ, w and D. For `lower_bound_of_trial` and `ground_state_lower_bound` we show no such thing: their two hypotheses are statements about helium and H2 themselves. We hold them to be true because of the checkers; Lean does not know it.

**Still taken on trust:** that the infimum over H¹, now in Lean, is the bottom of the spectrum of the Hamiltonian, and that complex values and spin do not lower it (P0 and the argument above); the bound for helium, with Temple's inequality, the separator and the integrals behind it; the bounds at the 19 inner distances, with P4, P6, the use of P5 for the real H_s, the energies of H2+, the count of levels behind ρ and all integrals; the step from what the checkers bound to the two hypotheses, as above. An error there would not show in Lean. No person outside the team has read the Lean statements.

## Build and cost

    cd lean
    export MATHLIB_CACHE_DIR=$PWD/../cache/mathlib
    lake exe cache get $(grep -rhoP '^import \KMathlib\S*' H2Depth | sort -u)
    lake build --wfail
    lake env lean CheckAxioms.lean

Lean 4.30.0-rc1 and Mathlib v4.30.0-rc1 are pinned, the commit in `lake-manifest.json`. Measured on 30 December 2026 on two cores of a shared machine. The first row and those for memory and disk are from before P3 and H¹ were added, in a fresh clone, at load about 12; the H¹ files import a little more of Mathlib. The time of our own files and of the axiom check is from now, with our build directory deleted first, at load 13 to 25:

| | |
|---|---|
| once: Mathlib's source and its compiled files, only what we import (3336 files) | 4 min 0 s |
| **our own files, from nothing** | **5 min 20 s**, 232 CPU s. Before H¹: 5 min 5 s, 138 CPU s, at lower load |
| the axioms of all 313 theorems in our files, those Lean makes itself included, `CheckAxioms.lean` | 27 s, 7 CPU s |
| memory | 3.95 GB in the largest process, mapped files of Mathlib included |
| disk | 3.8 GB in `lean/.lake`, 0.2 GB in `cache/`, not in git; the toolchain was installed already |
| lines | 2368: P1 54, P2 148, P7 701, P8 171, P5 170, the scaling 139, P3 137, density 371, H¹ and E₀ 388, axioms 89 |
| work | about half an hour of one AI agent for the first four files; P7 less than half an hour more, with the test and the workflow made in the same time. P3 and the scaling: not timed. H¹: about half an hour |

**What the rest would cost [our estimates].** Hours are of an AI agent. They assume that analysis goes several times slower per line than the algebra here, and can be wrong by a factor of 3.

| piece | needs | lines | hours |
|---|---|---|---|
| P5, the inequality | done | 170 | – |
| P5 for the real H_s | forms as integrals; Cauchy-Schwarz with weight r₁₂. Our u has no compact support; H¹ is there now | 300–600 | 1–2 |
| P7 | done for C¹ functions of compact support; the estimate was 400–800 lines and 1–3 hours | 700 | under 0.5 |
| P3 and the scaling | done for C¹ functions of compact support, given the bound for helium | 276 | – |
| from C¹ functions to H¹ | done; the estimate was 300–800 lines and 1–3 hours | 759 | about 0.5 |
| separator and count, given hydrogen | k_A, k_B ≥ −1/4 on the kernel of one functional each ⇒ h ≥ −1/2 in one parity: algebra. The count for two electrons needs forms on a product space | 200–500 | 0.5–2 |
| second level of hydrogen, for the separator | −Δ/4 − 1/r ≥ −1/4 off the ground state: angular decomposition or a factorisation on R³ | 600–1500 | 2–6 |

In the pinned Mathlib we found integration by parts and Lax-Milgram. A search by name found no Sobolev space, weak derivative, Hardy inequality, min-max principle or unbounded self-adjoint operator; that is no proof of absence. There is a Sobolev inequality for C¹ functions, which we did not need. For the step to H¹ we used Mathlib's smooth bump functions and convolutions (derivative, integral, convergence almost everywhere), Fatou's lemma, dominated convergence, and that a sequence converging in L² has a subsequence converging almost everywhere. The way around is that of P5: forms on a space of functions, no spectrum.

**Judgement.** The abstract steps are cheap, and P5 gained a proof that asks for less. P7 went through with the note's constants and cost less than we had estimated; `hydrogen` can be used again. P3 and the scaling went the same way: a change of variables, and no new analysis. The step to H¹ needed new analysis, but only standard tools, and `hydrogen` took the place of Hardy's inequality. The conclusion is now one about E₀(R), and both hypotheses are numbers from a checker. What Lean adds is that nothing is lost between those numbers and the bound on the whole half line; the numbers themselves carry the physics, and Lean does not check them. Next: the separator, or P5 for the real H_s, which would bring the 15 points closer. Not the integrals: that is another project, with the certificates checked in Lean too.

**CI.** `.github/workflows/lean.yml` is a workflow of its own, run when `lean/`, `h2-well-depth.md` or the workflow file itself changes. It installs the pinned toolchain, takes Mathlib from a cache keyed by the manifest and the toolchain, runs `lake build --wfail` (a `sorry` is a warning, so it fails) and then `lake env lean CheckAxioms.lean`. The latter looks at every constant our files declare, not at a list, and fails on any axiom but the three above and on a file that nothing imports. Tested here on a scratch copy: it passes on our files, and names each of a `sorry`, an axiom of our own, a `native_decide` and a file not imported. It ran on GitHub on 30 December 2026, before P3 and H¹ were added (run 52809496823): success, with an empty cache, 2 min 11 s for the job, of which 29 s for `lake build`, and 143 theorems looked at. Mathlib was then saved in the cache. A run that starts from that cache we have not seen. `tools/check.py` stays without Lean, but `tests/test_lean_table.py`, part of it, compares the table and the constants in Lean with the note and fails if a digit or a row differs.
