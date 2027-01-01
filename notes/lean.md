# The first argument in Lean: the well depth of H2

*The second argument, the algebra behind the gap bounds for helium and argon crystals, is [further down](#the-second-argument-in-lean-the-algebra-of-the-gap-route).*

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

*A reading by another program.* On 30 December 2026 a language model of another family than the one used to write the proofs read seven of the files (GroundState, Helium, Trial, TwoElectrons, Concave, Hydrogen, Table), without our notes and without building them. It wrote out in words what `ground_state_lower_bound`, `ground_state_lower_bound_of_points` and `E₀_eq_energy` say, and found no error in the three statements and no place where a default value of Lean (an integral that does not converge is 0, so is an infimum without a lower bound) makes them true for nothing. It recomputed the 20 intervals of the table in fractions; the least value, near R = 1.4089, is −1.1745647529. It did not read Density, Scaling, Localise and Chord. Its points: the bound depends on the helium bound and the 19 points; "ground-state energy" is meant within the model, with fixed nuclei; and `ChordsAbove` is true for a list of fewer than two rows, which the comment there did not say and now does. This is not a check by a person.

## Build and cost

    cd lean
    export MATHLIB_CACHE_DIR=$PWD/../cache/mathlib
    lake exe cache get $(grep -rhoP '^import \KMathlib\S*' H2Depth GapRoute | sort -u)
    lake build --wfail
    lake env lean CheckAxioms.lean

Lean 4.30.0-rc1 and Mathlib v4.30.0-rc1 are pinned, the commit in `lake-manifest.json`. Measured on 30 December 2026 on two cores of a shared machine. The first row and those for memory and disk are from before P3 and H¹ were added, in a fresh clone, at load about 12; the H¹ files import a little more of Mathlib. The time of our own files and of the axiom check is from now, with our build directory deleted first, at load 13 to 25. All of it is for `H2Depth`; the gap route has its own numbers [below](#what-it-took):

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

In the pinned Mathlib we found integration by parts and Lax-Milgram. A search by name found no Sobolev space, weak derivative, Hardy inequality, min-max principle or spectral theorem for unbounded operators; that is no proof of absence. (Until 1 January 2027 this said that there is no unbounded self-adjoint operator. That was wrong: `LinearPMap` has the adjoint of a densely defined operator and `IsSelfAdjoint`.) There is a Sobolev inequality for C¹ functions, which we did not need. For the step to H¹ we used Mathlib's smooth bump functions and convolutions (derivative, integral, convergence almost everywhere), Fatou's lemma, dominated convergence, and that a sequence converging in L² has a subsequence converging almost everywhere. The way around is that of P5: forms on a space of functions, no spectrum.

**Judgement.** The abstract steps are cheap, and P5 gained a proof that asks for less. P7 went through with the note's constants and cost less than we had estimated; `hydrogen` can be used again. P3 and the scaling went the same way: a change of variables, and no new analysis. The step to H¹ needed new analysis, but only standard tools, and `hydrogen` took the place of Hardy's inequality. The conclusion is now one about E₀(R), and both hypotheses are numbers from a checker. What Lean adds is that nothing is lost between those numbers and the bound on the whole half line; the numbers themselves carry the physics, and Lean does not check them. Next: the separator, or P5 for the real H_s, which would bring the 15 points closer. Not the integrals: that is another project, with the certificates checked in Lean too.

**CI.** `.github/workflows/lean.yml` is a workflow of its own, run when `lean/`, `h2-well-depth.md`, `gap-route.md`, `gap-route-general.md` or the workflow file itself changes. It installs the pinned toolchain, takes Mathlib from a cache keyed by the manifest and the toolchain, runs `lake build --wfail` (a `sorry` is a warning, so it fails) and then `lake env lean CheckAxioms.lean`. The latter looks at every constant our files declare, not at a list, and fails on any axiom but the three above and on a file that nothing imports. Since 1 January 2027 it does so for both folders, `H2Depth` and `GapRoute`. GitHub has run that version: success on main (run 53182816834, 313 and 104 theorems looked at), and success with Lemmas 6′ and 7 added (run 53188029046, 313 and 191 theorems). Both took Mathlib from the cache; the jobs took 1 min 56 s and 2 min 17 s. Tested here on a scratch copy: it passes on our files, and names each of a `sorry`, an axiom of our own, a `native_decide` and a file not imported. It ran on GitHub on 30 December 2026, before P3 and H¹ were added (run 52809496823): success, with an empty cache, 2 min 11 s for the job, of which 29 s for `lake build`, and 143 theorems looked at. Mathlib was then saved in the cache. `tools/check.py` stays without Lean, but `tests/test_lean_table.py`, part of it, compares the table and the constants in Lean with the note and fails if a digit or a row differs.

# The second argument in Lean: the algebra of the gap route

The bounds for helium and argon crystals rest on [`gap-route.md`](gap-route.md). `lean/GapRoute/` treats the part of it that is linear algebra and convexity: Lemma 6, the step from points to all k, its version for a potential with projectors (Lemmas 6′ and 7), and Lemma 2. **No gap and no energy is proved in Lean.** Line numbers below are those of `gap-route.md` on 1 January 2027. Gap proofs checked in Lean exist: Wang and Yang, [arXiv 2612.27284](https://arxiv.org/abs/2612.27284), for models with a fixed cutoff; [`prior-art-gap-route.md`](prior-art-gap-route.md) compares.

## The statements

Names are in the namespace `GapRoute`. K is a real inner product space (k lives there), Λ a commutative group (the indices G), g: Λ → K any map, v: Λ → ℝ even and summable. J and I are disjoint finite sets in Λ, P = J ∪ I, and Q is everything else, infinite when Λ is. "M ≥ 0" for a matrix is Mathlib's `PosSemidef`.

| theorem | Lean statement | lines | what it leaves out |
|---|---|---|---|
| `two_eliminations` | F is any real inner product space (the block Q), q a function on F with q(w) ≥ c\|w\|², c > 0; C₁, C₂ linear maps from the coordinates on J and I to F (the coupling), E₁₁, E₂₁, E₂₂ matrices whose form is at least \|C₁x + C₂y\|². A = A₀ − E₂₂/c symmetric with A ≥ a > 0, B = B₀ − E₂₁/c, X any matrix. If D₀ − E₁₁/c + ½TTᵀ − (XᵀB + BᵀX − XᵀAX) − (‖B − AX‖_F²/a)·1 ≥ 0, then for x with Tᵀx = 0, every y and every w: x·D₀x + 2y·B₀x + y·A₀y + 2⟨w, C₁x + C₂y⟩ + q(w) ≥ 0 | 126, 128 | F is not assumed complete and no minimiser over it is used |
| `form_ge_of_W_nonneg` | E, A, B and W(k) as in the note, defined from v, g, x_G, β, c, T and X. x_G ≤ \|G+k\|² off J, x_G ≥ X_Q on Q, Σ\|v_G\| ≤ b (over all G; the note leaves out G = 0, where its v is 0), c = X_Q − b − β > 0, A ≥ a > 0, W(k) ≥ 0. Then for every complex f with Σ\|f_G\|² and Σ\|G+k\|²\|f_G\|² finite and Tᵀf_J = 0: Σ\|G+k\|²\|f_G\|² + Σ_{G,G'} v_{G−G'} Re(f̄_G f_{G'}) ≥ β Σ\|f_G\|² | 116–128 | that this form is the one of H(k), and min-max |
| `exists_form_ge` | Same hypotheses, T with n columns. Every space of such f (no condition on f_J) of dimension > n contains f ≠ 0 with form ≥ β\|f\|² | 126, 128 | that this is λ_{n+1}(H(k)) ≥ β: the definition of the levels by min-max |
| `le_norm_add_sq` | If x ≤ \|G\|² + 2⟨G, k_i⟩ for all i and k is a convex combination of the k_i, then x + \|k\|² ≤ \|G+k\|² | 114 | nothing |
| `variance_center`, `variance_pairs` | For weights with sum 1 and mean k: Σt_i\|k_i − c\|² = Σt_i\|k_i − k\|² + \|k − c\|², and Σt_i\|k_i − k\|² = ½Σt_it_j\|k_i − k_j\|² | 130 | nothing |
| `variance_le_of_dist_le` | p points at distances ≤ ℓ, t_i ≥ 0: Σt_i\|k_i − k\|² ≤ ½ℓ²(1 − 1/p) | 130 | nothing |
| `variance_le_tetrahedron`, `variance_le_prism` | Four points: ≤ (3/8)ℓ². A triangle with edges ≤ ℓ times an interval of length ≤ h: ≤ ℓ²/3 + (h/2)², with h = π/(cm_z) in the note | 132 | that the cells of the mesh have these edges |
| `variance_le_of_ball` | All k_i in the ball (c, R): Σt_i\|k_i − k\|² ≤ R² | not in the note | – |
| `variance_prod` | Points a_i + b_j with weights t_is_j: the variances add | 132 | – |
| `W_convex` | W(Σt_ik_i) = Σt_iW(k_i) − (Σt_i\|k_i − k\|²)·1 | 130 | nothing |
| `W_nonneg_of_vertices` | If W(k_i) − L·1 ≥ 0 at all i and Σt_i\|k_i − k\|² ≤ L, then W(k) ≥ 0 | 130 | that the cells fill the wedge (132) |
| `form_ge_on_cell` | The two steps together: blocks at the vertices of one cell give the inequality of `form_ge_of_W_nonneg` at every k of the cell | 116–130 | the same as the two rows |
| `lehmann_sum` | H a symmetric operator defined on a subspace of a real inner product space; u₁…u_m orthonormal eigenvectors with values λ_i, m ≤ n, and ⟨z,Hz⟩ ≥ β\|z\|² for z in the domain orthogonal to all u_i; y₁…y_n orthonormal in the domain, D = Yᵀ(β−H)Y positive definite. (λ_i < β is not needed.) Then m = n and Σλ_i ≥ Tr YᵀHY − Tr[D⁻¹ YᵀH(1−YYᵀ)HY] | 41–51 | the spectral theorem: that the levels below β have such eigenvectors, and that λ_{n+1} ≥ β gives m ≤ n and the inequality on the complement; complex vectors |

The names of all theorems are in `lean/GapRoute.lean`. No `sorry`, no `native_decide`, no axiom of our own: for each the build prints `propext`, `Classical.choice`, `Quot.sound`. **We found no gap in the paper proofs of these steps, and every constant came out as in the note.**

**Can the hypotheses hold together?** An inequality is worth nothing if they cannot. For each group there is an instance in Lean.
- `elimination_example`, for `form_ge_on_cell` and so for the rows above it: Λ = ℤ, v = 1/16 at ±1 and 0 elsewhere, J = {0}, I = {±1}, Q all other integers, one functional, β = 1/4, and the cell with vertices ±1/4, loss L = 1/16. All hypotheses hold with one set of data for every k of the cell, and some f ≠ 0 satisfies the condition. That f vanishes on J.
- `lehmann_example`, for `lehmann_sum`: H = diag(0, 2) in the plane, β = 1, y = (4/5, 3/5). The residual is not zero.

They are small and say nothing about a crystal. What could make a statement empty: c ≤ 0 or a ≤ 0 (excluded by the instance), a sum that does not converge and is 0 in Lean by convention (excluded by hypotheses on v and f, from which convergence of every series is proved), and a T so large that Tᵀx = 0 only for x = 0. The last is no error, as `exists_form_ge` counts the columns of T. `lehmann_sum` is stated for an operator on a subspace, with no completeness and no closedness; it is not true for an empty reason there, as the instance shows, but a reader should see that the spectral facts are hypotheses.

## Lemmas 6′ and 7: a nonlocal potential

Argon has projectors that depend on k. Its proof uses Lemmas 6′ and 7 of [`gap-route-general.md`](gap-route-general.md); line numbers in this section are those of that note on 1 January 2027. They are in `Curvature.lean`, `Nonlocal.lean` and `NonlocalExamples.lean`. **We found no gap in the two paper proofs, and every constant came out as in the note.**

**The abstraction for V_nl.** Two finite families of real columns in ℓ²(Λ) for each k: p_c(k, ·) and m_d(k, ·). The form is

    ⟨f, V_nl(k)f⟩ = Σ_c |Σ_G p_c(k,G) f_G|² − Σ_d |Σ_G m_d(k,G) f_G|²,

so V₊ = Σ_c p_cp_cᵀ and V₋ = Σ_d m_dm_dᵀ. This contains PhPᵀ for a real P with finitely many columns in ℓ² and a real symmetric h: write h₊ = SSᵀ, h₋ = RRᵀ and take the columns of PS and PR. The program for argon does this, with S from Cholesky and no h₋ (`gap_lemma7.py`). Its columns are real (`rows` in `gap_model.py`): the factor (−i)^l is common to a column and h joins no two l, so it cancels in PhP\*. For atoms at ±τ the sum over the two atoms is real too, with the columns cos(G·τ)p and sin(G·τ)p. f stays complex: for a real kernel the form of f is that of Re f plus that of Im f, and T is real, so both parts satisfy the condition. A V_nl whose matrix is complex Hermitian and not real, which the note allows, is not covered.

| theorem | Lean statement | lines | what it leaves out |
|---|---|---|---|
| `mean_ge_of_concave` | φ a real function on K, φ − C\|k\|² concave on the convex hull of the k_i. Then φ(k) ≥ Σt_iφ(k_i) − C·Σt_i\|k_i − k\|² for k = Σt_ik_i | 84 | nothing |
| `concaveOn_of_curvature` | `CurvatureLE φ D M`: φ is continuous on D, and inside every segment k + tξ of D, \|ξ\| = 1, φ has a second derivative in t, at most M. If D is convex, then φ − ½M\|k\|² is concave on D, ends included | 82, 84 | nothing |
| `form_ge_of_curvature` | **Lemma 6′.** 𝒯 a set of functions, V(k, f) any real number for each k and f. For f ∈ 𝒯 ∩ 𝒟 let V(·, f) satisfy `CurvatureLE` on the cell with M = C₂\|f\|². If the form at every k_i is ≥ (β′ + (1 + C₂/2)L)\|f\|² on 𝒯 ∩ 𝒟, then at k it is ≥ β′\|f\|² there | 82, 84 | min-max; that V(k, f) is ⟨f,V_nl(k)f⟩; C₂ itself |
| `form_ge_of_Wnl_nonneg` | **Lemma 7 at one point.** Z, r, c = X_Q − b − α − r, E, A, B, W as in the note (91–97), with numbers ρ₊, ρ₋ that bound V₊ and V₋ on Q. If A ≥ a > 0 and W ≥ 0 at k_i, then ⟨f,H(k_i)f⟩ ≥ α\|f\|² for every complex f ∈ 𝒟 with Tᵀf_J = 0. Q is the whole infinite complement | 90–101 | that this form is that of H(k_i) |
| `form_ge_on_cell_nonlocal` | **The two together.** One J, I, T for the cell; X, a, c, η, ζ, ρ± for each vertex; α = β′ + (1 + C₂/2)L in A, in W and in c. W ≥ 0 at every vertex gives ⟨f,H(k)f⟩ ≥ β′\|f\|² at every k of the cell | 94–101 | as in the two rows above |
| `nonlocal_eq_of_factor` | For real columns P_i in ℓ² and h = SSᵀ − RRᵀ, the form above with the columns of PS and PR is Σ_{i,j} h_ij Re(conj⟨P_i,f⟩⟨P_j,f⟩), the form of PhPᵀ | 52, 90 | complex columns |
| `exists_form_ge_nonlocal` | Same hypotheses, T with n columns. At every k of the cell, every space of f ∈ 𝒟 of dimension > n contains f ≠ 0 with form ≥ β′\|f\|² | 84, 99 | that this is λ_{n+1}(H(k)) ≥ β′: min-max |
| `no_common_subspace` | Free waves on ℤ, 0 < a < ½, L = a², β′ = 1 + 2a: at k = ±a the form is ≥ (β′ + L)\|f\|² on a space of codimension 2, another one at each end, and at k = 0 it is < β′\|f\|² for f ≠ 0 on a space of dimension 3 | 104 | that so λ₃(0) < β′: min-max |

**An instance with V_nl ≠ 0 that depends on k** (`nonlocal_example`): Λ = ℤ, v, J = {0}, I = {±1}, T and the cell ±1/4 as in `elimination_example`, one column of each sign: p(k) = ¼ at 0 and k/4 at 2, m(k) = ¼ at 1 and k/4 at −2. So both join P to Q. ⟨f,V_nl(k)f⟩ = (\|f₀ + kf₂\|² − \|f₁ + kf₋₂\|²)/16 has second derivative at most \|f\|²/8 = C₂\|f\|², with equality for f = e₂, which satisfies the condition f₀ = 0. With L = 1/16 and β′ = 47/256, α = 1/4; η = ½, ζ = 1, ρ± = 1/16, r = 3/16, X_Q = 3, b = 1/8, c = 39/16, a = 1/16, X = 0. At both vertices A = diag(1/8, 1/4) − 1/624 > a and W = 7/32. Lean proves that all hypotheses hold with these numbers, and that the form of V_nl for f = e₂ is not zero at a vertex and has another value at k = 0.

**Where Lean and the note differ.**
- In the note b ≥ ‖v_QQ‖. `CellData` asks for less: the form of v is ≥ −b\|w\|² for w on finite sets in Q. Σ\|v_G\| ≤ b is enough (`CellData.of_sum_le`), and that is what the program uses. v is summable in Lean, bounded in the note.
- x_G ≤ \|G+k_i\|² is asked for G outside J and for each vertex with the same x; A and the block of Q are all that use it.
- ρ± are any bounds of V± on Q, and c is *equal* to X_Q − b − α − r with r from them. So larger ρ± are allowed, and a smaller c is not, except through a larger ρ±, b or a smaller X_Q.
- V₊ and V₋ are any sums of squares. They need not be the positive and negative part of V_nl; the proof in the note does not need that either.
- The conclusion is the bound of the form, and the count of dimensions in `exists_form_ge_nonlocal`. λ_{n+1} does not occur.
- The program for argon (`gap_lemma7.py`) does not follow the note to the letter: it checks that one matrix on P is positive and takes X = A⁻¹B without computing it, allows a smaller c, and passes from v to nearby potentials by Weyl's inequality. Those steps have their proofs in [`GAP.md`](../experiments/gaproute_bands/GAP.md), not in Lean.

## How the proofs go

*Two eliminations.* As in the note, but nothing is minimised and A is not inverted. Q is removed by the square c|w + (C₁x + C₂y)/c|² ≥ 0, true for every w. For I put y = u − Xx; what is left is a|u|² + 2u·(B − AX)x, at least −‖B − AX‖_F²|x|²/a by another square. *Infinite Q.* The inequality is proved on every finite set of indices that contains P, with the block of Q there bounded below by X_Q − b − β. Then the set grows; the series converge for f in the form domain, and the inequality passes to the limit. So the whole complement is covered, and the finite sets are not in the statement. Complex f: real and imaginary part separately, as v and T are real.

*Lemma 6′.* Lean follows the note. On a segment, φ(k + tξ) − ½C₂\|k + tξ\|²\|f\|² has a second derivative ≤ 0 inside, so by Mathlib's criterion it is concave there, and by continuity up to the ends; `CurvatureLE` asks for no derivative at the ends. Jensen's inequality gives the loss ½C₂L, and the kinetic term gives L by an identity (`form_mean`).

*Lemma 7.* V₊ and V₋ are split by the two squares of the note on a finite set of indices (`nonlocal_split`). What is left is the situation of Lemma 6 with Z added to the block of P and X_Q lowered by r, so both lemmas use one proof of the two eliminations (`finite_form_core`; Z = 0 and r = 0 give Lemma 6). Then the set grows, and the finitely many sums over columns converge.

*Lemma 2.* The note inverts X\*ΛX and uses D⁻¹ ≥ (X\*ΛX)⁻¹. Lean does not need that (`trace_inv_mul_ge`): with s the i-th row of a_iX and y such that Xy is the i-th unit vector, s·D⁻¹s ≥ 2s·y − y·Dy ≥ a_i, and the sum over i is the trace. The inequality is the note's, constant included. The vectors are real in Lean. H(k) has a real matrix, so it maps real vectors to real ones and has real eigenvectors, and the y_j may be taken real as well if U is; that the real operator has the same levels is on paper.

## What stays on paper

An error in any of these would not show in Lean.
- **The certificates.** That for helium and argon the matrices A and W(k_i) are as positive as asked, with v, E, T, X, the rounding and the lists J, I, Q. The Python checkers do this. Lean sees no number of a crystal.
- **From the form to the levels.** `exists_form_ge` gives a vector with form ≥ β in every (n+1)-dimensional space of the form domain. That then λ_{n+1}(H(k)) ≥ β is the min-max principle, line 126. The pinned Mathlib has it for the largest and least eigenvalue only, as far as we could find. With it goes that H(k) is self-adjoint with compact resolvent and that `form` is its form.
- **For Lemma 2**, the spectral theorem: eigenvectors for the levels below β, and H ≥ β on their complement.
- **The mesh.** That the cells fill the wedge and have the edges stated (line 132, Freudenthal's subdivision), that the wedges fill the zone (Lemmas 3–5).
- **The energies.** Lemma 1 and Theorems A and B (lines 72–86), with the bound on the residual, the traces and the means over k.
- **Argon.** Lemmas 6′ and 7 are in Lean, what goes into them is not: the bound C₂ on the second derivative and the error e of the polynomials ([`gap-route-projectors.md`](gap-route-projectors.md)), the bounds ρ± on Q, the blocks at the corners, the bounds in `GAP.md` that the program uses beyond the note, and that V_nl of the model is a sum of squares of real columns as above. `form_ge_on_cell` does not apply to argon, as with V_nl the matrices A and B depend on k; `form_ge_on_cell_nonlocal` is the one meant for it.
- **A complex V_nl.** The note allows any Hermitian PhP\*. Lean has real columns only. That covers one atom at the origin and atoms at ±τ; for a crystal without such a centre the statement would have to be extended.
- **The physics.** The model itself: density functional, pseudopotential, lattice.

## What it took

Measured on 1 January 2027 on the same shared machine, load 5 to 11, with Lemmas 6′ and 7 included, with our build directory deleted and Mathlib's files in place:

| | |
|---|---|
| `lake build --wfail`, both folders | 4 min 19 s; 7 min 5 s of processor time |
| slowest file of `GapRoute` | `PlaneWave`, 69 s, with other files building beside it |
| `CheckAxioms.lean` | 17 s; 313 theorems in `H2Depth` and 191 in `GapRoute` looked at, helper lemmas included |
| lines in `GapRoute` | 1963 with the instances, comments and the list of names |
| disk, `lean/.lake` | 3.9 GB, nearly all Mathlib |

The axiom check was also run with a file in `GapRoute` that nothing imports, and refused it by name.
