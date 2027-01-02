# The headline results as theorems

One mathematical statement for each headline result on molecules and crystals, written to be attacked without opening our code.
What the programs print, and what to trust in them, is in [`claims.md`](claims.md). This note says what is mathematically true if the proofs and programs are right.

**How to read it**

- Every interval stands on a line that begins with a tag, such as (T1). `tests/test_theorems.py` compares each tagged line with the record named below it. The line numbers in the citations are those of the day of writing (31 December 2026); the test looks for the number in the file, not at the line.
- The tagged lines are the claims. Their decimals are exact rational numbers, the ends of the proved interval rounded outwards. Values in the text marked "about" or [float] are diagnostics and carry no claim.
- Ha is the hartree, Ry the rydberg, 1 Ha = 2 Ry exactly, lengths are in bohr. Nuclei are fixed points everywhere, and there is no relativity.
- Status of an ingredient: **[paper]** proved on paper in the section named; **[program]** an inequality between explicit numbers, checked by the program named in exact or ball arithmetic; **[Lean]** a theorem of the project `lean/`, by name; **[literature]** used from a book or paper.
- "Inputs" are numbers that define the model. "Proof parameters" are numbers that a reader may change without changing the statement, such as trial functions and k-grids: a bad choice gives a wide interval or none.
- The trial functions are in the certificates named, not here. So the inequalities marked [program] cannot be recomputed from this note alone; what they say, and what follows from them, can be checked from it.
- None of the paper proofs has been refereed by a person outside the team. A language model of another vendor (OpenAI, gpt-6.3-astra) was given an earlier version of this note alone and asked to refute it; statements were made sharper after its report, and no interval changed because of it. (T1) was replaced afterwards by a narrower interval (G11), which that reader did not see. Sections 10 to 12 were added after that reading; who read their proofs and programs is said there.

| | result | tags |
|---|---|---|
| 1 | [H2 at R = 1.4](#1-ground-state-of-h2-at-one-distance) | T1 |
| 2 | [well depth of H2](#2-well-depth-of-h2) | T2 |
| 3 | [bond length of H2](#3-where-the-energy-of-h2-is-lowest) | T3 |
| 4 | [He and Li⁺](#4-two-electron-atoms) | T4a to T4d |
| 5 | [levels of H2⁺ and HeH²⁺](#5-one-electron-and-two-nuclei) | T5a to T5f |
| 6 | [HeH⁺, and He + H⁺ → HeH⁺](#6-heh-and-he--h--heh) | T6a, T6b |
| 7 | [fcc helium](#7-fcc-helium) | T7a to T7c |
| 8 | [hcp helium](#8-hcp-helium) | T8a, T8b |
| 9 | [hcp against fcc](#9-hcp-against-fcc) | T9a to T9c |
| 10 | [the gap route](#10-the-gap-route-both-crystals-in-narrow-intervals) | T10a to T10c |
| 11 | [fcc argon, a model with projectors](#11-fcc-argon-by-the-gap-route) | T11a to T11d |
| 12 | [the minimiser: density, gap, pairs at each k](#12-the-minimiser-density-gap-and-pairs-at-each-k) | T12a to T12c |
| 13 | [Gaps found](#13-gaps-found) | |

Chemical kinetics has a note of its own: [theorems on reaction mechanisms](theorems-kinetics.md). Not covered: the model solids in one and three dimensions with few Fourier coefficients, which are tests of the method and not of a substance.

# Molecules and atoms

**Common setting (M).** Two electrons at r₁, r₂ ∈ R³, N nuclei with charges Z_A > 0 at distinct points A ∈ R³:

    H = −½Δ₁ − ½Δ₂ − Σ_A Z_A/|r₁−A| − Σ_A Z_A/|r₂−A| + 1/|r₁−r₂| + Σ_{A<B} Z_A Z_B/|A−B|      in Ha, on L²(R⁶).

H is self-adjoint on H²(R⁶) and bounded below, with form domain H¹(R⁶) [literature: Kato; Hardy's inequality]. So

    E₀ := inf spec H = inf { ⟨φ,Hφ⟩ : φ ∈ H¹(R⁶), ‖φ‖ = 1 },

where ⟨φ,Hφ⟩ on H¹ means the quadratic form of H.

*Spin.* H does not act on spin. The infimum over functions antisymmetric in (position, spin) is the same number E₀: a function with spin has at least this energy, and functions symmetric under r₁ ↔ r₂, whose product with the singlet spin function is antisymmetric, come arbitrarily close to it, because φ̄ = (½|φ|² + ½|φ∘swap|²)^½ has the norm and the potential energy of φ and at most its kinetic energy
[paper: [`h2-well-depth.md`](h2-well-depth.md) §1, P4, there for H2 with inversion added; the same lines hold for (M)].

## 1. Ground state of H2 at one distance

**Setting.** (M) with two nuclei of charge 1 at distance R = 7/5 bohr. The nuclear repulsion 1/R = 5/7 Ha is included.

**Theorem 1.** E₀(7/5) is a simple eigenvalue of H, isolated from the rest of the spectrum. Its eigenfunction can be chosen positive; it is symmetric under exchange of the electrons and even under inversion of both at the midpoint, so with a singlet spin function it is the ground state of two electrons as fermions. And

    (T1)  −1.174517191 ≤ E₀(7/5) ≤ −1.174475425   Ha, for the molecule

Record: `tests/test_h2_check.py:374`, the output of `h2_check.py` on `src/chemcert/twoel/certificates/h2-depth-R1.4.json`.

**Status of the ingredients.**

- Upper end: E₀ ≤ E = ⟨u,Hu⟩/⟨u,u⟩ for one explicit u, a sum of 138 James-Coolidge functions with powers of r₁₂. [program: `h2_check.py`, ball arithmetic]
- Lower end: let S be the functions invariant under exchange and under the joint inversion. The bottom of H on S is E₀, the bottom on the whole space: average |φ|² over the group of four that these two generate, as in the remark on spin. Let H₀ = H − 1/r₁₂, let e₀ be a lower bound of H₀, and let ρ be a lower bound for the second min-max value of H₀ in S. With a = E − e₀, ν = ρ − e₀ and τ = ∫ r₁₂|(H−E)u|² / ⟨u,u⟩,

      u ∈ S ∩ H², u ≠ 0, τ < ∞ and 0 < a < ν   ⟹   E₀ ≥ e₀ + a²(ν−a)/(a(ν−a) + ντ).

  [paper: [`two-electron-scoping.md`](two-electron-scoping.md) §2 and [`h2-exact.md`](h2-exact.md) §7]
- The hypothesis 0 < a < ν and the values of E and τ (about 5.5649e-6) are **only** checked by a program. [program: `h2_check.py`; formulas for the integrals on paper, `h2-exact.md` §§3–6]
- e₀ = 2g + 1/R and ρ = 1/R + min(g − ½, 2o), with g and o lower bounds of the lowest even and odd level of H2⁺ (Theorem 5). [paper: [`h2plus-exact.md`](h2plus-exact.md) steps 1 and 7; program: `h2plus_check.py`]
- Isolated, simple, positive: [paper: `h2-exact.md` §7, literature: Reed and Simon, *Methods of Modern Mathematical Physics* IV, XIII.1 and XIII.12].
- Nothing of Theorem 1 is formalised in Lean.
- *A second certificate at this distance*, `h2-R1.4.json` with 78 functions, gives the weaker interval −1.174714099 ≤ E₀(7/5) ≤ −1.174473699 with the same program. Until 2026-12-31 it stood here as (T1). Theorems 2 and 3 still use its upper end (gap G11). The lower end of (T1) is also one of the bounds behind Theorem 2.

**Constants.** Inputs: the charges and R = 7/5. Proof parameters: u and the trial functions of H2⁺. Proved: e₀, ρ, E, τ and the two ends.

**What it does not say.** One distance, one state. It is not a statement about the molecule with moving nuclei, and the interval is about 4.2e-5 Ha wide while published calculations without a proven error bound give fourteen digits.

**Weakest link.** The integral τ. The lower end moves by about 4.2e-7 Ha when τ changes by 1%. The formulas for τ are long, and the test that shares none of them is sampling, good to about 1%. For this u a language model computed E and τ again with its own programs, without our values, and got ours ([`experiments/h2_vectors_blind`](../experiments/h2_vectors_blind/README.md)); it used one route for τ and, like us, FLINT. A sceptic should compute τ by a method that shares neither. An error below about 1e-8 in e₀ or ρ would also pass our tests.

## 2. Well depth of H2

**Setting.** (M) with two nuclei of charge 1 at distance R, for every R > 0; E₀(R) includes 1/R. Define

    D_e := −1 − inf_{R>0} E₀(R)      in Ha, per molecule.

The −1 is twice the energy −½ of a hydrogen atom. It is also the limit of E₀(R) for R → ∞ (gap G2 has the short argument), so D_e is the depth of the curve below its limit.

**Theorem 2.** inf_{R>0} E₀(R) is finite, and

    (T2)  0.174473699 ≤ D_e ≤ 0.174564753   Ha, for the molecule

Equivalently −1.174564753 ≤ inf_R E₀(R) ≤ −1.174473699. Record: `tests/test_h2_depth_check.py:28`, the output of `h2_depth_check.py` on `src/chemcert/twoel/certificates/h2-depth.json`.

**Status of the ingredients** (P0 to P8 are the names in [`h2-well-depth.md`](h2-well-depth.md) §1).

- Lower end of D_e: E₀(7/5) ≤ −1.174473699, from the certificate `h2-R1.4.json` with 78 functions, a slightly weaker bound than the upper end of (T1). [program: `h2_check.py`]
- P1: R ↦ R²E₀(R) is concave on (0,∞), an infimum of affine functions after scaling. P2: so a bound at two distances gives one between them. [paper; Lean: `concaveOn_sq_mul_energy`, `chord_le`, `chordMin_isLeast`]
- P3: E₀(R) ≥ E(He) + 1/R, for small R. [paper; Lean: `small_distance`, given the lower end of (T4a)]
- P7: E₀(R) ≥ −1 − 5/R − 9π²/(4R²), so E₀(R) is greater than −1.1720 for all R ≥ 33. [paper; Lean: `large_distance`, `trial_from_33`]
- Lower bounds of E₀(R) at 19 distances from 23/50 to 33, listed in the table of `h2-well-depth.md`. For 15 of them P5: the bound of Theorem 1 for H_s = H₀ + s/r₁₂, 0 < s ≤ 1, in place of H, which suffices as H ≥ H_s. Here E, a and τ are recomputed with H_s, and τ is replaced by τ/s. For R = 7, 10, 16, 24 P6: E₀(R) ≥ 2e(R) + 1/R, e(R) the lowest level of H2⁺. [paper: P4 to P6; program: `h2_check.py`, `h2plus_check.py`; the numbers of P5 and P6 are hypotheses in Lean]
- P8, the assembly over the half line. [paper; program: `h2_depth_check.py`; Lean: `lower_bound_of_table`, `ground_state_lower_bound_of_points`]

In Lean this implication is proved: *if* E(He) ≥ −2.903759580 *and* the 19 bounds hold, *then* E₀(R) ≥ −1.174564753 for every R > 0, where E₀(R) is the infimum of the energy over real functions in H¹(R⁶) with norm 1. The premises come from the programs. The lower end of D_e, and the identity between that infimum and the bottom of the spectrum of the complex operator with spin, are not in Lean. See [`lean.md`](lean.md).

**Constants.** Inputs: the charges. Proof parameters: the 19 distances, the numbers s and the trial functions. Proved: everything else.

**What it does not say.** D_e is not the dissociation energy D₀ that is measured: the zero-point energy of the nuclei is left out. Theorem 2 alone does not say that the infimum is attained (Theorem 3 does), nor that the bottom of the spectrum is an eigenvalue at every R.

**Weakest link.** The 15 P5 bounds. They all pass through the same code for τ as Theorem 1, so one error there would touch them all, and Lean takes them as premises. The upper end is set by one chord, between R = 1.4 and R = 1.425; those two bounds deserve the attack.

## 3. Where the energy of H2 is lowest

**Setting.** E₀(R), R > 0, as in Theorem 2.

**Theorem 3.** The function E₀ attains its infimum on (0, ∞), and every R\* > 0 at which it does satisfies

    (T3)  1.3867 ≤ R* ≤ 1.4150   bohr

Record: `tests/test_h2_depth_check.py:392`; the exact ends lie in (1.3867, 1.3868) and (1.4149, 1.4150). Same program and certificate as Theorem 2.

**Status of the ingredients** ([`h2-bond-length.md`](h2-bond-length.md) §1).

- B1, existence: E₀ is continuous, and outside [23/50, 33] it is at least −1.1719…, which is above U = −1.174473699 ≥ inf E₀. [paper; the two inequalities: program, `h2_depth_check.py`]
- B2: if L ≤ E₀(R₁), L ≤ 0, and E₀ is lowest at R\*, then (R\* − R₁)² ≥ R₁²(1 − L/U). It follows from the concavity of R²E₀. [paper]
- B3: the open intervals that B2 excludes around the distances of the table cover all of [23/50, 33] except one closed interval inside (T3). For this all the rows left and right of it are needed. [paper; program: `h2_depth_check.py`]
- The bounds L are those of Theorem 2, and U is the upper bound at R = 7/5 used in Theorem 2, slightly above the upper end of (T1). The two inner ends are set by L = −1.174387352 at R₁ = 1.375 and L = −1.174414983 at R₁ = 1.425. [program]
- Of this theorem, Lean has the concavity.

**Constants.** As in Theorem 2.

**What it does not say.** It does not say that R\* is unique, nor that E₀ has no other local minimum with a value above U. R\* is not the mean distance of the nuclei in the molecule.

**Weakest link.** B2 is a few lines and easy to test by hand; the attack belongs on the two bounds at 1.375 and 1.425. An error of δ in L moves an end by about R₁δ/(2|U|(1−L/U)^½): 1e-6 Ha moves the lower end by 7e-5 bohr and the upper end by 9e-5 bohr.

## 4. Two-electron atoms

**Setting.** (M) with one nucleus of charge Z at the origin, so without a nuclear repulsion: H_Z = −½Δ₁ − ½Δ₂ − Z/r₁ − Z/r₂ + 1/r₁₂ on L²(R⁶), E(Z) = inf spec H_Z. Its ionisation energy is I(Z) := −Z²/2 − E(Z), where −Z²/2 is the lowest energy of one electron with this nucleus.

**Theorem 4.** For Z = 2 (He) and Z = 3 (Li⁺), E(Z) is a simple eigenvalue and it is the whole spectrum of H_Z below −5Z²/8. Its eigenfunction is symmetric under exchange, so it belongs to the singlet. And

    (T4a)  −2.903759580 ≤ E(2) ≤ −2.903724105   Ha, per atom
    (T4b)  −7.279935371 ≤ E(3) ≤ −7.279913170   Ha, per ion
    (T4c)  0.903724105 ≤ I(2) ≤ 0.903759580   Ha, per atom
    (T4d)  2.779913170 ≤ I(3) ≤ 2.779935371   Ha, per ion

Record: `tests/test_he_check.py:282`, the output of `he_check.py` on `src/chemcert/twoel/certificates/he-2.json` and `he-3.json`. (T4c) and (T4d) are −Z²/2 minus the ends of (T4a) and (T4b).

**Status of the ingredients** ([`two-electron-helium.md`](two-electron-helium.md)).

- Separator: with ρ = −5Z²/8, at most one level of H_Z, counted with multiplicity, lies below ρ, on the whole space. [paper: §4, from the levels −Z²/(2n²) of one electron and 1/r₁₂ ≥ 0]
- Upper end: ⟨f,Hf⟩/⟨f,f⟩ for an explicit f, an exact rational. Lower end (Temple): ρ − ‖(H−ρ)g‖²/⟨g,(ρ−H)g⟩ for an explicit g ∈ H²(R⁶) with ⟨g,Hg⟩ < ρ⟨g,g⟩. [paper: §5]
- The integrals, and the hypothesis that g has an energy below ρ. [program: `he_check.py`; exact fractions up to a last evaluation of c₀ + c₁ log 2 + c₂π² in ball arithmetic]
- Not in Lean.

**Constants.** Inputs: Z. Proof parameters: f and g, 70 terms each. Proved: the ends.

**What it does not say.** Nothing about finite nuclear mass, relativity and the other effects left out. Together they make the measured ionisation energy of helium about 1.5e-4 Ha smaller than I(2), more than the width of (T4c) [literature value, not part of the theorem]. With this separator the method does not reach H⁻, whose energy is above −5/8.

**Weakest link.** The formula for the integral ‖(H−ρ)g‖²: the one long calculation that both the proof and the program rest on. The separator is short enough to be checked by hand.

## 5. One electron and two nuclei

**Setting.** One electron, nuclei of charge Z_A and Z_B at points A, B with |A−B| = R:

    h = −½Δ − Z_A/|r−A| − Z_B/|r−B|      in Ha, on L²(R³), form domain H¹(R³), self-adjoint on H²(R³).

**The nuclear repulsion Z_A Z_B/R is not in h.** For the energy of the ion, add it: 1/R for H2⁺, 2/R for HeH²⁺.

**Theorem 5a (H2⁺).** Let Z_A = Z_B = 1. For R = 7/5 and R = 2, h has exactly two levels below −½, both simple. One, g(R), has an eigenfunction even under inversion at the midpoint, and one, o(R), an odd one. And

    (T5a)  −1.28426924234301 ≤ g(7/5) ≤ −1.28426924234249   Ha, electron only, without 1/R
    (T5b)  −0.61207997728267 ≤ o(7/5) ≤ −0.61207997642716   Ha, electron only, without 1/R
    (T5c)  −1.10263421449575 ≤ g(2) ≤ −1.10263421449494   Ha, electron only, without 1/R
    (T5d)  −0.66753439221130 ≤ o(2) ≤ −0.66753439220238   Ha, electron only, without 1/R

**Theorem 5b (HeH²⁺).** Let Z_A = 2, Z_B = 1, R = 73/50. Then h has exactly two levels g < g₂ below −9/8, both simple, and

    (T5e)  −2.7153832801 ≤ g ≤ −2.7153830995   Ha, electron only, without 2/R
    (T5f)  −1.3886405521 ≤ g₂ ≤ −1.3886405081   Ha, electron only, without 2/R

Record: no file states these numbers in full (gap G7). They are the output of `h2plus_check.py` on `src/chemcert/twoel/certificates/h2plus-R1.4.json` and `h2plus-R2.0.json`, and of `heh2plus_check.py` on `heh2plus-R1.46.json`. `tests/test_theorems.py` runs the three.

**Status of the ingredients.**

- Separator for H2⁺: for every R > 0, each parity has at most one level below −½. [paper: [`h2plus-exact.md`](h2plus-exact.md) step 1; the lemma is also Lemma 6 of Liu, arXiv:2608.25760v2, literature]
- Separator for two charges: for all Z_A, Z_B, R > 0, h has at most two levels below −(Z_A+Z_B)²/8. [paper: [`heh2plus-exact.md`](heh2plus-exact.md) step 1]
- From trial functions to bounds: Temple in each parity (`h2plus-exact.md`, steps 2–6), Lehmann-Maehly with two functions (`heh2plus-exact.md`, steps 2–8). [paper]
- The integrals, and the hypothesis that the trial energies lie below the separators. [program: `h2plus_check.py`, `heh2plus_check.py`, in exact fractions]
- Not in Lean.

*Why "exactly two" and "simple":* for H2⁺ one trial function in each parity has its energy below −½. For HeH²⁺ the form of h + 9/8 is negative on the span of two trial functions, a plane, so by min-max at least two levels lie below −9/8. The separators exclude more. The essential spectrum of h is [0,∞). Levels are those of the spatial operator, without the factor 2 for spin.

**Constants.** Inputs: the charges and R. Proof parameters: the trial functions. Proved: the separators and the ends.

**What it does not say.** It covers three pairs (ion, R), and makes no statement about levels above the separators. For H2⁺ the parity is under inversion, not a statement about rotation about the axis.

**Weakest link.** The separators. If one more level could lie below −½ in a parity, or below −9/8, the lower ends would have no proof. With the first would fall the lower end of (T1), the upper end of (T2) and both ends of (T3); with the second the lower ends of (T6a) and (T6b). Each is five lines: split h into two hydrogen problems and count the conditions of orthogonality.

## 6. HeH⁺, and He + H⁺ → HeH⁺

**Setting.** (M) with a nucleus of charge 2 and one of charge 1 at distance R = 73/50 bohr. The nuclear repulsion 2/R = 100/73 Ha is included. E₀ = inf spec H on all of L²(R⁶), and E(2) is the energy of helium in Theorem 4. A bare proton has energy 0. Define

    ΔE := E₀ − E(2) − 0.

**Theorem 6.** E₀ is a simple isolated eigenvalue; its eigenfunction can be chosen positive and is symmetric under exchange, so it belongs to the singlet. And

    (T6a)  −2.979001498 ≤ E₀ ≤ −2.978704196   Ha, for the ion
    (T6b)  −0.075277393 ≤ ΔE ≤ −0.074944616   Ha, per reaction

Record: `tests/test_hehp_check.py:383` and `:385`, the output of `hehp_check.py` on `src/chemcert/twoel/certificates/hehp-R1.46.json`.

**Status of the ingredients** ([`hehp-exact.md`](hehp-exact.md)).

- The bounds are those of Theorem 1 with S replaced by the whole space. Here e₀ = 2g + 2/R is a lower bound of the first and ρ = g + g₂ + 2/R of the second min-max value of H₀ on the whole space, with the lower bounds of g and g₂ from Theorem 5b. [paper: `hehp-exact.md` §§4, 5; `heh2plus-exact.md` step 9; `two-electron-scoping.md` §2]
- E and τ (about 5.4813e-5) of one explicit u of 416 terms, and the hypothesis e₀ < E < ρ. [program: `hehp_check.py`, ball arithmetic]
- (T6b) from (T4a) and (T6a): x ∈ [l,u], y ∈ [l′,u′] give x − y ∈ [l−u′, u−l′]. [program: `hehp_check.py`]
- Isolated, simple, positive: [paper: `hehp-exact.md` §4; literature as in Theorem 1].
- Not in Lean.

**Constants.** Inputs: the charges and R = 73/50. Proof parameters: u and the trial functions of He and HeH²⁺. Proved: e₀, ρ, E, τ and the ends.

**What it does not say.** R = 73/50 is a choice. It is not shown to be the distance of lowest energy, so (T6b) is not an enclosure of the well depth. ΔE is a difference of energies with the nuclei held fixed, the repulsion 2/R included. It is not the proton affinity of helium.

**Weakest link.** The integral τ, as in Theorem 1, and more so: this u has terms odd in the elliptic coordinate together with odd powers of r₁₂, whose highest powers have no test of their own against an independent formula.

# Crystals

**Common setting (C).** Λ ⊂ R³ is a lattice with cell volume Ω, Λ\* its reciprocal lattice (G·x ∈ 2πZ for all x ∈ Λ), B its Brillouin zone, and ⨍ the mean over k ∈ B. The cell has n helium atoms at the points t₁, …, t_n, and N = n pairs of electrons. Energies are **electronic energies in Ry, per primitive cell** unless a line says otherwise.

*Potential.* V(x) = Σ_{G ∈ Λ*, G ≠ 0} V_G e^{iG·x}, where with q = |G| r

    V_G = (2/Ω) e^{−q²/2} [ −4πZ/|G|² + (2π)^{3/2} r³ (C₁ + C₂(3 − q²)) ] · Σ_j e^{−iG·t_j}      Ry,
    Z = 2,  r = 0.2 bohr,  C₁ = −9.11202340,  C₂ = 1.69836797   (C₁, C₂ in Ha; the factor 2 converts).

Note that V_G is the coefficient of a Fourier series, while f_G below, for densities, is an integral over the cell. V is real, smooth and periodic. It is the local part, with the G = 0 coefficient dropped, of the pseudopotential GTH-PADE for helium, which has no nonlocal part [literature: Hartwigsen, Goedecker, Hutter, Phys. Rev. B 58, 3641 (1998)].

*States.* A state is a measurable family γ = (γ_k), k ∈ B, of self-adjoint operators on L²(R³/Λ) with 0 ≤ γ_k ≤ 1 and ⨍ Tr γ_k dk = N. Its density ρ_γ ≥ 0 is defined by ∫_cell b ρ_γ = 2 ⨍ Tr(b γ_k) dk for every bounded periodic b, formally ρ_γ(x) = 2 ⨍ γ_k(x,x) dk; ∫_cell ρ_γ = 2N, and the 2 is for spin.

*Energy.* For a periodic f put f_G = ∫_cell f e^{−iG·x} dx and

    D(f,f) = (8π/Ω) Σ_{G ≠ 0} |f_G|²/|G|²,
    𝓔(γ) = 2 ⨍ Tr[(−i∇ + k)² γ_k] dk + ∫_cell V ρ_γ + ½ D(ρ_γ, ρ_γ),      E(crystal) := inf_γ 𝓔(γ),

where the kinetic trace means ⨍ Σ_G |G+k|² ⟨e_G, γ_k e_G⟩ dk ∈ [0, ∞], e_G the normalised plane waves, and 𝓔 = +∞ if it is infinite. This is the *reduced Hartree-Fock model*: the Coulomb energy of the density with itself is there, and there is **no exchange and no correlation**.

*Left out of E(crystal):* the ion-ion (Ewald) energy, and the constant that comes from the G → 0 limit of the pseudopotential, which depends on the volume per atom and on nothing else in the structure. Theorem 9 deals with both.

*Spin.* The potential does not act on spin, the energy depends on the total density only, and no magnetisation is prescribed. So nothing is lost by the same γ for both spins: for a density matrix with spin, replace γ by half its partial trace over spin; density and energy stay the same.

*Larger periods.* The definition admits states with the period of Λ. It would give the same energy per primitive cell with states of any period Λ′ ⊂ Λ of finite index m:

> **Lemma S.** Let E(Λ′) be the infimum of the same energy per cell of Λ′, over states with period Λ′ and mN pairs in that cell, in the same potential V. Then E(Λ′) = m E(Λ).
>
> *Proof.* Bloch's transform turns a state of period Λ into an operator on L²(R³) that commutes with the translations of Λ, with the same energy and number of electrons per volume, and back. The same operator read with Λ′ has the zone of Λ folded m times into the smaller zone of Λ′. A Λ-periodic state is Λ′-periodic, with m times the energy per cell, so ≤ holds. (For the Coulomb term: the cell integrals f_G grow by m for G ∈ Λ\* and vanish for the other G ∈ Λ′\*, and m²/(mΩ) = m/Ω.) For ≥, regard a state γ of period Λ′ as an operator on L²(R³) that commutes with the translations of Λ′. The kinetic and potential terms are linear in γ, and D is a nonnegative quadratic form of a density linear in γ, so 𝓔 is convex. V has period Λ, so the m translates of γ by representatives of Λ/Λ′ have the energy of γ. Their mean has at most this energy, satisfies 0 ≤ · ≤ 1, has the same number of electrons and commutes with the translations of Λ. So it is a Λ-periodic state, and 𝓔(γ) ≥ m E(Λ). ∎

Lemma S is [paper: here]; see gap G1. The proof needs convexity, which can fail in models with exchange.

*Two facts used by all bounds.* For a real trigonometric polynomial σ, the trial density, with ∫_cell σ = 2N, let W_σ be the periodic function with coefficients (8π/Ω) σ_G/|G|², G ≠ 0, and 0 for G = 0, and let H_k = (−i∇+k)² + V + W_σ on L²(R³/Λ). Then for each state γ of finite kinetic energy

    𝓔(γ) = 2 ⨍ Tr[H_k γ_k] dk − ½ D(σ,σ) + ½ D(ρ_γ−σ, ρ_γ−σ).                                  (1)

It is an identity. Dropping the last term, which is ≥ 0, gives a lower bound by the levels of H_k; and any explicit γ gives an upper bound.

*One μ for all k.* The number of electrons is fixed only in the mean over k. So a state may put more than N pairs at one k and fewer at another, and the minimum of the first term of (1) is twice the mean of the N lowest levels only if these are the filled ones everywhere: there must be one number μ, the same for all k, with exactly N levels of H_k below it. Every lower bound below has this as a hypothesis, and a program checks it.

**Common inputs.** Z, r, C₁, C₂, the lattices and the atoms. **Common proof parameters:** the density σ, the k-grid, plane-wave cutoffs, the shift of the contour in the k-grid argument. The k-grid is not an input: all statements are about the integral over B.

## 7. fcc helium

**Setting.** (C) with Λ the face-centred cubic lattice with cubic edge 7.4 bohr, that is, the basis 3.7·(0,1,1), 3.7·(1,0,1), 3.7·(1,1,0); Ω = 101.306 bohr³; one atom, at 0; N = 1.

**Theorem 7.** E(fcc) satisfies

    (T7a)  −1.40586310 ≤ E(fcc) ≤ −1.40535577   Ry, electrons, per primitive cell = per atom

Record: `src/chemcert/crystals/helium-fcc.json:23` and `:24`, the exact fractions −14058631/10000000 and −140535577/100000000. Two separate arguments improve the two ends:

    (T7b)  E(fcc) ≥ −1.4058228752   Ry, electrons, per primitive cell = per atom
    (T7c)  E(fcc) ≤ −1.40580999   Ry, electrons, per primitive cell = per atom

The end of (T7c) is the rounding of the proved bound −424879998805944591829687/302231454903657293676544, which Theorem 9 uses; that of (T7b) is exact as printed.

Records: (T7b) `experiments/fcclower/runs/helium-26-fresh/output.txt:520`, which Theorem 9 uses, and the same bound in the older `experiments/fcclower/runs/helium-26/output.txt:510`; (T7c) `experiments/explicit/runs/fcc-14/output.txt:129`.

**Status of the ingredients.**

- *(T7a)*, 40³ k-grid. An error bound for the k-grid, from the analyticity of k ↦ H_k and one number μ that has exactly one level of H_k below it at **every** real k; a bound for the finite plane-wave basis; the mismatch ½D(ρ−σ, ρ−σ) of a density that is not exactly self-consistent. [paper: [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md) §3, [`rhf-local-psp.md`](rhf-local-psp.md) §§2, 4, 8] That there is such a μ, and the bounds of the levels on the grid: [program: `experiments/rhfpsp/check.py`, ball arithmetic].
- *(T7b)*, 26³ k-grid. (1) without its last term; the potential cut off at finite G; the zone integral of the lowest level λ₁(k) compared with its grid mean by analyticity in a complex strip; lower bounds of λ₁ on the grid, with the 48 symmetries of the cube; and one μ for all real k as in (C). [paper: [`fcc-lower-strip.md`](fcc-lower-strip.md) §2, with the lemma in [`direct-strip.md`](direct-strip.md) §§1–2] The hypothesis of the strip lemma, a strict inequality for each class of grid points that keeps λ₁ apart from the other levels in the strip, is **only** checked by a program. So is the one μ: the same inequality at real k, with one μ for all classes. [program: `experiments/fcclower/check.py`]
- *(T7c)*. The energy of one explicit state, a projector for every real k made from a trigonometric polynomial in k. It has rank 1 at almost every k and finite kinetic energy. No gap and no count of levels is needed. [paper: [`explicit-trial-state.md`](explicit-trial-state.md) §§2–4; program: `experiments/explicit/check.py`]
- Nothing of this argument is in Lean.

**Constants.** Inputs: the edge 7.4 bohr and the potential. Proof parameters: the grids 40³, 26³ and 14³, σ, the cutoffs, and in (T7b) the strip parameter η = 70017/500000. Proved: the ends.

**What it does not say.** It is not the energy of solid helium: the interaction that binds it is correlation, which the model lacks, and the ion-ion energy is not in the number. No minimiser is claimed to exist (gap G4), and nothing is said about states that are not periodic (gap G3).

**Weakest link.** For (T7b) the strip inequality: the least slack over the classes of grid points is 0.0302 of the allowed amount [float], and if it fails at one of them, λ₁ need not be analytic in the strip and the k-grid bound has no proof. For (T7a) it is the claim that μ has exactly one level below it at every real k, not just on the grid. (T7c) needs neither; attack there the bound for the terms of the infinite sums that are cut off.

## 8. hcp helium

**Setting.** (C) with Λ the hexagonal lattice spanned by a₁, a₂ of length a at 120° and a₃ of length c perpendicular to both, a² = 27.38 bohr², c²/a² = 8/3; Ω = 202.612 bohr³; two atoms, at ±(⅓a₁ + ⅔a₂ + ¼a₃); N = 2. As 27.38 = 7.4²/2, the volume per atom and the distance between neighbours are exactly those of section 7.

**Theorem 8.** E(hcp) satisfies

    (T8a)  −2.81189987 ≤ E(hcp) ≤ −2.81131410   Ry, electrons, per primitive cell of 2 atoms

Record: `src/chemcert/crystals/helium-hcp.json:23` and `:24`, the exact fractions −106230573391085456874439/37778931862957161709568 and −1699335104069932351594533/604462909807314587353088, of which the decimals are the outward roundings; the same fractions in `experiments/rhfnband/runs/hcp-21-21-13-one-run/output.txt:369`, which Theorem 9 uses, and in the older `experiments/rhfnband/runs/hcp-21-21-13/output.txt:384`. A separate argument improves the upper end:

    (T8b)  E(hcp) ≤ −2.81185459   Ry, electrons, per primitive cell of 2 atoms

It is the rounding of the proved bound −849830904673636906664785/302231454903657293676544, which Theorem 9 uses. Record: `experiments/explicit/runs/hcp-21-21-13/output.txt:361`, the fraction in line 362.

**Status of the ingredients.**

- *(T8a)*, 21×21×13 k-grid. The argument of (T7a) for N levels: the sum of the N lowest levels at real k continues analytically to complex k as long as a strict gap stays between them and the rest, although levels may cross among the N. Its hypotheses (A0) to (A4) are listed in [`nband-zone.md`](nband-zone.md) §1.3; the statement is in §11.1. [paper: `nband-zone.md` §§1–8]
- Of these, (A2) says: at every grid point exactly N levels lie at or below one number U, and all others at or above another, ν > U, both common to the grid. The strip hypothesis, taken at real k, carries one μ between them to every real k, which (C) needs. (A2), and the conditions (C1) to (C7) from which §6 derives the strip hypothesis (A4), are **only** checked by a program. [program: `experiments/rhfnband/check.py`, ball arithmetic]
- *(T8b)*. One explicit state, as for (T7c), of rank 2 at almost every k. [paper: `explicit-trial-state.md` §§2–4; program: `experiments/explicit/check.py`]

**Constants.** Inputs: a², c²/a², the positions and the potential. Proof parameters: the grids, σ, the cutoffs and the contour. Proved: U, ν and the ends.

**What it does not say.** The ratio c/a is the ideal one, given and not optimised. Otherwise as for fcc.

**Weakest link.** For (T8a) the step from the grid to all k: that N levels stay apart from the rest in the whole complex strip, which rests on `nband-zone.md` §6, the longest paper proof in this list. For (T8b) the bound for the terms that are cut off.

## 9. hcp against fcc

**Setting.** Theorems 7 and 8, and the ion-ion energy. For a crystal with n nuclei of charge Z = 2 at t₁, …, t_n in a cell, in a uniform compensating background, put for any η > 0

    I = ½ Z² Σ_{i,j} Σ'_{R∈Λ} erfc(η|R+t_i−t_j|)/|R+t_i−t_j| + (2πZ²/Ω) Σ_{G≠0} |Σ_j e^{−iG·t_j}|² e^{−|G|²/(4η²)}/|G|²
        − nZ²η/√π − π(nZ)²/(2Ωη²)      in Ha per cell; Σ' omits the term with R + t_i − t_j = 0.

I does not depend on η; it is in Ha, so 2I is the same energy in Ry. Define the total energy per atom, in Ry, as

    e(crystal) := ( E(crystal) + 2I )/n + c₀,

where c₀ is the G → 0 constant of the pseudopotential, Zα/Ω_a in (3) of [`ion-ion.md`](ion-ion.md), with Ω_a the volume per atom and α = ∫_{R³} (v(x) + Z/|x|) dx, v the pseudopotential of one atom in Ha, doubled for Ry. It is the same number for both crystals, because the volume per atom is the same, and cancels in the difference.

**Theorem 9.** The ion-ion energies per atom satisfy

    (T9a)  −2.478303823845298571 ≤ 2 I(fcc) ≤ −2.478303823845298126   Ry per atom, ions only
    (T9b)  −2.478205632830357442 ≤ I(hcp) ≤ −2.478205632830356996   Ry per atom, ions only (2 I/n with n = 2)

and the difference of the total energies satisfies

    (T9c)  6.230373 ≤ 10⁶ · (e(fcc) − e(hcp)) ≤ 41.750602   µRy per atom

(T9c) uses the exact ends of (T7c), (T8a) and (T8b), the fractions in sections 7 and 8. With their printed decimals one gets only 6.2287 to 41.7540.

In words: in this model hcp lies below fcc by at least 6.230373 and at most 41.750602 µRy per atom.

Records: (T9a), (T9b) `notes/ion-ion.md:126`, `:127`, from `experiments/fcchcp/ion_balls.py`; (T9c) `tests/test_decide.py:59`, from `experiments/fcchcp/decide.py`.

> **Caveat.** No exchange, no correlation, no zero-point motion, ideal c/a, one density. The effect of each of these on the difference may be larger than the difference, and we have no estimate for them. The theorem does not say which structure helium has.

**Status of the ingredients.**

- e(fcc) − e(hcp) ≥ (T7b) + 2I(fcc) − ½(T8b) − I(hcp), and ≤ (T7c) + 2I(fcc) − ½·(lower end of T8a) − I(hcp). [arithmetic; program: `experiments/fcchcp/decide.py`, exact fractions]
- So the **sign** rests on two of the four crystal bounds, (T7b) and (T8b). (T7a) is not used at all, and (T8a) enters in the upper end 41.750602.
- The Ewald sum with explicit bounds for its tails. [paper: [`ion-ion.md`](ion-ion.md) §§2–4; program: `ion_balls.py`, ball arithmetic; the difference by two formulas]
- That e is the right total energy is a convention: it is defined as the λ → 0 limit of the energy of the neutral whole with e^{−λr}/r for 1/r. [paper: `ion-ion.md` §1; that this is the thermodynamic limit of a finite crystal is not proved there, gap G3]
- That the four bounds are for the same functional (C). [by comparing descriptions; tested on one explicit state in each crystal, gap G5]
- Beside the proof, not part of it: a second derivation of d > 0, up to rounding, d = e(fcc) − e(hcp), by a model of another family from the statement of the model alone. It gives [9.2399, 9.2423] µRy per atom, inside (T9c). The proof of Theorem 10 grew out of it; (T10c) encloses the rounding and overlaps it. [its proofs on paper, read by us and by a separate Claude session, which found one gap that can be repaired and no error that changes a number; read by no person outside the team; its numbers in floats, nothing enclosed: [`experiments/fcchcp_blind`](../experiments/fcchcp_blind/README.md)]

**Constants.** Inputs: those of sections 7 and 8. Proof parameters: η and theirs. Proved: the ends.

**What it does not say.** See the caveat. By how little: the electrons alone favour hcp by more than 104.4 µRy per atom, and the ions alone favour fcc by 98.19 µRy per atom. The result is what is left.

**Weakest link.** (T7b), for (T9c); Theorem 10 gives the sign without it. If the bound that is really proved were 6.24 µRy per atom lower than printed, the sign would be undecided, and it rests on the strip inequality of section 7. Second, a term overlooked in one crystal, of more than 6.23 µRy per atom and of the right sign, would remove the proof of the sign; so check that the omitted constant c₀ depends on the volume per atom and on nothing else (tested, [`experiments/onestate`](../experiments/onestate/README.md): −136.7933 µRy per atom in both crystals, 22 times the margin, left out of all four bounds).

## 10. The gap route: both crystals in narrow intervals

**Setting.** The crystals and the functional (C) of sections 7 and 8, and e(crystal) of section 9. The theorem bounds the same three numbers as Theorems 7 to 9, by another proof and other programs.

**Theorem 10.** The energies of the electrons satisfy

    (T10a)  −1.40582179996821 ≤ E(fcc) ≤ −1.40582178656702   Ry, electrons, per primitive cell = per atom
    (T10b)  −2.81185848654409 ≤ E(hcp) ≤ −2.81185843609208   Ry, electrons, per primitive cell of 2 atoms

and with the ion-ion energies (T9a), (T9b) the difference of the total energies satisfies

    (T10c)  9.22706 ≤ 10⁶ · (e(fcc) − e(hcp)) ≤ 9.26570   µRy per atom

In words: in this model hcp lies below fcc by at least 9.22706 and at most 9.26570 µRy per atom. Rounding is included in all three.

Records: (T10a) `experiments/gaproute/results/fcc.json` and (T10b) `experiments/gaproute/results/hcp.json`, which hold the exact fractions; (T10c) is printed by `experiments/gaproute/difference.py`. A record is trusted, not proved: the proof is the run of `experiments/gaproute/check.py` on the certificate, about 5 and 10 minutes of CPU time.

> **Caveat.** That of Theorem 9 holds here unchanged: this is reduced Hartree-Fock helium with a local pseudopotential, with no exchange, no correlation, no zero-point motion, fixed lattices, ideal c/a and one density. A narrower interval makes it no more a statement about real helium.

**Status of the ingredients.**

- A trial frame of N columns, polynomial in k on each wedge of the zone; its zone integrals are exact by Gauss quadrature, so no k-grid is compared with the zone. The upper end is the energy of the projector on the frame. The lower end is that energy less a multiple of the squared residual ‖HU − UM‖², by an inequality of Temple and Lehmann type for the sum of N levels. [paper: [`gap-route.md`](gap-route.md) §§1–3, Theorems A and B; Lean: `lehmann_sum`] Lean has Lemma 2 only, the inequality for the sum at one k, in real vectors, with the spectral facts as hypotheses.
- The hypotheses, at every k: (H1) level N+1 lies above one number β > 0; (H2) the frame is nearly orthonormal; (H3) its Ritz values are negative. So 0 is the one μ that (C) asks for. [(H1) from finitely many points to all k: paper, `gap-route.md` §5, Lemma 6; for one cell also Lean: `form_ge_on_cell`, `exists_form_ge`] Lean has the step from the matrices at the corners to the form at every k of the cell; min-max, which turns that into λ_{N+1} ≥ β, and the filling of the wedge by cells are on paper only. [That the inequalities hold is **only** checked by a program: `experiments/gaproute/check.py`, balls and exact integers]
- (H4) The wedges and their images fill the zone [program, exact fractions: [`wedges.py`](../experiments/gaproute/wedges.py); also paper: `gap-route.md` §4, Lemmas 4 and 5], and the potential v and the reference density s of the certificate have the symmetry of the crystal, signs included [program, exact integers].
- (T10c) from (T10a), (T10b), (T9a) and (T9b). [arithmetic; program: `experiments/gaproute/difference.py`, exact fractions; it follows from the printed decimals too]
- **Who has read what.** The proof, `gap-route.md` §§1–5: once by us and once by a language model (gpt-6.3-astra) in a clean room, which was asked to break it and found it sound. The programs before their repair: `core.py` line by line and `check.py` once by us, and both by that session, which could not run them. It found that the checker could accept a file that breaks (H4). We ran its example: the old checker printed an upper end for hcp that is 0.179 Ry below the energy. The certificates used here do not have that defect. The checker is repaired and both were checked again; the exact lower ends are the same, the upper ends moved down by 1.1e-15 Ry for another reason, which the README names. The repaired programs have had two readings, both by the team that wrote them, one of the changes and one in full; neither found an error. A model of another family then tested them with 53 runs: no false interval, each of (H1) to (H4) violated on purpose and refused, both full certificates run again with the same decimals. It also wrote the potential and the Coulomb factors from definition (C) without our code; they agree at the 12 reciprocal vectors compared, and so does the energy of one trial state per crystal. It did not compute the ground energies, and did not check the infinite-dimensional proofs, the tiling, the tail of the potential, the ion energies, (T10c), NumPy, BLAS or FLINT. All this was before two refusals were added, which change no number. Later a second program, written from definition (C) in a clean room, was compared with `core.py` at every reciprocal vector that the full certificates use: V, the Coulomb factor and the vectors agree, and the bound of the tail is above the sum ([the comparison](../experiments/gaproute_operator/README.md)). Another program from a clean room computes again what `check.py` does after that, from the integrals to W(k) and the loss of the mesh; on three small random inputs per crystal the two agree ([the comparison](../experiments/gaproute_steps/README.md)). **No person outside the team has read the proof or the programs.** [[`experiments/gaproute`](../experiments/gaproute/README.md), "The attack", "The second test" and "Who has read what"]
- *Against Theorems 7 to 9.* `core.py` and `check.py` share no code with the programs of (T7a) to (T8b), and the proofs share the convexity step and no k-grid argument. So this is a second proof of the sign. Shared are the definition (C), typed again, and the ion-ion energy. All intervals overlap. [tested]

**Constants.** Inputs: those of sections 7 to 9. Proof parameters: s, the plane-wave coefficients and the polynomials of the frame, β, the cutoffs. Proved: the ends, and the constants of (H1) to (H3).

**What it does not say.** See the caveat, and sections 7 and 8: periodic states, no minimiser (see section 12), ideal c/a. The ends say nothing about the error of the model.

**Weakest link.** The programs, because their readers are of the team that wrote them, and an error in the operator (a constant of V, a factor of the Hartree term) passes the checker unseen: only comparisons with other code and a reading can find it. For the operator there is such a comparison: a second program, written from (C) without our code, gives the same reciprocal vectors and norms, V and Coulomb factor in intervals that overlap (widths below 1e-37) at every vector where the two certificates use them, up to |G| about 56 for V and 72 for the Coulomb factor, and the bound of the tail is above its sum up to |G| about 64 [tested; [`experiments/gaproute_operator`](../experiments/gaproute_operator/README.md)]. Not covered: an error in (C) itself or in the two crystal settings, from which both programs start. For what `check.py` does with these numbers afterwards there are comparisons on small inputs only: the energy of one trial state per crystal, and a second program for the integrals, B₀, the symmetry, the density, W(k) and the loss of the mesh, which agrees on three random inputs per crystal [tested; [`experiments/gaproute_steps`](../experiments/gaproute_steps/README.md)]. That program was given the wedges and the formula of W. The formula agrees with the operator on small matrices, in exact fractions, by a test of our own; its proof is Lemma 6, which is in Lean except for min-max, for any v and any such blocks, so Lean does not see the program or its numbers [tested; [`tests/test_gaproute_lemma6.py`](../tests/test_gaproute_lemma6.py)]. The step from these numbers to the two ends agrees with Theorems A and B, evaluated in exact fractions on three sets of chosen numbers per crystal; that test is by the team that wrote the program, and says nothing about the wedges, the formula of W or the lemmas [tested; [`tests/test_gaproute_ends.py`](../tests/test_gaproute_ends.py)]. Next, (H1): the lower ends have no proof if level N+1 comes below β at some k. In (T10c) the ion-ion energy is that of Theorem 9, so the overlap with (T9c) does not test it.

## 11. fcc argon by the gap route

**Setting.** Reduced Hartree-Fock as in (C), for another crystal, with another potential and with a nonlocal part. Energies are in Ry, lengths in bohr. Λ is the face-centred cubic lattice with cubic edge a = 10.04, one argon atom at 0, Ω = a³/4 = 253.012016, and N = 4 pairs of electrons per primitive cell: the 8 valence electrons.

*Local part.* V_G is the formula of (C) with Z = 8, r = 0.4, C₁ = −7.1 Ha, C₂ = 0, and V₀ = 0.

*Nonlocal part.* V_nl(k) = P(k) h P(k)\* on ℓ²(Λ\*). P(k) has five columns P(k)_{G,i} = Ω^{−1/2} ∫ p_i(x) e^{−i(G+k)·x} dx over R³. The p_i are real and have norm 1 in L²(R³); c > 0 stands for the constant that does this, another one for each:

    two with l = 0:    c e^{−|x|²/2r₀²},   c |x|² e^{−|x|²/2r₀²},      r₀ = 0.31738081,
                       h = 2 · (10.24948699, −2.16984522; −2.16984522, 5.60251627)
    three with l = 1:  c x_m e^{−|x|²/2r₁²},   m = 1, 2, 3,            r₁ = 0.35161921,      h = 2 · 4.97880101 for each m

h joins no other pair. This is the pseudopotential GTH-PADE for argon with 8 valence electrons (GTH-PADE-q8), V₀ apart [literature: Hartwigsen, Goedecker, Hutter, Phys. Rev. B 58, 3641 (1998)].

*Energy.* States, density and D are those of (C), with N = 4, and

    𝓔(γ) = 2 ⨍ Tr[((−i∇ + k)² + V_nl(k)) γ_k] dk + ∫_cell V ρ_γ + ½ D(ρ_γ, ρ_γ),      E(argon) := inf_γ 𝓔(γ).

There is **no exchange and no correlation**. *Left out of E(argon)*: the ion-ion (Ewald) energy and the constant from the G → 0 limit of the local pseudopotential, about −29.22621 and +0.05602 Ry per cell [float]; they are in no interval below.

*The trial operator.* s is one fixed trial density, a real trigonometric polynomial with ∫_cell s = 8 and coefficients s_G on 0 < |G|² ≤ 1126 (2π/a)². Its integers have the sha256 digest `6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8`. From it come two periodic potentials, both with mean 0:

- **w⁰**, the full one: coefficients V_G + (8π/Ω) s_G/|G|², where s_G = 0 beyond the cutoff;
- **v**, the one the energy program uses: each coefficient of w⁰ up to the cutoff rounded to a multiple of 2⁻⁵⁶, and 0 beyond.

For w = w⁰ or w = v let H(k) = |G+k|² + w + V_nl(k) on ℓ²(Λ\*), with the exact V_nl, and λ₁(H(k)) ≤ λ₂(H(k)) ≤ … its levels, each counted as often as it occurs.

**Theorem 11.** The energy of the electrons satisfies

    (T11a)  −6.14660530423489 ≤ E(argon) ≤ −6.14660529430144   Ry, electrons, per primitive cell = per atom

and, for w = w⁰ and for w = v, the trial operator satisfies

    (T11b)  λ₅(H(k)) ≥ 0.642345   Ry, for every real k
    (T11c)  λ₄(H(k)) ≤ 0.5119162   Ry, for every real k
    (T11d)  inf_k λ₅(H(k)) − sup_k λ₄(H(k)) ≥ 0.1304288   Ry, the gap of the trial operator

In words: the interval of (T11a) has width at most 9.934e-9 Ry, and four bands of the trial operator lie below the others with an indirect gap of at least 0.1304288 Ry. Rounding is included in all four.

Record of all four: `experiments/gaproute_bands/results/ar-fine-join.json`, the fine run of `experiments/gaproute_bands/join.py`, which proves the gap and the interval in one run: 1.78 h of CPU time. It holds the exact fractions. A record is trusted, not proved: the proof is the run on the trial file. That file is not in the repository, so a reader has to make one again and cannot repeat this very run from the repository alone.

*A coarse run before it.* The same program and the same s with fewer columns gave −6.14660647043455 ≤ E(argon) ≤ −6.14660505768312, width at most 1.413e-6, the same (T11b), and 0.1303138 in (T11d) (`experiments/gaproute_bands/results/ar-coarse-join.json`). The fine interval lies inside. Both runs share program, density and gap check, so this is no independent check.

> **Caveat.** This is a mean-field model of eight valence electrons per atom in a pseudopotential, with no exchange, no correlation, no motion of the nuclei, and one lattice constant that is put in. It says **nothing about real argon**: not its energy, not its binding, not its band gap.

**Status of the ingredients.**

- (T11b), from finitely many points to all k: along every segment the form of V_nl has a second derivative of at most C₂|f|², C₂ about 1.9124, so the levels at the corners of a cell bound those inside it. [paper: [`gap-route-general.md`](gap-route-general.md) §3, Lemmas 6' and 7; [`gap-route-projectors.md`](gap-route-projectors.md) §2, Theorem 1; Lean, for one cell: `form_ge_of_curvature`, `form_ge_on_cell_nonlocal`, `exists_form_ge_nonlocal`] Lean has Lemmas 6' and 7 except for min-max, with C₂ and the norms on Q as hypotheses. Theorem 1, which gives C₂, is on paper only.
- The inequalities of Lemma 7 hold at the corners of 24 cells, for all w in a class that contains w⁰ and v; the smallest margin is above 0.02 Ry. [**only** by a program: `experiments/gaproute_bands/gap.py`, balls; the bounds in it that stand in no note are listed with their proofs in [`GAP.md`](../experiments/gaproute_bands/GAP.md#bounds-in-the-code-that-are-in-no-note)]
- (T11a): a trial frame of 4 columns, polynomial in k on each wedge of the zone, and the bounds of Theorem 10 for more bands, with one number ν = 0.576 Ry in place of 0. V_nl is replaced by polynomials in k, which costs at most 2Ne at each end, with e below 2.56e-11 Ry. [paper: `gap-route-general.md`, Propositions 1 and 3; `gap-route-projectors.md` §3, Theorem 2; [`PROOFS.md`](../experiments/gaproute_bands/PROOFS.md) §§1–7]
- Its hypotheses, at every k: level 5 above ν by more than e, which is (T11b); the frame nearly orthonormal; its Ritz values below ν. [the last two **only** by a program: `experiments/gaproute_bands/energy.py`]
- (T11c) and (T11d): the frame spans four dimensions, so its largest Ritz value bounds λ₄ by min-max, and no gap is used for that. The bounds do not depend on k, so the gap is indirect as well. [paper: `PROOFS.md` §8; program: `experiments/gaproute_bands/join.py`]
- The wedges and their images fill the zone [program, exact fractions: [`wedges.py`](../experiments/gaproute/wedges.py); also paper: [`gap-route.md`](gap-route.md) §4], and V_nl has the symmetry [paper: `gap-route-general.md` §3].
- What the programs assume: python-flint encloses, binary64 arithmetic rounds to nearest without flush to zero, and matrix products in numpy are sums of products. No part of the run was read back from an earlier one. [[README](../experiments/gaproute_bands/README.md#what-an-interval-rests-on)]
- **Who has read what.** All readings are by language models of another family in a clean room; none ran our program on the trial data. The energy half: once. The gap half: twice; the second reader wrote a program of its own and got λ₅ ≥ 0.643117 Ry for the same s, from the same lemmas and the same cells. The join and its argument: twice; the second reading derived (T11c) and (T11d) on its own and added up the record of the coarse run again in fractions. The readers asked for corrections, and those made after the last reading of each part were read only by us. **The fine run, from which the numbers of Theorem 11 come, is covered by none of these readings and has been read by nobody outside the team. No person outside the team has read the proofs or the programs.** [[energy](../experiments/gaproute_bands/reading-energy.md); gap, [first](../experiments/gaproute_bands/reading-gap.md) and [second](../experiments/gaproute_bands/reading-gap-2.md); join, [first](../experiments/gaproute_bands/reading-join.md) and [second](../experiments/gaproute_bands/reading-join-2.md)]

**Constants.** Inputs: a, N, Z, r, C₁, C₂, r₀, r₁, h. Proof parameters for (T11a): s, the 130 plane-wave columns and the polynomials of the frame, ν, the bound 0.642345 of (T11b), the degrees and the cutoffs. In (T11b) to (T11d) s is no proof parameter: they are statements about the operator made with this s. Proved: the ends, the bound of the curvature, e, and the constants of the hypotheses.

**What it does not say.** See the caveat.

- The gap is that of the trial operator. For the self-consistent minimiser see section 12.
- (T11c) is only an upper bound and (T11b) only a lower one, so the gap may be larger. In floats λ₅ is 0.774 and λ₄ is 0.510 at k = 0.
- It gives no total energy, no lattice constant, and no comparison with another structure. That a minimiser exists is not part of this theorem (section 12).

**Weakest link.** The programs. The two halves take the constants, the projectors and the lattice from the same files of ours, so an error there passes every comparison inside `join.py`. Against that stands the second reader's own program, for the gap half only. For the energy there is no second program with error bounds: a float energy on a mesh of 12³ points lies about 1e-9 Ry above the upper end, which would show a gross error and no small one. Beside the proof, not part of it, a model of another family computed E from the definition alone, without our programs or numbers: −6.146605295 ± 2e-9 Ry, which overlaps (T11a) [floats, the ± an empirical allowance, nothing enclosed: [`experiments/argon_blind`](../experiments/argon_blind/README.md)]. So an error in the shared files that moves E by much more than 1e-8 Ry is unlikely. Next, (T11b): without it the lower end of (T11a) has no proof.

## 12. The minimiser: density, gap, and pairs at each k

**Setting.** The models of sections 10 and 11, with their trial densities s and, for argon, V_nl. For a state γ let H_ρ(k) be the operator of section 11 with the density ρ = ρ_γ in place of s, with V up to every cutoff.

**Theorem 12.** In each of the three models the energy has a minimiser γ\* over all states with n pairs in the mean (n = 4 for argon, 1 for fcc and 2 for hcp helium). It is unique up to a set of k of measure zero. It is the projector on the n lowest levels of H\* = H_{ρ\*}, its own operator, at almost every k, and

    (T12a)  inf_k λ₅(H\*(k)) − sup_k λ₄(H\*(k)) ≥ 0.128806   Ry, fcc argon
    (T12b)  inf_k λ₂(H\*(k)) − sup_k λ₁(H\*(k)) ≥ 0.130812   Ry, fcc helium
    (T12c)  inf_k λ₃(H\*(k)) − sup_k λ₂(H\*(k)) ≥ 0.129265   Ry, hcp helium

**What holds without a gap.** For every potential with (P1), (P2) of the note, minimisers exist, over all states and over the states with exactly n pairs at each k, and each of the two problems has one density. Let H° be the operator of the **second** problem. The two least energies are equal if sup λ_n(H°) ≤ inf λ_{n+1}(H°), and the first is strictly lower if not. H\* cannot take the place of H° in this test.

Record: `experiments/minimiser_gap/results.json`, key `gap`.

> **Caveat.** As in Theorems 10 and 11: a mean-field model without exchange and correlation. It is no statement about the band gap of real argon or helium.

**Status of the ingredients.**

- Existence, one density, the distance from s to ρ\* in the Coulomb norm, at most the root of twice the width of the interval, and from it the shift of the levels. [paper: [`minimiser-from-interval.md`](minimiser-from-interval.md), Theorems 1, 2, 4, Lemma 3; the problem with n pairs at each k: Theorem 6]
- The constants of the shift, in balls. [program: `experiments/minimiser_gap/evaluate.py`; some of them are computed a second way in `tests/test_minimiser_gap.py`]
- Taken as given: the two ends of the energy and the gap of the trial operator, from the records of Theorems 10 and 11, and that their lower ends were proved without using ½D(ρ_γ−s, ρ_γ−s).
- **Who has read what.** One reading, only partly blind, by a language model of another family. It asked for repairs of the wording, made since and read only by us. Its own program gave slightly larger lower bounds for the three gaps from the same records. No person outside the team has read it. [[report](../experiments/minimiser_gap/reading.md)]

**Constants.** Inputs and proof parameters: those of Theorems 10 and 11. Proved: the three gaps.

**What it does not say.** The bounds are lower bounds, and the gap may be larger. States with a larger period are covered by Lemma S for the energy, not for uniqueness.

**Weakest link.** The records of Theorems 10 and 11: if an interval or a trial gap is wrong, the line here has no proof.

# 13. Gaps found

What was missing, or stated nowhere in our notes, when they were turned into theorems. "Closed here" means by an argument in this note that no person outside the team has read.

- **G1. Larger periods in the crystals [closed here].** `fcc-lower-strip.md` §8 left open whether a state with a larger period is lower. For this model convexity excludes it: Lemma S, which that section now cites. It matters for Theorem 9, where the fcc cell has one atom and the hcp cell two: without it one could object that hcp had more freedom.
- **G2. The −1 in D_e [closed here].** D_e is defined with −1, and the notes do not say that E₀(R) → −1. Below: P7 gives E₀(R) ≥ −1 − 5/R − 9π²/(4R²). Above: take φ(r₁−A)φ(r₂−B) with φ the ground state of hydrogen. Its energy is −1 plus the Coulomb energy of two neutral spherical atoms at distance R, which by Newton's theorem is exponentially small. By the remark on spin in (M) antisymmetry changes nothing. So E₀(R) → −1.
- **G3. Crystals: the infinite system [open].** All crystal theorems are about periodic states and an energy per cell defined by formulas. We do not prove that E(crystal), or e(crystal) with the ions, is the limit of the energy of large finite pieces. For the reduced Hartree-Fock model with true nuclei such theorems exist (Catto, Le Bris, Lions 2001; Cancès, Deleurence, Lewin 2008) [literature, known to us only through citations; not checked that they cover this pseudopotential and this constant].
- **G4. Crystals: a minimiser [closed on paper, section 12].** Theorems 7 to 11 are about an infimum and do not need a state that attains it. Section 12 has one, and a gap of its own operator. The gap of Theorem 11 is that of an operator made with a trial density.
- **G5. Theorem 9: one functional, four programs [tested, not proved].** (T7b), (T7c), (T8a) and (T8b) come from different programs with their own scaled units. That all four bound the functional (C) with the same V is read from their descriptions and their input constants. A test in floating point, [`experiments/onestate`](../experiments/onestate/README.md), evaluates (C) from its definition, without their code, and calls the functions of `fcclower`, `explicit` (both crystals) and `rhfnband` on the same states: one in fcc, one in hcp, on a 2×2×2 grid. Compared are every V_G + (8π/Ω)ρ_G/|G|² inside the cutoff, the density, 2⨍Tr[H_kγ_k], D(σ,σ)/2, D(ρ−σ,ρ−σ)/2 and the energy put together from them. All agree to 2·10⁻⁵ µRy per atom. One function that sees the same potential in both stackings gets the same energy from the fcc and from the hcp programs. A wrong constant of (C) in one program that stays under the tolerance of the test would move the ground state by about 0.002 µRy per atom [estimate], against the 6.23 of (T9c). Not covered: V beyond the cutoff, the parts of each program that turn a state or a grid into a bound (strips, counts of levels, remainders between grid points, the allowances), and the runs behind the records. Open is a proof. Theorem 10 has the same open point with one program for both crystals; its potential, and the energy of one trial state per crystal, are compared with the same evaluator in `tests/test_gaproute.py`.
- **G6. Bottom of the spectrum against eigenvalue [stated here].** For H2 at the distances where s < 1, P5 bounds inf spec H from below through another operator, and does not show that the bottom of H is an eigenvalue. Theorems 2 and 3 are therefore about inf spec, and no conclusion in them needs more. That neutral molecules bind at fixed nuclei is a known theorem (Zhislin) [literature, not used].
- **G7. Records without numbers.** The certificates of the molecules hold trial functions, not intervals. The intervals of He, Li⁺, H2 and HeH⁺ are pinned in tests. Those of H2⁺ were pinned nowhere, and those of HeH²⁺ to six decimals; the test of this note now runs both programs.
- **G8. Nuclear repulsion.** The levels of H2⁺ and HeH²⁺ leave out Z_A Z_B/R while E₀, e₀ and ρ of the molecules include it. Each statement is right; a reader who combines them must add it.
- **G9. What Lean covers.** The abstract form of P5 is in Lean, but not its use for the operator with s/r₁₂, nor P4, P6 or the 19 numbers. The passage from the infimum over real functions in H¹ to the bottom of the spectrum with complex functions and spin is on paper. The lower end of D_e is not in Lean. Of the gap route (10, 11) Lean has the algebra: Lemma 2, and Lemmas 6, 6' and 7 for one cell, as bounds of a form. Not in Lean: min-max and the spectral theorem, the filling of the zone by cells, C₂ and the error of the projectors for argon, every number of a certificate, and Theorems A and B, so no gap and no energy of a crystal. See [`lean.md`](lean.md#what-stays-on-paper).
- **G10. Hypotheses that only a program sees.** 0 < a < ν (Theorems 1, 2, 6), trial energies below the separators (4, 5), one common μ or (A2) (7, 8), the strip inequalities (7, 8), (H1) to (H3) and the symmetry of v and s (10), and the same with ν = 0.576 Ry in place of 0 (11). If one of them fails, the bound that rests on it has no proof; the upper ends by explicit states do not depend on them. For each the program is meant to refuse to answer, and that refusal is part of what is trusted. It failed once: the checker of Theorem 10 accepted a file without the symmetry, until it was repaired. There the upper end depends on (H2) and on the symmetry too.
- **G11. The interval of H2 at R = 1.4 was not the narrowest one proved [closed, 2026-12-31].** (T1) was −1.174714099 ≤ E₀(7/5) ≤ −1.174473699, from the certificate with 78 functions. The certificate for the same distance in the table of Theorem 2, with s = 1 and so for the same operator, gives both ends of (T1) as it stands now, from one vector and with no new calculation. Theorem 2 still takes its upper bound at R = 7/5 from the old certificate. With the new one the lower end of D_e would rise by about 1.7e-6 Ha; the list that `h2_depth_check.py` reads was not changed, so (T2) and (T3) are as before.
- **G12. Rounded ends in Theorem 9 [closed here].** (T9c) does not follow from the decimals of (T7c), (T8a) and (T8b), only from the fractions behind them. The fractions of (T7c) and (T8b) stood only in the outputs of the runs; they are now in sections 7 and 8.
- **G13. One μ for all k [stated here].** The lower bounds for crystals need more than a gap at each k, see (C). The programs check the common μ. Where the difference of hcp and fcc is stated (`claims.md`, `ion-ion.md` §6.2, `fcc-hcp-helium.md`) it is now named as a hypothesis; the short descriptions of the single energies do not name it.
