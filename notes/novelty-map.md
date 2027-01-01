# What is known, and what we did not find: a map for infinite crystals

1 January 2027. Seven questions about proved statements for the electronic structure of infinite crystals, each checked against the literature, to help choose what we work on. This note continues [prior-art-certified-energies.md](prior-art-certified-energies.md), [prior-art-gap-route.md](prior-art-gap-route.md) and [reading-itin-2026.md](reading-itin-2026.md) and does not repeat them.

**Answer.**

| | Question | Verdict |
|---|---|---|
| 1 | total energy with basis, zone, self-consistency and rounding together | every part is known separately; we did not find all four in one work |
| 2 | bounds on density, density matrix and gap of the self-consistent operator | known with constants that are not computed; we did not find a computable guarantee. For reduced Hartree–Fock (rHF) it looks like a short step |
| 3 | LDA in an infinite basis: existence, minimality, lower bounds | **known in part, more than we expected.** Absorbing the exchange remainder through the gap, with a *global* minimum as the result, is a published lemma for small exchange. The inequality in √ρ is published too. We did not find explicit constants, physical exchange or a computed certificate |
| 4 | frames that are polynomial or analytic in k | topology: settled. Exponential rate controlled by the gap: known. We did not find explicit constants for polynomial frames, or wedge-wise frames |
| 5 | certified energy differences with cancellation | cancellation is proved asymptotically in a 1D model; we did not find a certificate |
| 6 | no indirect gap, and metals | convergence rates are known, constants are not computed; we did not find a certified integral |
| 7 | computer-assisted gaps at all k | **known** in 2D (2009), and for self-consistent discrete models (2026). In 3D the theorem for passing from a grid to all k is known; we could not confirm a finished proof |

Most worth doing, in our judgement: question 3 with explicit constants, question 6, then question 2. Reasons in section 8.

**Labels.** [full]: we read the theorem and its proof. [thm]: we read the theorem and its hypotheses. [part]: passages only. [cited]: known through an abstract, a search summary or another paper. [ours]: our inference, not checked by anyone else. "We did not find" always means: with the searches of section 10.

## 1. Total energy, all four errors together

| Work | Model | Basis | Zone | SCF | Rounding | Place |
|---|---|---|---|---|---|---|
| Gontier and Lahbabi (2016), [1507.00316](https://arxiv.org/abs/1507.00316) | rHF insulator, 3D | no | **yes**, e^(−αL), constants not computed | the model is self-consistent; a stopped loop is not treated | no | Theorem 3.3 |
| Cancès et al. (2020), [1805.07144](https://arxiv.org/abs/1805.07144) | linear, metals too | no | **yes**, constants not computed | no | no | Theorems 4.5, 5.11 [thm] |
| Bordignon et al. (2025), [2409.11769](https://arxiv.org/abs/2409.11769) | convex mean field, periodic | **yes**, if λ_(n+1) is bounded from below | no (their Remark 2.4) | **yes** | no | Assumption 3.2, Corollary 3.3, Theorem 3.7 [thm] |
| Herbst, Levitt and Cancès (2020), [2004.13549](https://arxiv.org/abs/2004.13549) | band energies in a given potential | **yes**, one exception | no | no | **yes** | see the older note |
| Wang and Yang (2026), [2612.27284](https://arxiv.org/abs/2612.27284) | rHF silicon | **yes** | no, fixed mesh | **yes** | **yes** | claims C29–C33; width 2.2e-4 Ha |
| the same | LDA silicon | no | no for the energy | **yes**, near one solution | **yes** | see the gap-route note |
| ours | rHF, fcc Ar and He | yes | yes | yes | yes | [theorems.md](theorems.md), Theorems 10 and 11 |

**Verdict: known in part.** We did not find another row with four times "yes". Two limits on ours: the model has no exchange or correlation, and the proof needs an indirect gap. Bordignon et al. say in section 4.5 that for LDA and PBE silicon their bounds cannot be expected to be guaranteed.

## 2. From an energy or residual bound to the minimiser

**Verdict: known with constants that are not computed; no computable guarantee found.**

- **Energy to density matrix.** For a linear cluster of eigenvalues, Dusson's habilitation of December 2025 ([PDF](https://gdusson.perso.math.cnrs.fr/Dusson_habilitation.pdf), Theorem 2.2.4) relates the error of the density matrix to that of the eigenvalue sum [cited: an excerpt; sections 2.2.3 on nonlinear problems and 2.2.4 on quantities of interest not read]. This is the most likely place for something we missed.
- **Nonlinear, practical.** Cancès, Dusson, Kemlin and Levitt (2022), [2111.01470](https://arxiv.org/abs/2111.01470), Proposition 1: computable error estimates for density matrix and forces. They are asymptotic, not guaranteed [part].
- **Nonlinear, rigorous, not explicit.** Gontier, Lewin and Nazar (2021), [2002.04963](https://arxiv.org/abs/2002.04963), Lemma 29: for small exchange every minimiser keeps a gap above g/4 and a density above α/2. The threshold comes from a continuity argument [full].
- **Explicit, atoms.** Griesemer and Hantsch (2012), [1012.5179](https://arxiv.org/abs/1012.5179), Proposition 3.3: the map from projector to projector is a contraction with an explicit constant over the gap. Hartree–Fock, closed shells, large Z [thm].
- **Gap of the self-consistent operator.** Wang and Yang prove it for the discrete model. They write that they "found no guaranteed bound on a self-consistent KS-LDA gap with computable constants" (p. 58), which agrees with our search. For the continuum they have a conditional statement (Theorem P, claim C40): if 4β²qη ≤ 1 and the gap is preserved, a solution lies in an explicit ball. On silicon the condition misses by a factor of 50 to 180 with the constants they can prove (C46) [thm, in their summary form].

**For rHF, a short step [ours, a sketch].** Let δ bound E(γ) − E(γ\*), linear term included. Convexity leaves ½D(ρ\*−ρ, ρ\*−ρ) ≤ δ and Tr |H−ν|(γ\*−γ)² ≤ δ. The first bounds the change of the potential in the Coulomb norm by √(2δ). An explicit Sobolev constant on the cell turns this into a form bound relative to −Δ, and so into a bound on the gap of H\*. With δ near 1e-8 Ry the shift would be of order 1e-4 Ry times that constant. The constant is not worked out.

## 3. LDA in an infinite basis

### The closest precedent

**Gontier, Lewin and Nazar (2021), [2002.04963](https://arxiv.org/abs/2002.04963), section 3 [full].** Kohn–Sham with exchange −c∫ρ^(4/3), a periodic crystal of point nuclei, full basis, infinite volume.

- **Theorem 26.** For large c the crystal breaks its symmetry. If the model with c = 0 is an insulator, there is c₀\* > 0 below which it does not.
- **Lemma 30.** For small c the periodic minimiser is unique, and it is the **global** minimiser among all (ℓR)-periodic states, for every ℓ.
- **Proof.** With Q = γ − γ_c, the energy difference is at least Tr(H−ε)Q + ½D(ρ_Q, ρ_Q) − cK∫min(ρ_Q², ρ_Q^(4/3)) (their Eq. 77). The last term is absorbed: ∫min(…) ≤ C·Tr(H−ε)Q (Eq. 78). The tools are the splitting of Q into blocks, Bach's inequality Q² ≤ Q₊₊ − Q₋₋ and Lieb–Thirring.

So "the gap absorbs the concave remainder, and the minimum is global" may not be presented as an idea of ours. What is missing there: C, K and the threshold are not computed; the density must have a positive lower bound (pseudo-densities nearly vanish at the ions); there is no correlation and no pseudopotential; c is small, not physical.

### The inequality in √ρ

**Wang and Yang (2026), pp. 58–59 [part: the statements, not the proofs].**

- **C42.** √ρ of a projector is 1-Lipschitz in the projector difference. In symbols, |√ρ′ − √ρ|² ≤ ρ_(Q²) at each point, where Q = P′ − P.
- **C41.** The linearisation remainder of Slater exchange is quadratic, for all ρ ≥ 0, with the best constant 2|v_x′(ρ)|. We read "quadratic" as quadratic in √ρ′ − √ρ. A small calculation of ours agrees with this reading and the constant.
- **C43.** Together they bound the exchange part pointwise, growing like ρ^(−2/3).

They use this for the *potential* in a fixed-point argument, which gives existence near a trial state. We did not find it used for the *energy*, which would give minimality.

**What the energy version would say [ours, a sketch].** For f(ρ) = ρ^(4/3),

f(ρ′) − f(ρ) − f′(ρ)(ρ′−ρ) = h(s) ρ^(1/3) (√ρ′−√ρ)², with s² = ρ′/ρ.

Here h(0) = 1/3, h(1) = 8/9, and h grows like s^(2/3). For projectors Q² = Q₊₊ − Q₋₋. So where h ≤ θ, a sufficient condition for a minimum is that |H−ν| − cθρ^(1/3) ≥ 0 on the occupied block and on the empty block. This is the "modified gap" Q(H − ν − θρ^(1/3))Q ≥ 0 of our question. Three cautions:

1. h is unbounded. Where the trial density nearly vanishes, another estimate is needed, such as the Lieb–Thirring step of the precedent.
2. The Lipschitz step holds for projectors. Fractional occupations need a separate argument.
3. At ρ = 0.1 per bohr³, cθρ^(1/3) with c = 0.739 and θ = 8/9 is 0.30 Ha. The proved rHF gap of argon is 0.065 Ha. Replacing ρ by its maximum is therefore hopeless there; the condition must be tested as an operator inequality. We have not tested whether it then holds for any crystal.

We did not find a condition of this weighted form under "modified gap", "weighted gap" or "√ρ".

### Other results

| Topic | Work | Statement | Limit |
|---|---|---|---|
| coercivity, a priori | Cancès, Chakir and Maday (2012), [1003.1612](https://arxiv.org/abs/1003.1612) | Theorem 4.1: if the second variation is coercive (Eq. 73), a unique discrete minimiser lies nearby for large cut-off, with rates [thm] | coercivity assumed; starts from the exact minimiser; constants not computed |
| the same | Chen et al. (2013), [1108.1891](https://arxiv.org/abs/1108.1891) | Theorem 3.1, Assumption A2 [part] | the same |
| coercivity, algorithms | Cancès, Kemlin and Levitt (2021), [2004.09088](https://arxiv.org/abs/2004.09088) | Assumption 2.3: nondegenerate local minimiser [part] | they write that it is "very hard in most practical situations to check this assumption" |
| second-order conditions | Liu et al. (2014), [1402.5052](https://arxiv.org/abs/1402.5052) | Theorem 2.2; Theorem 2.8: under an explicit gap condition a global minimiser satisfies aufbau [part] | finite matrices; does not certify that a given state is global |
| existence by fixed point | Prodan (2005), [cond-mat/0502065](https://arxiv.org/abs/cond-mat/0502065), Theorem 2 [thm]; Prodan and Nordlander (2003), [cond-mat/0303518](https://arxiv.org/abs/cond-mat/0303518) [part] | locally unique Kohn–Sham solution; for the second, a threshold independent of volume | small coupling; not explicit; the second at positive temperature |
| deformed crystals | E and Lu (2013), Memoirs AMS 1040, through [2309.05118](https://arxiv.org/abs/2309.05118) section 4 [cited] | locally unique solution near a stable crystal | Assumption 4.2: I − L₀ uniformly invertible for *every* supercell. Assumed |
| symmetry breaking | Ricaud (2018), [1703.07284](https://arxiv.org/abs/1703.07284), Theorems 1 and 2 [thm]; Holst et al., [1902.03497](https://arxiv.org/abs/1902.03497), Proposition 2.1, Theorem 2 [part] | periodic Thomas–Fermi–Dirac–von Weizsäcker, and H₂: unique for small exchange, broken for large | not explicit |
| global uniqueness, explicit | Griesemer and Hantsch (2012), Theorems 1.1 and 1.2 [thm] | unique Hartree–Fock minimiser for closed shells, for example Z ≥ 35 with two electrons | atoms, no LDA |
| global certificate, computed | Veeraraghavan and Mazziotti (2014), [1308.0272](https://arxiv.org/abs/1308.0272) [part] | semidefinite relaxation bounds Hartree–Fock from both sides; equal values certify the global minimum | finite basis, molecules, no LDA, no enclosed rounding that we saw |
| existence and aufbau | Manganello (2026), [2612.16872](https://arxiv.org/abs/2612.16872), Theorems A–D; Cancès, Gontier and Perrin-Roussel (2026), [2606.11785](https://arxiv.org/abs/2606.11785), Theorem 5.1 [headings] | ground states exist | no number |
| LDA certificate, discrete | Wang and Yang (2026) | solution unique near the computed one | fixed basis and mesh. Which solution is lowest is an open question of theirs |

**Verdict.**

- **Existence near a computed solution, continuum LDA:** conditional theorem known (Wang and Yang, Theorem P); no crystal closes it.
- **Certified local or global minimum:** known without numbers for small exchange (Lemma 30). We did not find a number.
- **Lower bound on the LDA energy of a crystal or molecule:** we did not find one.
- **Computer-assisted proof for a Kohn–Sham system:** we found none in the full basis. Proofs of that kind exist for the Gross–Pitaevskii equation (for example [2501.13672](https://arxiv.org/abs/2501.13672)) [cited].

## 4. Frames that are polynomial or analytic in k

**Topology: known.**

- An analytic periodic orthonormal frame exists exactly when all Chern numbers vanish: Brouder et al. (2007), [cond-mat/0606726](https://arxiv.org/abs/cond-mat/0606726) [part]. With time reversal and d ≤ 3 this holds, and the frame can be constructed: Fiorenza, Monaco and Panati (2016), [1408.0527](https://arxiv.org/abs/1408.0527), Theorems 3.3 and 3.4 [thm].
- With nonzero Chern numbers a global frame loses smoothness. Monaco et al. (2018), [1612.09552](https://arxiv.org/abs/1612.09552), Theorem 3.5: Wannier functions with ∫|x|^(2s)|w|² finite for every s < 1, and a finite second moment only in the trivial case [thm].
- One function more removes the obstruction. Cornean, Monaco and Moscolari (2019), [1704.00932](https://arxiv.org/abs/1704.00932), Theorem 3.4: m + 1 exponentially localised functions form a Parseval frame for m bands, in a 2D lattice model with rational flux [thm].

**Rate: known in part.** Srivastava (2026), [2604.04338](https://arxiv.org/abs/2604.04338) [thm]:

- Proposition 3.1: a simple eigenpair stays analytic in a complex ball of radius at least gap/(2L), L the Lipschitz constant.
- Theorem 3.3: the best n-dimensional common space for the lowest J bands has error at most C·exp(−β(n−J)^(1/d)), with β set by the gap above band J. Crossings inside the cluster do no harm.
- β and C are described, not given. The result is about a common space for all k, not about the degree of a frame, and about classical waves.

**Cost of zone integrals.** Kaye et al. (2023), [2211.12959](https://arxiv.org/abs/2211.12959), Theorems 1 and 2: exponential convergence with a broadening [part]. These are not enclosures.

**We did not find** a polynomial rate with explicit dependence on gap and number of bands, or anything on a frame for each wedge. [ours] On a wedge the bundle is trivial, because the wedge is contractible. Chern numbers can then obstruct only the matching across faces. A trace integrated wedge by wedge needs no matching, so topology should not obstruct our energy bounds.

## 5. Certified energy differences with cancellation

**Verdict: known in part, in a 1D model.** Cancès and Dusson (2017), [1701.04643](https://arxiv.org/abs/1701.04643), Theorem 1 [thm]: for two delta potentials in 1D, the plane-wave error of an energy difference over the sum of the two errors tends to |α₁−α₂|/(α₁+α₂). So at leading order the cancellation is a constant factor, not a better rate. This is a limit theorem, not a bound at finite cut-off.

- Forces: computable estimates in 2111.01470, not guaranteed.
- Wang and Yang bracket the lattice constant of LDA silicon for the *discrete* model and say it is no bound for the converged one (p. 59).
- Ayala, Choksi and Wirth (2025), [2506.22614](https://arxiv.org/abs/2506.22614): computer-assisted minimisers for classical potentials [cited].
- Our hcp–fcc sign for helium compares two separate intervals. No error cancels in it.

We did not find a two-sided bound in which the errors of two electronic energies cancel.

## 6. No indirect gap, and metals

**Verdict: rates known, constants not computed, no certificate found.** Cancès et al. (2020), [1805.07144](https://arxiv.org/abs/1805.07144) [thm]:

- Theorem 4.5: with interpolation orders p and q on an L-grid, the energy error is at most C(L^(−(p+1)) + L^(−(2q+2))).
- Theorem 5.11: with smearing σ, C(σ^(p+1) + σ^(−(d+1))e^(−ησL)).
- Assumptions 1 and 2: no crossing and no van Hove point at the Fermi level. A certificate would have to *prove* them or do without.
- The potential is fixed. Self-consistency is not covered.

Wang and Yang's programme page (18 November 2026, cached copy) reports that their checker for aluminium cannot close at their settings; that too is the discrete model.

**A direct gap but no indirect one:** our searches found nothing on this case by name.

**An opening [ours, a sketch].** In rHF the lower bound by convexity needs no gap. For any trial density and any ν, the minimum is at least νn − ⟨Tr(H−ν)₋⟩ − ½D(ρ,ρ), plus constants. The gap enters through the zone integral and through the trial state. For a metal the integrand has a kink on the Fermi surface. Cells of k that the surface does not touch keep our exact integral; the others need an enclosure. Their share of the volume falls like the cell size, and the kink makes the error in each of them small. So rHF silicon or a simple metal may be within reach at modest accuracy. The trial state needs exactly n electrons on average, which is a second task.

## 7. Computer-assisted gaps at all k

**Verdict: known.** The plan "enclose at finitely many k, then perturb to all k" belongs to this community.

- **2D photonic crystal.** Hoang, Plum and Wieners (2009), [ZAMP 60, 1035](https://doi.org/10.1007/s00033-008-8021-2): gap proved, with eigenvalue enclosures on a grid and a perturbation argument [cited].
- **2D, dispersive material.** Reimers, KIT dissertation 2011 ([PDF](https://publikationen.bibliothek.kit.edu/1000023126/1721332)): two gaps proved in an example with interval arithmetic, for an eigenvalue problem nonlinear in λ [part].
- **3D photonic crystal, not confirmed.** The passage from a grid to all k is a theorem: Theorems 1.7 and 6.1 of a [KIT dissertation on 3D band structures](https://publikationen.bibliothek.kit.edu/1000018306/1344730) [thm]. That thesis puts *computed* eigenvalues where bounds are needed and says that bounds were not yet available in 3D (section 6.6). The [talk of 2008](https://www.reliable-computing.org/scan08plum.pdf) has "3D" in its title; we saw its slides up to about 29. The paper behind it, Behnke, Brown, Hoang and Plum, [AIP Conf. Proc. 1168, 930](https://pubs.aip.org/aip/acp/article/1168/1/930/865118/A-Computer-Assisted-Band-Gap-Proof-for-3D-Photonic), is unread. **Do not write that no 3D proof exists.**
- **3D in floats.** Itin (2026), see [the reading](reading-itin-2026.md).
- **Self-consistent, discrete.** Wang and Yang (2026): gap of LDA silicon over the whole zone in [0.4146, 0.4856] eV, fixed basis and mesh [part].
- **Computability.** [2407.20353](https://arxiv.org/abs/2407.20353) and [2609.08945](https://arxiv.org/abs/2609.08945) ask what can be decided about spectra at all. Searched by word; we saw no certified gap of a periodic operator.

**Version check of Wang and Yang, 1 January 2027.** arXiv lists v1 and no later one. The [repository](https://github.com/SMU-DIGA/formal-in-silico) named by the paper returns "not found". The [programme page](https://smu-diga.github.io/formal-in-silico-programme/) showed us version 0.5, with news up to 18 November 2026. That copy may be stale. We saw no result there for LDA in the continuum or for a zone integral of the energy.

## 8. Ranking

These are judgements, not findings.

**Most open and worth it**

1. **LDA minimality with explicit constants (question 3).** The qualitative theorem exists, which says the statement is true in some regime and gives the proof to make quantitative. What is missing is what a verifier needs: numbers. The weighted gap condition joins two published pieces that we did not find joined. *Cheap test:* compute in floats the lowest eigenvalue of |H−ν| − cθρ^(1/3) on both blocks for argon and helium in LDA. If it is clearly negative even for helium, drop this form. *Risk:* the region of nearly zero density, where Wang and Yang's density argument failed.
2. **No indirect gap, and metals (question 6).** It opens rHF silicon, which our method now excludes, and metals. Convexity still gives the lower bound, so the remaining problem is an enclosure of an integral with a kink. *Risk:* slow convergence in the cell size, and so wide intervals.
3. **Gap and density of the self-consistent rHF operator (question 2).** The least risky of the three, and it repairs a gap in our own argon statement: the proved gap belongs to a trial operator. *Risk:* it may be thought routine, and it may be in the part of the habilitation we did not read.

Question 5 comes next. The 1D theorem suggests that the gain is a constant factor, large only when the two structures have nearly equal errors. Our phase differences are of that kind, but we know no method.

**Open only because it is uninteresting or hopeless**

- **Uninteresting: explicit best rates for polynomial frames (question 4).** A certificate checks the frame it has. A rate known beforehand saves no step of the proof, and the exponential law is known.
- **Hopeless for now: the global LDA minimum where no gap condition holds.** Symmetry breaking at large exchange is a theorem, so no argument can work for every exchange strength. We know no method for a crystal there except a search over all states.

**Largely closed:** question 7 as a method, and the topology in question 4. Question 1 is closed in rHF with an indirect gap; what remains is questions 3 and 6.

## 9. Not read, and what could change a verdict

1. Dusson's habilitation beyond the opening of chapter 1 and an excerpt (question 2). A download was refused in our session and we did not try another way.
2. The end of the 2008 talk, for the same reason, and the AIP paper behind it (question 7).
3. Wang and Yang's proofs of C40–C45. We read the summary on pp. 58–59. The ledger with full statements is not public.
4. E and Lu, the memoir and [1102.5545](https://arxiv.org/abs/1102.5545) (question 3).
5. The paper on semidefinite bounds beyond its opening pages; its successor [1404.5217](https://arxiv.org/abs/1404.5217); branch-and-bound for Hartree–Fock (Liberti et al. 2005). All from search results.
6. A poster by Kemlin (2024) that reportedly lists metals, density errors and nonconvex models as open. A search excerpt, so not used as evidence.

## 10. The searches

**1 January 2027**, in English; the numbers continue the gap-route note. We did not search MathSciNet, zbMATH or Web of Science. No run of the paid research service was used.

68. guaranteed bounds, Kohn–Sham LDA, nonconvex, 2026
69. computer-assisted existence, Kohn–Sham LDA, Newton–Kantorovich
70. symmetry breaking, periodic Thomas–Fermi–Dirac–von Weizsäcker and Kohn–Sham, Slater exchange
71. analytic Bloch frame, Chern number, polynomial approximation; Parseval frames with one more function
72. zone integration for metals, Fermi surface, error estimate
73. Prodan–Nordlander, periodic Kohn–Sham; insulator as a perturbation of rHF with small exchange
74. certified energy differences, error cancellation, two crystal structures; guaranteed differences and forces 2025–2026
75. computer-assisted gap at all quasimomenta, 3D; photonic band gap proof 3D; Behnke, Brown, Hoang, Plum
76. rigorous lower bound, Kohn–Sham LDA, global certificate; semidefinite relaxation and branch-and-bound
77. second-order sufficient condition, periodic Kohn–Sham
78. Chebyshev or polynomial approximation of Bloch projectors, rate, gap, number of bands
79. E and Lu, deformed crystals, stability condition
80. a posteriori bound, density matrix, rHF, explicit constant; guaranteed density matrix bounds, self-consistent, thesis
81. LDA exchange inequality with √ρ, modified gap, Slater exchange, uniqueness
82. computer-assisted proof, nonlinear eigenvalue problem, Gross–Pitaevskii, Hartree, global minimiser
83. validated integral over the zone, Fermi surface, integrated density of states
84. direct gap, semimetal, band overlap, zone integration, aufbau at fixed k
