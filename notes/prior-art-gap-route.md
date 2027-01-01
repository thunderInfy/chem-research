# Prior art for the gap route, the argon interval and the hcp–fcc difference

1 January 2027. This note continues [prior-art-certified-energies.md](prior-art-certified-energies.md), which treats results A to C. Here are three more. We searched for work that takes something away from us, not for support.

- **D. The argon interval.** −6.14660530423489 ≤ E ≤ −6.14660529430144 Ry per cell, width at most 9.934e-9 Ry ([theorems.md](theorems.md#11-fcc-argon-by-the-gap-route), Theorem 11; [record](../experiments/gaproute_bands/README.md)).
- **E. The gap route**, the method behind D and behind the narrow helium intervals ([gap-route.md](gap-route.md), [gap-route-general.md](gap-route-general.md), [gap-route-projectors.md](gap-route-projectors.md)).
- **F. The energy difference** of hcp and fcc helium, with a proved sign ([fcc-hcp-helium.md](fcc-hcp-helium.md)).

**Answer.**

- **E: nearly every step is known.** Convexity plus residual over gap is published for this kind of model (Bordignon et al. 2025). The overlap 2 − S and one level ν are from 1994. A small common basis for all k, with H a polynomial in k, is from 1996.
  A gap for all k from finitely many k was proved with interval arithmetic in 2008. A float program of November 2026 tests cubes of k at their corners with a Schur complement, which is near to our Lemmas 6 and 7.
  What we did not find is the combination: a trial frame that is a polynomial in k, put into such a bound, and the zone integral then done exactly.
- **D: we found no other interval for the total energy of a crystal over the whole zone, with any pseudopotential.** But Wang and Yang (2026) have proved *band gaps* over the whole zone for silicon, GaP and AlP, with nonlocal projectors, four occupied bands and LDA.
  They do this for the self-consistent operator of a discrete model. Our bound on the gap of argon is for the operator of a trial density. Theirs is checked in Lean, ours is not.
- **F: we found no other proved energy difference of two crystal structures in an electronic model.** Proved comparisons of lattices exist for classical energies (Muratov and Novaga 2026).

Words and the labels **[theirs]** and **[ours]** are as in the older note. "Read through a tool" means: a web reader gave us the text or answered from it, and we did not see the typeset page. *Frame*: the n trial functions at each k, not orthonormal.

## 1. The closest work

### D. The argon interval

Ours: fcc argon, a = 10.04 bohr, rHF (no exchange, no correlation), GTH-PADE-q8 with nonlocal projectors, 4 bands. Basis, k-grid, SCF and rounding are bounded. E leaves out the Ewald energy and the G = 0 constant.
For the operator H of a trial density, λ₅(H(k)) ≥ 0.642345 Ry and λ₅ − λ₄ ≥ 0.1304288 Ry at every k. This is not shown for the operator of a minimiser. The proofs are on paper.

| Work, and what we read | What it proves | Basis / k-grid / SCF / rounding; width; code or proof | Ours adds | It has, we lack |
|---|---|---|---|---|
| **Wang and Yang (2026)**, gaps. [arXiv 2612.27284](https://arxiv.org/abs/2612.27284), [PDF of 22 December](https://smu-diga.github.io/formal-in-silico-programme/assets/paper.pdf) pp. 14–15, 31, 52–57, 64, 89; [programme page](https://smu-diga.github.io/formal-in-silico-programme/) in part | indirect gaps over the whole zone, both sides, LDA with nonlocal GTH projectors, four occupied bands: Si [0.4146, 0.4856] eV, GaP [1.4668132, 1.5377628] eV, AlP [1.4071305, 1.4780513] eV; GaAs at a low cutoff [0.188, 2.202] eV | **no** (fixed cutoff) / all k for the gap, but the potential comes from a fixed mesh / yes / yes; 0.071 eV for the first three; checker proved in Lean; code not public | the infinite basis; a total energy | the gap of a *self-consistent* operator; xc; three materials; small gaps; machine-checked proofs |
| **the same**, energies | LDA silicon [−7.928721861, −7.928721780] Ha per cell, with the Ewald term (p. 54) | no / **no**, fixed 8×8×8 mesh / yes, near one solution / yes; 8.0e-8 Ha | basis and k-grid | xc; the ion energy inside the certificate; Lean |
| **Bordignon et al. (2025)**, [arXiv 2409.11769v2](https://arxiv.org/abs/2409.11769): nearly in full | how far a computed energy lies above the minimum, convex models. Silicon with GTH, 1 and 8 k-points | yes, given a bound on the gap / no [theirs] / yes / no | k-grid; rounding; a proved bound for the next level | a bound made for what plane-wave codes do |
| **Herbst, Levitt and Cancès (2020)**, see the older note | bands of silicon with GTH projectors, at chosen k | yes, with one exception / no / no / yes | total energy; all k | silicon |

So the answer to "is there an enclosure for a crystal with a nonlocal pseudopotential and several bands over the whole zone?" is **yes for gaps, and we found none for the total energy**.
Our width of 5.0e-9 Ha and theirs of 8.0e-8 Ha are for different models and do not rank the methods.

### E. The gap route

No single work has the whole route. These take most from it.

| Work, and what we read | What it has of our route | What it lacks of it |
|---|---|---|
| **Bordignon et al. (2025)**: PDF, sections 2, 3, 4.1 and the start of appendix A; the rest through a tool | The core of our energy bound. Lemma 3.1 (p. 9) writes E(γ₂) − E(γ₁) as a linear term minus the convexity defect. With convexity and a good μ, E(γ₂) − E(γ₁) ≤ Tr((h + V_ργ₂ − μ)γ₂) (eq. 3.5, p. 10). μ comes from a residual and a lower bound of the next level. Theorem 3.7 (p. 15) joins it with the SCF error | the density in V is that of the trial state, ours may be any; orthonormal orbitals; finitely many k; the next level is a variational value in the tests |
| **Mauri and Galli (1994)**, [arXiv cond-mat/9404089](https://arxiv.org/abs/cond-mat/9404089): through a tool | Replaces S⁻¹ by a cut series in 1 − S and proves that the energy can then not fall below the true one, if H − η is negative on the orbitals (eqs. 3, 5–7). This is the sign argument of our upper bound, with η for our ν | k, and a bound from below |
| **Hoang, Plum and Wieners (2009)**, [preprint of 2008](https://publikationen.bibliothek.kit.edu/1000007941/246229), sections 5 and 6 | A gap for **all** k from finitely many k: eigenvalue bounds on a grid, and a ball around each k by perturbation (theorem 7, p. 10). Interval arithmetic "guaranteeing a full rounding error control" (p. 10). The gap contains (18.2, 18.25), between bands 3 and 4 (p. 12) | 2D, a scalar photonic operator; no projectors, no energy |
| **Itin (2026)**, [arXiv 2611.32789](https://arxiv.org/abs/2611.32789) (v1 of 24 November, v2 of 14 December): v2 in full, v1 pp. 8–16; [our reading](reading-itin-2026.md) | Very near to our Lemmas 6 and 7. Cubes cover the 3D zone. The lowest eigenvalue of an affine block "is concave", so its extremes "lie at its 8 corners"; the other bands are "held off", and a Schur complement with Courant–Fischer gives bounds "everywhere in a cube" (S5) | floats, "not proofs for Maxwell's equations" [theirs]; a finite plane-wave model; photonic crystals |
| **Wang and Yang (2026)**, pp. 52–53 | Gaps for all k in 3D with nonlocal projectors. Cubes of k that share trial vectors; "the nonlocal part bounded by a mean-value form of the separable GTH kernel"; a count "of Lehmann type, proved in Lean" for the next level | the infinite basis; a zone integral of the energy |
| **Hutchinson and Prendergast (2014)**, [arXiv 1402.7366v2](https://arxiv.org/abs/1402.7366): most of it | After Shirley (1996): one reduced basis for the whole zone, in which the kinetic matrix is an exact quadratic polynomial in k (eqs. 9–12), and projectors reduced too | an error bound |
| **Wiesenekker and Baerends (1991)**, [abstract](https://iopscience.iop.org/article/10.1088/0953-8984/3/35/005/meta) | Integrals over the 3D zone of quadratic interpolants, done to "machine accuracy" | a bound for the interpolation error, as far as the abstract says; in ours the integrand *is* the polynomial |

### F. The difference of hcp and fcc helium

Ours ([theorems.md](theorems.md#10-the-gap-route-both-crystals-in-narrow-intervals), Theorem 10): e(fcc) − e(hcp) is in [9.22706, 9.26570] µRy per atom. Here e is the total energy of the model, **with the ion-ion energy**, so hcp is lower than fcc in this model.
The electrons alone favour hcp, by 107.418 to 107.457 µRy per atom. The ions alone favour fcc, by 98.191 µRy per atom ([ion-ion.md](ion-ion.md), section 6.1). The interval is what is left.
The limits: reduced Hartree–Fock, so no exchange and no correlation; a local pseudopotential; fixed nuclei and no zero-point motion; ideal c/a; one density. Nothing is said about real helium.

| Work, and what we read | What it proves | Ours adds | It has, we lack |
|---|---|---|---|
| **Muratov and Novaga (2026)**, [arXiv 2610.29732v1](https://arxiv.org/abs/2610.29732): through a tool | with interval arithmetic: bcc has the lowest renormalized Coulomb energy of *all* 3D Bravais lattices of one density | electrons; hcp, which is no Bravais lattice | a minimum over a continuum of lattices, not a comparison of two |
| **Yang and Ren (2021)**, [arXiv 2111.15419](https://arxiv.org/abs/2111.15419): through a tool | nothing is proved. For solid argon, fcc lies below hcp by about 3.6 µHa, in the random-phase approximation | proof | correlation and the quantity of physical interest |

Two intervals that do not overlap give the sign. That step is trivial, and we claim nothing for it. We found no method that proves such a difference with the common errors cancelled, and ours does not do so either.

## 2. Where each ingredient is known from

| Ingredient | Known from | What is left to us |
|---|---|---|
| Energy bounded below by a linear problem in a trial density (Lemma 1) | Bordignon et al. (2025), lemma 3.1 and corollary 3.3. It is the convexity of the Hartree term. We did not settle who used it earliest: it is surely older [ours], and our searches gave no page that we could quote | nothing; the free choice of s is a small variation |
| Sum of n eigenvalues ≥ trace − residual²/gap (Lemma 2, Proposition 1) | the works named in [gap-route.md](gap-route.md) section 2; for sums of eigenvalues Cancès et al. (2020), [arXiv 2008.04140](https://arxiv.org/abs/2008.04140), theorem 4.1 (excerpt); Garrigue and Stamm (2024), [arXiv 2408.11924](https://arxiv.org/abs/2408.11924), for reduced bases with a parameter (abstract and excerpt) | nothing |
| Frame not orthonormal, 2 − S for the inverse, one level ν | Mauri and Galli (1994); Kim, Mauri and Galli (1994), [arXiv mtrl-th/9412006](https://arxiv.org/abs/mtrl-th/9412006): Q = 2I − S (in part, through a tool) | the explicit error 2m̄q/(1−ε), and the lower bound in the same frame |
| One small basis for the whole zone | Shirley (1996), through Hutchinson and Prendergast (2014); Pau's thesis on reduced bases for bands, [MIT](https://dspace.mit.edu/handle/1721.1/40376) (excerpt) | coefficients that are explicit polynomials in k, as input of a proof |
| Exact integrals over the zone | of interpolants: Wiesenekker and Baerends (1991) | the integrand is the bound itself, so no k-grid error is left. We found this in none of what we read |
| λ_{n+1} ≥ β between the mesh points (Lemmas 6, 6', 7) | the plan: Hoang, Plum and Wieners (2009). In 3D with projectors: Wang and Yang (2026). Corners, concavity and Schur complement: Itin (2026), in floats ([step by step](reading-itin-2026.md#2-step-by-step)). Explicit Lipschitz constants on a grid of k: Ben-Artzi et al., [arXiv 2104.09575](https://arxiv.org/abs/2104.09575) (in part) | \|k\|² taken out exactly, curvature C₂ for the projectors, the coupling to infinitely many waves |
| Operator bounds for separable projectors (projector note) | Bordignon et al., remark 4.1 (p. 17): the largest projection coefficient bounds the norm. Wang and Yang: mean-value form | the second derivative in k (C₂) and the Taylor error for all waves. We found no published constant for either |
| Interval or ball arithmetic | common in this field, see the older note | nothing |

Also seen, and less near. Watson and Luskin (2021), [arXiv 2104.06499](https://arxiv.org/abs/2104.06499) (abstract), prove a magic angle of a graphene model with control of rounding; it is no gap at all k. For the almost Mathieu operator there is a [computer validation of open gaps](https://www.sciencedirect.com/science/article/pii/S1007570425008160) (abstract, excerpt).
Behnke, Hoang and Plum worked on a 3D photonic crystal in [slides of 2008](https://www.reliable-computing.org/scan08plum.pdf) (read through a tool). The verified gap on those slides is the 2D one: 100 k-points and about 90 h. For Hill's equation one search gave nothing of use.

## 3. Wang and Yang again, 1 January 2027

- **Version.** arXiv still has version 1 only. The PDF on the programme page is still that of 22 December, 102 pages. Their GitHub address still gives "not found".
- **k-grid.** The k-mesh error "is not bounded by our three-dimensional certificates" (p. 89). The certified object is "the discrete problem: GTH-LDA at the chosen cutoff, k mesh and integration grid" (pp. 14–15). We found nothing on their pages that changes this. Two reads of the programme page gave different states of it, so we may have missed a recent entry.
- **More than silicon: yes.** Gaps over the whole zone also for GaP and AlP, and a wide one for GaAs. The older note did not name them.
- **Effort.** The silicon gap took 939 CPU hours [theirs]. Our fine argon run took 1.8. The tasks differ: theirs is a self-consistent gap to 0.07 eV, ours an energy with a rough bound on a level.
- **Energy identity.** For their LDA energy they use "an identity at the solution": the energy is a band sum plus a correction "first order in the band-sum error and second order in the distance to the trial matrix" (pp. 53–54). That is close to our Lemmas 1 and 2, and it also works without convexity, near one solution.

## 4. What we may write

**D.**

> In what we read (searches of 28 and 30 December 2026 and 1 January 2027), we found no earlier enclosure of the total energy per cell of a crystal with a nonlocal pseudopotential that covers basis, Brillouin zone, self-consistency and rounding.
> Wang and Yang (2026) prove band gaps over the whole zone for silicon, GaP and AlP with nonlocal pseudopotentials and LDA, at a fixed cutoff and with machine-checked proofs; for the total energy their k-mesh is fixed.

Say in the same place: reduced Hartree–Fock, no exchange and correlation, fixed lattice, electronic energy without the Ewald energy and the G = 0 constant, proofs on paper.

**E.**

> The bound combines known steps: convexity with a residual and a gap (Bordignon et al. 2025), an approximate inverse overlap (Mauri and Galli 1994), a common reduced basis for all k (Shirley 1996), and a gap at all k from finitely many (Hoang, Plum and Wieners 2009).
> Here the trial frame is a polynomial in k, so the bound is integrated exactly over the zone and no k-grid error is left. We found this combination in none of what we read (searches of 1 January 2027).

Shirley (1996) is cited through Hutchinson and Prendergast (2014) until somebody has read it. Where the step between mesh points is described in detail, cite Itin (2026) and Wang and Yang (2026) too; for Itin, [the reading](reading-itin-2026.md#5-how-to-cite-it) has a sentence to use.

**F.**

> In this model the total energy of hcp helium, with the ion-ion energy included, is lower than that of fcc helium at the same density, by 9.227 to 9.266 µRy per atom. The sign is proved.
> The model is reduced Hartree–Fock, without exchange and correlation, with a local pseudopotential, fixed nuclei and no zero-point motion, at ideal c/a and one density. It says nothing about real helium.
> We found no other proved energy difference between two crystal structures in an electronic model in what we read (searches of 1 January 2027). For classical lattice energies such proofs exist (Muratov and Novaga 2026).

What we may **not** say:

- "new", "first" or "only", for any of the three;
- that the method, or any one step of it in the table of section 2, is our idea;
- that nobody has proved a statement over the whole zone with a nonlocal pseudopotential or several bands: Wang and Yang have;
- "the band gap of argon is proved". The bound is for the operator of a trial density;
- that our narrow width makes us more accurate or more trustworthy than Wang and Yang;
- "the total energy of argon" without saying that the ion energy is left out;
- that hcp is the stable structure of helium in nature, or the lowest of all structures in the model. We may say that hcp is lower than fcc in the model with ions, at ideal c/a and the one density; only these two structures were compared;
- that the route works for insulators in general: it needs an indirect gap, and silicon has none in this model.

## 5. Unread, and what could change the conclusion

1. **Itin's program `certify3d.py`.** We found no public copy; the paper offers data and code on request, and we did not ask. The paper itself (v2) is now read in full ([the reading](reading-itin-2026.md)). Also unread: v1 outside pp. 8–16, and the works it cites, except those that this note names as read.
2. **Wang and Yang: the Lean statements and certificates** of the gap claims W52–W66, W192 and W300. Not public. Look again before any paper.
3. The source of the density inequality. The Scott-correction papers of the 1980s (Hughes; Siedentop and Weikard) bound the energy of atoms from below and may use it. Seen as citations only. Frank, Merz and Siedentop, [arXiv 2204.10081](https://arxiv.org/abs/2204.10081), searched for words only.
4. Zaremba (1990) and Robertson and Farid on extremal properties of the Harris–Foulkes functional: titles only. They may state the lower bound for the case without xc. An [encyclopedia page](https://en.wikipedia.org/wiki/Harris_functional) says only that the error is of second order.
5. E. L. Shirley, Phys. Rev. B 54, 16464 (1996), and Prendergast and Louie, [Phys. Rev. B 80, 235126](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.80.235126) (abstract only). Pau's thesis beyond the excerpt: the reduced-basis error there may be bounded more strictly than we saw.
6. Mauri, Galli and Car, Phys. Rev. B 47, 9973 (1993), by citation. Wiesenekker and Baerends (1991) beyond the abstract, and a [paper of 2005 on quadratic and cubic tetrahedra](https://www.sciencedirect.com/science/article/abs/pii/S0010465505000603) (excerpt).
7. Behnke, Brown, Hoang and Plum, [AIP Conf. Proc. 1168, 930](https://pubs.aip.org/aip/acp/article/1168/1/930/865118/A-Computer-Assisted-Band-Gap-Proof-for-3D-Photonic): the paper behind the 3D slides, a search hit. It may have a proved gap in 3D.
8. Lattice sums for hcp and fcc, [arXiv 2107.11380](https://arxiv.org/abs/2107.11380), [2406.09635](https://arxiv.org/abs/2406.09635), [2504.07338](https://arxiv.org/abs/2504.07338): excerpts only. We saw no certified sign there, but for pair potentials one may exist.

## 6. The searches

**1 January 2027**, in English only; the numbers continue the older note. We did not search MathSciNet, zbMATH, Web of Science or catalogues of theses.

Web search:

45. computer-assisted proof of a spectral gap for all quasimomenta, periodic Schrödinger operator
46. reduced basis method for band structures, Bloch, a posteriori bound, Taylor, k·p
47. rigorous comparison of fcc and hcp lattices, computer-assisted, Lennard-Jones
48. Hoang, Plum and Wieners: extensions, three dimensions
49. lower bound of reduced Hartree–Fock from a dual problem with a trial density
50. Watson and Luskin, magic angle, computer-assisted
51. Kim, Mauri and Galli, energy functional with 2 − S
52. Harris functional as a lower bound of the Kohn–Sham energy; Foulkes and Haydock
53. Brillouin-zone quadrature, exponential convergence, certified polynomial interpolation

The second search service, by topic:

54. gap for all k in moiré models; verified band gap at every quasimomentum
55. nonorthogonal orbitals, inverse overlap 2I − S; generalized Wannier functional
56. Harris functional with convex Hartree term; dual principle in Thomas–Fermi theory
57. Shirley's optimal basis; k·p over the full zone with nonlocal potentials
58. guaranteed error of energy differences between crystal structures; rigorous lattice sums of hcp and fcc
59. D(ρ − σ) ≥ 0 and a one-body lower bound; coherent states in reduced Hartree–Fock
60. dual form of reduced Hartree–Fock; Zaremba on extremal properties; lower bound by linearisation
61. Hill's equation, computer-assisted gaps; guaranteed bands at all k with nonlocal pseudopotentials
62. Temple–Lehmann bound for sums of eigenvalues; residual and gap for frames that are not orthonormal
63. tetrahedra with quadratic k·p interpolation; rigorous bounds for Kleinman–Bylander and GTH projectors
64. guaranteed energy difference of two structures; cancellation of plane-wave errors
65. one-body lower bound of atomic energies from a chosen density, Scott correction
66. computer-assisted proof of a gap in a 3D photonic crystal; honeycomb operators; verified Chern numbers (this found Itin 2026)
67. bands concave in k after |k|² is taken out; bounds on a simplex from its vertices; matrix inequalities for band gaps

References followed: those of Mauri and Galli, Hutchinson and Prendergast, Itin, and Muratov and Novaga, as far as they concern these steps.
