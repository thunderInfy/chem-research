# Prior art for certified total energies

2026-12-28. [rhf-local-psp.md](rhf-local-psp.md) ("our result") encloses the energy per cell of an infinite crystal in one model. This note
lists what others have done that is close, and what we may say about it. All searching and reading was done on 28 December 2026.

**Answer.**

- We may not claim a certified reduced Hartree–Fock (rHF) crystal energy with the basis limit and rounding included as ours. Wang and Yang (2026)
  report one for a silicon model on a fixed set of k-points, with an interval about as wide as ours, and their checkers are proved correct in Lean.
- What we found nowhere is a bound on the **k-grid error** joined to the other error parts. Wang and Yang (2026) say in their paper that they do not bound it. That is the
  part of our result we can point at, in the words of section 4.
- Janes and Rendell (2011), now read in full, matters less: it bounds the numerical error of a Hartree–Fock energy of molecules, for given orbitals in a fixed basis (section 3). Section 5 lists what is unread.

**Words.** *rHF*: Hartree–Fock without exchange, which is Kohn–Sham with the exchange-correlation (xc) term set to zero. *Basis*: the error of a finite
set of plane waves or Gaussians. *k-grid*: the error of replacing the integral over the Brillouin zone by a finite sum. *SCF*: the error of stopping
the self-consistency loop. *Rounding*: floating-point error, including that of the eigenvalue solver. *Γ*: the single k-point 0. 1 Ha = 2 Ry.

Labels: **[theirs]** the source says it; **[ours]** we infer it from the source and may be wrong.

## 1. The table

"—" means the question does not arise. Our own result is the first row, for comparison.

| Work | Model | What is bounded | Basis | k-grid | SCF | Rounding | Largest system | How we read it |
|---|---|---|---|---|---|---|---|---|
| Our result, rhf-local-psp.md | rHF, published local pseudopotential, 3D crystal | energy per cell, both sides, width 2.54e-4 Ha | yes | yes | yes | yes, but the checker itself is not formally verified | fcc He, 1 atom, 2 electrons per cell | — |
| Wang and Yang (2026), [arXiv 2612.27284v1](https://arxiv.org/abs/2612.27284), the rHF claims C29–C33 | rHF, model local pseudopotential, 3D | infimum of the discrete energy over all finite plane-wave sets, both sides, width 2.2e-4 Ha | yes | no [theirs]; fixed k-points, Γ only [ours] | yes | yes, checker proved in Lean | fcc Si, 411 plane waves | in full; proofs and data not released |
| same, claims W80–W89 | LDA, published nonlocal pseudopotential | energy per cell of a self-consistent solution of the discrete model, width 8.0e-8 Ha | no | no [theirs], fixed 8×8×8 mesh | yes, the solution is only locally unique | yes, same | fcc Si, cutoff about 10 Ha | in full, as above |
| same, claims C02, C09 | rHF in one dimension | energy with the cutoff limit | yes | no, fixed grid | yes | yes, same | 1D model | in full, as above |
| Bordignon et al. (2025), [arXiv 2409.11769v2](https://arxiv.org/abs/2409.11769), [doi 10.1137/25M1735676](https://doi.org/10.1137/25M1735676) | convex mean-field models, rHF among them; periodic | distance from a computed energy to the minimum | yes, given a bound on the gap | no | yes | no | Si (xc potential frozen), 8 k-points; HF molecule in a box | nearly in full, with appendices A and B |
| Gontier and Lahbabi (2016), [arXiv 1507.00316v2](https://arxiv.org/abs/1507.00316) | rHF, 3D insulators | k-grid error of energy and density | no | yes, exponential rate; constants see section 3 | — | no | theorem, no certified number | sections 1–4 and 6, and 5 up to Lemma 5.5 |
| Cancès et al. (2020), [arXiv 1805.07144v2](https://arxiv.org/abs/1805.07144) | given potential, metals | k-grid and smearing error | no | yes, constants exist but are not computed | — | no | theorem and float tests | in part |
| Herbst, Levitt and Cancès (2020), [arXiv 2004.13549v2](https://arxiv.org/abs/2004.13549) | given potential, not self-consistent | band energies | yes; the bound on the gap assumes exact arithmetic inside the basis | no | no | yes, interval arithmetic, with that exception | Si, one cell | in full |
| Dusson et al. (2023), [arXiv 2008.10871](https://arxiv.org/abs/2008.10871) | linear periodic operators | eigenvalues, by a Feshbach–Schur map | yes, constants not explicit | — | — | no | theory and float tests | in part |
| Liu (2026), [arXiv 2608.25760](https://arxiv.org/abs/2608.25760) | one electron, bare Coulomb, whole space | lowest eigenvalues, both sides | yes | — | — | yes | H₂⁺, linear H₃²⁺ | introduction, sections 2, 3 (to theorem 1) and 11 |
| Chaykin et al. (2016), [Optimization Online 5730](https://optimization-online.org/wp-content/uploads/2016/11/5730.pdf) | molecules, reduced density matrices (RDM) | optimum of the RDM relaxation in a finite basis | no | — | — | yes, for given integrals [ours] | 47 molecules up to 16 electrons, and 8 larger instances | in part: sections 1–3, 5–7 |
| Janes and Rendell (2011), [doi 10.1021/ct200026t](https://doi.org/10.1021/ct200026t) | closed-shell Hartree–Fock, molecules | numerical error of the total energy, for given orbital coefficients in a fixed Gaussian basis | no [ours] | — | no [theirs] | yes, interval arithmetic | (H₂O)₅, 325 basis functions | in full |
| Baskerville (2026), FROST, [doi 10.26434/chemrxiv.15011318/v1](https://doi.org/10.26434/chemrxiv.15011318/v1) | Hartree–Fock atoms | energy, **upper** bound only | one side only | — | one side only | yes, exact integers | He (503 digits), Be (501) | the author's web pages, by keyword; the PDF would not load |
| Užulis and Gulans (2026), [arXiv 2606.20116v3](https://arxiv.org/abs/2606.20116) | full Hartree–Fock, all electrons, crystals | nothing is proved; about 3 µHa per cell estimated from convergence tests | estimated | estimated | estimated | no | 14 solids | abstract, introduction, solids section, k-grid part of the supplement |
| Veeraraghavan and Mazziotti (2014), [arXiv 1308.0272](https://arxiv.org/abs/1308.0272) | Hartree–Fock, molecules | energy in a basis, both sides, by semidefinite programming | no | — | yes | not known to us | not noted | abstract only |
| Gallistl et al. (2024), [arXiv 2402.06311](https://arxiv.org/abs/2402.06311) | Gross–Pitaevskii | ground-state energy, lower bound | yes | — | not known to us | not known to us | not an electron system | abstract only |
| Hoang, Plum and Wieners (2009), [doi 10.1007/s00033-008-8021-2](https://doi.org/10.1007/s00033-008-8021-2) | photonic crystal, linear | a band gap over the whole zone, computer-assisted; no integral over the zone | yes [ours] | yes, for the gap: finite grid and perturbation | — | yes [ours] | not noted | abstract and slides |

## 2. The closest works

### Wang and Yang (2026), "Machine-Checked Triple Correctness of Scientific Simulations"

We read all 95 pages of version 1, main text and appendices, as text extracted from the PDF; of the figures we read only captions and labels. We also read the parts of
their [programme page](https://smu-diga.github.io/formal-in-silico-programme/) that concern rHF. Page numbers are those of the PDF.

**k-grid: not bounded, in their own words.** Appendix R, p. 82: "the error of Brillouin-zone quadrature (Cancès et al., 2020), the k-mesh part of the discretisation, is not bounded
by our three-dimensional certificates, which certify the problem on a fixed mesh." The rest of the paper agrees with this:

- The work list of proof obligations names "Brillouin-zone k-point integration error" (p. 29). Nothing in the paper discharges it.
- Their continuous LDA model still has the same "k quadrature" as the discrete one and "differs from it only by the cutoff" (p. 57).
- In one dimension a supercell energy "equals the k-sampled ground-state energy" (p. 42). That is an identity at a fixed grid, with no step to the infinite crystal.
- Band gaps are bounded over the whole zone, but for the potential found on the fixed 8×8×8 mesh. The effect of refining that mesh, about 1 meV for silicon, is floating point only (p. 58).

**The rHF claims C29–C33.** The paper always cites them as one block and never says what each one states. The claim appears four times:

- Section 3.3, p. 12: "For the reduced Hartree–Fock silicon model the infimum of the discrete energy over all finite plane-wave sets lies in an interval 2.2 · 10⁻⁴ Ha wide (C29–C33)". Table 2, p. 25, repeats it, with level T4.
- Appendix K, p. 50: "the first continuum result is a T4 certificate: for the rHF Si model at 411 plane waves the infimum of the discrete ground-state energy over all finite plane-wave sets lies in
  an interval 2.2 · 10⁻⁴ Ha wide (C29–C33)". T4 is their highest level, a Lean proof that reaches down to the checker that ran.
- Appendix K.2, p. 59: "for reduced Hartree–Fock, which is convex, the continuum limit is certified (C29–C33, T3–T4)". T3 is a Lean proof of the mathematics.

None of these places gives the k-points, the temperature, the value of the energy, or whether it is per cell.

- *Model.* "fcc Si with a model local pseudopotential (not a fitted one), reduced Hartree–Fock at the Γ point and Fermi–Dirac smearing T = 0.01 Ha" (p. 48), certified up to 411 plane waves, a cutoff of about 10 Ha.
- *k-points: Γ only [ours].* Every other result for 411 plane waves is at Γ, and table 13 (p. 92) says "Γ, up to 411 plane waves"; the runs on k-meshes use other sizes.
- *Temperature: zero [ours].* The words are "ground-state energy", and the same model is also certified at zero temperature with 411 plane waves (p. 49).
- *Infimum of what.* Of the "discrete energy", not of a free energy, which the paper names as such elsewhere.
- *Is it the continuum energy?* In one dimension they prove that the infimum over cutoffs "equals the continuum infimum" (p. 41), for a model written in Fourier space. In three dimensions they say "continuum", but state no such theorem
  for the energy. Either way "continuum" means no cutoff, at the same k-points.

**DFTK in their audit.** They ran ABINIT, Quantum ESPRESSO and DFTK 0.8.0 on four discrete problems with "every numerical setting at the program defaults or as in the official tutorials", and "all 33 such runs that gave numbers are outside" (p. 11).
A run counts as outside if any of its plane-wave counts, eigenvalues, gap or energies leaves a very narrow interval, "with no tolerance"; they give no cause specific to DFTK, and with aligned inputs the codes agree with
the certified problem "wherever they converge, apart from energies at the 10⁻⁸ Ha level and below".
This does not affect section 8 of [rhf-local-psp.md](rhf-local-psp.md) [ours]: our runs used DFTK 0.8.2 with stated settings (cutoff 350 Ha, 8³ grid, density change below 1e-10) and a convergence study, and our interval is 5.07e-4 Ry wide.

**They do, we do not:**

- the proofs are checked by a machine, and so is the checker's soundness; ours are paper proofs with one second reading, and ordinary code;
- xc in the local density approximation, and nonlocal pseudopotentials with published parameters, for the discrete model;
- eight valence electrons per cell and small gaps, which are harder than ours, and several materials;
- band gaps over the whole zone for the discrete model, and positive temperature.

**We do, they do not:**

- the step from a finite k-grid to the infinite crystal;
- a published pseudopotential, with its endless Fourier series, in an energy bound that includes the basis limit;
- the energy interval itself is written down, and its certificate can be inspected. Their code and data are announced for release "upon publication", at https://github.com/SMU-DIGA/formal-in-silico; that address gave "not found" on 28 December.

**Fairness.** Our crystal is easy: one occupied band, a wide gap, two electrons, no xc. Our k-grid bound needs that gap. The widths, 2.2e-4 and 2.54e-4 Ha,
are for different models and do not rank the methods. For LDA their continuum argument does not close, as they say themselves, and ours would not even
start: it uses the convexity of rHF.

### Bordignon et al. (2025), "Fully guaranteed and computable error bounds on the energy for periodic Kohn–Sham equations with convex density functionals"

**What they prove.** A computable upper bound on how far a computed energy lies above the minimum, for convex models. It covers a finite plane-wave basis and
an unconverged SCF loop at once. The guaranteed version needs a lower bound on the first unoccupied level; in the numerical tests
the variational value stands in for it.

**What they leave out, in their words.** Section 1: "In this first contribution, we do not (yet) account for the error coming from the iterative eigenvalue solver".
Appendix A, first paragraph: "all the integrals on the Brillouin zone appearing in this appendix are replaced by quadrature rules: this
discretization error is not taken into account here." Rounding is not treated.

**They do, we do not:** a method for a class of models, close to what plane-wave codes do; silicon with eight k-points and a molecule; bounds that are very
tight against a reference calculation (bound over error 1.07 for silicon with eight k-points, 1.02 for the hydrogen fluoride molecule).
Their silicon is not plain rHF: section 4.3 says "Silicon behaves as a metallic system in this approximation", so they freeze a converged xc potential into the external one.

**We do, they do not:** k-grid error, rounding, and a proved lower bound for the levels above the occupied one.

They also write in section 1 that "no guaranteed error bounds have been published to our knowledge, apart from the plane-wave discretization of a toy
Gross–Pitaevskii equation in one-dimension". This was their view in 2025, before Wang and Yang (2026).

### Gontier and Lahbabi (2016), on supercells and k-grids in rHF

**What they prove.** For rHF insulators in three dimensions the k-grid error falls exponentially with the grid size. This is the closest work on the part that sets us
apart. The mechanism of our k-grid bound, equation (4) of [rhf-kgrid-3d.md](rhf-kgrid-3d.md), is theirs in another norm, and we should cite it for that.

**They do, we do not:** a general theorem for every rHF insulator, with an exponential rate, for energy and density.

**We do, they do not:** a number. Their constants for a linear problem are explicit (they call them "very crude"); for the self-consistent problem the text we
read says only that they do not depend on the grid. The gap is a hypothesis there and is proved in ours. Basis and rounding are not treated.

### Liu (2026), one-electron molecules in the whole space

**What it proves.** Interval enclosures of the lowest levels of H₂⁺ and linear H₃²⁺ with the bare Coulomb potential, from a box to all of space, by the
Lehmann–Goerisch method. The author's own statement of precedent is: "To our knowledge no computer-verified (interval-arithmetic) two-sided enclosure of a whole-space
eigenvalue of a Coulomb-singular Schrödinger operator on R3 has been reported."

**It does, we do not:** the true singular potential and the exact Schrödinger equation, so no model error for a one-electron system.
**We do, it does not:** a self-consistent field with more than one electron, and a crystal. Section 11 says that its integrals do not carry over "to an
electron–electron term".

## 3. The five questions

1. **Bounds for total energies.** The rows above. With all constants known, and self-consistency included, we found Wang and Yang (2026) and Bordignon et al. (2025).
   Neither bounds the k-grid error.
2. **k-grid constants.** We found no paper that computes them for a crystal and gets a guaranteed number. Gontier and Lahbabi (2016) have explicit ones for the linear problem. Cancès et al. (2020)
   prove that constants exist.
3. **Computer-assisted proofs and lower bounds.** Rounding is included in Wang and Yang (2026), Liu (2026), Chaykin et al. (2016), and, with the exception in the
   table, Herbst, Levitt and Cancès (2020). Chaykin et al. (2016) say in section 1 that "All rounding errors" are taken into account; their number is a bound for the RDM
   relaxation in a finite set of orbitals, not for the molecule. Older Temple bounds for helium, such as Bazley (1960), we know only as cited by Liu (2026). Fefferman and
   de la Llave (1986) and Fefferman and Seco used interval arithmetic for questions about atoms and the stability of matter; unread.
4. **Janes and Rendell (2011).** The title is "Placing Rigorous Bounds on Numerical Errors in Hartree–Fock Energy Computations", by Pete P. Janes and Alistair P. Rendell, J. Chem. Theory
   Comput. 7(6), 1631–1639. We have read it in full. It bounds the total energy of closed-shell molecules, exchange included, in a Gaussian basis. Interval arithmetic covers the one- and two-electron
   integrals, the Fock matrix, the nuclear repulsion and the sum (p. 1633); the truncation in the interpolated Gamma function is bounded too, and so can be the effects of integral screening and of single precision.
   *Self-consistency is not covered.* The orbital coefficients come from an ordinary floating-point SCF code, and the interval is for the energy of these coefficients. In their words (p. 1638): "This work does not consider how accurate a solution these
   coefficients are to the SCF problem, or indeed whether the solution represents the true ground state." They announce another publication on both questions.
   *Nothing is said about the basis limit* [ours]: the size of the basis is only a parameter. There are no crystals and no k-points.
   The examples are water clusters with up to 325 basis functions, and alanine, serine and cytosine in the tests of screening, precision and interpolation. In double precision, without screening, the width relative to the energy is 10^−12.6 to 10^−10.5 for the clusters (table 1),
   and the interval code is about 10 to 25 times slower than floats (p. 1635). Their numbers for 10,000 basis functions are extrapolated by regression and are not bounds.
   Baskerville (2026) describes the paper as "interval-arithmetic bounding of rounding errors in basis-set HF", which fits.
5. **Formal verification.** Wang and Yang (2026) is by far the closest. Marques, D'Amico and Pittalis (2026), [arXiv 2611.32370](https://arxiv.org/abs/2611.32370), prove theorems of lattice density
   functional theory in Lean, with no energies (abstract and start of the introduction). We also saw a partly formal proof on the Lieb–Oxford bound, [arXiv 2612.12980](https://arxiv.org/abs/2612.12980),
   and two GitHub repositories with Lean proofs about Hartree–Fock kinetic energies (`CXY-one/hf-kinetic`, `hyperammonemia/hartree-fock-kinetic-witness`), as search hits only. We found nothing in Coq or Isabelle.

## 4. What we may say

The sentence:

> In what we read (searches of 28 December 2026), we found no earlier enclosure of the energy per cell of an infinite crystal that covers the k-grid error together
> with basis truncation, self-consistency and rounding. The closest work is Wang and Yang (2026), whose machine-checked interval for a reduced Hartree–Fock
> silicon model covers the basis limit, self-consistency and rounding, for a model potential on a fixed set of k-points; they state that the k-grid error is not bounded.

The words on the k-grid rest on their p. 82, quoted in section 2. Do not write "at Γ" or "at zero temperature" as their statement: we infer both.

The two sentences belong together. The first alone would hide the nearest work. A paper should also say that the model is rHF for a wide-gap crystal with one occupied band.

What we may **not** say:

- that ours is the only certified crystal energy, or the only one with the basis limit included;
- that we are more accurate than Wang and Yang (2026), or more trustworthy: their proofs are formally checked and ours are not;
- that the exponential k-grid bound is our idea;
- anything about precedent for real materials, or for Kohn–Sham with xc, where our result says nothing;
- "new" or "first".

## 5. Unread, and what could change the conclusion

Most important first.

1. **The certificates and Lean statements behind C29–C33.** Not released. They would settle the k-points, the temperature, the value of the energy and what "continuum" means there. The k-grid is settled for version 1 of the
   paper, but it is on the authors' work list, so a later version could bound it. Look again before any paper.
2. **Two companions of Janes and Rendell (2011)**: Gaussian integrals with intervals (2008), [doi 10.1109/CSE.2008.14](https://doi.org/10.1109/CSE.2008.14), and global optimisation of closed-shell
   Hartree–Fock (2013), [doi 10.1007/s10898-012-9868-5](https://doi.org/10.1007/s10898-012-9868-5). The second is probably the publication announced in 2011 [ours]. It could matter for "self-consistency", but hardly for crystals.
3. **Gontier and Lahbabi (2016), section 5 after Lemma 5.5.** The self-consistent constants might be more explicit than we say.
4. **Lower bounds for few-electron atoms**, for example [doi 10.1021/acsphyschemau.1c00018](https://doi.org/10.1021/acsphyschemau.1c00018), and Bazley (1960). These concern the full Schrödinger equation, not crystals.
5. The journal version of Chaykin et al., [doi 10.1021/acs.jctc.0c00497](https://doi.org/10.1021/acs.jctc.0c00497).
6. Seen only as search hits or abstracts: [arXiv 2511.06957](https://arxiv.org/abs/2511.06957) and [arXiv 2410.04943](https://arxiv.org/abs/2410.04943), which cite Bordignon et al. (2025);
   [arXiv 2111.01470](https://arxiv.org/abs/2111.01470); [arXiv 2104.09575](https://arxiv.org/abs/2104.09575); McBee (2026, Zenodo), an enclosure for the 8×8 Hubbard model; Dusson and Maday (2017); Maday and Turinici (2003).
   Wang and Yang (2026) also cite Cancès, Chakir and Maday (2012) and Cancès et al. (2017), unread too. They cite nothing on k-grid bounds beyond Cancès et al. (2020), which is in the table.

## 6. The searches

All on 28 December 2026. Papers citing [arXiv 2409.11769](https://arxiv.org/abs/2409.11769) were also looked up on Semantic Scholar: three hits, one unrelated. Wang and Yang (2026) was not among them, so that index
lags. We did not search MathSciNet, zbMATH, Web of Science or theses, nor in any language but English.

Web search:

1. guaranteed error bounds total energy Kohn-Sham reduced Hartree-Fock plane-wave discretization a posteriori fully guaranteed
2. Janes Rendell rigorous Hartree-Fock interval arithmetic guaranteed bounds energy 2011
3. computer-assisted proof interval arithmetic Schrödinger operator eigenvalue atoms molecules electronic structure rigorous bounds
4. formal verification quantum chemistry Lean Coq Isabelle Hartree-Fock density functional theory proof assistant
5. FROST certified Hartree-Fock limits helium beryllium rigorous two-sided bounds complete basis set lower bound Baskerville
6. papers citing "Fully guaranteed and computable error bounds on the energy for periodic Kohn-Sham equations with convex density functionals"
7. Brillouin zone sampling error explicit constants guaranteed k-point grid error bound insulator reduced Hartree-Fock computable
8. machine-checked proof Lean density functional theory total energy plane-wave crystal certified interval 2026
9. rigorous lower bounds ground state energy semidefinite programming reduced density matrix rounding errors verified interval Chaykin Jansson Keil
10. computer-assisted proof existence solution Hartree-Fock OR Kohn-Sham OR Thomas-Fermi equations interval arithmetic Newton-Kantorovich periodic
11. computer-assisted proof band gap periodic Schrödinger operator verified eigenvalue enclosure Brillouin zone interval arithmetic crystal
12. Fefferman Seco interval arithmetic atomic ground state energy large Z computer-assisted proof; stability of matter Fefferman de la Llave
13. certified ground state energy helium atom lithium rigorous lower bound interval arithmetic Lehmann-Goerisch Temple rounding errors 2025 2026
14. Lean 4 formalization quantum chemistry Hartree-Fock energy verified Gaussian integrals formal proof exchange-correlation functional exact conditions
15. rigorous computable bound Brillouin zone sampling error total energy per unit cell infinite crystal explicit constants verified numerics
16. "formal-in-silico" SMU-DIGA programme trust ledger reduced Hartree-Fock silicon continuum limit energy interval Lean
17. Janes Rendell "Deterministic global optimization in ab-initio quantum chemistry" interval arithmetic Hartree-Fock guaranteed global minimum abstract
18. certified total energy crystal Hartree-Fock OR Kohn-Sham two-sided bounds complete basis set and thermodynamic limit interval arithmetic 2025 2026 arXiv

A second search service:

19. Janes Rendell "Placing Rigorous Bounds on Numerical Errors in Hartree-Fock Energy Computations" full text pdf thesis ANU
20. Janes thesis Australian National University rigorous error bounds Hartree-Fock interval arithmetic electronic structure pdf open access

Some entries of the table (Dusson, Veeraraghavan, Gallistl, Hoang, Cancès) come from the reading for earlier notes: [dft-scoping.md](dft-scoping.md), [rhf-1d.md](rhf-1d.md), [rhf-kgrid-1d.md](rhf-kgrid-1d.md).
