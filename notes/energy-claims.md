# Checking a claimed total energy of a crystal

2026-12-29. Someone states a total energy for one of our two helium crystals, with a tolerance. `src/chemcert/energy_claim.py` answers VERIFIED,
REFUTED or UNKNOWN from an interval that we have certified before. Those intervals ([rhf-local-psp.md](rhf-local-psp.md), section 8, and
[nband-zone.md](nband-zone.md), section 11) leave out two constants that a program adds to its total energy. This note encloses both.

Labels: **[proven]** on paper here, **[tested]** by a program in the repository, **[float]** ordinary floating point. The proofs of the tails
were read by a second language model (2026-12-29), which found no error. No person has refereed them and they are not formally verified.

## 1. The numbers

Per primitive cell, in Ry. The balls come from `src/chemcert/ewald.py` with python-flint at 192 bits, η = 0.4 bohr⁻¹. They are **[proven]**, given the code, FLINT
and formula (1), which we take as known.

| | fcc, a² = 54.76 bohr², 1 atom | hcp, a² = 27.38 bohr², c²/a² = 8/3, 2 atoms |
|---|---|---|
| Ewald energy | −2.4783038238452981985409, radius 8.5e-22 | −4.9564112656607140244230, radius 1.8e-21 |
| G → 0 rest | −1.367933442281768839907…e-4, radius below 1e-57 | −2.735866884563537679815…e-4, radius below 1e-57 |
| certified interval without them | [−1.40586310, −1.40535577] | [−2.81189987, −2.81131410] |
| interval with both | [−3.8843037172, −3.8837963871] | [−7.7685847170, −7.7679989569] |
| half its width, rounded up | 2.537e-4 | 2.929e-4 |

A radius is around the printed number. Digits before "…" are a prefix of the value, not a rounded centre. This note computes the first two rows. The certified interval
is taken from the earlier certificates and has their assumptions; the rows below it combine the two.

The model is reduced Hartree–Fock with clamped nuclei, zero temperature, a complete basis and the full zone, with the local potential of section 3. These are
energies of a model, not of solid helium.

## 2. The Ewald energy

n atoms of charge Z at the sites τ_i, no two of them equal modulo the lattice, a uniform neutralising background, cell volume Ω, any η > 0. In Ha per cell:

    E = (Z²/2) Σ_{i,j} Σ'_R erfc(η|τ_i − τ_j + R|)/|τ_i − τ_j + R|  +  (2π/Ω) Σ_{G≠0} |S(G)|² e^{−|G|²/(4η²)}/|G|²
        − (η/√π) n Z²  −  π(nZ)²/(2Ωη²),        S(G) = Z Σ_i e^{iG·τ_i}.                                   (1)

The prime drops only the term i = j, R = 0. The energy is that of the periodic electrostatic potential with mean zero over the cell. With this convention the formula is the usual
one; we take it as known and do not prove it here. `ewald.py` refuses a crystal with two atoms on one site, and one with a float in its metric or positions. All terms of both sums are ≥ 0, so each sum lies between a partial sum and the partial sum plus a bound of its tail.

### 2.1 Which points are in the partial sum [proven]

A lattice is given by its metric M_ij = a_i·a_j, which is rational for both crystals. For x = Σ x_i a_i the i-th coordinate is the product of x with the i-th
dual vector, so |x_i| ≤ |x| √((M⁻¹)_ii). Hence all points m + d of a shifted lattice with |m + d| ≤ c have |m_i + d_i| ≤ c √((M⁻¹)_ii). The program goes through this
box and compares xᵀMx with c² in integers. Floats choose the two cuts, which are then fixed as fractions. After that no float decides whether a point is in, and the bounds below
hold for every cut that the program accepts.

### 2.2 The tail of the sum over R [proven]

Let P be the cell spanned by the basis vectors, moved so that its centre is 0, and let ρ be the largest |y| for y in P. A convex function has its maximum over P
at a vertex, so ρ² = max |±a_1 ± a_2 ± a_3|²/4, which is rational.

*Counting by cells.* Let L be a lattice or a translate of one, f ≥ 0 decreasing, c a cut and s = c − 2ρ > 0. The sets p + P, p in L, overlap only on their
boundaries, and each has the volume Ω. For x in p + P we have |p| − ρ ≤ |x| ≤ |p| + ρ, so f(|p|) ≤ f(|x| − ρ) as long as |x| > ρ. If |p| > c, then |x| > c − ρ = s + ρ. So

    Σ_{p∈L, |p|>c} f(|p|)  ≤  (1/Ω) ∫_{|x|>s+ρ} f(|x| − ρ) d³x  =  (4π/Ω) ∫_s^∞ f(t)(t + ρ)² dt  ≤  (4π/Ω)(1 + ρ/s)² ∫_s^∞ f(t) t² dt,      (2)

the last step because (t + ρ)/t ≤ 1 + ρ/s for t ≥ s. No density of points is assumed; the cells do the counting. ∎

For f(t) = erfc(ηt)/t use erfc(y) ≤ e^{−y²} for y ≥ 0. (At y = 0 both are 1. The derivative of e^{−y²} − erfc(y) is e^{−y²}(2/√π − 2y): positive, then negative. So the difference
rises from 0 and then falls to its limit 0, and is never negative.) Then ∫_s^∞ f(t) t² dt ≤ ∫_s^∞ t e^{−η²t²} dt = e^{−η²s²}/(2η²), and

    tail  ≤  (2π/(Ωη²)) (1 + ρ/s)² e^{−η²s²}      for each of the n² pairs (i, j).                                 (3)

### 2.3 The tail of the sum over G [proven]

The reciprocal lattice has cells of volume Ω* = (2π)³/Ω and a radius ρ*. Take f(t) = e^{−t²/(4η²)}/t² in (2). With b = 1/(4η²) and t/s ≥ 1,
∫_s^∞ e^{−bt²} dt ≤ ∫_s^∞ (t/s) e^{−bt²} dt = e^{−bs²}/(2bs), so

    tail of Σ e^{−|G|²/(4η²)}/|G|²  ≤  (4π/Ω*) (1 + ρ*/s)² (2η²/s) e^{−s²/(4η²)},      and |S(G)|² ≤ n²Z².           (4)

### 2.4 Tests

- *Values from outside* **[tested]**. Baiko, Potekhin and Yakovlev (2001), Phys. Rev. E 64, 057402, arXiv physics/0109018, table 1, column K_M, give the energy per
  charge as K_M Z²/r_s Ha, r_s being the radius of a sphere with the volume of one atom: −0.895873615195 for fcc and −0.895838120459 for hcp with c/a = √(8/3). We read the table in arXiv's HTML
  conversion, not in the PDF. Our balls agree with all twelve digits. For an energy in Ry the constants are twice as large, −1.79174723039 and −1.79167624092.
  Loos and Gill (2016), arXiv 1601.03544, eq. (49), print −0.895877 for fcc. This differs in the sixth decimal from −0.895873615195, the fcc value of the table and of our ball. Their hcp value agrees.
- *DFTK* **[tested]**: −2.478303823845294 and −4.956411265660715 Ry (`dftk/results.toml` of the two experiments), within 1e-13 of our balls.
- *Three values of η*, 0.3, 0.4 and 0.6: the balls overlap **[tested]**.
- *Sums cut too early* **[tested]**: η = 0.4 bohr⁻¹ and `reach` 1, 2 and 3, which means that the exponentials in (3) and (4) are about e⁻¹, e⁻⁴ and e⁻⁹. The balls are wide and contain the
  converged value. Half their width in Ry per cell, rounded up:

  | reach | fcc | hcp |
  |---|---|---|
  | 1 | 5.1 | 12 |
  | 2 | 0.091 | 0.21 |
  | 3 | 3.9e-4 | 8.4e-4 |

  An earlier version of this note had 4.6e-4 and 5.3e-3 for reach 3. Those were the radii that FLINT prints, and a printed radius also covers the rounding of the printed centre.
- *The size of the bounds* **[tested]**: (3) and (4) are far above the true tails, so the test before this one would miss a lost factor 40 in (3); we tried it. Another test compares the program's bounds with
  numerical integrals, at η = 0.4 bohr⁻¹: (3) with ∫_s^∞ t e^{−η²t²} dt at s = 5 bohr, to a relative 1e-9, and (4) with ∫_s^∞ e^{−t²/(4η²)} dt at s = 4 bohr⁻¹, to 5 %. It catches a factor 2. For (3) it
  checks the algebra after the step erfc(y) ≤ e^{−y²}, not that step.

## 3. The G → 0 rest of the potential

In Ha, V(r) = −(Z/r) erf(r/(√2 r_loc)) + e^{−x²/2}(C1 + C2x²), x = r/r_loc, with Z = 2, r_loc = 0.2 bohr, C1 = −9.11202340 and C2 = 1.69836797 Ha: Hartwigsen, Goedecker and Hutter (1998), Phys. Rev. B 58, 3641, table I,
with the digits of the entry `He GTH-PADE-q2` in the CP2K file `GTH_POTENTIALS`.

Write V = −Z/r + (V + Z/r). The first part is that of a point charge. In a neutral cell it is treated together with the Hartree and the Ewald energy, all with potentials of mean zero as in section 2. The second part
falls off like a Gaussian, and its mean over the cell is α/Ω per atom, with α = ∫ (V(r) + Z/r) d³r. So the rest is relative to point charges. That our stored interval leaves out exactly this term, and
the energy (1), is a premise: the records say so and this note does not prove it. **[proven]**, the value of α:

- V + Z/r = (Z/r) erfc(r/(√2 r_loc)) + e^{−x²/2}(C1 + C2x²).
- With y = r/(√2 r_loc): ∫ (Z/r) erfc(…) d³r = 4πZ ∫_0^∞ r erfc(…) dr = 8πZ r_loc² ∫_0^∞ y erfc(y) dy. By parts ∫_0^∞ y erfc(y) dy = (1/√π) ∫_0^∞ y² e^{−y²} dy = 1/4. So this part is 2πZ r_loc².
- ∫ e^{−x²/2} d³r = (2π)^{3/2} r_loc³, and ∫ x² e^{−x²/2} d³r is three times that, because each coordinate of a normal distribution has variance 1.

    α = 2πZ r_loc² + (2π)^{3/2} r_loc³ (C1 + 3C2).                                                         (5)

Each of the N_el = nZ electrons of a cell sees the mean nα/Ω of these second parts, so the energy is N_el·n·α/Ω Ha per cell. This agrees with the formula in section 1 of [rhf-local-psp.md](rhf-local-psp.md). The derivation was
not blind: we had seen that formula before.

**[tested]** A numerical integral of V + Z/r gives the same α, and DFTK gives −1.3679334422817303e-4 (fcc) and −2.73586688456346e-4 Ry (hcp), within 1e-17 of our balls.

## 4. The claim file

JSON. Every field is required. A field that is missing, unknown or given twice is an error, and so are a number without quotes where text is asked for, NaN and infinity. No default is ever filled in. The README has an example.

| field | value |
|---|---|
| `energy`, `tolerance` | decimals in quotes, the tolerance not negative |
| `unit` | `Ha`, `Ry` or `eV`, for both |
| `per` | `atom` or `primitive cell` |
| `terms` | `ewald` and `psp_g0`, each `in` or `out`; the kinetic, local and Hartree energies are always in |
| `model` | `theory`, `geometry`, `potential` and `zone`, with the fields of our records in `src/chemcert/crystals` |
| `numerics` | `k_grid`: a list of three positive JSON integers without quotes, such as `[8, 8, 5]`, or `null`. `cutoff_hartree`: a positive decimal in quotes, or `null` |

The values in `numerics` are printed and have no effect on the verdict, but they must have the right form.

- A *decimal* is an optional sign, digits, optionally a dot with digits after it, and optionally `e` or `E` with an integer. There are digits on both sides of a dot, and no spaces: `-0.5` and `2e-1` are allowed, `.5` and `5.` are not.
  It has at most 50 digits before the exponent. The exponent is within ±50 and has at most five characters with its sign.
- A *ratio* such as `8/3` is allowed for the numbers of the model only: an optional sign and two integers of at most 50 digits each, the lower one not zero.
- `true` and `8.0` are not integers. A JSON integer has at most 50 digits.

The model is compared field by field, numbers as exact fractions and texts letter by letter. If a field
differs, the answer is "a different model" and no verdict. This happens for a rounded lattice constant too, if the rounding changes a². For hcp a² = 27.38, so a = 5.23259…, and the rounded a = 5.2326 has the square
27.38010276. The claim is then about a slightly different crystal, for which we have proved nothing. For fcc a = 7.4 is exact. "A different model" is also the answer when
the same crystal is described in other words; we say no more than that the claim does not match our record.

1 Ha = 27.211386245981 eV, CODATA 2022, standard uncertainty 3.0e-11 eV (<https://physics.nist.gov/cgi-bin/cuu/Value?hrev>, read on 2026-12-29). We take it as exact by convention.

## 5. The verdict

I is our closed interval plus the constants that the claim includes, rounded outward to fractions, in the unit and basis of the claim. C = [E − tol, E + tol]. Everything is compared as fractions.

- **VERIFIED**: I lies in C. Then the exact energy of the stated model is within the tolerance **[proven]**, given the assumptions of the record.
- **REFUTED**: I and C have no point in common. Then it is not within the tolerance **[proven]**, given the same.
- **UNKNOWN**: anything else, also when I and C have exactly one point in common. With a constant in, each end of I is known as a ball, not exactly, and I reaches to the outer ends of the two balls. So a C
  with an end strictly inside such a ball gives UNKNOWN.

The command is

    uv run python -m chemcert.energy_claim claim.json

A report goes to stdout. The messages for codes 2 and 3 go to stderr, and stdout is then empty.

| exit code | |
|---|---|
| 0 | one of the three verdicts |
| 2 | the claim cannot be used: the file cannot be opened, or it is malformed, or about a different model |
| 3 | our side is broken: a record is missing, unreadable or rejected, or there was another internal error |

In Python, `energy_claim.answer` returns the code and the text for a file that is already read, and raises `Broken` if our side is broken. A file that cannot be opened is handled before that, by `chemcert.source.run`.

The verdict is the line that holds one of the three words and nothing else. The words can also appear in other lines, for example in "VERIFIED was impossible from the start".

After REFUTED the report may list single changes (another unit, per atom or per cell, one of the two constants in or out) with which the claim would be VERIFIED. These hints are not part of the verdict.

## 6. Limits

- **A mistake smaller than our interval can pass.** If the G → 0 rest is forgotten but listed as included, the number is 0.137 (fcc) or 0.274 mRy (hcp) per cell too high. With a tolerance of 1 mRy the
  answer for our DFTK numbers is VERIFIED, which is true as a statement about the number, but the mistake is not seen. With 0.1 mRy it is UNKNOWN for these numbers **[tested]**. So the check may miss this mistake.
  It need not: a number close to the upper end of our interval would be REFUTED at 0.1 mRy.
  The DFTK energy without this rest lies 0.178 mRy above the lower end of our interval with both constants and 0.329 below the upper one for fcc, 0.315 and 0.271 for hcp.
- With I = [L, U], VERIFIED needs a tolerance ≥ (U − L)/2. This is 0.2537 mRy (fcc) or 0.2929 mRy (hcp) per cell, both rounded up. This smallest tolerance is enough only if the claimed energy is the centre of I; in general the tolerance must be at least
  the larger of E − L and U − E. The report says so when the tolerance is below half the width. The program compares with the exact half width, not with the rounded one.
- REFUTED is about a number and a model. It says nothing about a bug in a program. A coarse k-grid is a possible cause, not a diagnosis.
- The stored interval is not recomputed when a claim is checked. The certificates are in the repository but not in the installed package, so their hashes are not checked at that moment either.
  A test compares each record with its certificate, the printed output, and the crystal and potential in the code of the checkers.
- The logs of the two runs are not in the repository, so their hashes cannot be checked from the repository alone. Running the checker again writes a log of its own.
- The fcc run used an export of a local commit, 1521b0d, that was later rebased. The record names the public commit e6a8342 with the same checker and certificate files.
- The energy is the infimum over states with the period of the lattice. The records list this and the other assumptions, and the report prints them.
- Two crystals and one potential. There is no exchange or correlation, so a claim from a DFT calculation that includes them is about a different model.
