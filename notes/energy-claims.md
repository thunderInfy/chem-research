# Checking a claimed total energy of a crystal

2026-12-29. Someone states a total energy for one of our two helium crystals, with a tolerance. `src/chemcert/energy_claim.py` answers VERIFIED,
REFUTED or UNKNOWN from an interval that we have certified before. Those intervals ([rhf-local-psp.md](rhf-local-psp.md), section 8, and
[nband-zone.md](nband-zone.md), section 11) leave out two constants that a program adds to its total energy. This note encloses both.

Labels: **[proven]** on paper here, **[tested]** by a program in the repository, **[float]** ordinary floating point. The proofs of this note have not been
read by a second reader, and nothing here is formally verified.

## 1. The numbers

Per primitive cell, in Ry. The balls come from `src/chemcert/ewald.py` with python-flint at 192 bits, η = 0.4 bohr⁻¹. They are **[proven]**, given the code and FLINT.

| | fcc, a² = 54.76 bohr², 1 atom | hcp, a² = 27.38 bohr², c²/a² = 8/3, 2 atoms |
|---|---|---|
| Ewald energy | −2.4783038238452981985409, radius 8.5e-22 | −4.9564112656607140244230, radius 1.8e-21 |
| G → 0 rest | −1.367933442281768839907…e-4, radius below 1e-57 | −2.735866884563537679815…e-4, radius below 1e-57 |
| certified interval without them | [−1.40586310, −1.40535577] | [−2.81189987, −2.81131410] |
| interval with both | [−3.8843037172, −3.8837963871] | [−7.7685847170, −7.7679989569] |
| half its width | 2.537e-4 | 2.929e-4 |

The model is reduced Hartree–Fock with clamped nuclei, zero temperature, a complete basis and the full zone, with the local potential of section 3. These are
energies of a model, not of solid helium.

## 2. The Ewald energy

n atoms of charge Z at τ_i, a uniform neutralising background, cell volume Ω, any η > 0. In Ha per cell:

    E = (Z²/2) Σ_{i,j} Σ'_R erfc(η|τ_i − τ_j + R|)/|τ_i − τ_j + R|  +  (2π/Ω) Σ_{G≠0} |S(G)|² e^{−|G|²/(4η²)}/|G|²
        − (η/√π) n Z²  −  π(nZ)²/(2Ωη²),        S(G) = Z Σ_i e^{iG·τ_i}.                                   (1)

The formula is the usual one and is not proved here. All terms of both sums are ≥ 0, so each sum lies between a partial sum and the partial sum plus a bound of its tail.

### 2.1 Which points are in the partial sum [proven]

A lattice is given by its metric M_ij = a_i·a_j, which is rational for both crystals. For x = Σ x_i a_i the i-th coordinate is the product of x with the i-th
dual vector, so |x_i| ≤ |x| √((M⁻¹)_ii). Hence all points m + d of a shifted lattice with |m + d| ≤ c have |m_i + d_i| ≤ c √((M⁻¹)_ii). The program goes through this
box and compares xᵀMx with c² in integers. No float decides whether a point is in.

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
  conversion, not in the PDF. Our balls agree with all twelve digits. In Ry the constants are 1.79174723039 and 1.79167624092.
  Loos and Gill (2016), arXiv 1601.03544, eq. (49), print −0.895877 for fcc, which differs from both in the sixth decimal; their hcp value agrees.
- *DFTK* **[tested]**: −2.478303823845294 and −4.956411265660715 Ry (`dftk/results.toml` of the two experiments), within 1e-13 of our balls.
- *Three values of η*, 0.3, 0.4 and 0.6: the balls overlap **[tested]**.
- *Sums cut too early* **[tested]**: with e^{−η²s²} about e⁻¹, e⁻⁴ and e⁻⁹ the balls are wide (at e⁻⁹ the radius is 4.6e-4 Ry for fcc and 5.3e-3 for hcp), and they contain the converged value.
  The bounds (3) and (4) are far above the true tails, so this test alone would miss a lost factor 40 in (3); we tried it. Another test compares (3) and (4) with their integrals and
  catches a factor 2.

## 3. The G → 0 rest of the potential

In Ha, V(r) = −(Z/r) erf(r/(√2 r_loc)) + e^{−x²/2}(C1 + C2x²), x = r/r_loc, with Z = 2, r_loc = 0.2 bohr, C1 = −9.11202340 and C2 = 1.69836797 Ha: Hartwigsen, Goedecker and Hutter (1998), Phys. Rev. B 58, 3641, table I,
with the digits of the entry `He GTH-PADE-q2` in the CP2K file `GTH_POTENTIALS`.

In a neutral cell the parts of the potentials that diverge at G → 0 cancel, and what is left of V is α/Ω per atom, with α = ∫ (V(r) + Z/r) d³r. **[proven]**, the value of α:

- V + Z/r = (Z/r) erfc(r/(√2 r_loc)) + e^{−x²/2}(C1 + C2x²).
- With y = r/(√2 r_loc): ∫ (Z/r) erfc(…) d³r = 4πZ ∫_0^∞ r erfc(…) dr = 8πZ r_loc² ∫_0^∞ y erfc(y) dy. By parts ∫_0^∞ y erfc(y) dy = (1/√π) ∫_0^∞ y² e^{−y²} dy = 1/4. So this part is 2πZ r_loc².
- ∫ e^{−x²/2} d³r = (2π)^{3/2} r_loc³, and ∫ x² e^{−x²/2} d³r is three times that, because each coordinate of a normal distribution has variance 1.

    α = 2πZ r_loc² + (2π)^{3/2} r_loc³ (C1 + 3C2).                                                         (5)

Each of the N_el = nZ electrons of a cell sees the mean potential nα/Ω, so the energy is N_el·n·α/Ω Ha per cell. This agrees with the formula in section 1 of [rhf-local-psp.md](rhf-local-psp.md). The derivation was
not blind: we had seen that formula before.

**[tested]** A numerical integral of V + Z/r gives the same α, and DFTK gives −1.3679334422817303e-4 (fcc) and −2.73586688456346e-4 Ry (hcp), within 1e-17 of our balls.

## 4. The claim file

JSON. Every field is required. A field that is missing, unknown or given twice is an error, and so are a number without quotes where text is asked for, NaN and infinity. No default is ever filled in. The README has an example.

| field | value |
|---|---|
| `energy`, `tolerance` | decimal numbers in quotes, the tolerance not negative |
| `unit` | `Ha`, `Ry` or `eV`, for both |
| `per` | `atom` or `primitive cell` |
| `terms` | `ewald` and `psp_g0`, each `in` or `out`; the kinetic, local and Hartree energies are always in |
| `model` | `theory`, `geometry`, `potential` and `zone`, with the fields of our records in `src/chemcert/crystals` |
| `numerics` | `k_grid` (three integers) and `cutoff_hartree`, or `null` for either; printed, without effect on the verdict |

A number has at most 50 digits and an exponent within ±50. In the model, ratios such as `8/3` are allowed too. The model is compared field by field, numbers as exact fractions and texts letter by letter. If a field
differs, the answer is "a different model" and no verdict. This happens for a lattice constant rounded to five digits too: the claim is then about a slightly different crystal, for which we have proved nothing. It also happens when
the same crystal is described in other words; we say no more than that the claim does not match our record.

1 Ha = 27.211386245981 eV, CODATA 2022, standard uncertainty 3.0e-11 eV (<https://physics.nist.gov/cgi-bin/cuu/Value?hrev>, read on 2026-12-29). We take it as exact by convention.

## 5. The verdict

I is our closed interval plus the constants that the claim includes, rounded outward to fractions, in the unit and basis of the claim. C = [E − tol, E + tol]. Everything is compared as fractions.

- **VERIFIED**: I lies in C. Then the exact energy of the stated model is within the tolerance **[proven]**, given the assumptions of the record.
- **REFUTED**: I and C have no point in common. Then it is not within the tolerance **[proven]**, given the same.
- **UNKNOWN**: anything else, also when they touch in one point. With a constant in, each end of I is known as a ball, not exactly, so a C that ends inside such a ball gives UNKNOWN.

`energy_claim.answer` returns the text of the report and an exit code. The command line that uses them is not written yet.

| exit code | |
|---|---|
| 0 | one of the three verdicts |
| 1 | our side is broken: a record is missing, unreadable or rejected |
| 2 | the claim cannot be used: unreadable, malformed, or a different model |

After REFUTED the report may list single changes (another unit, per atom or per cell, one of the two constants in or out) with which the claim would be VERIFIED. These hints are not part of the verdict.

## 6. Limits

- **A mistake smaller than our interval can pass.** If the G → 0 rest is forgotten but listed as included, the number is 0.137 (fcc) or 0.274 mRy (hcp) per cell too high. With a tolerance of 1 mRy the
  answer is VERIFIED, which is true as a statement about the number, but the mistake is not seen. With 0.1 mRy it is UNKNOWN. We cannot detect this mistake **[tested]**.
  The DFTK energy without this rest lies 0.178 mRy above our lower end and 0.329 below the upper one for fcc, 0.315 and 0.271 for hcp.
- VERIFIED needs a tolerance of at least 0.2537 (fcc) or 0.2929 mRy (hcp) per cell. The report says so when the tolerance is smaller.
- REFUTED is about a number and a model. It says nothing about a bug in a program, and a coarse k-grid can be the reason.
- The stored interval is not recomputed when a claim is checked. The certificates are in the repository but not in the installed package, so their hashes are not checked at that moment either.
  A test compares each record with its certificate, the printed output, and the crystal and potential in the code of the checkers.
- The logs of the two runs are not in the repository, so nobody else can check their hashes. Running the checker again writes a log of its own.
- The fcc run used an export of a local commit, 1521b0d, that was later rebased. The record names the public commit e6a8342 with the same checker and certificate files.
- The energy is the infimum over states with the period of the lattice. The records list this and the other assumptions, and the report prints them.
- Two crystals and one potential. There is no exchange or correlation, so a claim from an ordinary DFT calculation is about a different model.
