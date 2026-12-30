# Scoping: a proven energy of He + H⁺ → HeH⁺ at one distance

**Go.** An interval for E(HeH⁺), two electrons and fixed point nuclei of charges 2 and 1 at R = 73/50 bohr, 2/R included, can be proven with the method of [`h2-exact.md`](h2-exact.md). In floats its width is 1.27 mHa with 246 functions and 0.30 mHa with 416. The rule, set before the work, asked for less than 1.59 mHa (1 kcal/mol).

| condition for "go" | found |
|---|---|
| (i) proof sketch for the two lowest one-electron levels | yes, section 1 |
| (ii) every integral closed or enclosed | yes: the integrals of H2, and the series still stops (section 2) |
| (iii) float width below 1.59 mHa | 1.27 mHa (246 functions), 0.30 mHa (416) |
| (iv) below 20 CPU-hours | about a minute or two, section 4 |

With the proven interval for He (width 0.036 mHa, [`two-electron-helium.md`](two-electron-helium.md)) and E(H⁺) = 0, the reaction energy at this R would come out as [estimate]

| functions | interval, mHa | width | width / 74.98 mHa |
|---|---|---|---|
| 246 | −76.25 … −74.93 | 1.31 | 1.7 % |
| 416 | −75.28 … −74.94 | 0.33 | 0.44 % |

The literature value is −74.982223 mHa (section 5). **This is not the measured proton affinity**: one R, no zero-point energy, no motion of the nuclei, no relativity.

Labels: [proven] argument given here or in the note named; [checked] by a run described here; [estimate] floats; [literature] not checked by us. Hartree and bohr. Nothing here is a certified number.

## 1. One electron: HeH²⁺

*Added 2026-12-30: the bounds of this section are now proven in numbers by a checker, see [`heh2plus-exact.md`](heh2plus-exact.md): e₀ ≤ −4.0609035465 and ρ ≤ −2.7341608184 are allowed. The proof is written again there; it is shorter and needs neither the class S nor an inverse of h − σ.*

h = −Δ/2 − 2/r_A − 1/r_B on the whole space, levels g < g₂ ≤ g₃ ≤ …, without the repulsion 2/R.

**What the two-electron bound needs.** H = h₁ + h₂ + 2/R + 1/r12 ≥ H₀ = h₁ + h₂ + 2/R. Let S be the functions unchanged by exchange of the electrons. *H₀ ≥ 2g + 2/R, and the second level of H₀ in S is g + g₂ + 2/R.* The essential spectrum of H₀ starts at g + 2/R, above g + g₂ + 2/R since g₂ < 0. Below it, the levels of H₀ in S are 2/R plus the sum of two discrete levels of h, each pair counted once; the lowest sum is 2g, the next g + g₂ (2g₂ is not lower). (Essential spectrum added 2026-12-30.) Min-max carries the second statement to H. So e₀ ≤ 2g + 2/R and ρ ≤ g + g₂ + 2/R are allowed. [proven]
The ground state of H is in S: it is unique and positive, so exchange leaves it unchanged. This needs an isolated lowest eigenvalue, which follows from E < ρ as in h2-exact, section 7. Inversion is not used. [proven]

**Lemma (third level).** *For −Δ/2 − Z_A/r_A − Z_B/r_B with Z_A, Z_B > 0 and every R > 0, all levels but the two lowest are ≥ −(Z_A + Z_B)²/8; here −9/8.* [proven] (Corrected 2026-12-30: the signs were not stated. For charges 1, −1 and large R it is false: the bound would be 0, but there are more than two negative levels.)
Proof. Put c = Z_A/(Z_A + Z_B) and split h = k_A + k_B, k_A = −cΔ/2 − Z_A/r_A, k_B = −(1−c)Δ/2 − Z_B/r_B. Both are hydrogen problems; k_A has the levels −Z_A²/(2cn²) = −Z_A(Z_A + Z_B)/(2n²), k_B the levels −Z_B(Z_A + Z_B)/(2n²). If f is orthogonal to both ground states, two conditions, then ⟨f, hf⟩ ≥ −[Z_A(Z_A+Z_B) + Z_B(Z_A+Z_B)]/8 · |f|². Min-max. ∎
For charges 2, 1 the split is 2:1, with second levels −3/4 and −3/8.

**Bound for g and g₂ (Lehmann-Maehly).** *Let f₁, f₂ be in the domain of h, σ = −9/8, A = (⟨f_i, (h−σ)f_j⟩) negative definite, B = (⟨(h−σ)f_i, (h−σ)f_j⟩), and μ₁ ≤ μ₂ < 0 the eigenvalues of A against B. Then g₂ ≥ σ + 1/μ₁ and g ≥ σ + 1/μ₂.* [proven]
Proof. A < 0 gives two levels below σ, by the lemma exactly two. The vectors (h−σ)f span a plane W, on which the form of (h−σ)⁻¹ has the eigenvalues μ. (If σ is an eigenvalue, W is orthogonal to its eigenvectors; work on their complement.) (h−σ)⁻¹ has exactly two negative eigenvalues, 1/(g₂−σ) ≤ 1/(g−σ). By min-max they are at most μ₁ and μ₂. ∎
*B may be replaced by any matrix that is larger as a quadratic form*, not entry by entry (made precise 2026-12-30): this moves the negative μ towards 0 and lowers both bounds. [proven]

**Trial functions and integrals.** e^(−pt) times a polynomial in t and y, both parities; no factor e^(by) is needed, see the table. A holds polynomial moments, rational. B needs ∫∫e^(−2pt)Q_iQ_j/D with D = x² − y², x = 1 + t.
- *Exactly*: withdrawn 2026-12-30. We had claimed that the y integral gives polynomials and polynomials times L = log(1 + 2/t), so that E₁, log and Euler's constant suffice. But the coefficient of L from y^(2k) is x^(2k−1), and k = 0 leaves L/x. Its moment ∫e^(−2pt)L/(1 + t)dt is not among the integrals ∫t^k e^(−2pt)L dt meant there, and we have no such closed form for it. It does not cancel: for f = e^(−pt), Q² at x = y = 0 is (2p²/R²)² ≠ 0.
  *The moment as one integral* (added 2026-12-30) [proven]. With a = 2p, x = 1 + t it is e^a G(a), G(a) = ∫₁^∞ e^(−ax) log((x+1)/(x−1))/x dx. Differentiating removes 1/x: ∫₁^∞ e^(−ax) log(x+1) dx = [e^(−a) log 2 + e^a E₁(2a)]/a and ∫₁^∞ e^(−ax) log(x−1) dx = −e^(−a)(γ + log a)/a, so −G′(a) = [e^(−a)(log 2a + γ) + e^a E₁(2a)]/a.
  Since G(∞) = 0, the moment is e^a ∫_a^∞ [e^(−b)(log 2b + γ) + e^b E₁(2b)]/b db. For p → 0 it tends to ∫₀¹ log((1+y)/(1−y))/y dy = 2Σ1/(2k+1)² = π²/4 (y = 1/x). Both sides computed with 40 digits agree to the 25 printed [tested]: 1.179789112494986768300 at p = 1/2 and 0.604891644644754321769 at p = 2.
- *Rationally* [proven], not affected by this and used by the checker, as in h2plus-exact, steps 4 and 5: write Q(0, y) = c + dy + (1−y²)G, which takes care of both nuclei, y = ±1. The c² there becomes (c + dy)² ≤ 2c² + 2d². Each term is a quadratic form in the coefficients of Q, so the result is a matrix above B. The loss was not measured. *Corrected 2026-12-30: applied to Q of (h−σ)f, as written here, this is valid but useless (ρ ≤ −5.60, below E). It has to be applied to the residuals (h − E_i)f_i alone, the rest of B being exact; then it costs 3.5e-7 in e₀ and 2.2e-7 in ρ. And by parity (c + dy)² may be replaced by c² + d², without the factor 2.*

**Numbers at R = 73/50** [estimate, `heh_one.py`]. (M+1)(K+1) functions; E is the literature value of HeH⁺.

| functions | g (Ritz) | g₂ (Ritz) | g ≥ | g₂ ≥ | e₀ | ρ | ρ − E |
|---|---|---|---|---|---|---|---|
| 6 | −2.696649 | −1.379598 | −2.974741 | −1.689604 | −4.579619 | −3.294482 | −0.316 |
| 12 | −2.714332 | −1.388404 | −2.735835 | −1.404492 | −4.101807 | −2.770464 | **+0.208** |
| 24 | −2.715377 | −1.388640 | −2.715458 | −1.388661 | −4.061052 | −2.734256 | +0.244 |
| 54 | −2.715383 | −1.388640 | −2.715383 | −1.388643 | −4.060903 | −2.734163 | +0.245 |

The e₀ of the last row is rounded to the unsafe side and is not an allowed value: 2g + 2/R ≤ −4.06090318 (added 2026-12-30). Allowed is e₀ ≤ −4.0609035465, as above.
So g₂ = −1.38864 is below −9/8 and the bound applies. The third Ritz value is −0.842.
*How good must g₂ be?* ρ > E needs g₂ above about −1.63. A crude bound does not do it: with one orthogonality condition and any split of the kinetic energy one gets −2.0000 at best. Twelve functions do.
*Effect on the width.* With a = E − e₀ = 1.082 and ν = ρ − e₀ = 1.327 the width is exactly aντ/(a(ν−a) + ντ), which section 3 uses (added 2026-12-30). For small τ this is τν/(ν−a): a factor 5.4, against about 7.5 for H2 at 7/5. With the 12-function bounds it is 6.4. Below 1.59 mHa means τ < 2.9e-4 (2.5e-4).

## 2. Two electrons: what changes against `h2-exact.md`

| section there | uses equal charges or inversion? | here |
|---|---|---|
| 2, domain of H | no | same proof |
| 2, formula for Hu | yes | Z_A/r_A + Z_B/r_B = [(Z_A+Z_B)x − (Z_A−Z_B)y]/(hD), and Z_AZ_B/R for 1/R; the kinetic and mixed terms are pure geometry |
| 2, trial functions | j + k even was required for the class | all j, k ≥ 0 |
| 4, exchange of sum and integral | no; the 1/D₁ bound holds for both nuclei | same |
| 4, the series stops at n = m + d | no: it needs a polynomial in y₂, not an even one | **it still stops** |
| 5, y₁ integral over 1/D₁ | yes: an odd power raises an error | odd monomials are dropped before, see below |
| 5, `collect` | yes: a monomial with b + d odd raises an error (row added 2026-12-30) | the same |
| 7, class, e₀, ρ | yes | section 1 |
| 3 (angle, series), 5 and 6 (x₂, last integral, end bounds), 7 (weighted inequality) | no | same |

**The odd powers.** D₁, D₂, w, r12 and the volume do not change under (y₁, y₂) → (−y₁, −y₂): that is a reflection of space together with an exchange of the nuclei, and these quantities do not contain the charges. So a monomial y₁^b y₂^d with b + d odd, times r12^q with q ≥ −1, also over D₁, integrates to exactly 0. (Corrected 2026-12-30: we had written "any power"; y₁/r12³ is not absolutely integrable.) It is dropped before the series is used, but from the finished integrand alone, not from U or P: the product of two odd factors is even. In what is left, the y₂ integral vanishes unless n + m + d is even; then n + m + b is even too, and `first` meets even powers alone. [proven] Each such monomial is absolutely integrable by step 1 of section 4 there, so the integrand may be split. Hence the code for the integrals can be used as it is.

**A factor e^(−b(y₁+y₂))** is not needed for "go", but it helps: section 3. With it the series no longer stops. For m = 0, n integrations by parts give, with β = 2b,

    |∫P_n(y) y^d e^(−βy) dy| ≤ 2/(2n+1)!! · max |∂ⁿ(y^d e^(−βy))|,

which falls like β^n/(2n+1)!! up to powers of n, and 0 < P_n(x_<)Q_n(x_>) ≤ Q₀(x_>), |P_n(y₁)| ≤ 1. [proven] So the tail is tiny after some ten terms beyond d. For m > 0 the same should hold with factors polynomial in n; not worked out. The y₁ integral over 1/D₁ would bring in e^(βx)E₁(β(x ± 1)) and, with growing arguments, e^(−βx)Ei(β(x ± 1)) (the second added 2026-12-30), hence other integrals over x₂. That is the real cost. We do not use the factor.

## 3. Floats

`heh_two.py exact`: coefficients fitted by sampling and rounded to 1e-12; E and τ of that vector then from the integrals of `h2_check.py` with the changes of section 2. All m + n + j + k + p ≤ ω, exchange-symmetrised, b = 0. Width with e₀, ρ from 54 one-electron functions (in brackets: from 12). [estimate]

| ω | functions | a | E | E − literature | τ | width, mHa | CPU s: fit; E and τ |
|---|---|---|---|---|---|---|---|
| 2 | 13 | 1.5 | −2.889322543 | 8.9e-2 | 5.21e-1 | 928 (1004) | 2; 7 |
| 3 | 32 | 1.4 | −2.962469262 | 1.6e-2 | 1.10e-1 | 405 (458) | 6; 8 |
| 4 | 70 | 1.5 | −2.977303199 | 1.4e-3 | 1.64e-2 | 82.5 (96.3) | 5; 10 |
| 5 | 136 | 1.5 | −2.978589185 | 1.2e-4 | 1.90e-3 | 10.2 (12.0) | 9; 14 |
| 6 | 246 | 1.6 | −2.978694532 | 1.2e-5 | 2.35e-4 | **1.27** (1.50) | 27; 21 |
| 7 | 416 | 1.6 | −2.978704197 | 2.4e-6 | 5.48e-5 | **0.30** (0.35) | 61; 32 |

No energy lies below the literature value. With b = 0.8, by sampling alone (`heh_two.py sample`; relative standard error of τ below 0.5 %): 32 functions 67 mHa, 70 functions 5.4 mHa, 136 functions 1.03 mHa. So the factor saves about one step in ω. With 70 functions b = 0.4 gives 9.2 mHa and b = 1.1 gives 14.9.

Checks [checked]:
- Charges 1, 1 at R = 7/5 with the stored H2 vectors of 9 and 20 functions: E and τ agree with [`h2-integrals.md`](h2-integrals.md) in all printed digits (12 decimals of E, 12 figures of τ). This tests the common code, not the terms with Z_A ≠ Z_B.
- 1/r12 switched off, product of two one-electron Ritz vectors, R = 73/50: E = 2g + Z_AZ_B/R to 1e-10 for charges 1, 1 and 2, 1. This tests the terms in the charges and the rule for odd powers, but not together with 1/r12.
- Full case, charges 2, 1: E and τ by sampling in Cartesian coordinates agree for ω = 2, 3, 4 and 6 within two standard errors; at ω = 6 these are 2.3e-5 in E and 0.3 % in τ, and the width is 1.273 mHa. For ω = 5 and 7 there is no such comparison.
- One electron: He⁺ (charges 2, 0) and H2⁺ at 7/5 reproduced.

`tests/test_hehp_scoping.py` repeats the first (9 functions), the second (a smaller basis) and the fourth in about 20 s.

## 4. Cost and size

- *CPU time.* The float table already evaluates E and τ in ball arithmetic: 21 and 32 CPU seconds. `h2_check.py` needs 14 s for 78 functions where the untrusted `h2_neumann.py` needs 7, so about twice as much: **40 to 70 CPU s** [estimate]. Finding the vector takes about a minute, the one-electron certificate seconds. The limit was 20 hours.
- *Lines that differ from `h2_check.py`.* The charges in `hamiltonian` (2 lines), dropping the odd monomials (3), the reader (j + k odd allowed, more than its 200 terms, a nested one-electron certificate; about 15), `e₀` and `ρ` (about 5).
- *Recommendation: a separate file* that imports the integral functions of `h2_check.py` and has its own `hamiltonian`, reader and report, about 150 lines [estimate], and a one-electron checker of about 250 lines beside `h2plus_check.py` (227). `heh_two.py` shows that the import works without a change. Generalising `h2_check.py` would reopen a file that has been read and tested.
- Use 416 functions rather than 246: it costs seconds, and at 246 the margin to 1.59 mHa is small.

## 5. Prior art

Read in full: Pachucki, arXiv:1203.3927v1, which gives HeH⁺ energies without a proven error. Table II, relative to He, has −0.074982223308(1) at R = 1.46, so E = −2.978706600342 with He at −2.903724377034; at R = 1.463283, near the minimum, −2.978708310771(1).

Seen as abstracts or search results alone:
- Johnson and Poshusta, Int. J. Quantum Chem. 11, 885 (1977): Temple lower bounds with Gaussian orbitals for one electron, among them HeH²⁺ (best −1.06224 a.u.; the abstract does not give R). **The closest we found for HeH²⁺.**
- Winter, Duncan and Lane, J. Phys. B 10, 285 (1977): the 20 lowest states of HeH²⁺ on a grid of R; no bounds mentioned.
- Pollak and Martinazzo, J. Chem. Theory Comput. 17, 1535 (2021): lower bounds for Coulomb systems, examples H and He.
- "Rigorous Lower Bounds for the Ground State Energy of Molecules by Employing Necessary N-Representability Conditions", J. Chem. Theory Comput. 16 (2020): error-controlled semidefinite programs, compared with full CI in a given basis set, so as we read the abstract not bounds for the exact energy.

We found no rigorous lower bound for HeH⁺ and none for a reaction energy. This is the result of a few searches, not a proof of absence.

## 6. Not checked

- *When this note was written* nothing had been proven in numbers: g, g₂, e₀, ρ, E and τ were floats. Since 2026-12-30 all of them are proven or enclosed by a checker, e₀ and ρ in [`heh2plus-exact.md`](heh2plus-exact.md), E, τ and the energy interval, 0.2974 mHa wide with 416 functions, in [`hehp-exact.md`](hehp-exact.md). The tables here are still the float estimates. No complete second reading of sections 1 and 2 is recorded. (2026-12-30: an independent reader found the errors corrected there.)
- Whether the rational bound for B in section 1 is good enough. (2026-12-30: it is, applied to the residuals. The exact route named here as a way out is withdrawn, see section 1.)
- E and τ for ω = 5 and 7 by a second method.
- Other R. At R = 1.463283 ρ − E = 0.243; no two-electron run was made there.
