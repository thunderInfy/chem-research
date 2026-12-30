# A proven energy interval for the helium atom

**Statement.** Let H = −½Δ₁ − ½Δ₂ − Z/r₁ − Z/r₂ + 1/r₁₂ on L²(R⁶): two electrons, one fixed point nucleus of charge Z, atomic units. E(Z) is the bottom of its
spectrum. If `he_check.py` ends with exit code 0 and prints its complete report, E(Z) lies in the printed interval, and E(Z) is the energy of a bound singlet state, the ground state with spin and Pauli principle included.

| | proven interval for E (Ha) | width | ionisation energy I = −Z²/2 − E (Ha) | published E [literature] |
|---|---|---|---|---|
| He | −2.903759580 ≤ E ≤ −2.903724105 | 0.036 mHa | 0.903724105 ≤ I ≤ 0.903759580 | −2.90372437703412 |
| Li⁺ | −7.279935371 ≤ E ≤ −7.279913170 | 0.023 mHa | 2.779913170 ≤ I ≤ 2.779935371 | −7.27991341266931 |

Widths are the difference of the two printed ends, rounded up to 0.001 mHa (0.035475 and 0.022201 before rounding). Published values: Table 1 of arXiv:2608.10695v1 (2026), read December 2026;
they are used in tests only. They lie 2.8·10⁻⁷ Ha (He) and 2.5·10⁻⁷ Ha (Li⁺) below the printed upper ends, also rounded up, so nearly all of the width comes from the lower bound.
Each certificate has two trial functions of 70 terms (6 kB). The checker takes about 1.5 s and the search about 25 s [measured, one core of a shared machine].

    uv run python -m chemcert.twoel.he_check src/chemcert/twoel/certificates/he-2.json     # or he-3.json
    uv run python experiments/twoel/he_find.py 2 7 FILE                                      # search, not trusted

**Exit codes of the checker.** 0: PROVEN. 1: UNKNOWN, no bound. 2: certificate refused, or wrong usage. 3: internal error (for instance python-flint is missing), with the error in the last line on stderr and no verdict.
A reader should require exit code 0 *and* the complete report, down to the line that ends "are correct.". The report is built in full before any of it is printed.

**This is not the measured ionisation energy.** That is 24.587389011 eV = 0.903570 Ha (NIST Atomic Spectra Database, read December 2026), 0.15 mHa below our interval. The model leaves out the
motion of the nucleus and relativity. The reduced mass alone lowers I by about I/7300 = 0.12 mHa [estimate].

**Others have done better for helium.** Shelley, Yang and Tartakovsky (November 2026) prove −2.903724674 < E < −2.903724372 Ha, an interval about 120 times narrower, also in exact arithmetic and also with Temple's inequality and the separator −5Z²/8. The lower bounds of Kinoshita (1959) and
Bazley (1960) are tighter than ours too, without control of rounding. For Li⁺ we found no certified interval. Sources: [prior-art-certified-energies.md](prior-art-certified-energies.md), table C.

The proof follows, in the order of the code. [textbook] marks what we use without proof.

## 1. Trial functions

Write x, y for the electron positions, r₁ = |x|, r₂ = |y|, u = |x−y|, s = r₁+r₂, t = r₂−r₁. A trial function is f = F(s,t,u)·e^(−as) with a > 0 and F ≠ 0 a real polynomial, even in t.
Even in t means symmetric under exchange of the electrons.

*Claim: f is in the domain of H, and Hf is the function computed pointwise where r₁, r₂, u > 0.* The domain of H is the Sobolev space H²(R⁶), and H is
self-adjoint there and bounded below (Kato-Rellich) [textbook]. So f must have second weak derivatives in L², and these must be the pointwise ones, with no delta term.

- Let Σ = {x=0} ∪ {y=0} ∪ {x=y}: three subspaces of codimension 3. Off Σ, f is smooth. On all of R⁶ it is locally Lipschitz, so its first weak derivatives are the pointwise ones,
  and these are locally bounded. A derivative of |x| is a component of x/|x|, and one more derivative costs a factor 1/|x|. So off Σ the second derivatives are at most
  P·e^(−as)·(1 + 1/r₁ + 1/r₂ + 1/u), P a polynomial in r₁, r₂.
- Take a test function φ and a smooth cutoff χ_ε that is 0 within ε of Σ, 1 beyond 2ε, with |∇χ_ε| ≤ C/ε (a product of one cutoff per subspace). Off Σ we may integrate by parts:
  ∫ ∂ᵢf ∂ⱼ(χ_ε φ) = −∫ (∂ⱼ∂ᵢf) χ_ε φ. The left side differs from ∫ ∂ᵢf χ_ε ∂ⱼφ by at most sup|∂ᵢf φ| · (C/ε) · (volume within 2ε of Σ in the support of φ) ≤ C′ε³/ε → 0.
  This includes the points where the subspaces meet. With ε → 0 (dominated convergence; 1/r is locally integrable), ∂ⱼ∂ᵢf is the weak derivative.
- 1/r² is locally integrable in three dimensions and e^(−2as) decays, so the bound above is in L². Hence f ∈ H²(R⁶). ∎

## 2. The formula for Hf

For a function of r₁, r₂, u the chain rule gives, with cos θ₁ = x·(x−y)/(r₁u) = (r₁²+u²−r₂²)/(2r₁u),

Δ₁f = f₁₁ + (2/r₁)f₁ + f_uu + (2/u)f_u + 2 cos θ₁ f₁u,

and the same for Δ₂ with 1 and 2 exchanged. Insert f₁ = f_s − f_t, f₂ = f_s + f_t and r₁r₂ = (s²−t²)/4:

−½(Δ₁+Δ₂)f = −(f_ss + f_tt + f_uu) − (2/u)f_u − 4(s f_s − t f_t)/(s²−t²) − 2s(u²−t²)/(u(s²−t²)) · f_su − 2t(s²−u²)/(u(s²−t²)) · f_tu,

because f₁/r₁ + f₂/r₂ = 4(s f_s − t f_t)/(s²−t²), and cos θ₁ + cos θ₂ and cos θ₂ − cos θ₁ are the last two coefficients without the minus sign. The potential is −4Zs/(s²−t²) + 1/u. So
Hf = N e^(−as)/(u(s²−t²)) with N a polynomial, even in t and without constant term. `hamiltonian` computes N, with ∂_s acting on F as F_s − aF.

## 3. The integrals

*Volume.* Fix x and use polar coordinates for y about the direction of x: dy = 2π r₂² sin θ dr₂ dθ, and u² = r₁²+r₂²−2r₁r₂cos θ gives r₁r₂ sin θ dθ = u du. So
dx dy = 8π² r₁r₂u dr₁dr₂du on |r₁−r₂| ≤ u ≤ r₁+r₂. With dr₁dr₂ = ½ ds dt, and twice the half t ≥ 0 for integrands even in t, this is
2π² u(s²−t²) ds dt du on 0 ≤ t ≤ u ≤ s. We drop 2π² everywhere; it cancels in both bounds.

*What is needed.* ⟨f|f⟩ = ∫F² u(s²−t²)e^(−2as) and ⟨f|Hf⟩ = ∫FN e^(−2as) have polynomials in front of the exponential. ⟨Hf|Hf⟩ = ∫N² e^(−2as)/(u(s²−t²)) does not.
Put t = sx, u = sy with 0 ≤ x ≤ y ≤ 1, and use ∫₀^∞ sⁿe^(−2as)ds = n!/(2a)^(n+1). For the monomial sⁱtʲuᵏ:

- *Regular:* n = i+j+k+2, times ∫∫xʲyᵏ = 1/((j+1)(j+k+2)).
- *Singular:* n = i+j+k−1, times J(j,k) = ∫∫ xʲy^(k−1)/(1−x²). N² has no constant term, so n ≥ 0; j is even. Integrate over y from x to 1 first (the integrand is ≥ 0):
  - k = 0: J = ∫₀¹ −xʲ ln x/(1−x²)dx = Σ_{q≥0} 1/(j+2q+1)² = π²/8 − Σ_{m odd, m<j} 1/m².
  - k ≥ 1: k·J = ∫₀¹ xʲ(1−xᵏ)/(1−x²)dx. For k = 2p this is Σ_{q<p} 1/(j+2q+1). For k = 2p+1 split 1−xᵏ = (1−x^(2p)) + x^(2p)(1−x). This gives the same sum plus
    ∫₀¹ xᵐ/(1+x)dx with m = j+k−1 even, which is log 2 − Σ_{n=1..m} (−1)^(n+1)/n.

All these integrals are finite, so summing over monomials is allowed. For rational a and rational coefficients of F, and after division by 2π²,
⟨f|f⟩ and ⟨f|Hf⟩ are rational and ⟨Hf|Hf⟩ is c₀ + c₁ log 2 + c₂π² with rational c's.

## 4. The separator ρ = −5Z²/8

*Claim: the spectrum of H below ρ is empty or one simple eigenvalue.* Let h = −½Δ − Z/r. Its eigenvalues are −Z²/(2n²), the lowest is simple with eigenfunction φ, and the rest of its
spectrum is [0,∞) [textbook]. So h ≥ −Z²/8 on φ^⊥. H₀ = h⊗1 + 1⊗h leaves φ⊗φ, φ⊗φ^⊥, φ^⊥⊗φ and φ^⊥⊗φ^⊥ invariant. On the middle two it is at least −Z²/2 − Z²/8 = ρ, on the
last at least −Z²/4. So ⟨v|H₀v⟩ ≥ ρ|v|² for every v ⟂ φ⊗φ in the domain.

Suppose the spectral subspace of H for (−∞,ρ) had dimension 2 or more. It lies in the domain, since H is bounded below. It would contain a v ≠ 0 with v ⟂ φ⊗φ. Then ⟨v|Hv⟩ < ρ|v|², but also
⟨v|Hv⟩ ≥ ⟨v|H₀v⟩ ≥ ρ|v|², because 1/r₁₂ ≥ 0. Contradiction. ∎ No symmetry was used.

*Consequence.* If a trial function g has E(g) = ⟨g|Hg⟩/⟨g|g⟩ < ρ, the subspace is not empty. So E(Z) < ρ is a simple eigenvalue and all other spectrum is ≥ ρ. Its eigenfunction ψ is even or odd
under exchange, since exchange commutes with H. If ψ were odd, the even g would be orthogonal to it and E(g) ≥ ρ. So ψ is even; times the singlet spin function it is an allowed state of
two electrons. If E(g) ≥ ρ for the second trial function, the checker prints UNKNOWN and no number.

## 5. The two bounds

*Upper:* E(Z) ≤ ⟨f|Hf⟩/⟨f|f⟩ (variational principle), an exact rational number.

*Lower (Temple):* let |g| = 1, E = ⟨g|Hg⟩ < ρ, and let μ be the spectral measure of H in the state g. The spectrum contains no point strictly between E(Z) and ρ, so
∫(x−E(Z))(x−ρ)dμ(x) ≥ 0. The integral is finite because g is in the domain of H, and it equals ⟨(H−E(Z))g|(H−ρ)g⟩; g need not be in the domain of H². Multiplied out: |Hg|² − ρE ≥ E(Z)(E − ρ). So

E(Z) ≥ (ρE − |Hg|²)/(ρ − E) = ρ − |(H−ρ)g|²/⟨g|(ρ−H)g⟩ = L.

The last form does not depend on the norm of g, so the coefficients in the certificate need no normalisation.

*Lehmann-Maehly adds nothing here.* Take finitely many linearly independent trial functions, let A be the matrix of ⟨(H−ρ)·|(H−ρ)·⟩ and B that of ρ−H, and suppose some x has x·Bx > 0, that is, a
trial energy below ρ. A is positive definite unless the space contains an eigenfunction for ρ itself; suppose it does not. The best Temple bound in the space is the largest ρ − (x·Ax)/(x·Bx) over
x·Bx > 0. The maximum is attained and is ρ − 1/μ, with μ > 0 the largest eigenvalue of Bx = μAx. The Lehmann-Maehly bound with one Ritz value below ρ is ρ + κ with Ax = −κBx, κ < 0, which is the same number.
So the optimum over the space is reached by one vector, and the search can look for that vector. The checker needs none of this: every g with E(g) < ρ gives a valid bound, optimal or not, and
the checker solves no eigenvalue problem. In floats both bounds give −2.90375958 for our 70 functions; that our vectors are near the optimum is measured in this way, not proven. The best vector for the
lower bound is in general not the best one for the upper bound, so the certificate has two, each with its own exponent.

*Rounding.* Everything is exact (`fmpq`) up to L = ρ − (c₀ + c₁log 2 + c₂π²)/gap. This is evaluated once in ball arithmetic (`arb`, 1000 bits). The lower end of the ball is rounded down, U is
rounded up, to 9 decimals. *Ionisation:* the lowest energy of one electron is −Z²/2 exactly [textbook], so I = −Z²/2 − E(Z).

*Certificate.* JSON with Z, and for each function the exponent a and terms [i, j, k, coefficient], numbers as strings "p/q". The checker refuses other keys, floats, a ≤ 0, odd j, repeated powers
and F = 0.

## 6. Tests

`tests/test_he_check.py` (89 tests) has seven checks of the mathematics: (Q) the three forms by quadrature in other coordinates and with another formula for Hf; (I) the integrals by quadrature; (1) one function by
hand; (0) without 1/r₁₂ and with a = Z, energy −Z² and variance exactly 0; (L) the published energies lie inside and the widths are below 0.1 mHa; (H) H⁻, where E = −0.5278 [literature] > ρ = −0.625, gives UNKNOWN; (S) ρ
is the second lowest sum of two one-electron levels. Errors put into the checker, and which checks notice them:

| error | noticed by | error | noticed by |
|---|---|---|---|
| sign of t f_t | Q L H | factor 2 in all three forms | Q |
| sign of s f_s | Q 1 0 L H | ρ too high by 0.5 | H S |
| sign of f_su | Q L H | π²/8 → π²/6 | I Q L |
| sign of 1/r₁₂ | Q 1 L H | one term too few before log 2 | I Q 1 L |
| factor 2 in ⟨f\|f⟩, or in ⟨Hf\|Hf⟩ | Q 1 0 L | | |

A factor 2 in all forms is harmless. A wrong ρ is the dangerous error: with ρ too high by 0.5 the helium interval gets narrower and still contains the published value, so agreement with the
literature says nothing about ρ. Its value rests on the proof in section 4.

The other tests cover rounding, refused certificates and the exit codes, among them: an internal error, or a failure while any of the four numbers is formatted, gives code 3 and prints no "PROVEN".

*Independent reproduction.* An independent reading of this note, by a language model that saw only the files it was given, found no error in the bounds. It computed both intervals with its own implementation in rational arithmetic, without our code and without FLINT, and
got the same numbers to all printed decimals. That reading did not run `he_check.py` with python-flint and did not review the search.

## 7. What is trusted, and limits

- **Trusted:** the proof above; the [textbook] facts (Kato-Rellich, the hydrogen spectrum, the spectral theorem); `he_check.py`, `chemcert.source` (exit codes and escaped text), Python and python-flint. Not trusted: the search, the certificates.
- **Not done:** no proof assistant, and nobody outside the team has checked the proof.
- **Model:** no nuclear motion, nuclear size, relativity or radiation. The interval is not an error bar for experiment.
- **Reach:** the separator needs E(Z) < −5Z²/8. For H⁻ this fails: E = −0.527751 [literature, the table cited above], ρ = −0.625. The method is for one nucleus and two electrons; for H₂ see [two-electron-scoping.md](two-electron-scoping.md).
- **Accuracy:** published calculations are far more accurate (14 digits), without a proven error bound in the source we used. These intervals are not the narrowest possible
  with 70 terms: rescaling the coordinates of the upper trial function by 1 + 2·10⁻⁹ (He) or 1 + 4·10⁻¹⁰ (Li⁺) lowers U by 8.5·10⁻¹⁸ or 1.1·10⁻¹⁸ Ha [computed]. That gain is useless. More functions, or a
  higher proven ρ, are possible ways to a clearly narrower interval; float estimates for both are in the scoping note, section 5. We do not claim that either is necessary.
