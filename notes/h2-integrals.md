# H2: the weighted residual by the integral route

**Go.** For fixed rational trial vectors of 9, 20, 42 and 78 James-Coolidge functions, N = ⟨u, u⟩, E = ⟨u, Hu⟩/N and τ = ∫ r12 |(H − E)u|²/N come out as enclosures with radii below 1e-24,
all angular numbers m and both ends included. For 78 functions this takes **7 CPU seconds**, since each quantity collapses into one 1D integral. Sampling of the same
vectors agrees within 1.9 standard errors. The estimated width for 78 functions is 0.240 mHa.

| rule, fixed beforehand | result |
|---|---|
| (i) every integral enclosed, ends included, with proof | yes: sections 2 to 4 |
| (ii) integral route and sampling within 3 standard errors, at least 20 functions | yes: 78 functions, largest difference 1.6 standard errors |
| (iii) below 20 CPU hours for a width below 0.8 mHa | yes: 7.3 CPU s measured for 78 functions, no extrapolation |

What is an enclosure and what is not: N, E and τ are full enclosures for the stored vectors, *provided the code is right*; it is not a checker and nobody has verified it line by line.
The **width is an estimate**, because the a priori constants ρ = −1.069984 and e₀ = −1.854254 still come from float quadrature for H2⁺ (`two-electron-scoping.md`, section 3).
Labels: **[proven]** argument given here; **[checked]** compared with an independent calculation; **[estimate]**; **[literature]** taken over.
Code: `experiments/twoel/h2_neumann.py` (integrals), `h2_singles.py` (single integrals), `h2_vectors.py` (vectors, sampling); tests: `tests/test_h2_integrals.py`.

## 1. Results

Enclosures, shown to fewer digits than they have:

| functions | N | E | τ | width, mHa [estimate] |
|---|---|---|---|---|
| 9 | 1.000391615183 | −1.173419271715 | 7.80453947587e-3 | 54.4 |
| 20 | 1.000286129453 | −1.174266203310 | 2.33897633770e-3 | 17.1 |
| 42 | 1.000349151561 | −1.174463685783 | 1.57056482991e-4 | 1.177 |
| 78 | 1.000343636602 | −1.174473699622 | 3.20402717152e-5 | 0.2404 |

Sampling of the same vectors with points the fit did not see. Sample A: 16 scrambled Sobol sets of 2^16 points; sample B: 16 other sets of 2^18. In brackets (sample − integral)/standard error [checked]:

| functions | sample | N | E | τ |
|---|---|---|---|---|
| 9 | A | 1.00005 ± 23e-5 (−1.5) | −1.173412 ± 24e-6 (0.3) | 7.8022e-3 ± 60e-7 (−0.4) |
| | B | 1.00039 ± 12e-5 (0.0) | −1.173391 ± 20e-6 (1.4) | 7.8077e-3 ± 34e-7 (0.9) |
| 20 | A | 0.99994 ± 22e-5 (−1.6) | −1.174284 ± 15e-6 (−1.2) | 2.3383e-3 ± 23e-7 (−0.3) |
| | B | 1.00028 ± 12e-5 (−0.1) | −1.174253 ± 7.1e-6 (1.8) | 2.3404e-3 ± 11e-7 (1.3) |
| 42 | A | 1.00001 ± 22e-5 (−1.5) | −1.1744642 ± 6.0e-6 (−0.1) | 1.5731e-4 ± 2.3e-7 (1.1) |
| | B | 1.00034 ± 12e-5 (−0.1) | −1.1744650 ± 4.0e-6 (−0.3) | 1.5686e-4 ± 1.6e-7 (−1.2) |
| 78 | A | 1.00000 ± 22e-5 (−1.5) | −1.1744749 ± 2.2e-6 (−0.5) | 3.2080e-5 ± 6.8e-8 (0.6) |
| | B | 1.00033 ± 12e-5 (−0.1) | −1.1744744 ± 1.7e-6 (−0.4) | 3.1997e-5 ± 3.7e-8 (−1.2) |

Within a sample all rows use the same points, so the four −1.5 for N are one observation, not four. Sampling tests τ to about 0.1%; the finer check is the set of exact identities in section 5.

## 2. Reduction to one-dimensional integrals

Lengths in h = R/2, R = 7/5. x = ξ, y = η, D = x² − y², w = √((x²−1)(1−y²)), ρ = 2 r12/R (here ρ is a distance), φ the relative angle, B = 2a:
ρ² = S − 2 w₁w₂ cos φ, S = x₁² + y₁² + x₂² + y₂² − 2 − 2x₁y₁x₂y₂. An integral over space is 4π²h⁶ I, with I = ∫dx₁dy₁dx₂dy₂ ⟨F⟩_φ e^(−B(x₁+x₂)) and F containing D₁D₂.

**The integrands** [proven]. u = e^(−a(x₁+x₂)) U and Hu = e^(−a(x₁+x₂)) (P/D₁ + P′/D₂). P is a polynomial in x, y times powers ρ^q, q ≥ −1; P′ is P with the electrons exchanged. Exchange symmetry gives

    N: U² D₁D₂      ⟨u,Hu⟩: 2UP D₂      r12-weighted: ρU² D₁D₂,  2ρUP D₂,  2ρP² D₂/D₁ + 2ρPP′      τ = h (T₀ − 2E T₁ + E² T₂)/N

with T₂, T₁, T₀ the last three. So D₂/D₁ occurs, D₁/D₂ is its mirror image, and **electron 2 never has a denominator**. ρP² contains ρ^q with q ≥ −1.

**Angle** [proven]. Even q: ρ^(2k) averages to a polynomial. Odd q = 2k − 1: ρ^(2k)/ρ = Σ_{m≤k} G_{k,m} (w₁w₂)^m cos mφ/ρ, where, with V = (w₁w₂)²,
G_{k,m} = ε_m Σ_{j=m, m+2, …, k} C(k,j) (−1)^j C(j,(j−m)/2) S^(k−j) V^((j−m)/2), ε₀ = 1, else 2.

**Neumann's series** [literature; checked pointwise for m = 0 to 4]:

    ⟨cos mφ/ρ⟩ = Σ_{n≥m} κ (w₁w₂)^m P_n^(m)(x_<) Q_n^(m)(x_>) P_n^(m)(y₁) P_n^(m)(y₂),   κ = (−1)^m (2n+1) [(n−m)!/(n+m)!]²,   ^(m) = m-th derivative.

*m > 0:* the factor (w₁w₂)^m from the angle meets the one in the series. The product is V^m, a polynomial, so no half-integer power is left; each electron gets (x²−1)^m (1−y²)^m.

**The sum stops, for every term** [proven]. The y₂ integral is ∫(1−y²)^m P_n^(m)(y) y^d dy. Integrate by parts m times; the boundary terms vanish because of (1−y²)^m. What is left is P_n against a polynomial of degree m + d: zero for
n > m + d, and by parity for n + m + d odd. This holds for m = 0 and m > 0 alike and needs no denominator for electron 2, which is the case. For 78 functions n goes up to 14 (m = 0) and 8 (m = 6).
*Exchange of sum and integral:* for x₁ ≠ x₂ the series converges geometrically, uniformly in y₁, y₂ [literature]; x₁ = x₂ has measure zero; the full integrand is absolutely integrable, so Fubini applies.

**y₁** [proven]. With f(y) = (1−y²)^m P_n^(m)(y) y^b, even: ∫f/(x²−y²) dy = f(x) L/x − M(x), L = log((x+1)/(x−1)), M(x) = ∫(f(x)−f(y))/(x²−y²) dy, a polynomial.

**x₂** [proven]. Put p = (x²−1)^m P_n^(m). Then (x²−1)^m Q_n^(m) = pL/2 − w̃ with a polynomial w̃, from W₀ = W_n (Q_n = P_n L/2 − W_n) and W_{j+1} = (x²−1)^j P_n^(j) + (x²−1) W_j′ − 2jx W_j, w̃ = W_m.
For the power x₂^c let g, h be the polynomials with ∫_x^∞ t^c p e^(−Bt) dt = e^(−Bx) g(x) and the same for w̃ and h. One integration by parts of the part with L gives

    ∫₁^∞ x₂^c [p(x_<)(pL/2 − w̃)(x_>)] e^(−Bx₂) dx₂ = e^(−B) g(1) [p (L − E₁(B(x−1)))/2 − w̃] + e^B g(−1) p E₁(B(x+1))/2 + e^(−Bx) s,

s = w̃g + p (r/2 − h), with r defined by e^(−Bx) r(x) = ∫_x^∞ [(g(t)−g(−1))/(t+1) − (g(t)−g(1))/(t−1)] e^(−Bt) dt. The terms gL cancel exactly.

**Result.** Everything but the last integration is polynomial algebra over the rationals, so all n, m, powers and functions are added *before* integrating. With t = x₁ − 1, L = log(1+2/t), Ē = E₁(Bt), Ē′ = e^(2B) E₁(B(t+2)),

    e^(2B) I = ∫₀^∞ e^(−Bt)/(1+t) { (L−Ē)(a₂L + a₁) − b₁L − b₀ + e^(−Bt)(s₁L + s₀) + Ē′(p₁L + p₀) } dt        (*)

with eight rational polynomials: **one integral for each of the five quantities, however many functions.**

## 3. Cancellation at large ξ

(x²−1)^m Q_n^(m) decays like x^(m−n−1), but pL/2 and w̃ grow like x^(n+m). In (*) the polynomials are exact, so cancellation happens in one place, the final evaluation of the bracket. We estimate it from the sum of the
absolute terms and raise the precision: 5 to 98 bits are lost, and we use 195 to 287. The estimate chooses the precision and is not part of the proof; were it wrong, the ball would be wide, not false.

## 4. The two ends

Put t = e^(−y). Then `acb.integral` integrates over t from δ to T; the integrand is holomorphic for Re t > 0, and the code returns "not a number" to the quadrature where that is not certain.
Let σ(t) = Σ_i σ_i t^i, σ_i the sum over the eight polynomials of the absolute value of their coefficient of t^i.

**Near ξ₁ = 1** [proven]. If B ≥ 2/3 and δ ≤ min(1, 1/B), then |part of (*) from 0 to δ| ≤ σ(δ) δ [(log(3/δ) + 1)² + 1].
*Proof.* Let ℓ = log(3/t) ≥ log 3 > 1. L = log((2+t)/t) ≤ ℓ. E₁(z) ≤ e^(−z) log(1+1/z) (Abramowitz and Stegun 5.1.20) gives Ē ≤ log(2/(Bt)) ≤ ℓ, as Bt ≤ 1 and 2/B ≤ 3. L and Ē are positive, so |L − Ē| ≤ ℓ.
Ē′ ≤ e^(2B) e^(−B(t+2))/(B(t+2)) ≤ 1/(2B) ≤ 3/4. Every factor next to a polynomial is thus at most ℓ², the bracket at most σ(δ)ℓ², the prefactor at most 1, and ∫₀^δ ℓ² dt = δ[(log(3/δ)+1)² + 1]. ∎

**Large ξ₁** [proven]. If T ≥ max(2, 1/B), then |part from T on| ≤ ∫_T^∞ σ(t) e^(−Bt) dt, which is e^(−BT) times an explicit polynomial.
*Proof.* L ≤ 2/t ≤ 1. Bt ≥ 1, so Ē ≤ e^(−Bt)/(Bt) ≤ 1, and |L − Ē| ≤ 1. Ē′ ≤ 1/(B(t+2)) ≤ 1. The prefactor is at most e^(−Bt). ∎

Values in the twenty integrals of section 1, to be compared with a tolerance of 2^−110 = 7.7e-34: δ = e^(−88) or e^(−96), bound between 3.3e-37 and 7.3e-34; T = e^4 to e^4.75 (55 to 116), bound between 2.9e-45 and 4.6e-34. Both are
added to the radius. The assumption B ≥ 2/3 holds with room (B = 1.8 to 2.2).

## 5. Tests of the parts [checked]

- **52 single integrals against sampling** (`h2_singles.py`): (w₁w₂)^m cos mφ/ρ for m = 0 to 3 and ρ^q for q = 0, 1, 2, 3, 4, weights 1 and 1/D₁, total degree 5 to 21. The sampling takes the angle from Cartesian coordinates and uses none of section 2.
  Largest difference 2.1 standard errors. At m = 3 and high degree the sampling is good to about 5%, so there it is a weak test.
- **Exact identities**, for a mixed polynomial and q = −1, 0, 1, 2, 3, 5, to 18 digits or more: D₁/D₁ = 1 ties the integrals with a denominator to those without; exchanging the electrons swaps the inner and the outer variable, and the terms where the series stops.
- **The older m = 0 code** `h2_integral.py`, which organises the x₂ integral differently: agreement to 24 digits.
- **Hamiltonian**: P/D₁ + P′/D₂ against `h2.py` at random points; ⟨f, Hg⟩ = ⟨Hf, g⟩ for two different functions with r12.
- **Residual**: P → P + D₁K with K odd under exchange leaves Hu unchanged but changes both parts of 2ρP²D₂/D₁ + 2ρPP′; the sum stays the same.
- **Ends**: the integral of the absolute value over a piece of each end is below its bound.

## 6. Cost

CPU time on one core of the shared machine [measured]. "Terms" counts the triples (monomial, m, n) that would each be an integral of their own without grouping.

| functions | terms | 1D integrals | algebra, s | integration, s | total, s | bits for ρP² | degree in (*) |
|---|---|---|---|---|---|---|---|
| 9 | 9,494 | 5 | 0.2 | 4.1 | 4.3 | 250 | 20 |
| 20 | 26,011 | 5 | 0.4 | 4.7 | 5.1 | 262 | 24 |
| 42 | 61,088 | 5 | 0.9 | 5.1 | 6.0 | 284 | 28 |
| 78 | 128,429 | 5 | 1.8 | 5.5 | 7.3 | 287 | 32 |

One integral takes 0.7 to 2.2 s, about 2,900 to 4,200 evaluations of the integrand. The two E₁ values take about two thirds of an evaluation at 196 bits and about half at 287, the polynomials nearly all the rest. The scoping note expected
186 integrals and 0.5 hours for 42 functions; adding up the powers of ξ₂ and all m exactly removes that factor. The expensive part of a proof is therefore writing and reviewing the checker, not running it.

## 7. What is not settled

1. ρ and e₀ need enclosures of the two lowest H2⁺ levels at R = 7/5. Until then no H2 interval is proven, whatever the accuracy of τ.
2. Neumann's series with these constants, and its uniform convergence, are taken from the literature and checked numerically, not proven here. A checker must cite or prove them.
3. The factor κ, the y₁ quotient formula and the ends rest on our derivation and on the tests above; nobody else has read them. The step to read most carefully is the exchange of sum and integral.
4. That u lies in the domain of H, and the weighted bound itself, are taken from the scoping note.
5. FLINT is trusted: `acb.integral`, E₁, log, exp, and rational polynomials. A checker with its own arithmetic would have to replace these.
