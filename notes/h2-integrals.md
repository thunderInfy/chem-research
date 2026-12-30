# H2: the weighted residual by the integral route

**Go.** For fixed rational trial vectors u of 9, 20, 42 and 78 James-Coolidge functions, J = ⟨u, u⟩/(4π²h⁶), E = ⟨u, Hu⟩/⟨u, u⟩ and τ = ∫ r12 |(H − E)u|²/⟨u, u⟩ come out as enclosures with radii of at most 2e-32 (section 1),
all angular numbers m and both ends included. For 78 functions this takes **7 CPU seconds**, since each quantity collapses into one 1D integral. Sampling of the same
vectors agrees within 1.9 standard errors. The estimated width for 78 functions is 0.240 mHa.

**The norm.** N = ⟨u, u⟩ is the integral of u² over d³r₁d³r₂ in bohr. Code and tables give **J = N/(4π²h⁶)**, h = R/2 = 7/10, not N itself: N = 4π²h⁶J with 4π²h⁶ = 4.6445963527... The factor cancels in E and τ.
(Corrected 2026-12-30: the radii are those of J, E and τ, computed by `h2_neumann.py` for these four stored vectors. They are not the radii of N, and not those of the later checker `h2_check.py`, which has its own precision.)

| rule, fixed beforehand | result |
|---|---|
| (i) every integral enclosed, ends included, with proof | yes: proofs in sections 2 to 4; what they rest on is in section 7 |
| (ii) integral route and sampling within 3 standard errors, at least 20 functions | yes: 78 functions, largest difference 1.6 standard errors |
| (iii) below 20 CPU hours for a width below 0.8 mHa | yes: 7.3 CPU s measured for 78 functions, no extrapolation |

What is an enclosure and what is not: J, E and τ are full enclosures for the stored vectors, *provided the code is right*; it is not a checker and nobody has verified it line by line.
The **width is an estimate**, computed in floats with ρ = −1.069984 and e₀ = −1.854254 (`two-electron-scoping.md`, section 3). (Corrected 2026-12-30: both constants are now proven in [h2plus-exact.md](h2plus-exact.md), and for 78 functions the interval is proven in [h2-exact.md](h2-exact.md), by another program.)
Labels: **[proven]** argument given here; **[checked]** compared with an independent calculation; **[estimate]**; **[literature]** taken over.
Code: `experiments/twoel/h2_neumann.py` (integrals), `h2_singles.py` (single integrals), `h2_vectors.py` (vectors, sampling); tests: `tests/test_h2_integrals.py`.

## 1. Results

Enclosures of J (not N), E and τ from `h2_neumann.py` for the four stored vectors, shown to fewer digits than they have; radii rounded up. The tests repeat the rows for 9 and 20 functions and require radii below 1e-24.

| functions | J | E | τ | width, mHa [estimate] | radii of J, E, τ |
|---|---|---|---|---|---|
| 9 | 1.000391615183 | −1.173419271715 | 7.80453947587e-3 | 54.4 | 3e-34, 6e-34, 8e-33 |
| 20 | 1.000286129453 | −1.174266203310 | 2.33897633770e-3 | 17.1 | 6e-34, 2e-33, 2e-32 |
| 42 | 1.000349151561 | −1.174463685783 | 1.57056482991e-4 | 1.177 | 2e-34, 4e-34, 6e-33 |
| 78 | 1.000343636602 | −1.174473699622 | 3.20402717152e-5 | 0.2404 | 2e-34, 7e-34, 8e-33 |

Sampling of the same vectors with points the fit did not see. Sample A: 16 scrambled Sobol sets of 2^16 points; sample B: 16 other sets of 2^18. In brackets (sample − integral)/standard error [checked].
The points carry weights for d³r₁d³r₂ in bohr; the weighted sum of u² estimates N and is divided by 4π²h⁶:

| functions | sample | J | E | τ |
|---|---|---|---|---|
| 9 | A | 1.00005 ± 23e-5 (−1.5) | −1.173412 ± 24e-6 (0.3) | 7.8022e-3 ± 60e-7 (−0.4) |
| | B | 1.00039 ± 12e-5 (0.0) | −1.173391 ± 20e-6 (1.4) | 7.8077e-3 ± 34e-7 (0.9) |
| 20 | A | 0.99994 ± 22e-5 (−1.6) | −1.174284 ± 15e-6 (−1.2) | 2.3383e-3 ± 23e-7 (−0.3) |
| | B | 1.00028 ± 12e-5 (−0.1) | −1.174253 ± 7.1e-6 (1.8) | 2.3404e-3 ± 11e-7 (1.3) |
| 42 | A | 1.00001 ± 22e-5 (−1.5) | −1.1744642 ± 6.0e-6 (−0.1) | 1.5731e-4 ± 2.3e-7 (1.1) |
| | B | 1.00034 ± 12e-5 (−0.1) | −1.1744650 ± 4.0e-6 (−0.3) | 1.5686e-4 ± 1.6e-7 (−1.2) |
| 78 | A | 1.00000 ± 22e-5 (−1.5) | −1.1744749 ± 2.2e-6 (−0.5) | 3.2080e-5 ± 6.8e-8 (0.6) |
| | B | 1.00033 ± 12e-5 (−0.1) | −1.1744744 ± 1.7e-6 (−0.4) | 3.1997e-5 ± 3.7e-8 (−1.2) |

Within a sample all rows use the same points, so the four values near −1.5 for J are one observation, not four. Sampling tests τ to about 0.1%; the finer check is the set of exact identities in section 5.

## 2. Reduction to one-dimensional integrals

Lengths in h = R/2, R = 7/5. x = ξ, y = η, D = x² − y², w = √((x²−1)(1−y²)), ρ = 2 r12/R (here ρ is a distance), φ the relative angle, B = 2a:
ρ² = S − 2 w₁w₂ cos φ, S = x₁² + y₁² + x₂² + y₂² − 2 − 2x₁y₁x₂y₂. An integral over space is 4π²h⁶ I, with I = ∫dx₁dy₁dx₂dy₂ ⟨F⟩_φ e^(−B(x₁+x₂)) and F containing D₁D₂. J is the I of u².

**The integrands** [proven]. u = e^(−a(x₁+x₂)) U and Hu = e^(−a(x₁+x₂)) (P/D₁ + P′/D₂). P is a polynomial in x, y times powers ρ^q, q ≥ −1; P′ is P with the electrons exchanged. Exchange symmetry gives

    J: U² D₁D₂      ⟨u,Hu⟩: 2UP D₂      r12-weighted: ρU² D₁D₂,  2ρUP D₂,  2ρP² D₂/D₁ + 2ρPP′      τ = h (T₀ − 2E T₁ + E² T₂)/J

with T₂, T₁, T₀ the I of the last three. So D₂/D₁ occurs, D₁/D₂ is its mirror image, and **electron 2 never has a denominator**. ρP² contains ρ^q with q ≥ −1.

**Angle** [proven]. Even q: ρ^(2k) averages to a polynomial. Odd q = 2k − 1: ρ^(2k)/ρ = Σ_{m≤k} G_{k,m} (w₁w₂)^m cos mφ/ρ, where, with V = (w₁w₂)²,
G_{k,m} = ε_m Σ_{j=m, m+2, …, k} C(k,j) (−1)^j C(j,(j−m)/2) S^(k−j) V^((j−m)/2), ε₀ = 1, else 2.

**Neumann's series** [proven; checked pointwise for m = 0 to 4]. For x₁, x₂ > 1, x₁ ≠ x₂, and all y₁, y₂ in [−1, 1],

    ⟨cos mφ/ρ⟩ = Σ_{n≥m} κ (w₁w₂)^m P_n^(m)(x_<) Q_n^(m)(x_>) P_n^(m)(y₁) P_n^(m)(y₂),   κ = (−1)^m (2n+1) [(n−m)!/(n+m)!]²,   ^(m) = m-th derivative.

Let Y_n(y) = (1−y²)^(m/2) P_n^(m)(y), A = (n+m)!/(n−m)! and, for x > 1, Q_n(x) = ½∫₋₁¹ P_n(v)/(x−v) dv. (Q₀ = L/2, Q₁ = xL/2 − 1, L as below, and the recurrence of P_n: the Q_n of the code.)

*1. Angular functions.* Legendre's equation differentiated m times gives ((1−y²)Y_n′)′ − m²Y_n/(1−y²) = −n(n+1)Y_n. By parts, ∫Y_nY_k = (−1)^m ∫P_k [(1−y²)^m P_n^(m)]^(m); the last factor has degree n and (−1)^m A times the
leading coefficient of P_n. So ∫Y_nY_k = 0 for k ≠ n, and ∫Y_n² = 2A/(2n+1). Completeness in L²(−1, 1): if f is orthogonal to all Y_n, n ≥ m, then (1−y²)^(m/2) f is orthogonal to all polynomials, so f = 0.

*2. Radial equation.* Put electron 2 at x₂ > 1, angle 0, and c(x) = ∫⟨cos mφ/ρ⟩ Y_n(y₁) dy₁ at x₁ = x. For F smooth with compact support in (1, ∞), ψ = F(x) Y_n(y) cos mφ is smooth in space with compact support
(w^m cos mφ is a polynomial in the Cartesian w cos φ, w sin φ). So ∫Δψ/ρ d³r = −4πψ(r₂). With d³r = D dx dy dφ, DΔ = ∂ₓ(x²−1)∂ₓ + ∂_y(1−y²)∂_y + [1/(x²−1) + 1/(1−y²)]∂_φ² and step 1 this reads

    ∫ c ℓF dx = −2 Y_n(y₂) F(x₂),      ℓF = ((x²−1)F′)′ − n(n+1)F − m²F/(x²−1):

ℓc = 0 on both sides of x₂, and (x²−1)c′ jumps by −2Y_n(y₂) there. (Added 2026-12-30: c is locally integrable by the majorant below, and it solves ℓc = −2Y_n(y₂)δ(x − x₂) as a distribution. ℓ is regular on (1, ∞), so c
equals almost everywhere a function that is C² on each side and continuous at x₂. The integral c itself is continuous, so it is that function everywhere: let ω be the point of the unit sphere with height y and angle φ, dω = dy dφ.
For x > 1, (x, ω) are smooth coordinates, so on a compact interval of x |ω − ω₂| ≤ Cρ. The integrand is then at most C′/|ω − ω₂|, which is integrable over the sphere and does not depend on x; use dominated convergence.)

*3. Solution.* ℓ annihilates f = (x²−1)^(m/2) P_n^(m) and g = (x²−1)^(m/2) Q_n^(m). (Q_n solves Legendre's equation: ∂ₓ(1−x²)∂ₓ = ∂_v(1−v²)∂_v on 1/(x−v), then by parts.) As x → 1, c is bounded and g is not (log(x−1) or (x−1)^(−m/2)); as x → ∞, c → 0 and f does not.
So c = α f(x_<) g(x_>), and the jump gives αW = −2Y_n(y₂) with the constant W = (x²−1)(fg′ − f′g). Read W off at infinity: with k the leading coefficient of P_n, orthogonality gives k∫P_n vⁿ = 2/(2n+1), so Q_n = x^(−n−1)/(k(2n+1)) + ..., a power series in 1/x. Then
f ~ k n!/(n−m)! xⁿ, g ~ (−1)^m (n+m)!/(n! k (2n+1)) x^(−n−1), hence W = −(2n+1)(−1)^m A/(2n+1) = (−1)^(m+1) A and α = 2(−1)^m Y_n(y₂)/A.

*4. Constant.* In L²(dy₁) the average is Σ c Y_n(y₁)(2n+1)/(2A). The constants give κ, the four square roots (w₁w₂)^m.

*5. Convergence.* Put a(x) = x + √(x²−1). On [−1, 1], |P_n^(m)| ≤ n^(2m) (Markov). For x > 1, P_n ≤ a(x)ⁿ (Laplace's integral), and P_n^(m) ≤ (n/(x−1))^m a(x)ⁿ since all zeros of P_n and its derivatives are in (−1, 1). Rodrigues' formula and n integrations by parts give
Q_n(x) = 2^(−n−1) ∫(1−v²)ⁿ/(x−v)^(n+1) dv, and (1−v²)/(2(x−v)) ≤ 1/a(x), so |Q_n^(m)| ≤ (n+m)^m (x−1)^(−m−1) a(x)^(−n). The n-th term is at most C (2n+1)(n+m)^(6m) qⁿ with q = a(x_<)/a(x_>) < 1 and C depending on m, x₁, x₂ only:
geometric convergence, **uniform in y₁, y₂**, locally uniform in x₁ ≠ x₂. So the sum is continuous in y₁ and equals the average at every point, not just in L². ∎
*Not uniform* up to x₁ = x₂. That q → 1 there only shows that this estimate is lost. The reason is: at y₁ = y₂ (w > 0) the average grows like log(1/|x₁ − x₂|) as x₁ → x₂, while every partial sum stays bounded.
At x₁ = x₂, y₁ = y₂ (w > 0) the average itself is +∞ for every m, as 1/ρ ~ const/|φ|.

*m > 0:* the factor (w₁w₂)^m from the angle meets the one in the series. The product is V^m, a polynomial, so no half-integer power is left; each electron gets (x²−1)^m (1−y²)^m.

**The sum stops, for every term** [proven]. The y₂ integral is ∫(1−y²)^m P_n^(m)(y) y^d dy. Integrate by parts m times; the boundary terms vanish because of (1−y²)^m. What is left is P_n against a polynomial of degree m + d: zero for
n > m + d, and by parity for n + m + d odd. This holds for m = 0 and m > 0 alike and needs no denominator for electron 2, which is the case.
For 78 functions n goes up to 14 − m in the r12-weighted integrals, m = 0 to 6: 14 for m = 0, 8 for m = 6. The reason: count ρ as one power of y₂. Then U and P have degree at most 5 in y₂ and P′ at most 7,
so ρU²D₂, ρUPD₂, ρP²D₂ and ρPP′ have at most 13. A term with ρ^(2k−1) thus has at most 14 − 2k powers of y₂ itself, and G_{k,m} adds 2k − 2m. So d ≤ 14 − 2m. As q ≤ 11, k and m are at most 6. The code reaches n = 14 − m for each m [measured].

**Exchange of sum and integral** [proven]. We do not sum term by term over the whole domain; integrability of the full integrand would not justify that.
*Majorant.* Before the series is used, F is a finite sum of polynomials times ρ^q or (w₁w₂)^m cos mφ/ρ, q ≥ −1, with weight 1 or 1/D₁. B = 2a > 0. As ρ ≤ x₁ + x₂ and w ≤ x, half of the exponential absorbs the growth: the absolute value of each term, its factor e^(−B(x₁+x₂)) included, is at most C e^(−B(x₁+x₂)/2) (1+1/ρ)(1+1/D₁). In space dx dy dφ = d³r/D and
x ≥ |r|, so with b = B/2 it remains to bound ∫∫ e^(−b|r₁|−b|r₂|) (1/D₁ + 1/D₁²)(1+1/ρ)/D₂ d³r₁d³r₂. D is the product of the distances to the nuclei: 1/D and 1/D² are locally integrable, and bounded far away. For every r₁, 1/(D₂ρ) ≤ ½(1/D₂² + 1/ρ²) and
∫e^(−b|r₂|)/ρ² d³r₂ ≤ 4π + ∫e^(−b|r₂|) d³r₂ (ρ < 1, ρ > 1). So the r₂ integral is bounded *uniformly in r₁*, simultaneous coalescences included, and the r₁ integral is finite.
*Order.* By Fubini for this function, integrate over φ, y₂, y₁ first; x₁ = x₂ has measure zero. At fixed x₁ ≠ x₂, both > 1, the convergence is uniform in y₁, y₂ and D₁ ≥ x₁² − 1 > 0, so y₂ may be integrated term by term. This removes the whole tail n > m + d, with a cutoff
independent of x₁, x₂. Each of the finitely many terms left is, after y₁, at most a polynomial times (1+L(x₁))(1+L(x_>)) e^(−B(x₁+x₂)), integrable as L is logarithmic at 1; so they may be integrated one by one.
*Diagonal.* At x₁ = x₂, y₁ = y₂ the average is +∞ if w > 0. If w = 0 there, both electrons are at one point of the axis, ρ = 0 for every φ, and for m > 0 the average is not defined. This does no harm: the series is not used at x₁ = x₂, and by the majorant the part with |x₁ − x₂| < ε tends to 0 with ε.

**y₁** [proven]. With f(y) = (1−y²)^m P_n^(m)(y) y^b, even: ∫f/(x²−y²) dy = f(x) L/x − M(x), L = log((x+1)/(x−1)), M(x) = ∫(f(x)−f(y))/(x²−y²) dy, a polynomial.

**x₂** [proven]. Put p = (x²−1)^m P_n^(m). Then (x²−1)^m Q_n^(m) = pL/2 − w̃ with a polynomial w̃, from W₀ = W_n (Q_n = P_n L/2 − W_n) and W_{j+1} = (x²−1)^j P_n^(j) + (x²−1) W_j′ − 2jx W_j, w̃ = W_m.
For the power x₂^c let g, h be the polynomials with ∫_x^∞ t^c p e^(−Bt) dt = e^(−Bx) g(x) and the same for w̃ and h. One integration by parts of the part with L gives

    ∫₁^∞ x₂^c [p(x_<)(pL/2 − w̃)(x_>)] e^(−Bx₂) dx₂ = e^(−B) g(1) [p (L − E₁(B(x−1)))/2 − w̃] + e^B g(−1) p E₁(B(x+1))/2 + e^(−Bx) s,

s = w̃g + p (r/2 − h), with r defined by e^(−Bx) r(x) = ∫_x^∞ [(g(t)−g(−1))/(t+1) − (g(t)−g(1))/(t−1)] e^(−Bt) dt. The terms gL cancel exactly.

**Result.** Everything but the last integration is polynomial algebra over the rationals, so all n, m, powers and functions are added *before* integrating. With t = x₁ − 1, L = log(1+2/t), Ē = E₁(Bt), Ē′ = e^(2B) E₁(B(t+2)),

    e^(2B) I = ∫₀^∞ e^(−Bt)/(1+t) { (L−Ē)(a₂L + a₁) − b₁L − b₀ + e^(−Bt)(s₁L + s₀) + Ē′(p₁L + p₀) } dt        (*)

with eight rational polynomials: **one integral for each of the five quantities, however many functions.**

## 3. Cancellation at large ξ

(x²−1)^m Q_n^(m) decays like x^(m−n−1), but pL/2 and w̃ grow like x^(n+m−1), as p has degree n+m and L ~ 2/x (n = m = 0: w̃ = 0, nothing cancels). In (*) the polynomials are exact, so cancellation happens in one place, the final evaluation of the bracket. We estimate it from the sum of the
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
added to the radius. The assumption B ≥ 2/3 holds with room (B = 1.8 to 2.2). The code checks these
assumptions on B, δ and T at run time; it also refuses a ball that is not finite and a J that is not certainly positive.

## 5. Tests of the parts [checked]

- **52 single integrals against sampling** (`h2_singles.py`): (w₁w₂)^m cos mφ/ρ for m = 0 to 3 and ρ^q for q = 0, 1, 2, 3, 4, weights 1 and 1/D₁, total degree 5 to 21. The sampling takes the angle from Cartesian coordinates and uses none of section 2.
  Largest difference 2.1 standard errors. At m = 3 and high degree the sampling is good to about 5%, so there it is a weak test.
- **Exact identities**, for a mixed polynomial and q = −1, 0, 1, 2, 3, 5, to 18 digits or more: D₁/D₁ = 1 ties the integrals with a denominator to those without; exchanging the electrons swaps the inner and the outer variable, and the terms where the series stops.
- **The older m = 0 code** `h2_integral.py`, which organises the x₂ integral differently: agreement to 24 digits.
- **Hamiltonian**: P/D₁ + P′/D₂ against `h2.py` at random points; ⟨f, Hg⟩ = ⟨Hf, g⟩ for two different functions with r12.
- **Residual**: P → P + D₁K with K odd under exchange leaves Hu unchanged but changes both parts of 2ρP²D₂/D₁ + 2ρPP′; the sum stays the same.
- **Norm**: for u = r12 e^(−ξ₁−ξ₂) J = 2h² ∫∫D e^(−2x) · ∫∫D(x²+y²−1) e^(−2x) = 2h² (13/6)(122/15) e^(−4) = (38857/2250) e^(−4). The code gives this to 18 digits, and
  4π²h⁶J agrees to 1e-6 with N from a quadrature in spherical coordinates in bohr, which does not use section 2.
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

1. ρ and e₀, needed to turn E and τ into a lower bound, are proven in [h2plus-exact.md](h2plus-exact.md); the checker for E, τ and the bound is described in [h2-exact.md](h2-exact.md).
2. The textbook facts, with proofs (added 2026-12-30). Take Rodrigues' formula P_n = [(x²−1)ⁿ]^(n)/(2ⁿn!) as the definition; k = (2n)!/(2ⁿn!²) is its leading coefficient and P_n(±1) = (±1)ⁿ.
   *Legendre's equation:* z = (x²−1)ⁿ satisfies (x²−1)z′ = 2nxz; differentiate n + 1 times. *Orthogonality:* n integrations by parts give ∫P_n q = 0 for deg q < n and
   ∫P_n vⁿ = 2⁻ⁿ∫(1−v²)ⁿ dv = 2^(n+1) n!²/(2n+1)!, so k∫P_n vⁿ = 2/(2n+1). *Laplace's integral:* Cauchy's formula for the n-th derivative on the circle z = x + s e^(iθ), s² = x² − 1, where z² − 1 = 2s e^(iθ)(x + s cos θ), gives
   P_n(x) = (1/2π)∫(x + s cos θ)ⁿ dθ. So P_n ≤ a(x)ⁿ for x > 1 and |P_n| ≤ 1 on [−1, 1]. *Derivatives on [−1, 1]* (in place of Markov's inequality): for j < n, ∫P_n′P_j = P_nP_j|₋₁¹ = 1 − (−1)^(n+j), so P_n′ is the sum of
   (2j+1)P_j over j = n−1, n−3, …; hence |P_n^(m)| ≤ P_n^(m)(1) ≤ (n(n+1)/2)^m ≤ n^(2m). *∫Δψ/ρ = −4πψ(r₂):* Green's second identity outside the ball ρ < ε, where 1/ρ is harmonic, then ε → 0.
   *E₁(z) < e^(−z) log(1+1/z)* for z > 0 (Abramowitz and Stegun 5.1.20): the difference right minus left tends to 0 for z → ∞ and has the derivative e^(−z)[1/(z+1) − log(1+1/z)] < 0.
3. That the code computes these formulas is checked by section 5, not proven. Sampling would show an error common to note and code only if it exceeds about 0.1% of τ.
4. The weighted bound itself is taken from section 2 of [two-electron-scoping.md](two-electron-scoping.md). That u lies in the domain of H is not shown here; it is proven in section 2 of [h2-exact.md](h2-exact.md). (Corrected 2026-12-30: this item had named the scoping note for both.)
5. FLINT is trusted: `acb.integral`, E₁, log, exp, and rational polynomials. A checker with its own arithmetic would have to replace these.
