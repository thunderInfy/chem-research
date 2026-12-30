# Exact bounds for the two lowest levels of H2+

A certificate of rational numbers and a checker of about 230 lines, without floating point and with no package but the standard library and our `chemcert.source`, prove for h = −Δ/2 − 1/r_A − 1/r_B
(one electron, fixed nuclei at distance R, no nuclear repulsion; hartree and bohr):

| R | lowest even level | lowest odd level | widths |
|---|---|---|---|
| 7/5 | −1.28426924234301 … −1.28426924234249 | −0.61207997728267 … −0.61207997642716 | 5e-13, 9e-10 |
| 2 | −1.10263421449575 … −1.10263421449494 | −0.66753439221130 … −0.66753439220238 | 8e-13, 9e-12 |

A lower bound for H2 needs a number e₀ below H2 without the electron repulsion, and a number ρ below the second level in the symmetry class of the ground state. The bounds allow

| R | e₀ up to | ρ up to |
|---|---|---|
| 7/5 | −1.8542527705 | −1.0699835281 |
| 2 | −1.7052684290 | −1.1026342145 |

So e₀ = −1.854254 and ρ = −1.069984, first used in [`two-electron-scoping.md`](two-electron-scoping.md) as estimates, are proven to be allowed at R = 7/5.
The checker takes 0.4 s of CPU time per certificate.

    uv run python -m chemcert.twoel.h2plus_check src/chemcert/twoel/certificates/h2plus-R1.4.json

Prior art: Liu, arXiv:2608.25760v2, encloses the lowest level at R = 2 with a width of 1.3e-50 hartree (6.5e-51 in that paper's unit), in interval arithmetic; the value given there lies inside our interval. The lemma in step 1 is
Lemma 6 of that paper, which also cites earlier Temple bounds for H2+ that rest on it, with an accuracy of about 1e-3 hartree. We needed both parities, R = 7/5, and a checker small enough to read.

## Proof, in the order of the code

**1. Separator** (`SEPARATOR`). *In each parity every level but the lowest is ≥ −1/2, for every R > 0.* Write h = k_A + k_B with k_X = −Δ/4 − 1/r_X, a hydrogen problem
with levels −1/n²: −1, with ground state φ_X, then −1/4. Inversion at the midpoint exchanges φ_A and φ_B. So for f of parity s = ±1, ⟨φ_B, f⟩ = s⟨φ_A, f⟩, and the single condition f ⊥ φ_A + sφ_B
makes f orthogonal to both. Then ⟨f, k_X f⟩ ≥ −|f|²/4 for both X, and ⟨f, hf⟩ ≥ −|f|²/2. By min-max at most one level lies below −1/2. ∎

**2. The operator on the trial functions** (`apply_h`). ξ = (r_A + r_B)/R = 1 + t, y = (r_A − r_B)/R, D = ξ² − y². Inversion maps y to −y. For f = e^(−at) p(t, y), p a polynomial, a > 0,

    Δf = 4/(R²D) · [∂_t((ξ² − 1)∂_t f) + ∂_y((1 − y²)∂_y f)],     1/r_A + 1/r_B = 4ξ/(RD),

because r_A r_B = R²D/4. Hence hf = e^(−at) P/D with P = −(2/R²)[…] − (4ξ/R)p, again a polynomial (∂_t acts on p as ∂_t − a).
*f is in the domain H².* f is a smooth function of r_A and r_B that decays exponentially with its derivatives. So its first derivatives are bounded and its second ones are at most C(1 + 1/r_A + 1/r_B) times a
decaying exponential, which is square integrable. The formula for Δf holds away from the axis and extends by continuity to all points but the nuclei. A delta term at a nucleus is
excluded: integrating by parts outside a ball of radius ε leaves a surface term of order ε². So hf is the function above almost everywhere, and h is self-adjoint on H² (Kato).

**3. Energy** (`energy_and_variance`). The volume element is (R/2)³ D dt dy dφ. The constant cancels, and by parity 0 ≤ y ≤ 1 suffices. With I(q) = ∫∫ e^(−2at) q dt dy, I(t^i y^j) = i!/((2a)^(i+1)(j+1)):

    N = I(Dp²),    E = ⟨f, hf⟩/⟨f, f⟩ = I(pP)/N    exactly.

**4. Splitting the residual** (`split`). (h − E)f = e^(−at) Q/D with Q = P − EDp, so the variance is V = I(Q²/D)/N. Q has parity b in y. Put c = Q(0, 1), tB = Q(t, y) − Q(0, y) and
(1 − y²)G = Q(0, y) − c y^b. The last one is divisible because y^j − y^b = −(1 − y²)(y^b + y^(b+2) + … + y^(j−2)). The checker multiplies out Q = c y^b + tB + (1 − y²)G and stops if it fails.

**5. Variance bound** (`inverse_d`). D = 2t + t² + 1 − y² ≥ 2t + (1 − y²) ≥ 2√(2t(1 − y²)). By Cauchy-Schwarz

    (tB + (1 − y²)G)² ≤ (2t + (1 − y²)) · (tB²/2 + (1 − y²)G²) ≤ D · (tB²/2 + (1 − y²)G²),

and with (u + v)² ≤ 2u² + 2v² and y^(2b) ≤ 1:

    V ≤ [2c² I(1/D) + I(tB² + 2(1 − y²)G²)] / N,
    I(1/D) ≤ ∫ e^(−2at)/(2√(2t)) dt · ∫ dy/√(1 − y²) = √π/(4√a) · π/2 = π^(3/2)/(8√a).

The code uses a rational number above the last expression, for every a > 0, from π < 22/7 and an integer square root rounded up.

**6. Bounds** (`enclose`). Let λ₁ be the bottom of h in one parity. λ₁ ≤ E by the variational principle. If E < σ = −1/2, then by step 1 the spectrum in this parity is λ₁ and a part in [σ, ∞), which includes
the essential spectrum [0, ∞). So (h − λ₁)(h − σ) ≥ 0. Its mean value in f is V − (E − λ₁)(σ − E) ≥ 0, hence λ₁ ≥ E − V/(σ − E) (Temple). This falls when V grows, so an upper bound for V is allowed. If E ≥ −1/2 the answer is UNKNOWN.

**7. Numbers for H2** (`shifts`). H = h₁ + h₂ + 1/r₁₂ + 1/R ≥ H₀ = h₁ + h₂ + 1/R. Let g, o be the lowest even and odd levels.
*e₀:* g ≤ o, because |f| is even when f is odd and has the same norm and no larger energy. So H₀ ≥ 2g + 1/R ≥ 2g_L + 1/R.
*ρ:* the ground state of H is symmetric under exchange and even under inversion of both electrons. In that class H₀ splits into pairs even-even and odd-odd; an even-odd pair is odd in total. The odd-odd pairs start at 2o + 1/R. Among
even-even pairs all but the lowest have one electron at or above the second even level, which is ≥ −1/2 by step 1, and the other at or above g. So the second level is ≥ 1/R + min(g − 1/2, 2o) ≥ 1/R + min(g_L − 1/2, 2o_L), for H₀ and by min-max for H.
Both numbers need lower ends only. The checker prints them rounded down, and the bounds rounded outwards.

## What is trusted

- The seven steps above, with the textbook theorems named (Kato, min-max, spectral theorem) and the hydrogen levels.
- `h2plus_check.py`, `chemcert.source` (exit codes and escaped text), Python's `fractions`, `json` and integers. The search `h2plus_find.py` is not trusted.
- The model: point nuclei held fixed, no relativity, Coulomb's law. The bounds are not bounds for the molecule in nature.

## Tests, and which error each one finds

`tests/test_h2plus_check.py`. "Quadrature" integrates N, E and the variance in spherical coordinates around one nucleus, with hf from finite differences in r_A and r_B.

| test | result |
|---|---|
| quadrature, five small vectors | E agrees to 1e-7 (relative) or better. The variance bound is 22.4, 8.5, 14.6, 9.4 and 2.7 times the variance |
| exact case: e^(−r_A−r_B), with −2(1 − y²)/D added to h | E = −2 and V = 0 exactly |
| exact case: one nucleus, e^(−r_A) | residual zero in every power of y the truncation leaves complete |
| published level at R = 2 | Liu's value enclosed; −1.1026342145 agrees to its last digit |

One nucleus switched off does not fit the ansatz: e^(−r_A) = e^(−Rξ/2) e^(−Ry/2) is exponential in y. We therefore take the Taylor polynomial of the second factor and test that the residual vanishes in all powers of y up to n − 2, exactly. The first exact case fits the
ansatz completely, so it also tests the variance. Both extra potentials exist only in the tests.

The interval at R = 2 is narrower than the rounding of −1.1026342145. That number lies 4e-12 below our lower end, so the test encloses Liu's longer value instead and asks that both ends agree with the rounded one to 1e-10.

| error put into a copy of the checker | noticed by |
|---|---|
| sign of the potential; factor 2 in the kinetic term | every test above |
| separator −0.4 or −0.6 | vectors with E = −0.470 (must be UNKNOWN) and −0.547 (must not); the value of ρ |
| the same in Temple's formula only | comparison with the formula written out in the test |
| variance integral without the 1/D that the volume element leaves | quadrature: the "bound" is 0.68 of the variance for the vector concentrated at the nuclei |
| term with c² missing | quadrature: 0.18 of the variance for (535 y + 24 y³ − 1000 t y) e^(−t/2) |
| norm in the variance without D | quadrature: 0.75 of the variance for an odd vector of seven terms with exponent 14, at the nuclei |

With the separator at −0.6 the intervals are wider and still valid; at −0.4 they are narrower and nothing proves them. The vectors of the last two rows were found by a search; on the first three vectors the slack in step 5 hides both errors.

Exit codes: 0 both levels enclosed, 1 UNKNOWN, 2 refused or wrong usage, 3 internal error. The report is built before anything is printed.

## Limits

- The factor 3 to 22 in the variance bound is the price of step 5. It costs width, not validity. For the final vectors the ratio was not measured.
- **UNKNOWN speaks about the vector, not the level.** We expected the odd level to rise above −1/2 at small R. It does not at R = 1/10: the vector (1 + t)y with a = 1/20 proves it is below −0.5006. A poorer vector, p = y,
  has E > −1/2 there and gets UNKNOWN; both are tests. For R → 0 first-order perturbation of the 2p level of He⁺ gives −1/2 − R²/15 (−0.50067 at R = 1/10), so Temple's bound stays possible but the gap σ − E closes [estimate].
- Other R need a new certificate: about 2 minutes on a busy machine with `h2plus_find.py`.
- Nothing here bounds H2 itself. [`h2-exact.md`](h2-exact.md) does, with e₀ and ρ from this checker.
