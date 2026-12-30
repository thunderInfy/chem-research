# Exact bounds for the two lowest levels of HeH2+

A certificate of rational numbers and a checker of 210 lines, without floating point and with no package but the standard library and our own modules, prove for h = −Δ/2 − 2/r_A − 1/r_B at R = 73/50 bohr
(one electron, fixed point nuclei, no nuclear repulsion; hartree and bohr) [proven]:

| level | interval | width |
|---|---|---|
| g, lowest | −2.7153832801 … −2.7153830995 | 1.8e-7 |
| g₂, second | −1.3886405521 … −1.3886405081 | 4.4e-8 |

A checker for HeH⁺ needs a number e₀ below the lowest level of two electrons without their repulsion, 2/R included, and a number ρ below the second min-max value (step 9). Allowed is every number up to

| | proven limit [proven] | for comparison only, not permitted values: floats in [`hehp-scoping.md`](hehp-scoping.md) [estimate] |
|---|---|---|
| e₀ ≤ 2g + 2/R | −4.0609035465 | −4.060903, rounded to the unsafe side: 2g + 2/R ≤ −4.06090318 |
| ρ ≤ g + g₂ + 2/R | −2.7341608184 | −2.734163 |

This takes 0.5 s of CPU time. The aim was 1e-4, or 1e-6 if cheap; more is of no use for HeH⁺.

    uv run python -m chemcert.twoel.heh2plus_check src/chemcert/twoel/certificates/heh2plus-R1.46.json

Z_A, Z_B and R are read from the certificate as positive rational numbers, and the proof covers all of them. Labels: [proven] argument given here; [checked] by a run described here; [estimate] floats.

## Proof, in the order of the code [proven]

**1. Separator** (`separator`). *For all Z_A, Z_B, R > 0, every level but the two lowest is ≥ s = −(Z_A + Z_B)²/8.* Put Z = Z_A + Z_B, c = Z_A/Z, and split h = k_A + k_B, k_A = −cΔ/2 − Z_A/r_A, k_B = −(1−c)Δ/2 − Z_B/r_B:
hydrogen problems with the levels −Z_A²/(2cn²) = −Z_A Z/(2n²) and −Z_B Z/(2n²). If f is orthogonal to both ground states, two conditions, then ⟨f, hf⟩ ≥ −(Z_A Z + Z_B Z)/8 · |f|² = s|f|². Min-max. ∎

**2. The operator on the trial functions** (`apply_h`). ξ = (r_A + r_B)/R = 1 + t, y = (r_A − r_B)/R, D = ξ² − y², so r_A r_B = R²D/4. For f = e^(−at) p(t, y), p a polynomial, a > 0,

    Δf = 4/(R²D) · [∂_t((ξ² − 1)∂_t f) + ∂_y((1 − y²)∂_y f)],     Z_A/r_A + Z_B/r_B = 2/(RD) · [(Z_A + Z_B)ξ − (Z_A − Z_B)y],

the second because Z_A r_B + Z_B r_A = (R/2)[(Z_A + Z_B)ξ − (Z_A − Z_B)y]. Hence hf = e^(−at) P/D with the polynomial P = −(2/R²)[…] − (2/R)[(Z_A + Z_B)ξ − (Z_A − Z_B)y]p; ∂_t acts on p as ∂_t − a.
*f is in the domain H² of h* (Kato), because it is a smooth function of r_A and r_B that decays exponentially with its derivatives: its first derivatives are bounded, its second ones at most C(1 + 1/r_A + 1/r_B) times a decaying exponential, which is square integrable. There is no delta term at a nucleus: a ball of radius ε leaves a surface term of order ε².

**3. N and H** (`integral`, `norm_and_energy`). The volume element is (R/2)³ D dt dy dφ; the constant multiplies every matrix below and cancels. Let I(q) = ∫∫ e^(−2at) q dt dy over t ≥ 0, −1 ≤ y ≤ 1, so I(t^i y^j) = 2 i!/((2a)^(i+1)(j+1)) for even j and 0 for odd j. For the two trial functions, with the same a,

    N_ij = ⟨f_i, f_j⟩ = I(D p_i p_j),     H_ij = ⟨f_i, h f_j⟩ = I(p_i P_j)     exactly.

**4. Splitting a polynomial** (`pieces`). Every Q(t, y) is c + dy + tB + (1 − y²)G: tB = Q(t, y) − Q(0, y), and c + dy is the remainder of Q(0, y) on division by 1 − y². The code multiplies out and stops if the identity fails.

**5. A matrix above that of the residuals** (`residual_bound`). The cross term 2cdy/D is odd in y, so I((c + dy)²/D) ≤ (c² + d²) I(1/D). Next, D = 2t + t² + 1 − y² ≥ 2t + (1 − y²), and by Cauchy-Schwarz

    (tB + (1 − y²)G)² ≤ (2t + (1 − y²)) · (tB²/2 + (1 − y²)G²) ≤ D · (tB²/2 + (1 − y²)G²).

With (u + v)² ≤ 2u² + 2v²: I(Q²/D) ≤ 2(c² + d²) I(1/D) + I(tB² + 2(1 − y²)G²). From D ≥ 2√(2t(1 − y²)), I(1/D) ≤ 2 · π^(3/2)/(8√a); `inverse_d` of the H2+ checker returns a rational number above π^(3/2)/(8√a), the bound for 0 ≤ y ≤ 1.
c, d, B, G are linear in Q. So for Q = u₁Q₁ + u₂Q₂ the right side is a quadratic form uᵀWu, and W ≥ (I(Q_iQ_j/D)) as matrices.

**6. The matrix B̄** (`matrices`). Let E_i = H_ii/N_ii and r_i = (h − E_i)f_i = e^(−at)Q_i/D, Q_i = P_i − E_i D p_i. Writing (h − s)f_i = r_i + (E_i − s)f_i and collecting,

    B_ij = ⟨(h − s)f_i, (h − s)f_j⟩ = (E_i + E_j − 2s)H_ij + (s² − E_iE_j)N_ij + ⟨r_i, r_j⟩.

The last term is replaced by W_ij, the others are exact: B̄ ≥ B. Any E_i would be valid; near the levels they make r_i small.

**7. Eigenvalues of 2×2 matrices** (`eigenvalues`). For P, Q positive definite (first entry and determinant > 0) the roots x of det(P − xQ) = 0 are m(1 ∓ √q), m = (P₁₁Q₂₂ + P₂₂Q₁₁ − 2P₁₂Q₁₂)/(2 det Q) > 0, q = 1 − det P/(m² det Q) in [0, 1). An integer square root encloses √q to 1e-30.

**8. The bounds** (`enclose`). Let C = sN − H = (⟨f_i, (s − h)f_j⟩). If N, C and B̄ are not all positive definite, the answer is UNKNOWN. Otherwise let ν₁ ≤ ν₂ be the eigenvalues of B̄ against C. *Then g ≥ s − ν₂ and g₂ ≥ s − ν₁* (Lehmann-Maehly; ν = −1/μ in the scoping note).
Proof. Put T = h − s. T < 0 on the span of f₁, f₂, a plane, so by min-max and step 1 there are exactly two eigenvalues of T below 0, τ₁ = g − s ≤ τ₂ = g₂ − s, with orthonormal eigenvectors φ₁, φ₂, and T ≥ 0 on their complement.
For f = u₁f₁ + u₂f₂ let x_k = ⟨φ_k, Tf⟩ = τ_k⟨φ_k, f⟩. Then

    uᵀCu = −⟨f, Tf⟩ ≤ Σ |τ_k| ⟨φ_k, f⟩² = Σ x_k²/|τ_k|,     uᵀB̄u ≥ uᵀBu = |Tf|² ≥ Σ x_k².

C > 0, so x = 0 only for u = 0, and u → x maps R² onto R². By min-max the ν are at least the eigenvalues of Σx_k² against Σx_k²/|τ_k|, which are |τ₂| ≤ |τ₁|: ν₁ ≥ s − g₂, ν₂ ≥ s − g. ∎
A level equal to s does no harm: only T ≥ 0 is used. The upper bounds are the Ritz values, s minus the eigenvalues of C against N. All roots are rounded to the safe side. C > 0 already implies N > 0 and B̄ > 0; the code tests all three.

**9. Two electrons** (`shifts`). H = h₁ + h₂ + Z_AZ_B/R + 1/r₁₂ ≥ H₀ = h₁ + h₂ + Z_AZ_B/R on the whole space. Let φ be the ground state of h. H₀ leaves φ⊗φ and the three parts of its complement invariant, φ⊗φ^⊥, φ^⊥⊗φ and φ^⊥⊗φ^⊥; on these h₁ + h₂ ≥ g + g₂, g + g₂ and 2g₂.
So H₀ ≥ 2g + Z_AZ_B/R, and the second min-max value of H, and of H in any symmetry class, is ≥ g + g₂ + Z_AZ_B/R. Lower ends of g and g₂ suffice. It need not be an eigenvalue: below its essential spectrum H may have one or, for tiny charges, none. If a trial function symmetric under exchange has an energy below ρ, H has exactly one eigenvalue below ρ, and that one is in the symmetric class. Spatial functions are counted, not spin copies. ∎

## The loss in step 5, and the scoping note

Float quadrature of ⟨r_i, r_j⟩ with 120 and 160 nodes, which agree to about 1e-6 (relative) [estimate]:

| functions per vector | W / true value for r₁, r₂ | e₀ with W | e₀ with the integral |
|---|---|---|---|
| 24 | 25, 40 | −4.064839 | −4.061052 |
| 54 | 37, 31 | −4.0609136 | −4.0609035 |
| 96 (certificate) | 46, 33 | −4.06090355 | −4.06090319 |

For the certificate the loss is 1.8e-7 in g, 4e-8 in g₂, 3.5e-7 in e₀ and 2.2e-7 in ρ. So python-flint is not needed. Section 1 of the scoping note had two false statements and one gap, and it can be simplified twice (corrected 2026-12-30; we had written that it contained no false statement):
- *False.* Its exact route for B: the y integral of 1/D is L/ξ, L = log(1 + 2/t), and the moment of e^(−2at)L/(1 + t) is not among the integrals it lists. The checker does not use this route.
- *False.* Its lemma on the third level did not ask for positive charges. Step 1 does.
- *Gap.* It applies step 5 to (h − s)f itself. That is valid and useless: with our vectors g ≥ −5.01, g₂ ≥ −1.96 and ρ ≤ −5.60 [estimate], far below E(HeH⁺). (h − s)f is not small; step 6 is what makes the rational route work.
- (c + dy)² ≤ 2c² + 2d² gives away a factor 2 that parity saves (step 5).
- Step 9 needs neither the symmetric class nor a unique, positive ground state. Step 8 needs no inverse of h − s, so no special case when s is a level.

## What is trusted

- The nine steps, with the textbook theorems named (Kato, min-max, spectral theorem) and the hydrogen levels. The program does not prove them.
- `heh2plus_check.py`; from `h2plus_check.py` the polynomial operations, `split`, `inverse_d`, parts of the reader and the rounding of printed numbers; `chemcert.source`; Python's `fractions`, `json` and integers. The search `heh2plus_find.py` is not trusted.
- The model: fixed point nuclei, no relativity, Coulomb's law.

## Tests, and which error each one finds [checked]

`tests/test_heh2plus_check.py`, 131 tests, 26 s. "Quadrature" works in spherical coordinates around the nearer nucleus, with hf from finite differences in r_A and r_B: three charge pairs, two small vectors each, even and odd powers of y together.

| probe | what must hold |
|---|---|
| quadrature | N and H agree to 1e-7 |
| above | B̄ minus the quadrature of B is positive definite |
| ratio | W / true value is what was recorded when the test was written, between 4.2 and 18 |
| h2plus | charges 1, 1 at R = 7/5: the intervals contain those of [`h2plus-exact.md`](h2plus-exact.md) |
| scaling, exchange | charges times k and R/k: levels times k², exactly; nuclei exchanged: exactly the same bounds |
| attained, model | diagonal matrices: the lower bounds are the levels to 1e-28 if none lies above s; in the example with one above, both are strictly lower (not in general) |
| separator, third | −9/8, −1/2; charges 2, 1 at R = 1/10: the third Ritz value is above s by less than 0.03 |
| shifts, certificate | step 9 with integers; the scoping note's floats |

| error put into a copy of the checker | noticed by |
|---|---|
| separator too high, −Z²/16; too low, −Z²/7 | ratio, separator, third; the same and h2plus |
| sign of the (Z_A − Z_B)y term | certificate, quadrature, ratio, scaling |
| factor 2 in the kinetic term | certificate, h2plus, quadrature, ratio, scaling, third |
| d² missing in step 5; c² missing | above, ratio |
| W left out (B̄ too small) | above, certificate, h2plus, ratio |
| I(1/D) over y ≥ 0 alone (B̄ too small) | **ratio alone** |
| B̄ and C exchanged | attained, certificate, h2plus, model, scaling |
| ν₁ and ν₂ (that is μ₁ and μ₂) exchanged | attained, certificate, h2plus, model |
| root rounded the wrong way | attained |
| e₀, ρ from the upper ends; ρ from 2g₂ | shifts; shifts and certificate |

Without d² the "bound" is 0.48 of the true value for a vector found by a search, without c² 0.26. UNKNOWN is tested for a second Ritz value equal to s or 1e-40 above it (1e-40 below, there are bounds), a singular or indefinite B̄, a poor vector and dependent vectors.
If C > 0, a singular B̄ cannot come from true matrices (dependent vectors give one, but not C > 0), so that test calls `enclose` directly. Files that state a bound, a separator or a hypothesis are refused like other malformed ones.

## Limits

- **What a wrong checker could still pass.** An error in step 5 smaller than the slack breaks no inequality in our examples; only the recorded ratio shows it, and that number came from this code. A wrong lemma in step 1 would show only if a third level fell below s in the one case tested. An error in the functions shared with the H2+ checker would be in both, so the comparison with H2+ cannot show it; quadrature covers N, H and W for small vectors only.
- UNKNOWN speaks about the vectors, not the levels. But for charges 2, 1 and large R the second level is above s = −9/8, and then no vector helps: with J_A² + J_B² = 1, smooth on the scale R, J_X = 0 near the other nucleus, h ≥ J_A(−Δ/2 − 2/r_A)J_A + J_B(−Δ/2 − 1/r_B)J_B − c/R, which is ≥ −1/2 − c/R under one condition, J_A f ⊥ the ground state of He⁺ [proven]. We did not look for the distance where this begins.
- One R has a certificate; another takes about a minute with `heh2plus_find.py`. For HeH⁺ step 9 gives the crude E ≥ e₀, about 1.08 below E, and no useful interval. A language model has read the proof and the program once, in a clean room, and found no error in the nine steps or in the bounds ([what it saw and did](claims.md#two-lowest-levels-of-heh2)). The corrections after it were reviewed only by us; no person outside the team has read the proof.
