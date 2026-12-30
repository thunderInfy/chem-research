# A proven energy interval for HeH+ at R = 73/50, and for He + H+ → HeH+

Two electrons, point nuclei of charges 2 and 1 fixed at R = 73/50 bohr, Coulomb forces only, 2/R included, hartree [proven]:

| | interval | width |
|---|---|---|
| E₀, lowest energy of HeH+ | −2.979001498 ≤ E₀ ≤ −2.978704196 | 0.2974 mHa |
| E(He), from [`two-electron-helium.md`](two-electron-helium.md) | −2.903759580 ≤ E(He) ≤ −2.903724105 | 0.0355 mHa |
| **He + H+ → HeH+** | **−0.075277393 ≤ E₀ − E(He) ≤ −0.074944616** | 0.3328 mHa |

**This is not the measured proton affinity.** It is one distance, without zero-point energy and without motion of the nuclei. The width is below the 1.59 mHa (1 kcal/mol) we had set as the limit.

    uv run python -m chemcert.twoel.hehp_check src/chemcert/twoel/certificates/hehp-R1.46.json src/chemcert/twoel/certificates/he-2.json

The run takes about 32 s of CPU time. Without the second file it gives E₀ alone. It prints the ends; the widths are their differences, rounded up. The certificate holds 416 James-Coolidge functions with rational coefficients and the certificate for HeH2+. The program computes every number in this table from them:

| quantity | value | quantity | value |
|---|---|---|---|
| E = ⟨u,Hu⟩/⟨u,u⟩ | −2.97870419657466 | J = ⟨u,u⟩/(4π²h⁶), h = R/2 | 0.168130668134613 |
| τ = ∫r12 \|(H−E)u\|²/⟨u,u⟩ | 5.4813073897e-5 | e₀; ρ (rounded down) | −4.0609035465; −2.7341608184 |

Far sharper energies exist, without a proven error: −2.978706600342 for HeH+ at this R and −0.074982223308 for the difference (Pachucki, [arXiv:1203.3927](https://arxiv.org/abs/1203.3927), Table II) [from the literature, not checked]. Both lie inside. The upper end of E₀ is 2.4 µHa above the literature value, so nearly all of the width comes from the lower bound.

The proof is that of [`h2-exact.md`](h2-exact.md) ("H2 note") with the changes below. Its integral functions in `h2_check.py` are imported unchanged. Labels: [proven] argument here or in a note named; [checked] by a run described here.

## 1. What stays the same

Notation, with y = (r_A − r_B)/R and A the nucleus of charge Z_A; the domain of H (H2 note, section 2: it uses only that u is a polynomial in the distances times a decaying exponential, whatever the charges); the angle and Neumann's series (section 3); the exchange of sum and integral (section 4); the radial integrals and the end bounds (sections 5 and 6), which need only B = 2a ≥ 2/3. `read` demands a ≥ 1/3 and positive rational Z_A, Z_B, R.

## 2. The trial function and Hu (`hamiltonian`)

U is a sum of c (x₁^m x₂^n y₁^j y₂^k + electrons exchanged) r12^p, with j + k even **or odd**: unequal nuclei have no inversion symmetry. From Z_A r_B + Z_B r_A = h[(Z_A + Z_B)x − (Z_A − Z_B)y] and r_A r_B = h²D,

    Z_A/r_A + Z_B/r_B = [(Z_A + Z_B)x − (Z_A − Z_B)y]/(hD).

The kinetic energy and the mixed term of r12 are geometry and contain no charge. So Hu = e^(−a(x₁+x₂))(P/D₁ + P′/D₂) as before, where P has this attraction and half of Z_AZ_B/R + 1/r12. For Z_A = Z_B = 1 it is the P of `h2_check.py`.

## 3. Odd monomials (`even`)

`h2_check.py` raises an error on a monomial x₁^. y₁^b x₂^. y₂^d with b + d odd. Here they occur, and they integrate to zero.

**Lemma** [proven]. For b + d odd and q ≥ −1, ∫ x₁^i y₁^b x₂^l y₂^d r12^q e^(−B(x₁+x₂)) over the volume element, also with a factor 1/D₁, is 0.
*Proof.* The integral converges absolutely: this is step 1 of section 4 of the H2 note, whose bound contains 1/D₁, 1/D₁² and 1/r12 in space and does not use parity. Reflect both electrons in the plane halfway between the nuclei. This keeps x₁, x₂, r12, D₁ and the volume, and changes the sign of y₁ and y₂, so of the integrand. ∎

We claim it for q ≥ −1 only, the powers that occur. For lower powers convergence can fail: y₁/r12³ is not absolutely integrable.
As every monomial is absolutely integrable, a finished integrand may be split and its odd part dropped. **This is done after all products are formed.** Two odd factors give an even product, so dropping odd terms in U or in Hu can change the energy. For what is left, the y₂ integral of the term (n, m) vanishes unless n + m + d is even; then n + m + b is even too, and `first` sees even powers of y₁ only.

## 4. The class of functions

The H2 note works among functions that are even under inversion. Here we use the whole space, because there e₀ and ρ hold ([`heh2plus-exact.md`](heh2plus-exact.md), step 9). With H₀ = H − 1/r12, and g ≤ g₂ the two lowest min-max values of one electron: H ≥ H₀ ≥ e₀, and the second min-max value of H is at least ρ. Spatial functions are counted, not spin copies.

*E₀ is an eigenvalue, and unique* [proven]. The essential spectrum of H₀ starts at g + Z_AZ_B/R (one electron far away), and that of H ≥ H₀ not lower. As g₂ ≤ 0, E < ρ ≤ g + g₂ + Z_AZ_B/R ≤ g + Z_AZ_B/R. So by min-max H has an isolated eigenvalue E₀ ≤ E, and exactly one eigenvalue below ρ. We do not say that the second min-max value is an eigenvalue.
Its eigenfunction is unique and can be taken positive (textbook, cited in the H2 note, section 7), so exchange of the electrons leaves it unchanged. With a singlet spin function it is the ground state for electrons as fermions.

## 5. The bounds (`interval`, `reaction`)

e₀ and ρ are computed in the same call by `heh2plus_check.py` from the enclosed certificate. The file cannot state them, and its charges and R must equal ours.

**Upper bound**: E₀ ≤ E. **Lower bound**: with a = E − e₀ (from here on, not the exponent), ν = ρ − e₀ and 0 < a < ν,

    E₀ ≥ e₀ + a²(ν − a)/(a(ν − a) + ντ),      that is  E − E₀ ≤ aντ/(a(ν − a) + ντ).

The proof is in section 2 of [`two-electron-scoping.md`](two-electron-scoping.md). Its hypotheses: u in the domain; H − e₀ ≥ 1/r12, from H₀ ≥ e₀; τ < ∞; E < ρ ≤ the second min-max value. It needs no symmetry class. The right side is the width before rounding; aντ/(a(ν − a)) is its form for small τ. Balls are inserted as in the H2 note. If e₀ < E < ρ is not certain for the whole ball, the answer is UNKNOWN.

**Reaction.** H+ alone has energy 0 in this model. For E₀ in [l, u] and E(He) in [l′, u′], the difference lies in [l − u′, u − l′]. The nuclear charge of the atom must equal Z_A.

## 6. Tests, and which error each one finds [checked]

`tests/test_hehp_check.py`, 72 tests. The full certificate was compared with sampling in Cartesian coordinates (`hehp_sample.py`: scrambled Sobol points, code separate from the checker except for the formula of U). ± is one standard error; all our runs are listed.

| points × sets | E − (value above), µHa | τ, 1e-5 |
|---|---|---|
| 2^15 × 4 | 26.7 ± 16.5 | 5.497 ± 0.030 |
| 2^15 × 4, the one in the test file | −19.9 ± 11.6 | 5.484 ± 0.041 |
| 2^16 × 10 | 33.4 ± 12.6 (2.6 standard errors) | 5.464 ± 0.028 |
| 2^14 × 40, other seeds | −19.6 ± 16 | 5.453 ± 0.027 |
| 2^15 × 40, other seeds | −0.6 ± 8.7 | 5.485 ± 0.013 |
| 2^17 × 20, other seeds | −0.2 ± 6.8 | 5.481 ± 0.011 |

The last three were made to see whether the 2.6 is a bias. They show none, but cannot exclude a small one.

| short name | what must hold | sharpness |
|---|---|---|
| H | Hu against Cartesian derivatives at 200 points | 1e-8 |
| S | J, E, τ of a small vector by sampling | 1.2%, 0.35%, 1.5% |
| 0 | 1/r12 off, product of two one-electron functions with a term in y: E = 2e + 2/R, e rational | 1e-8 |
| O | terms odd in y₁ and in y₂ with r12^q, q = −1, 1, 3, 5, and products with 1 + y: exact rational values, see below | 1e-8; 3e-8 for q = 5 |
| T | the same terms through `energy_and_tau`: J, E and the difference of two τ, for chosen U and P | 1e-8, 1e-8, 1e-6 |
| = | charges 1, 1: P equals that of `h2_check.py`, E and τ agree | exact; balls |
| X | nuclei exchanged and y → −y: same printed interval | exact |
| B | small vector: bound recomputed from the printed numbers; e₀, ρ from a separate call; τ > 0; literature inside | printed digits |
| R | reaction from the two intervals; literature inside | exact |
| A | other charges, another R or another atom are refused | |

| error put into a copy | noticed by | error put into a copy | noticed by |
|---|---|---|---|
| sign of the (Z_A − Z_B)y term | H, S, 0, X, B, R | ρ too high by 1e-4 | **B alone** |
| 1/R for Z_AZ_B/R | H, S, 0, B | one-electron part for another R | **A alone** |
| odd terms dropped in U and Hu | S, 0, T | one-electron part for other charges | **A alone** |
| odd terms kept to the end | S, 0, T, X, B, R (error raised) | atom of another charge | **A alone** |
| e₀ and ρ exchanged; e₀ used for ρ | X, B, R (UNKNOWN) | ends of the He interval exchanged | **R alone** |
| τ without its last term | S, =, B | τ in units of h | S, =, T |
| odd × odd terms 1% too large, odd powers of r12 | O, T, = | the same terms dropped | O, T, S, =, B |

*The exact values of O and T.* Let ψ, ζ be e^(−Bx) times polynomials in x, y of one electron. DΔψ is again of this form. Integrating by parts leaves no surface term: ψ and ∇ψ are bounded at the nuclei, so the flux through a small sphere around one vanishes with its area, and ψ decays at infinity. With Δ(1/r12) = −4πδ, Δr12 = 2/r12, Δr12³ = 12 r12 and Δr12⁵ = 30 r12³,

    ∬ Δψ(1) ζ(2)/r12 = −4π∫ψζ,    ∬ Δψ(1) Δζ(2) r12 = −8π∫ψζ,    ∬ Δψ(1) Δζ(2) r12³ = 24 ∬ ψ(1) ζ(2)/r12.

The last right side is exact if ψ = Δη. For η = e^(−Bx)D² × (a polynomial), ψ is of the form above; then it is −96π∫ηζ. With ζ = Δθ of the same kind, r12⁵ gives −2880π∫ηθ. The one-electron integrals are rational.
In T, U and P are chosen freely and are not a function and its Hu. J and E: U = r12 × Δη(2), P/D₁ = Δψ(1). τ: U = 1 and two P that differ in one sign, so that the squares cancel in the difference; what is left has 1/r12 with 1/D₁ and with P·P′. A single τ has no exact value of this kind: ∫Δψ = 0, but P² is not negative.

Also: E and τ of a 9-function H2 vector agree with the H2 tests to 1e-12; UNKNOWN for E ≥ ρ, for useless one-electron vectors and if `he_check.py` gives no interval; 32 malformed certificates refused.

## 7. What a wrong checker could still pass, and limits

- **Odd terms together with odd powers of r12** have exact tests, O and T, for r12^−1 to r12⁵ and chosen polynomials. Tests = and X compare the code with itself or its parent. Our tests have sampling only for: such terms with r12⁷ and higher (P² r12 of the certificate goes up to r12¹⁵); with 1/D₁ and any odd power above r12^−1; and the value of a single τ with such terms for charges 2, 1. Sampling is good to about 1% for the small vector, which has powers up to r12³. For the certificate the test allows 80 µHa in E and 3% in τ. An error of 3% in τ would move the lower end by 9 µHa. The reader's quadrature (below) has all these terms, but only in sum.
- An error in `h2_check.py` or `heh2plus_check.py` that their own tests miss is inherited. Test B takes e₀ and ρ from the latter, so it finds a wrong use of them, not wrong values.
- A wrong sentence in the proof need not show in any test. The proof was written by the authors of the code. A language model read it once, in a clean room, and found no false interval. Its own quadrature agrees with our τ to 2.7e-8 relative for the 416 functions, and to 2.8e-8 for two small vectors with odd terms times r12 and r12³. That accuracy is empirical; its program is not in the repo and we did not rerun it. Only we reviewed the corrections, and no person outside the team has read the proof ([details](claims.md#ground-state-of-heh-at-one-distance-and-he--h---heh)).
- Trusted: this proof, the notes it names, `hehp_check.py`, the four checkers it imports, `chemcert.source`, Python, python-flint and FLINT as in section 8 of the H2 note. Not trusted: the certificates, `hehp_find.py`, `hehp_sample.py`. A second run of the search gave slightly other coefficients and the same printed interval.
- A tiny common factor of all coefficients (denominator 10⁸⁰) leaves E and τ unchanged but can end in exit code 3, norm not certainly positive. This is safe.
- One R has a certificate, and we do not say where the energy is lowest. The whole-space argument needs E < ρ. For H2 at R = 7/5 it fails, since the level 1σg1σu of H₀, near −1.18, lies below E(H2) = −1.1745; there this program answers UNKNOWN and `h2_check.py`, with its smaller class, gives the bound.
