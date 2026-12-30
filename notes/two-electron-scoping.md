# Guaranteed energies of He and H2 from the Schrödinger equation: can we afford them?

**He: go.** The a priori bound is elementary (second level ≥ −2.5 Ha, energy −2.9037), every integral is a rational number, log 2 or π², and 34 functions give an
interval of about 0.4 mHa, 70 functions 0.05 mHa, in seconds [estimate].

**H2 at R = 1.4 bohr: go.** Two points decide it. In the symmetry class of the ground state the second level is at least −1.070 Ha, above the energy −1.1745, so
Temple's inequality applies. And a weighted form of that inequality avoids the integrals with 1/r12², for which we have no closed form. With 42 functions the
estimated width is 1.2 mHa, with 78 functions 0.24 mHa; the limit was 1.59 mHa (1 kcal/mol). The integrals take 6 CPU seconds for 42 functions and 7 for 78 [measured, [h2-integrals.md](h2-integrals.md)]; the limit was 20 hours.

*Corrected 2026-12-29.* The decision "go" was taken with an estimate of 0.5 CPU hours for 42 functions, at most a few; the measured cost is far lower, so the decision stands. After an independent reading we also
repaired the hypotheses and proof of the weighted bound (section 2), the lemma and the rounding of ρ (section 3), and smaller statements. No bound and no width changed.

No interval is proven here. All widths are float estimates. (Added 2026-12-30: for H2 at R = 7/5 one is proven in [h2-exact.md](h2-exact.md), 0.2404 mHa wide with 78 functions.) Labels: **[proven]** a complete argument is given here or is a textbook theorem; **[checked]** compared with an
independent calculation; **[estimate]** a float number from `experiments/twoel/` or a judgement; **[literature]** taken from the source named, not checked by us.
Energies in hartree (Ha), lengths in bohr. Nuclei are fixed points, no relativity.

| rule, fixed beforehand | He | H2, R = 1.4 |
|---|---|---|
| (i) a priori bound proven or completely sketched | yes: −2.5 | yes: −1.070, given lower bounds for two H2+ levels, 1σg and 1σu |
| (ii) every integral closed or enclosable | yes, closed | yes, with the weighted bound; the plain one would need 1/r12² |
| (iii) width below 1.59 mHa | 0.36 mHa (34 functions) | 1.18 mHa (42), 0.24 mHa (78) |
| (iv) below 20 CPU hours | seconds to minutes | 6 to 7 s measured (before 2026-12-29: 0.5 hours estimated, 5 with a safety factor) |

What would follow: for He the ionisation energy, because E(He⁺) = −2 exactly; for H2 the difference E(H2, R) − 2 E(H) at this R, because E(H) = −1/2 exactly. Each interval has the width of
the interval for E. The difference at one R gives a lower bound on the well depth of the model, 2 E(H) − min E(H2, R). It gives no upper bound: that needs all R.
It is not a reaction enthalpy and not a dissociation energy one can measure: R is fixed and there is no zero-point motion.

## 1. The operator and the symmetry class

H is self-adjoint on the Sobolev space H² (Kato). Its lowest eigenfunction, without regard to statistics, is unique and positive [proven, textbook], so it is unchanged by
swapping the electrons (a singlet) and by every symmetry of the nuclei. We may therefore work in the class S of functions that are symmetric under 1 ↔ 2 and, for H2, even under
inversion of both electrons. λ₁ < λ₂ ≤ … are the min-max values of H in S; the bottom of the essential spectrum counts as a value.

## 2. Lower bounds

u is a trial function in S and in the domain of H, |u| = 1, E = ⟨u, Hu⟩, r = (H − E)u.

**Temple** [proven, textbook]. If E < ρ ≤ λ₂, then λ₁ ≥ E − |r|²/(ρ − E). Reason: H has no spectrum in S between λ₁ and ρ, so (H − λ₁)(H − ρ) ≥ 0 as a quadratic form (integrate over the spectral measure of u). Essential spectrum does no
harm as long as it lies above ρ, which ρ ≤ λ₂ includes. The number ρ must be *known*.

**Lehmann-Maehly** [proven, textbook]. Same hypotheses for a whole space of trial functions with matrices S, H, H² of 1, H, H². If ρ lies above exactly one Ritz value and
ρ ≤ λ₂, then λ₁ ≥ ρ + κ, κ the negative eigenvalue of (H² − 2ρH + ρ²S)x = κ(H − ρS)x. (Added 2026-12-30: this needs linearly independent trial functions and H − ρ injective on their span. An eigenvector of H at ρ in the span
makes both sides zero for every κ; such directions have to be removed first.) This is Temple's bound for the best u in the space. Goerisch's form replaces H² by
quantities that are easier to compute; it needs the same ρ.

**Pollak-Martinazzo** [literature]. Uses the Ritz values and their variances. It borders the diagonal matrix of Ritz values with one more row, built so that the unknown λ₁ is an
eigenvalue. The bound needs a lower bound on the lowest remaining pole x₁(λ₁) of its secular equation. In practice λ₂ is inserted, which is right if x₁(λ₁) ≥ λ₂. That
holds when the basis is "sufficiently good"; the authors write that "more work is needed to provide an objective criterion for the validity of the condition" (ACS Phys. Chem. Au
2021, doi 10.1021/acsphyschemau.1c00018). For He the condition can fail: Ronto et al., arXiv:2301.02827, Sec. III.B.1, report values *above* the true energy, and use parameters set
slightly below known reference energies. As published it is therefore conditional, not guaranteed.

**A weighted bound** [proven here]. Suppose E < ρ ≤ λ₂ in S as for Temple, and H − e₀ ≥ 1/r12 as quadratic forms with a known e₀. (Dropping 1/r12 from H gives such an e₀, section 3.) Suppose also that
τ = ∫ r12 |r|² is finite; it is for our trial functions, which decay exponentially. Put a = E − e₀ and ν = ρ − e₀, so a < ν. Then

    λ₁ ≥ e₀ + a²(ν − a) / (a(ν − a) + ντ),      and the width E − bound is at most ντ/(ν − a).

Proof. Work in S and let A = H − e₀, a₁ = λ₁ − e₀.
*A has a bounded inverse.* 1/r12 is positive but has no positive lower bound, so this needs an argument. λ₁ ≤ E < ρ ≤ λ₂, so λ₁ is an isolated eigenvalue. Let ψ be its eigenvector, |ψ| = 1. Then
a₁ = ⟨ψ, Aψ⟩ ≥ ⟨ψ, ψ/r12⟩ > 0. As a₁ is the bottom of the spectrum of A, A ≥ a₁ > 0.
*⟨r, A⁻¹r⟩ ≤ τ.* For every v in the form domain, 2 Re⟨r, v⟩ − ⟨v, Av⟩ ≤ 2 Re⟨r12^½ r, r12^−½ v⟩ − |r12^−½ v|² ≤ |r12^½ r|² = τ. With v = A⁻¹r the left side is ⟨r, A⁻¹r⟩.
*The bound.* From Au = au + r and ⟨u, r⟩ = 0 one gets ⟨u, A⁻¹u⟩ = 1/a + ⟨r, A⁻¹r⟩/a² ≤ 1/a + τ/a². The spectrum of A is a₁ and a part in [ν, ∞), because ρ ≤ λ₂. There (x − a₁)(x − ν)/x ≥ 0; integrated
over the spectral measure of u this is a − a₁ − ν + a₁ν⟨u, A⁻¹u⟩ ≥ 0. Solve for a₁. ∎
Without ρ ≤ λ₂ the bound can fail.
It is of Goerisch's type. In a search of 30 December 2026 we found no use of it for H2, or for any two electrons ([prior art](prior-art-certified-energies.md), table B). The factor r12 removes one power of 1/r12 from every integral of |r|². We tested it on random matrices [checked].

**Which published lower bounds are guaranteed?** Temple and Lehmann bounds are, as mathematics, if ρ is a proven bound and the arithmetic is controlled. The very tight He bounds of
Nakashima and Nakatsuji (PRL 101, 240406, 2008) take ρ from Weinstein's inequality for the first excited state. That inequality shows that *some* eigenvalue is near, not that it is the
second one. The gap closes at once with ρ = −2.5, at the price of a wider interval; rounding is not controlled there either. Bazley's He bound (Phys. Rev. 120, 144, 1960;
abstract only) uses intermediate problems, which do give a proven ρ: E(2¹S) ≥ −2.1655 [literature; read in the abstract]. This bounds the second level
among singlet states with total angular momentum L = 0, so it may be used as ρ in that class only.

## 3. The a priori bound

Since 1/r12 ≥ 0, H ≥ H₀ with H₀ the sum of two one-electron operators (plus 1/R). By min-max every λ_k of H in S is at least that of H₀ in S.

**He** [proven]. The one-electron levels are −2/n²: −2, −1/2, … So H₀ has −4 (1s², once in S), then −2.5 (1s2s, 1s2p), and its essential spectrum starts at −2. Hence λ₂ ≥ −2.5.
Any trial energy below −2.5 will do, and three functions already give −2.89. Restriction to total angular momentum zero is not needed for this ρ. It is needed for ρ = −2.1655
(section 5): then S must be the singlet functions with L = 0. Our Hylleraas functions, symmetric and functions of r1, r2, r12 alone, lie in that class.

**H2** [proven, given lower bounds on 1σg and 1σu]. H₀ is made of two H2⁺ problems h. In the full space the worry in our plan is right: 1σg1σu lies near −1.182, below the energy
[estimate]. But that product is odd under inversion of both electrons, so it is not in S. What is left is g·g or u·u:

    λ₂ ≥ ρ = 1/R + min( ε(1σg) + ε₂,  2 ε(1σu) ),      ε₂ = second level of h among even functions.

*Lemma.* For every R > 0, λ₂(h_even) ≥ −1/2 and λ₂(h_odd) ≥ −1/2, where h_even and h_odd are h on the even and on the odd functions, and λ₂ is the second min-max value.
*Proof.* Split h = (−Δ/4 − 1/|x−A|) + (−Δ/4 − 1/|x−B|). Each part is a hydrogen problem with levels −1/n²: −1 with ground state φ_A or φ_B, then −1/4. An even function orthogonal to φ_A + φ_B
is orthogonal to φ_A − φ_B as well (that one is odd), so to both. On such functions h ≥ −1/4 − 1/4. This is one condition, so by min-max λ₂(h_even) ≥ −1/2. Odd functions: the same
with the signs exchanged. ∎ (In other units this is Lemma 6 of Liu, arXiv:2608.25760.)

With separator −1/2, Temple's inequality gives lower bounds for 1σg and 1σu themselves. At R = 1.4 (`h2plus.py`) [estimate; corrected 2026-12-30: now proven, with sharper numbers, in [h2plus-exact.md](h2plus-exact.md)]:

| level | Ritz value | Temple bound, rounded down | needed for ρ > E, with E = −1.1744757 |
|---|---|---|---|
| 1σg | −1.2842692 | −1.2842693 | > −1.38876 |
| 1σu | −0.6120800 | −0.6120803 | > −0.94438 |

The last column depends on the trial energy E: ε(1σg) > E − 5/7 + 1/2 and ε(1σu) > (E − 5/7)/2. For the 9 functions of section 5, E = −1.17345, it is −1.38773 and −0.94386.

With 1/R = 5/7 kept exact, 2ε(1σg) + 5/7 ≥ −1.85425289 and ε(1σg) − 1/2 + 5/7 ≥ −1.06998359. Rounded down: e₀ = −1.854254 and **ρ = −1.069984**. (Corrected 2026-12-29: we had written
ρ = −1.284270 − 0.5 + 0.714286. The value of ρ is right, but 0.714286 > 5/7 rounds the wrong way; with −1.284270 and 5/7 the sum is −1.0699843, below ρ.) The other candidate, 1σu², is at −0.510. Two trial functions already give
1σg ≥ −1.28529, enough for the purpose. The integrals are closed: rational numbers, logarithms, Euler's constant and E₁ (Liu, App. H). No validated ODE solver is needed. At R = 2 the same
script reproduces the published 1σg = −1.1026342145 to 4e-11 [checked].
The true second level, about −0.692 [literature: the supplement h2sigma_supp.pdf at fuw.edu.pl, Table S1], is well above ρ. Using it would divide the plain Temple widths by about 4.6 and the
weighted ones by about 3.1 (3.11 for 42 functions) [estimate], but it is not needed. We need no intermediate problems and no homotopy.

## 4. Integrals

**He, Hylleraas functions** exp(−a(r1+r2)) (r1+r2)^i (r1−r2)^2j r12^k [proven]. They are in H²: the second derivatives are at worst like 1/r at the points where particles meet. So the variance is finite.
With s, t, u coordinates and the volume element u(s² − t²), every entry of the matrices of 1, H and H² is a finite sum of factorials times ∫∫ t^b u^c or ∫∫ t^b u^c/(1 − t²), which are rational numbers, log 2 and π².

**Gaussians with r12 in the exponent.** On one centre the integrals of H² are closed; on several centres one kind is a one-dimensional integral without known closed form (Ireland, arXiv:2107.03469, Eq. 204) [literature];
its integrand is smooth, so it could be enclosed. The obstacle is the variance. Gaussians have no cusp, and for He 510 of them still leave 0.0133 Ha² (arXiv:2301.02827, Table IV)
[literature]. Then Temple with ρ − E ≈ 0.1 gives more than 100 mHa. Not usable here.

**H2, James-Coolidge functions** exp(−a(ξ1+ξ2)) ξ1^m ξ2^n η1^j η2^k r12^p, j + k even, each added to the same function with the electrons exchanged (j + k even gives
only the symmetry under inversion; S also needs the one under 1 ↔ 2). They are in H² for the same reason. With D = ξ² − η² the volume element is proportional to D1 D2, and D1 (H f) and D2 (H f) each clear the
denominator of one electron. The integrals that occur are polynomial × exp(−2a(ξ1+ξ2)) × r12^q, times 1, D2/D1 or D1/D2:

- *Plain Temple:* q = −2 occurs. The angular average leads to elliptic-type integrals. We found no closed form, so for this route point (ii) is open.
- *Weighted bound:* q ≥ −1. For even q the angular average is a polynomial, and the rest is closed (logarithms and E₁). For odd q, write r12^q = r12^(2k)/r12 and expand 1/r12 in Neumann's series. The
  series *stops*, because one electron enters without a denominator: its η-integral is the moment ∫(1 − η²)^m P_l^(m)(η) η^d dη, with the ordinary m-th derivative P_l^(m), zero for l > m + d (corrected 2026-12-30; we had written
  "a polynomial against P_l^m", which does not vanish for large l in general if m > 0). The integral over ξ2 is then elementary up to E₁, and one integral over ξ1 is left, of polynomials × logarithms ×
  exponentials × E₁. FLINT's `acb.integral` encloses such integrals.

We tried the last step (`h2_integral.py`, m = 0): for four integrals of low degree the radii are below 1e-26 on numbers of order 0.1,
and independent sampling agrees to about 0.1%; for one of total degree 48 it agrees to 3%, where the sampling itself is poor [checked]. That script has no
bound for the two cut-off ends, ξ1 → 1 and ξ1 → ∞, and no m > 0.

*Corrected 2026-12-29:* both are done in [h2-integrals.md](h2-integrals.md). All m are coded, both ends have proven bounds, and everything but the last integration is exact algebra, so J = N/(4π²h⁶) (corrected 2026-12-30: J is tabulated there, not the norm N), ⟨u, Hu⟩ and the three parts
of τ are one 1D integral each. Neumann's series is proved there, in section 2 (corrected 2026-12-30; we had written that it is taken from the literature).

## 5. Float estimates

**He** (`he.py`; widths upper − lower in mHa; literature value −2.9037243770) [estimate]

| functions | upper bound | variance | Temple, ρ = −2.5 | Lehmann, ρ = −2.5 | Lehmann, ρ = −2.1655 | cond(S) |
|---|---|---|---|---|---|---|
| 3 | −2.891232357 | 1.3e-1 | 337 | 201 | 104 | 9e1 |
| 7 | −2.903425858 | 1.2e-2 | 30 | 17 | 9.3 | 6e3 |
| 13 | −2.903640471 | 3.4e-3 | 8.3 | 4.4 | 2.3 | 3e5 |
| 22 | −2.903713945 | 8.0e-4 | 2.0 | 1.0 | 0.56 | 2e7 |
| 34 | −2.903720968 | 3.2e-4 | 0.79 | **0.36** | 0.19 | 8e8 |
| 50 | −2.903723702 | 1.0e-4 | 0.25 | 0.12 | 0.066 | 4e10 |
| 70 | −2.903724105 | 4.9e-5 | 0.12 | **0.053** | 0.028 | 2e12 |

In every row both bounds enclose the literature value [checked]. The column with ρ = −2.1655 holds in the class of singlet functions with L = 0 (sections 2 and 3).

**H2, R = 1.4** (`h2.py`; ρ = −1.069984; widths in mHa; literature value −1.1744757) [estimate]. Integrals by sampling 8 × 65,536 points that the fit did not see; ± is one standard error.
Each size is fitted twice: to make |r|² small (Temple fit) and to make ∫ r12 |r|² small (weighted fit). The two fits are different functions with different energies.

| functions | E, Temple fit | variance | Temple | E, weighted fit | ∫ r12 r² | weighted |
|---|---|---|---|---|---|---|
| 9 | −1.17365 ± 3e-5 | 6.29e-3 | 61 | −1.17345 ± 4e-5 | 7.80e-3 | 54 |
| 20 | −1.17429 ± 3e-5 | 1.49e-3 | 14 | −1.17430 ± 2e-5 | 2.34e-3 | 17 |
| 42 | −1.174466 ± 7e-6 | 1.17e-4 | 1.12 | −1.174464 ± 5e-6 | 1.57e-4 | **1.18** |
| 78 | −1.174475 ± 4e-6 | 2.6e-5 | 0.25 | −1.174476 ± 3e-6 | 3.2e-5 | **0.24** |

The standard errors of the two integrals are below 0.3% in the last two rows. The energy at 78 functions is known less well than its distance from the exact value, but that hardly changes the width.

## 6. Cost of a proof

- **He.** The float script takes 3 s for 70 functions, with 400 bits. An interval version for a fixed rational vector (Temple) evaluates one quadratic form; Lehmann needs an interval LDLᵀ test.
  cond(S) = 2e12 costs about 40 bits, so 200 bits are ample. Seconds to minutes; trusted checker about 250 lines [estimate].
- **H2.** The trial vector is a list of fixed rational numbers, so conditioning affects how it is found, not the proof. **Five one-dimensional integrals** per vector, whatever its length:
  4.3, 5.1, 6.0 and 7.3 CPU seconds for 9, 20, 42 and 78 functions [measured, h2-integrals.md].
  *Corrected 2026-12-29:* the decision was based on 6 × 31 = 186 integrals for 42 functions and 0.5 CPU hours, 5 with a safety factor of 10, extrapolated from single terms with m = 0. Trusted checker about 600 to 800 lines, including the H2⁺ bounds [estimate].

## 7. Prior art

- **Liu, arXiv:2608.25760v2 (2026)**, closest to the plan. Interval enclosures for one electron: H2⁺ at R = 2 with width below 1.5e-50 Ha, from Temple with the lemma above and closed-form integrals (Sec. 10), and linear
  H3²⁺. The paper states that none of the earlier evaluations he cites "uses verified arithmetic", and that "a lower bound is only as rigorous as its separator" (Sec. 1). No two-electron system.
  The same lemma is used in arXiv:2611.20206.
- **He lower bounds without rounding control**: Kinoshita, Phys. Rev. 115, 366 (1959), −2.9037467 (abstract only); Bazley 1960 (abstract only); Nakashima and Nakatsuji 2008 (read); a Temple bound −2.90372437703413 quoted as the best by
  Porras, Feldmann and King, Int. J. Quantum Chem. 71, 455 (1999), Eq. 1.
- **Pollak and Martinazzo**, JCTC 17, 1535 (2021) (introduction and Sec. 2 only) and ACS Phys. Chem. Au (2021) (read); Ronto et al., arXiv:2301.02827 (read).
- **Hofacker, arXiv:2610.34480**: proven bounds for all atoms, E(N,Z) ≥ −0.8710 N^(1/3) Z²; far from tight for He.
- **H2 lower bounds**: we found little. Jennings (1967) reports about −1.224 (seen in a search result only).
- Upper bound and reference for H2: Sims and Hagstrom, JCP 124, 094101 (2006), −1.174475714220(1) (abstract).

We found no enclosure for He or H2 that also controls rounding and integrals, by interval arithmetic or in a proof assistant. That is the result of a few searches, not proof that none exists.

## 8. Open points

Points 1 and 2 were settled by [h2-integrals.md](h2-integrals.md) (corrected 2026-12-29); the old text is kept in short.

1. *Settled.* Was: the H2 widths rest on sampling, and the integral cost for 78 functions is not measured. Now: for fixed rational vectors E and τ are enclosed by the integral route, and 78 functions take 7.3 CPU
   seconds. The widths are 1.177 mHa for 42 functions (margin 26%) and 0.2404 mHa for 78 (a factor of 6). Corrected 2026-12-30: they no longer depend on an open point 3; for 78 functions the width is proven in [h2-exact.md](h2-exact.md), for 42 it is still a float evaluation.
2. *Settled.* Was: the integrals with m > 0 are the main risk, and τ should be computed once by the integral route and compared with the sampled 1.57e-4. Now: all m are coded; τ = 1.5706e-4 for 42 functions, and
   sampling of the same vectors agrees within 1.9 standard errors.
3. *Settled* (corrected 2026-12-30). Was: the H2⁺ bounds are float quadrature here. Now: both levels, e₀ and ρ are proven in rational arithmetic in [h2plus-exact.md](h2plus-exact.md).
4. He first: it is small and tests the whole chain (exact trial vector, separator, interval checker).
