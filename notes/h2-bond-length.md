# A proven interval for the bond length of H2

E₀(R) is the ground-state energy of H2 with nuclei fixed at the distance R > 0, 1/R included, in hartree and bohr, without relativity.

**Theorem.** E₀ has a lowest value on (0, ∞), and every R at which it is taken satisfies

    1.3867 ≤ R ≤ 1.4150 bohr      (width 0.0283 bohr, or 0.015 Å).

    uv run python -m chemcert.twoel.h2_depth_check src/chemcert/twoel/certificates/h2-depth.json

The proof is in section 1. It uses P1, P3 and P7 of [`h2-well-depth.md`](h2-well-depth.md), the bounds E₀(R_i) ≥ L_i at 19 inner distances that this command computes from certificates, the bounds of P3 and P7 at the two ends, R = 23/50 and R = 33, and one upper bound, U = −1.174473699. U is an upper bound, rounded up, for the energy of a trial function at R = 7/5, so it is not less than E₀(7/5).
No certificate was added: these are the ones that give 0.174473699 ≤ D_e ≤ 0.174564753. The command prints both intervals.

**Not shown.**

- *That there is only one such R.* The theorem holds for each of them. The bounds used here cannot decide it: section 2.
- *Anything about a measured bond length.* The nuclei do not move here. Distances from spectra or diffraction are averages over the vibration, or are corrected for it with a model. Relativity and radiation are left out.
- *Local minima elsewhere.* A local minimum with an energy ≤ U lies in the interval too (section 1, remark). One with a higher energy is not excluded.

**Labels.** [proven]: on paper, below. [checked]: computed in exact fractions from certificates. [estimate]: floating point, no error bound. [literature]: a source says it.
**Who has read this.** Besides us, a language model of another family (gpt-6.3-astra, high effort), once, on 30 December 2026, in a clean room. It was asked to refute the interval. It had this note, an earlier version of `h2-well-depth.md` and the program `h2_depth_check.py`.
*What it did.* It wrote its own derivation of B2 before it opened the note; our proof was in its folder, so we do not call this an independent derivation. It computed the interval from the printed bounds with its own program, and tried the function `bond` on 12,000 random curves with known minima: no failure.
*What it found.* The interval stands. These sentences were false or said too much, and are corrected: "nothing shorter" (section 2) was false for the ends with six decimals; the limits of what is excluded (section 3) were rounded numbers; B1 called the strict inequalities necessary; the comparison with chords did not say that it needs the full radii, and mixed two roundings; section 4 did not say which error is made smaller, nor when its formula holds; U was called the energy of the trial function.
*What it did not check:* the certificates, the bounds L_i and U, the whole checker, our tests, and section 5. The corrections made after it were read only by us. No person outside the team has read this note. The other readings described in `h2-well-depth.md` do not cover it.

## 1. Proof

Let f(R) = R²E₀(R). By P1, f is finite and concave on (0, ∞).
Let 0 < R₁ < … < R_n, with proven L_i ≤ E₀(R_i). Let L₁ = E + 1/R₁, where E ≤ E(He) is the proven bound for helium (P3), and let L_n be the bound of P7 at R_n. Then E₀(R) ≥ E + 1/R ≥ L₁ for all R ≤ R₁,
and E₀(R) ≥ L_n for all R ≥ R_n, because the bound of P7 increases with R. Let inf E₀ ≤ U.

**B1. A lowest value exists [proven, if L₁ > U and L_n > U].** A finite concave function on an open interval is continuous, so f is, and so is E₀ = f/R². On (0, R₁] and on [R_n, ∞) the energy is at least min(L₁, L_n) > U ≥ inf E₀.
So the infimum over R > 0 is the infimum over the compact interval [R₁, R_n], where the continuous E₀ attains it, and no R outside (R₁, R_n) attains it. ∎
The strict inequalities are sufficient. From the two numbers L₁ and L_n alone one could not do without them: with L_n = U the energy could approach U for R → ∞ and never reach it. But the bounds of P3 and P7 are strictly monotonic, and with them equality is enough too [proven]:
on (0, R₁/2] and on [2R_n, ∞) they stay above a number > U, so E₀ attains its infimum in [R₁/2, 2R_n]; and they are > U at each R < R₁ and each R > R_n, so every lowest R lies in [R₁, R_n]. The program asks for the strict inequalities and is cautious there: with equality it gives no interval.
Here L₁ = −0.7298… and L_n = −1.1719…, both above U. P7 gives L_n < −1, so L_n > U implies U < 0, which B2 needs.

**B2. What one bound excludes [proven].** Let U < 0, let E₀ be lowest at R\*, and let L ≤ E₀(R₁) at some distance R₁ > 0 (any one, not only the first), with L ≤ 0. Then

    (R* − R₁)² ≥ R₁² (1 − L/U).

*Proof.* Put m = E₀(R\*), so m ≤ U < 0. For every R, f(R) ≥ mR², with equality at R\*.
As f is concave, there is a slope s with f(R) ≤ mR\*² + s(R − R\*) for every R. Together, m(R² − R\*²) ≤ s(R − R\*). Divide by R − R\*: m(R + R\*) ≤ s for R > R\*, and m(R + R\*) ≥ s for R < R\*. Let R → R\* from both sides: s = 2mR\*. So for every R

    f(R) ≤ mR*² + 2mR*(R − R*) = m(R² − (R − R*)²).

At R₁ the left side is at least R₁²L. Divide by m < 0: (R₁ − R\*)² ≥ R₁²(1 − L/m). Since L ≤ 0 and |m| ≥ |U|, L/m = |L|/|m| ≤ |L|/|U| = L/U. ∎

In words: the parabola mR² touches f from below at R\*, and a concave f lies below its tangent there, which is also the tangent of the parabola. If the energy at R₁ is known to be too high for that line, R\* is not near R₁.

*Two traps.* The unknown m is replaced by U in the last step only, and that needs L ≤ 0. If L > 0, use 0 in its place: a weaker bound, and still true. If L ≤ U, nothing is excluded.

**B3. The interval [proven].** By B1 and B2 every lowest R\* lies in [R₁, R_n] and in none of the open intervals D_i = (R_i − r_i, R_i + r_i), for any r_i ≥ 0 with r_i² ≤ R_i²(1 − min(L_i, 0)/U); there is no D_i if the right side is not positive.
Start with a = R₁. While some D_i contains a, move a to its right end. Every point passed lies in a D_i. Each move goes to a larger one of finitely many right ends, so this stops, and no R\* is below a. Do the same from R_n downwards for b. So every R\* lies in [a, b]. ∎

- *If the set that is left is not one interval*, [a, b] is its hull: the least and the greatest point left. We take the hull and do not refuse, because the statement "every R\* lies in [a, b]" stays true and only becomes weaker. The program does not say how many pieces there are.
- *If nothing is left*, this contradicts B1, so one of the bounds is false. The program then stops with an error. The D_e interval could still look normal, so this is an additional check on the certificates.
- *If L₁ ≤ U or L_n ≤ U*, the program does not use B1. The program prints that there is no interval for R; D_e is not affected.

**Remark (local minima) [proven].** The proof of B2 uses f(R) ≥ mR² only near R\*, and m ≤ U. So the interval contains each local minimum of E₀ with a value ≤ U.

## 2. The first idea, and why this one is sharper

We started from the chords of P2: between R_i and R_(i+1), E₀ ≥ A/R² + B/R, and where this is > U there is no lowest R. That is right too. As U < 0, A + BR − UR² is convex, so in each piece the part that is left is one interval or empty. The same bounds give

| | interval, bohr, rounded outwards | its width | width before this rounding |
|---|---|---|---|
| chords only [estimate: floating point] | 1.3798 to 1.4215 | 0.0417 | 0.0416 |
| B2 [checked] | 1.3867 to 1.4150 | 0.0283 | 0.0281 |

Chords use concavity between two known points. B2 uses it also at the unknown point R\*, where f must have the slope of the parabola.
For L_i ≤ 0, B2 with its full radii R_i(1 − L_i/U)^½ never does worse than a chord [proven]: if B2 leaves R\*, then R_i²L_i ≤ U(R_i² − (R_i − R\*)²) at both ends of the piece. The right side is affine in R_i. Averaged with the weights of the chord, the left side is the chord at R\* and the right side is UR\*². So the chord leaves R\* too.
This is not proven for radii cut to six decimals, as in the program, and it can fail there: a radius below 10⁻⁶ is cut to 0, and then nothing is excluded where a chord may still exclude a short piece.

**Nothing shorter than [α, β] follows from the same facts, and not that R\* is unique [proven].** The ends are those of B2 with the exact roots, before any rounding. With L at t = 1.375 for α and L at t = 1.425 for β,

    α = t + t(1 − L/U)^½,   1.3867897 < α < 1.3867899,      β = t − t(1 − L/U)^½,   1.4149242 < β < 1.4149244.

(The bounds as printed, with 9 decimals, give α = 1.38678975… and β = 1.41492438…. The digits that are not printed move α up and β down, by less than 2·10⁻⁷.)
*Statement.* There is a function E on (0, ∞) with these properties: R²E(R) is concave; E(R_i) ≥ L_i at all 21 listed distances; E satisfies the bound of P3 and that of P7 at every R > 0; E(7/5) = U; and E is lowest at every R in [α, β], and only there.
So each interval that is proven from these facts alone contains [α, β].

*Proof.* Write S = [α, β] and, for s in S, T_s(R) = U(R² − (R − s)²) = Us(2R − s), the tangent of UR² at s. Let F(R) be the least of T_s(R) over s in S, and E = F/R².
As U < 0, F(R) = UR² + |U|·dist(R, S)². So E = U on S and E > U elsewhere; 7/5 lies in S. F is concave, because it is an infimum of affine functions and finite.
*The listed distances.* No R_i except 7/5 lies in S, and neither α nor β lies in an open interval of B2 with full radius, for any i [checked]. At 7/5 there is no such interval, as L < U. Each of the others has its middle R_i outside S, so if it met S it would contain α or β. So no s in S is excluded: (R_i − s)² ≥ R_i²(1 − L_i/U). All L_i are negative; multiply by U < 0 and rearrange: T_s(R_i) ≥ R_i²L_i. This holds for every s in S, so F(R_i) ≥ R_i²L_i.
*The half lines.* Put u = |U|, so 1.174 < u < 1.175, and 1.386 < s < 1.415. With E(He) ≥ −h, h = 2.9037…, T_s(R) − R²(−h + 1/R) = hR² − (1 + 2us)R + us². This has no real zero, since (1 + 2us)² < 18.8 and 4hus² > 26. So it is positive at every R.
With P7, T_s(R) − R²(−1 − 5/R − 9π²/(4R²)) = R² + (5 − 2us)R + us² + 9π²/4, and 2us < 3.4, so every term is positive. Both hold for every s in S, so for F. ∎

*What follows for the printed interval.* 1.3867 < α < 1.3868 and 1.4149 < β < 1.4150. So among the intervals whose ends have four decimals, no shorter one than [1.3867, 1.4150] follows from these facts.
*The ends with six decimals are not sharp.* The program cuts the radii and gets 1.386789 and 1.414925, just outside [α, β]. By B2 no curve with these bounds is lowest there. With s = 1.386789, T_s breaks the bound at 1.375 by 1.102·10⁻⁸ hartree; with s = 1.414925, it breaks the one at 1.425 by 7.136·10⁻⁹ [checked, from the printed bounds]. An earlier version of this note did not say which ends it meant.

The true E₀ surely does not look like E, but to exclude E one needs more than these bounds and concavity, for example a bound on a derivative.
A test checks E in exact fractions, from the bounds with 9 decimals (`test_the_bounds_allow_no_shorter_interval`). α and β are irrational, so it uses rational points inside [α, β], less than 10⁻³⁹ from the ends; the ends themselves rest on the proof. Another test checks the two failures at the ends with six decimals.

## 3. The number [checked]

The two distances that set the ends, and their neighbours. L_i is rounded down to 9 decimals; the last column is rounded.

| R_i | E₀(R_i) ≥ | excluded |
|---|---|---|
| 1.35 | −1.174004669 | 1.3230 to 1.3770 |
| 1.375 | −1.174387352 | 1.3632 to **1.38679** |
| 1.4 | −1.174517191 | nothing: the bound is below U |
| 1.425 | −1.174414983 | **1.41492** to 1.4351 |
| 1.45 | −1.174099870 | 1.4241 to 1.4759 |

The D_i of the program, with radii cut to six decimals, leave exactly [1.386789, 1.414925] of the interval [23/50, 33]: those to the left of 1.4 cover every R with 23/50 ≤ R < 1.386789, those to the right every R with 1.414925 < R ≤ 33. The program computes in fractions.
It proposes r_i with six decimals, rounded down from an integer square root, and tests r_i² ≤ R_i²(1 − min(L_i, 0)/U) before it uses r_i; the square root itself is not trusted. The printed ends are rounded outwards to 4 decimals.

**What must be right.** P1, P3, P7 and B1 to B3; the bounds L_i, first of all those at 1.375 and 1.425 (P5, [`h2_check.py`](../src/chemcert/twoel/h2_check.py)), but also every other one that is needed to cover the line; U; python-flint.

**Tests.** Twelve planted curves with an answer worked out by hand, among them: a set across a listed distance, two pieces, a single point left beside a piece, a bound below U, a bound equal to U at each end, a positive bound, everything excluded. Also a radius that is irrational.
Seven errors put into the program, among them printing inwards, a radius rounded up, and closed instead of open intervals: each is noticed.

## 4. How sharp

**Literature.** 1.4011 bohr [literature]: K. Pachucki, Phys. Rev. A 82, 032509 (2010), [arXiv:1007.0322](https://arxiv.org/abs/1007.0322), "the equilibrium distance" in the abstract and in Tables I and II, with the energy −1.174475931400216 there.
It is a very accurate calculation, without a proven error. It lies inside, less than 0.0005 from the middle of our interval, whose half width is 0.014.

**How the width depends on the gap [estimate].** Let k = E₀″(R\*), and let ε be the total error: the gap E₀(R_i) − L_i at a neighbouring distance plus the small U − E₀(R\*). Expand B2 for a listed distance at d from R\*. With c = kR\*²/(2|U|) and ε′ = R\*²ε/|U|, the half width left on that side is

    d − (c d² − ε′)^½,   smallest at d = (ε′/(c(1 − c)))^½, where it is (ε′(1 − c)/c)^½.

This needs 0 < c < 1 and a radicand that is not negative, c d² ≥ ε′; for smaller d nothing is excluded. At the best distance the width goes like ε^½. At a fixed d it does not: for ε → 0 the half width tends to d(1 − c^½) > 0. Polynomials through published energies near the minimum (J. S. Sims and S. A. Hagstrom, as listed in `tests/test_h2_depth.py`) give k = 0.36 to 0.39; we use 0.37 hartree/bohr², so c = 0.31.
With the total error at 1.4, ε = 4.4·10⁻⁵: the best distance is d = 0.0185 and the least half width is 0.0128. For d < 0.0154 nothing is excluded. The formula gives 0.0144 and 0.0137 for the distances we have; the program finds 0.0143 and 0.0138.
For chords, even with infinitely many distances, the half width is (2ε/k)^½ = 0.0154.

**What would help [estimate].** Same errors, E₀ − L and U − E₀(R\*), unless stated; widths before rounding.

| change | interval | width |
|---|---|---|
| none | 1.3868 to 1.4149 | 0.0281 |
| also 1.39 and 1.41 | the same | 0.0281 |
| also 1.38 and 1.42 | 1.3879 to 1.4138 | 0.0259 |
| also 1.383 and 1.419 | | 0.0256 |
| U equal to the true minimum | 1.3869 to 1.4147 | 0.0278 |
| the gap E₀ − L four times smaller, U − E₀(R\*) as now, at R\* ± 0.0095 | 1.3942 to 1.4080 | 0.0138 |

- *Distances at 1.39 and 1.41 give nothing*, against our first guess: they are too near to the minimum for this gap. For chords alone they would help, from 0.0416 to 0.0377.
- *A better function at 1.4* helps little. As a trial function it improves U by about 2.2·10⁻⁶ at most, and the width by about 0.0003. This is no proven limit: it is U minus the literature value above, which has no proven error. A better lower bound at 1.4 does nothing at all here: L ≤ E₀(1.4) ≤ U, so there is no D_i.
- *Better lower bounds beside the minimum* are what counts: about half the width costs a gap E₀ − L four times smaller there, at distances chosen anew. If the total ε were four times smaller, the width at R\* ± 0.0095 would be 0.0128.

So the two intervals want different certificates. D_e is limited by the bound at 1.4 and the chord beside it, R by the bounds at 1.375 and 1.425.

## 5. Prior art (30 December 2026)

We looked for proven bounds on an equilibrium distance of H2 or H2+. **We found no interval with two proven ends for either.** We did find proven lower bounds on the size of molecules.

| Work, and what we read | What it proves | What it does not |
|---|---|---|
| **I. Anapolitanos and M. Hofacker (2026)**, [arXiv:2611.20206](https://arxiv.org/abs/2611.20206): sections 1 to 1.2 and Theorem 1.6 | Coulomb molecules, fixed nuclei: at each local minimum with E_at < E < 0 the largest distance between nuclei is at least (Z² − ΣZ_i²)/(4√\|E\|(√\|E_at\| − √\|E\|)), where E_at is the energy of all electrons at one nucleus of charge Z = ΣZ_i. For H2 this is about 0.74 bohr [estimate: our evaluation, E = −1.17447, E_at = −2.9037]. Also that a stable configuration exists under a condition on the energies, by continuity and limits, as in B1 | an upper bound on the distance |
| **Ph. Briet and H. Hogreve (2003)**, [Ann. Phys. 306, 159](https://doi.org/10.1016/S0003-4916(03)00017-4): abstract, introduction and excerpts | One electron, two equal charges, Dirac operator, fixed nuclei: the curves are continuous and differentiable; a lower bound on the equilibrium distance, from the virial theorem and the united atom; binding for charges up to those of H2+ | no upper bound on the distance is mentioned in what we read, and we have not seen the value of the lower one |
| **N. Gilka (2010)**, [arXiv:1003.2891](https://arxiv.org/abs/1003.2891), J. Math. Phys.: abstract and excerpts | Diatomic molecules in a relativistic model: the distance is at least a constant times a power of Z | the constant has no value; more than one equilibrium distance is not excluded |
| **Y. Goto (2019)**, [arXiv:1812.11754](https://arxiv.org/abs/1812.11754), J. Math. Phys. 60, 041901: abstract and excerpts | Müller's density-matrix theory: a lower bound on the size of molecules | the Schrödinger equation |
| **E. H. Lieb and B. Simon (1978)**, J. Phys. B 11, L537: first pages | One electron: the electronic energy, without 1/R, does not decrease with R | where the energy with 1/R is lowest. For several electrons the monotonicity is open, as far as we know |
| **M. Beau, R. Benguria, R. Brummelhuis and P. Duclos (2010)**, [arXiv:1208.2713](https://arxiv.org/abs/1208.2713), J. Phys. A 43, 474005: in part | H2 in a very strong magnetic field, by a model in one dimension with δ potentials: an equilibrium distance exists, and how it shrinks with the field | that it is unique (conjectured there); some steps are numerical; no distance for H2 without a field |
| **R. D. Benguria, R. Brummelhuis, P. Duclos and S. Pérez-Oyarzún (2004)**, [arXiv:math-ph/0403034](https://arxiv.org/abs/math-ph/0403034): abstract | H2+ in a strong magnetic field | H2+ without a field |
| **J.-M. Richard, J. Fröhlich, G.-M. Graf and M. Seifert (1993)**, [arXiv:nucl-th/9305013](https://arxiv.org/abs/nucl-th/9305013): abstract | H2 is stable, also with moving nuclei | no distance in the abstract |
| **M. Ayala, R. Choksi and B. Wirth (2026)**, [arXiv:2506.22614](https://arxiv.org/abs/2506.22614): abstract | Computer-assisted proofs of optimal geometries, with proven bond lengths, for given potentials between atoms | the Schrödinger equation of the electrons |
| **F. M. Fernández and J. Garcia (2021)**, [arXiv:2107.01228](https://arxiv.org/abs/2107.01228): abstract | the abstract claims no proof: H2+ numerically, the equilibrium distance to 40 digits | a proven error |

The concavity of R²E₀(R) is a known kind of argument; its sources are in [`h2-well-depth.md`](h2-well-depth.md), section 5. B2 is elementary, and we did not search for it separately.

*Searches* (30 December, on the web, in short): proven bounds on the equilibrium distance of H2 or H2+; Lieb and Simon, monotonicity; bounds on the size of molecules and on the least distance between nuclei; H2 and H2+ in magnetic fields; computer-assisted proofs of bond lengths; second derivative at the minimum of H2; a proof that the H2+ curve has one minimum.
Anapolitanos and Hofacker improve an earlier lower bound, from their reference [1]. The copies we got had no list of references, so we do not know which work that is. An older theorem in a book, or in a paper that is not online, would have escaped us.
