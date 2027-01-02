# Sodium: two proved ends for the energy, with no gap assumed

2 January 2027. This carries out the program of [no-gap-route.md](no-gap-route.md) ("the route note") for its sodium input. Ry per primitive cell, lengths in bohr. Programs and records: [`experiments/nogap_sodium/`](../experiments/nogap_sodium/README.md).

**0.33470478 ≤ E ≤ 0.33574131 Ry per cell** (enclosed, given the proofs; L = 32, width 1.037 mRy). Nearly all of the width, 1.0355 mRy, is the error of constant cells; everything else together is 0.001 mRy.

Labels: **(proved)** a proof in this note or a cited one; **(enclosed)** computed with every rounding bounded, given the proofs and the arithmetic of section 7; **(float)**; **(estimated)**. The proofs below were **read only by us**.

**What it is about.** E is the infimum of the reduced Hartree-Fock energy (no exchange, no correlation) of a perfect bcc crystal with the GTH-PADE-q1 pseudopotential, a = 4.2906 Å, one electron per cell, spin-paired, at temperature 0, without the ion-ion and G → 0 constants. rHF sodium is a model, not the metal. The number says nothing about the error of the model, the pseudopotential or the lattice constant.

## 1. The model in exact numbers

u = 2π/a, a = 4.2906/0.529177210903. Reciprocal vectors are G = um, m ∈ ℤ³ with even coordinate sum. Ω = a³/2. N = ½. The atom is at the origin, so H(k) is a real symmetric matrix on ℓ²(Λ\*):

H(k) = diag|G+k|² + v + V_nl(k),  V_nl(k) = P(k)hP(k)\*,

with v = v_loc + W_σ and five columns in P. **h > 0** (the program makes its Cholesky factor, h = CCᵀ), so V_nl ≥ 0. All input constants are the decimals of the table, used as fractions. C₂ = 1.38603 [is proved](no-gap-curvature.md), and the program proves it again at every start. c = 1 + C₂/2 = 1.693015.

**The mesh constants** are exact: with b = 2u/L, ⟨S⟩ = b²/6, S_max = b²/4, ⟨|δ|²⟩ = 3b²/32 (route note).

**σ.** One integer per star of the 48 operations of the cube, times 2⁻⁴⁸: 103 stars, |m|² ≤ 132, σ₀ = 1 exactly. The program refuses a file whose stars are not the complete ordered list. The numbers come from a self-consistent float density (20 Ry, 16³ points, smearing 0.005 Ry). Nothing proved depends on that.

**The cut potential.** v is replaced by v_c: multiples of 2⁻⁴⁰ for |m|² ≤ 150, zero beyond. Let τ ≥ Σ_G|v_G − v_{c,G}|. Then ‖v − v_c‖ ≤ τ, so every level moves by at most τ. Beyond |m|² = 150 only v_loc is left. Its coefficients are, up to sign, (A/n + B)e^{−κn} with n = |m|² and A, B, κ > 0, since both terms have one sign. At most 2(2√n+1)² triples have length n: two coordinates in [−√n, √n] and a sign. We sum n up to 400 and bound the rest by a geometric series. The result is τ = 6.9·10⁻¹⁰ Ry (enclosed).

## 2. Symmetry

**Lemma 1 (proved).** Let g be one of the 48 signed permutations. With (U_gf)_{gG} = f_G: H(gk) = U_gH(k)U_g\*. Hence levels, traces and counts are constant on orbits of the grid Λ\*/L modulo Λ\*. Given γ_κ at one point of each orbit, with the same occupations, there is a grid state with the same mean trace and energy term whose density is the star average of the given one.

*Proof.* |gG+gk| = |G+k|. v_loc depends on |G| only, and σ is the same on a star exactly, so v_{gG} = v_G. In V_nl the s columns depend on |G+k|; the three p columns turn into each other by the orthogonal matrix g, and h is one number on them. This gives the first claim. H(k+G) is unitarily equivalent to H(k) (route note, covariance), so points may be taken modulo Λ\*.

For the state, put at gκ the mean of U_sγ_κU_s\*, conjugated by the covariance shifts, over all operations s with sκ = gκ modulo Λ\*. That is a mean of operators between 0 and 1 with the trace of γ_κ, and Tr H(gκ)γ_{gκ} = Tr H(κ)γ_κ. Summed over the orbit, the density of this state is |orbit| times the mean over all 48 operations of the turned density of γ_κ, hence |orbit| times its star average. ∎

The program finds orbits in integers: κ = uK/L. The test makes them again by listing all images.

## 3. All levels below a threshold, in the infinite basis

The route note proposes Lemma 3 (the window lemma) with a bound of R\*R. We first take a shorter way, which gives the traces *and* the counts of Theorem 2 from one matrix test per point; ν is chosen afterwards. R\*R comes in section 4, as a second way to the same trace.

Fix k. 𝒫 is the set of waves with |G+k|² up to a cut (here 40 Ry, about 1140 waves), Q all others, X_Q ≤ |G+k|² on Q, b = Σ|v_{c,G}|, E = v_𝒫Q v_Q𝒫 = (v_c²)_𝒫𝒫 − (v_c)_𝒫𝒫². For 0 < η < 1 put r = (1/η − 1)‖(V_nl)_QQ‖, and let α₀ = 2 Ry.

**Proposition 1 (proved).** Suppose c_Q := X_Q − b − α₀ − r > 0. Let

F = diag|G+k|² + (v_c)_𝒫𝒫 + (1−η)(V_nl)_𝒫𝒫 − E/c_Q on 𝒫.

Let α ≤ α₀ and let T be a real matrix with m columns on 𝒫 such that F − α + TTᵀ ≥ 0. Let t₁ ≥ … ≥ t_m ≥ 0 be the eigenvalues of TᵀT. Then

H(k) ≥ α − τ − TTᵀ on all waves, λ_i(H(k)) ≥ α − τ − t_i for i ≤ m, and λ_i(H(k)) ≥ α − τ for i > m.

*Proof.* Steps (1) and (2) of the proof of Lemma 7 in the [general note](gap-route-general.md) do not use the condition Tᵀf = 0. They give, for f = u + w with u on 𝒫 and w on Q, and H_c the operator with v_c,

⟨f,(H_c−α)f⟩ ≥ ⟨u,(F + E/c_Q − α)u⟩ + 2Re⟨w,v_Q𝒫u⟩ + c_Q|w|² ≥ ⟨u,(F−α)u⟩,

because the constant there, X_Q − b − α − r, is at least c_Q. And ⟨u,(F−α)u⟩ ≥ −|Tᵀu|². So H_c ≥ α − TTᵀ, and H ≥ H_c − τ. Levels are monotone. α − TTᵀ is α on the complement of a space of dimension at most m, and the other eigenvalues of TTᵀ are those of TᵀT. ∎

**How it is used.** Take eigenvectors Y and eigenvalues e_i < α of F in floats, and T = Y·diag(α − e_i + 2⁻²³)^{1/2}, rounded. Then F − α + TTᵀ has its lowest eigenvalue near 2⁻²³, and one Cholesky factor with a bounded residual proves that it is positive. TᵀT is nearly diagonal; its eigenvalues are at most its diagonal entries plus the Frobenius norm of the rest. So low_i is about e_i − 1.2·10⁻⁷. The test fails if T misses a level below α. So no level can be overlooked, and a failed test gives UNKNOWN.

**Lemma 2, the projectors on Q (proved).** P(k)\*P(k) ≤ 𝒢 for every k, where 𝒢 is the 5×5 matrix of overlaps on one atom plus a diagonal matrix Δ. So

P_Q\*P_Q ≤ 𝒢 − P_𝒫\*P_𝒫, and ‖(V_nl)_QQ‖ = ‖CᵀP_Q\*P_QC‖ ≤ λ_max(Cᵀ(𝒢 − P_𝒫\*P_𝒫)C).

*Proof.* Steps 3 to 6 of the [curvature note](no-gap-curvature.md), for the columns without a power of z and with all weights 1. Poisson's sum writes P\*P as the overlaps of an atom with itself and with all others. Those with the others are bounded by blocks, summed over 16 shells and a tail, and put on the diagonal. Each of the five columns loses 5·10⁻¹⁵ for the square roots. The last equality is ‖AA\*‖ = ‖A\*A‖. ∎

The same bound holds at each k. P_𝒫\*P_𝒫 is computed in balls.

**The price.** η = 10⁻⁵ costs about η times the nonlocal energy, and E/c_Q a little. At L = 8 the occupied levels of F lie below those of the same block of H by 9.2·10⁻⁷ Ry, weighted with the occupations (float). At a block of 20 Ry and this η, c_Q is negative, and the program says UNKNOWN.

## 4. The bound of R\*R

Let Y have m columns on 𝒫, not assumed orthonormal, Π the projection on their span, R = (1−Π)HY.

**Lemma 3 (proved).** With H_c, for every m×m matrix X,

R\*R ≤ (H_𝒫𝒫Y − YX)ᵀ(H_𝒫𝒫Y − YX) + 2YᵀEY + 2Bᵀ(𝒢 − P_𝒫\*P_𝒫)B,  B = hP_𝒫\*Y.

*Proof.* R = (1−Π)(HY − YX) since (1−Π)Y = 0, so R\*R ≤ (HY−YX)\*(HY−YX). Split the rows into 𝒫 and Q. On Q the matrix YX is zero and the kinetic part is diagonal, so the rows of HY there are v_Q𝒫Y + P_QB. Use (A+A')\*(A+A') ≤ 2A\*A + 2A'\*A' and Lemma 2. ∎

This is a bound in matrix order with no infinite sum left: the tail of vY is in E, the Gram matrix over all waves in 𝒢, and the mixed sums are paid by the factor 2.

**c₀.** F − α + TTᵀ > 0 with T = Y·diag(d_i)^{1/2} is the hypothesis of Lemma 5 of the route note: for w ⊥ Y, ⟨w,Hw⟩ ≥ α − τ. The rounded T has |Tᵀw| ≤ 2⁻⁵²‖T‖_F|w|, and ‖T‖_F² ≤ 2²⁰ is checked, so c₀ = α − τ − ν − 2⁻⁶⁰ is allowed. The program refuses c₀ ≤ 0.

**Columns that are not orthonormal (proved).** Let S = YᵀY with ‖S − 1‖ ≤ δ < 1, and X' = Yᵀ(H−ν)Y − B'/c₀, where B' bounds R\*R. Lemma 3 of the route note holds for YS^{−1/2}, whose matrix is at least S^{−1/2}X'S^{−1/2}. For a symmetric X' and 0 ≤ g ≤ 1, −Tr gS^{−1/2}X'S^{−1/2} ≤ Tr S^{−1/2}gS^{−1/2}(X')₋ ≤ ‖S⁻¹‖Tr(X')₋. So Tr(H−ν)₋ ≤ Tr(X')₋/(1−δ).

**Tr(X')₋ of a small matrix:** if X' + T'T'ᵀ > 0, it is at most ‖T'‖_F².

The bound loses little. R\*R/c₀ is at most 2.2·10⁻⁵ Ry at any grid point, and the lower end of section 6 changes by less than 5·10⁻⁶ Ry (enclosed). On a basis of 70 Ry, at three k-points, Lemma 3 is above the true R\*R and its trace is less than 10 times the true one plus 2·10⁻⁵ (float; a test).

**The second way is not independent of the first:** both use F, E, 𝒢 and the same Cholesky test for what lies above the window.

## 5. The state

Y are the float vectors of section 3, and the true columns are YS^{−1/2}, exactly orthonormal. With ‖S−1‖ ≤ δ ≤ ¼, ‖S^{−1/2} − 1‖ ≤ δ. (For a number, |x^{−1/2} − 1| ≤ δ if |x−1| ≤ δ ≤ ¼: at x = 1−δ it says (1−δ)(1+δ)² = 1 + δ − δ² − δ³ ≥ 1, and the side x = 1+δ is smaller.)

- **Energy.** With M = YᵀH_𝒫𝒫Y, ‖S^{−1/2}MS^{−1/2} − M‖ ≤ (2+δ)δ‖M‖. Each diagonal entry plus this, the rounding radius and τ is a number up_i. Tr H(κ)γ_κ ≤ Σf_i up_i for occupations f_i. Every wave of the state lies in 𝒫, so this is the energy in the infinite basis.
- **Density.** One coefficient is Σ_Gy_{G+m}y_G for each column. The error of the sum is at most g(n²)(Σ|y_G|)², n waves, g as in `gap_floats.py`; the turn by S^{−1/2} adds (2+δ)δ(1+δ). All stars of differences of two waves of 𝒫 are kept.
- **Occupations** are fractions. The levels up_i of all orbits are filled in order until Σ|orbit|f = NL³ = L³/2 *exactly*; at the last level a part is filled.

**Upper end (proved; Theorem 1 and (1) of the route note, Lemma 1 above).**

E ≤ 2L⁻³Σ_orbits|orbit|Σ_i f_i up_i − ½D(σ,σ) + ½D(ρ−σ,ρ−σ) + 2Nc⟨|δ|²⟩.

The linear excess of the route note does not appear: we enclose the trace Tr Hγ itself.

## 6. Assembly

**Lower end (proved; Theorem 2 with Proposition 1).** For ν with α_κ − τ ≥ ν + cS_max at every grid point,

E ≥ 2Nν − ½D(σ,σ) − 2L⁻³Σ_κΣ_i(ν − low_i)₊ − 2c⟨S⟩n̄⁺,

n̄⁺ = L⁻³ times the number of low_i not proved to be ≥ ν + cS_max. It is at least the n̄ of Theorem 2, as low_i ≤ λ_i. If the condition fails at one point, Theorem 1 is used on the whole grid: the last term becomes 2NcS_max, and α_κ − τ ≥ ν is enough. This did not happen in our runs; a test makes it happen.

**ν is chosen for the whole expression, count included,** not for the trace alone. It is piecewise linear in ν with jumps, so the best ν is a level or just below a level minus cS_max; floats pick it, and any ν is allowed.

Results, σ as above, block 40 Ry, all **PROVED**. The ends are rounded outward.

| L | orbits | lower | upper | width, mRy | lower end by Theorem 1 | lower end by Lemma 3 | CPU, s |
|---|---|---|---|---|---|---|---|
| 2 | 3 | 0.1786628 | 0.5073738 | 328.711 | 0.1574819 | 0.1786630 | 3 |
| 4 | 8 | 0.2933618 | 0.3681582 | 74.796 | 0.2807856 | 0.2933610 | 7 |
| 8 | 29 | 0.3254458 | 0.3421393 | 16.693 | 0.3202954 | 0.3254424 | 25 |
| 16 | 145 | 0.3326750 | 0.3368568 | 4.182 | 0.3313950 | 0.3326715 | 125 |
| 32 | 897 | 0.3347047 | 0.3357414 | 1.037 | 0.3343751 | 0.3347008 | 821 |

The last two columns are other proved lower ends from the same points. "Theorem 1" has its own ν.

The losses:

| L | nu | count | grid, lower end | cells, lower end | grid, upper end | cells, upper end | density | levels | largest R*R/c0 |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 0.23046 | 0.1250 | 0.2210248 | 0.0423619 | 0.4116542 | 0.0953143 | 4.1e-04 | 8.9e-07 | 7.1e-06 |
| 4 | 0.35878 | 0.2969 | 0.3185142 | 0.0251524 | 0.3443295 | 0.0238286 | 6.0e-08 | 1.0e-06 | 1.1e-05 |
| 8 | 0.42466 | 0.4863 | 0.3357467 | 0.0103009 | 0.3361821 | 0.0059571 | 1.3e-09 | 1.0e-06 | 2.1e-05 |
| 16 | 0.42281 | 0.4846 | 0.3352412 | 0.0025662 | 0.3353674 | 0.0014893 | 1.9e-10 | 1.0e-06 | 2.0e-05 |
| 32 | 0.42806 | 0.5009 | 0.3353679 | 0.0006632 | 0.3353690 | 0.0003723 | 2.1e-10 | 1.0e-06 | 2.2e-05 |

"Grid, lower end" is 2Nν − ½D(σ,σ) − 2⟨Tr(H−ν)₋⟩ at our ν, which is smaller than at the Fermi level of the grid. "Levels" is 2⟨Σf_i(up_i − low_i)⟩, the residual loss: what the two ends lose because levels are enclosed. At L = 8 it splits into 9.2·10⁻⁷ for F against H, below 10⁻¹⁰ for the vectors, and 1.2·10⁻⁷ for rounding, which is the 2⁻²³ that we give away (float). "Density" is ½D(ρ−σ,ρ−σ). **Only the cells matter.**

**Against the floats of the route note.** Its table has 10 and 20 Ry, and sampled constants.

| L | grid, 20 Ry (float) | grid, ours, ν of the table: lower | grid, ours: upper | both ends, 20 Ry (float) | both ends, ours |
|---|---|---|---|---|---|
| 4 | 0.344330 | 0.3443276 | 0.3443296 | 0.28080, 0.36817 | 0.29336, 0.36816 |
| 8 | 0.336183 | 0.3361810 | 0.3361822 | 0.32291, 0.34214 | 0.32544, 0.34214 |
| 16 | 0.335368 | 0.3353663 | 0.3353675 | 0.33266, 0.33686 | 0.33267, 0.33686 |
| 32 | 0.335370 | 0.3353679 | 0.3353690 | 0.33471, 0.33574 | 0.33470, 0.33575 |

Lower numbers of ours are rounded down and upper ones up.

- *Grid energy.* The float values are energies of a finite basis, so the infinite-basis value must not be above them by more than their rounding. It is not. Our upper grid value is at or below the 20 Ry value to the digits printed, and the lower one, with the ν of the table, agrees with it to 3·10⁻⁶ Ry. So between 20 Ry and the infinite basis the grid energy falls by at most about 3·10⁻⁶ Ry. From 10 to 20 Ry it fell by 1.8·10⁻⁴.
- *The lower end at L = 4 and 8 is higher than in the table,* by 0.0126 and 0.0025 Ry. This is the choice of ν; at L = 16 it gives 1.4·10⁻⁵ Ry, and at L = 32 nothing. The table takes the ν that is best for the trace, where at L = 4 the count is 0.766. Ours gives up 0.026 Ry of the trace and wins 0.040 Ry of the count. With the table's ν our program gives 0.27946, 0.32290, 0.33266 and 0.33470; the table has 0.28080, 0.32291, 0.33266, 0.33471. The first differs for a known reason: at L = 4 the table subtracts the smaller loss, that of Theorem 1, and our Theorem 1 lower end is 0.28078. The others agree within 2·10⁻⁵ Ry, of which up to 10⁻⁵ is the change from sampled to proved constants (route note, section 6) and the rest the rounding of the table.
- *The width at L = 32* was expected to be 1.0 mRy for Theorem 2 with n̄ = N. It is 1.037: the formula gives 1.0355 with the count 0.50095 we found, and the levels add 0.0010. With Theorem 1 alone it is 1.366, expected 1.4.

## 7. What is assumed

The proofs here and in the two notes cited, read only by us (for the route note, also one attack by a model). The machine: IEEE double arithmetic, matrix products with the usual error bound (A1–A5 in [`gap_floats.py`](../experiments/gaproute_bands/gap_floats.py)), the ball arithmetic of Arb/FLINT, Python's integers. That the table of the pseudopotential has no misprint; otherwise the numbers hold for the potential as typed.

## 8. What the tests check

[`tests/test_nogap_sodium.py`](../tests/test_nogap_sodium.py), about 20 s.

- Levels and R\*R at three k against a block of 70 Ry made by another program, `nogap.py`. Without the part outside the block the bound of R\*R is too small, so the test can fail.
- 𝒢 against P\*P summed to 330 Ry. The overlaps of one atom alone are not a bound.
- Lemma 3 with a level at ν, ν ± 10⁻⁹ and ν ± 10⁻⁴. A false c₀ gives a false trace; c₀ ≤ 0 is refused.
- **Mathieu's equation**, infinitely many waves and known levels: both ways enclose it, and the truncated matrix alone does not.
- **Free electrons**, E = (3/5)k_F² = 0.13866008 Ry for this cell: inside at L = 1, 2, 4, 8, 16. Without the cell losses the lower end is false at L = 4 and the upper end at L = 1.
- Refused: a wrong electron number, a σ that lists a star twice or not at all, columns not normalised, a mesh with the sign of S changed, C₂ = 1.38, a threshold that misses a level, a block too small. A σ further away gives a wider interval that overlaps the first.
- The ends again from the saved levels, with the formulas written out a second time.

## 9. What failed, what is open

- No step of the route note used here was found false.
- A first version of a test claimed that without the loss at the cells the lower end for free electrons at L = 4 would be false at the ν chosen *with* the loss. It is not (0.1325 < 0.1387): that ν is too low for it. With the cells made small ν moves, and the lower end is false (0.1478).
- The width falls like 1/L². L = 64 would give about 0.26 mRy for about 6000 orbits (estimated). Windows with first-order columns (Theorem 3 of the route note) are the way to 10⁻⁵ Ry, and they are not done here.
- E itself is known only to the interval. The grid energies suggest 0.3354 (float), and nothing here proves that.
