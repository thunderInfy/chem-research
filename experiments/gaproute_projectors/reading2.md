# Independent floating point norms in Ry

| (d, K_p) | Γ | W | K | L | U | A | B |
|---|---:|---:|---:|---:|---:|---:|---:|
| (8, 24) | 2.09725173e-10 | 3.73678478e-10 | 3.55367219e-10 | 3.02262835e-10 | 3.54718898e-10 | 2.15054209e-10 | 2.47333103e-10 |
| (8, 25) | 2.05758732e-10 | 2.05759512e-10 | 2.05759392e-10 | 2.05759099e-10 | 2.05759394e-10 | 2.05758750e-10 | 2.05758862e-10 |
| (9, 28) | 8.64936260e-12 | 8.64936286e-12 | 8.64936239e-12 | 8.64936256e-12 | 8.64936253e-12 | 8.64936269e-12 | 8.64936241e-12 |
| (7, 40) | 5.48488072e-09 | 5.48488072e-09 | 5.48488072e-09 | 5.48488072e-09 | 5.48488072e-09 | 5.48488072e-09 | 5.48488072e-09 |

Coordinates are in units of 2π/a. For the wedge I inferred the center c = (1/2,1/4,0) from the diameter ΓW of the conventional fcc chamber. Γ, W, K, L, U are (0,0,0), (1,1/2,0), (3/4,3/4,0), (1/2,1/2,1/2), (1,1/4,1/4). A and B probe the same sphere off axis with displacements (−.5,−.15,.2) and (−.1,−.4,√.1425) from c. They need not be in the chamber. All seven displacements have length √5/4.

I read §1 and the statement of Theorem 2. I also saw the first proof line through the squared norm split while locating the end of the statement. I read no other later text or supplied code or output before fixing these numbers. Neither c nor ρ was specified in the statement itself.

I used my own C++ long double calculation. For q = G+k₀, strip the common p phase and set C(r) = (2√π r)^(3/2)/√Ω. Normalization and differentiation of the Gaussian transform give multipliers 1, 2(3−r²q²)/√15, √2 r q_j on C(r) exp(−r²q²/2), each with its own channel radius. For u = k−k₀ I multiplied the polynomial in t at q+tu by the double series for exp(−r²q·u t) exp(−r²|u|²t²/2), retaining powers through d, and set t = 1. I subtracted this result on kept rows from the exact columns at k. Elsewhere D = P. I summed the Gram matrix of [P,D] over integer triples of common parity through |G| = 44 (41 for U,A,B). For Gram = LLᵀ I took the largest absolute Jacobi eigenvalue of Lᵀ [[0,h],[h,−h]] L. This avoids subtracting two large operators. These are numerical estimates with no error certification.

I also tested the full zone about Γ at W and (−1/2,0,1), distance √5/2. The two agree to the digits shown. In table order the norms are 1.08155171e-07, 1.08155171e-07, 8.75440811e-09, 1.38165115e-06.

## Verdicts

Here O is Γ. Errors are operator norms. I use the term pass for a certified strict upper test. Write M = k_max, p = P∗ for the uniform norm bound in Theorem 2′, x = √A, and ε = 10⁻⁸/16 = 6.25·10⁻¹⁰ Ry. The first table used the intended center. A and B are extra probes outside the chamber, with the polynomial at that same center.

| Item | Verdict | Finding |
|---|---|---|
| Theorem 2′ | SOUND | The pairing and block estimate work. Degree 8 at 25 passes by about 0.306% of the target. |
| Lemma 3 | SOUND | The degree 7 lower bound after multiplication by 16 is above 1.20326·10⁻⁸ at the specified center. |
| Geometry and symmetry | SOUND | The tetrahedra cover the continuous chamber. The count is for geometric nodes before any periodic identification. |
| Rounding rule | SOUND | The weighted perturbation adds to a bound on the weighted projector error. |
| Rounding allowance at 25 by the displayed scalar rule | WRONG | Even zero perturbation fails that test. The stated allowance works with a revised block calculation. |
| Program for these inputs | SOUND | The bounds, inclusions and directed printing check out under the ball arithmetic contract. |
| Minimality from the searches alone | GAP | A failed upper test cannot establish minimality. The adjacent cutoffs and monotonicity, and separately Lemma 3, close this. |
| Numerical record | SOUND | I recovered the mathematical entries independently, including the directed last digits. |
| Necessity of more than 56,233 waves | GAP | The float sample alone cannot certify this. An omitted-row lower bound proves it for the stated spheres. |
| Scope of the other claims | SOUND | The conclusions need the stated model, polynomial construction and symmetry convention. Several figures are estimates. |
| Tests with changed inputs | SOUND | No violation in 1,024 direct norms and 512 lower comparisons. These tests are numerical. |

## Theorem 2′

Use nonnegative cutoffs as is implicit in a sphere radius. With these argon parameters M < 1/r₁, so r₁²(K_p−M)² > 1 forces K_p > M+1/r₁. For use with other parameters state this last inequality directly. The squared condition alone would also allow K_p < M−1/r₁ if M were large. Lemma 2 must apply at 32. The given channel structure, positive h and the definitions of ρ and the polynomial carry over.

On any set of rows, the squared norm of Ph^{1/2} is at most its squared Frobenius norm. In each row bound the h quadratic form separately on each channel by the channel norm times the sum of squared entries. The transforms in the first section give exactly H with the volume factor once. In particular summing all three p components gives 2r₁²y times the common squared Gaussian transform. There is no further multiplicity of three.

For the s contribution set z = r₀²y. Up to a positive constant its derivative in z is

    d/dz [((z−3)²+15/4) exp(−z)] = −((z−4)²+11/4) exp(−z).

For p the derivative of z exp(−z), now with z = r₁²y, is (1−z) exp(−z). Both comparisons therefore hold throughout y ≥ (K_p−M)². This concerns the majorant H. The proof needs no monotonicity of the actual h quadratic form or of an individual second s projector.

For each omitted pair with g = |G| ≤ 32, both squared arguments are at least (g−M)² and their mean is g²+|k|². Assign the bound H(g²) to the larger one, H((g−M)²) to the other. There is no unpaired zero, and c_n counts both signs. This proves precisely the factor 1/2 even when the two arguments agree. The shell g = K_p is kept throughout. A shell at 32 would be summed, with only g > 32 charged to B(32). There is no need to subtract any interior terms from the all-lattice Gaussian majorant used to derive B. It already bounds that omitted trace. At 32 I get r₀²y₀ ≈ 98.69, r₁²y₀ ≈ 121.13, b ≈ 0.0015311, comfortably inside both derivative tests, and B(32) ≈ 1.79469·10⁻³⁵. Dropping this small positive term without replacement would leave a gap.

Write X_i = P_i h^{1/2}, E = D₁ h^{1/2}. Theorem 2 gives ‖E‖ ≤ x, without a tail on these rows. The kept difference is EX₁∗ + X₁E∗ − EE∗, the off-diagonal block is X₁X₂∗, and the omitted diagonal block is X₂X₂∗. Their bounds are a = x(2p+x), p√T, T. For a unit vector with block lengths s,t, the absolute quadratic form is at most

    a s² + 2p√T st + T t²,       s²+t² = 1.

Self-adjointness gives the norm bound for either sign. The larger eigenvalue of this real matrix is (a+T+√((a−T)²+4p²T))/2. Its nonnegative trace ensures that this eigenvalue dominates the absolute value of the other, even when the determinant is negative. The quadratic form also proves monotonicity in each nonnegative entry. Thus replacing x,p,T by upper bounds is safe despite the subtraction in the radical.

I get p ≈ 4.57779899179 and x ≈ 6.34167563277·10⁻¹¹ at degree 8. Here and below the values of the formulas use the explicit image majorants. The following intervals enclose 16 times the computed bound.

| d | K_p | √T, approximately | Interval for 16e, Ry |
|---:|---:|---:|---:|
| 8 | 24 | 3.859673e−10 | (3.32940, 3.32942)·10⁻⁸ |
| 8 | 25 | 3.553591e−11 | (9.96943, 9.96945)·10⁻⁹ |
| 9 | 25 | 3.553591e−11 | (2.79454, 2.79456)·10⁻⁹ |
| 9 | 28 | 2.045334e−14 | (3.70302, 3.70303)·10⁻¹⁰ |

At 25, a ≈ 5.80618326·10⁻¹⁰ and T ≈ 1.26280112·10⁻²¹. The note's 9.98·10⁻⁹ is conservative. At 24 the direct W value times 16 is about 5.979·10⁻⁹. Failure of the formula does not settle uniform accuracy there. At 25 the bound per operator is about 3.03 times the W value, at 24 about 5.57 times. At (9,28) it is about 2.68 times the W value.

There is a sensitive endpoint test. Shell 1595 has 384 waves at radius 24.993466726. Keeping through shell 1592 and omitting 1595 gives 16e in (1.01286,1.01288)·10⁻⁸. Keeping through 1595 gives the pass above. The next nonempty shell is 1600 at 25.032610786. Thus the distinction between < and ≤ matters at the actual shell radius. The last nonempty shell summed here is 2612, with 168 waves. The floor at 32 is 2614.

## Lemma 3

The claim is uniform failure at a single common evaluation point O, for each integer d from 0 through 7, each radial cutoff, and the exact total-degree Taylor expansion of P at W/2 followed by formation of P̃hP̃∗. Even an infinite cutoff cannot help. Symmetry transports the obstruction to equivalent centers and coordinates. It gives no lower bound of this size for arbitrary centers, fitted or adjusted coefficients, Taylor expansion of V itself, or an arbitrary selection of rows. It does not assert failure at every k. The explicit qualification in the introduction is important and correct.

Compress to the 537 common-parity triples with N ≤ 64, then to the odd subspace in the last coordinate. These are orthogonal compressions. On the line to O, the exact and Taylor columns have the same respective parities because the line has zero last component. Restricting the multivariate expansion to a line gives its scalar Taylor series through the same degree. Only p_z survives. Its common phase cancels. Both f and v already lie in the odd subspace, so dot products over the full set of triples are correct with no factor of two missing. Squaring √2 r₁u times the Gaussian amplitude and multiplying by h₁ gives the stated C in Ry.

For K_p ≥ 8u the compressed difference is C(ffᵀ−vvᵀ). On the span the trace is C(‖f‖²−‖v‖²), and the determinant in an orthonormal two-dimensional basis is −C²(‖f‖²‖v‖²−(f·v)²). This follows immediately by resolving v parallel and perpendicular to f. In the dependent case use a zero second eigenvalue. The larger absolute eigenvalue is at least the geometric mean of the absolute eigenvalues, a genuine lower bound. For K_p < 8u use the original diagonal on (0,0,8), before odd compression. The approximant row vanishes, the s contribution is nonnegative, and the p_z contribution alone gives the stated result. Equality at 8u belongs to the first case.

Set b = g(8i+4j+5)/16 and c = −5g/32. After taking out the value at zero the exponential is exp(bt+ct²). Its coefficients satisfy

    q₋₁ = 0,   q₀ = l exp(−g(16N+16i+8j+5)/32),
    (m+1) q_{m+1} = b q_m + 2c q_{m−1}.

Lines 320–324 use simultaneous assignment, starting with q₀ already in the sum and adding precisely q₁ through q_d. Both endpoints ±8 occur in all three loops. I evaluated q_m independently as q₀ times the sum of b^(m−2j)c^j/((m−2j)!j!) over 0 ≤ 2j ≤ m. I grouped by (N,2i+j), counting l > 0 with weight 2l² after removing l. For stability I used w = f−v and the equal determinant ‖f‖²‖w‖²−(f·w)².

| d | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 as control |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Lower expression ×16, approximately | 8.120228 | .3688245 | .04511754 | .002101836 | 1.343943e−4 | 6.086263e−6 | 2.862616e−7 | 1.203261e−8 | 4.805402e−10 |

The degree 7 interval is inside (1.203260,1.203262)·10⁻⁸, about 20.3% above tolerance. The direct norm at O with cutoff 40 times 16 is about 8.77581·10⁻⁸. The small-cutoff expression is in (0.340837,0.340839) for every degree. All printed floors are safe. The degree 8 lower test is inconclusive as expected. Its pass comes separately from the upper bound.

## Geometry and symmetry

In units of u, the six axial vectors of length 2 and eight body diagonals of length √3 give |x_i| ≤ 1 and Σ|x_i| ≤ 3/2 by the perpendicular bisectors. The squared radius under these constraints is at most 5/4, by moving mass into the largest component up to 1 and the next up to 1/2. For every other nonzero reciprocal vector the bisector is at distance at least √8/2 > √5/2. This proves sufficiency without assuming the shape of the zone.

Take absolute values and sort. Every nonzero ray of the resulting cone hits x = 1 or x+y+z = 3/2 first. On the former face 0 ≤ z ≤ y and y+z ≤ 1/2 give XUW. The latter face is bounded in cyclic order by LK (x=y), KW (z=0), WU (x=1), UL (y=z). It is convex. LW triangulates it, and coning all three triangles to O covers every point with disjoint three-dimensional interiors. Ties are shared faces. The convexity of distance gives the maximum at a vertex. All six squared distances from W/2 equal 5/16. The endpoints O,W force at least half their separation for any center of any wedge, with equality only at the midpoint. Thus M ≈ 0.699682742136 and ρ ≈ 0.349841371068.

Use parameters 1 ≥ t₁ ≥ t₂ ≥ t₃ ≥ 0 in Σt_i E_i. They give the tetrahedron since successive differences and 1−t₁,t₃ are barycentric weights. Cut the unit cube into m³ small cubes and order the fractional coordinates within each. The resulting simplexes respect each plane t_i=t_j, since the integer parts either decide the order or tie. The ordered region has one sixth of the volume and each simplex volume 1/(6m³), giving m³ cells. Along a simplex chain the differences are subset sums divided by m, up to sign. In order 1,2,3,12,13,23,123 the squared lengths multiplied by 16/u² are

    OLKW    12  6  2  18  14  8  20
    OLUW    12  6  2  18  14  8  20
    OXUW    16  2  2  18  18  4  20.

The diameter is attained on the subdivided OW. For barycentric weights λ the variance equals Σ_{i<j} λ_i λ_j |v_i−v_j|² and Σ_{i<j} λ_i λ_j ≤ 3/8. This gives the stated upper estimate L = 15u²/(32m²), without asserting equality to the maximum variance.

Each tetrahedron has C(m+3,3) barycentric nodes. The orders induced on OLW and OUW agree. Subtract C(m+2,2) on each. The first and third tetrahedra meet on OW, which is also the triple intersection, so these two inclusion-exclusion terms cancel. The count simplifies to (m+1)²(m+2)/2. I enumerated the union with integer coordinates scaled by 4m/u for m = 1 through 32. It gives 6,18,40,75,126,196 and finally 18,513. The loss numbers follow on multiplying by 1+C₂/2. I could check this arithmetic and the variance estimate, not the application to the separate gap lemma.

Every signed permutation R preserves the lattice and the cutoff. In P(Rk) at RG the s part is unchanged, and the p row is transformed by Rᵀ on the right. This orthogonal column action preserves h. The same identity holds degree by degree with the center and displacement both transformed, as follows by Taylor expansion along each line. Reflections are allowed too. Thus the error operators are unitarily conjugate by the row permutation. Any incident piece works on a tie, without any guarantee that the approximants glue continuously. For k = k′+G₀ the input momentum at G is G+G₀+k′, so the translated row label and cutoff have the plus sign in the note. At k = −G outside a fixed sphere the missing diagonal alone is about 0.19107 Ry. A fixed-center polynomial and a fixed row list on all of space would not have the claimed property.

## Rounding rule

Let R = P̃_rounded−P̃ and η ≥ sup ‖Rh^{1/2}‖ on the pieces used. An unweighted operator bound contributes at most √‖h‖ times that bound. The triangle inequality gives ‖(P−P̃_rounded)h^{1/2}‖ ≤ δ+η. Expanding the difference of the two products as in Theorem 2 proves the scalar bound (δ+η)(2p+δ+η), for fixed exact h. This holds even if R has rows outside the original sphere. It does not automatically cover forming the coefficients, evaluation in floating point, rounding h or forming the matrix product.

One way to check an actual coefficient table is to sum ρ^|β| ‖ΔC_β h^{1/2}‖ over the coefficient errors in powers of κ. A useful test is the conditional case of componentwise relative errors bounded by v in the exact monomial coefficients. With q = |β|, Lemma 1 applied to the columns of x^β p_i/β! bounds each coefficient's Frobenius norm. Use |κ^β| ≤ ρ^q and Cauchy–Schwarz over β with weights 1/β!. Since Σ 1/β! = 3^q/q! and Σ x^{2β}/β! = |x|^{2q}/q!, this gives

    η ≤ v √‖h‖ Σ_{q=0}^d (√3 ρ)^q √J_q / q!,
    J_q = Σ_i ∫ |x|^{2q}|p_i|²(1+σ exp(2α|x|²)) dx.

For each column take j = 3,7,5,5,5 respectively. Its contribution is (r²/2)^q times the product j(j+2)…(j+2q−2) times [1+σ(1−2αr²)^(−q−j/2)]. The multiplier of v is below 14.738 for d = 8 and 9. Thus a single correctly rounded binary64 storage step with v = 2⁻⁵³ and no underflow or overflow would give η < 1.637·10⁻¹⁵. This is a conditional example. No rounded table or evaluation algorithm was supplied.

## Rounding allowance at 25

The rule just proved cannot yield the quoted margin at (8,25) using the supplied scalar δ. Already at η = 0 Theorem 2 gives 16e ≈ 8.22470·10⁻⁸. Even replacing B by T in δ² = A+B gives 1.06489816·10⁻⁸. Both exceed 10⁻⁸. This is a counterexample to the stated calculation, with exact coefficients. It is no evidence of failure of the actual rounded polynomial.

For rounding supported on the kept rows, replace x by x+η in the kept block only. The other two blocks involve only the exact P. For T < ε, positivity of εI minus the two by two majorant is equivalent to

    (x+η)(2p+x+η) < z,       z = ε − p²T/(ε−T).

This follows by eliminating the last coordinate. The limiting η is z/(√(p²+z)+p) − x. Using the unrounded bounds at (8,25), this is between 2.22810 and 2.22812 times 10⁻¹³. Taking η = 2·10⁻¹³ gives 16e < 9.99688·10⁻⁹. Even with p relaxed to 4.579 and the other inputs retained it is below 9.99950·10⁻⁹. Use the internal precision for x,T. For (9,28) the scalar rule already gives a limiting η of ε/(√(p²+ε)+p) − √(A+B) ≈ 6.57125·10⁻¹¹. The estimate of 6·10⁻¹¹ is safe.

## Program for these inputs

I read the supplied program. Python-flint, NumPy and mpmath were unavailable, so I could not run it or test the installed semantics of any Arb method. The following checks assume the usual rigorous Arb enclosure, endpoint and definite comparison operations. The numerical replication below uses none of these packages.

* Inputs and maxima, lines 29–72, 119–130, 175–205 and 238–260. The constants are exact fractions, including the conversion from Hartree, and all divisions before conversion involve fractions where needed. The centroid, midpoint search and farthest squared distances use exact rational comparisons. The selected center in every case is the unique W/2. The ball maxima use `.max`, which encloses the maximum even with overlap. No Python ordering of overlapping balls decides the maximum. The projector normalizations, power of β in the moment integrals and factor 2 in the exponential weight match the setting. The p column used is longitudinal. The s determinant of h is about 210.859 and the signs are correct.
* Upper endpoints. For the two by two eigenvalue formula the true discriminant is nonnegative by similarity to a symmetric matrix. Taking an upper bound on its absolute value before the square root remains safe under cancellation, including a repeated eigenvalue. The diagonal and determinant tests require definite positivity. A nearly singular positive h may be rejected if precision is inadequate. The code assumes the symmetric one- and two-dimensional blocks of this model. It does not validate arbitrary replacement channel structures. Propagating upper endpoints through sums, the norms, and the split formula is justified by monotonicity. The square root of the Gram determinant in `lower` uses a ball directly, with no conversion to an upper endpoint. An undecidable sign there cannot prove an exclusion.
* Tail, lines 207–235 and 265–301. The volume cancels in B and divides the explicit sum exactly once. The extra requirements 2t < 1 and r₀²(K_p−M)² > 5 in the relevant routines are conservative restrictions. For example K_p = 5 satisfies Theorem 2′ for argon but fails this s guard. In that case the routine stops. It does not certify a smaller tail. The default value of `far` is 32. All test inequalities used for the record have ample separation.
* Counting. For N = floor((reach/u)²), the inclusive coordinate range is −isqrt(N) through isqrt(N). The two parity tests are necessary and sufficient. All included integer squares and sums are tiny for the supplied arrays, even with 32-bit integers. The bin count has length exactly N+1 because of the mask and minlength. Empty bins at the end are essential. Hence range(len(shell_counts(reach)),len(counts)) runs from N+1 through the far floor inclusive. The floor of a ball straddling an integer must enclose both integer possibilities, so unique_fmpz cannot select either in that case. A shell exactly on an irrational cutoff may require supplying the squared shell index by another method if the ball computation refuses it. None of the recorded counts is ambiguous. For example (25/u)² ≈ 1595.83397 and (26/u)² ≈ 1726.05402.
* Lower tests and tables, lines 306–399. Both cutoff branches are checked with a strict greater-than and both have the factor 16. range(8) prints 0 through 7 and range(9) tests 8 as well. Taylor rows include 12, the mesh includes 6, and the sphere search includes 40. The hard-coded 16 is correct only with BANDS = 4. For this record all requested cases are present. The output at 25 uses the maximum over all wedges. The program does not print the split failure at 24, which I checked separately.
* Decimal direction, lines 353–366. The absolute upper or lower endpoint is made an exact rational p/q. For nonzero p, the difference in decimal lengths is either floor(log₁₀(p/q)) or one higher. The exact power-of-ten comparison corrects it. The comment “or one less” at line 359 describes the possible corrected exponent, which is one less than the tentative value. Scaling, ceiling or floor, and the carry at 10^n are exact, including negative exponents. For example rounding 9.9999 up to four digits gives 1.000e+01. Zero is separate. The lower endpoint of an absolute value is appropriate here because the two exact lower expressions are nonnegative. The procedure rounds an enclosure endpoint, so it can lose a last digit on an exact decimal boundary in the conservative direction.
* Floats. The eigenvalue guess selects a rational level, then ball Cholesky must prove positive pivots for that level. Thus even a poor guess cannot cause an unchecked pass. CPU time is unrelated. No float enters the Taylor, cutoff, shell, lower or decimal calculations of the supplied run. Calling a helper with a Python float instead of the intended exact decimal fraction would be a different input. main sets 192 bits. Under the stated contracts I found no way for these entries to print an unsafe upper bound or a false positive pass.

## What the searches establish

A successful strict comparison certifies a pass. A false comparison may also mean overlapping intervals. Furthermore an upper bound on a norm exceeding the tolerance does not prove the norm exceeds it. Lines 386–391 begin at degree 4 and radius 18, and by themselves find only the first certified passes in those lists. The note has the right result. Its bare assertion of monotonicity and the search need the following details for a proof of the minimum for the formula.

Take y = (K_p−M)². Apart from positive constants B is a sum of y^(3/2) Φ_l(y) times 1+τ(y), since by = 3/2. The logarithmic derivative of each first factor is 3/(2y)+Φ_l′/Φ_l < 0 by exactly the Lemma 2 hypotheses. Also t = exp(−a²y/12) decreases, so τ decreases. The derivative conditions persist for larger y. Thus on its domain B decreases, and e increases with B at fixed degree. My two-sided intervals for the scalar formula give the following strict separations.

| d | preceding K_p | 16e there | first passing K_p | 16e there |
|---:|---:|---:|---:|---:|
| 8 | 26 | (1.2111,1.2112)e−8 | 27 | (9.3135,9.3137)e−9 |
| 9 | 25 | (8.1721,8.1722)e−8 | 26 | (7.779,7.780)e−9 |
| 10 | 25 | (8.1720,8.1721)e−8 | 26 | (7.770,7.771)e−9 |

These comparisons use the formula with the stated explicit image bounds. They exclude smaller admissible whole radii for that formula. Radii outside its domain are not certified by it. Lemma 3 covers every smaller degree independently of any search, including 0–3. Theorem 2′ at 25 proves feasibility for degree 8. No claim of optimality among all approximations follows.

## Numerical record

I used independent interval arithmetic with endpoints on the grid 10⁻⁸⁶. Integer floor and ceiling enclose products and reciprocals, and integer square root with the next grid point encloses square roots. For exp I used the correctly rounded decimal exponential at 110 significant digits on exact decimal endpoints, expanded by neighboring decimal numbers and an extra grid unit. For π I used 16 arctan(1/5) − 4 arctan(1/239) with 70 alternating terms each and the next-term bound. No intermediate comparison of displayed floating approximations was needed for the directed record checks.

For clarity, the independent moment calculation used q equal to the power in the columns and z equal to 1 or 1−2αr². Set

    v = (2q−1)!! (r²/2)^q z^(−q−3/2).

The three distinct s entries are v, v(2q+3)/(√15 z), v(2q+3)(2q+5)/(15z²). The longitudinal p entry is v(2q+1)/z with its own radius. These follow from one Gaussian coordinate moment and radial differentiation for the factors |x|². I added the weighted matrix times the image bound and evaluated the eigenvalues using the trace and determinant, with the identity in place of h for e_P. For shell counts I cubed the one-coordinate counting polynomial Σ_j t^{j²} separately for even and odd j, including signs, then added the coefficients. The largest coordinate needed through 32 is 51. I summed tails from the outside inward.

| K_p | 23.6 | 24 | 25 | 26 | 27 | 28 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|
| floor((K_p/u)²) | 1422 | 1470 | 1595 | 1726 | 1861 | 2001 | 2614 |
| Waves | 56,233 | 58,887 | 66,923 | 75,089 | 84,283 | 93,729 | 139,919 |

I checked 89 decimal entries against their last printed unit, including each repeated wedge value, both lower branches and the mesh. For each upper entry R with last place Δ the independent interval lies strictly between R−Δ and R. For lower entries it lies between R and R+Δ. Counts, the selected degrees and radii and the exclusion list agree. Here are the replicated upward ceilings for the common degree table.

| d at 32 | e | e_P | 16e |
|---:|---:|---:|---:|
| 4 | 1.223e−4 | 4.231e−6 | 1.956e−3 |
| 5 | 6.389e−6 | 2.212e−7 | 1.023e−4 |
| 6 | 3.075e−7 | 1.065e−8 | 4.920e−6 |
| 7 | 1.379e−8 | 4.771e−10 | 2.206e−7 |
| 8 | 5.807e−10 | 2.010e−11 | 9.290e−9 |
| 9 | 2.315e−11 | 8.011e−13 | 3.703e−10 |
| 10 | 8.777e−13 | 3.038e−14 | 1.405e−11 |
| 11 | 3.181e−14 | 1.101e−15 | 5.090e−13 |
| 12 | 1.107e−15 | 3.829e−17 | 1.771e−14 |

The six √B ceilings are 1.418e−5, 3.402e−7, 5.271e−9, 5.305e−11, 3.485e−13 and 4.237e−18. The image bound is about 4.22291456e−21. The norm of h is about 22.21024594. The record's 4.578 for p and 9.970e−9 for the degree 8 split pass are a little sharper than the note's 4.579 and 9.98e−9. The formula at (8,27) gives e ≈ 5.82099983e−10 and at (9,28) gives 16e ≈ 3.73797e−10. The unweighted norms and ‖h‖ must be used before display rounding to recover 22.41. Substituting the printed ceilings directly gives 22.43136 approximately.

For the curvature entry and mesh arithmetic only, I formed the Gram intervals via normalized Gaussian coordinate moments and applied interval triangular factorization to the two matrices. For a pair of radii r,s I used b = 1/r²+1/s²−4α for weighted entries, omitting 4α otherwise, common factor (2/(brs))^(3/2), and even moments (2j−1)!!/b^j in each coordinate. I bracketed the top value between 1.91244955760 and 1.91244955764 by definite pivot signs. The rational proposal 1.91244957 passes and rounds upward to the recorded 1.9124496. The displayed C₂ also suffices for the mesh table. This checks the number without reassessing Theorem 1. CPU seconds and the details of the original run cannot be inferred from the record.

## Necessity of more than 56,233 waves

The note labels the failure at 23.6 as a floating observation but then says a checker needs more waves. The sample is persuasive evidence only. Here is an independent certificate for the common centered spheres in this question.

Take k = W and let Q select the 10,690 rows with 1422 < N ≤ 1595. They are absent for every K_p ≤ 23.6, and also for any cutoff with the same retained sphere. For any approximant Ṽ with these rows zero,

    ‖V−Ṽ‖² ≥ ‖QV‖² = ‖Q P h (P∗P) h P∗ Q∗‖.

Here the star denotes adjoint. Let S be the continuum Gram matrix. Its s block has ones on the diagonal and t = √(3/5) off diagonal, and its p block is the identity. Lemma 1 applied to arbitrary linear combinations gives P∗P ≥ S−σS^α ≥ (1−10⁻¹⁶)S. Indeed λ_min(S) = 1−t > 0.225 and tr S^α < 26 by the moment formula at q = 0. Taking c = (−1,2,0,0,0)ᵀ, Cauchy–Schwarz gives S ≥ bbᵀ for b = Sc/√(cᵀSc). Its first two coordinates are (2t−1,2−t)/√(5−4t), the others zero.

Consequently a lower bound for the squared norm is (1−10⁻¹⁶)‖QPhb‖². To reproduce it, sum over common-parity triples in the indicated range with each coordinate from −40 through 40. For a triple (i,j,l) put z = r₀²u²(N+2i+j+5/4). Each summand before the 1−10⁻¹⁶ factor is

    (2√π r₀)³ exp(−z) / Ω · [(1, 2(3−z)/√15) h₀ (b₁,b₂)ᵀ]².

I grouped by 4N+8i+4j+5 and evaluated the positive sum in intervals. The square root after the factor is in (8.15339,8.15340)·10⁻¹⁰ Ry, already above ε. My full direct W value for d = 8 was 8.26428244·10⁻¹⁰. The scalar bound divided by this value is 139.12. This proves the need for a larger centered sphere for the specified error criterion even if the retained coefficients change. It does not impose a wave count on an arbitrary checker with another representation, a different set of omitted rows or a different error criterion. The smallest cutoff attaining the true uniform error target remains unknown here.

## Scope of the other claims

* The introductory phrase about Taylor polynomials of the potential should be read according to §3. The construction Taylor expands P and then forms a product of degree at most 2d. A literal degree d Taylor polynomial of V would be a different object. For example, at degree 1 the product generally contains a quadratic term P′hP′∗. The opening minimum-degree qualification and the distinction between the two sufficient cutoff formulas are justified with the proofs above.
* The three wedges give identical analytic error formulas here. The data at 32 and 27, the mesh loss at m = 2 (approximately 0.08978 Ry), and the 1.19 and 1.67 wave count ratios relative to 23.6 support the rounded statements. For (12,20) I obtain 1.16087862·10⁻⁶ at W, giving a ratio 111.80. The successive √B ratios for steps of two from 20 through 28 are about 41.67, 64.55, 99.36 and 152.24. The phrase “120 to 150” describing sample ratios is approximate since the very table includes 152. It is not a rigorous range.
* The curvature shorthand 1.9124 and 2.4715 in the sign discussion is nearest-decimal reporting only. Neither is a safe upper ceiling for the corresponding calculation. With the off-diagonal sign flipped I get about 2.471542502. Keep the full proved upward figure for the chosen signs. Likewise the curvature ratios to float samples do not establish exact optimality.
* The report of changing the last point count from 24 to 26 is arithmetically consistent with m = 6 in m+2d+2, giving about 8.33% with the other counts fixed. This assumes the quadrature convention of the unavailable general note. The cost, reference gap, estimated width and random samples cannot be certified from these files. I did not check other notes, the provenance of the model inputs, the earlier reading, the sample code, density convergence, or any actual band gap. Nothing here proves a gap or a runtime. The claimed bounds concern this specified model.

## Tests with changed inputs

I used a separate floating implementation of the upper formulas with the direct transform and Gram calculation described at the start. I crossed four (a,r₀,r₁) triples, four channel choices, four radii and eight degrees. The triples were (4.9,.33,.37), (5.4,.48,.54), (7,.51,.515), (7.1,.43,.61). The h choices in Ry were the given h and the following triples of s entries (11,12,22) with a common p diagonal.

| s entries | p diagonal |
|---|---:|
| (1, 1−10⁻¹², 1) | .01 |
| (1, −2+10⁻¹², 4) | 1 |
| (.0001, 0, .0001) | 10 |

The two small determinants are about 2·10⁻¹² and 4·10⁻¹². Radii were 6.7u, 8u, M+4.8/r₀ and M+7.25/r₀. Degrees were 0,1,3,4,6,7,8,9. I used the same u, M and ρ rules with each new a. The smallest r₀(K_p−M) was 2.1241, so the tests include a case where the program's extra s guard would refuse the paper bound. All met the paper hypotheses including the far tail test. I compared at O for every combination and at U or W alternating in degree-list order, starting with U. I truncated the direct calculation at M+10/r₀ and kept the analytic tail past 32 in the upper formula. These are stress tests in long double, with no rigorous truncation or floating error correction.

* No upper violation in 512 combinations or 1,024 point comparisons. The closest was W, (7,.51,.515), the p-dominant last h, K_p ≈ 15.21923, d = 1. I found 1.15878305 against 1.34552405, a ratio of 0.86121. For the nearly singular s choices the closest ratio was 0.79929, at O with (4.9,.33,.37), off-diagonal −2+10⁻¹², K_p ≈ 23.40333 and d = 1.
* No lower violation in the 512 O comparisons using the two branches of Lemma 3 with the changed parameters. The closest lower value was 2.10085280 against 3.54054591, ratio 0.59337, for (7.1,.43,.61), the original h, K_p ≈ 12.15220 and d = 0. The determinant test used the recurrence and the stable residual form. The numerical exclusion threshold for argon does not transfer to other inputs just from the lemma's proof.
* As a negative control I replaced the split upper bound by the kept contribution a alone. Then 224 of the 512 O values exceeded it. The blind (7,40) result also exceeds the claimed (8,25) upper bound by a factor of about 8.8. These checks could detect a missing tail or a degree mismatch. They cannot resolve close interval comparisons or replace the proofs.
