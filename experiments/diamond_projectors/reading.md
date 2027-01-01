# Independent samples

The first table gives the largest second derivative in Ry bohr². The second gives the operator norm of the error in Ry, with columns labelled by d and K_p. These are floating point calculations.

| k/u | unit direction | maximum |
|---|---|---:|
| 0.374087293 0.146426733 0.053703471 | -0.839008662 0.055892856 0.541239738 | 1.76653777965624 |
| 0.260547084 0.288256124 0.099393766 | 0.464242757 0.082036192 -0.881900633 | 1.76653778048474 |
| 0.977393166 0.826596749 0.009670187 | -0.443034415 0.699694579 -0.560489075 | 1.76653777754176 |
| 0.506588974 0.713837704 0.769446806 | -0.851778513 0.427645999 0.302642138 | 1.76653778051329 |
| 0.038748007 0.452823372 0.355144805 | -0.706336674 -0.705507799 0.057855412 | 1.76653777804031 |
| 0.192700886 0.528110414 0.009746512 | 0.047555368 0.767517693 -0.639261353 | 1.76653777760904 |

| k/u | 8,20 | 10,29 | 11,27 | 11,28 |
|---|---:|---:|---:|---:|
| 0 0 0 | 4.2763582822e-07 | 2.0048924468e-12 | 1.5448078189e-13 | 9.1159910837e-14 |
| 1 0 0 | 8.9531770624e-07 | 2.0049290212e-12 | 4.2345817403e-13 | 9.6652254209e-14 |
| 1 0.5 0 | 1.0316222947e-06 | 2.0048836846e-12 | 5.1514694610e-13 | 9.9821672729e-14 |
| 0.75 0.75 0 | 9.6258790298e-07 | 2.0048829894e-12 | 4.6363698537e-13 | 9.8111247993e-14 |
| 1 0.25 0.25 | 9.6421533077e-07 | 2.0049102381e-12 | 4.6812942898e-13 | 9.8110503868e-14 |
| 0.5 0.5 0.5 | 7.7595604297e-07 | 2.0049281696e-12 | 3.3803552403e-13 | 9.4396983830e-14 |
| 0.8 0.3 0.1 | 7.6333549624e-07 | 4.9909847435e-15 | 3.2135307157e-13 | 2.5722140261e-14 |
| 0.5 0.25 0 | 5.6276879523e-07 | 1.4436303988e-15 | 1.9876020183e-13 | 1.5540454513e-14 |

I saved both tables before reading on. One exception to the requested blind cutoff occurred when extracting the definition in section 3. The excerpt also showed the first line of Theorem 2 through the definitions of S and N². I saw no bound or program before computing these numbers.

I assumed the fcc reciprocal grid of integer triples of equal parity in units u, with W/u = (1,1/2,0). All six vertices in the first six error rows have distance √5 u/4 from the centre. For the first table I used MT19937 seeded with 5151, taking three draws divided by 2³² for k/u, then three rescaled to [−1,1) and normalized for the direction. Displayed inputs are rounded.

My C++ calculation uses long double, with |G+k|r₀ ≤ 12. I used the normalized amplitude √(32 π^(3/2) (r₀/a)³) exp(−r₀²|G+k|²/2) and the two real site factors √2 cos and √2 sin, ignoring a common row sign. I differentiated the amplitude twice analytically. For the error I computed E = P − P̃ directly. Inside the cutoff I summed terms d+1 through d+26 of exp(xt+yt²) at t = 1 times the centre amplitude. Here x = −r₀²(G+W/2)·δ, y = −r₀²|δ|²/2 and δ = k−W/2. The recurrence n c_n = x c_(n−1) + 2y c_(n−2) avoids subtracting nearly equal columns. Outside I used the exact amplitude. I accumulated inner products with compensated sums, used the triangular factor of the Gram matrix to express the columns in an orthonormal basis and used Jacobi rotations for the eigenvalues. The curvature uses P″P* + 2P′P′* + PP″* and takes the top eigenvalue including zero. The error uses PE* + EP* − EE* and takes the largest absolute eigenvalue. Both include h₀.

| Item | Verdict | Finding |
|---|---|---|
| 1. Lemma 1′ | SOUND | The phase is unimodular, and the congruence fixes the last sign. |
| 2. Theorem 1 | SOUND | The 12 by 12 enclosure works. The claim that the Gram matrix cannot be made real is false. |
| 3. Theorem 2 | SOUND | The cross term costs one extra spread. The omitted trace costs two columns. |
| 4. Theorem 2′ | SOUND | Pairing opposite waves and taking the norm of the block bounds both work. |
| 5. Section 4 | SOUND | Both translation lists work. The real columns require the common normalization from section 1. |
| 6. Program for the reported numbers | SOUND | The active code uses the diamond data. Some unused functions retain argon defaults. |
| 7. Record and tables | GAP | The upper bounds check out. Proving the first passing cutoff needs a lower check at its predecessor. The curvature samples are wrong as derivatives. |
| 8. Further claims | WRONG | Separate vertex levels do not suffice. There are also errors in the reference curvature and statements about phases. |

The numerical verdicts use an independent check. Neither python-flint nor mpmath nor NumPy was installed. I could not run the supplied programs. I used Python decimal intervals at 75 decimal digits instead of mpmath, and C++ long double for direct tests. Repeating the direct runs with cutoff 15 in place of 12 and series through d+43 in place of d+26 left the displayed numbers unchanged. The interval checks below concern bounds. The direct tests enclose nothing.

## 1. Lemma 1′

Put Δ = r_a − r_b and C(x) = ∫conj(f(y))g(y+x) dy. Its Fourier transform is conj(f̂) ĝ. Periodize C(x) exp(−ik·x) over the direct lattice and evaluate at Δ. Its Fourier coefficients are Ω⁻¹ Ĉ(G+k), so the exact sum on the right is

    Σ_R exp(−ik·(R+Δ)) C(R+Δ).

In particular dropping Δ from the phase would drop a common factor. The Schwartz hypothesis justifies the formula for every real k. Insert the two exponential weights in C, use |y|²+|y+D|² ≥ |D|²/2 and apply Cauchy-Schwarz after translation. This gives precisely the stated majorant, independent of k. For the same site only R = 0 contributes the unsuppressed inner product.

Write R = (a/2)n, with integer n of even sum. Then m = 2n ± (1,1,1) is odd in all coordinates and has sum 3 or 1 mod 4, respectively. The converse follows by solving for n. Zero is excluded. Three odd squares sum to 3 mod 8. For j = 0, exactly four sign patterns out of eight have the required residue. At higher j, put q = 8j+3. The first two signed odd coordinates each have at most √q+1 choices. The third square is determined. If possible, its two roots differ by 2 mod 4, so exactly one has the required sign. Also (√q+1)² ≤ 16j+8 since √(8j+3) ≤ 4j+2. This is a bound on multiplicity, with no need to assume a shell is populated.

The weight of shell j is exp(−3αa²/32)t^j. Summing 4 at zero, then 16j+8 by the geometric series and its derivative, gives the displayed formula. For a check I counted the residue-3 class through j = 40. The first ten counts starting at zero are 4, 12, 12, 16, 24, 12, 24, 36, 12, 28. Negation gives the other class. No count exceeded the bound.

## 2. Theorem 1

Let z = ξ·x. Include both the site phase and Ω⁻¹/² in each transformed moment Z_j. The Gaussian and its differentiated columns decay fast enough for differentiation in ℓ² locally uniformly in k. Thus P′ = −iZ₁ and P″ = −Z₂. In power order the matrix is

    M = h₀ [[ 0, 0,−1],
            [ 0, 2, 0],
            [−1, 0, 0]] ⊗ I₂.

This gives ZMZ* with both minus signs. For each site the integral for powers i,j is zero for odd i+j and μ_((i+j)/2) otherwise, where

    μ_j = (2j)! r₀^(2j) / (4^j j!).
    N(z^j p)² = μ_j (1−s)^(−j−3/2),    s = 2αr₀².

These follow from one-dimensional Gaussian moments and radial rescaling. The axis can be any unit vector because p is radial. The displaced sums only use lengths in their bounds, so the same boxes cover all directions without rotating the crystal into itself.

For the Hermitian Gram matrix X+iY, the real representation [[X,−Y],[Y,X]] preserves multiplication and sends adjoint to transpose. A unitary diagonalization becomes an orthogonal one with each eigenvalue repeated. The integral centres occur only in the same real block and same site. In **both** real and imaginary blocks the radius is √(μ_i μ_j) times the minimum over s = 8/32,…,31/32 of

    image bound at α = s/(2r₀²) times (1−s)^(−(i+j+3)/2).

Use σ for equal sites and σ′ for different sites, each replaced by its closed upper bound. A complex modulus bound controls each component separately. Allowing independent symmetric entries even where the imaginary diagonal must vanish only enlarges the set. Reordering by component, site, power gives the program's four copies of the small matrix above.

For any symmetric matrix in that box the first positive pivots give LLᵀ equal to that matrix. For the actual realified Z this makes ZL⁻ᵀ an isometry, in real coordinates. Consequently the nonzero spectrum is that of LᵀML away from zero. The second positive pivots prove C₂I − LᵀML positive definite. This is an upper bound on the quadratic form, with zero on the orthogonal complement. It does not bound the magnitude of negative curvature. Even the isolated atom has a negative eigenvalue −(1+√3)h₀r₀²/2.

I formed my own intervals using the moments above. I rounded each arithmetic endpoint out by one adjacent decimal after nearest rounding, used correctly rounded decimal sqrt and exp with the same padding, and bounded π by 16 atan(1/5) − 4 atan(1/239) with 64 terms and the next alternating term. I took minima of lower and upper endpoints separately. The different-site radii for 00, 01, 02, 11, 12, 22 were about (1.14825, 0.90088, 1.09560, 0.63254, 0.66734, 0.66072) times 10⁻⁷. Same-site radii were below 7.2e−22.

I applied the triangular recurrences directly to the intervals, then formed the signed matrix product by summing the three nonzero terms per block. The least lower pivot before square root exceeded 0.00430152 in the first test and 1.1087e−6 in the second at 1.76654291. At the published 1.7665430 the second minimum exceeded 1.3713e−6. Thus the stated C₂ holds independently of the program's eigenvalue guess. Failure of a smaller trial in interval arithmetic would not show that trial false.

## 3. Theorem 2

For m = d+1 put c = ρ^m/m!. The integral remainder for the complex exponential on the real line has modulus at most |κ·x|^m/m! because the exponential in the integral has modulus one. The function to which Poisson applies is the **actual** remainder times p, at frequency G+W/2, with the site phase outside. It is Schwartz. First extend the kept rows to all rows of this remainder. Then bound its ordinary and weighted norms after aligning the axis with κ. A pointwise majorant in x alone would not order the individual Fourier coefficients.

For a two-component vector v the two diagonal terms are bounded by c²(μ_m + σN_m²)‖v‖². The two conjugate cross terms together cost at most 2c²|v₁v₂|σ′N_m². Since 2|v₁v₂| ≤ ‖v‖² this yields A after multiplication by h₀. With separate weights, read the shorthand (σ+σ′)N_m² as σ(α₁)N_m(α₁)² + σ′(α₂)N_m(α₂)². Minimize whole products. The same argument for p with c = 1 gives P★², with fresh choices of α. I get s = 31/32 and 30/32 for p, versus 25/32 and 13/32 for m = 12. I get P★ ≈ 4.36413631397. The two corrections for p are about 1.795163e−22 and 1.148249e−7. The relative different-site spreads at d = 10, 11, 13 are about 0.22999643, 0.40506302, 1.01921322.

On omitted rows the squared norm is at most the trace, exactly 2h₀ Ω⁻¹ Σ Φ(|G+k|²) for that trace. Each site has the same squared amplitude and there is no cross term in a trace over column indices. Normalization gives Φ(y) = 8π^(3/2)r₀³ exp(−r₀²y). The logarithmic derivative after multiplying by exp(by) is b−r₀². All the argon conditions concerning polynomial factors can go. Keep K_p > k_max and b < r₀², as stated. For y ≥ y₀ use Φ(y₀) exp(by₀−by), extend the Gaussian sum to all rows and apply Poisson. The zero image gives Ω(π/b)^(3/2)/(2π)³ and the other images add a relative amount at most τ with t = exp(−a²/(8b)). I used the simplified expression

    B = 2h₀ (r₀/√b)³ exp(3/2−r₀²y₀) (1+τ).

Kept and omitted errors have orthogonal row supports, so the squared bound adds. Expanding the product difference as in the independent calculation gives δ(2P★+δ). At K_p = 28 I obtain B ≈ 2.7375882471e−25. The numerical comparisons are in item 7.

## 4. Theorem 2′

Set H(y) = 2h₀Φ(y)/Ω. For the pair ±G, both radii are at least |G|−k_max > 0 and one is at least |G| by the mean of their squares. H is decreasing everywhere on the relevant half-line. The pair costs at most H((|G|−k_max)²)+H(|G|²). Thus the sum uses half the multiplicity of each shell and the full two-site trace. Use K_p < |G| ≤ 36, then add B(36) once. The b test is needed only at 36, where it holds. This proves sufficiency of k_max < K_p < 36 for these parameters.

For the kept and omitted parts of a unit vector, take their two norms as a real unit vector. The absolute quadratic form is bounded by its quadratic form for the matrix with diagonal √A(2P★+√A), T and off-diagonal P★√T. This follows by expanding the kept block and using the exact P on the two other blocks. The symmetric majorant has nonnegative entries and its larger eigenvalue dominates in modulus. The quadratic formula gives exactly the argon expression.

I counted waves by adding the cubes of the even and odd one-dimensional series Σ_i X^(i²), counting both signs and zero once where applicable. Truncation at exponent 1491 suffices since 38² ≤ 1491 < 39². There are 60,375 waves through 36 and B(36) ≈ 6.65728906e−45.

| K_p | floor((K_p/u)²) | waves kept | nonempty shells to 36 after cutoff | waves in sum | T approximately |
|---|---:|---:|---:|---:|---:|
| 26 | 777 | 22,659 | 239 | 37,716 | 1.65977220e−23 |
| 27 | 838 | 25,509 | 218 | 34,866 | 1.26831676e−25 |
| 28 | 902 | 28,475 | 197 | 31,900 | 9.05234137e−28 |
| 29 | 967 | 31,283 | 176 | 29,092 | 8.89512532e−30 |

## 5. All k and symmetry

For k = k′+G₀, row G is row G+G₀ at k′ multiplied on site a by exp(+iG₀·r_a). Apply this also to the transported polynomial. The right unitary commutes with h. Row shift is unitary and the cutoff therefore moves to |G+G₀| ≤ K_p. A fixed sphere would omit the zero-momentum amplitude at k = −G outside it. Within the zone apply the signed permutation to centre and rows together. Orthogonality preserves both the sphere and Taylor degree. The site permutation and the common row character give the same conjugation for both potentials. Either transported piece works on a shared face.

In units a/8 the direct lattice consists of multiples of 4 in each coordinate with sum divisible by 8. Signed permutations preserve it and the reciprocal parity condition. At the bond centre let b = (1,1,1). The image of b has q negative signs. Match it to b for even q and −b for odd q. The difference t is zero or has two entries both 2 or both −2 and one zero. The other atom gives −t, equivalent because 2t belongs to the lattice. Opposite representatives here are equivalent modulo the fcc lattice. At a site use 0, 2b. For even q the image of 2b differs from 2b by a lattice vector. For odd q it differs from −2b by one, so swap sites and take t = −2b. Then 2t fails the sum test. For instance G/u = ±(1,1,1) gives the two imaginary fourth roots. In general χ² = 1 for every G exactly when 2t is in the direct lattice by duality.

I checked both matchings for every signed permutation by dotting the displacement differences with the reciprocal generators (1,1,−1), (1,−1,1), (−1,1,1) modulo 8. Each operation had one matching. For the bond I found 12 zero translations and six each of the six listed nonzero representatives modulo a, all 48 giving signs. At a site I found 24 zero and 24 with (6,6,6) modulo 8, only the first 24 giving signs. These are the record's lists. The hypothesis about using the same character for v and s remains conditional.

With θ = G·r₁, take (P₁+P₂)/√2 and i(P₁−P₂)/√2. They are √(2/Ω) F(G+k) times cos θ and sin θ. Their product gives the displayed real kernel. The transformation is constant, unitary and applicable to the Taylor columns too. Section 4 suppresses Ω⁻¹/² in its last sentence. If read literally with the defined F, those columns give Ω times the potential. The normalized version proves the intended claim.

## 6. The two programs

I traced the code from diamond main through tables. The following conclusions concern that path and the advertised bounds under the usual python-flint enclosure semantics.

* The file loader executes a fresh copy. The argon main guard is false. The diamond file replaces A by the exact decimal ratio, CHANNELS by one s channel with H/2 in Hartree and BANDS by 4. Two q4 sites give eight electrons and four spin pairs. H itself is 19.04568358 Ry. The main calculations use R and H directly. There is no surviving p contribution. The README excerpt supports one s and zero p projectors under its stated sign convention.
* The new moment calls the generic normalized projector at l = i = m = 0 with R. The coefficient simplifies to π^(−3/4)R^(−3/2). The inverse squared width in inner is 1/R²−2α. Its Gamma factors give the moments in item 2. The old module-level ALPHA **is** still the argon value. No active calculation calls images() or uses that ALPHA. The fresh spread functions take the 24 rational weights separately for each pair and type of image.
* Diamond supplies its own gram, curvature, top_level and density. It rebinds g.norm2, g.tail and g.shell_tail. The inherited error, worst, near_part, split and room resolve those names at call time. The dimension 12 comes from 2 components times 2 atoms times 3 powers. The loop over four blocks and TERMS uses the right order. The scalar norm bound already includes the cross term, so only the traces get ATOMS as a multiplier. The unweighted path removes h₀. The factor 16 hardcoded in parts of tables equals 4 BANDS here. The target is passed explicitly to room.
* The cache is installed on shell_counts after replacing A, without a prior call. Its key lacks A, so changing the lattice later in the same copy would require clearing it. The loaded unit, omega, farthest, centre, chord and points use the live A where needed and the dimensionless fcc wedges. The midpoint W/2 uniquely attains the half-diameter because of O and W. The other four vertices are on its sphere. The inherited 32 is superseded by the new shell_tail default 36.
* An unused trap is g.scalar(..., rows=tail). Python bound that default to the old tail when defining scalar. It still uses the argon density polynomial and single-site logic if called without rows. Use rows=g.tail explicitly or change the default to a dynamic lookup. The reported scalar allowance goes through room, which calls the live tail directly. The old g.curvature, lower, omitted, tables, small_enough and old default target are likewise unsuitable as a diamond interface. None supplies a reported value. Importing the old file can set a process-wide OPENBLAS_NUM_THREADS default even though it leaves the original module's functions alone.
* The floor followed by unique_fmpz requires a unique shell limit. For integers 2 through 36 I found the closest squared cutoff to an integer still over 0.01524 away, at 22. The integer meshgrid has side index at most 38 in magnitude, squared sum at most 4332, and 77³ entries at most. Parity filtering, bincount, conversion to Python integers and minlength including empty shells work. The first shell index is floor((K_p/u)²)+1. There is no floating norm comparison for membership.
* Fractions are made from strings or integers. Divisions in the analytic formulas already have a fraction or ball operand. The maxima over vertices are rational, and ball min and max enclose extrema even with ties. The extra test 2t < 1 in shells is stricter than needed and passes here. Tests of positive pivots, integrability, radii, decay and T < ε require a definite comparison or stop, with retries for the curvature level. The float eigenvalue of the symmetrized midpoint proposes a rational level. The old routine checks its midpoint trial and the new routine checks the **full** intervals after adding 2^step/10⁸, steps 0 through 19. Only the latter check proves the final claim. CPU time has no role. No unverified floating approximation enters a bound.
* abs_upper is safe for the nonnegative quantities here. digits converts a dyadic endpoint to an exact rational and uses integer ceiling for upper bounds and floor of abs_lower for room. The latter would be dangerous for a strictly negative room. Both rooms here are strictly positive as checked below. I would assert positivity before formatting. Similarly passes returns true only for a strict verified pass. False can include an undecided comparison. The search from 18 alone does not prove minimality. The record reports upper endpoints even at failed cutoffs. Item 7 supplies the missing checks.

## 7. Record, note and independent numbers

I checked the analytic numeric fields against the JSON using upward decimal rounding to its displayed precision, downward for the two rooms. For C₂ I checked the published threshold directly and also the smaller rational level in item 2. The latter rounds up to 1.7665430 at eight significant digits. I checked the integer fields by counts and the translation lists by enumeration. All checked fields agreed. I did not compare CPU time. The proof tables in the note are safe coarsenings. In particular a ≈ 6.7402940385764, u ≈ 0.932182672035, k_max ≈ 1.04221191106 and ρ ≈ 0.52110595553.

For the mesh, the seven nonempty edge subset sums in each wedge have maximum squared length 5u²/4. The weighted variance equals the sum over unordered vertex pairs of t_i t_j times squared distance. The weights sum to at most 3/8 on four vertices. This suffices for the stated L. Counting barycentric grid points in three tetrahedra and removing the two shared faces gives the listed formula, with the shared edge counted once. At m = 1 through 8 I obtain 6, 18, 40, 75, 126, 196, 288, 405 points and 3m³ cells. The loss from the published C₂ is 0.767107566315/m² approximately. All eight upper roundings hold.

At K_p = 36 the independent formula values follow. Numbers in my comparison tables are approximate.

| d | e | 16e |
|---|---:|---:|
| 6 | 6.257696e−7 | 1.001231e−5 |
| 7 | 3.425248e−8 | 5.480396e−7 |
| 8 | 1.788673e−9 | 2.861877e−8 |
| 9 | 9.003116e−11 | 1.440499e−9 |
| 10 | 4.411433e−12 | 7.058293e−11 |
| 11 | 2.114621e−13 | 3.383394e−12 |
| 12 | 9.934180e−15 | 1.589469e−13 |
| 13 | 4.557269e−16 | 7.291630e−15 |

I also checked e_P = √((A+B)/h₀), all eight relative image spreads and all six √B entries at 20 through 30 in steps of two. The near-boundary 0.23 at d = 10 really is above the computed spread.

**First passing integer.** The program does not output a lower bound for the preceding formula. An upper bound above the threshold proves no failure of the exact formula. I checked both endpoints independently, starting at 6 for Theorem 2 and 2 for Theorem 2′. These are the first integers in their respective domains. Each last column below is a conservative **lower** bound from my intervals.

| d | rule | K_p | 16e at K_p, approximately | 16e at K_p−1 exceeds |
|---|---|---:|---:|---:|
| 10 | 2 | 29 | 7.0841324e−11 | 1.01592e−10 |
| 11 | 2 | 28 | 7.3147154e−11 | 8.03309e−10 |
| 12 | 2 | 28 | 7.3069036e−11 | 8.03302e−10 |
| 10 | 2′ | 27 | 7.8464140e−11 | 3.21946e−10 |
| 11 | 2′ | 27 | 2.6616674e−11 | 2.86170e−10 |
| 12 | 2′ | 27 | 2.4947102e−11 | 2.84553e−10 |

For fixed weight choices or their specified minima, A and P★ are independent of cutoff. The logarithmic derivative of y₀^(3/2) exp(−r₀²y₀) is b−r₀² < 0 and τ decreases. The shell sum T cannot increase on removing shells, and the larger eigenvalue of the nonnegative block majorant is nondecreasing in T by testing nonnegative vectors. Thus earlier cutoffs cannot rescue either formula. This establishes the claimed minima for these evaluated formulas only.

**Rounding at (11,28).** Let ε = 6.25e−12 and q(z) = z/(√(P★²+z)+P★). The scalar room is q(ε)−√(A+B). In the block rule the omitted rows must stay zero. The determinant test for εI minus the two by two majorant gives T < ε and a kept diagonal below z = ε−P★²T/(ε−T). The room is q(z)−√A. My results were 1.92283509683e−13 and 6.91520490640e−13. Even at the record's downward roundings, 16e is below 9.99884e−11 and 9.99972e−11 respectively. The smaller printed allowances are safe for the target. They do not preserve the smaller unrounded-error numbers. They cover a uniform weighted polynomial difference only. No actual rounded coefficients, floating evaluation, h rounding or final matrix multiplication were certified.

**Against the blind samples.** These ratios use the largest error in each column of my first tables.

| d, K_p | Theorem 2 | Theorem 2′ | ratio 2 | ratio 2′ |
|---|---:|---:|---:|---:|
| 8,20 | 6.73824568e−5 | 2.84692581e−6 | 65.32 | 2.760 |
| 10,29 | 4.42758274e−12 | 4.41147128e−12 | 2.208 | 2.200 |
| 11,27 | 5.02068666e−11 | 1.66354211e−12 | 97.46 | 3.229 |
| 11,28 | 4.57169711e−12 | 2.74312959e−13 | 45.80 | 2.748 |

The note's 9.1e−14 at (11,28) agrees with O to its precision. W gives 9.98217e−14. The quoted ratios depend on which equally distant corner was sampled. At (11,22) I also get 2.47995e−8 at W against bounds 1.93199e−6 and 7.28213e−8. As a check on the Taylor-only ratios, with cutoff 36 at X I get about 3.19612e−7, 8.82708e−10, 2.00493e−12, 9.06652e−14 for degrees 6, 8, 10, 11. The reported ratios 1.96, 2.03, 2.20, 2.33 are consistent. Different sample maxima do not contradict the bounds.

**Curvature samples.** The ratio to my largest is about 1.00000295. But 1.76653769 to 1.76653770 cannot be the maxima over f of the exact derivatives, even for other k and directions. Take f = Z₁,a / ‖Z₁,a‖ on one site. Its squared denominator exceeds 0.046 and differs from r₀²/2 by less than 3e−22. Keep just this site's positive term. The inner products of this unnormalized column with powers 0 and 2 on its own site are each below 8e−22 in modulus by parity and the image bound. On the other site both are below 1.1e−7 by item 2. Thus the maximum is at least

    2h₀ [r₀²/2 − 3e−22 − ((8e−22)² + (1.1e−7)²)/0.046] > 1.76653777015.

At k = 0 along a coordinate axis I get 1.766537780961032 directly. A finite difference or a restriction of the waves could give lower values. I cannot identify the source of the discrepancy from the supplied files. The curvature sample range should be qualified with the actual approximation used. The ratio of the P norm-squared bound to the zero-point value is about 1 + 1.144e−7, consistent with the reported precision.

## 8. Claims that need correction or qualification

**The mesh implication is wrong.** Lemma 6′ requires one subspace of codimension at most four per cell on which **all** the vertex forms are large. Knowing a fifth level at each vertex allows a different subspace at every vertex. The argument in the diamond margin paragraph silently interchanges these quantifiers.

Here is a counterexample to that inference even with the stated kinetic term, diamond nonlocal operator and m = 1. It uses an artificial bounded diagonal v as allowed in the form argument of general section 3. It is a local test of the lemma, without any assumption of a physical or symmetric density. Write x = k₁/u. Give three spectator rows G/u = 0, (0,2,0), (0,−2,0) the value v_G = −100. On G/u = (±100,0,0) set v_G = −10000u² ∓ 50u². On all remaining rows set v_G = 100. Before adding the positive nonlocal term the two special energies are

    |k|² ± 200u²(x−1/4).

At every one of the six vertices |x−1/4| ≥ 1/4. At most four rows can lie below 50u² > 43.44, so the fifth level remains above 43.44 after adding the nonlocal term. Take β = 20. The margin exceeds 23, far above the loss. But at k/u = (1/4,0,0) on OX the five special and spectator rows span a space on which the form per unit norm is at most u²/16 + P★² < 20. The fifth level is below β there. This refutes the inference from the vertex numbers alone.

The repair is to prove a common restriction for each cell, for example by the common T test of general Lemma 7. Define μ from those restricted form lower bounds over cell-vertex incidences. Then μ ≥ (1+C₂/2)L suffices for the non-strict conclusion, with strict inequality giving slack. Even with this repair μ can depend on m. The displayed thresholds are sufficient rounded budgets for that test. The least m for a fixed budget need not be the least usable mesh. A floating gap estimate alone cannot rule out 18 points or establish that 40 suffice. The size of L itself is valid.

**The isolated curvature number is wrong.** With no images the odd subspace gives h₀r₀² and the two even eigenvalues are h₀r₀²(−1±√3)/2 by the three moments. The maximum is exactly 1.766537770164001713556678 for these decimals, not the printed 1.76653773…. The difference from the printed certificate is about 5.229836e−6. The quoted 5.2e−6 is reasonable as a rounded difference of bounds. It includes enclosure and rounding losses and does not measure the physical effect of adding the second site.

**A real Gram matrix is possible.** In the original site basis entries can be complex. Apply the constant site mix of item 5 to each power, then multiply the odd-power columns by i. Fourier transforms of the even moments are real and those of the odd moments purely imaginary. Every resulting column is real, and M is unchanged since it couples equal parities and is scalar on the sites. This directly contradicts “cannot be made real” and leaves the 12-dimensional proof valid. The missing normalization in section 4 should also be restored.

**The phase comparison is only a sample observation.** Expanding exp(−ik·r_a) as well can change the error. It cannot give a strictly larger error everywhere. At k/u = (3/4,0,0) the displacement from W/2 is perpendicular to both sites. Along that segment the extra factor is constant, so the two Taylor potentials coincide at every degree there. At degree zero they agree everywhere. The stated cancellation for exact columns is valid.

**Image size and altered tests.** At k = 0, completing the square gives the exact overlap exp(−|D|²/(4r₀²)) for each displacement. The four nearest contribute 4.27210744e−10 approximately. This is the leading term only. For example the next twelve add a strictly positive amount smaller by the relative factor 3 exp(−a²/(8r₀²)). The same-site images are positive too. Omitting the cross spread in the norm bound thus fails already at zero. Co-locating both sites doubles the one-site potential and its curvature. It does not double the original two-site values exactly. A sample test with a wrong phase depends on which phase is changed, since a constant column phase alone cancels. Whether a curvature test catches omission of cross terms depends on the slack used. At zero the direct value exceeds the isolated value by about 1.08e−8, detectable against a sufficiently tight one-site comparison. A loose threshold may miss it.

The method extends to more sites with their own displacement sums and a bound on the whole site matrix. For example, summing the pair estimates with 2|v_a v_b| ≤ |v_a|²+|v_b|² gives the maximum row sum of spreads. The specific diamond count and single extra spread apply to this pair. At (10,28) the scalar rule gives 16e ≈ 1.01592e−10 and fails, whereas the block rule passes. “d = 10 passes too” must be read with its rule and cutoff. No conclusion about the true minimum degree or sphere follows.

### Stress tests with other constants

I kept h₀ fixed and recomputed the grid, amplitudes, moments, image bounds, shells and radii at each parameter pair. For each I used the six vertices and six more wedge points. For the latter I sorted three uniform draws in decreasing order and divided by the larger of 1 and their sum divided by 1.5. I drew a normalized direction as in the first table for each point. I restarted MT19937 with seed 711 for each parameter pair, taking the direction draws after any point draws. Every point was tested at (1,12), (3,22), (8,20), (11,28). Each script took well under a minute.

For the curvature comparison I tried the same interval boxes with levels h₀r₀² + 2^j/10⁸, j = 0,…,39. This is my own search. The supplied program adds to a rounded midpoint level and stops after j = 19. I also tested all 120 derivatives against the independent norm estimate

    2Q₁ + 2√(Q₀Q₂),    Q_i = h₀ [μ_i + same-site spread + different-site spread]

for moment i, which follows directly from the three terms of V″. The last six rows below use this looser estimate because the **first** interval factorization failed there. That failure gives no counterexample to the theorem.

| a | r₀ | largest direct curvature | bound used, approximately | method |
|---|---:|---:|---:|---|
| 6 | 0.30455321 | 1.76653876 | 1.76686545 | Cholesky j = 15 |
| 5.5 | 0.30455321 | 1.76655267 | 1.77178065 | Cholesky j = 19 |
| 5 | 0.30455321 | 1.76670867 | 1.80848081 | Cholesky j = 22 |
| 4.5 | 0.30455321 | 1.76801918 | 4.45089233 | Cholesky j = 28 |
| 4 | 0.30455321 | 1.77637247 | 6.46810 | norms |
| 3.5 | 0.30455321 | 1.81525637 | 9.57555 | norms |
| 3 | 0.30455321 | 1.94780145 | 16.7841 | norms |
| 6.7402940385764 | 0.85 | 18.01143 | 413.544 | norms |
| 6.7402940385764 | 1 | 28.19459 | 1597.90 | norms |
| 6.7402940385764 | 1.25 | 54.38425 | 9607.15 | norms |

The nearest four overlaps at zero grew from about 5.02e−8 in the first row to 1.02362 in the last. Thus the different-site terms mattered. All 48 comparisons with successful interval Cholesky passed. The closest bound/direct ratio was 1.000184934, at O in the first row. All 120 norm comparisons also passed.

There were **480 direct error cases**, each tested against both formulas, with no violation. The closest Theorem 2 ratio was 1.5657013 at a = 6, r₀ = 0.30455321, X, (3,22), with 0.004126309 against 0.002635438. The closest Theorem 2′ ratio was 1.3565328 at a = 5.5, the same radius, W, (1,12), with 0.68207858 against 0.50281024. The large-radius estimates can be very loose. At r₀ = 1.25 even the smallest s in the program gives an image decay parameter much closer to one than in the original problem.

### Limits of this reading

I checked the formulas and the supplied code by inspection and independent calculation. I could not check the installed behavior of FLINT, reproduce the original run or inspect the cited sample program, its output or the deliberate-error tests. The stated GTH data, sign convention and unit conversion are inputs here. I did not verify them against external tables. I used only section 3 of the general note. I did not check its quoted floating gap, any density, the symmetry of v or s in a certificate, or a gap for diamond.
