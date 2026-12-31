# Independent spectrum first

I read the notes and inspected the supplied archive before opening GAP.md or any gap Python file. I saw the archive headers and some leading bytes including those of the stored levels. I used only rho and its cutoff for the spectrum. I wrote and ran my own C++ double precision program. NumPy, SciPy, python-flint and mpmath were all missing. I used my own arithmetic below where intervals were needed.

Here k is Cartesian in units u = 2π/10.04. The cut is on |G|² alone, 36 and 60 Ry, giving 941 and 1989 waves. The last two columns are high minus low. All energies are Ry. These are numerical checks only.

|k|4 at 36|5 at 36|4 at 60|5 at 60|Δ4|Δ5|
|---|---:|---:|---:|---:|---:|---:|
|Γ (0,0,0)|0.517550393|0.776975289|0.512050986|0.774367420|-0.005499408|-0.002607869|
|X (1,0,0)|0.460985197|0.964208439|0.456171497|0.962502287|-0.004813700|-0.001706152|
|L (.5,.5,.5)|0.499942305|1.008020843|0.494667197|1.005265796|-0.005275108|-0.002755048|
|W (1,.5,0)|0.446772546|1.066251508|0.442315652|1.064190078|-0.004456895|-0.002061430|
|(.22,.13,.04)|0.514320568|0.844269437|0.508861464|0.841478749|-0.005459103|-0.002790688|
|(.39,.28,.17)|0.506411326|0.954456839|0.501053562|0.951950322|-0.005357764|-0.002506518|
|(.56,.35,.12)|0.494765276|1.031135817|0.489569107|1.028872700|-0.005196169|-0.002263116|
|(.77,.39,.26)|0.482660030|1.086002744|0.477612735|1.084116595|-0.005047295|-0.001886149|
|(.91,.31,.09)|0.460467946|1.033113566|0.455724799|1.031318302|-0.004743147|-0.001795265|

I enumerated equal-parity triples. For a difference u(i,j,l) I used indices ((j+l)/2,(l+i)/2,(i+j)/2) modulo 54 and averaged over signed permutations. With t the squared length of the difference and Ω = a³/4 I used zero at t = 0 and otherwise

    (2/Ω)[4πρ/t − (32π/t + 7.1(√(2π) 0.4)³) exp(−0.08t)].

ρ vanishes beyond 21. For q = G+k let F(r) = (2√π r)^(3/2) exp(−r²q²/2)/√Ω. My two s columns are F and 2(3−r²q²)F/√15 at r_s, from a Gaussian and its negative Fourier Laplacian. The three p columns are √2 r q_i F at r_p after dropping the common phase. I used twice the given h, including the negative off-diagonal, and added q² on the diagonal. I applied the dense matrix to blocks of eight trial vectors, diagonalised projected matrices by Jacobi rotations, expanded by residuals divided by q²+0.6 and restarted at 44 or more vectors. I required the first five Ritz residual norms below 10⁻⁹. This is no proof of ordering or of convergence in the infinite basis. I wrote this part first.

## Findings

|Item|Verdict|Reason|
|---|---|---|
|1. Full matrix|SOUND|Test the shifted full block. Elimination then gives the required W.|
|2. Smaller c|SOUND|It subtracts an additional positive semidefinite matrix.|
|3. Leakage E|SOUND|The integer table squares the whole dyadic convolution before compression.|
|4. Residual test|SOUND|A full residual certifies the symmetric target even if the guess is poor.|
|5. Matrix radii|GAP|The applications work with the arithmetic conditions below. The general claim about up is WRONG.|
|6. b|SOUND|The triangle bound is attained in norm here.|
|7. τ|SOUND|It includes all local coefficients and the error relative to the specified symmetric density.|
|8. Local tail|SOUND|The shell count is loose by a factor about 193 in the sum.|
|9. Infinite Q projector|SOUND|Subtract the kept Gram matrix after the same change of columns.|
|10. Positive h|SOUND|All pivots are strictly positive.|
|11. X_Q|SOUND|Both the finite minimum and the bound outside the enumeration have the correct units.|
|12. Stars|SOUND|The sphere is complete and the representative is unambiguous for the supplied file.|
|13. Zone|SOUND|Translations and signed permutations suffice and preserve the spectrum.|
|14. Tiling|SOUND|The facet test proves coverage for these half-spaces.|
|15. L|SOUND|The variance identity gives the factor 3/8.|
|Lemma 7 and cell 0|SOUND|The same frame is used four times. My smallest W level is 0.02025524.|
|State reuse|WRONG|A matching row is accepted on trust. Even an impossible claim can pass.|
|Cell selection|SOUND|A proper subset cannot produce the zone verdict.|
|Density identity|WRONG|The file is read twice. The hash need not identify the array used.|
|GAP.md as a certificate|GAP|It needs a trusted run history or a fresh run, stable input and more explicit arithmetic assumptions.|
|Independent zone check|SOUND|All 96 corner tests passed using the alternative calculation below.|

**Bottom line.** I find no wrong sign, missing tail or lost cell in the fresh calculation for the given bytes. The mathematical lower bound survives. I would reject an unaudited resumed verdict as evidence for a certified energy. A second issue concerns which bytes a run certifies. Neither issue requires small eigenvalue margins to do harm.

I use SOUND for the actual argument and its use here. GAP means that I supply an extra argument or hypothesis. WRONG identifies a false assertion or a way to accept a false result. All references to line numbers are to the supplied copies. I inspected the invoked parts of bounds.py and used the two notes as permitted. My initial spectrum used an orbit average. All subsequent certificate calculations use the actual rounded representative rule. I did not run the NumPy, SciPy or Arb routines. The paths of the bounds import, the source digest and the default density all need attention in this copy. I used the given paths directly in my tests. Reported digits of real quantities below are approximations unless indicated as inequalities or exact values.

## 1. One matrix — SOUND

In gap_lemma7.py 5–11 and 82–99 the subtracted matrix is s times the projection on J. Restrict the strict inequality to I. This proves A positive and invertible on the finite space. Evaluate it on (y,−A⁻¹By). The result is y⁎(F_JJ−B⁎A⁻¹B−s)y > 0 for y nonzero. Taking X=A⁻¹B in the note cancels the residual and gives exactly this Schur complement before subtraction of s. A lower bound returned by positive also holds on I. The field `a >=` is that bound, which can be much smaller than s. The empty I case needs no elimination.

I checked the distinction on F with rows (2,1),(1,1), J first. Its Schur level is 1 and its lowest full level is 0.381966. Subtracting 0.9 on J passes, subtracting it everywhere fails. Lines 94–96 do the former. The unverified Schur solve proposes T and s only. The 0.99 factor and binary32 conversion cannot certify anything by themselves.

## 2. Lowering c — SOUND

For 0 < c' ≤ c the change is −(1/c'−1/c)E on the **whole** finite space. E is a Gram matrix. This argument would be unsafe if one changed the off-diagonal block alone. Lines 35–36 and 52–54 take −above(−c), demand strict positivity and multiply by the ball −1/arb(c'). At Γ I get c about 9.63334. The zero-wave diagonal of E is about 0.00005502013. Halving c subtracts a further 0.00000571 on that entry. Reversing the sign increases the Schur level in the test below.

## 3. All paths through Q — SOUND

Write D for the projection on the finite block. Then Dv²D−(DvD)² = Dv(1−D)vD. The intermediate index is unrestricted in the first product. This is for the rounded finite-support v, which is still an infinite matrix. The exact local tail is dealt with separately by Weyl. No projector belongs in E after the splitting inequality.

I checked gap_model.py 81–94, 187–202, gap.py 52–68, 94–99 and gap_lemma7.py 39–42. Box.index is an injective mixed-radix index on its checked cube. The box in squares includes g−m for every supported m. Zero fill is correct outside the support. The signed low limb is in [−2²⁰,2²⁰−1]. Reconstruction is tested. Four integer dot products suffice. The guard bounds every partial sum by the number of terms times the largest absolute limb squared. Conversion to Python integers precedes adding the two cross products and shifting by 21 and 42. Here the largest limb was 1,046,009 and that guard quantity was 43,324,456,787,523,357 < 2⁶³. I got these whole-square numerators by direct arbitrary precision multiplication, denominator 2⁸⁰.

|Difference|Numerator|
|---|---:|
|(0,0,0)|4351630018029848574718384|
|(1,1,1)|3769128751612952827485746|
|(20,0,0)|1202293094805059835756|
|(24,4,2)|42589149069617154372|

The table radius in lattice units exceeds twice the longest retained length. Preserving a larger previous table is safe. Star reuse follows from a bijection on summation indices. The v table contains all needed differences, even if some coefficients beyond its cube have been discarded there. The square uses the original full support. A missing v² entry is NaN and fails. The scalar conversion error bound for v² is multiplied by the block dimension n, the square root of the number of entries. The compressed square is then subtracted with its own radius.

In cell 0 I also summed v_(g−q) v_(q−g') by iterating supported differences and skipping q in the block. For g=g'=0 this gave 0.000055020131665, versus 0.000055020131317 by double subtraction. One J,I entry gave 0.00047310469596 versus 0.00047310469576. Substituting the square after compression for the first product gives zero in both tests.

## 4. Positive from a residual — SOUND

For a symmetric member S of the enclosure and any finite real L, the quadratic form on a unit vector is at least shift − ‖S−shift I−LLᵀ‖_F. No condition on the triangular solve is needed. gap_floats.py 100–117 uses both halves of the residual and adds the Mat radius. The shift in the guess need not be subtracted accurately. Its occurrence in the residual is protected. Tril just chooses the exact L used in the test.

If the subtraction shift−rest is positive, multiplying by 1−2⁻⁴⁰ pays for both last roundings. In this call rest is at least TINY and in fact the norm has a much larger floor. For close positive operands the subtraction is exact by Sterbenz, and even one ulp of rest here is normal. For well separated operands ordinary relative bounds suffice. Nonpositive results cannot round to a strictly positive result. As a check, perturb just the upper entry of the identity by 0.01. A lower-triangle factorisation can miss this entirely, but a full residual against the identity costs 0.01. No assumption of bitwise symmetry of the products occurs in this inference.

## 5. One Frobenius radius — GAP in the justification, WRONG as a general specification of up

Write U = 2⁻⁵³, TINY = 2⁻⁹⁰⁰ and SAFE = 1+2⁻⁴⁰. The statement in gap_floats.py 21–26 fails even with two operations. Compute sqrt(x·x) with x = 2⁻⁶⁰⁰. The product rounds to zero. I ran the supplied up on this result and got 1.18305·10⁻²⁷¹ versus the required 2.40992·10⁻¹⁸¹. Division can amplify underflow too. Also, a count of operations in a program with reused intermediate results need not bound error multiplicity. The comment that fsum is correctly rounded should be weakened to an explicit accuracy assumption. The following narrower proof suffices for these calls.

* Use binary64 round to nearest, gradual underflow, ordinary correctly rounded arithmetic including square roots, conventional dot products as specified, reliable nextafter and conversion of finite doubles exactly into Arb. Require that math.fsum of the nonnegative radii underestimates by at most a few ulps, for example relative error ≤ 8U on normal sums. CPython's compensated partial sums are intended for this accuracy. Alternatively use an outward sum of exact float fractions or inflate an ordinary sum by its length-dependent gamma. Assume ordinary array indexing, integer arithmetic within range and no silent precision changes. These details matter beyond the short list in GAP.md.
* For a dot of length K each term goes through at most K roundings. Multiplying the relative factors gives error ≤ γ_K times the absolute product sum, γ_K=KU/(1−KU). For gradual underflow charge half a minimum subnormal per rounded operation and propagate it. Pure addition of binary floats with a subnormal result is exact. At most K products or fused steps incur such an absolute error and amplification is below 1.02 for KU ≤ 0.01. Thus K·2⁻¹⁰⁷⁴ suffices. All sizes here pass the guard. At K=2164 and 2190² I found gamma about 2.40252·10⁻¹³ and 5.32474·10⁻¹⁰, each about 1+9.095·10⁻¹³ times the mathematical value.
* For nonnegative short sums of products used in the radii, SAFE has room for over 8000 units U. Even after rounding the inflation itself, a few dozen relative errors fit. TINY covers lost absolute errors at final products and additions even multiplied by the number of entries. The important intermediate products need inspection. In gamma the numerator is exact at the checked sizes, the denominator near one. In norm the **inner** up on the dot covers K·2⁻¹⁰⁷⁴ before division and square root. From s ≥ (1−γ_K)‖M‖²_F−K·2⁻¹⁰⁷⁴ this gives an upper bound after paying for rounding 1−gamma, division and square root with the outer up. Every returned norm is at least about 2⁻⁴⁵⁰. Thus gamma(K) times a norm in the three-factor product is normal for K≥1. The remaining products in radii have no subsequent large amplification before up. A sum of nonnegative entry radii uses fsum with the condition above. The extra absolute dot error in a matrix product is at most √(rows·columns) K·2⁻¹⁰⁷⁴, negligible even compared with TINY. Overflow or nonfinite inputs to up raise, and an infinite final inflation cannot give a finite positive certificate.
* For addition, exact input errors add and the rounding contribution is ≤ U‖fl(A+B)‖_F using half the larger adjacent spacing at the rounded normal value. Subnormal addition is exact. For a scalar ball y±r the terms are |y|e_A + r(‖A‖_F+e_A) plus the rounding of yA. A subnormal product can require an absolute term, absorbed by TINY. For AB the four terms in lines 85–87 follow by expanding both errors and using ‖ |A| |B| ‖_F ≤ ‖A‖_F ‖B‖_F. Negation and transpose preserve the radius. The halving of TTᵀ is exact for the dyadic frame in range. Even general rounding at underflow there would fit in the added TINY.
* nearest chooses a double y and bounds the actual difference from arb(y). above on a fraction checks the exact rational image of its proposed float and steps upward if necessary. On a ball it insists that arb(y) ≥ x be proved. An overlapping undecided comparison continues the loop. below reverses the sign. Ball Cholesky pivots, decay checks and c must positively pass. The curvature comparison is between fractions. Integer extraction uses unique_fmpz, so ambiguity can stop the program. I found no acceptance by negating an undecided test. The floor at a midpoint chooses the dyadic v freely and the original ball determines its error.
* Mat.balls and diagonal sum entry radii, sufficient for the Euclidean norm of those errors. v uses exact small integers and a power of two. The multiple use of a v² entry is covered in item 3. The exact mathematical matrices are symmetric by inversion of the stars, diagonal kinetic energy, real Gram products and transposed pairs. Even a nonsymmetric centre poses no problem. Only the guess uses explicit symmetrisation. A finite T is a free exact float matrix, likewise the shift, s and the guessed Cholesky array. The float cutoff choices choose sets, and all energies are formed again from integers and balls. I found no uncharged approximate physical coefficient in the proof. Rounded log numbers are a different matter.

For these meshes the maximum common denominators divide 8 and 12 respectively. With R=17 each numerator component is at most 216 in absolute value. Density and table indices, integer squared lengths and int64 sums are safe by large factors. These checks should be explicit for a portable claim over arbitrary options. I did not verify an installed BLAS, fsum implementation or machine environment. The false helper specification does not refute 0.642345.

## 6. Norm of the potential — SOUND

Each Fourier shift is unitary. The triangle inequality gives b, and compression is contractive. In gap_model.py 184 the sum is over every vector after star expansion, in Python integers. I find b = 34.59027632590369 Ry. The largest dyadic coefficient was zero and the smallest numerator was −368863777062. Thus the Fourier multiplier at real-space zero is −b. Continuity makes its essential supremum in absolute value b too. Even compression to the cofinite Q has this norm. Translate a finitely supported near-maximiser of the absolute Rayleigh quotient far enough to miss the finite block. The quotient is unchanged. The ratio is one.

For items 6–8 and 12 I used my own fixed-point intervals with integer endpoints in units of 10⁻⁶⁰. I rounded products and reciprocals outwards, used integer square roots and enclosed π by 16 atan(1/5) − 4 atan(1/239) with 60 alternating terms each and one endpoint unit for each remainder. I enclosed exp(−g) for g=0.08u² with the degree 40 series and an extra unit either way, then used interval powers. I read the little-endian doubles directly, rounded representatives by exact fractions, and enumerated stars by constructing sets of signed permutations. I required both endpoints to round to the same v numerator. The closest approach to a half integer was about 0.0001265 in numerator units.

## 7. Which Hamiltonian and τ — SOUND

For q²=nu²>0, the softened Coulomb term is −4πZ exp(−q²r²/2)/q² in Hartree before division by volume, from convolving the point charge with a normalised Gaussian. The local Gaussian adds C₁(2π)^(3/2)r³ times the exponential. Hartree adds 4πρ/q² without the Gaussian. The common factor is 2/Ω in Ry. This reproduces gap_model.py 126–129, 174–178 and my first formula. The zero coefficient of the sum is fixed separately to zero. The density here is the rounded representative rule, including exact charge 8, and zero beyond its sphere. No error for fitting an unsymmetrised density or solving a self-consistency problem is included.

upper in bounds.py means an **absolute** upper bound. Thus signed rounding errors cannot cancel in line 178. My results in Ry were

|Quantity|Value|
|---|---:|
|Sum of absolute rounding errors within the sphere|8.87729759241·10⁻⁹|
|Tail allowance|8.86184807244·10⁻¹²|
|Total allowance|8.88615944049·10⁻⁹|
|Direct sum of absolute errors with actual tail counts|8.87734360911·10⁻⁹|
|Absolute multiplier error at real-space zero including tail|4.18401254598·10⁻¹⁰|
|Root sum of squares inside|5.19297859373·10⁻¹¹|

The allowance is about 1.001 times the direct ℓ¹ sum. I also evaluated the in-sphere error on the Cartesian 128³ grid of phases 2πj/128 by separable cosine sums, using coordinate evenness. The maximum absolute value was 4.18447·10⁻¹⁰ before the actual tail, essentially the zero-phase value. The allowance is about 21.24 times the direct zero-phase error. I did not locate the continuous supremum. The ℓ¹ proof is enough.

gap.py 101 adds τ once to β' before any elimination, along with the curvature loss. The unbounded kinetic form is common, and the perturbation is bounded, so min-max loses at most τ on returning to exact v. Projectors are exact in the target and the enclosure. This proves the intended transfer.

## 8. Local tail — SOUND

I obtain Q²/u² = 1126.02045111, last occupied squared integer length 1124. Starting at 1125 is safe, even though some shells are empty. With x,y fixed there are at most two z, hence the factor 2(2√n+1)². Both local terms have the same sign and after taking out exp(−gn) their absolute sum decreases. The ratio of successive count bounds is at most (n+1)/n since adding 1 to numerator and denominator decreases the square-root ratio. From n=8000 this gives ratio at most exp(−g)8001/8000 < 0.970. Lines 139–145 sum through 8000 and start the remainder at 8001. The ratio test uses a strict ball comparison.

I counted actual equal-parity triples by orbits through 8000 and used the geometric remainder thereafter. My deliberately coarse interval arithmetic still puts the remainder below 1.7·10⁻⁵³ Ry. I obtain 4.60166970806·10⁻¹⁴ Ry directly versus 8.86184807244·10⁻¹² Ry by the code's formula, a factor 192.58. All omitted local terms are negative, so the direct sum also measures the tail operator norm.

## 9. Projector norm on infinite Q — SOUND

The radial expressions at gap_model.py 216–237 simplify to the three types of column in my first calculation. In particular the p harmonic supplies u times a signed component divided by the rational denominator. No extra factor of |q| is needed. At q=0 the p columns vanish. The second s column has the positive constant multiplying 3−r_s²q². The common odd phase cancels because h does not mix s and p. It also preserves the entrywise image bounds in the Gram matrix. The s,p overlap integral is zero, and a phase merely rotates an error with bounded modulus.

Let CCᵀ=h and D=P_kept C. The nonzero eigenvalues of the omitted positive operator are those of Cᵀ(P⁎P)C−DᵀD. The subtraction is after weighting both contributions. In gram_of_all_rows the overlaps are the identity with an additional s off-diagonal √(3/5), within the image radii of Lemma 1. This encloses one real symmetric matrix for each k. The Cholesky in top_level on level I minus the ball matrix proves an upper level, even if the floating eigensolver guessed poorly. The possible dependence between occurrences of the same matrix only widens this enclosure. The calculation uses 128-bit Arb precision set by Argon, with strict pivot tests.

I directly summed the omitted weighted row outer products to |G|=24 bohr⁻¹ and diagonalised the 5 by 5 result. I also subtracted the kept products from the integral Gram expression. The two ways agreed within 3·10⁻¹³. Here and below the finite direct sum is a numerical check. In corner order from the question I get

|Corner|Direct norm, Ry|Upper level from the rounding rule, Ry|Excess, Ry|
|---|---:|---:|---:|
|0|0.527211850581|0.52721187|1.94·10⁻⁸|
|1|0.525417188960|0.52541720|1.10·10⁻⁸|
|2|0.525993249589|0.52599326|1.04·10⁻⁸|
|3|0.527452846308|0.52745286|1.37·10⁻⁸|

These are my reconstructed levels from (ceil(10⁸λ)+1)/10⁸. The interval Cholesky is the part that must succeed in the supplied program. As a sensitivity check I initially put the two s overlap factors along the wrong axis in my own Gram construction. This gave 14.77 at Γ versus 0.52721 directly and negative c. Correcting the factor to have column Gram [[1,√0.6],[√0.6,1]] resolved the discrepancy.

## 10. h and its negative part — SOUND

bounds.columns doubles the given Hartree table, joins only equal l,m and orders the columns consistently. Write the s block as [[a,b],[b,d]]. I get determinant 210.8587573675 and pivots before square roots 20.49897398 and 10.2863078695. Its direct eigenvalues are 9.4937605792 and 22.2102459408 Ry. Each p eigenvalue is 9.95760202. Thus the claimed zero negative part is attained exactly and the lower spectral distance from zero is about 9.49. root_of_h uses a lower triangular root, and rows multiply it on the right as required. Reversing both s cross entries preserves this positivity test, so that test cannot check their sign. The given negative sign is used in both the model and the curvature computation.

## 11. X_Q and the sets — SOUND

gap.py 70–88 chooses waves by the minimum kinetic energy over the four vertices, using floats only for membership. Since inner ≤ outer, J is inside the chosen set. The complement includes ties excluded by the strict cutoff. For each wave the integer energies are sums of squares of den·m + den·k_i. The minimum divided by den² is x_G in units of u². X_Q takes the lesser of the omitted minimum and the reverse triangle bound. Even a different radius R would work if the enumeration were complete and R≥5/4. Here R=17. lattice's extra coordinate step is ample and its parity and squared-length masks give 5065 waves.

For cell 0 I independently searched to |G|=24 bohr⁻¹. The minimum is 158.3125u² = 62.0022597557 Ry, attained for example at m=(−10,8,0), k=(1/2,1/4,0). Beyond R the bound is 248.0625u² = 97.15237622 Ry. The lower bound used is exact in this case. As a second check I recomputed membership from the integer numerators for both meshes. All 24 corner lists and both sizes in every printed m=2 row agree. The ranges of X_Q were 62.00226 to 62.14913 and 62.01586 to 62.19536 Ry for m=2,3. The closest approaches to either cutoff were over 0.0022 and 0.00045 Ry respectively.

## 12. Density and stars — SOUND for the stated rule

The three direct primitive vectors dotted with um and divided by 2π give the three half-sums in read_density. Equal parity makes them integral. The radius in lattice units is about 33.56, hence each index has magnitude below 24 by Cauchy, and reduction modulo 54 is injective on this range. I find 39,597 waves in 1053 stars. For sorted absolute coordinates the multiplicity is 2 to the number of nonzeros times 1, 3 or 6 permutations for one, two or three distinct magnitudes. The origin has multiplicity one. There are no duplicates from the meshgrid. Matching these counts, membership of the representatives and the total count through last suffices here.

The primary lexsort key is the star number and the secondary one puts equality with the representative first. Fraction rounding is ties to even. In my independent orbit enumeration the largest change was 8.881784197·10⁻¹⁶ in ρ. This is not a bound on rounding v. A change at a nonrepresentative leaves every chosen value unchanged. This is precisely why the distinction from raw input matters below.

## 13. Zone and symmetry — SOUND

A shortest translate exists by discreteness. Comparison with ±2 on each axis and all triples of signs gives the coordinate and octahedral inequalities in gap_cells.py. Sorting absolute coordinates finishes the reduction. The three checked basis vectors generate the equal-parity lattice and the inverse of every signed permutation is in the same group. Translation of k by a reciprocal vector reindexes all G, preserving differences. Under the point group the exact local part is radial, the chosen density is constant on stars, the two s columns are radial and the sum over the three equally weighted p columns depends on q·q'. Thus both Hamiltonians have this symmetry. Individual p columns need not. A finite chosen block need not have it either. The symmetry is applied after proving the infinite-space statement.

I checked the wedge volumes by determinants. They are 1/32, 1/32, 1/48 in lattice coordinates. Multiplication of their sum by 48 gives 4, the reciprocal primitive volume in these units. This checks the scale independently of the covering argument.

## 14. Tiling — SOUND

The two calls to tiles use genuine boundary planes. The wedge planes are cross products oriented toward the fourth vertex, after nonzero volume is checked. Convexity puts each whole simplex inside. If an open interior hole exists, take a generic segment from the interior of a simplex into the hole avoiding all finite edges and vertices. At the last covered point an interior facet has an opposite neighbour with exactly that facet. Their union contains a neighbourhood there, contradicting last contact. Closure covers boundary points too. This proves enough even without a test for overlap. For a general half-space API exclude the vacuous constraint 0·x+0 ≥ 0, which would label every facet exterior. No such constraint occurs here.

I executed the actual rational mesh and check functions with the supplied wedge constants and a replacement for the import of need. For m=1,2,3,4 I got 3,24,81,192 cells and 6,18,40,75 points. Each wedge retained its volume under subdivision. Removing the last OLKW cell, copying its first cell, flattening the first cell, and moving its origin halfway to its second vertex in that cell alone all failed for m=2. A consistent motion of an internal vertex preserving a valid tiling need not fail.

## 15. Interpolation loss — SOUND

Expanding around the barycentre gives the sum of squared edges weighted by t_i t_j for i<j. The weights sum to (1−Σt_i²)/2 ≤ 3/8. Equality in this last step occurs at equal weights. The code takes all six edges of every cell. I got exact L values 15/32, 15/128, 5/96 and 15/512 for the four meshes. At m=2 the Γ to W/2 edge alone has squared length 5/16. With u²=0.3916447517138362 the physical L values at m=2,3 are 0.04589586934 and 0.02039816415 Ry. Multiplying by 1+1.9124496/2 gives 0.08978263782 and 0.03990339459 Ry. gap.py 101 multiplies by u² exactly once. The derivative bound is in physical momentum, for all components of f as required by Lemma 6'.

## Lemma 7 in the programs and an independent W — SOUND

Here is my trace through gap.py 90–122. After fixing one ordered block and E, use

    α = β' + τ + (1+C₂/2)u²L = 0.73212764670949... Ry
    r = (1/η−1) × upper level for the omitted positive projector
    c = u² X_Q − b − α − r
    F = diag(d−α) + v_PP + (1−η)P_P h P_P⁎ − E/c' + TT⁎/2.

In these lines X_Q and L denote the unscaled quantities returned by the code. T is extended by zeros on I. In d the exact corner kinetic energy is used on J. On I it is the vertex minimum x_G, which is no larger at any vertex. A lower bound at other points of the cell is unnecessary for x_G. There is one division by den² and one multiplication by u². The subtraction of α occurs on both sets and in c. The same positive η=0.03 is used for r and the square root of 1−η in the kept factor. In the generic form a supplied minus factor enters with a minus sign and would need the square root of 1+ζ in it and the additional (1+1/ζ) norm charge in c. This caller has no negative part.

Indeed the cross term of P h P⁎ costs η on the kept square and 1/η on the omitted square, which already had coefficient +1. Completing the square on Q for the remaining v cross term costs E/c. Only then is the kinetic energy lowered on I. Lowering c and using item 1 leaves the full form ≥ α for vectors with T⁎f_J=0. The real matrix imposes at most four complex linear conditions. The frame from the nearest vertex is computed outside the loop. Each call uses it again, including at a shared vertex when checking a different cell with that cell's own frame. Guessing W by symmetrisation and triangular solves does not change the tested full inequality. Lemma 6' then loses just the interpolation term above. A different frame at each end would be dangerous even for the free waves of the note. At endpoints ±1/4 one could exclude the two lowest waves separately and infer λ₃(0) ≥ 1.5 when it is 1.

For cell 0 I used the dyadic v from my interval calculation, formed the product table by direct convolution over the support, computed E by dense subtraction and built the Hamiltonian from my first columns. I ordered I first, eliminated it by tiled Cholesky updates and diagonalised the remaining 280 by 280 matrix by cyclic Jacobi rotations. At Γ I took its first four eigenvectors before lifting, multiplied by √200, rounded on the 2⁻²⁰ grid, then used those four vectors at every vertex. The Γ triplet basis can rotate, so the rounded T need not coincide bitwise. There were 1884 I waves. The largest final eigenvector residual in the four Schur calculations was below 4·10⁻¹³. These numbers are doubles, not rigorous bounds.

|k|r|c|Lowest W|0.99 times level, rounded via binary32|
|---|---:|---:|---:|---:|
|(0,0,0)|17.04651713|9.63333865|0.020255242|0.020052690|
|(1/4,1/4,1/4)|16.98848947|9.69136632|0.086444481|0.085580036|
|(3/8,3/8,0)|17.00711541|9.67274038|0.119287641|0.118094765|
|(1/2,1/4,0)|17.05430914|9.62554664|0.130198620|0.128896639|

Thus the rounded minimum is 0.02005. The worst c and r belong to a different corner. Keeping the same T at Γ I removed E, reversed its sign, and halved just the positive kept projector term in three separate runs. The results were 0.024429766, 0.026447798 and −4.19329718 Ry. The first two errors would survive a pass/fail test at this β'. Checking the actual level detects them. The last mutation deliberately breaks the Hartree-to-Ry scaling in that term only.

## State reuse — WRONG without a trust assumption

gap.py 142–183 hashes the source concatenation and includes the density digest, m, β', C₂, η and both cutoffs in a key. Under a fixed implementation, stable files and honest complete logs, resuming with changed parameters normally misses the old rows. The key is an identifier. It says nothing about whether a row was earned. Last matching cell number wins. No verification of the wedge, corners, T, numerical inequalities or even signs is made. Presence of a field named failed is the entire failure test.

I executed the supplied run control flow with the real rational mesh, relocated digest path, placeholder scalars for display and an Argon.cell stub which always raises Bad. With β'=1000 I used the ordinary key computed at line 143 and one JSON row for each integer i from 0 through 23 of the following form, with KEY and i replaced.

    {"key":"KEY","cell":i,"margin":-1,"c":-1,"vertices":[{"r":0}],"J":0,"waves":0,"corners":[],"CPU s":0}

The result was `PROVED: lambda_5(H(k)) >= 1000 = 1000.000000 Ry for all k; smallest margin -1.00000 Ry`. Changing β' to 999 made it call all 24 failing stubs. This exercises the actual decision logic. The real initialisation is independent of β', and the reused branch calls no numerical cell code. The same problem arises if a result for different data is copied with the current key or a later row masks a failure.

The 1000 statement is provably false. At Γ restrict to the zero wave and four waves of squared integer length 3. The kinetic maximum is below 1.18, the exact local plus Hartree norm below 34.60 and the positive projector norm below 21 by the projector note (4.579²). Min-max puts λ₅ below 57. No file digest collision is involved. A fresh run with no state input, or a record whose complete creation is itself trusted, avoids this fault. To certify from untrusted records one must repeat the inequalities, possibly using saved guesses. Checking the signs or adding more logged fields alone is insufficient.

## Cell selection — SOUND

The code enumerates the complete checked mesh, applies the filter before lookup and appends at most one row per actual index. Duplicates, negative indices and out-of-range indices cannot fill missing slots. Failed selected cells give UNKNOWN. With the above mock state and selection {0,1,99} I got PART for 2 of 24. The set of all 24 indices gave PROVED. This last behaviour is sound as selection logic, though the docstring's blanket qualification about --cells is too broad. Its vulnerability to false state rows is exactly the previous issue.

## Wrong or hostile density — WRONG for unconditional identity by hash

My SHA-256 was `3fb728e1faa9f4abc21ab6e6ee00a6ebab3c52e02c6869ed1245236d3c5eff90`, as printed in GAP.md. The supplied rho is a 54³ real binary64 array and Q is exactly 21. For a fixed ordinary array in that format, I found no way to defeat the mathematics for the **derived** density by choosing bad numbers. Nonfinite values are rejected, the representative selects one real number per star, the charge is reset and the proof does not assume SCF convergence or positivity of the density. Integer overflow deserves care. Even the int64 extreme for a stored density represents magnitude at most 8192. The largest nonzero Hartree multiplier is below 0.085. Thus the potential numerators cannot approach the signed int64 minimum where abs would wrap. The limb guard can still refuse an unusually large input. Huge shapes, cutoffs or conversion errors can abort the program.

There are two different limitations.

1. The raw input is not certified. For example change only the two entries for ±(0,2,0) by −2000 in the supplied density. Their representative is (2,0,0), so the checker uses the original potential. The raw Hamiltonian would acquire a very large negative coupling. For a symmetric example change all six members of that star by −2000. Now the **derived** Hamiltonian for the changed file also violates the claim. To see this, at Γ take five orthogonal equal-weight pairs of waves (x,0,z),(x,2,z) with (x,z) = (0,0),(4,0),(−4,0),(0,4),(0,−4). On this subspace the added coupling compresses to −2000·8π/(4u²Ω) times the identity, about −126.817 Ry. No distinct pairs are linked by the changed star. The kinetic energy is below 8 and the original potentials cost less than 34.60+21. The tiny representative rounding cannot affect the contradiction. For the raw example the original raw coefficients differ from the derived ones by less than 10⁻¹⁵ each inside the sphere. The representative rule explains why the first example is outside the claim.
2. Argon.__init__ hashes path.read_bytes() at line 42 and opens the path again at line 43. If the first read sees the symmetric bad file above and the second sees the supplied good one, a successful fresh calculation is attributed to a digest for which the lower bound is false. Conversely, a reused good digest can select good rows for different data. This is a counterexample by execution order, not an observed change to the supplied archive. Read once, hash that byte string and load from BytesIO of it. Bind any later energy calculation to the same derived coefficients and conventions.

allow_pickle=False is appropriate. There is no strict schema check before conversion to float. Negative Q is squared, a complex array may lose imaginary parts, and values beyond Q are ignored. Reject unsupported dtypes, ambiguous archive entries, invalid Q and inconsistent shapes for a portable interchange format. Print a digest of the canonical integer star data too. A malformed archive causing an exception is not a proved result. I did not test library-level archive parsing faults.

## What GAP.md establishes — GAP

* The theorem is a lower bound on λ₅ for a particular model, density and zero mode, conditional on the arithmetic and a trustworthy execution. For (H1ν) one must choose ν and β>0 with ν+β ≤ 0.642345 for exact H. A polynomial replacement would have its own error. At most four levels are strictly below this threshold. Neither four below it, nor a global top occupied value of 0.510385, a global empty minimum of 0.774305 at Γ, an indirect gap or an energy follows from the check. The text labels the spectral estimates as floats, but “lies in the gap” and the location of the minimum have only that status. A finite cutoff gives variational upper estimates, and sampling misses unsampled k.
* The tables mix rounded quantities and lower bounds. The actual tested s can be zero after a fallback. Otherwise it is a binary32 approximation to 0.99 times a guessed level. The full residual test establishes the lower bound. A printed nearest decimal is not directed. For instance 9.626 is above my reconstructed 9.62554664. The output formats β' both exactly and to six decimals with an equals sign even for nonterminating fractions. Only the fraction is authoritative. The default decimal β' is exact. The τ and b displays likewise are summaries. The assertion about negligible radii is a performance observation that needs the actual radii or successful tests at the proposed margins. The labels “below 15” and “below 62” refer to minima over vertices with floating selection.
* The 0.662 row, m=3 numerical verdicts, 0.663 and 0.714 failures and the remaining cell margins are reported runs I could not reproduce with the supplied Python dependencies absent. A failure proves no upper limit on the true threshold. Three successful cells at 0.712 do not certify the zone. The split of the remaining 0.022 is a heuristic using approximate spectral edges and chosen trial parameters, with no separate error attribution theorem. The 48-point survey, directional table, separate density at cutoff 11, helium comparisons, radial quadrature, mutation tests in unavailable scripts, timings, peak memory and past file provenance cannot be authenticated from these files. The parameter table matches the question. I made no external source comparison. The note supports the different curvature for a reversed s cross sign. A changed h in the common table is essential for that refusal. A change only in rows would not automatically update curvature. A single diagonal sign flip gives an indefinite h, while a claim about arbitrary combinations of signs would be too broad.
* A time field does not ensure “no two runs give the same bytes”. The file hash is meaningful subject to the read issue above. The statement “only PROVED ends with exit code 0” applies to the normal verdict path. argparse help also exits successfully, and uncaught errors such as malformed state JSON or a missing density need not end with any of the three verdicts. The option setting a thread count uses setdefault and is no guarantee of one thread. The historical statements about other readings or previous tests are not mathematical assumptions.

## Independent zone check — SOUND under the stated arithmetic conditions

I ran an additional check for 0.642345 to separate the mathematical conclusion from the state and arithmetic documentation issues. It uses the same two notes, rational m=2 cells and trial file, but different inequalities and my own C++ calculation. I used the supplied rational geometry functions as described in item 14. I did not use any saved verdicts or Python numerical routines. The following describes the calculation and error budget so it can be repeated without my temporary programs.

**Parameters.** Use one fixed set P of all 2445 equal-parity waves with |m|²≤176. Order the 2186 with |m|²>38 first, then the remaining 259. In each part use ascending lexicographic order. Keep the actual kinetic energy at **every** corner on **all** P rows. The split here only saves work in elimination. Equivalently impose the four constraints on P with the first 2186 rows of T zero. There is no need to lower any kinetic energy to an x_G before testing the form. Use η=0.03 and α=0.733. This exceeds β'+τ+loss by more than 0.00087 Ry.

For Q use |m|≥√177 and |k_i|≤√5/2<1.12 in lattice units. The kinetic lower bound exceeds 58.14 Ry. I upper bounded the omitted projector norm by its trace. With a,b,d the entries of the s block as in item 10 and p=9.95760202, an upper bound on the full trace is

    a + d + 2b√(3/5) + 3p + 10⁻¹².

Indeed the integral Gram has the stated overlap, and each weighted N of Lemma 1 is below 4. For a homogeneous degree j times a Gaussian the weighted-to-ordinary norm ratio is (1−2α_weight r²)^(−(2j+3)/4), with j≤2 and α_weight=1/(4r_p²). Even 16 times the image bound times the sum of absolute h entries is below 10⁻¹². Subtract the sum on P of the squared entries of PC using intervals. I got the following upper estimates rounded up to six decimals. Rows give k in eighths of u.

|8k|Trace bound|8k|Trace bound|8k|Trace bound|
|---|---:|---|---:|---|---:|
|000|0.505545|222|0.516252|330|0.521639|
|400|0.519841|411|0.521639|420|0.523439|
|444|0.548897|552|0.554416|633|0.554417|
|642|0.556261|660|0.571102|750|0.572970|
|800|0.563673|810|0.565528|820|0.567387|
|822|0.571110|831|0.572976|840|0.578588|

Thus c > 58.14−34.60−0.733−(97/3)0.580 > 4.05. I used c'=4 exactly.

**Assembly.** From the fixed-point calculation in item 6 take the signed 2⁻⁴⁰ coefficients. Compute the convolution for each distinct sorted absolute difference by direct signed 128-bit summation of numerator products. The absolute sum is below 39597·(3.69·10¹¹)² < 2⁹³. Convert once and scale by 2⁻⁸⁰. Form only a lower triangle and interpret it symmetrically. Here is the algorithm, with R the kept weighted columns.

    v[i,j] = dyadic coefficient at m_i − m_j
    base[i,j] = v[i,j] − (convolution[m_i − m_j] − dot(v[i,:],v[j,:]))/4
    for each of 18 vertices k:
        R = midpoint of interval rows √0.97 PC
        d = midpoint of interval vector |G+k|²
        F = base + R Rᵀ + diag(d − 0.733 − 0.001)
        eliminate first 2186 indices of F by Cholesky
        save trailing 259 by 259 Schur matrix S[k]
        choose four low vectors of S[k], scale by 8 and round to multiples of 2⁻¹⁶
    for each of the 24 cells:
        fix T from its vertex of least squared length, breaking ties by first occurrence
        for each of its four vertices k:
            factor S[k] + TTᵀ/2 by Cholesky

I used the same block eigensolver as in the spectrum section for guesses, with tolerance 10⁻⁷. For reproducibility the initial eight vectors used a Mersenne Twister with seed 54, a fresh standard normal draw per entry divided by (1+d_i)² on the last 259 waves. Only the finite dyadic T and the factor tests matter. The factors from the two stages concatenate to a lower triangular factor for each corner. Adding TTᵀ/2 only at the second stage is exact algebraically because its extension is zero on the leading rows.

**Numerical safeguards.** For this run I compiled with g++ at -O3 with -ffp-contract=off, native instructions and OpenMP SIMD reduction for the inner products, without fast math. I assume binary64 round to nearest with gradual underflow, correctly rounded basic operations and sqrt, ordinary double dot reductions, faithful integer conversions, nextafter and a conforming compiler. My earlier float comparisons used fast math and have no role in the positive tests.

I widened each input double constant, including the nearest π, to its two neighbours. For every scalar interval operation in the row and trace calculation I took endpoint extrema and stepped outward by nextafter. For t=|G+k|² and z=tr²/64 I checked |z|<0.2. I evaluated exp(−z) by the recurrence y=1, then y=1−zy/i for i=18 down to 1. I added [−10⁻²⁷,10⁻²⁷] for the remainder, since exp(0.2)·0.2¹⁹/19! is smaller, and squared five times. The s rows before the √0.97 factor are (√a x + b y/√a, √(d−b²/a)y) for the two Fourier columns x,y. Here d in the s block denotes its second diagonal entry, distinct from the kinetic vector in the algorithm. The p rows use √p times their Fourier columns. I required interval widths below 10⁻¹⁰ and midpoints inside for the kinetic and scaled row entries, and scaled row magnitudes below one.

Here are conservative absolute error bounds for the symmetric matrix implicitly tested.

1. The exact dyadic v rows have squared length ≤3.600 by the zero coefficient in item 3. Thus the compressed dot errors are below 4γ₂₄₄₅ plus underflow, less than 2·10⁻¹². Conversion of the full convolution of magnitude below four costs less than 10⁻¹⁴. Each five-term row product changes by at most 10·10⁻¹⁰ from its two midpoint vectors and less than 10⁻¹³ in rounding. Add 10⁻¹⁰ for kinetic energy. Base entries were checked below four in modulus and kinetic energies are below 82. Allowing also for the additions, decimals and shifts, the assembly error is below 3·10⁻⁹ per entry.
2. For clarity, my factor routine processes 64 columns at a time. For each row in and below a panel it subtracts the dot over earlier columns of the panel from the current entry, then divides by the diagonal pivot or takes the square root on the diagonal. Each trailing entry is updated by subtracting one panel dot. I checked every pivot before taking its square root, and checked the squared row sums of each partial factor by ordinary dots against 150. The largest computed sum was 79.145716 rounded up. Thus each true partial row square sum is below 151 by the same dot estimate, and the concatenated factor has row square sums below 302. Before adding T the trailing entries were checked below 50 in modulus, and |T_ij|≤9.
3. For a direct backward error check, follow any lower entry through the two stages. Starting with its assembled value, subtract the successive dots of **stored** factor rows and, on the trailing block, add four frame products divided by two. The sum of absolute factor products is at most 302 by Cauchy. The absolute frame contribution is at most 162. The original entry has magnitude below 100. Thus even the sum of absolute contributions is below 600. There are fewer than 6000 products and additions affecting this scalar with the stored rows treated as inputs. The computed last numerator differs from this unrounded expression by at most 600γ₆₀₀₀ plus underflow, below 5·10⁻¹⁰. A final rounded division followed mathematically by multiplication by its pivot, or a rounded root followed by squaring, changes it by less than 10⁻¹¹ more. This follows from the relative error bound and the row bounds, with a subnormal absolute error multiplied by at most twice the row norm plus one. The last product or square completes the entry of LLᵀ. This argument checks the residual of the stored factor and needs no bound on forward error in a triangular solve.
4. Allow 10⁻⁸ per entry for everything. The spectral error is at most 2445·10⁻⁸ = 0.00002445 Ry by Frobenius norm. This is less than the extra 0.001 subtracted on **all** rows. All 96 factorizations passed with the checks active. Adding that shift back gives strict positivity for each full matrix, with at least 0.00097555 Ry to spare. This is a different margin from the reported W margin.

The leading elimination is shared only at identical vertices with identical unlifted matrices. The four-column constraint is common within each cell. Completing the Q square, restricting to the kernel of the constraint, interpolating on the cells and restoring exact v now give **λ₅(H(k)) ≥ 0.642345 Ry throughout the zone** for the specified symmetric density. This independent calculation still relies on the notes, on my arithmetic implementation and on the stated machine assumptions. It does not validate the history of any particular Python run or prove a certified energy.
