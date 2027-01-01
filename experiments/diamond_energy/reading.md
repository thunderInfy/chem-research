# Blind calculation

I opened only core.py and the supplied trial before writing this part. The SHA256 of the compressed bytes is ed2b0ab71cb0aa73d1fd713cfe978f83e01fc5030a8b2a33fca08d632d4f2ca4. I used standard Python lzma, zipfile and struct and my own C++ double arithmetic. NumPy, SciPy and python-flint are all missing. These are numerical cross-checks, without interval error control.

## Trial and space group

I get nq = 662, 509 triples, exactly the sorted nonnegative equal-parity triples of squared length 1 through 662. The first signed integers are −122842982536027344, 0, −19904893052733268, 3095064850302920, 12144677178023300, 8319545628113813. There are 35 zero entries. I inferred zigzag encoding. After the 128 byte npy header I took byte i+509j of s as byte j (low first) of z and used ((z >> 1) XOR −(z mod 2)) / 2^56. Plain signed little-endian gave all positive or zero representatives and an implausible energy, including a Hartree subtraction of 5.98272629 Ry. The decoded s111 is −1.70478884531404 electrons. The expansion gives 17932 vectors excluding the origin, 17200 with nonzero coefficient. Take s0 = 8 and s outside this set zero for nonzero G.

Write d = a(1,1,1)/8. For a signed permutation R with row signs f and p = product f, take t = d − p R d. Then p R d + t = d, and −p R d + t = −d + 2t. There are zero or two entries a/4 in t so 2t belongs to the fcc lattice. Thus the image of m gets multiplier exp(−2πi Rm·t/a) = (−1)^(sum of the image entries with f_i unequal to p, divided by two). The exponent is integral. This follows by transforming the density Fourier integral. Inversion has t = 0. I generated all 48 images and checked agreement at repeated keys, including the zeros. In particular 11−1 has the opposite sign to 111. Vanishing of the ionic structure factor need not by itself kill the density, as 222 illustrates.

## Independent functional and bound

All energies are Ry per primitive cell, one-particle matrix entries in Ry, lengths in bohr. Ω = a³/4 = 76.5555245371814. I normalize a plane wave to one on Ω. Use a per-spin contraction D(k), 0 ≤ D ≤ 1, mean trace 4, spin-summed density ρ_m = 2 mean Σ_g D_(g+m,g). The mean is normalized to one zone. With h_G = 8π/(Ω |G|²), h_0 = 0, write |ρ|²_h = Σ h_G |ρ_G|². The two factors in the square already contain both spins. With H0 kinetic plus ions,

    F(D) = 2 mean Tr H0 D + |ρ|²_h / 2
         = 2 mean Tr H_s D − |s|²_h / 2 + |ρ−s|²_h / 2,
    H_s = H0 + convolution by h s.

Indeed 2 mean Tr (h s) D gives the entire cross term. The half subtraction occurs once after summing both spins. If the four occupied bands are globally separated from the rest, subtract any common Fermi level from H_s. The first four diagonal occupations in its eigenbasis can only decrease from one and the rest can only increase from zero. Integrate and restore the Fermi level by charge conservation. Thus for every admissible trial D,

    B(s) = 2 mean Σ_(1..4) λ_i(H_s) − |s|²_h / 2 ≤ E ≤ F(D).

A lower bound on λ5 alone needs a companion upper bound on λ4 for this argument. For a rank-four trial projection P, its linear energy exceeds B by twice the mean trace excess. With compression eigenvalues θ_i below a uniform β ≤ λ5, the excess per spin is at most Σ_i ||(H_s−θ_i)u_i||²/(β−θ_i) for orthonormal Ritz vectors. To see this, set L = β−H_s, C = U*LU positive in the orthonormal trial basis U. Then Tr(C^{-1}U*L²U) ≥ Tr L_+ since U*L_+ U ≥ C, and L_+^(1/2) U is onto the four positive directions. Indeed with Y = L_+^(1/2) U one has Y C^{-1} Y* ≥ I there. Expand U*L²U = C² + residual Gram to get the stated excess bound. Consequently a trial linear energy minus that spin-doubled bound and the same trial linear energy plus half the density error square bracket E. Both linear energies here include the subtraction.

## My operator

I used |k+G|² on the diagonal. For G ≠ 0 and x = r_loc² |G|² the ionic entry at difference G is

    2 exp(−x/2) [−4π Z/|G|² + (2π)^(3/2) r_loc³ (C1+C2(3−x))]
        × Σ_(b=±d) exp(−iG·b) / Ω.

This uses the Gaussian transform and its negative Laplacian for the quadratic term. The local zero mode is zero. For each b I formed a column

    A exp(−r² |k+G|²/2) exp(−i(k+G)·b),
    A = sqrt(2 h11 × 8 π^(3/2) r³ / Ω) = 0.559515579981547.

This follows by transforming the normalized Gaussian π^(−3/4) r^(−3/2) exp(−|x|²/(2r²)). I added the sum of both outer products, using their real sum and imaginary difference divided by √2. The 2 converting Ha to Ry in the local entry and in A² is independent of spin. I used the question's parameters. My half Hartree sum is 1.49568157253616 Ry.

## Integration

I used the three fcc tetrahedra visible in core.py, with vertices 0,A,B,C equal to 0LKW, 0LUW, 0XUW, in Cartesian units 2π/a. For cube variables u,v,w in [0,1], use k = u[(1−v)A + v((1−w)B+wC)]. The volume weights are 3/8, 3/8, 1/4 from 2|det(A,B,C)|, since the bcc reciprocal cell has volume 4 in these coordinates. I integrated with product Gauss-Legendre rules with normalized weight 6u²v. These are orders on a wedge, not regular meshes on the reciprocal torus. I kept |m|² ≤ N independently of k. Using a fresh block Davidson iteration with Jacobi diagonalization at each point I got the following B in Ry.

| N | waves | orders | B |
|---|---:|---|---:|
|64|537|3³|9.8633414153|
|64|537|5³|9.8626843847|
|64|537|7³|9.8626658445|
|135|1639|2³|9.7103723808|
|135|1639|3³|9.7820074843|
|135|1639|4³|9.7814736845|

At W the spin-included band sum alone changed from 10.5734143753 to 10.4953457576. Squared residual sums there were below 10^−13. For the larger integrations I reused a subspace across k. I started from 15 low waves, expanding with four orthogonalized Ritz residuals divided by max(1, kinetic energy minus Ritz value), training across the wedge. I projected kinetic and local terms once (including three linear terms), evaluated both Gaussians at each k and used Householder reduction and Sturm counts to get the first four Ritz values. The full-space residual diagnostic below is the sum of squared residual coefficients divided by that same positive preconditioner denominator.

In the next runs j denotes orders (j,j−1,j−2). With only 147 directions at N = 320 I got B = 9.779396271, 9.779193083, 9.779188036, 9.779188275 for j = 4,6,8,10. This is an instructive **failed** accuracy test. The last change looks small but the maximum residual diagnostic on the 4×3×2 rule was 9.29×10^−5. At N = 215 and j = 6, expanding training from 147 directions to cover the interior changed 9.779244270 to 9.779223125. Quadrature convergence alone would have missed this. For the expanded runs I trained at 20 points, including the vertices other than Γ, near Γ and points inside and near the faces, targeting a diagnostic below 10^−8 per new training point.

| N | waves | j | B (Ry) |
|---:|---:|---:|---:|
|135|1639|4|9.7815253334|
|135|1639|6|9.7813221118|
|135|1639|8|9.7813170556|
|215|3287|6|9.7792231250|
|215|3287|8|9.7792180715|
|215|3287|10|9.7792183083|
|440|9721|4|9.7793733788|
|440|9721|6|9.7791702687|

My estimate is **B(s) ≈ 9.77916545 Ry**, transferring the j=10 minus j=6 correction at 215 to 440. Using j=8 instead gives 9.77916522. The 6 to 8 correction changed by only 0.003 microRy between 135 and 215 and the 4 to 6 correction changed by 0.112 microRy between 135 and 440. The maximum residual diagnostic on the j=4 nodes at 440 with 199 directions was 4.65×10^−8 or less. At the first two training points (.65,.28,.14) and W the spin-included sums moved by −0.66 and −0.79 microRy from N=320 to 440, compared with −49 and −61 from 215 to 320. I expect accuracy within about 1 microRy. Neither the remaining tail nor the transferred correction has a rigorous enclosure here. This estimate corresponds to a spin-included band sum of 11.27484702 Ry. I have not read ahead. This ends my first pass.

# Review after opening the diamond files

I find the stated interval credible and the energy argument sound for the reported fresh run, subject to the arithmetic assumptions and the gap result in the question. I found no error that invalidates its endpoints. I cannot certify execution from the record. A continuation from untrusted state can give a false numerical interval with an explicitly conditional verdict. Several claims about what was calculated or tested need correction.

| Item | Verdict | Finding |
|---|---|---|
| Independent model and direct.py | SOUND | Same operator, units and phases up to a column gauge. |
| Two ends and averaging | SOUND | The pointwise residual inequality has a common positive denominator. |
| Nonorthogonal frame and electron number | SOUND | The normalized trial projector has charge eight with spin. The polynomial surrogate has a known deficit. |
| Symmetry and images | SOUND | Both phases and the inverse in the group average work. |
| Projectors and e | SOUND | The atom and spin factors enter separately. The rounding allowance suffices. |
| Top between points | SOUND | Interpolate scalar forms before taking a maximum. |
| Quadrature and residual assembly | SOUND | The three degrees including the Jacobian fit with the actual truncated X. |
| Potential, τ and (W) | SOUND | The gap already covers v. There is no additional τ loss in β. |
| Density distance | SOUND | Both sides of the support mismatch are counted. |
| Constants left out | SOUND | The two conventional terms sum to about −25.64512158 Ry. |
| Width explanation | GAP | The main changes reproduce. The programs use different columns and different X. |
| Blind spots of the tests | WRONG | Some claims of detection are too broad. There are common unchecked inputs. |
| Fresh verdict and account | SOUND | Conditional on the stated dependencies. The record passes my exact arithmetic checks. |
| Untrusted state as evidence | WRONG | A stored slice can change the result. The actual last line qualifies such runs. |
| Other claims in the texts | WRONG | Includes a wrong cutoff unit and an incorrect description of the density used. |
| Independent frame test | SOUND | All three wedge results and the variational energy support the interval numerically. |

## Independent model against direct.py

The compressed file has the stated hash. The decoded little-endian int64 concatenation of nq, the triples and s hashes to db8b983ebc3ef0e4cfbd29f6b330949a45712f22884347b6c7a65eac1bb2c8c1. The inferred zigzag rule agrees with both readers. My lattice ordering for the frame is by |m|², then lexicographically by ((y+z)/2,(x+z)/2,(x+y)/2), as follows from the reciprocal basis. This also agrees with direct.lattice.

The local transform in direct.local and diamond_model.local agrees term by term with mine, including the sign of −x C2. The k phase in my atom columns cancels between each column and its adjoint. Removing it before expanding in k is essential to compare the polynomial operator. direct.projectors removes it and keeps h outside. Its translation search tests the other atom using all reciprocal vectors through squared length 3, which contain generators. Moving the origin by o multiplies coefficients by exp(iG·o). The inverse translation phase in direct.distance is consequently correct. The one-variable exponential recurrence in direct.taylor differentiates along the displacement, giving exactly the total-degree truncation before rounding. Its Gauss check uses extra points and a Chebyshev transform at zeros in place of extrema. It computes the vector residual, including rows reached only by convolution or by the projectors. It compares to the cut local potential without dyadic rounding. My first calculation used the full ionic transform on represented differences and solved for eigenvalues. These are different numerical tests.

The small check has a fictitious high gap parameter. It can test algebra and implementation, never certify that small case by itself. direct.below samples a finite compression and a finite sum. For the unrounded polynomial this gives numerical lower tests. For e of the rounded polynomial, the unrounded sample by itself is no strict lower bound. One can subtract a bound on the rounding perturbation first. The tests are floating diagnostics in either case.

## Two ends and averaging

Use L = H̃−ν with the finite dyadic v and polynomial nonlocal operator. Write ⟨·⟩ for the normalized zone integral. Completing the square as in the first part and inserting L gives

    F(D) = 8ν + 2⟨Tr LD⟩ − |s|²_h/2 + |ρ−s|²_h/2
           + 2⟨Tr [(w⁰−v) + Vnl−V̂nl] D⟩.

The last term is bounded in modulus by 8(τ+e) by positivity and mean trace four, also for states with varying particle number at each k. The local convolution is bounded by its coefficient sum and the nonlocal operator is bounded of finite rank. The kinetic form has common domain and compact resolvent on the cell. The finite trial columns lie in the operator domain. The trace arguments apply to states of finite energy, with the lower inequality automatic for infinite energy.

Let S = U*U, F = S−I (here F denotes a matrix), Y = US^(−1/2), Q = YY*, M = U*LU. The hypotheses give Y*LY ≤ −μ/(1+ε), with λ5(L) ≥ β = β'−e−ν > 0. Thus at every k exactly four eigenvalues are negative, and the negative spectral trace is a lower bound on Tr LD for every contraction 0 ≤ D ≤ I. A single ν is what permits restoration of 8ν. It would be wrong to assume four occupied levels at every k for an arbitrary competitor merely from mean charge.

For B = β−L, C = Y*BY ≥ δI with δ = β + μ/(1+ε). The positive index of B is four, including when its fifth eigenvalue is zero. The positive-part argument in my first pass, or subtracting Y C^−1 (BY)*f from f as in the argon proof, gives

    Tr B_+ ≤ Tr C + Tr C^−1 [(I−Q)LY]*[(I−Q)LY].

Here Y*B²Y is a Gram matrix of BY. No extra domain assumption on B² is needed. Since (I−Q)LY = (I−Q)(LU−UX)S^(−1/2), the last term is at most ||LU−UX||²_F / [δ(1−ε)]. The shift simply replaces X of Proposition 1 by X+νI in its unshifted formula. There is no symmetry restriction on X for this inequality. The checker uses real symmetric X for its trace calculation.

R is the mean of the squared Frobenius norm summed over all four columns and all rows, with no spin or band averaging. The denominator bound holds pointwise and is constant. Thus the mean R and the worst allowed δ belong together. Put q = ⟨Tr F²⟩ and B0 = 8ν + 2⟨Tr (I−F)M⟩ − |s|²_h/2. The inverse and density estimates below give

    lower = B0 − 2R/[δ(1−ε)] − 2 mbar q/(1−ε) − 8τ − 8e,
    upper = B0 + 2 mbar q/(1−ε) + (a+2 c_K q)²/2 + 8τ + 8e.

The lower end drops the positive density square. The upper end takes D = Q, so has no residual penalty. B0 uses the trial compression and a polynomial inverse approximation. It need not coincide with the exact band quantity B(s) of the first part. This is Proposition 1 with the operator perturbation in Proposition 3. The frame term at the upper end is conservative and can be omitted by its sign.

## Nonorthogonality and N

The compression is a generalized eigenproblem. Replacing S by I in min-max would lose the factor 1+ε. In the residual the squared norm of S^(−1/2) costs at most 1/(1−ε). The shift in M is −νS, including off-diagonals. In its square the term is −2ν Tr U*H̃U + ν² Tr S. For symmetric X the residual trace is this shifted square minus 2 Tr XM plus Tr XSX, with S in the middle.

Tr QL = Tr S^−1 M. The identity S^−1 = I−F + F²S^−1 leaves a positive remainder bounded by F²/(1−ε). Its trace against M lies between −mbar Tr F²/(1−ε) and zero. No commutation of M and F is required. Including spin gives exactly the frame charge in the interval.

For particle number, Tr UU* = 4 + Tr F. For D0 = U(I−F)U*, Tr D0 = 4−Tr F², and Q−D0 = Y F² Y* ≥ 0. Hence the integrated surrogate has N = 8−2q, about 7.99999998857. The actual trial state Q has N = 8 exactly. It is Q that pays the shift and both perturbations. This explains why multiplying the shift by the integrated surrogate charge would be wrong. Every reciprocal shift is unitary, so the density error from this replacement is at most 2q per coefficient. The zero coefficient costs no Hartree energy. The approximation used to construct trial data in make_trial.py can treat the original columns as orthonormal. The proof recomputes their Gram matrix after integer rounding.

## Symmetry and images

The translation above gives the same character as D1 after changing from column to row notation. For N the input indices receiving minus signs, σ(mT) = σ(m) − 2Σ_N m_i. This equals δ(T)(σ(m)−2Σ_E m_i), giving the two trigonometric laws even at zeros. The proof of (b) by generators works. The differences of 111 and the other listed triples give the three doubled axes and adjoining 111 supplies all odd triples. Alternatively, wherever cosine vanishes use sine and multiplicativity of δ. Taking T′ = T^−1 gives (c). D2 is needed for a sign-changing stabilizer. If no coordinate is zero, the product of the coordinates forces δ = 1 for a stabilizer. If a coordinate is zero, flipping just it kills the star when cosine vanishes. This agrees with the file and with dm.killed.

Π_T is a real unitary. The diagonal kinetic energy is invariant after relabeling. For the convolution entry the product of the two signs is the sign of the difference. The sine column acquires an extra δ, which squares away. Thus Lemma 1 holds. It would also hold with different diagonal weights **in the cosine and sine basis**, not generally with unequal weights on the two original sites. Inversion and the real coefficients give real symmetric fibers. Real trial columns are allowed even with complex competitors.

The image prescription is a definition. Right multiplication by diag(1,δ) does not affect the approximate outer product. It transports its error, S, M, the residual norm and the density prescription without requiring analytic continuation. On boundaries, including collapsed cube faces, choose any preimage measurably. Uniform bounds hold on each copy. One can check coverage directly. The zone in the ordered sector is 0 ≤ z ≤ y ≤ x ≤ 1, x+y+z ≤ 3/2. These planes follow from 200 and 111 and their images. All longer vectors give redundant inequalities since the maximum radius is √5/2 and their lengths are at least √8. Coning the outer quadrilateral LKWU split along LW and the triangle XUW to zero gives the three tetrahedra. The exact separation test in wedges.py is also sufficient by inspection. It is a separate certificate, not a call made by join. It checks all box-overlapping translates, with integer separating forms, and total volume. The share is each wedge volume divided by the irreducible volume, not 1/48 for each.

The fiber correlation at GT acquires χ_T(G) because the two factors at J and J+G have product sign χ_T(G). This applies to Q and D0 since their band matrices are unchanged. At fixed G the image therefore samples GT^−1 with sign χ_T(GT^−1). After reindexing, (c) gives exactly Σ_T χ_T(G) σ_W(GT)/48. Applying (b) proves covariance of this average. There is no further spin factor in the averaging operation.

Testing χ = 1 on 111 under a single flip already fails for both the trial s and the cosine. With χ omitted only at density averaging I got +0.85537507 at 111 instead of −1.70477683 for Q and an h-distance 1.50307. A permutation-only average is constant on this star. It fails the independent signed representative check. That check is a necessary symmetry test. It cannot detect all errors in an average, for example an erroneous scalar multiple or a zero result. If all sign-sensitive entries vanish it need not distinguish an unsigned average. Symmetry of v alone also cannot count atoms.

## Projectors and e

The first-pass A was for one complex column with √h included. In the real pair the paper's A is √(2/h) times that, 0.181312981554877, h = 19.04568358 Ry. The pair is the unitary sum and i times difference of the two complex columns over √2. Neither the norm bound nor the energy needs a further factor two for the sites. The real representation is also valid on the zero row.

For clarity, I reconstructed the near and far estimates independently because the underlying generic projector module is absent. Let l = d+1, ρ = u√5/4, kmax = 2ρ, u = 2π/a here. On the real line the exponential remainder is bounded by |(k−W/2)·x|^l/l! using the integral remainder. In the squared spatial norm its moment is S_l = (2l−1)!! (R²/2)^l. With the Gaussian weight exp(2α|x|²) this becomes S_l (1−2αR²)^(−l−3/2). Poisson summation of the full row norm gives the zero displacement integral and translated correlations. Cauchy-Schwarz with the weight costs exp(−α|D|²/2) for a translation D. For the second site the displacement has odd coordinates in units a/4 and sum fixed mod 4. The four closest displacements and the 16j+8 bound in Lemma 1′ follow by fixing the first two odd coordinates and using the sum to fix the last sign. For the same site one sums the nonzero fcc vectors. A quadratic form on a unit vector of the two sites has cross factor at most 2|c1 c2| ≤ 1. Thus the squared bound on kept rows is h(ρ^l/l!)² times S_l plus the weighted image contributions inside the same parentheses as S_l. One can minimize the two image bounds separately. Setting l = 0 with prefactor one gives the norm bound.

For the omitted rows set y = (Kp−kmax)² and b = 3/(2y) < R². Majorize Φ(t) there by Φ(y) exp(b(y−t)), t = |k+G|². The trace uses both atoms. Poisson summation bounds the Gaussian sum divided by Ω by (1+Σ_{D≠0} exp(−|D|²/(4b)))/(8π^(3/2)b^(3/2)), D in the direct lattice. This gives the B of Theorem 2 including the factor 2h. The code uses the separate same-site and between-site norm estimates through the diamond replacements for the generic functions. Squared errors on disjoint row sets add. In floats I get norm 4.364136314, omitted bound √B about 8.16×10^−23 at 36 bohr^−1, and total δ for the columns 2.0492865×10^−10 and 1.0314889×10^−11 at degrees 8 and 9. The relative between-site contributions to the two moments are about 0.05753 and 0.11973. Ignoring them is unsafe. I used the 24 choices 2αR² = j/32 from j = 8 through 31 and counted the first same-site shell explicitly. These numerical reconstructions use ordinary rounding.

The one-dimensional recurrence is the derivative identity for exp(−y²/2), with the variable scaled by R u. Its three factors multiply one amplitude-phase factor. Write u0 = 2^−53. For the computed product p the three rounding errors have absolute underflow budget D = (257²+257+1)2^−1075. The exact product of the floating factors is bounded by (|p|+D)/(1−u0)³. The relative perturbations of the four inputs and the three products cost [(1+2u0)^4−1+(1+u0)^3−1] times that bound. Add D and 4·257³·2^−180. This fits 12u0|p|+2^−150. The nearest test is a bound against the float, sufficient even when a factor is zero. Scaling by 2^56 is exact here and rounding adds at most 2^−57. The code's 32u0 and 2^−140 dominate.

The Frobenius estimate is the triangle inequality in 2 times 60375 entries per monomial. For the sum of computed squares, every branch has fewer than 4·60375+2 rounding steps, even counting an addition to zero. Every squared underflow is covered by adding count times 2^−1075 before multiplication by 1.01. Nonnegative subnormal additions are exact and (1−u0)^−count < 1.0002 up to 10^12. This uses the stated ordinary binary64 operations. All three coordinate maxima about W/2 are 1/2. Sum the weighted norms and multiply by √h. With Qp = P√h, the difference of the products is (Qp−Q̂p)Qp* + Q̂p(Qp−Q̂p)*. Thus ω = δ_columns+η gives e ≤ ω(2||Qp||+ω) using the upper norm estimate. This gives approximately 1.78965×10^−9 and 9.1015×10^−11 Ry. It lowers the fifth-level guarantee once by e and widens each energy end by 8e. The fourth-level report has its own +e.

As an independent numerical check on η, I summed squares of the three real Gaussian series products on the sphere, using cos²+sin² = 1 to combine columns before summing and applying the same safety factors. I get 1.11549253×10^−13 and 1.12679634×10^−13. The test saying 2^−44 is **more** than the table gives is backwards. It is 5.68434×10^−14. Its broad e brackets can still pass.

## Top between grid points

On the cube each component of k is affine in any one cube variable with the other two fixed. The individual degrees of M are at most (40,32,28), so the 41×33×29 extrema grid recovers its coefficients. The two endpoint halves in the cosine transform are in the correct places, one for the sample and one for the output mode. The axis permutations in along preserve the remaining order. Subtract I only from the constant diagonal coefficient of S. Summing Frobenius norms bounds the sup operator norm, with off-diagonal squares counted twice. The separate evaluation grid has 81³ nodes per wedge. For four bands the floating top eigenvalue only chooses a shift. Positive pivots for the shifted negative matrix by ball elimination prove strict positivity by the Schur complement criterion. Uncertain pivots do not count.

For a fixed unit vector v consider v*Mv in the angles θ. Its second derivative in direction i is bounded by Σ_j j_i² ||C_j||_F. In one interval the interpolation error is bounded by half the product of distances to the two endpoints times the second derivative bound, hence by h²/8 times that bound. Telescope I−I1 I2 I3 coordinate by coordinate. Each linear interpolation is a sup-norm contraction and the combined interpolant is a convex average of corners. Take the supremum over v last. This proves the allowance (π/80)² Σ_j |j|² ||C_j||_F / 8. No eigenvalue differentiability or extra factor four is needed.

I repeated the two grids in floats with my own operator. For this check I approximated the Gaussian cross term by degree nine about W/2, transformed the ten independent entries of S−I and M, evaluated on all 81³ nodes and tested candidate maximum levels by positive definiteness. This is a comparison to the polynomial calculation, without the program's ball widening.

| wedge | ε | mbar | weighted sum | grid top of M | allowance | μ |
|---|---:|---:|---:|---:|---:|---:|
|0|0.001196377|3.2674874|5.113254|−0.002599632|0.000985660|0.001613972|
|1|0.001206326|3.2881946|5.273784|−0.002599632|0.001016605|0.001583027|
|2|0.000976868|3.0440687|4.387363|−0.002599632|0.000845733|0.001753899|

The worst μ compares well with 0.00158302586649. The maxima were at the collapsed Γ face. At 40 steps the wedge 0 allowance is about 0.00394264. With ν = 2.1175 the grid top near −0.0000996 gives μ near −0.0038430. This supports the reported refusal. A higher ν changes M by −Δν S. Near cancellation in δ is guaranteed for the optimal uniform μ up to 2εΔν/(1+ε), with no such guarantee on how a new numerical estimate or X behaves.

## Exact quadrature and residual assembly

Let m be the individual degree of U, h = max(2,2d), x = 2m+2. The total degree d projector after substitution has individual degree at most d since the sum of its exponents is bounded by d. The operator degree is at most h. The actual X is defined by the symmetric array of **truncated** Chebyshev coefficients of M, at most x on that axis, with binary64 midpoints regarded as exact. Its choice is fixed across slices. The following degrees are before multiplication by the Jacobian.

| integrand or part | individual degree bound |
|---|---|
| S and M | 2m and 2m+h |
| Tr (2I−S)M | 4m+h |
| q and each entry of c(2I−S)c* | 4m |
| Tr U*L²U | 2m+2h |
| Tr XM | 4m+2+h |
| Tr XSX | 6m+4 |

The mixed term is at most the maximum of the two square terms by taking their average. This covers every pair of projector columns, including the degree 2d projector Gram inside the squared term. With d = 8 the maxima before weighting are (76,52,44). All three tetrahedra have the same normalized Jacobian 6u²v on the unit cube, with a further 1/8 on [−1,1]³. Thus (78,53,44) fit (79,53,45) at orders (40,27,23). The alternate triangular prism in the generic code would add (1,0,0), also sufficient, and is unused. Gauss exactness refers to exact nodes, weights and polynomials. The code encloses these operations in balls. Unit mass alone would not establish the degree claim. If X were literally M as the README says, the XSX degree bound would be 6m+32, which would invalidate this argument.

I traced the contractions. With P0 = |G|²+v, z·g = 2k·G and t = |k|², the local square has P0², twice the P0 and z·g cross term, all six g products with mixed entries doubled, and 2t Mloc−t²S. The additional square trace is h11_Ry times the Frobenius pairing of y = P̂*U with 2P̂*Hloc U + h11_Ry (P̂*P̂)y. The (0,1) and (1,0) entries of the two-column Gram coincide and are both used. The exponent sums in overlaps accumulate ordered pairs, so a monomial collision loses no multiplicity. The ν subtraction is made after combining local and projector terms. The loops use four bands from the actual array, including all 16 ordered pairs and 64 triples for XSX. Frame.slices uses the array band dimension despite its docstring's reference to atoms.

The convolution in core.grams retains the squared norm outside the frame sphere. Its computed radius covers the Minkowski sum by the triangle inequality. The rectangular box and nonzero count test give a further check. In columns.overlaps rows outside the box give zero local convolution and row order is checked on the common prefix, whichever sphere is larger. The two uses of rounded v*u widen all affected inner products by Cauchy-Schwarz with norm error at most √rows·2^−59. For two rounded factors the additional quadratic error is included. Omitting distant rows merely because U vanishes there would be unsafe.

## Potential, τ and (W)

I accept the given gap theorem. I checked the transfer separately. The code of diamond_gap adds τ_gap to β′ in α before the common-subspace estimate and the curvature loss of Lemmas 6′ and 7. It appears in the outer denominator too. The common T is chosen once per cell. For v′ the signed symmetry propagates the result before changing potential. At each included nonzero G the error from v′ to a member of (W) is bounded by the rounding distance to w⁰ plus one unit 2^−56. Outside it is bounded by |V_G|. Reality of the function, through conjugate pairing, allows Weyl even for a nonsymmetric member. There is no assumption that a general w obeys D1.

The sign test, complete stars, killed zeros, real even lookup, zero mode omission and per-star comparison give v ∈ (W). At a zero forced by symmetry the error is zero. The distance to w⁰ is bounded in operator norm by the coefficient one-norm τ. For n = |m|², the local radial magnitude is exp(−gn)(A/n+B+Dn) with nonnegative constants since C1+3C2 < 0. The bracket grows at most by (n+1)/n. The count bound 2(2√n+1)² has the same growth bound. Multiplication by the two-atom bound 2 and the geometric remainder at 8000 is valid. This checks D3 including C2.

I recomputed with 60-digit decimal arithmetic and the star multiplicities. The first w⁰ values at 111 and 220 are 0.50319221962944732 and 0.36872289794388380 Ry. The largest rounding is 0.4994006424 units. I get 5.77761226×10^−14 for the rounding sum and 2.14995136×10^−10 for the D3 tail with ratio 0.94874143. Their sum 2.15052912107624×10^−10 agrees with τ. Using the stated 40-bit rounding for v′ I get separation 3.78029935×10^−9 versus τ_gap about 3.99554154×10^−9. The test out to 2nq checks a partial coefficient sum, not a lower bound on operator norm nor the rest of the tail.

Since v itself is covered, only e is paid in β. For w⁰ the fourth-level bound is ν−μ/(1+ε)+e+τ. For v omit τ. Both operators have λ5 ≥ β′, so the two gap lower bounds are δ and δ−τ. Both round down to 0.0852811 and the fourth-level bounds round up to 2.1184189. These are indirect bounds on trial operators. For arbitrary runs β > 0 alone does not imply that w⁰ has λ4 below ν or even below β′ if τ is large. trial_gap explicitly requires the latter inequality.

## Density distance

The integrated reduced matrix is C = ⟨c(2I−S)c*⟩ on the three wedges with their shares before applying the group. Write B for the 110 stored columns here. Even a poor factor guess Z is admissible. The first trace norm error is bounded by ||B||² √r ||C−ZZ*||_F, with ||B||² ≤ 1+||B*B−I||_F. The rounded Z is exactly on the stated binary grid and the integer product residual gives d ≥ ||BZ−b′||_F at b′ = b 2^−44. The second trace norm error is at most 2||b′||_F d+d². Both are doubled for spin. Integer correlation rounds each column with error at most 2^−57 before spin. Group averaging preserves a uniform modulus estimate. This explains the η added as c_K η to the computed norm a, separate from the 2 c_K q for Q.

Each correlation is supported in |m|² ≤ 4 max n = 2432. The code enumerates 125445 vectors including zero. It excludes zero in the Coulomb norm. It subtracts s on the common prefix with the group order included and retains the rest of the correlations. The dictionary of squared differences includes zero-valued shells, so the sum giving c_K counts those too. Conversely if s extends beyond the difference sphere the final loop adds h|s|² on those vectors. The errors from factoring and rounding have no support there. My c_K = 7.559642447892 and 2 c_K q = 8.64251×10^−8. I measure about 8.08×10^−14 in squared h-norm from |m|² > 662 for Q. Small as it is, dropping it would understate the distance.

## Constants outside E

I get −0.0709349933076 Ry for the local constant. Expanding the smoothed Coulomb term after subtracting the bare singularity leaves +2πZ r_loc² per atom in the Hartree transform. Add (2π)^(3/2) r_loc³(C1+3C2), multiply by two atoms, by 2/Ω for Ry and normalization, and by eight electrons. This term is fixed by number alone. A common neutral Coulomb convention is required for the separate singular terms.

My ion-background Ewald value is −25.5741865897804 Ry. For splitting parameter t I used the ordered pair sum of Zi Zj erfc(t d)/d over lattice translations, omitting self at zero, plus (4π/Ω) Σ_(G≠0) |Σ_j Zj exp(−iG·rj)|² exp(−G²/(4t²))/G², minus 2t Σ Zj²/√π and π(Σ Zj)²/(Ωt²). The ordered sum already includes the conversion to Ry. I enumerated direct translations in half-lattice units with even coordinate sum and reciprocal triples of one parity, coordinates −20 through 20. At t = 0.5, 1 and 1.5 the totals agree to 12 decimals. Only the fixed ions and the compensating mean charge enter. Together the constants give −25.645121583088 Ry approximately. Neither is a correction to the stated interval for E.

## Why the width changed

There is a precise way to compare the X choices. Write H for the operator used in a given comparison, M_c = U*(H−c)U and Xopt = S^−1 M_c, where “opt” denotes a least-squares choice. Then

    ||(H−c)U−UX||²_F
       = ||(I−Q)HU||²_F + ||S^(1/2)(X−Xopt)||²_F.

For X = M_c the second term is ||S^(−1/2) F M_c||²_F. This proves the approximation in the README to a relative factor between 1/(1+ε) and 1/(1−ε). A smaller value at c = ν is a numerical fact here, not a general monotonicity result. The best X need not be symmetric or polynomial. With a shifted residual the best X is S^−1 U*HU − νI.

I changed c, X and Gauss orders with **the same decoded columns**. In this table R is in 10^−8 Ry², q in 10^−9. X = M_c is evaluated at the nodes before any Chebyshev truncation. The last digits are diagnostic.

| rule | R at c = 0 | R at c = 2.12 | minimum R | q |
|---|---:|---:|---:|---:|
| 8³ | 5.3936 | 3.9892 | 3.8193 | 5.93397 |
| 10³ | 5.9666 | 4.0800 | 3.8844 | 7.65990 |
| 20×15×13 | 5.2510 | 3.8900 | 3.7253 | 5.71626 |
| 26×17×13 | 5.2510 | 3.8901 | 3.7254 | 5.71622 |

Thus the two reductions in R are 0.7156 and 1.3609 in those units. The q change is also reproduced. The residual coefficient is about 23.48, so the combined reduction in the residual charge is about 0.488 microRy. The overlap charge falls by about 0.025 microRy. This accounts for the difference from the revised estimate to its quoted precision. The original 1.47 and the revised 1.53 microRy estimates should be distinguished. The range 1.03–1.91 is the original range.

There are three qualifications.

1. choose_x discards modes beyond (26,18,14) and rounds the retained midpoints. Its target is M_ν. My floating cosine transform gave a sum of discarded coefficient norms of order 5×10^−12 or less up to numerical noise. By the triangle inequality a perturbation in X of size t in Frobenius norm changes R by at most 2√R √(1+ε)t + (1+ε)t² if t is uniform. At this scale truncation is immaterial to the main discrepancy.
2. residual_float.py reads c but gets the basis, reduced Hamiltonian and outer terms from a separate Columns object. It sets S = zᵀz in that basis. make_trial.py writes the basis rounded to 2^−34. No identity to the actual loaded rounded basis is proved. Even the number of columns is read separately from the trial. The study is useful as an estimate. It does not compute the residual of precisely the certified frame. This is a missing explanation for the small remaining difference.
3. In my calculation on the stored basis the finer rule already gives the rounded wedge R values of the proof, without using the checker's rounded projector table. The README's three float values average to 3.889675×10^−8, about 4.67×10^−12 below my refined result. A perturbation bound on the projector alone using e and ||U||_F ≤ 2√(1+ε) gives a change of order 1.5×10^−12 or less in R at fixed X. Rounding the plane-wave coefficients matters at this scale because kinetic energy multiplies high rows. For scale only, independent uniform rounding noise in four unit bands would contribute about 4·2^−68 Σ_(|m|²≤608) |G|^4 /12 = 2.11×10^−12 in the pure kinetic square. This is no proof of the cause. I cannot split the remainder exactly without the unrounded columns and the other float program. A difference of successive integration rules also does not prove either one's error.

## What the verdict and tests can miss

The spin-included sum from the blind calculation was about 11.27484702. Subtract 8ν = 16.96 to get about −5.68515298. The record has −5.6851529842779 and my independent |s|²_h is 2.991363145072472 using decimal arithmetic. Halving the recorded trace puts B0 at 12.6217419353, doubling it at 4.0940124589. Both are gross failures. The local expression, its cutoff and the complex-atom normalization checked in the first part agree with the source and with the independent frame calculation. I deliberately dropped the C2 term in the fixed trial state's potential expectation. It changes the energy by −1.14095848 Ry. This checks a specific shared-formula risk. Agreement cannot exclude every conceivable compensating formula error.

Here are further blind spots I found by following both test files.

* Return the correct a but half the correct c_K in density_distance. The small-case comparison checks a and takes c_K from the checker itself when rebuilding the ends. The join trusts that same c_K. No supplied assertion checks the shell sum. On this record the unrounded upper end moves inward by 6.63×10^−13 Ry. This is a wrong estimate as a general argument. The interval would still be supported in this case by dropping the positive frame allowance at the upper end, a saving of 3.76×10^−8. I did not find this mutation in the code.
* For a larger example, omit the exterior local square only in the many-chunk case. The small energy case never reaches that branch. The join tests the supplied R, not its formation. My exterior local square averages 1.01655×10^−8 Ry², so subtracting it in isolation would still leave a positive R and spuriously improve the lower endpoint by about 2.39×10^−7 Ry. This is a sensitivity calculation. There is no such omission in core.grams. Even dropping all exterior contributions consistently needs a separate error bound.
* If an implementation zeroed only a nonconstant sine coefficient of total degree eight, symmetry would still check the same trigonometric identities, the constant term at W/2 would still match, and the d = 2 direct tests could not see it. The degree 8 and 9 test calls operator_error with a supplied η and does not construct that table. The proof of the coefficient rounding would then be broken. The actual code forms all monomials.

The last examples are source-level counterfactuals. I did not execute the supplied tests. My numerical changes used my own code and the recorded inputs.

## What a fresh join establishes

The CLI can print two different PROVED messages. The early PROVED is a **gap** message. It can appear even if the energy half later refuses. Only the last energy statement counts for the interval. The ordinary CLI exposes no test switches, alternate gap record or subset of cells. It decodes one byte string, validates the energy fields first, builds the gap trial from the same arrays and passes the same β′. The calls, reconstructed ordered mesh, count 3m³, row identities, absence of failures and positive finite margins are checked twice. A NaN margin fails the chained comparison. This relies on the correctness of cell itself, including its vertex checks. In particular a minimum taken over unvalidated NaNs would be insufficient. The stub in the join tests deliberately illustrates that positive row summaries alone cannot prove what happened inside a cell.

watch retains the results of read, potential, table and operator_error. The second invocation of read here is the watched one. The identity of the density passed to potential, representatives, all signed integers, digest, units, lattice, counts and model constants are compared. The independent checks on the potential and W/2 columns are substantive. This is not a second verification of every operator entry. For u² and h a difference ball containing zero is **overlap**, which may be undecided as equality. For example [h−1,h+1] also contains h+1/2. Shared exact fractions and the constructions prove the values here. The overlap tests alone cannot do so. Likewise the before/after comparison is of summaries and repeated checks on references, not a bytewise immutable snapshot. No code in the supplied computation changes the watched inputs between uses in a way that would affect the result.

For the actual inequalities, needs on ball comparisons require proof in the safe direction. Under an undecided strict inequality the pivot is retried or the computation fails. account uses fractions for its final comparisons. Denoting high and low ends by subscripts, it uses

    D = β′−e_high−ν + μ_low/(1+ε_high),    lost = 1−ε_high.

It rebuilds B0 from the trace and opposite ends of the Hartree square, checks e, τ and that square against the watched objects, and uses high ends of the nonnegative inputs to calculate each cost. The exact lower end must be at or below the rebuilt safe lower bound and the upper at or above the safe upper. Its tolerance limits extra outward movement only. It checks both 14-place decimals outward. There is no inference of equality from overlapping balls for this accounting.

I parsed record.json, including every gap row, with standard Python and recomputed these comparisons using Fraction. I got 192 distinct corner sets, 64 in each wedge, consecutive row numbers and four vertices per row. The reported minima agree with the vertex minima and all margins were positive, least 0.012814432382583618. I did not recompute their gap proof. The state list is empty. All ten program digests for which files were supplied agree. The six absent modules are gaproute_bands/{gap,gap_cells,gap_floats,gap_lemma7,gap_model}.py and gaproute_projectors/bounds.py. I cannot attest their contents, including the generic shell-counting and near-part routines, or audit their behavior on arbitrary options. I take the supplied gap premise as instructed. The record has no per-wedge energy slices or proof of execution.

| quantity from my account | value |
|---|---:|
| B0 | 9.77916544318588 to 9.77916544318591 approximately |
| δ | 0.0852811167328 |
| residual below | 9.13417608436×10^−7 |
| frame each side | 3.76374679448×10^−8 |
| density above | 1.18034392528×10^−10 |
| potential each side | 1.72042329686×10^−9 |
| projectors each side | 1.43171740738×10^−8 |
| allowed outward slack | 2.95707×10^−20 |
| extra outward beyond my exact sums, each side | 1.85288×10^−22 |

The exact values pass the directional tests, including both fourth-level formulas. Outward rounding reproduces **9.77916447609320 ≤ E ≤ 9.77916549697901**, width 0.00000102088581 Ry.

### Hostile trial or options

The loader disables pickle and rejects duplicate array names. There are strict keys, scalar and array types, shape, parity-list, size, finite and killed-star checks. The integer magnitude check uses Python integers including at −2^63 and tests the shifted bound before shifting. Frame floats become exact binary data. A bad frame can lose precision or fail the definite comparisons. It is not trusted as an eigenbasis. Positive sizes and finite data alone do not give resource safety. Huge dimensions, bad option ranges and memory pressure can cause exceptions instead of a clean UNKNOWN.

I checked the following arithmetic defenses, assuming ordinary implementations as declared.

* |u_ij| ≤ 2^35, nk < 100000 and nq < 8000 keep the squared-norm and coordinate multiples safely in range. The shifted trial and potential products in the long integer convolution are bounded by the exact Cauchy-Schwarz test before digit extraction. The 96-bit slots leave two spare bits before bias and rounding. The sum shape prevents polynomial index carries. Signed negation in packing is on bounded arrays.
* Gram inputs below 2^62 are split into signed limbs of magnitude at most 2^20, with a final limb check. Each conventional dot product of 8192 terms has absolute partial sums at most 2^53. At most 256 blocks sum below 2^62, and recombination shifts are on Python integers. The modular test is supplementary. The two-column overlap code uses the same safeguards.
* The density residual uses integer limbs split at 18 and 31 bits with fewer than 1000 terms, hence partial products of matrices fit int64. The guessed Z is rounded on a 2^−62 grid before use with |Z| < 2. The orbital integer guess is below 2^50 before rounding. Cauchy-Schwarz gives the per-column rounded total bound tested before summation. A signed T with |T| < 2^62 has high part of magnitude at most 2^38 and low part below 2^24. Each sum over 48 fits easily and the recombination is arbitrary precision.
* The three shapes can differ. The orders used inside the loop are derived afresh for each shape. The reported gauss_points field describes only the first. A very small or malformed --steps, --degree or --reach is not uniformly rejected by argparse. The grid needs a positive denominator and nonempty nodes, the monomial array needs a constant, and the tail bound requires a sufficiently large sphere. An exception before the final statement is not a proof. Changing β′ or ν requires the gap and energy tests again.

I found no path from a malformed numeric trial alone to a false unconditional energy verdict in the supplied code under its arithmetic assumptions. This is a source review, not a universal execution guarantee about all dependencies, file systems or option sizes. The gap assumption given for this file does not itself certify any other trial.

## State directory and conditional verdicts

The state key includes names, dtypes, shapes, array contents, ν, degree, reach, steps, test switches and the energy source digests. Its directory uses the first 24 hex characters. Omitting β′ is legitimate because neither stored grid values, X nor Gauss slices depend on it. The gap is rerun. Resuming with different X is checked by its serialized digest on Gauss parts. Missing X with saved integrals is refused. Missing individual slices are computed. Freshly computed balls pass through the same pack/unpack representation. Dyadic center and radius reconstruction at higher precision followed by interval widening is safe.

These are **trusted** files. The directory name is not evidence of the origin of the contents. For example, in an otherwise genuine continuation replace just the first integrated trace contribution in wedge0-gauss0 by a large exact positive number, leaving the mass, R, q, reduced density and X tag intact. The energy moves by 2·3/8 times the change, with no corresponding mathematical change in E. There is no relation checked between that entry and the stored grid. account simply uses the resulting trace for B0 and both ends. Even a change of 1000 Ry in that slice would put the numerical interval far above an elementary variational bound. Four fixed distinct waves from 0 and the first shell give zero nonconstant density, kinetic energy at most 8u²(√3+√5/2)² and nonlocal energy at most 8·4.365², together below 210 Ry. A large dyadic change can preserve the other arithmetic comparisons. This is a counterexample to trusting arbitrary saved data, not to the printed implication.

Store.read records each name before using its JSON. If any were read, the final line says PROVED **if the parts read from the state directory are right**. It is possible to see those words and false numbers or numbers based on another run. I found no route for such a returned part to be silently counted as freshly computed. There is no unconditional energy proof in that case. The preamble of the proof's section 3 should explicitly carry this condition and the arithmetic assumptions, as the argon statement does. For the supplied record this issue does not affect the endpoints.

## Other claims in the README and PROOFS.md

The following are corrections or limits on the scope of the statements. They leave the reported energy interval intact.

* **Cutoff and units.** The README expectation says 36·2π/a for the projector cutoff. The argument of tail is in bohr^−1. At 36 bohr^−1 I count 60375 rows, since (36/u)² = 1491.43026. At 36u I count 48869. The row count and error estimates match the former. In particular the proof table's 36 is a physical inverse length.
* **Frame and density.** The parenthetical in Lemma 2 about making the frame orthonormal in the program describes the wrong computational object if read literally. Orthogonalization does change the density. It leaves the transformation law intact. The code integrates D0 and bounds its difference from the orthogonal projection. Likewise the README's a is an upper bound for the surrogate distance. Its q and R are means of squares. The error bound unchanged by signs is the uniform coefficient error propagated through averaging. The actual distance to s can change radically.
* **Role of χ.** It is the translation, not simply exchange of the sites, that gives the sign. For example inversion exchanges them with χ = 1, while a two-axis flip can give −1 without exchanging them. Lemma 1 itself has no s except through v. Changing only an unused s cannot falsify that lemma. Dropping χ in an operator component generally breaks the argument. It need not do so for every possible zero coefficient or identically zero term.
* **Tests of the columns.** symmetry checks the phase identities and the number of columns. Removing a column fails. Keeping the shape and setting the sine values to zero passes that test, although the center comparison in join and the small direct comparison see it. The two different planted errors should be distinguished. A half-weight cosine potential or half of the real two-column operator models the real part of one site's contribution. One actual off-center atom also has an imaginary part. The tests called “one atom” change the weight and do not implement the full complex one-atom operator.
* **Coverage of direct.py.** The numerical core can be imported without project code, but its main imports energy and make_trial. The all-image and shifted-origin test compares direct with itself, at a single seed point per wedge. It takes all 48 only on wedge 0, every seventh operation on the other two. The other code is compared at base points and through separate phase and integral tests. The one-point-fewer test asserts disjointness for R and overlap with one more. It does not assert equality of the other integrals. In the small case the lower degrees do explain exactness of energy and q after the reduction.
* **Shared mistakes.** Changing a constant in both halves can be caught by MODEL. Omitting C2 in the shared formula while retaining the constant cannot be caught that way. “Seen by direct.py only” is no guarantee of detection. A small-case comparison exercises a limited set of rows and degrees. The tests against direct.below supply floats, not certified lower bounds. The account detects a zero e at its source by positivity and a changed e by consistency. It has no independent proof that a small positive e is big enough. The partial τ test detects a completely lost tail here. The literal assertion that it catches any lost tail is too strong when the sampled shell sum is zero or hidden by other overestimates.
* **Precision and scope.** “Every number is a ball or an exact fraction” needs exceptions for integer work, rounded floats, guessed factors, eigensolvers, the gap code and diagnostics. The trusted arithmetic assumptions in the record are more specific. The X choice and the revised width estimates are addressed above. A grid maximum of a shifted trial compression plus ν by itself is not the top of the fourth exact band. A sampled difference of 2×10^−7 Ry is no error bar. I did not reproduce the cited self-consistent mesh calculations or isolate their error sources. The observed excesses over the interval are consistent with coarse quadrature. They do not by themselves prove the cause.
* **Fine run and history.** A decomposition of the residual for one frame does not prove that extra columns or degree could not lower the width. The minimizing frame might change the high-wave residual too. The timing, file regeneration, prediction chronology, test runtimes, old refused run, 368 changed coefficients, existence and performance of another trial and prior reviews are reports or forecasts I could not authenticate. The refusal is numerically plausible from my grid. A regenerated file is certified only by a fresh successful check or valid matching continuation. Nothing bounds the change of width for arbitrary regeneration.
* **Record handling.** start_record first replaces the old contents with a “run did not end” marker. The final rename protects that marker against interruption during the last write. It does not preserve an earlier successful record through an interrupted rerun. The initial same-file test covers the final pathname, not every possible alias of the temporary .part name. The proof is about the computations, not the durability of a record. The top-level result's “no part was read from disk” is meaningful only for saved computation parts and is reported by the empty state list. A JSON report cannot prove this independently.

## Independent frame test and upper energy

I used no project imports in these calculations. I decoded nk = 608, 110 columns, all shifts zero, 15665 waves. For row j of the basis and wave i the packed index is 15665j+i. Reassemble eight little-endian byte planes, zigzag decode and multiply by 2^(shift_j−34). Each c array is binary64 in shape (13,9,7,4,110). I contracted the three Chebyshev directions at 2u−1, 2v−1, 2w−1 and retained the full 110-column overlap. My basis B gives U = Bc with c written as 110 by four.

I used my first-pass atomic operator with the local series cut at 662 and no dyadic rounding of the potential. I implemented a radix-two Fourier transform on 64³ reduced indices for the convolutions and correlations. This size is sufficient even though the enclosing boxes can wrap. Two distinct points in the product support cannot alias because their distance in m coordinates is at most 2(√608+√662) < 64√3, the shortest nonzero periodic image. I also checked distinct slots on the entire sphere |m|² ≤ 2550. Its 134963 points include the whole local product. I retained the exterior local square separately.

I formed real Gram matrices of B, Hloc(0)B and m_i B. To evaluate the projector overlaps efficiently, I kept the Gaussian scalar exp(−R²u_unit² |k|²/2) as an exponential with k in Cartesian lattice units and u_unit = 2π/a. I expanded just the factor exp(−R²u_unit² m·(k−W/2)) through degree eleven and used moments of the two complex site phases and the centered Gaussian. The same moments with one extra power give the mixed kinetic terms. I discarded centered phase components of magnitude below 10^−22 in these sums. I used |m|² ≤ 1024 in those moments and summed the two-column Gram separately by products of one-dimensional Gaussian sums, for each parity. This is an independent numerical approximation. I did not recreate the checker’s integer Taylor table. I evaluated the squared residual from the full squared norm minus Tr M S^−1 M for the best fit, plus the nonnegative excess for the chosen X. In particular the result for M_ν below approximates the checker's choice and is not itself an enclosure.

There is cancellation in that subtraction. An initial ordinary accumulation gave 4.188712×10^−8 on wedge 0 and mean 3.890038×10^−8. Summing near Gram products in blocks of 128 and accumulating the Gaussian moments from small tails inward moved the mean by about 1.0×10^−12, important at the scale of the recorded ball. The following table uses the latter method and 26×17×13 Gauss points. The last column comes from the README. The JSON records only the combined R and q.

| wedge | my q ×10^9 | my R ×10^8 | my best R ×10^8 | reported R ×10^8 |
|---|---:|---:|---:|---:|
|0|5.494144596|4.1888162|4.0156608|4.1888|
|1|4.988825628|3.7606854|3.6078256|3.7607|
|2|7.140411011|3.6363126|3.4662229|3.6363|
|mean|5.716216587|3.8901412|3.7253631|3.8901|

At 40×27×23 on wedge 0 alone I got q = 5.49414459586×10^−9 and R = 4.18881628×10^−8. The weighted refined mean R lies inside the recorded [3.89011898,3.89016521]×10^−8 to the displayed precision. My mean q was 5.71621658662×10^−9 versus 5.71621658661835×10^−9. The individual q degrees need only (26,17,13) for exact integration. The larger rule is a check on the residual.

For the whole frame I integrated 2 Tr S^−1 U*HU and separately the shifted surrogate. After the Hartree subtraction I get respectively 9.7791654374915 and 9.7791654431906 Ry. The latter agrees with the recorded B0 to about 5×10^−12 Ry. Omitting overlap correction altogether and using 2 Tr U*HU gives 9.77916579332 instead. To obtain the density I integrated c S^−1 c* with the wedge weights, diagonalized this matrix in my own code, formed the correlations by Fourier transform, doubled for spin and averaged the 48 translated images. I repeated with c(2I−S)c*. The charge and distance checks are as follows.

| state | charge | h-distance to s |
|---|---:|---:|
| Q | 8.0000000000006 | 1.52743805×10^−5 |
| D0 | 7.9999999885678 | 1.52768021×10^−5 |

The surrogate distance is just below a = 1.52781050×10^−5 as expected with the allowance for factorization and integer arithmetic. Using the projected state Q gives my **floating variational energy 9.77916543761 Ry** after adding the half squared distance. The 20×15×13 calculation gives the same digits. This estimates an upper endpoint. It is not a new rigorous bound. The residual calculation used a cut local operator, and the remaining local correction to the true trial energy has modulus at most about 1.73×10^−9 Ry by the reported τ scale. Neither this small correction nor my floating and integration errors should be ignored in a certification.

## Limits of the review

I read the supplied proof, README, energy sources, tests and the relevant generic and background arguments. I used my own programs for all numerical checks, with ordinary floating arithmetic, decimal arithmetic for the local sums and exact fractions for the record account. I did not run the repository code or pytest, repeat the ball computations, prove the gap again, validate unprovided modules or rebuild the original search data. I found no need to change the interval under its stated assumptions. The strongest independent numerical checks are the agreement of B(s), the overlap and residual means, the three off-grid allowances and the whole-frame upper energy. They cannot substitute for directed rounding or a trusted execution.
