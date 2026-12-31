# Independent floating point values

These are the first results, recorded before reading the proofs or the evaluation program. The opening summary above the setting was visible. I used the setting alone for the calculation. The first column gives both the point for curvature and the Taylor centre. Divide each direction by its Euclidean length. The last column is at the centre plus 0.35 times that unit vector. Wave numbers are in inverse bohr, curvature in Ry bohr² and errors in Ry.

| k = k₀ | direction | largest curvature | operator error, degree 8, cutoff 27 |
|---|---|---:|---:|
| (0,0,0) | (1,0,0) | 1.912449557623486 | 2.066024155611e-10 |
| (.21,.11,.07) | (1,1,1) | 1.912449557623486 | 2.066024155763e-10 |
| (−.32,.13,.28) | (2,−3,7) | 1.912449557623486 | 2.066024155822e-10 |
| (.39,.24,−.12) | (4,1,−2) | 1.912449557623486 | 2.066024156159e-10 |
| (.17,.04,.02) | (3,5,8) | 1.912449557623486 | 2.066024155666e-10 |

I used C++ long double. Increasing the outer radius in G from 30 to 34 left all displayed digits unchanged. These are numerical checks only.

| Item | Verdict | Finding |
|---|---|---|
| Setting and independent calculation | GAP | State the relative signs of the two s columns. The code fixes them and the numbers require them. |
| Lemma 1 | SOUND | The phase, Gaussian weight and shell sum work, including for the Taylor residuals. |
| Theorem 1 | SOUND | The rephased compression gives the required upper form bound on the full space. |
| Curvature evaluation | SOUND | Independent intervals prove the ceiling 1.9124496 with positive pivots throughout. |
| Theorem 2 | SOUND | Apply the weighted estimate to the entire linear combination before taking the largest block. |
| Lemma 2 | SOUND | Both channel sums, decrease tests and the volume cancellation check out. |
| Wedges and mesh | GAP | The geometry is missing from the supplied proof. The derivation below gives the stated radius, counts and losses. |
| Error evaluation and tables | SOUND | All the tabulated upper bounds hold with the actual radius. Some steps in the formatting and selection code use floats. |
| Minimum degree | GAP | The limited search alone cannot prove minimality. A finite compression below excludes degrees 0 through 7. |
| Necessary sphere size | WRONG | The stated formula first passes at 27 for degree 8, but a checker can certify even 25 at that degree. |
| Section 4 and adverse tests | SOUND | The comparisons are useful numerical evidence. The sample ratios depend on which tied corner is tested. |
| Section 5 | SOUND | The recommendation is reasonable as an estimate. It does not certify an argon gap, final width or running time. |

## Setting and independent calculation

I used positive normalization constants with the same real spherical harmonic for both s functions. Put \(u=2\pi/a\), \(r=r_0\), \(s=r_1\) and
\[
 g_R(x)=(\pi R^2)^{-3/4}e^{-|x|^2/(2R^2)}.
\]
The columns in real space are \(g_r,2|x|^2g_r/(\sqrt{15}r^2),\sqrt{2}x_m g_s/s\). I used reciprocal triples \(G=u(i,j,l)\) with all three integers of the same parity. With \(q=G+k\), set
\[
 U_R=(2\sqrt\pi R)^{3/2}\Omega^{-1/2}e^{-R^2|q|^2/2}.
\]
Gaussian integration, followed by a negative Laplacian or by \(i\partial_{q_m}\), gives the five entries
\[
 U_r,\qquad 2(3-r^2|q|^2)U_r/\sqrt{15},\qquad -i\sqrt{2}s q_m U_s .
\]
I dropped the common p phase. Along an increment v the coefficients of the Gaussian factor obey
\(j a_j=-R^2(q\cdot v)a_{j-1}-R^2|v|^2 a_{j-2}\), with \(a_{-1}=0\), \(a_0=U_R\). I multiplied by the polynomial along the line. For curvature I used twice the coefficient of degree two in the product. For the error I summed terms 9 through 40 inside the sphere to avoid subtracting nearly equal numbers and used the full column outside. I formed the difference in the basis of the exact columns and residuals. In each case I accumulated inner products over rows, factored the small Gram matrix and used plane rotations to diagonalize the resulting real symmetric matrix. For the error I took the largest absolute eigenvalue. The first table uses 0.35 exactly as requested. The actual wedge radius is slightly smaller.

The normalization integral in section 1 alone permits reversing the second s function. With the listed h held fixed that changes the operator. It is equivalent to making the two off-diagonal s entries of h positive. At zero k along a coordinate axis I then find curvature 2.471542501737 in floats. In the interval test below, changing just that sign makes the seventh pivot before taking its square root at 1.9124496 lie between −0.381 and −0.380, after six positive pivots. Thus this ambiguity really matters. Specify positive radial constants as in lines 72–80 of the program, or transform h along with any basis change. I take the listed parameters as exact model inputs. Their external provenance was outside this review.

## Lemma 1

Use the transform with negative exponential. Inserting both integrals gives the factor \(e^{i(G+k)\cdot(x-y)}\). The comb \(\Omega^{-1}\sum_G e^{iG\cdot(x-y)}\) places unit masses at lattice differences. With \(y=x+R\) the phase is **\(e^{-ik\cdot R}\)**. The other sign goes with the opposite shift. Either convention gives the same absolute estimate.

The functions in the statement are Schwartz functions. The same holds for a finite sum of the given functions multiplied by a polynomial or by a real plane wave, hence for the residual times that sum. This justifies Poisson summation on their correlation. Decay alone for arbitrary rough functions would need more care. All the weighted norms used here are finite. Factoring the product of the two weights with exponent α from the integrand costs at most \(e^{-\alpha |R|^2/2}\) because the sum of the two squared lengths is \(2|x+R/2|^2+|R|^2/2\). Squaring each weighted function in Cauchy–Schwarz gives exactly the exponent 2α. Translation preserves the second norm.

An fcc lattice vector is \((a/2)n\) with integer components of even sum. Then \(|n|^2=2j\) for integer j. Empty shells cause no problem. For every \(j\ge1\) the enclosing integer cube has at most
\((2\sqrt{2j}+1)^3\le(2\sqrt2+1)^3 j^{3/2}<57j^2\)
points. Apply \((t\,d/dt)^2\) to the geometric series with \(t=e^{-\alpha a^2/4}\). The resulting majorant \(57t(1+t)/(1-t)^3\) is between 4.22291e−21 and 4.22292e−21 for argon. I use this majorant wherever σ is needed numerically. The phrase “up to σ” requires the two norm factors, and comparison of two k values by this argument costs twice the one-point error. The adverse tests below include both Gram entries and nonpolynomial residuals.

## Theorem 1

An orthogonal change of coordinates takes the unit direction to z. Rotate k and both lattices too. This identifies the row spaces by relabelling. The three p columns undergo one orthogonal mixing commuting with the scalar p block of h. No continuous rotational symmetry of a fixed fcc lattice is required. The image count continues to hold because each shell keeps its cardinality.

On compact t intervals the Fourier columns and their first two derivatives are bounded row by row by a polynomial in \(|G|\) times a decaying Gaussian, square summable independently of t there. Thus differentiation holds in the column space and in operator norm for the finite product. Every fixed complex \(f\in\ell^2\) is allowed. Write \(Z_j\) for the columns with multiplier \(z^j\). Then \(P'=-iZ_1\), \(P''=-Z_2\), and
\[
 V''=2Z_1hZ_1^*-Z_2hZ_0^*-Z_0hZ_2^*=ZMZ^* .
\]
The adjoint contributes the conjugate phase, and the two mixed product terms coincide. The two negative blocks occur once each.

Parity is \((-1)^{j+l}\). Multiplying odd columns by i makes all transformed columns real. The diagonal phase matrix commutes with M since every nonzero entry couples equal parities. Same-parity Gram entries are unchanged. Opposite-parity continuum integrals vanish and the modulus of their error is unchanged. This puts the **rephased** Gram matrix in the stated real box even at a generic shifted k.

For \(Z^*Z=LL^T\) after rephasing, the map \(L^T c\mapsto Zc\) is an isometry on its range, including when L is singular. Extending it by zero on the orthogonal complement gives a partial isometry U. Thus \(ZMZ^*=U(L^TML)U^*\), with the middle operator zero on \(\ker L\). The nonzero spectra agree with multiplicities. Extra zero eigenvalues on the infinite space explain the condition \(C_2\ge0\). Any square factor gives the same nonzero spectrum. The first table comes within about 4.24e−8 of the quoted ceiling.

## Curvature evaluation

Lines 65–107 use the correct radial normalization and Cartesian moments. For an even exponent n in one dimension the moment is \(\Gamma((n+1)/2)\beta^{-(n+1)/2}\). Odd powers integrate to zero. The conversion to Ry doubles each h entry once. Lines 145–158 add a symmetric interval of radius at least \(\sigma N_iN_j\) **to every entry**, including zero centres and both triangles. The projectors are ordered by derivative power and then channel as required.

In lines 123–142 fix any one exact symmetric matrix enclosed entrywise. Induct on columns of its lower triangular factor. The computed pivot ball contains the true diagonal minus the previous squared entries. A strictly positive lower endpoint validates the square root and division. Every subsequent lower entry is then enclosed. This works simultaneously for all such matrices. Different radii or midpoints in the two triangles do not matter. Only the lower triangle is used, and the exact product \(L^TML\) is symmetric even when its two numerical enclosures differ. There is no claim about arbitrary nonsymmetric choices from the balls. The first successful factorization proves Gram positivity. The second proves the spectral ceiling. Positivity of the latter alone would say nothing about Gram positivity. The float eigenvalue guess is expendable since the rational candidate is tested afresh.

### Independent interval calculation

Neither Python FLINT nor NumPy was present. I read the program and did a separate integer interval calculation. These details specify how to reproduce the interval checks in this report. I used endpoints on the grid \(10^{-125}\), floor and ceiling after products and reciprocal operations, and integer square roots rounded out. I enclosed π by \(16\arctan(1/5)-4\arctan(1/239)\) using 100 and 101 terms of each alternating series. For negative exponential arguments I divided by 16384, checked the result was in [−1,0], enclosed the exponential by the degree 101 and 100 sums and squared 14 times. Short decimals in diagnostic tables below are rounded for comparison. Inequalities were checked with extra digits.

For a separate moment calculation let \(R_i,R_j\) be the two radii, \(b=1/(2R_i^2)+1/(2R_j^2)-2\alpha'\), with \(\alpha'=0\) or α. Strip off the polynomial constants \(1,2/(\sqrt{15}r^2),\sqrt2/s\). If the total polynomial degree including z powers is \(2n\), the radial factor is
\[
 (R_iR_j b)^{-3/2}\prod_{t=0}^{n-1}\frac{2t+3}{2b}.
\]
Multiply by both constants and the spherical average of the angular monomial. Odd coordinates give zero. For z exponent j after removing radial powers the average is \(1/(j+1)\), with another divisor \(j+3\) if a transverse square is present. I used these moments for both the central matrix and the 15 weighted sizes.

The smallest lower pivot before square root exceeded 0.0001387 for the full Gram box and 0.0003863 for \(1.9124496 I-L^TML\). Even 1.91244957 passed, with minimum above 0.0001128. This independently verifies the advertised ceiling. The corresponding norm estimates before coarse rounding are

| quantity | value of bound, approximately |
|---|---:|
| ‖h‖ | 22.21024594 |
| ‖P‖ | 1.332139884 |
| ‖P′‖ | 0.4306438241 |
| ‖P″‖ | 0.2394202178 |
| ‖Ph¹ᐟ²‖ | 4.577798992 |
| three-norm curvature expression | 22.40548841 |

The quoted 22.41 and ratio 11.7 are consistent. Substituting the already rounded upper bounds printed in the note gives 22.4411085536, so keep full precision until the end.

## Theorem 2

For real y and integer \(d\ge0\), the integral remainder is
\[
 \rho_d(y)=\frac{(-iy)^{d+1}}{d!}\int_0^1(1-t)^d e^{-ity}\,dt .
\]
Its modulus is at most \(|y|^{d+1}/(d+1)!\), including at d = 0. Powers of \(\kappa\cdot x\) collect all monomials of the corresponding total degree. Integrating the finitely many terms is valid by the Gaussian moments.

For arbitrary complex coefficients c, extend the near residual to all rows and apply Lemma 1 to the single function \(\rho_d(\kappa\cdot x)\sum_i c_i p_i(x)\). The two integrals on the upper side have nonnegative integrands proportional to \(|\rho_d|^2|\sum c_i p_i|^2\). This is the needed monotonicity. Individual cross entries need not increase, and no monotonicity of the Fourier samples or of the oscillating residual in y is assumed.

Rotate κ into z, mixing the p coefficients with the same rotation, which commutes with \(h^{1/2}\). At κ = 0 the near residual vanishes. In the bounding integrals, every s–p term and every distinct p–p term is odd in a coordinate. This block separation is for the integrals. The sampled Gram matrix generally has off-block entries. For any nonnegative radial weight with the required moments, the angular averages of \(x^2z^{2q}\) and \(z^{2q+2}\), with the common radial power removed, are \(1/[(2q+1)(2q+3)]\) and \(1/(2q+3)\). Thus the longitudinal p entry dominates by \(2q+1\) for both weights, with equality at q = 0. Put \(q=d+1\) and replace c by \(h^{1/2}c'\). This proves the near bound A.

The row projections are orthogonal even after right multiplication. Hence the squared norm on each input adds, and the supremum is at most A + B. The equality \(\delta^2=A+B\) defines an upper bound. With \(F=Ph^{1/2}\) and \(E=Dh^{1/2}\), the difference is \(EF^*+FE^*-EE^*\). Its norm is at most \(\delta(2\|F\|+\delta)\). This uses positive semidefinite h, available here but absent in the indefinite case allowed in the general note. For a uniform e use the uniform bound on F. Setting h to the identity gives the stated projector error. The conditions on the sphere in Lemma 2 are needed when using its B. Numerical checks of the near and full errors are below.

## Lemma 2

Squaring the Fourier formulas in the first section, removing the volume normalization and summing gives
\[
 \Phi_0=8\pi^{3/2}r^3[1+4(3-r^2y)^2/15]e^{-r^2y},\qquad
 \Phi_1=16\pi^{3/2}s^5 y e^{-s^2y}.
\]
The sum of the three squared Cartesian components supplies y only once. For the omitted rows the positive Gram operator has norm at most its trace. Cyclically moving the two square roots together and bounding each h block by its spectral norm times the identity gives the stated trace estimate, even with negative off-diagonal entries. It would be wrong to drop those entries without a bound. For an indefinite h the same estimate applies to columns weighted by \(|h|^{1/2}\).

The zone calculation below gives \(k_{\max}=u\sqrt5/2\). The reverse triangle inequality requires \(K_p>k_{\max}\) before squaring. Keep b fixed at \(3/(2y_0)\). For \(v=r^2y-3>0\), the logarithmic derivative of the weighted s expression is
\[
 \frac{8r^2v}{15+4v^2}-r^2+b < \frac{2r^2}{v}-r^2+b .
\]
The right hand side decreases for all later y. So does \(1/y-s^2+b\) for p. The hypotheses at the endpoint suffice everywhere. Equivalently the two strict tests with \(x_0>3\) are \(x_0>(13+\sqrt{97})/4\) and \(s^2y_0>5/2\). The first comes from \(x_0^2-6.5x_0+4.5>0\).

The reciprocal point density is \(\Omega/(2\pi)^3\). The unnormalized transform of \(e^{-b|q|^2}\) is \((\pi/b)^{3/2}e^{-|R|^2/(4b)}\). The shift gives unit phases. Taking absolute values and counting shells gives \(1+\tau\) with base \(e^{-a^2/(8b)}\). The density cancels the inverse Ω from the squared columns, leaving \(1/(8\pi^{3/2}b^{3/2})\) multiplying the channel expression, \(e^{by_0}\) and \(1+\tau\). This matches lines 190–210. I tested both limiting inequalities separately below.

## Wedges and mesh

In units u the reciprocal integers have equal parity because their dot products with each of the direct generators \((a/2)(0,1,1)\) and permutations must be multiples of \(2\pi\). Reduce by signed permutations to \(x\ge y\ge z\ge0\). The planes from (2,0,0) and (1,1,1) and their images give \(x\le1\), \(x+y+z\le3/2\). On the resulting polytope the face \(x=1\) is triangle XUW. The face of sum 3/2 is the quadrilateral LKWU in cyclic order. Here
\[
 O=(0,0,0),\ X=(1,0,0),\ W=(1,1/2,0),\ K=(3/4,3/4,0),\
 L=(1/2,1/2,1/2),\ U=(1,1/4,1/4).
\]
Every ray from O reaches one of those two faces. Splitting the quadrilateral on LW and coning from O gives exactly OLKW, OLUW and OXUW, disjoint in their interiors. The largest squared vertex norm is 5/4 at W and convexity bounds the whole set. Every remaining nonzero reciprocal vector has length at least \(\sqrt{8}\) in these units, so its bisector is farther than \(\sqrt5/2\). This proves coverage of the irreducible zone and the claimed maximum, about 0.6996827421 inverse bohr.

All six points are at distance \(\sqrt5/4\) from W/2, as direct substitution shows. Every wedge contains OW, so no centre can reduce that maximum by the triangle inequality. The unique optimum is W/2, one of the candidates in the program. Convexity again bounds every interior point. Thus \(\rho=\pi\sqrt5/(2a)\approx0.349841371068\) in physical units. Every corner ties. The tables use this actual radius. Substituting 0.3500 into all the computations need not reproduce the last digits.

For an ordered tetrahedron let \(E_i\) be consecutive vertex differences. Its points are \(O+\sum t_iE_i\) with \(1\ge t_1\ge t_2\ge t_3\ge0\). Divide each coordinate into m intervals and sort the fractional parts to split each small cube into six simplices. The ordering planes are faces of this subdivision. The retained region has one sixth of the cube volume and each small simplex has volume \(1/(6m^3)\) before the affine map, giving \(m^3\) per wedge. Differences of vertices within one simplex are signed subset sums of the E's divided by m, with a common sign. The seven squared lengths multiplied by 16 before scaling, in order 1,2,3,12,13,23,123, are

| tetrahedron | squared lengths × 16 |
|---|---|
| OLKW and OLUW | 12, 6, 2, 18, 14, 8, 20 |
| OXUW | 16, 2, 2, 18, 18, 4, 20 |

For barycentric weights w, the variance is \(\sum_{i<j}w_iw_j|k_i-k_j|^2\), at most the squared diameter times \((1-\sum w_i^2)/2\). The latter factor is at most 3/8. Thus \(L=(3/8)(5/4)u^2/m^2\). This is an upper estimate and need not be attained. The grid consists of barycentric multiples of \(1/m\). Shared triangles OLW and OUW are counted twice, and the overlap on OW cancels in inclusion–exclusion. The count is \(3\binom{m+3}{3}-2\binom{m+2}{2}\).

| m | cells | distinct points | L approximately | loss using 1.9124496 |
|---:|---:|---:|---:|---:|
| 1 | 3 | 6 | .18358348 | .35913055 |
| 2 | 24 | 18 | .04589587 | .08978264 |
| 3 | 81 | 40 | .02039816 | .03990339 |
| 4 | 192 | 75 | .01147397 | .02244566 |
| 5 | 375 | 126 | .00734334 | .01436522 |
| 6 | 648 | 196 | .00509954 | .00997585 |

All printed bounds round safely up. The cells and points are those of the three representative wedges, before generating symmetry images.

## Error evaluation and tables

The scalar and 2 by 2 branches in lines 163–187 work for these exact symmetric positive h blocks. For the latter, \(\mathrm{tr}(Sh)\) and \(\det S\det h\) give the characteristic polynomial of the symmetric sandwich. The true discriminant is nonnegative. Using an absolute upper endpoint before taking its square root is conservative even for a nearly repeated root. The diagonal and determinant checks are sufficient here because the h inputs are symmetric. The code requires strict positivity and is specialized to the given block sizes. The zero-degree power in the norm calculation correctly includes all p directions through a single representative. The tail uses the same conversion of h to Ry. The extra test \(2t<1\) in lines 110–113 is stronger than the series requires. It can reject admissible other parameters but cannot invalidate a successful evaluation here.

My interval results at 32 are shown to a few digits for comparison.

| d | e | projector error | 16e |
|---:|---:|---:|---:|
| 4 | 1.2221923e−4 | 4.230336e−6 | 1.955508e−3 |
| 5 | 6.388342e−6 | 2.211180e−7 | 1.022135e−4 |
| 6 | 3.074429e−7 | 1.064144e−8 | 4.919086e−6 |
| 7 | 1.378249e−8 | 4.770497e−10 | 2.205198e−7 |
| 8 | 5.8061833e−10 | 2.009679e−11 | 9.2898932e−9 |
| 9 | 2.314351e−11 | 8.010600e−13 | 3.702961e−10 |
| 10 | 8.776657e−13 | 3.037841e−14 | 1.404265e−11 |
| 11 | 3.180878e−14 | 1.100988e−15 | 5.089405e−13 |
| 12 | 1.106575e−15 | 3.828861e−17 | 1.770520e−14 |

| cutoff | √B | 16e at d = 8 | 16e at d = 9 | 16e at d = 10 |
|---:|---:|---:|---:|---:|
| 20 | 1.417565e−5 | 2.076588e−3 | 2.076588e−3 | 2.076588e−3 |
| 23.6 | 1.255731e−8 | 1.839539e−6 | 1.839515e−6 | 1.839515e−6 |
| 24 | 5.270581e−9 | 7.721410e−7 | 7.720852e−7 | 7.720851e−7 |
| 25 | 5.578602e−10 | 8.224703e−8 | 8.172153e−8 | 8.172069e−8 |
| 26 | 5.304391e−11 | 1.211119e−8 | 7.779198e−9 | 7.770392e−9 |
| 27 | 4.533403e−12 | 9.313600e−9 | 7.603571e−10 | 6.642446e−10 |
| 28 | 3.484160e−13 | 9.290033e−9 | 3.737970e−10 | 5.293587e−11 |

In particular I get \(5.82099\cdot10^{-10}<e_{\rm formula}(8,27)<5.82101\cdot10^{-10}\) and \(1.14970\cdot10^{-7}<e_{\rm formula}(8,23.6)<1.14973\cdot10^{-7}\). At 32 the tail norm bound is about 4.23638e−18. It does change some digits at d = 12. All the upper bounds printed for the tables are safe.

The exact input fractions do not by themselves make the entire reporting path rigorous. In lines 230–235 and 283–290 the maximum is selected by float keys, and one wedge chosen by e is reused for the projector error. Here all wedge radii and all maximum subset lengths are **exactly equal**. This resolves both issues. For a changed geometry take separate upper maxima without float keys. Lines 258–263 count waves in floats. I enclosed \((K_p/u)^2\), took its unambiguous integer floor and enumerated the equal-parity triples in the resulting integer sphere.

| cutoff | floor | count |
|---:|---:|---:|
| 23.6 | 1422 | 56,233 |
| 25 | 1595 | 66,923 |
| 26 | 1726 | 75,089 |
| 27 | 1861 | 84,283 |
| 28 | 2001 | 93,729 |
| 32 | 2614 | 139,919 |

In lines 266–272 the ceiling is rational, but the exponent selection and final conversion use floats. The claim that the eigenvalue guess is the only float needs qualification. For an audit trail, format the integer ceiling and decimal exponent directly, or parse the displayed decimal back into a fraction and compare. In this case the independent checks above cover the printed bounds. The code does not itself print every number in the prose, for example the 23.6 comparison and the degree 9 choice at 28.

## Minimum degree

The search begins at 4 and tries a large finite cutoff. Failure of an upper estimate would not alone preclude a smaller actual error. For the formula, even setting B to zero gives 16e approximately 73.26, 6.807, .5197, .03389, .001956, .0001022, 4.919e−6 and 2.205e−7 for d = 0 through 7. Degree 8 passes at 27.

There is also a direct exclusion for the stated mid-edge Taylor polynomials, independent of the tail estimate. At k = O compress to the waves \(G=u(i,j,l)\) with equal parity and \(N=i^2+j^2+l^2\le64\), and within these to vectors odd under \(l\mapsto-l\). For \(K_p\ge8u\) all these rows are kept. Only the p column along z survives this compression, since the line from W/2 to O has zero z coordinate. Put \(g=s^2u^2\) and
\[
 C=h_1(2\sqrt\pi s)^3\Omega^{-1}2s^2u^2,\qquad
 f=l e^{-gN/2},\quad b_0=l e^{-g(16N+16i+8j+5)/32}.
\]
For each row take \(b_{-1}=0\) and
\[
 b_{t+1}=\frac{g}{16(t+1)}\{(8i+4j+5)b_t-5 b_{t-1}\},\qquad v=\sum_{t=0}^d b_t .
\]
This is the same line expansion as in the independent computation. The compressed difference is \(C(ff^T-vv^T)\). Its norm is at least the square root of the absolute product of its two possibly nonzero eigenvalues,
\[
 C\sqrt{(f^Tf)(v^Tv)-(f^Tv)^2}.
\]
Summing over integers −8 through 8 in each coordinate with the two stated tests, the interval calculation gives the following strict lower bounds in increasing degree order.

| d | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| lower bound | .507 | .023 | .00281 | .000131 | 8.39e−6 | 3.80e−7 | 1.78e−8 | 7.52e−10 |

Even the last exceeds \(10^{-8}/16=6.25\cdot10^{-10}\). If \(K_p<8u\), the omitted diagonal at (0,0,8) alone is at least \(64C e^{-64g}>.021\) by positivity. This closes the minimum-degree claim for the given construction. It says nothing about optimized polynomials of another kind.

## Necessary sphere size

The minima 27, 26, 26 are correct **for Theorem 2 with B exactly as in Lemma 2** at degrees 8, 9, 10. To close the lower end of the finite search, view the bound as a function of \(y=y_0\). Apart from constants each channel contributes \(y^{3/2}\Phi_l(y)(1+\tau(y))\). Its first two factors together decrease by the same derivative tests with \(b=3/(2y)\), and τ decreases since its base is \(e^{-a^2y/12}\). The tests stay valid as y increases. The failing preceding integers therefore suffice. Below the domain of those tests the formula gives no certificate.

The sentence that a checker therefore needs 26 to 28 is too strong. Here is a counterexample using the same projectors, degree 8, **cutoff 25** and 66,923 waves. For \(25<|G|\le32\) pair G and −G. One squared shifted length is at least \(|G|^2\) because their mean is \(|G|^2+|k|^2\). Both are at least \((|G|-k_{\max})^2\). Write
\[
 H(y)=\Omega^{-1}(\|h_0\|\Phi_0(y)+h_1\Phi_1(y)).
\]
It decreases throughout this range. If \(c_n\) counts equal-parity triples of squared length n, a valid tail **squared** norm bound is
\[
 T=B(32)+\frac12\sum_{n=1596}^{2614} c_n
 \big[H((u\sqrt n-k_{\max})^2)+H(u^2n)\big].
\]
I enumerated triples in [−51,51]³ and applied the interval recipe above to each occupied shell. I get \(1.26280\cdot10^{-21}<T<1.264\cdot10^{-21}\). Already at degree 9, using T in Theorem 2 gives \(16e<5.22\cdot10^{-9}\) at 25.

For degree 8 split the **operator difference** into kept and omitted rows and columns. Put \(P_*\ge\|Ph^{1/2}\|\), \(a_*=\sqrt A(2P_*+\sqrt A)\). The diagonal block norms are at most \(a_*\) and T. The off-diagonal block is an exact kept column matrix times the adjoint of the exact omitted one, with norm at most \(P_*\sqrt T\). Bounding the absolute quadratic form on a vector by the form on its two component norms gives
\[
 16\|V-\widetilde V\|\le
 8\left(a_*+T+\sqrt{(a_*-T)^2+4P_*^2 T}\right).
\]
Using the unrounded estimates for the near part gives \(a_*<5.807\cdot10^{-10}\). With \(P_*<4.579\) for the cross term, and even replacing \((a_*-T)^2\) by \((5.807\cdot10^{-10})^2\), the result is below **9.972e−9**. This counterexample concerns exact coefficients. It leaves little rounding budget and does not establish the smallest possible cutoff. The simpler recommendation at 28 has much more margin.

## Section 4 and adverse tests

A centred second difference divided by the squared step is an average of second derivatives with a nonnegative triangular kernel of integral one. Restricting f to finitely many waves is a compression. Both observations support the comparison, provided the same rows are used throughout. The reported ratio 1.0000001 refers to their difference sample. The ratio to my analytic derivative sample is about 1.0000000222. Changing the mixed derivative sign in the continuum compression gives 0.450621. Reversing the two second-derivative signs instead gives 7.381997. The latter would be a safe number here because the correct argument proves a smaller ceiling. The wrong identity would not prove it.

I repeated the direct calculation at all six vertices for d = 8 with the actual centre and cutoffs 23.6 and 27. At 27 the largest error was 2.057585212e−10 to the digits shown, consistent with the note. At 23.6 I got 4.376e−10 at O and 8.26428e−10 at W, the largest of my six. The latter gives about 1.3223e−8 after multiplying by 16, above target. At W the bound/sample ratio is about 139, compared with 152 for the reported sample set. A tied farthest point need not maximize the tail. At 25 and W I got 2.05760e−10. For comparison, here are further direct errors at W.

| degree | cutoff | direct error | bound / direct |
|---:|---:|---:|---:|
| 4 | 32 | 4.43051e−5 | 2.76 |
| 6 | 32 | 1.10330e−7 | 2.79 |
| 7 | 32 | 5.48488e−9 | 2.51 |
| 8 | 32 | 2.05759e−10 | 2.82 |
| 9 | 32 | 8.64936e−12 | 2.68 |
| 10 | 32 | 3.07810e−13 | 2.85 |
| 12 | 32 | 3.85089e−16 | 2.87 |
| 12 | 24 | 3.58029e−10 | 135 |
| 12 | 20 | 1.16088e−6 | 112 |

The sample descriptions “below 3”, “120 to 150” and “two units more” should stay explicitly empirical. The last two do not even describe all cutoffs and corners tested here. Poisson bounds a full Gaussian sum including images after enlargement of the summation region. The loss also includes the common lower radius and the exponential envelope. The data do not isolate the individual causes. I could not reproduce the original random draws or the history of the separately printed tail from the supplied files.

### Changing the model inputs

I ran 216 combinations in long double. The six models below were crossed with four increments, three degrees (0, 1, 4) and three sphere sizes. In the alternate h the s diagonal entries are 1, the off-diagonal entries −0.999999999 and the p scalar 0.7, all in Ry. The smaller s eigenvalue is 1e−9. The last column gives the majorant for the images.

| r | s | a/s | h | image estimate |
|---:|---:|---:|---|---:|
| .60 | .65 | 4 | argon | 113.56 |
| .91 | 1 | 5 | alternate | 29.27 |
| .45 | .85 | 7 | argon | 3.222 |
| .78 | .84 | 10 | alternate | .11089 |
| .50 | .51 | 14 | argon | .00027276 |
| .90 | 1.1 | 19 | alternate | 9.060e−9 |

From W/2 I added \(u/2\) times (1,.5,0), (0,.5,1), (−1,−.5,0) or (.24,−.34,.08), and differentiated along that increment normalized. I took \(r^2y_0=(13+\sqrt{97})/4\) times 1.00000001, 1.6 or 3. The direct outer radius was \(10/\min(r,s)+2u\). In 18 repeats at W and the closest threshold I increased 10 to 12. The direct curvature, near norm, tail norm and operator error agreed to ten significant digits in those repeats. This is a stability check. All these tests use floating point.

For large images the entry box can include indefinite matrices. I tested the curvature implication with a conservative enclosure that remains usable there. If \(G_0\) is the integral matrix, then every admissible Gram matrix satisfies
\[
 0\le G\le Q=G_0+15\sigma\operatorname{diag}(N_i^2)
\]
by bounding the absolute perturbation form by \(\sigma(\sum N_i|c_i|)^2\). For \(Q=LL^T\), the map \(L^Tc\mapsto Zc\) is now a contraction, so a nonnegative upper bound for \(L^TML\) still applies, even with indefinite M. This tests the theorem without assuming the supplied Cholesky routine would accept every changed model. For argon I used the full entry box as described above.

| comparison | largest direct / bound | direct and bound at that test |
|---|---:|---|
| curvature, 24 distinct point and direction pairs | .99999808 | 2.276221906 and 2.276226281 |
| near column norm / √A | .99779970 | 2.7071053e−5 and 2.7130749e−5 |
| tail column norm / √B | .22332660 | .19913186 and .89166210 |
| operator error / e | .63453799 | .04128035 and .06505576 |

There were no violations. Each closest case in this table used the last model. The near maximum used degree 4 and the second direction at the largest sphere. The error maximum used degree 1 and W at that sphere. The tail maximum used W at the closest threshold. In the first model at W, ignoring images altogether would give curvature 6.41227 against direct 21.40161. This is a substantial failure of that shortcut.

I separately aligned the p axes with the derivative direction and restored the factorial and phase factors for the Gram comparison. Across 24 sets of 120 lower-triangle entries, the largest modulus of the discrepancy divided by \(\sigma N_iN_j\) was .008779. I also tested Lemma 1 directly on the first s column times the residual for d = 0 and 1, using all rows up to the direct outer radius. For \(w=r^2|\kappa|^2/4\) the unweighted squared norms are \(2(1-e^{-w})\) and \(2+2w-2e^{-w}(1+2w)\) by the Gaussian characteristic function. For the weighted ones replace w by \(cw\) and multiply by \(c^{3/2}\), where \(c=(1-r^2/(2s^2))^{-1}\). The largest absolute discrepancy divided by σ times the weighted squared norm in these 48 tests was .003462. These are loose comparisons. At the smallest image scales roundoff can dominate the discrepancy.

For nine extra **tail-only** tests I took r = .8, s = .46, a = 4, 7, 10 and O, L, W with \(s^2y_0=2.500000025\). These reversed radii test the independent p condition of Lemma 2 and would not support the original α in Lemma 1. I summed to radius 24. The closest norm ratio was .25583 at W for a = 4, with direct 1.68238 and bound 6.57627. The derivative tests remained strict.

## Section 5

The two numbers answer the two projector questions in section 3 of the general note. For Lemma 6′ the unit-direction upper bound gives the factor \(1+C_2/2\) including the kinetic variance. The 18-point estimate costs at most .090 Ry. It still requires vertex form inequalities on one common subspace per cell and the coupling estimates of Lemma 7. The reported .263 Ry gap comes from a floating calculation. The loss alone cannot establish that the mesh succeeds.

For Proposition 3 the exact-coefficient approximation is self-adjoint. The bound transfers each energy endpoint with penalty 2ne and a lower spectral threshold with penalty e, so a two-sided interval can cost 4ne. The upper bound at (8,27) is below 9.4e−9 Ry. At (9,28) it is below 3.8e−10 Ry. Both deductions are sound. For rounded columns the extra term to add to δ is a uniform bound on \(\|(\widetilde P_{\rm rounded}-\widetilde P)h^{1/2}\|\). An unweighted rounding norm needs the factor \(\sqrt{\|h\|}\) unless a tighter weighted calculation is made. Recompute e after adding it.

“All k by symmetry” for the approximation means use the rotated piece on symmetry images, choosing an incident piece on shared faces. For translates outside the first zone one must also relabel G by the reciprocal translation. Keeping a single fixed sphere about G = 0 while translating k arbitrarily would fail. For example take k a reciprocal vector of length greater than the cutoff and row \(G=-k\). The approximation on that row vanishes while the exact diagonal contains the positive s contribution at zero momentum. The curvature theorem itself is global without this qualification.

The quoted cost and width remain estimates. At fixed degree a larger sphere changes the row count without changing the five columns or the polynomial degree. Changing **degree** can change quadrature counts. The general note keeps the old main quadrature when \(d\le m+1\) for its polynomial degree m, a different m from mesh refinement. For the fine degrees 10, 8, 6, degree 9 already exceeds that condition in the last coordinate, as does 8. In the branch using \(m+2d+2\) points that coordinate goes from 24 to 26. No measured timing, convergence of the density, trial rank, verification of the other form conditions, or final interval follows from these two bounds. I did not run the unavailable ball library or sample program, inspect any outside source or check an end-to-end argon calculation.
