# Blind spectrum, saved first

I completed and wrote this part before opening GAP.md or any gap*.py. I used the two notes and the format and conventions in check.py and core.py. Python lacked NumPy, SciPy and python-flint. I used my own standard-library decoder and C++ matrix builder with system LAPACK DSYEV in double precision.

Both levels are in Ry, with the constant local coefficient removed. k is Cartesian in units u = 2π/10.04. I kept |G+k|² ≤ 24 and then 40 Ry. Drops are the first value minus the second. These are Ritz values, with no lower-bound inference.

| k | waves | fourth 24 | fifth 24 | fourth 40 | fifth 40 | drop 4 | drop 5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Γ | 531/1067 | 0.5198630091 | 0.7892633544 | 0.5165690900 | 0.7759634535 | 0.00329392 | 0.01329990 |
| X | 492/1106 | 0.4630346402 | 0.9686659898 | 0.4598859902 | 0.9632442070 | 0.00314865 | 0.00542178 |
| L | 502/1068 | 0.5021530457 | 1.0171178918 | 0.4990032483 | 1.0065709022 | 0.00314980 | 0.01054699 |
| W | 516/1084 | 0.4487619989 | 1.0686005509 | 0.4458271577 | 1.0656566199 | 0.00293484 | 0.00294393 |
| (.19,.13,.07) | 519/1066 | 0.5174262935 | 0.8479762442 | 0.5141057633 | 0.8356372483 | 0.00332053 | 0.01233900 |
| (.43,.29,.11) | 506/1081 | 0.5073296828 | 0.9789750973 | 0.5039689014 | 0.9688395468 | 0.00336078 | 0.01013555 |
| (.61,.37,.23) | 504/1081 | 0.4932315014 | 1.0539766190 | 0.4900338986 | 1.0453097573 | 0.00319760 | 0.00866686 |
| (.78,.48,.12) | 499/1084 | 0.4746749868 | 1.0968922025 | 0.4716061039 | 1.0937137387 | 0.00306888 | 0.00317846 |
| (.93,.31,.17) | 496/1083 | 0.4709160640 | 1.0451138057 | 0.4678339176 | 1.0408001500 | 0.00308215 | 0.00431366 |

I decompressed XZ and read the two NPY members of the ZIP. nq is little-endian signed 1126. For each column of the 8 by 1052 byte array I took row j with weight 256^j and mapped 2m to m and 2m+1 to −m−1. I enumerated equal-parity Cartesian integer triples with 0 < N = x²+y²+z² ≤ nq. For each sorted absolute triple I took the minimum (N,(y+z)/2,(z+x)/2,(x+y)/2) and sorted the stars by those minima. This gave exactly 1052. I used the integers times 2⁻⁵⁶ as electron counts per Fourier mode, spin included. Thus the density is (8 + Σ s_G exp(iG·r))/Ω with Ω = 10.04³/4. The first two coefficients are 3.923317287207068 and 3.1759870812391844. At the nucleus the nonconstant sum is −7.97072310, at (½,0,0) in conventional cell units −7.55439394, at (¼,¼,¼) −7.17074691. Doubling would make all three densities negative. This checks the scale against a depleted core. The zero mode is absent, so charge alone would check nothing. The convention comes from the format, not a uniqueness conclusion from this test.

For y = |G|² > 0 I used

    v_G = (2/Ω)[4πs_G/y + exp(−.08y)(−32π/y − 7.1(2π·.16)^(3/2))].

Here s is zero past nq. The two ionic terms transform the Gaussian-smeared Coulomb field and local Gaussian. The 2 converts Ha to Ry. To diag |q|² plus v at row minus column I added P(2h_Ha)Pᵀ, q = G+k. With D(r) = (2√π r)^(3/2) exp(−r²|q|²/2)/√Ω my columns are D(r_s), D(r_s)·2(3−r_s²|q|²)/√15, and D(r_p)√2 r_p q_j. These follow by normalizing the Gaussian and differentiating its transform, dropping one common p phase. I used the supplied signed h. Flipping just the second s column at Γ, 24 Ry, moved the fifth to 0.95929149. Halving only the Hartree term gave (−0.70446656, 0.83522285).

# Findings

| Item | Verdict | Reason |
|---|---|---|
| Density and model | SOUND | The blind formula agrees with the code, including spin, signs, volume and units. |
| Strict reader | WRONG | Strict on the density in the intended environment. The blanket claim about malformed trials fails. |
| Digest as identification | GAP | The encoding is unambiguous. A hash alone does not prove equality. |
| 1. One matrix | SOUND | Schur complementation gives the desired W. |
| 2. Smaller c | SOUND | Positivity is tested in the harder direction. |
| 3. Leakage | SOUND | The convolution includes all intermediate waves. |
| 4. Positive residual test | SOUND | The factor can be a guess. |
| 5. Radii and every up call | SOUND | The repaired condition suffices under the arithmetic assumptions. |
| 6. b | SOUND | The exact dyadic sum bounds every compression. |
| 7. τ and (W) | GAP | The norm estimate holds as written. The spectral assertion needs Hermitian w. |
| 8. Local tail | SOUND | The majorant is valid. The stated value for the call made by the program is wrong. |
| 9. Infinite projector complement | SOUND | The full Gram matrix includes the images. |
| 10. Positive h | SOUND | Both channels are positive definite. |
| 11. Kinetic complement | SOUND | A finite search and an exterior bound cover Q. |
| 12. Stars | SOUND | Correct order even for multiple stars at one radius. |
| 13. Zone and symmetry | SOUND | Reduce the symmetric auxiliary operator first. |
| 14. Tiling | SOUND | The inside facet test works with the new normal check. |
| 15. Variance | SOUND | The factor and conversion to Ry are correct. |
| Lemmas 6′ and 7 in the driver | SOUND | One subspace, four raised tests, all terms present. |
| Formation of the CLI verdict | SOUND | No route from stored cells, missing cells or a failed proof to a genuine positive verdict found. |
| Other claims in GAP.md | GAP | Several statements need narrower wording. External run reports are unverified. |
| Independent check on this file | SOUND | All 24 cells pass, conditional on the arithmetic and the projector bound described below. |

**Conclusion.** I confirm λ₅ ≥ 0.642345 Ry throughout the zone for this file, including the exact potential and its nearest 56-bit fractional rounding cut at nq. This concerns the specified model only. I used the stated projector theorem. I could not execute the supplied numerical driver or verify a particular run of it. My confirmation uses a separate program, included at the end. It neither locates a band extremum nor proves a gap or an energy.

## Density and model

The format convention is independently visible in core.V_BITS, potential and coulomb, and in the spin-counted density comparison in check.py. The Hartree field solves the nonconstant Poisson modes with 4π/y in Ha. Ω⁻¹ occurs once. In gap_model.local the structure factor is 1, the Gaussian exponent is −r²y/2, and CLOC is inside the Ha conversion. In potential the positive Coulomb term multiplies the signed Python integer before rounding. There is no ionic or density constant in the matrix. The integers define the input exactly. No asserted accuracy against a self-consistent solution is needed.

The projector radial constants times y0 or y1 and scale simplify to the three formulas above. In particular y1 includes u/den and the final integer component supplies the rest of q_j. The (3−x) sign follows from −Δ in momentum space. The order in bounds.columns and rows is s₁,s₂,pₓ,pᵧ,p_z. Dropping −i on all p columns is harmless because h has no s-p coupling. The supplied constants agree in all places. The spectrum and sign tests above would distinguish substantial convention errors. I did not consult an external parameter table.

## Strict reader

check.load reads one byte string for both decoding and SHA-256. It uses allow_pickle=False, requires an NPZ and checks uniqueness of the logical names before dictionary construction. read_trial checks the exact ten-name set, scalar Unicode ar, scalar native int64 nq, and a uint8 array with eight rows and 1 to 2³⁰−1 columns. The transpose and contiguous copy put each column's bytes together. The unsigned right shift and XOR with 0 or −1 undo zigzag even for the extreme signed word. Trial requires a nonempty one-dimensional native int64 array, 0 < nq < 8000 and magnitude strictly below 2⁶². core.largest negates a Python integer, so −2⁶³ fails. A read-only copy is used. spread checks the length before use as a star table. The supplied file has exactly the names and the three required arrays. There is no second unsymmetrized array of density coefficients.

There are two qualifications.

* Replace columns.npy with a scalar float array containing −1.5 and keep the required density fields and remaining names. The archive passes the indicated tests with exactly the same proof inputs, despite being invalid as a trial with those columns. The same applies to wrong shapes of c0. This does not undermine 0.642345 for the supplied density. This refutes “a malformed file gives UNKNOWN” and unrestricted claims of type, shape and range validation. Also decoding and allocation precede some checks. Resource exhaustion and uncaught library errors need not yield UNKNOWN. The density theorem does not require validation of the frame.
* The byte-plane view in unshuffle is native-endian. For a portable little-endian format specify the order explicitly or require a little-endian reader. For example the column 02 00 … 00 means +1 here and +2⁵⁶ with a big-endian word view. A native big-endian nq could accompany the latter. The supplied little-endian nq itself would fail the native type check there. This is a portability condition on file interchange, independent of the arithmetic proof for the decoded integers.

## Digest

My raw SHA-256 was `f940627a57450dce0c7d0d65557b9acdc06c03194c64c19e1b95d8a421940c3d`. Packing nq then all decoded signed integers separately with little-endian 8-byte packing gave `6255718a8672dd1b47197923a1e8a1f4972de3efdd4f37db66fbfbb1841542f8`. In Trial.digest the two inputs to concatenate are integral and signed on the intended platform. There is no float conversion of large s. Fixed width, a fixed first word and the vector length make the **bytes** unambiguous.

With the model, scaling, order, zero mode and exact-potential rule fixed, those bytes determine w⁰. They do not select a member of (W), a rounding algorithm, a projector approximation or a model version. Even identical data allow the two different potentials named in the verdict. Conversely nq = 1124 and 1126 with these same integers describe the same exact operator since neither intervening shell exists. Appending zero density on new stars can also preserve w⁰.

Equality of the digests is a practical check, not a proof of equality of the inputs. There are already 2¹⁰⁵² distinct exact potentials at this nq using just 0 and 1 for the integer on each star. Each changed coefficient changes an off-diagonal matrix element. A 256-bit label cannot distinguish them all. The issue is logical and gives no evidence of a mismatch here. For a rigorous join, compare the canonical arrays in full or use one decoded object, and verify the model and rounding contract separately. The other program and its digest implementation were unavailable.

A dagger denotes the adjoint below.

## 1. One matrix

Restrict F−sΠ_J > 0 to I to get A > 0. For any J vector y substitute the I vector −A⁻¹By. The resulting form is F_JJ−B† A⁻¹B−s. In Lemma 7 choosing X=A⁻¹B gives zero residual and the bracket B† A⁻¹B exactly. Thus W > s and the positive bound returned on the full shifted matrix also bounds A. If I is empty simply omit it. vertex shifts only J by s. schur and frame provide guesses and can fail conservatively. No inverse from them occurs in the proof. As a check, with A=2, B=1 and F_JJ=1 the threshold is s=1/2, while the full matrix has a smaller lowest level. Shifting the wrong matrix would matter.

## 2. Smaller c

For c′ ≤ c, both positive, F(c)−F(c′) = (1/c′−1/c)E is positive semidefinite. below computes −above(−c), requires strict positivity and uses the dyadic c′ inside Arb for −1/c′. This acts on the whole block, including B. A scalar E=1 and c′=1, c=2 lower F by 1/2. The independent check also uses this freedom.

## 3. Leakage

For rows g,h in the block, the full coefficient at g−h is Σ_l v_l v_(g−h−l). Put l=g−j and subtract the sum over j in the block. Exactly the paths through Q remain. Thus E=(v_QP)†v_QP. This identity applies to the finite-support auxiliary v. The omitted ionic tail belongs to τ.

squares shifts by 21 bits with a centered low limb. Before splitting |integer| < 2⁵², so the bias, subtraction, shifts and reconstruction fit. The largest absolute limb squared times the number of terms bounds every absolute partial sum in each of the four integer dot products. The test is in Python integers, as are both cross-term addition and final shifts. The lookup box contains every difference and returns zero outside the support. Symmetry permits computing only one coefficient per sorted absolute triple. tables takes a radius strictly above twice the maximum wave length when growing the cache. Its larger box and within filter preserve all needed v coefficients. Missing square entries are NaNs explicitly tested. The radius n times the maximum entry error covers n² entries. leak subtracts the block product with both errors.

A useful check is the singleton block {0}. Its block square vanishes, but the full diagonal from my star sum at 40 bits is 3.59958408232542 Ry². Squaring only the compression would miss all of this. My separate check used unsplit 128-bit integer convolution.

## 4. Positive residual test

For exact symmetric D in the input ball, D = shift·Id + LLᵀ + R, so its bottom is at least shift−‖R‖_F. positive rejects a failed or nonfinite guess, takes the triangular part as exact binary data, recomputes LLᵀ with a radius and subtracts it and the exact scalar diagonal. The float center need not be symmetric. The final norm plus radius is rounded outward. A successful subtraction is positive, and the factor 1−2⁻⁴⁰ more than removes the two possible nearest-rounding gains. In particular rest is at least the norm floor from item 5, so near cancellation between positive binary64 values here cannot create a positive subnormal from a nonpositive difference. A nonpositive result never certifies. Replacing L by zero would still be valid and ordinarily inconclusive.

## 5. Radii, hypotheses and call inventory

I read A1–A5 as assumptions on actual executed operations, including ordinary binary64 outputs for matrices, valid shapes and integer indexing. The numerical libraries must not corrupt inputs. I did not test these libraries. For a length K dot product each term traverses at most K roundings. Expanding the errors gives γ_K = KU/(1−KU) times the absolute product sum. Underflow contributes at most (2K−1)·2⁻¹⁰⁷⁵ before propagation. One can use the stated A2 directly. For the usual separate operations, additions on subnormal results are exact and product losses alone, even amplified by 1/(1−KU), fit K·2⁻¹⁰⁷⁴. Fused steps introduce at most one such loss each. Taking Frobenius norms uses ‖|A||B|‖_F ≤ ‖A‖_F ‖B‖_F. Input errors contribute a e′ + e b + e e′ where a,b bound the center norms.

For finite nonnegative x, put d=2⁻⁴¹. Under (*) the two rounded operations give at least

    (1−U)² [(1+2d)(1−d)t + (1−2d)2⁻⁹⁰¹] − 2⁻¹⁰⁷⁵.

The coefficient of t exceeds 1 and the constant is positive. This covers subnormal multiplication. The function rejects negative and nonfinite inputs. An overflow to +∞ would be useless as a radius and cannot produce a successful finite residual. The example sqrt((2⁻⁶⁰⁰)²) evaluated by multiplying first still fails as a general recipe. The repaired list avoids that amplification.

Here are all 12 calls, counting the two on line 67 separately. All are on the list. Throughout, 10U is much less than d. The maximum allowed K under gamma is below 2⁴⁷. Even 2⁶³ scalar or entry counts in the small absolute underflow allowances below leave ample room under 2⁻⁹⁰¹.

| Site | Test of (*) and use |
|---|---|
| gap_floats 60, gamma | KU is an exact multiple of U and 1−KU is exact in this range. One division suffices. |
| 67, inner | With computed s=x·x ≥ 0 set t=s+K·2⁻¹⁰⁷⁴. The entire missing addend fits. A2 then gives (1−γ_K)‖x‖² ≤ t. |
| 67, outer | Use the inflated γ and inner result. The numerator is at least 2⁻⁹⁰¹, the denominator near 1. Subtraction, division and square root are normal. This also proves the norm floor 2⁻⁴⁵¹ even for zero. |
| 84, nearest | above verifies the upper endpoint by ball comparison, advancing with nextafter if needed. Thus its float already dominates the distance to the chosen midpoint float. No rounding of an unbounded algebraic expression is hidden here. |
| 97, balls | Each entry radius is at least 2⁻⁹⁰¹. A3 bounds fsum and the sum dominates the Euclidean radius. |
| 102, add | A subnormal sum is exact. For normal rounded z the half spacing gives error ≤ U·abs(z). U times the norm bound is at least 2⁻⁵⁰⁴. All radius additions are nonnegative. |
| 108, times | Expand (y+δ)(M+Δ). Use abs(y)e + r(‖M‖+e) + U‖fl(yM)‖ plus √entries·2⁻¹⁰⁷⁵. The inner sum before scaling by r is normal thanks to the norm floor. Lost product underflows are only added thereafter. The omitted absolute allowance fits (*). |
| 114, matmul | For positive inner size, γab ≥ 2⁻⁹⁵⁵ and the first partial product is normal too. Other products have no subsequent large multiplier. √entries·K·2⁻¹⁰⁷⁴ and a few scalar losses fit (*). For zero inner size the first term is exactly zero. |
| 124, diagonal | Same fsum argument as line 97. The diagonal entries alone have errors. |
| 142, positive | One nonnegative addition to a norm bound. |
| gap_lemma7 92 | Halving costs at most 2⁻¹⁰⁷⁵ per entry and once for the scalar radius. (n+1) such units fit (*). |
| gap.py 98 | n times a nearest radius, a single product with exact small integer n. |

The coarse caps suffice for the size arguments. At outer ≤ 200 the search R ≤ 27, so even the whole cube has only 55³ positions. The difference radius is at most 56. With nq < 8000 the reduced search needs coordinates at most 63 and Cartesian absolute values at most 89. The lookup cubes, their indices and the norm lengths are safe. Mesh denominators divide 4m. The bound on squared integers and the separate convolution test are important. limits alone is not a general proof of finite intermediates for arbitrary guesses or inversion of a tiny c. Nonfinite results must fail closed, as the radius and residual tests require.

## 6. b

Convolution is an absolutely convergent sum of translations of norm one. Compression cannot increase the operator norm. potential sums absolute Python integers after expansion, then scales by 2⁻⁴⁰. My sum is 34.59027659605453664 Ry. Hence 34.5903 is adequate for this file. The use of this bound on Q does not assume a sign for the potential.

## 7. The class (W), rounding and τ

As a statement about *every sequence* in the display the spectral claim is **WRONG**. For instance leave w⁰ unchanged except for adding 2⁻⁵⁶ to the coefficient at (1,1,1) alone. It meets (W), but the two transposed entries between this wave and zero differ. One could also keep just one of an opposite pair in the tail. A fifth ordered self-adjoint eigenvalue is then unjustified. If “potential” implicitly means a real multiplication potential, the only gap is making that requirement explicit. Add w_−G = conjugate(w_G) everywhere. This suffices without cubic symmetry of w.

In fact the convolution norm estimate works even before that repair. The triangle inequality costs |w⁰_G−v_G|+2⁻⁵⁶ per inside mode and at most |V_G| per outside mode. I recomputed the following in 76-digit decimal arithmetic, grouping by exact star sizes.

| Contribution | Ry |
|---|---:|
| Inside, w⁰ to 40 bits | 8.75346552781006e−9 |
| 39596 times 2⁻⁵⁶ | 5.49504886038221e−13 |
| Tail majorant as called | 8.86184807244e−12 |
| Sum | 8.76287688077e−9 |

Thus 8.763e−9 survives. Argon.cell adds τ to the target before the cell test. Apply Weyl, or subtract τ on unit vectors in the min-max principle, **after** extending the bound for v to all k. Exact w⁰ and correct nearest rounding of the exact numbers with the stated cutoff both qualify. I get maximum 32723 units of 2⁻⁵⁶ and sum 8.75346600759e−9 between the two dyadic tables. The quoted “half a unit” is approximate, since half is 32768 units. The closest distances to a half-integer, in the respective scaled variables, exceed .00068 at 40 bits and .00056 at 56 bits. In particular there is no tie for this file.

Rounding a computed approximation to that grid alone does not ensure (W). For example evaluate w⁰_(111) in binary32 then round that value to the 56-bit grid. The coefficient is about −0.33547965500258 and the binary32 error is about 8.08e−9 Ry, far above 2⁻⁵⁶. Even a grid point displaced by two units from the true nearest is outside. A sufficient contract is at most half a unit of pre-rounding error followed by nearest rounding and Hermitian copying, or a direct check of the finished table. Nothing here certifies another implementation merely from a description or a density digest. No polynomial projector is included. Its error must be charged separately.

## 8. Local tail

At shell n the absolute coefficient is exp(−gn)(A/n+B) with g=.08u² and A,B positive. Fixing two coordinates leaves at most two choices for the third. The majorant multiplier is 2(2√n+1)². Its consecutive ratio is at most (n+1)/n. Therefore from 8000 onward the ratio for the whole majorant is at most exp(−g)8001/8000 < .970. The program includes 8000 once and starts the geometric series at 8001. That series contributes less than 10⁻⁹⁹ Ry.

**WRONG as a report of the call.** The maximum N present is 1124, for example (6,8,32). Equal-parity squares sum to 0 modulo 4 or 3 modulo 8. Neither 1125 nor 1126 occurs. potential passes last=1124. I get 8.86184807244e−12, about 193 times the sum using actual multiplicities, 4.60166970806e−14. Calling local_tail(1126) instead gives 8.33733143644e−12. So 8.34e−12 is a valid bound on the true tail, though it is smaller than the program's charge. The two empty shells explain the difference and item 7 uses the larger charge.

## 9. Projectors on infinite Q

With C lower triangular and CCᵀ=h, set R=PC. The desired norm is the top eigenvalue of R_Q†R_Q = Cᵀ Gram_all C−R_block†R_block. gram_of_all_rows uses the normalized real-space overlaps computed by even monomial Gaussian moments, plus an entrywise symmetric uncertainty σN_i N_j from Lemma 1. The image bound uses t=exp(−αa²/4), σ≤57t(1+t)/(1−t)³. The removed p phase cancels in equal-parity products. Mixed s-p overlap integrals vanish, and the phase rotation preserves the size of their image errors. Subtraction uses exactly the rows included in the block. top_level first guesses an upper level, then proves positivity of level·Id minus the ball matrix by strict Cholesky. This remains valid at the driver's precision if every pivot passes. There is no finite truncation of Q in this step. My independent check tests a different five-dimensional inequality below.

## 10. h and curvature

The s block starts with 20.49897398 and has determinant 210.85875736749 in Ry units. The p block is 9.95760202 times the identity. Hence h₋=0 is justified. root_of_h proves it again with positive ball pivots. The exception text claiming that failure implies nonzero V₋ is too strong in general. An undecided pivot or a zero channel also prevents that factorization.

I checked the interface to Theorem 1. bounds.curvature forms all 15 moment columns in orders 0,1,2, the same h with multiplier 2 in block 11 and −1 in 02 and 20, an image-enlarged Gram Cholesky and the upper test on LᵀML. The phases for odd columns preserve M. The theorem bounds the second derivative from above on the entire Hilbert space, which is what the interpolation needs. The CLI requires the proved rational level ≤ the requested C₂. Flipping h₁₂ alone leaves the determinant unchanged. The spectrum test above sees it. Rejection at the default curvature follows from the changed curvature test, not from definiteness. It is not a universal sign check with freely enlarged C₂.

## 11. X_Q and selected blocks

Write the integer wave as m and a corner as k in u units. For the common denominator d the entries of d(m+k) are integers. The bound 3((R+2)d)² < 2⁵³ covers every sum of squared coordinates, and the minimum is taken as an integer before float selection. The lattice routine takes one extra step beyond the square root and filters by parity and exact norm. For |m| > R the reverse triangle inequality gives |m+k| ≥ R−5/4 > 0. Taking the lesser of its square and the omitted finite minimum divided by d² is safe. The factor u² is applied later. The same bounds cover the per-corner denominator used for rows.

inner ≤ outer makes J a subset of the selected set. The order J then chosen outside J is disjoint and complete for that set. Even an unlucky cutoff comparison only changes the partition. If a degenerate choice yields an empty block or too few J waves for the guess, no unsupported success follows. I independently recomputed the 24 block and J sizes and the c and r extrema at printed precision using integer corner coordinates, the overlap matrix and a floating five-dimensional power iteration. They match the table. This last comparison is diagnostic.

## 12. Star order and completeness

The given reciprocal basis maps reduced g to (Σg−2g_i)_i. Its inverse is the half-pair-sum map I used before reading the checker. Its Gram matrix has diagonal 3 and off-diagonal −1. The inverse Gram has diagonal 1/2, giving the exact reduced search bounds in core.lattice. Its lexsort has N primary and reduced g₁,g₂,g₃ next. The shortest nonzero vectors are the eight cube corners (±1,±1,±1). Any orthogonal lattice symmetry permutes them and hence preserves the cube and is a signed permutation. Conversely all 48 preserve equal parity and act integrally in the reduced basis. Images of each basis vector have reduced components in {−1,0,1}, so core.group's search finds them.

np.unique names are in a different order. begin records the smallest lattice index for each name and assigning ranks to place[argsort(begin)] correctly inverts the sort. Prefixing zero accounts for the origin. At N=27 the stars (3,3,3) and (1,1,5) occur in that order, with distinct integers −17578343547102224 and −17569217121034584. Merely sorting ascending absolute triples within the shell would swap them. This is a test that a radial-only check misses.

The permutation counts 1,3,6 for one, two, three distinct absolute values multiply by 2 for each nonzero coordinate. These are exactly the multiplicities checked. The lattice enumeration is injective, so counts plus membership suffice. The second lattice count up to last is consistent. My enumeration gave 39,596 nonzero vectors and the cutoff radius u√1126 = 20.9998092951. The star integer fixes every member, with no averaging.

## 13. Coverage by symmetry

A nearest lattice translate exists by discreteness and growth at infinity. Comparing it to translates by the six axial vectors and eight sign triples gives max |k_i| ≤ 1 and Σ|k_i| ≤ 3/2. Sorting and changing signs gives REGION. The code's three generators span the lattice. The constraints suffice for coverage even without showing that every point is nearest to zero.

For v, relabel waves by the same signed permutation. The kinetic energy, sorted absolute difference and both s columns agree. The p columns rotate together and their matrix is scalar, so the p kernel depends on q·q′. For a reciprocal translation of k simply shift the row and column indices, leaving their difference fixed. These are unitary equivalences on the form domain. A nonsymmetric Hermitian perturbation in (W) need not have that symmetry. The uniform norm transfer in item 7 still applies.

## 14. Tiling

planes orients each facet using the opposite vertex. tiles tests nonempty cells, nonzero normals, volume, containment and each sorted facet. A supporting plane with a nonzero normal cannot meet the interior. Crossing the relative interior of any other facet encounters a tetrahedron on each side, hence a neighborhood in the union. If an interior ball were missed, a segment from a cell interior to that ball avoiding the finitely many edges would have to exit through just such a facet. Closedness adds the boundary. This proves coverage without relying on a volume sum or a general uniqueness theorem for tilings.

I ran gap_cells with the numerical import replaced by the exact wedge tuples and an equivalent raising need. All m from 1 to 12 passed with 3m³ cells, including (24,18) and (81,40) cells and points. Removing the first cell of OLKW, doubling the m=2 list, inserting a flat or outside tetrahedron and adding 0·x+0≥0 each failed. “A doubled cell is refused” is a test report, not a general property. Duplicating the sole tetrahedron of one wedge at m=1 leaves every facet on the boundary and passes tiles. This cannot leave a hole. The driver constructs its own mesh.

## 15. L

Expanding around the barycenter gives Σ_{i<j} t_i t_j |k_i−k_j|². The weight sum is (1−Σt_i²)/2 ≤ 3/8. check maximizes over all six edges of every tetrahedron in exact fractions. I got L=15/(32m²) in reduced squared units throughout the allowed range. At m=2 this is 15/128, hence 0.0458959 Ry approximately before curvature. The conversion u²=0.39164475171383623 and multiplier 1.9562248 give losses 0.08978263782333 and 0.03990339458815 Ry at m=2,3. No extra u² is applied to the physical curvature.

## Lemmas 6′ and 7 in the driver

For each cell Argon.cell calls block once. The same rows, J, I, complement Q, x, X_Q, local matrices and E serve all four tests. In physical units it sets

    α = β′ + τ + (1 + C₂/2) u² L_reduced.

At corner i, PC uses the actual momentum and exact projectors. Put R = PC. The positive-projector square inequality follows by expanding ‖√η R_P† f_P + R_Q† f_Q/√η‖². It leaves +(1−η)R_P R_P† and costs r=(1/η−1)‖R_Q R_Q†‖ on Q. The driver uses an upper bound on that norm. Thus c = u² X_Q − b − α − r. No kinetic or local cross term besides v_QP is unaccounted for. Completing the square on Q costs −E/c on the whole finite matrix. This is a form inequality, valid even if the minimizing vector is outside the kinetic form domain. For the unused negative channel form would subtract the supplied scaled square. Its caller would also have to charge its Q cost.

The diagonal subtracts α on both J and I. J uses the corner energy, I the smaller energy u²x/d² with x here the integer numerator. form adds v, the negative scaled leakage, the diagonal and the positive square with the √(1−η) already in its columns. Thus B contains v_IJ+Z_IJ−E_IJ/c as required. vertex adds the **positive** half square of a zero extension of T, then tests item 1. The half square vanishes on T† f_J=0. All α occurrences agree. Omitting E would already fail the singleton identity in item 3. In a scalar block with diagonals 1 and 1 and coupling 1, omitting the coupling loss would even give a positive Schur margin instead of zero.

The first form is cached locally and tested too. T is made once at the nearest corner, checked for finite entries and at most four columns and used unchanged. The printed T hash plays no role. Its kernel condition costs at most four complex dimensions. Shared vertices are tested again for the next cell. Different subspaces at the two ends of the free three-wave example in the general note would give 1+2a at the center where the third level is 1. The present code cannot make that substitution.

For each fixed admissible f, kinetic interpolation costs exactly the variance times ‖f‖². Subtracting C₂|k|²‖f‖²/2 from its projector expectation makes it concave by Theorem 1. The combined loss therefore leaves β′+τ throughout the cell. A span of five eigenvectors below it would intersect the common kernel nontrivially. Compact resolvent follows from the diagonal growth and bounded perturbations. Items 13 and 7 finish the argument in that order.

## Formation of the verdict

I evaluated the actual decimal and verdict functions in isolation. With count 2 and positive finite margins, [0] and [0,0] returned PART and [0,1] returned PROVED. Each of 0, −1, infinity and NaN as a margin gave UNKNOWN. Any failed row takes precedence. A fallback s=0 can prove positivity locally but precludes PROVED for the run. Binary32 overflow of a proposal cannot serve as a positive finite certificate. The successful s comes from a nonnegative finite proposal proved by the residual. Even if an eigensolver returned NaN for a guess, the positive-guess branch would be skipped and the only remaining proposal would be zero.

In the CLI, limits checks m=1…12, positive ordered cutoffs through 200, η in [2⁻²⁰,1−2⁻²⁰], |β′| ≤ 10⁶ and 0 ≤ C₂ ≤ 10⁶. NaN cutoffs fail the chained comparison. The latter three rational parameters β′, C₂, η are parsed as fractions. The C₂ proof is compulsory. Ball pivot tests and ratio tests require positive evidence. above cannot exit its ball loop on an undecided comparison. A failed c test, norm bound or factorization cannot be converted into a successful row. A float cutoff decision need only choose a set. Failure to find T or to verify positivity can cause a false negative.

run builds and checks the full mesh before selection, validates indices, reads once and builds one Argon. rows starts empty. There is one append per visited index from that loop with that object's data. The sole expanding lookup cache depends on this object's potential and the required radius. --cells is a set, so repetitions in the string are coalesced. A permutation listing every cell is allowed. No state or record is read back. The pre-write to --record and the final JSON write are output only. Using the input path also as record can destroy the on-disk trial but does not change the already decoded data. An unwritable record can abort the run.

**Scope of the answer.** I found no way in the stated command-line computation for a missing cell, mixed run, undecided proof comparison or incorrect density relative to the actual decoded integers to yield a mathematical PROVED verdict. The conclusion uses the corrected meaning of w above. There is no expected-digest option. A different valid file can earn a result about its own operator. Passing invented dictionaries directly to verdict works, as my isolated test shows. It checks indices and margins, not origin. Its safety depends on the call path. This is not authentication of a log, a Python caller, the code on disk, or a later energy calculation.

## Other claims in GAP.md

* **WRONG if “worst vertex” means the one with smallest margin.** The driver takes min c and max r separately from min margin. In an auxiliary float calculation using the published partition for cell 0 I got the following values. I used unrounded frame eigenvectors and a numerical Gram eigenvalue, so this checks attribution and scale only.

| Corner in eighths | 0.99 times lowest W | c | r |
|---|---:|---:|---:|
| 000 | .020053 | 9.633338 | 17.046517 |
| 222 | .085580 | 9.691366 | 16.988489 |
| 330 | .118095 | 9.672740 | 17.007115 |
| 420 | .128897 | 9.625546 | 17.054309 |

  The printed extrema are safe. c and r refer to the worst tail, here at 420. The minimum margin is at 000. Neither a W margin nor a Cholesky pivot is spare spectral gap for H.
* **GAP on proposals and failures.** Success with positive margins does imply the positive proposals passed, up to binary32 rounding. Their relation to the guessed eigenvalues is approximate. A verified residual below the chosen shift is known. An assertion about all radii as a percentage of a guessed eigenvalue does not follow just from successful proposals. For the final accumulated absolute residual budget, rest < shift ≤ guess/1000 on the positive branch is stronger and explicit. No corresponding relative accuracy of every intermediate matrix or of the untrusted eigenvalues follows. Failure only means this run failed to verify the hypotheses. Even at the same mesh and block another choice of T, shift, η or arithmetic might work. “This mesh and block do not suffice” is too strong.
* **SOUND with scope restrictions.** The rational β′ on the last line is authoritative. decimal uses exact fractions and floor or ceil for the certified displays of margins, c and r. The other displays are approximations to stored numbers or ball midpoints. Rounding the converted float to nearest decimal does not guarantee correctly rounding the original rational. For instance a rational just below 0.5000015 can first round to the same binary64 as numbers just above it. The JSON floats have different formatting. peak uses ru_maxrss divided by 2²⁰, which on Linux converts KiB to GiB, despite the GB label. The environment assignments precede NumPy because gap_cells imports gap_model first in the CLI. They request one thread for those backends and do not enforce it for every library or import order.
* **GAP on diagnostics.** UNKNOWN need not give a numerical failed hypothesis. Missing fields and “A > 0” alone are examples. PART requires all selected tests to pass with positive margins. An incomplete selection can also give UNKNOWN. The exit rule after a verdict and the --help exception are correct. Usage errors, resource failures and crashes are separate. Relying on the exact last verdict from a trusted execution is important.
* **GAP on provenance and interpretation.** The calculation proves the stated lower bound for four occupied bands in this model. “Highest” and “lowest” in float studies must be read as sampled estimates. The float split of the loss, .712 on a subset, and the explicit exclusions of a λ₄ proof, gap and energy are appropriately qualified. The .662 and .71 runs, failures at .663 and .714, reported margins, records, random points, near-Γ table, timings, memory, older density differences and explanation of their last digits, empty-column file, SCF provenance, external comparison, quadrature, helium, tests, previous defects and historical runs cannot be authenticated from the supplied files. I did not run those tests. The program hash is of concatenated source bytes read at logging time, not evidence of which code was executed. “Files with other columns have another [hash]” is an expectation. A change of columns is immaterial to the density check. Statements about what other programs read or charge, and that their H is the same, remain conditional. The reported rounding comparison is consistent with my independent calculation, but cannot establish that external contract.

## Independent lower bound for the whole zone

I used the projector note's C₂=1.9124496 and image bound, and the fcc wedges. My program uses a fixed small coordinate space across the zone, a **vertex-dependent** outer block, actual kinetic energies on every retained wave, a constant c′, an inverse-h test on the projector tail and a backward error analysis of scalar Cholesky updates. It imports no part of the checker. The shared-vertex calculation is done once before adding the different cell constraints.

### Construction

1. Round the blind local coefficients to 2⁻³⁶ and truncate at nq, calling the result v₃₆. I found b₃₆ = 34.5902766010 < 34.591, sum of squares < 3.60 and inside rounding error 1.473350771e−7 or less. With item 8 and the extra 56-bit unit per mode, use 1.6e−7 Ry for all Hermitian w of (W).
2. Use eighths a=8k in reduced Cartesian units. In each wedge write the point as the sum of its three successive edges times 1 ≥ s₁ ≥ s₂ ≥ s₃ ≥ 0. Double s and take integer cube bases in {0,1}³. Increment coordinates in all orders, keeping paths with all four nodes ordered. This covers by sorting the fractional parts in descending order, resolving ties in favor of smaller coordinate indices and taking boundary points by closure. The three wedge bases on the two outer planes are XUW and the split quadrilateral LKWU along LW. Rays from the origin give the three tetrahedra. This is the same covering as items 13–15.
3. At a vertex keep D = {m equal parity, |8m+a|² ≤ 10800}. Every such component is within ±15. Every difference has squared norm ≤ 675. J = {|m|² ≤ 36} is contained in every D and has 259 waves in identical lexicographic order. Write Q for the complement of D here. Q kinetic energy exceeds 10800u²/64. The sizes of D were 2268 to 2332.
4. Let S be the 5 by 5 identity with the two off-diagonal s-s entries set to √(3/5), from the Gaussian integrals. Lemma 1 gives ‖P†P−S‖ < 10⁻¹⁸. Indeed N_i² ≤ 2^(7/2) by halving the weakest Gaussian exponent in each squared norm and scaling, so 5σ·2^(7/2) suffices. Test the upper triangle of

       .60 h⁻¹ + P_DᵀP_D − S − 10⁻⁸ Id

   by Cholesky. The safety subtraction covers the numerical errors below. Consequently P_Q†P_Q ≤ .60 h⁻¹ and ‖(V_nl)_QQ‖ ≤ .60. With η=.03 and raised energy .733, c exceeds 10800u²/64 − 34.591 − .733 − (97/3)·.60 > 11.36. Take c′=10.
5. For each vertex form the symmetric matrix

       diag(|G+k|²−.733) + (v₃₆)_DD + .97 P_D h P_Dᵀ
           − [(v₃₆²)_DD − ((v₃₆)_DD)²]/10.

   The full convolution uses signed 128-bit integers. Even 39596 products of integers below 2³⁷ fit. Eliminate D outside J first. At the vertex nearest Γ of each cell, take four lowest eigenvectors U of the resulting small matrix as binary64 guesses. Add 100 UUᵀ on J at **each** of the four vertices and finish Cholesky there. This is equivalent to adding the term before the first elimination since only the trailing block changes. Only finiteness, size and common use of U matter. On the full space impose U† f_J=0. The two square completions in Lemma 7 apply separately at each vertex, with the actual diagonal on D. Only this kernel must be common for Lemma 6′. Thus the varying eliminated sets need no common lower diagonal or common Q.

### Error budget

I assume ordinary nearest binary64 with gradual underflow, exact integer operations in range, accurate decimal parsing and conversion within two binary ulps, and correctly rounded Python Decimal operations including exp and sqrt. No fast math or contraction was requested. DSYEV only chooses U. All assertions must be enabled.

* The π literal is within 10⁻⁷⁴, checkable by alternating arctangent series in 16 atan(1/5)−4 atan(1/239). Decimal precision is 76. An absolute allowance 10⁻⁵⁵ before binary conversion is ample for each coefficient and projector table entry. For the inside coefficients and projector table y≤442, all decimal divisions in the physical formulas have denominators above .1, Gaussian arguments have magnitude below 36, and errors in their exponentials on the negative axis are bounded by the argument errors plus rounding. Relative errors in the short positive products, quotients and roots are below 10⁻⁷⁰ before the factors 3−x and the signed local sum. Those subtractions can be bounded absolutely by adding operand errors, with operands below 10³ in physical units. The powers of two for rounding are exact. The minimum distance from a 36-bit rounding boundary was over .00043 grid units, computed as the minimum of 1/2−abs(2³⁶w⁰_G−round(2³⁶w⁰_G)). The sum over stars and the finite shell sum have fewer than 10⁵ terms, far inside the stated allowances. For the local tail up to 8000 the exponent has magnitude below 251, still with absolute argument error below 10⁻⁷⁰. The geometric remainder past 8000 is included in the analytic budget.
* Write ε=2⁻⁵³. Each P entry is below .2 in magnitude, by maximizing the Gaussian times its linear or quadratic factor, and the conversion and integer multiplication error is below 10⁻¹⁵. The Gram dot product has at most 2400 terms and absolute sum ≤ 96. Its rounding error is below 3e−11 by γ₂₄₀₀. Including input errors and the explicit two-by-two inverse (determinant > 210) costs less than 5e−11 per entry. The five-dimensional factorization costs less than 1e−11 more per entry by the update bound below. Multiplying by 5 still fits the 10⁻⁸ safety subtraction, including the image correction.
* For the large matrix, the full convolution is at most 3.60 in modulus by Cauchy. Conversion from its integer sum costs less than 2e−15. The dot product for the compressed square has absolute sum ≤ 3.60 as well, so the eight accumulators and final additions cost less than 2e−12 per entry. The v₃₆ entries are exact. The kinetic entries below 67, short projector quadratic form (sum of absolute h entries below 71), scale factors and additions fit a combined **10⁻¹⁰ per entry** assembly allowance including the leakage error.
* For clarity, one can bound the Cholesky errors without assuming a well-conditioned factor. Follow any upper entry through the in-place updates, reading them backwards. Each subtraction recovers the old entry as the rounded product plus the new entry divided by 1+δ, |δ|≤ε. Each product costs at most one more rounding. The final division or square root recovers the remaining entry with at most two inverse factors. For a trailing entry the four added products with 100 are recovered the same way with reversed sign. Thus the absolute residual relative to the product of the **computed** factors is bounded by γ_(2n+40) times the sum of absolute factor products and added products. This follows by expanding backwards, since any coefficient is a product of at most 2n+40 direct or inverse rounding factors. Subnormal absolute errors below 2⁻¹⁰⁷⁴ per operation add less than 10⁻³⁰⁰ here, including rescaling by pivots with roots below 20. The panel order still updates each entry once per earlier pivot.
* elim checks each partial column sum of squares below 400 for each of the two pieces of the upper factor. Thus the exact combined sum for a column is below 802, allowing for the rounded check. By Cauchy the sum of absolute cross products is at most 802. The four added products contribute at most 400 because each guess entry is checked ≤1 in modulus. Hence γ₄₈₄₀·1202 < 7e−10 per entry. For the Gram test use γ₅₀·401 < 1e−11. For the full test even 2e−9 per entry including assembly costs at most 2400·2e−9 in operator norm. I allow **0.0001 Ry**. The computed factor product is positive semidefinite. This argument uses no conversion of a minimum pivot into an eigenvalue estimate.

The resulting form bound at every vertex on its cell's kernel is .733−.0001. Indeed the finite loss can be charged on the entire vector since its retained part has no larger norm. Interpolation and the local perturbation give, **on each of the 24 cells**,

    λ₅ ≥ .733 − .0001 − .089782638 − .00000016 = .643117202 Ry > .642345 Ry.

The lowest pre-square-root pivot exceeded .01444 in the Gram tests and 9.965 in the first eliminations. Here are the minimum final-stage pivots over four vertices, rounded down to three places, as reproducibility checks. Each entry corresponds to the same lower bound above.

| Cells in driver order | Minimum pivots in order |
|---|---|
| 0–7 | 0.674 0.896 0.896 0.896 0.963 0.963 0.963 0.879 |
| 8–15 | 0.674 0.896 0.896 0.896 1.062 0.961 0.961 1.029 |
| 16–23 | 0.674 1.156 1.009 1.009 1.062 1.062 1.025 1.080 |

Removing the 100 UUᵀ term at Γ made the last elimination return its failure flag −1. The three Γ cells all passed with that term restored. This check and the first-page mutations guard against a test which would pass everything. They do not validate the historical tests in GAP.md.

### Reproduction source

These are my two programs for the lower bound, with the decoder and coefficient preparation together in repeat.py. They are specific to this trial, including its NPY layout. For the table of decimal sums the Python program reports the majorant starting after 1126, omitting the negligible geometric remainder. Replace 1127 by 1125 in the range to reproduce the driver's charge instead. The eight totals after the count are b₃₆, 36-bit inside error, b₄₀, 40-bit inside error, 40-to-56 difference, the 56-bit allowance and the two square sums. The double precision column file contains kinetic energy, both s columns and the p multiplier before the integer component. The C++ table reads only its first 11001 rows.

I ran the following in the folder containing the trial. Assertions are essential. The C++ calculation took about a minute of CPU time. Its 18 point lines give 8k, block and J sizes, Gram and first-stage minimum pivots and CPU time. The remaining 24 lines each give four final-stage minima. I reran this version and obtained the same 24 rows.

~~~sh
python3 repeat.py
g++ -O3 -march=native -ffp-contract=off repeat.cc -l:liblapack.so.3 -o repeat
./repeat
~~~

#### repeat.py

~~~python
import lzma,zipfile,io,ast,math,itertools
f=zipfile.ZipFile(io.BytesIO(lzma.open('ar-19-80-864.xz').read()))
def data(name):
 b=f.read(name+'.npy')
 l=int.from_bytes(b[8:10],'little')+10
 print(ast.literal_eval(b[10:l].decode()))
 return b[l:]
n=int.from_bytes(data('nq'),'little')
s=data('s')
words=[int.from_bytes(s[i::len(s)//8],'little') for i in range(len(s)//8)]
vals=[(w//2 if w%2==0 else -(w//2)-1) for w in words]
print(n,len(vals),vals[:10],[v/2**56 for v in vals[:10]])
first={}
for x,y,z in itertools.product(range(-math.isqrt(n),math.isqrt(n)+1),repeat=3):
 d=x*x+y*y+z*z
 if 0<d<=n and x%2==y%2==z%2:
  key=tuple(sorted(map(abs,(x,y,z))))
  p=(d,(y+z)//2,(x+z)//2,(x+y)//2)
  first[key]=min(first.get(key,p),p)
with open('stars','w') as out:
 for k,v in zip(sorted(first,key=first.get),vals,strict=True): print(*k,v,file=out)
for pos in [(0,0,0),(.5,0,0),(.25,)*3,(.5,.5,0)]:
 a=0
 for k,v in zip(sorted(first,key=first.get),vals):
  for g in set(itertools.permutations(k)):
   a+=v/2**56*math.prod((2*math.cos(2*math.pi*x*y) if x else 1) for x,y in zip(g,pos))
 print(pos,a,8+a,8+2*a)
from decimal import Decimal as D,getcontext
from itertools import product
import math
getcontext().prec=76
pi=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286')
om=D('10.04')**3/4
u=2*pi/D('10.04')
def loc(n):
 y=u*u*n
 return 2/om*(-D('.08')*y).exp()*(-32*pi/y-D('7.1')*(2*pi*D('.16'))*(2*pi*D('.16')).sqrt())
def rnd(v,b):return int((v*2**b).to_integral_value())
def weight(k):
 return 2**sum(x!=0 for x in k)*[0,1,3,6][len(set(k))]
total=[D(0)]*8
count=0
dis=0
with open('local','w') as out:
 for line in open('stars'):
  *k,s=map(int,line.split());n=sum(x*x for x in k)
  v=loc(n)+8*pi*s/(om*u**2*n*2**56)
  w=weight(k);count+=w
  a,b,c=[D(rnd(v,l))/2**l for l in (36,40,56)]
  dis=max(dis,abs(b-c)*2**56)
  total=[t+w*x for t,x in zip(total,[abs(a),abs(a-v),abs(b),abs(b-v),abs(c-b),D(1)/2**56,a*a,b*b])]
  print(*k,rnd(v,36),file=out)
print('unit',u,u*u,'loss',u*u*15/128*D('1.9562248'),u*u*15/288*D('1.9562248'))
print('count',count,'maxdiff',dis,'rad',u*D(1126).sqrt())
print(*total,sep='\n')
tail=sum(2*(2*D(n).sqrt()+1)**2*abs(loc(n)) for n in range(1127,8001))
print('tail',tail,'tau',total[3]+total[5]+tail)
print('real tail',sum(weight((x,y,z))*abs(loc(x*x+y*y+z*z)) for x in range(90) for y in range(x,90,2) for z in range(y,90,2) if 1126<x*x+y*y+z*z<=8000))
with open('cols','w') as out:
 for n in range(11001):
  y=u*u*n/64
  def g(r):
   t=2*pi.sqrt()*r
   return (t*t*t/om).sqrt()*(-r*r*y/2).exp()
  r=D('.31738081');p=D('.35161921')
  print(float(y),float(g(r)),float(g(r)*2*(3-y*r*r)/D(15).sqrt()),float(g(p)*D(2).sqrt()*p*u/8),file=out)
~~~

#### repeat.cc

~~~cpp
#include<bits/stdc++.h>
using namespace std;
using V=array<int,3>;using D=vector<double>;using P=array<double,5>;
int norm2(V v){return v[0]*v[0]+v[1]*v[1]+v[2]*v[2];}
V sub(V a,V b){for(int i=0;i<3;i++)a[i]-=b[i];return a;}
V mom(V v,V k){for(int i=0;i<3;i++)v[i]=8*v[i]+k[i];return v;}
long long v[65][65][65];double conv[32][32][32];
long long pot(V a){return v[abs(a[0])][abs(a[1])][abs(a[2])];}
double Y[11001],B[11001],C[11001],A[11001];
void init(){
 ifstream cols("cols");for(int i=0;i<11001;i++)assert(cols>>Y[i]>>B[i]>>C[i]>>A[i]);
 ifstream f("local");V t;long long r;
 while(f>>t[0]>>t[1]>>t[2]>>r){do{v[t[0]][t[1]][t[2]]=r;}while(next_permutation(t.begin(),t.end()));}
 vector<V> pts;
 for(int i=-33;i<=33;i++)for(int j=-33;j<=33;j++)for(int k=-33;k<=33;k++)if(pot({i,j,k}))pts.push_back({i,j,k});
 for(int i=0;i<=26;i++)for(int j=i;j<=26;j+=2)for(int k=j;k<=26;k+=2){
 t={i,j,k};if(norm2(t)>675)continue;__int128 sum=0;
 for(auto a:pts)sum+=(__int128)pot(a)*pot(sub(t,a));
 do{conv[t[0]][t[1]][t[2]]=ldexp((double)sum,-72);}while(next_permutation(t.begin(),t.end()));}
}
// upper triangle. Eliminate the first h columns in panels.
double elim(D& f,int n,int h){
 double least=1e6;
 for(int a=0;a<h;a+=32){
 int e=min(h,a+32);
 for(int i=a;i<e;i++){
 double* x=&f[i*n];
 if(!(x[i]>0 && x[i]<400))return -1;
 least=min(least,x[i]);x[i]=sqrt(x[i]);
 for(int j=i+1;j<n;j++)x[j]/=x[i];
 for(int j=i+1;j<e;j++){
 double t=x[j];double* y=&f[j*n];
 for(int k=j;k<n;k++)y[k]-=t*x[k];}}
 for(int j=e;j<n;j++){
 double* y=&f[j*n];
 for(int i=a;i<e;i++){
 double* x=&f[i*n];double t=x[j];
 for(int k=j;k<n;k++)y[k]-=t*x[k];}}}
 for(int i=0;i<n;i++){double s=0;for(int j=0;j<min(h,i+1);j++)s+=f[j*n+i]*f[j*n+i];assert(s<400);}
 return least;}
struct Result{D S;int n;double tail,piv;};
const double aa=20.49897398,ab=-4.33969044,bb=11.20503254,pp=9.95760202;
Result point(V k){
 vector<V> g;
 for(int l:{1,0})for(int i=-15;i<=15;i++)for(int j=-15;j<=15;j++)for(int z=-15;z<=15;z++){
 V t={i,j,z};if((i-j)%2||(j-z)%2||(norm2(t)>36)!=l)continue;
 if(norm2(mom(t,k))<=10800)g.push_back(t);}
 int n=g.size(),m=count_if(g.begin(),g.end(),[](V t){return norm2(t)<=36;});
 vector<P> p;D diag,gram(25);
 for(auto a:g){V t=mom(a,k);int y=norm2(t);diag.push_back(Y[y]);
 p.push_back({B[y],C[y],A[y]*t[0],A[y]*t[1],A[y]*t[2]});
 for(int i=0;i<5;i++)for(int j=0;j<5;j++)gram[i*5+j]+=p.back()[i]*p.back()[j];}
 for(int i=0;i<5;i++)gram[6*i]-=1.00000001;
 gram[1]-=sqrt(.6);
 double det=aa*bb-ab*ab;
 gram[0]+=.60*bb/det;gram[1]-=.60*ab/det;gram[6]+=.60*aa/det;
 for(int i=2;i<5;i++)gram[6*i]+=.60/pp;
 double tail=elim(gram,5,5);
 assert(tail>0);
 D w(n*n),f(n*n);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)w[i*n+j]=ldexp(double(pot(sub(g[i],g[j]))),-36);
 for(int i=0;i<n;i++)for(int j=i;j<n;j++){
 V t=sub(g[i],g[j]);double s=0;
 const double *x=&w[i*n],*y=&w[j*n];
 // 8 partial sums
 double z[8]={};int l=0;for(;l+8<=n;l+=8)for(int a=0;a<8;a++)z[a]+=x[l+a]*y[l+a];
 for(auto a:z)s+=a;
 for(;l<n;l++)s+=x[l]*y[l];
 double E=conv[abs(t[0])][abs(t[1])][abs(t[2])]-s;
 P a=p[i],b=p[j];double h=aa*a[0]*b[0]+bb*a[1]*b[1]+ab*(a[0]*b[1]+a[1]*b[0])+pp*(a[2]*b[2]+a[3]*b[3]+a[4]*b[4]);
 f[i*n+j]=(i==j?diag[i]-.733:0)+x[j]+.97*h-E/10;
 }
 double piv=elim(f,n,n-m);assert(piv>0);
 D S(m*m);
 for(int i=0;i<m;i++)for(int j=i;j<m;j++)S[i*m+j]=S[j*m+i]=f[(n-m+i)*n+n-m+j];
 return {S,n,tail,piv};}
extern "C" void dsyev_(const char*,const char*,int*,double*,int*,double*,double*,int*,int*);
int main(){
 init();V O={},X={8,0,0},L={4,4,4},U={8,2,2},K={6,6,0},W={8,4,0};
 using Tet=array<V,4>;vector<Tet> cells;map<V,Result> tab;
 for(Tet t:vector<Tet>{{O,L,K,W},{O,L,U,W},{O,X,U,W}}){
 for(int i=0;i<8;i++){V b={i/4,i/2%2,i%2},a={0,1,2};do{
 V r=b;Tet c;bool ok=true;
 for(int j=0;j<4;j++){if(j)r[a[j-1]]++;if(!(r[0]>=r[1]&&r[1]>=r[2]))ok=false;
 for(int l=0;l<3;l++){c[j][l]=0;for(int f=0;f<3;f++)c[j][l]+=r[f]*(t[f+1][l]-t[f][l])/2;}}
 if(ok){cells.push_back(c);for(auto p:c)tab[p]={};}
 }while(next_permutation(a.begin(),a.end()));}}
 assert(cells.size()==24 && tab.size()==18);
 for(auto& [k,q]:tab){q=point(k);assert(q.n<=2400 && q.S.size()==259*259 && q.tail>.014 && q.piv>9);printf("%d%d%d n=%d m=%g tail=%.8f pivot=%.6f t=%.2f\n",k[0],k[1],k[2],q.n,sqrt(q.S.size()),q.tail,q.piv,clock()/1.e6);fflush(stdout);}
 int idx=0;
 for(auto c:cells){
 V near=*min_element(c.begin(),c.end(),[](V a,V b){return norm2(a)<norm2(b);});D t=tab.at(near).S;
 int m=sqrt(t.size()),lw=80*m,info;D wk(lw),lam(m);
 dsyev_("V","U",&m,t.data(),&m,lam.data(),wk.data(),&lw,&info);assert(!info);
 printf("%d ",idx++);
 for(auto k:c){
 D a=tab.at(k).S;
 for(int l=0;l<4;l++)for(int i=0;i<m;i++){assert(abs(t[l*m+i])<=1);for(int j=i;j<m;j++)a[i*m+j]+=100*t[l*m+i]*t[l*m+j];}
 double last=elim(a,m,m);assert(last>.67);printf(" %.7f",last);}puts("");}
}
~~~
