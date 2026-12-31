# Referee report on the coarse fcc argon interval

| Item | Verdict | Finding |
|---|---|---|
| 1. Endpoints | SOUND | Both formulas and the directions of rounding agree for a consistent run. |
| 2. Bounds specific to the implementation | GAP | The numerical allowances suffice for this run. The floating point argument needs qualifications. See the individual verdicts below. |
| 3. Quadrature and interpolation | SOUND | The stated orders work for one fixed polynomial X per wedge. |
| 4. Uniform frame estimates | SOUND | The estimate between nodes applies to every fixed Rayleigh quotient, including at eigenvalue crossings. |
| 5. Symmetry | GAP | Rotate the computed pieces, including the frame. A single polynomial continued around the zone need not have the symmetry. |
| 6. Error accounting and gap hypothesis | GAP | No energy charge is missing. The code does not explicitly test the coefficientwise premise. There is also a proof using only the summed error. |
| 7. Energy convention | GAP | The endpoints are electronic energies in a particular zero-mode convention. Two constants are needed for the usual total energy. |
| 8. Claims in the README | WRONG | Several general statements fail, including the sufficiency of the stated restart assumptions. |

**Conclusion.** I would accept the interval
**−6.14660647043455 ≤ E ≤ −6.14660505768312 Ry per primitive cell**
for the functional in §7 under the stated spectral hypothesis and the arithmetic and run consistency conditions below. I found no reason to enlarge it for a clean computation. I cannot certify from the record alone how the saved slices were produced.

I checked the five source digests against the JSON. All match. I read the code, the two supplied notes, the earlier derivation and the tests. I used small independent calculations. I did not rerun the checker, reconstruct the trial data, inspect its saved state, or verify external parameter tables or helium records. In particular the trial and state are absent. The displayed balls in the JSON lose digits and do not allow independent reconstruction of the rational endpoints. SOUND refers to the indicated mathematical or implementation claim. GAP marks a missing justification or condition supplied here. WRONG identifies a false statement and its scope.

## 1. The two endpoints

**SOUND.** Write ⟨·⟩ for normalized zone average and † for adjoint. Matrix norms are operator norms unless marked F for Frobenius. Use one-spin occupations 0 ≤ γ ≤ I with ⟨tr γ⟩ = n = 4, including all states of finite energy. Let A be the unshifted operator actually integrated, with rounded local field w and polynomial nonlocal term. Write L = A − νI. Let s be the trial density on nonzero modes and ρ the two-spin density of γ. Use the Coulomb norm of §7. Completing the square gives

    E(γ) = 2nν + 2⟨tr Lγ⟩ − ‖s‖_h²/2 + ‖ρ−s‖_h²/2 + error,
    |error| ≤ T = 2n(τ+e).

Indeed the linear Hartree cross term is the trace of the convolution by h s with both spins. For a bounded self-adjoint error J, |tr Jγ| ≤ ‖J‖ tr γ. This uses only the mean occupation, including in the return of the single common ν. No pointwise filling constraint is needed for the lower bound. All fields added to the kinetic diagonal here are bounded, by absolute summability or finite rank with bounded columns. The fibers have compact resolvent and the finite trial frames are in their operator domains.

Put R = ⟨‖LU−UX‖_F²⟩ and let σ be the group-averaged two-spin density of U(I−F)U†, where S = U†U and F = S−I. Put M = U†LU, Y = US^(−1/2), Q = YY†. Assume at every k

    ‖F‖ ≤ ε < 1,    −m̄I ≤ M ≤ −μI,    μ > 0,    λ_(n+1)(L) ≥ β > 0.

Then Y†LY ≤ −μI/(1+ε), hence L has exactly n negative eigenvalues. Their sum bounds tr Lγ below by diagonalizing L. Here is a direct proof of the residual estimate independent of the missing earlier lemma. Set B = βI−L and D = Y†BY ≥ δI with δ = β+μ/(1+ε). The positive spectral subspace of B has dimension n. On the form domain,

    B ≤ B Y D⁻¹ Y† B.

For any vector f in that domain subtract YD⁻¹(BY)†f. The remainder is B-orthogonal to Y and cannot have positive B-form, since that would give n+1 positive directions. Expand the square. Taking the trace on the positive spectral subspace and then bounding by the full trace on the right gives

    tr B₊ ≤ tr D + tr D⁻¹ [(I−Q)LY]†[(I−Q)LY].

Thus the excess of the Ritz sum tr Y†LY over the negative sum is at most ‖LU−UX‖_F²/[δ(1−ε)]. This follows by inserting (I−Q)(LU−UX)S^(−1/2). The proof permits any X. The X in reading.md for the unshifted residual is the code's X plus νI.

Now S⁻¹−(I−F) = F²S⁻¹ ≥ 0, with trace at most tr F²/(1−ε). Thus the two-spin mean trace correction is in [−D_f,0], where D_f = 2m̄q/(1−ε) and q = ⟨tr F²⟩. For the upper trial take γ = Q. The positive difference Q−U(I−F)U† has trace exactly tr F² by cycling S. Each Fourier coefficient is a trace against a shift of norm one. After spin and averaging the change is at most 2q, supported on differences of trial waves of length at most 2K. Consequently ‖ρ_Q−s‖_h ≤ a+2c_K q with a ≥ ‖σ−s‖_h and c_K² the sum of h_G over those nonzero modes, or the entire enclosing sphere. This also explains why no 1/(1−ε) occurs in this density term. Drop the nonnegative square below. Above one could omit D_f. Both displayed ends of reading.md follow with its additive C set to zero.

**Code and rounding.** In the normal path with no test switches, energy.py:344–385, 514–592 computes the following. All ball operations enclose both ways unless an endpoint is explicitly selected.

| Quantity | Use at lower end | Use at upper end |
|---|---|---|
| B₀ = 8ν + 2⟨tr (2I−S)M⟩ − ‖s‖_h²/2 | Lower side, hence upper side of the subtracted norm | Upper side, hence lower side of the subtracted norm |
| 2m̄q/(1−ε) | Subtract upper bound | Add upper bound |
| 2R/[δ(1−ε)] | Subtract upper bound | Absent |
| (a+2c_K q)²/2 | Absent | Add upper bound |
| 8τ and 8e | Subtract both upper bounds | Add both upper bounds |

The loops use all pairs, reflecting the stored triangle. For real symmetric X the residual sum is tr U†L²U − 2 tr XM + tr XSX, and the density matrix is the weighted sum of c(2I−S)c† for U = u c. The wedges are weighted by exact rational shares. The electron count uses bands. The shift and assumed threshold are fractions 72/125 and 128469/200000. The code uses absolute upper bounds for R and q even if a lower ball endpoint is negative. It rounds ε and m̄ upwards and takes their maxima over wedges. It rounds μ downwards and takes its minimum. Thus 1−ε and δ use their smaller sides for the losses, including subtracting an upper e in β. It checks β, μ, 1−ε and δ strictly positive. The upper norms a, c_K, τ and e enter monotonically. The code propagates balls through the final sums, so rounding of B₀ is already included.

The hypotheses on S and M hold off the nodes by §§3–4. The zone extension is in §5. Only the exact-projector fifth-level hypothesis is external to the mathematics of this run. Its transfer needs §6. The density estimate in §2 and exact integration require arithmetic as specified there and coherent data throughout a wedge, including after any restart.

At energy.py:584–591, check.ends takes the lower endpoint of low and upper endpoint of high as exact dyadics. check.decimal floors and ceilings respectively after multiplying by 10¹⁴, correctly also for negative numbers. From the JSON fractions I obtain −6.146606470434541453… and −6.146605057683125656… . The decimals extend them by about 8.55·10⁻¹⁵ and 5.66·10⁻¹⁵ Ry. The rational width rounds to 1.4127514157970496·10⁻⁶. That float and the shortened term strings are diagnostics.

## 2. The thirteen rows of the README table

I distinguish the projector block matrix h from the scalar Coulomb weights h_G. Hats denote the actual binary projector polynomial. Row numbers follow README.md:203–215.

**1. Operator error — SOUND.** The scalar rule is also in the rounding paragraph of the projector note. For B = Ph^(1/2) and J = (P−P̂)h^(1/2) the difference is BJ†+JB†−JJ†. Its norm is at most s(2b+s) when ‖J‖ ≤ s = δ_P+η and ‖B‖ ≤ b. In taylor.py:153–162 the near and omitted rows have orthogonal ranges, so δ_P is the maximum of the square roots of near_part² + tail over the three wedges. The outer upper endpoints are in the safe direction.

In bounds.py:177–237,298–300, norm2 uses the weighted Gaussian moments of Theorem 2. The remainder factor is distance^(d+1)/(d+1)! and the moment uses z^(d+1) on each side. The p direction parallel to the displacement maximizes this moment. The two s columns are kept together, including their signs. The scalar and two-dimensional tests check positive h in Ry. Trace and determinant of Sh give the eigenvalues of h^(1/2) S h^(1/2), with the discriminant bounded upwards before the root. Power zero gives b². The tail routine checks both decay inequalities of Lemma 2 and includes the image sum and the factor 1/(8π^(3/2)b_tail^(3/2)) after cancellation of volume. The corner search necessarily gives W/2 since O and W force a radius at least half their separation and that midpoint attains it. The table uses the same center and checks the lattice, wedge vertices and column order. Theorem 2 and its Lemmas 1–2 suffice. Lemma 4 is a lower bound for a different cutoff, with no role in this enclosure.

**2. Coefficient error η — GAP, closed here.** The target for each coefficient is an absolute error at most

    16·2⁻⁵² A + 2⁻¹⁴⁰ + 2⁻⁵⁷,

where A is the computed sum of absolute products. This allows cancellation in the second s column. It does not assume the resulting integer is the nearest to the exact Taylor coefficient.

Here is a bound with slack for taylor.py:67–71,86–150. Put u_f = 2⁻⁵³. For each float factor a, nearest checks |a−a_exact| ≤ 2u_f |a| + 2⁻¹⁸⁰ and |a| ≤ 256 in balls. For a product of four, the terms containing an absolute perturbation are at most 4·257³·2⁻¹⁸⁰ < 2⁻¹⁵³. Use fl(z) = z(1+θ)+ξ, |θ| ≤ u_f, |ξ| ≤ 2⁻¹⁰⁷⁵. Three multiplications amplify their additive errors by less than 4·257² in total. Relative to the magnitude of the **computed** product a safe relative allowance is

    (1+2u_f)⁴/(1−u_f)³ − 1 < 12u_f.

The inverse factor avoids treating a forward relative error as a backward one. With the additive errors included, 2⁻¹⁵⁰ per product suffices. For up to four products let L be the exact sum of their computed magnitudes. The signed additions cost at most ((1+u_f)³−1)L plus negligible underflow, and A ≥ (1−u_f)³ L up to the same absolute error. Combining gives less than 16·2⁻⁵² A + 2⁻¹⁴⁵ before quantization. No overflow is possible with the factor bounds. The size check A < 16 leaves ample room for the signed integer. Scaling up by 2⁵⁶ is exact, rint adds at most half a unit and the integer conversion preserves the result. For large scaled floats the representable numbers are already integers.

For each multi-index α use the triangle inequality on the vector of all five columns stacked together. The constant allowance is multiplied by √(5 rows), and the relative allowance by the root sum of A². Sum these bounds times X^α with X = (1/2,1/2,1/2) from coordinatewise corner maxima in units 2π/a. This bounds the Frobenius norm at every wedge point by convexity of each absolute coordinate and the monomial expansion. Multiply by √‖h‖ using the largest Ry block norm. Lines 140–148 do this, with the unused absolute slack covering row 3. The polynomial is subsequently evaluated by enclosed operations. There is no second binary64 evaluation error to charge.

**3. Summing squares — GAP for this run, WRONG as an unrestricted relative statement.** Squaring the binary64 number 2⁻⁶⁰⁰ gives zero. No factor 1.01 recovers its exact square. Also a bound on upward relative growth alone is not the needed direction. At reach 28 the integer shell cutoff is 2001. Counting equal-parity triples gives 93,729 rows, hence 468,645 nonnegative squares per α. Including squares and the five channel updates, there are fewer than 10⁶+10 operations in total. The code does not impose this particular count for all reaches.

For ordinary binary64 squaring and addition, with S_f the computed sum, the exact sum of squares of the computed sizes is at most

    (1−u_f)^(−1000010) (S_f + 1000010·2⁻¹⁰⁷⁵) ≤ 1.01 S_f + 2⁻¹⁰⁵⁴.

Propagate lower bounds from the leaves, or invert each operation, using nonnegativity. Even the later core.gram limit of 2²¹ rows would allow the same factor with a slightly larger additive term. Taking square roots costs at most another 2⁻⁵²⁷ in the coarse case before the small relative multiplier. The slack between 2⁻¹⁴⁵ and 2⁻¹⁴⁰ in row 2 more than pays for it per monomial. This proves the implemented η under ordinary square operations, including gradual underflow. It requires that the array expression `size**2` implement binary64 squaring or a comparably bounded operation.

One can even recover the purely relative factor for these particular sums. I checked just the first s column at the retained cubic triple (0,0,2). Put t = 2πr₀/a in [0.19862,0.19863]. For each b in {1/2,1/4,2} start at p₋₁ = 0, p₀ = 1 and use rational interval operations on p_(j+1) = (−bt p_j−p_(j−1))/(j+1). For j through 9 the minima of 0.9·0.19862^j times the distance of the p_j interval from zero exceed respectively 1.10·10⁻¹⁰, 5.58·10⁻¹¹ and 3.58·10⁻¹⁰. The omitted Gaussian factor is above 0.9. The column constant exceeds 0.07. Thus every multi-index has a computed product of magnitude above 10⁻³⁵ by the factor checks in row 2. Its square alone makes the additive underflow allowance negligible compared with 0.01 of the sum. This last check is independent of the checker.

**4. One-dimensional Taylor series — SOUND.** For s = t x, write exp(−(y₀+s)²/2) = Σ f_j s^j. Differentiation gives (j+1)f_(j+1) = −y₀ f_j−f_(j−1), with f_(−1)=0. Multiplying a series by y₀+s gives y₀ f_j+f_(j−1). Two repetitions and multiplication by t^j give taylor_1d in balls. Here t = r_l 2π/a and y₀ = t(G_cart+CENTRE) in integer lattice units, component by component. Tensor products restricted by total degree therefore give the Taylor series used in Theorem 2.

As a normalization check, let C(r) = (2√π r)^(3/2)/√Ω, y = r(G+k) in physical units. The two s prefactors are C(r₀) and C(r₀)·2(3−|y|²)/√15. Each p prefactor is √2 C(r₁)y_j up to its common phase. Each multiplies exp(−|y|²/2). These follow by taking the Gaussian transform, its negative Laplacian and its first derivatives with the normalizations in bounds.projector. They agree with first, third minus the three second terms, and p in taylor.py:120–133. In particular the relative s sign and the conversion from y_j to momentum are correct.

**5. Overlaps with rounded convolution — SOUND.** A row of w∗u has scale 2⁻⁹⁰ before discarding 32 bits. Rounding costs at most 2⁻⁵⁹. On N rows Cauchy–Schwarz thus gives ω‖Q‖₂ with ω = √N·2⁻⁵⁹ for each coefficient column Q. overlaps selects all projector rows in the sum box, pads zeros outside and checks the common prefix of the two spheres. It takes ‖Q‖ from the scaled diagonal of the integer Gram matrix, using index (column number) times monomial count plus monomial index. It widens the convolution cross term before adding κNu. The proof applies separately to each monomial even if its error correlates with others.

Two inherited arithmetic details matter here and for the density.

* core.Convolver pads the index box to the componentwise sum of lengths minus one. Products therefore add indices without aliasing. The tested product of squared norms bounds each coefficient strictly below 2⁹⁴ in absolute value for 96-bit slots. Adding 2⁹⁵ and 2³¹ per slot leaves it in range without carries. Dropping 32 bits and undoing the bias rounds negative numbers correctly too.
* The integer columns have magnitude at most 2³⁵ after the tested shifts and N < 10⁵ wherever they are nonzero, so multiplication by N or a lattice coordinate fits. core.gram checks its inputs, splits them in balanced base 2²¹ and uses dot products of length at most 8192 with limbs of magnitude at most 2²⁰. Every partial sum of products is an integer of magnitude at most 2⁵³. Up to 256 such blocks fit in int64 and reconstruction uses Python integers. This requires ordinary binary64 dot products, including ordinary fused multiply-add, without changes such as forming products of sums of blocks. The randomized modular check is a safeguard only.

**6. Nonlocal contributions — SOUND.** Put L₀ = H_loc(k), y = P̂†U and z = hy. Expanding A U = L₀U + P̂z adds y†hy to the unshifted compression and

    2 Re tr (P̂†L₀U)†z + tr z†(P̂†P̂)z

to the squared norm. The arrays are real. overlaps groups every ordered monomial pair by the sum of its exponents using add.at and fills one triangle of the projector Gram polynomial. forms contracts the five blocks against the band coefficients, constructs P̂†L₀U by adding the momentum and |k|² terms, and dots 2P̂†L₀U + (P̂†P̂)z with z. This includes the cross term on rows outside the frame sphere.

For the local part, core.momenta represents 2k·G as z_g·g and gives t = |k|². core.grams with inside=False includes the full product w∗u, also beyond the frame. The triangle inequality on the two support radii justifies the larger sphere. It widens each mixed product by ω times the other norm and each pair of rounded columns by ω times the sum of rounded norms plus ω², using the full local row count. core.small_forms and check.squares then expand (κN+w∗)u + (z_g·g)u + tu. In the square, 2t M_loc−t²S already includes the right t² term. No energy cutoff removes the unrepresented rows of the residual.

**7. Shift — SOUND.** Expanding ‖AU−νU‖_F² gives ‖AU‖_F² − 2ν tr U†AU + ν² tr S. at_points adds both projector contributions first, uses the unshifted compression in this identity, then subtracts νS from the compression. Thus the shift is taken once.

**8. Largest eigenvalue at a point — SOUND.** For a symmetric realization, elimination on xI−M without pivoting gives successive symmetric Schur complements. Positive pivots give a factorization with a positive diagonal by congruence. The interval updates contain each exact update by induction because a pivot must be strictly positive before division. The float eigensolver only proposes x before slack. top_level returns the upper endpoint of the successful x including slack. For dimension one this is a non-strict upper bound directly. The docstring's strict inequality would fail for the scalar zero, harmless for the later strict sign test.

**9. Between angular grid points — SOUND.** The excess over the maximum grid eigenvalue is bounded by (step²/8)Σ_j |j|²‖C_j‖_F. Apply scalar linear interpolation successively to fixed unit-vector quadratic forms, then take their supremum. Section 4 gives the proof and checks the implementation.

**10. Local tail — SOUND for physical parameters.** Assume r_loc > 0 and Z ≥ 0, with either sign of C₁ and C₂. energy.tail sums the intervening lattice shells explicitly by N and phase with absolute upper bounds. The enumeration uses |g_i|² ≤ N(M⁻¹)_ii for the lattice metric M, by Cauchy–Schwarz. For ρ < |G| ≤ ρ+1, disjoint reciprocal cells fit inside the ball of radius ρ+1+D, with D bounded by the sum of the three edge lengths. Divide that volume by (2π)³/Ω. For the size bound use the atom count, the exponential and 1/ρ² at the inner edge and 3+r_loc²(ρ+1)² for the absolute polynomial factor. The successive count ratio is ((ρ+2+D)/(ρ+1+D))³. The nonnegative bracket grows by at most ((ρ+2)/(ρ+1))² and the Gaussian contributes exp(−(2ρ+1)r_loc²/2). All three ratios decrease. The tested product below 1/2 makes twice the first shell bound sufficient. If outer is inside the input sphere the extra shells only overcount. For argon outer = 7903 and the ratio is about 0.000137.

The word “any” would be WRONG for arbitrary signed Z. With Z negative, C₂ = 0 and inner = outer, choose positive C₁ arbitrarily close to canceling the negative term in the size bracket at the starting radius. The true radial contributions add, while the shell formula tends to zero and the ratio test is unchanged. For example take the argon lattice, r_loc = 0.4, Z = −1, C₁ = 0.0795807055 and inner = outer = 400. The ratio is about 0.171. The absolute shell estimate is below 3·10⁻¹⁴ Ry, but the single wave (20,2,0) in cubic reciprocal units has N = 404 and contributes over 4·10⁻⁹ Ry. Neither built-in ion has this problem.

**11. Density integers — SOUND.** In energy.py:390–460 the array b represents orbitals at scale 2⁻⁴⁴. Autocorrelation by reversal and convolution gives scale 2⁻⁵⁶ after rounding. Cauchy–Schwarz bounds the absolute rounded integer for each column by floor((Σ b_i²+2³¹)/2³²), including ties. The tested sum of these bounds is below 2⁶², also bounding every partial total. Write each signed total as 2²⁴H+L with arithmetic right shift, |H| ≤ 2³⁸ and 0 ≤ L < 2²⁴. At most 2¹⁰ signed additions have magnitudes at most 2⁴⁸ and below 2³⁴ respectively. Equality in the first crude bound is harmless. Recombination, doubling, differencing against order times s and squaring are in Python integers. This splits each integer into high and low bits.

The rest of the bound on a is important. Let C be the integrated small density matrix, u the fixed column map, Z the guessed dyadic factor and b' the scaled rounded orbitals. The code bounds ‖u‖² by 1+‖u†u−I‖_F. The trace norm of u(C−ZZ†)u† is at most ‖u‖²√r ‖C−ZZ†‖_F. With d = ‖uZ−b'‖_F, that of (uZ)(uZ)†−b'b'† is at most 2‖b'‖_F d+d² by expansion. Both bounds are doubled for spin. The factorization need not be accurate. Its defect is measured in balls and d comes from check.residual_square with shift 62+34−44. Its 18- and 31-bit splits give fewer than 2¹⁰ products of magnitude below 2⁵⁰ per integer dot product, then exact recombination. The range checks on Z and b justify their integer casts. Each rounded correlation adds at most 2⁻⁵⁷ per column before spin. These trace and rounding bounds apply coefficientwise and survive averaging. They form the local variable eta, unrelated to projector η.

The lattice through 4 max N contains every difference. The code sums exact squared integer discrepancies by shell, divides by order² and restores the binary scale. It excludes G = 0, adds any s beyond that sphere, and counts all nonzero modes through it for c_K². Here K means the largest actual trial radius. Thus root(a2)+ck·eta is an upper bound by the triangle inequality.

**12. Point counts — SOUND.** The tensor product rule must cover the maximum of the two squared degrees plus the Jacobian degree on each axis. The cosine transform must cover the degree of M separately. The proof and numbers are in §3.

**13. Stored balls — SOUND for containment.** pack saves the midpoint and an enclosing radius as integer mantissas and binary exponents, entrywise in matrix order. unpack reconstructs the midpoint plus [−1,1] times that radius at 256 bits. The finite dyadics here fit, and even outward widening preserves containment. This proof does not identify which calculation a ball belongs to or guarantee identical derived float choices after a restart. See §8.

## 3. Quadrature and the Chebyshev grid

**SOUND.** Work on one reference wedge at a time. Set (u,v,w) = (1+t)/2 componentwise. The map in core.wedge_point is u[(1−v)A+v(1−w)B+vwC]. Each component, also after cartesian conversion and subtraction of the Taylor center, has degree at most one in each variable separately. The determinant in (u,v,w) has magnitude |det(A,B,C)|u²v. Dividing by the tetrahedron volume gives 6u²v. The three changes from [−1,1] to [0,1] supply the factor 1/8 in energy.integrals. This is a normalized mean, with wedge volume shares applied later.

Fix an axis of frame degree m. core.Frame.slices encloses values of the tensor polynomial with the stored floats as coefficients. Every Taylor monomial of total degree ≤ d becomes a polynomial of degree ≤ d in this axis. Neither the row mask nor the expansion point changes within the wedge. The working operator therefore has degree ≤ b = max(2,2d). Although the operator acts on infinitely many waves, its action on this U has fixed finite support. The kinetic part is quadratic, the local convolution constant in k, and the two projector factors cost at most 2d. No exact Gaussian is integrated.

S has degree ≤ 2m and M ≤ 2m+b. trial_x keeps the rectangular index set through 2m+2 on each axis, rounds the midpoint coefficients once and reflects the upper triangle. Thus LU has degree at most m+b and UX at most 3m+2. Squaring their difference takes at most p = max(2m+2b,6m+4). The cross term fits by adding the two unsquared degrees. The trace integrand has degree ≤ 4m+b ≤ p. Both tr F² and c(2I−S)c† have degree ≤ 4m. Neither S⁻¹ nor a norm with a square root is integrated. The density distance is formed after integration. A different polynomial at every node would invalidate this degree argument.

| Axis | m | deg M at most | Chebyshev count | deg X at most | p | Jacobian increment | Total | Gauss count |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| u | 8 | 34 | 35 | 18 | 52 | 2 | 54 | 28 |
| v | 6 | 30 | 31 | 14 | 48 | 1 | 49 | 25 |
| w | 4 | 26 | 27 | 10 | 44 | 0 | 44 | 23 |

An N-point Gauss rule integrates through 2N−1 by division by the degree-N orthogonal polynomial, leaving an interpolated remainder. Apply it successively. energy.py:162–176,349–360 chooses floor(total/2)+1 and uses ball nodes and weights. Testing the mass is an additional check. A prism has normalized Jacobian 2u, so the alternative increments (1,0,0) are correct too.

For degree D the D+1 distinct nodes cos(πj/D) determine the polynomial. check.transform uses the inverse cosine matrix with entries (2/D)w_i w_j cos(πij/D), where both endpoint weights are 1/2 and all others 1. Indeed the weighted cosine columns are orthogonal by the cosine product identity and the finite geometric sum, with squared lengths D/(2w_i). check.along moves one axis out and restores it. The order has the last index fastest, as in Frame.slices, at_points, the slice concatenation and trial_x. This proves recovery of the coefficients in balls, including those of S on the larger M grid. The checks at a few points in the tests are supplementary. The counts guarantee exactness for these degree bounds, without asserting that every particular integrand needs them.

## 4. Uniform bounds from finitely many matrices

**SOUND.** In energy.py:281–324 subtracting one from the constant diagonal coefficients converts the S series to F. For either series with coefficient matrices C_j,

    ‖Σ_j C_j ∏_i cos(j_i θ_i)‖ ≤ Σ_j ‖C_j‖_F.

The samples of §3 determine the series on the entire cube. size_of uses the diagonal once and each off-diagonal twice, then check.root takes an absolute upper endpoint before the square root and another afterwards. Thus the sums bound the operator norms ε and m̄ uniformly, with no mesh loss. The large constant part of M contributes to m̄ but not to its second derivatives.

For the sign, fix any unit vector x and let f(θ) = x† M(cos θ) x. The pure second derivative in direction i has magnitude at most Σ_j j_i²‖C_j‖_F throughout [0,π]³. On a segment of length h the linear interpolation error is bounded by sup |f″| times the product of distances to the two ends divided by two, hence by h² sup |f″|/8. Each one-axis interpolation operator has sup norm one. Telescope I−I₁I₂I₃ = (I−I₁)+I₁(I−I₂)+I₁I₂(I−I₃). The combined interpolant is a convex combination of the eight corner values. Thus

    sup λ_max(M) ≤ max_grid λ_max(M) + (h²/8) Σ_j (j₁²+j₂²+j₃²) ‖C_j‖_F.

This takes the supremum over x after interpolation. It needs no derivatives of an eigenvector or of an ordered eigenvalue.

The code uses the matching multi-indices from unravel_index and reevaluates the series on the grid including both endpoints with h = π/steps (default 40 subdivisions). The 41³ default points per wedge differ from the reconstruction nodes. At each one the proof in §2 row 8 returns an upper endpoint, so the ordinary maximum compares point bounds. Adding the bend term in balls and negating the upper endpoint gives a lower bound μ on the magnitude of the negative margin. energy.check tests every wedge and combines the worst cases. The reported ε near 0.001804, μ near 0.064084 and m̄ near 1.9704 are consistent with strict acceptance. The actual coefficient arrays and pivot tests cannot be verified from those three numbers.

## 5. What symmetry is used

**GAP in the README, closed by the rotated-piece convention of the notes.** The three wedges and the density average are correct for that extension.

In units 2π/a the reciprocal basis rows are (−1,1,1), (1,−1,1), (1,1,−1). They have the code's Gram matrix and determinant of magnitude 4. Their span over the integers is exactly the triples of equal parity, by the half-sum inverse in from_cube. The shortest vectors are the eight sign triples, so any lattice isometry preserving the origin permutes cube vertices and is a signed coordinate permutation. Conversely all 48 such operations preserve the lattice and map each basis row to a sign triple with reduced coordinates in {−1,0,1}. Hence core.group finds the full group.

In descending nonnegative coordinates the zone planes from the sign triples and the axial vectors of length 2 give x+y+z ≤ 3/2 and x ≤ 1. Its vertices are O = (0,0,0), X = (1,0,0), W = (1,1/2,0), K = (3/4,3/4,0), L = (1/2,1/2,1/2) and U = (1,1/4,1/4). The region lies within radius √5/2. All other reciprocal vectors have length at least √8, so their bisectors do not cut it. Its outer faces are XUW and LKWU. Split the latter along LW and cone to O. This gives exactly OLKW, OLUW, OXUW with disjoint interiors. Multiplication of the reduced tetrahedral volumes by 48 gives respectively 3/8, 3/8, 1/4, as in core.shares. The sum test alone would not prove coverage.

Let Π_T take the row G to GT. The local field and s are invariant because the origin structure factor is one and the integer star and character tests pass, including inversion. The zero extensions respect the spheres. The kinetic diagonal transforms by Π_T. The s projectors depend on length only. The three p components rotate orthogonally, with the same radial function and a scalar block of h. There is no s–p coupling. Thus the exact nonlocal term transforms by conjugation by Π_T, also under reflections. energy.nonlocal_symmetry and the fixed projector formulas give these hypotheses. It is both matrix indices that move.

For the image of a reference point k define the frame there to be Π_T U(k), use the same band-space X(k), and take the approximate nonlocal operator there to be Π_T P̂(k) h P̂(k)† Π_T†. This is an allowed choice of trial functions and auxiliary operator. All the scalar quantities and the operator error are then unchanged. It requires no symmetry of the stored column space and no rounding identity between separately computed projector tables. At a shared face choose one representation, also at the collapsed cube edges. Every choice satisfies the bounds and the choice on a null set leaves integrals unchanged. Independent wedge frames may jump. The exact Hamiltonian symmetry alone would not prove the claim for arbitrarily extended frames. For example rescaling the frame on one image changes q there. Even the degree-zero approximation about W/2 freezes a displaced Gaussian and need not be invariant under inversion of its rows.

A Fourier coefficient indexed by G transforms to the coefficient at the inverse image of G. Thus one must average the density coefficients themselves before taking a Coulomb norm. The fixed column map on all reference wedges lets the code first sum their small density matrices with the volume shares. It then averages the resulting coefficients over all T in density_distance. Using GT in place of the inverse gives the same sum since inversion permutes the group. All argon characters are one. This is the whole-zone trial density required in §1. No symmetry restriction was imposed on competitors in the lower bound.

## 6. Which operator has the gap and which errors are paid

**GAP in checking the precise premise, with a repair that preserves the recorded interval.** Use V for the exact zero-mean ionic local potential, w_exact for the exact local field V+h s, and w for energy.potential's dyadic field. All have zero constant mode. Outside the stored density sphere s vanishes, w_exact = V and w = 0. Distinguish

    H_w = kinetic + w + P h P†                 (gap hypothesis if w qualifies),
    A   = kinetic + w + P̂ h P̂†               (integration),
    L   = A − νI                               (sign and residual tests).

The physical functional uses V and the exact projectors. The Hartree square introduces s for analysis only. Inside the sphere energy.py:121–145 sums upper bounds on |V_G+h_G s_G−w_G| with star multiplicities. The same star rule holds for all three contributions. Outside, tail bounds Σ|V_G|. Hence τ bounds the operator error by the sum of absolute coefficients, since convolution is a sum of unitary shifts. It is neither a pointwise tolerance nor a second error on the density s. No accuracy assumption about s relative to the minimizing density is needed.

The gap premise in the question is understood to cover every allowed field for the **same** s and sphere. A digest is useful for comparison but does not prove this. With unit l = 2⁻⁵⁶, potential rounds the midpoint by floor(mid/l + 1/2), with ties upwards. A successful unique floor suffices for the midpoint. The distance to the true coefficient is at most l/2 plus the ball radius. Thus a radius ≤ 2⁻⁵⁷ suffices. The direct missing test is to require upper(exact − arb(v)·unit) ≤ unit at each representative, before accumulating τ. It would cover every G since the signs are exact. There is no ambiguity at zero or beyond the sphere.

For this input the actual precision margin should be very large. N ≥ 3, |s_G| < 64, h_G < 0.085, the absolute local prefactor including the bracket is below 0.74, and the exponential argument has magnitude below 36 through radius 21. The calculation uses 128 bits. For example, even relative input and elementary operation errors bounded by 2⁻¹⁰⁰ on the positive factors would leave ample room. Each term before the final addition uses fewer than 100 such factors counting multiplicity, with the exponential amplifying an argument error by at most a factor of order 36 in relative terms. A bound of 10⁵·2⁻¹⁰⁰ in absolute error would suffice. Mere containment by Arb does not assert a radius that small. Neither the individual radii nor the maximum discrepancy is in the JSON. The summed τ near 1.845·10⁻¹³ does not itself establish the per-mode tolerance of about 1.388·10⁻¹⁷. I expect w to qualify but would not cite an explicit program verification.

**Why the endpoints still follow.** If w qualifies, Weyl gives λ₅(L) ≥ β = β′−e−ν exactly as used. Otherwise apply the given hypothesis to w_exact itself, which qualifies, or to the exact interior with zero exterior. Weyl now gives β₀ = β−τ. This is still above 0.06634 from the recorded bounds. One must justify the residual denominator again. A sharper inequality absorbs the entire possible change, without rounding it away.

Use the proof in §1 with β₀. Write Δ = β₀ S−M and J = LU−UX. Then D = S^(−1/2) Δ S^(−1/2). The bound on the trace loss before multiplying by two is

    tr Δ⁻¹ J†(I−Q)J ≤ ‖J‖_F² / [β₀(1−ε)+μ].

This follows by cancellation of the S factors and Δ ≥ [β₀(1−ε)+μ]I. Subtracting the code's denominator (β+μ/(1+ε))(1−ε) from the sharper denominator gives

    2με/(1+ε) − τ(1−ε).

It is positive by a large margin even using ε > 0.00180, μ > 0.064 and τ < 2·10⁻¹³ from the printed balls for the bounds selected by the code. The first term exceeds 0.00022. Here ε is the selected numerical bound, not a lower bound on the actual frame defect. Thus even under the weaker transfer the residual charged below is sufficient. This is an additional proof for this record, not a branch in the program. Even if the assumption holds for just one unspecified member of that family, its distance from w is at most τ + 39,596·2⁻⁵⁶ < 8·10⁻¹³ by the triangle inequality. I counted 39,597 equal-parity triples including zero through N = 1126 at radius 21. The exterior difference is covered by the same tail in τ. Substituting this larger loss for τ only in the spectral transfer still gives a denominator gain above 0.00022.

**Accounting.** The uniform e includes the Taylor remainder, omitted projector rows and η for forming and quantizing the coefficients. It enters both the spectral transfer and the energy comparison. The two uses bound different quantities. The h entries are enclosed exactly from Ry fractions. The local rounding and tail cost 8τ at each end. The nonlocal comparison costs 8e at each end. R is computed for the shifted approximate operator, so no replacement of projectors inside R and no additional cross-term estimate for exact versus approximate R is required. The shift is an exact change of origin, with 8ν returned, not an error. In isolation B₀ changes by 2tq on increasing ν by t since tr (I−F)S = n−tr F². The frame correction already accounts for this.

For orientation, the printed data give β about 0.0663449999744, δ about 0.130314, residual loss about 1.0222·10⁻⁶, frame loss 1.9504·10⁻⁷, projector loss 2.048·10⁻¹⁰, potential loss 1.476·10⁻¹² and density loss 1.703·10⁻¹¹ Ry. The last three are separate. I find no omitted error charge in the calculation of the electronic energy.

## 7. Definition of E and the constant terms

**GAP in the model description.** The earlier observation is right. In Ry, with cell-normalized plane waves and charge per cell Fourier coefficients, define

    ρ_G = 2⟨Σ_J γ_k(J+G,J)⟩,    ρ_0 = 8,
    h_G = 8π/(Ω |G|²)      for G ≠ 0,
    V_G = (2/Ω) exp(−r²|G|²/2)
          · [−4πZ/|G|² + (2π)^(3/2) r³ C₁]     for G ≠ 0,    V_0 = 0.

Here a = 10.04 bohr, Ω = a³/4 = 253.012016 bohr³, Z = 8, r = r_loc = 0.4 bohr, C₁ = −7.1 Ha and C₂ = 0. The Coulomb norm is ‖f‖_h² = Σ_(G≠0) h_G |f_G|². Use the exact projectors of the note with h in Ry. The enclosed number is

    E = inf { 2⟨tr [(diag_J |J+k|² + P(k)hP(k)†) γ_k]⟩
              + Σ_(G≠0) V_G ρ_(−G) + ½ Σ_(G≠0) h_G |ρ_G|² }.

The infimum is over measurable periodic Bloch states (with reciprocal relabeling), 0 ≤ γ_k ≤ I, ⟨tr γ_k⟩ = 4, finite mean kinetic and Coulomb energies. The local sum already uses both spins. There is no restriction to the trial sphere or to polynomial states. The same enclosure holds with rank four imposed almost everywhere, since the lower argument includes those competitors and the upper trial has that rank. The proof does not establish that a nonlinear optimizer is insulating.

Only an infimum is needed. For the relaxed class one may also use a minimum. A minimizing sequence has bounded kinetic energy because of the bounded linear potentials and fixed charge. Take a weak-star limit of the matrix entries in bounded functions of k by a diagonal subsequence. Finite compressions preserve 0 ≤ γ ≤ I. The mean trace outside radius L is uniformly O(L⁻²) by the kinetic bound and bounded zone. Thus the charge passes to the limit. By positivity, deleting the cross blocks costs at most twice the square root of the product of the two mean block traces in mean trace norm. Hence every bounded linear potential term and each density coefficient converge by finite compression. The kinetic and Hartree terms are lower semicontinuous by finite partial sums. This gives attainment.

**Conversion to a common total-energy convention.** I use point ions of valence Z with the neutralizing-background Ewald convention and restore the regular part of the local pseudopotential after removing the bare Coulomb singularity. Put ξ > 0 in inverse bohr. With direct lattice vectors R and reciprocal vectors G the one-ion Ewald energy in Ry is

    C_ion = Z² [ Σ_(R≠0) erfc(ξ|R|)/|R|
                + (4π/Ω) Σ_(G≠0) exp(−|G|²/(4ξ²))/|G|²
                − 2ξ/√π − π/(Ωξ²) ].

Splitting 1/r into the complementary error function part and the smooth part gives the first sum and the Fourier Gaussian sum. Subtract the smooth self value 2ξ/√π and the mean of the short-range part π/(Ωξ²). The pair factor 1/2 cancels the Ha to Ry factor 2. The individual ionic Coulomb zero mode is divergent without the specified convention.

For the local finite part expand the exponential at zero after removing −4πZ/|G|² inside the Ha expression. The regular value is 2πZr²+(2π)^(3/2)r³C₁. Multiply by 2/Ω and by the number of electrons, eight. The resulting constants are as follows, rounded for display.

| Contribution | Ry per primitive cell |
|---|---:|
| Ewald including self and background | −29.226212424629811 |
| Local Coulomb regular part | +0.508591003405300 |
| Local Gaussian polynomial | −0.452571249222331 |
| Net local zero mode | +0.056019754182970 |
| Total to add, counting the local terms once | **−29.170192670446842** |

The constant local potential itself is about +0.00700246927287124 Ry per electron. With this convention there is no further independent constant. The self and background terms are already in the Ewald formula, the neutral Coulomb mean is removed, and the nonlocal term includes the G = 0 row. Neither ν nor the trial Hartree subtraction is an extra reference energy. An isolated-atom reference or an arbitrary pseudopotential core reference would require a separately specified convention.

**Numerical check of the constants.** I obtained the same Ewald value to about 13 decimal places in ordinary sums at ξ = 0.25, 0.35, 0.4 and 0.5. I also used outward integer intervals on a 10⁻¹⁵⁰ mesh at ξ = 7/20. For reproducibility, the direct triples in units a/2 have even sum and length through 6. The reciprocal triples in units 2π/a have equal parity and length through 12. Group by integer squared length. For the exponential use Σ (−x)^j/j! and for erfc(ξR)/R use

    1/R − (2ξ/√π) Σ (−ξ²R²)^j / [j!(2j+1)].

I used j = 0,…,599, with the next exponential term bounding either remainder before the prefactor since all arguments x are below 120 and the tails decrease. I used integer square roots with outward endpoints and π = 16 atan(1/5) − 4 atan(1/239) with 150 terms each and the next-term bound. For excluded triples of length in [j,j+1) the count is at most (2j+3)³. Using erfc(x) ≤ exp(−x²), both tails together in Ry are bounded by

    64 [ Σ_(j≥6) (2j+3)³ exp(−(ξa/2)² j²)
        + Σ_(j≥12) (2j+3)³ exp(−(π/(aξ))² j²) ] < 10⁻⁴⁰.

The remaining prefactors are below one there and successive ratios are below 1/2. Including this tail, the combined shift lies between −29.170192670446842 and −29.170192670446841 Ry. In this convention an outward total interval from the quoted decimals is [−35.31679914088140, −35.31679772812996] Ry. The original interval remains correct for the zero-mean electronic functional only.

**Suggested README sentence.** “E is the electronic energy per primitive cell in Ry with the Hartree and local ionic G = 0 coefficients set to zero, excluding both the ion–ion Ewald energy and the finite local pseudopotential zero-mode correction, which together add approximately −29.17019267045 Ry per cell for this argon lattice.”

## 8. Claims that need narrowing or correction

**WRONG as general assurances.** The following points separate documentation errors from conditions that could affect a computation.

1. **The model and the “one thing” assumed (opening and lines 115–125, 185–195) — GAP.** State the energy convention of §7 and identify H in the assumption as the exact-projector operator for the specified trial field or allowed family of fields. H in the polynomial calculations is A of §1. The printed density digest alone does not specify the rounding and exterior convention. The gap is the one external spectral hypothesis. There are also arithmetic and state assumptions. Theorem 1 of the projector note concerns curvature for a gap calculation. Lemma 4 excludes a small cutoff. Neither is needed for these ends. The scalar error rule is already in that note despite the table heading. The atom count also enters the local tail estimate and the symmetry check. It never supplies the electron count here.

2. **Rounding and floats (results, lines 131–144, 191–192) — GAP.** Treat the term table and equalities for e, η, δ_P, ε, μ and m̄ as rounded summaries. For example the η ball is centered at 2.4422·10⁻¹³, above 2.442·10⁻¹³ even after subtracting its printed radius. The latter is not a safe upper endpoint. The radius in the formatted B₀ ball includes decimal display rounding and does not give the entire arithmetic error of the final calculation. The coefficient rounding is of a computed approximation with a proved absolute allowance. The code does not test nearest rounding of the exact real coefficients. The FFT sentence is WRONG for this path. The convolutions are packed integer products. The exactness proof for the Gram products needs the ordinary-dot-product condition in §2, beyond a general assertion about IEEE arithmetic. The blanket relative sum claim and the signs needed for the local tail are addressed there too.

3. **“ν hardly matters” (line 127) — WRONG for arbitrary shifts or recomputed bounds.** For fixed U and A, define the optimal margin μ_opt = inf_k λ_min(−M). Since −M changes by tS, for t ≥ 0 its increase lies in [t(1−ε),t(1+ε)]. The corresponding δ_opt changes by between −2εt/(1+ε) and zero. A transported bound μ+t(1−ε) is also valid. The particular certified μ can change differently because the curvature allowance, slack and roundings are recomputed. For instance with S = I and constant M = −I of size two, a shift 1+2⁻⁵⁵ gives a new diagonal −2−2⁻⁵⁵. A binary64 diagonal eigensolver guess is −2. The same first slack passes both times, so the proposed bounds change by 1 despite ε = 0. This example concerns the eigenvalue routine. For the actual argon β, an upward shift of 0.07 Ry already makes β negative. Even within the gap, changes to m̄, B₀ and X need separate consideration. This does not affect the fixed ν = 0.576 proof.

4. **Degrees and symmetry (lines 148–169) — GAP.** Read degrees as upper bounds. A zero coefficient can lower a degree. Any X is allowed in the variational inequality, but the point counts rely on the degree cap and one X per wedge. The random Gauss test checks the first three returned scalars collectively, not the density matrix or disjointness of every output. The M test checks one entry at one interior point by a separate interpolant. The symmetry paragraph needs the construction of §5 and conjugation of matrices. It does not test covariance of a global rounded Taylor polynomial. No change to the fresh-run result is needed.

5. **Saved state and independence of slices (lines 93–95, 193–195, 240) — WRONG if program authorship of files alone suffices.** energy.py:551–553 uses the contiguous bytes of each field without its shape. For example frame arrays of shapes (9,7,5,4,80) and (9,5,7,4,80) can have the identical flattened coefficient list. A nonzero entry at flat tensor position 5 in the last two polynomial axes represents T₁(v)T₀(w) in the first and T₀(v)T₅(w) in the second. Both pass the shape check. The numbers of Chebyshev values per u slice agree since 31·27 = 27·31. Even the Gauss counts in the last two coordinates exchange here. The same stored numbers can therefore be interpreted as samples for a different polynomial. In this example v and w in the Chebyshev factors denote the corresponding [−1,1] coordinates. In particular a partial cache can splice two computations. This is a counterexample to identification of the data by the store, not evidence that the recorded run used such a splice. The missing gap value in the key is harmless because no stored integral or frame test depends on β′.

   There is another condition when resuming partway through Gauss integration. The guess for X comes from converting midpoints of transformed balls to floats again. Containment on reload alone does not imply bit-identical midpoints after subsequent calculations. The proof assumes the same X for all slices of that wedge. A completely fresh run has this property. Persist the exact float coefficients of X with the wedge or check their identity on restart, include array shapes and types in the state description, and use a fresh directory for unrelated data. The angle search, transforms and final density work can also be repeated after interruption, so the statement that at most one slice and the inner products are lost is too strong.

   For this record there is substantial tolerance to a tiny change in X alone. Suppose each slice used coefficients differing from one common X by at most 10⁻¹¹ per entry, with all other data correct. There are 19·15·11 retained indices, hence the pointwise Frobenius change of UX is at most √(1+ε)·4·19·15·11·10⁻¹¹ < 1.26·10⁻⁷. By positivity and normalization of the weights, the discrete residual norm for the common polynomial increases by at most that much. Its square integrates exactly. Write D_c for the code's denominator. The improved denominator of §6 exceeds D_c by more than 0.00022, with D_c < 0.131. For the reported residual upper bound R_u the available norm increment √R_u(√(1+0.00022/0.131)−1) exceeds 2.1·10⁻⁷. Thus even this variation would fit. The record cannot establish the assumed coefficient agreement. There is no such conclusion for mixing different frames.

6. **Older density guard (lines 219–221) — WRONG literally.** check.py:239–240 tests group order times the sum of rounded orbital norm bounds, not group order times n·2⁵⁶. Even before numerical factorization the approximate one-spin density has mean charge n−q. For example on four orthonormal fixed columns a constant frame scaled by 1/2 gives C = (7/16)I and total one-spin charge 7/4. The corresponding rounded large-scale sum is near (7/4)·2⁵⁶ and fits the old group test with order 48. This is an example for the guard, not a frame passing H2. The old reader itself has no argon system. For the near-orthonormal coarse case, a charge close to four does explain the failure of the old accumulation strategy. The new split is valid independently.

7. **Mesh comparison and tests (results and test descriptions) — GAP.** The 8³ float lies about 1.68·10⁻⁷ Ry above the upper end. This is a lower bound on its discrepancy from the target if the enclosure holds. The comparison alone cannot assign all of that discrepancy to the mesh. Finite basis, self-consistency and floating errors were not bounded in those runs. The small direct values are comparisons within tolerances. For example the printed direct B₀ differs from the checker midpoint by about 1.9·10⁻¹⁴, outside the displayed 5.7·10⁻¹⁵ radius, which is allowed for an unenclosed float. The small test supplies β′ = 63 Ry just to exercise the formulas. It proves no physical gap. test_the_records checks digests, order of ends and the assumption label for argon. It does not reproduce the run. The historical timings, trial provenance, mesh studies and assertions about changes of settings cannot be checked from these files.

The consequential open issue for auditing this particular record is consistency of the saved calculation. A clean run with the named trial, or evidence that all slices belong to it and use a consistent X, resolves that issue under the arithmetic assumptions. None of the documentation counterexamples demonstrates a false endpoint for that run.
