| Step | Verdict | Finding |
|---|---|---|
| Arbitrary hcp certificate, signed stars, (H4), θ, upper end | **WRONG** | Negating the smallest int64 leaves it unchanged. The symmetry test repeats the error. A specific edit loses about 0.231106 Ry per cell before allowances. |
| End-to-end attack | **GAP** | Independent calculations predict an accepted upper end near −2.991 Ry. I could not run the checker. This is a candidate false interval, not an observed acceptance. |
| README 9–16, 35–36, electronic records | **GAP** | The two source hashes match. The full certificates are absent. The small files are different inputs. The signed-star error is inconsistent with the recorded hcp distance if that field is genuine. |
| Claim that record checks bind the answers to the programs | **WRONG** | The reader trusts the ends and even lets the record choose the list of programs. Two disjoint answers can pass all the overlap comparisons. |
| Density rounding, check.py 205–240 | **GAP** | There is an additional trusted floating-point matrix product. Casting and two int64 accumulations need range proofs or checks. |
| Missing wedges, duplicated polynomials, weights, lattice, β, rank | **SOUND** | Geometry and weights are fixed. The file cannot skip a wedge or request a weakened gap check. Rank is needed only for the occupied frame. |
| File representation, shifts and malformed data | **GAP** | Some invalid encodings raise uncaught exceptions or silently decode to different integers. Use canonical arrays and check before shifting. |
| Paper hypotheses, gap-route.md 13–33 | **GAP** | Require conjugate symmetry of the Fourier data and set the omitted potential constants to zero. Real coefficients alone do not suffice. |
| Lemma 1 and infinite-dimensional traces with those conventions | **SOUND** | Completing the square works for mean charge only. No pointwise occupation constraint is smuggled in. |
| Lemma 2 and Theorems A, B | **SOUND** | Use quadratic forms for squared operators. The nonorthogonal-frame errors have the stated signs and factors. |
| Exactly n negative levels at every k | **SOUND** | (H1) and the negative Ritz space put the common separator at zero for the auxiliary H. |
| Lemmas 3–5, domains and measures | **SOUND** | The fixed wedges tile. The hcp character matters even at some extinctions. Volume alone would be insufficient. |
| Lemma 6, infinite complement and mesh | **SOUND** | The two eliminations give a lower bound, and the subtracted variance covers the whole cell. |
| (H2), (H3), cubature and residual | **SOUND** | The tensor degrees, interpolation loss, Jacobians and full-space square check out by derivation. |
| Potential, Hartree constants and Gaussian tail | **SOUND** | Correct for (C) with the signed-star defect fixed. The tail bound covers everything beyond the second sphere. |
| Packed products, signed rounding and Gram sums | **SOUND** | For the checked sizes and ordinary binary64 dot products the bounds suffice. The modular test alone would not suffice. |
| Arb comparisons, endpoints, midpoint proposals | **SOUND** | Under normal Arb semantics the guesses are checked or free choices, apart from the density multiplication discussed separately. |
| Density formula and zero mode | **SOUND** | With correct signed data and safe arithmetic the autocorrelation, extra rounding term, support and exclusion of zero are right. |
| Difference formula and final decimal rounding | **SOUND** | I independently enclosed the Ewald terms and combined them with the supplied electronic fractions. The advertised rounding follows conditionally. |
| Original ion implementation | **GAP** | The imported Ewald code is absent. The independent calculation below bypasses it. |
| README 56–80, scope of tests | **WRONG** | The two named program errors are far from exhaustive. Some test switches do less than the descriptions suggest. |

## A certificate can break the signed-star identity

**The integer test accepts a false symmetry assertion. I have no disproof of the actual two crystal energies.** The arithmetic counterexample below is exact. The prediction for the final interval comes from a numerical experiment with my own code. Neither NumPy nor python-flint is installed here.

### A reproducible edit

In a copy of the supplied hcp small certificate, keep all columns, frames and shifts. The following is the input recipe in the checker's own format, with zero-based indices. I decoded and modified the data independently in memory. I did not execute this NumPy snippet.

```python
import check
import numpy as np

d, _ = check.load("gaproute-hcp-small.xz")
s = check.unshuffle(d["s"], (-1,))
assert len(s) == 1063 and int(s[107]) == 5145427600578356
t = np.zeros(4492, dtype=np.int64)
t[:len(s)] = s
t[107] = -(1 << 63)
d["s"] = check.shuffle(t)
d["nq"] = np.array(15000, dtype=np.int64)
d["beta1024"] = np.array(1, dtype=np.int64)
check.save("signed-star.xz", d)
# Run the ordinary check.py signed-star.xz with no test switches.
```

Increasing `nq` merely appends stars in the lattice ordering. It reduces the large allowance for omitted V in the small test. The one bad value by itself already breaks the arithmetic at the original cutoff. The new β is positive. No malformed shapes, unusual floating-point values or changes to trusted code are needed.

* `check.py` 54–62, 399–416 decodes the zigzag word of all ones to −2⁶³. There is no exclusion. In `core.py` 262–274, conversion to a Python integer and multiplication by 2⁻⁵⁶ give exactly −128. Star 107 has representative (−4,0,−7), N = 953, and 12 members. Reflection of the third coordinate alone sends it to (−4,0,7) and changes the structure factor from √3 to −√3. Six signs are negative.
* `core.py` 275 multiplies signed int64 arrays. On those six members the required +2⁶³ wraps to −2⁶³. The stored s is −128 **everywhere** on the star. The corresponding representative v is about −0.28512479932 and its copies do flip. The test at 159–174 repeats the int64 negation in `sign * v` even when testing s. I reproduced the comparisons modulo 2⁶⁴. Other odd stars force the nontrivial character on 12 operations. Both tables return the same 12 trivial and 12 nontrivial choices. Lines 278–280 check the intended structure-factor signs, never the actual signed copies of s.
* There is no consistent interpretation that saves both calculations. Use the stored s and the star estimate for τ at 269–273 misses a discrepancy of essentially 6·256·h₉₅₃ = 3.3278056902 Ry in the coefficient sum, up to the tiny v rounding errors. Use the intended signed s instead and the linear part, ‖s‖² and τ are fine, but `check.py` 245–255 subtracts the **wrong** s from the density. Converting to Python objects at 246 is too late.

Write χ for the sign relative to the representative and x for the representative coefficient of the symmetrised σ. On the star the true coefficients are χx. The intended s is −128χ. The intended squared distance on that star is 12h(x+128)², while the calculation with wrapped s gives 12h(x²+128²), before density rounding. Thus **half** the squared distance loses 12·128·h·x. I obtained x ≈ 0.0694470179788783 by exact rational polynomial integration of the supplied small frame, with h ≈ 0.002166540162902634. The loss is about **0.2311061816 Ry**. It has the dangerous sign. This is not a harmless change to a trial function.

### How close this comes to a false acceptance

I evaluated the edited input independently. These are diagnostics, **not** an Arb run or rigorous eigenvalue enclosures.

| Quantity | My result |
|---|---:|
| Potential modes, stars, Σ abs(v), c_Q | 92,390, 4,492, 38.8307390, 25.15129 |
| P, J, I, mesh points | 1,997, 81, 1,916, 84 |
| Smallest squared Cholesky diagonal of A − 3.001 I | 3.28227 |
| Mesh loss, smallest eigenvalue estimate of W after loss | 0.01229929, 0.138664 at the origin |
| ε, m̄, maximum eigenvalue on the coarser Lobatto grid | 0.00845431, 0.588110, −0.135330 |
| Angular interpolation allowance at step π/40 | 0.00061555 |
| q, spin-doubled integrated linear term | 2.67219541309948·10⁻⁶, −0.78679009 Ry |
| B₀, erroneous squared distance before allowances | −215.97112548 Ry, 425.95957070 Ry |
| c_K, estimated omitted V sum | 4.957265, 1.30376·10⁻⁵ |
| Predicted high with η set to zero, then with η = 0.001 | −2.99074, −2.88841 Ry |

I used the kinetic and potential matrices in the frame and direct density shifts. I used floating V+h·s in place of rounding v to the 2⁻⁵⁶ grid, with the intended signs for v and the wrapped signs for the final subtraction. For the gap I formed v² by summing over shifts at 854 representatives, formed the dense finite product separately, and used Cholesky elimination of A and bisection on the resulting 81-dimensional forms at all 84 points. I used the exact-solve Schur formula in floating point. I separately factored A − 3.001 I. The mesh diagnostics do not include the checker's ball radii or solve residual. The coarse angular grid has 10, 8, 8 subintervals. Even multiplying the π/40 loss by 25 suffices for its largest spacing. I used tensor Gauss orders 11, 9, 9 for the linear term, q and C, enough for these three quantities. I did not need R for this upper-end experiment.

The huge terms in B₀ and the squared distance cancel. I included the frame, 2c_K q and 4τ allowances in the predictions. The second η is a sensitivity test, not a measured bound on the checker's η. Both predicted highs are **below the README lower end −2.81185848654409**. As a further scale check, in physical units the v∗𝒰 slot condition is ‖v‖₂‖𝒰ⱼ‖₂ < 16. Here ‖v‖₂² ≈ 1.4671 and even the sum of the 16 squared column norms is only 16.00000028. The exact sign error and the large numerical margins make this a serious candidate for two mutually contradictory certificates. I have not demonstrated an exit code of zero, nor used an older theorem as an axiom to declare the true energy known.

**Repair** by rejecting `si == -(1 << 63)` before copying a star, or use Python integers for sign changes and check both endpoints before narrowing. Test the actual s and v entries against the representative with Python integers, including forced zeros. Add this input as a regression case. A stronger independent check sums enclosures of |V_G + h_G s_G − v_G| using the *stored* entries for every G.

**Why this does not indict the reported hcp run by itself.** For hcp, the signed int64 `mean` at `check.py` 238–246 can represent a spin-doubled density coefficient of magnitude at most 256/24. A stored −128 anywhere in the density sphere would therefore contribute at least (128 − 256/24)√[8π/(202.612·6008)] > 0.533 to a, since N < 100000 implies |G|² < 6008. Outside that sphere the bound is stronger. Compare `hcp.json` 20, a ≈ 3.09·10⁻⁷. If genuine, that field rules out this input pathology. Both original small files also lack the offending value. No such sign flip is needed in fcc.

## What the records establish

`check.py` 42–45, 470–487 hashes input bytes, records exact endpoint fractions, and hashes two source files. I obtained the two recorded source digests in both cases. The small-file SHA-256 digests start with `bad3976f4a87` and `b7358c49992d`, compared with `24ffa56a9cd3` and `fa7a7f9075f1` in the records. Neither small-file digest matches the corresponding line 24. The full inputs for README 40–41 are absent. A small-certificate check would not re-establish the stated decimals.

`difference.py` 34–43 reads the answers on trust, as its header partly acknowledges. The assertion in README 35–36 is too strong. Supply `"program_sha256": {}` and the entire source check disappears. Even with correct hashes left untouched, change just the ends. For example, keep the genuine certificate references and take hcp centered at −2.811858438 and fcc centered at either −1.4058217872 or −1.4058217870, all with radius 10⁻¹² Ry. Both choices pass the numerical overlap conditions at 56–73, including the blind difference, centered respectively near 9.24078506 and 9.24098506 µRy. Their fcc intervals are disjoint. At least one is false. This is a counterexample to record authentication, not a certificate accepted by `check.py`. The hashes do not cover the ion code either.

Require the exact expected source-key set, the expected crystal for each input, ordered ends and the correct certificate digest. To establish the numbers, rerun the checker and compare exact fractions, or use independently authenticated outputs from such runs. Overlap is only a consistency test. `test_gaproute.py` 186–197 does not repeat either full proof.

## Other arithmetic and input risks

### Density multiplication and accumulation

README 73–76 omits a trusted use of floating point. At `check.py` 205–209 the eigensystem of the midpoint of C is only a proposal. Discarding eigenvalues ≤10⁻²² and rounding Z to dyadics is safe because the **full ball** C − ZZ⁎ is measured. At 211–214, however, `uf @ z` is used to form b and its rounding is **not** measured that way.

For ordinary binary64 dot products without overflow, the derivation works. The integer columns scale exactly to doubles. Products of nonzero entries with the 2⁻⁶² grid cannot underflow. With r < 1000 the standard absolute dot error is bounded by 2r·2⁻⁵³ times the entrywise absolute product. Its Frobenius norm is bounded using ‖𝒰‖_F ≤ √r‖𝒰‖ ≤ r‖𝒰‖. Line 214 has slack for this and adds slightly over half a 2⁻⁴⁴ unit per entry in quadrature. The 1.001 is not a license for an invalid float-to-int cast. There is no explicit finite and representable-range check before 212. A saturated minimum integer would fail the subsequent convolution norm test, but relying on a particular result of an invalid cast is unnecessary.

Also, 229 and 240 sum in int64. A single convolution fitting its slot does not by itself bound either sum. There is a useful repair by proof for small η. Before rounding, tr(𝒰C𝒰⁎) = n − q. The same trace-norm estimate used for η bounds ‖b‖²_F by n − q plus half the pre-convolution η, in physical units. Every partial sum of column autocorrelations is bounded in magnitude by ‖b‖²_F by Cauchy–Schwarz. Including per-column rounding gives n + η/2. Even after the group sum, η < 3 suffices since 48·(1+1.5) and 24·(2+1.5) are below 128, the signed limit at scale 2⁻⁵⁶. The records' tiny a and positive c_K are consistent with ample room. The program imposes no such smallness requirement on arbitrary inputs.

**Repair** by checking finiteness and range before casting, checking the exact residual b − 𝒰Z with integer products on dyadic grids, and either using wide accumulators or testing the group order times the sum of the rounded column norm bounds before adding. A direct sufficient integer test is order · Σⱼ floor((Σᵢ bᵢⱼ² + 2³¹)/2³²) < 2⁶³ for the integer b at line 212. I found no separate accepted false result from these two accumulations.

### Certificate fields and failure modes

* `check.py` 42–45 disables pickle. Lines 399–416 select only a built-in lattice and its atom count, enforce positive bounded N cutoffs and 1 ≤ r ≤ 999, one shift in [0,34] per column, positive β in units 1/1024, and finite float64 five-dimensional frames with final dimensions (n,r). The first three dimensions should explicitly be positive and resource-bounded. For example, an empty first coefficient axis gives no meaningful degree or transform, and very large degree arrays need checks before fixed-width index products and frequency squares. The byte-plane shapes and scalar dtypes are not canonicalised. Wrong element counts generally raise, some malformed representations simply decode to other data. Exceptions other than Bad may escape at 475–480. A crash is no proof.
* A missing frame key fails. Duplicating a frame changes the polynomial on a fixed wedge. It cannot replace the geometric domain. Extra keys including weights, cutoffs for the mesh, test options or extra frames do nothing. A lattice name swap changes the claimed crystal and normally fails the band/star/size checks. There is no certificate route to negative weights. The constant wedges and positive shares are rebuilt at 425, 436–443. The optional `wedges` check at 423–424 is immediately overwritten. In `core.py` 111 an empty list even defaults to all wedges. Replacing one 3/8 tetrahedron by the other passes the volume test. These are limitations of that test, not a way for a file to omit a region.
* Repeated basis columns are allowed. Only the n evaluated columns need full rank. Zero or repeated occupied vectors force ‖S−I‖ ≥ 1. Very large finite coefficients can lead to rejection, enormous bounds or failure. Large β must still pass both eliminations. A poor ordinary s changes the gap or enlarges the distance. No charge test on s is required.
* `check.py` 408–410 shifts int64 before checking size. A raw 2⁶² shifted by 2 becomes zero. This can change what was encoded, though the resulting column is used consistently. `abs(INT64_MIN)` is still negative in int64, so `core.py` 405 and 360 are not valid standalone bounds. For u this particular value would also have to survive the slot test and the unscaled u family in 431–432. Its third limb is −2²¹ and fails 347. I found no corresponding bypass there. Check both signed endpoints before shifting and multiplying. With the intended |u| ≤ 2³⁵, N < 100000 gives |Nu| < 2⁵².
* The command line calls the default checker. The public Python test hooks at 419–430 are not safe proof APIs. For example `skip_gap=True` still generates a lower decimal at 456–457 despite suppressing the exact lower field. Keep test results clearly separate from proof records.

## The proof against the implementation

Here P refers to `gap-route.md`, C to `core.py` and K to `check.py`. These are line references and analytic judgments from reading except where a calculation is identified.

### Functional and operator domains

**GAP in the wording, P 11–33.** Explicitly put v₀ = θ₀ = 0 and require s₋G = conjugate(s_G), v₋G = conjugate(v_G). For example, real s_G = 1, s₋G = 0 at a single pair gives a complex W and the asserted real square-completion argument with ∫Wρ fails in general. Likewise one-sided v need not give a self-adjoint operator. The intended stars use inversion with trivial character, so these are natural hypotheses. C 241–245 omits the origin and C 153–156 zero-fills the convolution table. Include inversion explicitly in the exact signed checks.

**SOUND with those hypotheses, P 25–33, 37–49, 70–82.** On ℓ² the kinetic diagonal tends to infinity. Its resolvent is compact and convolution by finite Hermitian v is bounded self-adjoint with norm ≤ Σ|v_G|. Bounded perturbation preserves self-adjointness on the diagonal domain, a lower bound and compact resolvent. Finite-support trials are in the required domains. Interpret Y⁎ A²Y as (AY)⁎AY for Y in Dom A. Dom A² is unnecessary. Likewise the trace against a general positive γ is a form trace, evaluated a.e. in k. Tr γ_k is finite a.e. by its mean. The bounded potential term is integrable. One can discard infinite-energy competitors. For finite kinetic energy, bounded k controls the mean ordinary H¹ cost of the occupied orbitals, and Sobolev on the cell gives an L³ density by summing the weighted squared norms. L² suffices for D here. Alternatively the square completion changes only finitely many modes and also holds with infinite positive tail.

`theorems.md` 224–244 uses densities integrated over the cell, potentials as Fourier series, and two spins. Thus ∫Wρ = Σ h_G s_G ρ₋G with no additional volume. Expanding ½D(ρ−s) gives exactly the minus ½D(s) in B₀. The last integral has either sign and costs 2nτ from positivity and total charge, not nτ. There is no Coulomb zero mode, no s₀ constraint and no G→0 constant in E. C 19, 65–84, 179–201, 268–282 implement r = 1/5, Z = 2, both signed decimal constants as fractions, the factor 2/Ω converting Ha to Ry, q² = |G|²/25, the decaying exponential, and 8π/(Ω|G|²). The two opposite hcp sites give 2 cos(2π(4g₁+8g₂+3g₃)/12). K 447–454 doubles the band trace, subtracts half the s norm, and applies ±2nτ. The kinetic coefficient in Ry is one.

### Block estimate, occupations and upper trial

**SOUND, P 37–51.** The spectral projection onto the positive spectrum of A = β−H has rank exactly n by min-max. Its component X of Y is invertible since X⁎ΛX ≥ D > 0. The complement contributes nonpositively to D and nonnegatively to (AY)⁎AY. Inversion reverses order. The two trace inequalities follow from positivity of tr(PQ) for positive P,Q, without commutation. Cycling the inverse factors leaves tr Λ. Splitting AY along Y and its complement gives D² and the squared projected residual. Eigenvalues exactly at β cause no problem.

**SOUND, P 57–84.** (H2) implies S ≥ (1−ε)I. Congruence of (H3) gives Y⁎HY ≤ −μ/(1+ε), so at least n levels are negative. (H1) with β > 0 excludes all others, uniformly. In an eigenbasis, each diagonal occupation is in [0,1]. Filling every negative level lowers the trace regardless of the local trace. This uses the same separator 0 everywhere, and says nothing about a self-consistent Hamiltonian for the exact minimiser. The sufficient strict separation here avoids any need for the general necessity claim about degeneracies in `theorems.md` 260.

The residual projection kills UM. The squared right-normalisation costs 1/(1−ε). The inverse expansion has remainder F S⁻¹ F ≥ 0 and trace ≤ ‖F‖²_F/(1−ε). These give exactly δ and the two losses at K 448–453. Expanding ‖HU−UM‖² gives tr[(HU)⁎HU] − tr[(2I−S)M²], also when S and M do not commute. K 163–169 forms these full traces.

For the upper bound, choose the orthogonal rank-n projector on each interior and transport it. A fixed tie rule on shared faces and at singular cube coordinates gives a measurable state. The frame has finite support and finite mean kinetic energy. Its positive difference from U(2I−S)U* has trace tr F², by cyclicity. Every shift has norm one, so after spin and averaging the coefficient error is ≤ 2q. Both densities vanish beyond 2K, even after rotations. This yields ½(a+2c_K q)². It is unnecessary to prove that the polynomial surrogate itself is an admissible projector.

### Geometry, symmetry and (H4)

**SOUND for the fixed geometry, P 88–108, C 73–134, 159–188, 238–282, 469–486.** The fcc reciprocal basis has Gram matrix 4I−11ᵀ in units (2π/7.4)². Solving for the reduced coordinates in that basis gives C 76. The cubic description is the same-parity lattice, of covolume 4 in those units. The body cut by the stated bisectors has that volume, since each octant has volume [(3/2)³−3(1/2)³]/6 = 1/2 by subtracting three disjoint caps. The two separating forms at P 100 have the stated signs. Volumes 1/32,1/32,1/48 give weights 3/8,3/8,1/4. For hcp, in units 2π/a take planar reciprocal rows (1,1/√3) and (0,2/√3). The reduced vertices in C 84 map to the stated edge midpoint and corner. The vertical reduced endpoint 1/2 gives π/c. The metric is π²/(6a²) times the integer matrix with diagonal 32,32,9 and planar off-diagonal 16.

The group search checks TMTᵀ = M, so |det T| = 1. The 48 signed Cartesian permutations in fcc reduce to entries in {−1,0,1}. In hcp the 24 operations permute (g₁,g₂,−g₁−g₂), allow a common planar sign, and independently flip g₃. These already exhaust the respective point groups by the cube and hexagonal prism. C 108–115 confirms the count indirectly by exact volume. A half-height translation character is unchanged under inversion of a given hcp operation because vertical parity is preserved. The density at fixed G is obtained by inverse transport. Reindexing the full group gives the lookup at GT in K 239–240. Inversion of k by itself does not justify omitting the character. A star with vanishing site sum need not have zero s. The code distinguishes a sign conflict in the stabiliser from an accidental zero of V.

The unitary transformation in P 90 applies to the full operator. It carries the plane-wave shifts and preserves the sphere. Outside the checked potential list both v and s vanish. Thus all closed wedges cover all k, including their faces, even though the trial may jump. The sign implementation has the defect above. There is also a small unstated exactness argument at C 279–280. An enclosure smaller than 2⁻¹⁰⁰ does not generally prove equality. Here the only possible values are 1 for fcc and 0, ±1, ±√3, ±2 for hcp, with separation at least 2−√3. Hence the test suffices. An integer phase lookup would make this explicit.

### The infinite complement and the finite mesh

**SOUND, P 112–130, K 283–387.** The corners include both heights. The minimum of the linear term over their hull is a vertex minimum. C 118–134 uses |gᵢ|² ≤ (M⁻¹)ᵢᵢ N with rational diagonal bounds, then the full integer form. K 306–321 uses floats to choose integer thresholds and propose a search radius. Writing L² = max ξMξᵀ over the corners, N + 2gMξᵀ ≥ N−2√N L. It suffices to search through (L + √(far+L²))². The two rational square comparisons at 313–314 work here since the proposed radius exceeds the upper estimate of L. Add that sign check explicitly if generalising. My (far, near, L², radius) were (88,8,5/4,10.567) and (1065,104,155/12,36.427). Rational corner denominators and the bounded integer metrics make the dot products small. Classifying by strict inequality sends equality to the safe side.

K 324–325 checks c_Q > 0. Minimisation in the infinite block is justified already by completing a square with c_Q‖f_Q‖² on the form domain. The coupling is bounded. The cross product is exactly (v∗v)_PP − v_PP², **not** the finite matrix square alone. K 327–345 implements the two terms at scale 2⁻¹¹². If a difference is outside the chosen lookup box the box guard can reject, never silently index a periodic image. K 351–357 checks A ≥ 3I, and 360–377 uses any proposed X with its full ball residual. The lost term is at most ‖B−AX‖²_F/3 times the identity. The sign of both cross terms and of X⁎AX is correct. The sine/cosine matrix T has n columns, rank at most n. Adding TT⁎/2 vanishes on a subspace of codimension at most n, sufficient for min-max. T need not be an eigenvector approximation.

K 283–299 uses all nonempty subset sums of the successive edge increments. Within each ordered grid simplex, ordering fractional parts yields a chain of vertices differing by such sums divided by m. For a convex combination the loss from |k|² is half the pairwise weighted squared distance, bounded by (1−1/p)ℓ²/2. This gives 3/8 for four vertices and 1/3 for three. The perpendicular height interval adds its squared length divided by four. K 374–384 subtracts the upper loss at every point before testing positivity. I got 3·56 = 168 fcc tests and 21·4 = 84 hcp tests. The same X, T and block bounds apply throughout. Sampling without the loss would prove no such statement.

### (H2), (H3), and polynomial integration

**SOUND, P 134–138, C 461–538, K 67–141, 146–197, 433–445.** The coefficient axes are (i,j,l,band,column). C 500–510 orders the last two point axes as in K 91 and 155. With t = 2u−1 in each direction, k is multiaffine. For one component degree m of c, S has degree ≤ 2m and M ≤ 2m+2. The DCT-I at 2m+3 extrema includes the half weights at both the input and output endpoints. K 106–116 subtracts the identity only at the constant coefficient, counts off-diagonals twice and sums Frobenius norms. These dominate operator norms uniformly. In angle coordinates the bound on the pure second derivatives uses jᵢ². Successive linear interpolation operators are contractions in sup norm, so their individual h²/8 errors add with no missing mixed term. The 2×2 largest eigenvalue expression is correct. K 439–445 insists on ε < 1 on every wedge and a positive worst μ. The sign check uses a maximum of upper endpoints.

| Integrand before Jacobian | Degree bound per coordinate |
|---|---:|
| tr[(2I−S)M] | 4m+2 |
| q integrand and entries of c(2I−S)c⁎ | 4m |
| tr[(HU)⁎HU] | 2m+4 |
| tr[(2I−S)M²] | 6m+4 |

The normalised Jacobians 6u²v and 2u integrate to one. K 156 divides by 8 for the three changes from [−1,1]. The maximum degree including Jacobian is 6m+6. An order 3m+4 rule is exact through 6m+7. K 148–177 therefore integrates the polynomial quantities exactly up to ball arithmetic. The mass tolerance alone proves no degree of exactness. Neither the inverse square root of S nor a true eigenvalue is integrated by this argument. P 134's “all functions” should be limited to the polynomial quantities being integrated or transformed.

## Rounding audit

### Packed convolutions, Gram matrices and the missing-sphere test

**SOUND under the stated arithmetic model, C 287–375, 402–456.** The slot width is 32 times the actual word count. Padding each axis to length aᵢ+bᵢ−1 ensures that index addition never carries between coordinates. Centering the output at the sum of the input reaches turns index sums into physical vector sums. Positive and negative parts are packed separately using little-endian 32-bit words and subtracted as unbounded integers. The squared norms use Python integers via `.tolist()`. The test at 318 implies that each true coefficient has magnitude strictly below 2^(bits−2), by Cauchy–Schwarz. Adding half a slot's range to every coefficient therefore removes all borrows, including at the ends. The extra 2³¹ at 328 fits too. The whole-integer check at 322 would be insufficient without the per-slot check.

Four words for v∗v give 128 bits and no rounding. Three for v∗𝒰 or b correlated with itself give 96. Taking the upper two words and toggling the sign bit computes floor((c+2³¹)/2³²), even for negative c, with ties toward positive infinity. The error is at most ½. Hence 56+34−32 = 58 bits for the Hamiltonian product, and 44+44−32 = 56 for each density product. P 144,155 should distinguish exact packed integers from the rounded values actually retained.

For the Gram matrices, C 340–348 extracts three signed base-2²¹ digits of magnitude ≤ 2²⁰. The final digit check matters. A product has magnitude ≤ 2⁴⁰. Any ordinary sum over any subset of up to 8192 terms has magnitude ≤ 2⁵³, inclusive. Thus standard binary64 multiply and add, including FMA and reassociation of these terms, are exact. Up to 256 chunks accumulate to ≤ 2⁶¹ in signed int64. Object conversion precedes large reconstruction shifts. This argument assumes ordinary double dot products, no reduced precision or algorithm taking larger intermediate linear combinations. A test of the BLAS backend or an integer implementation would narrow that trust assumption.

C 365–368 checks a single random vector equality in the ring modulo 2⁶⁴. It is a diagnostic, not deterministic validation, nor a general 2⁻⁶⁴ error probability. An error of 2⁶³ in one entry disappears whenever its vector component is even. An error in splitting the original columns can affect both sides equally. The magnitude bounds supply the exactness proof.

C 409–422 uses a float square root for the expanded sphere. Here n₁n₂ < 10¹⁰ is exactly representable and the extra unit covers ordinary binary64 square-root error easily. Replace it by `isqrt(n1*n2)+1` for a simpler proof. Equality of nonzero counts **after rounding** would not rule out omitted tiny exact entries. The triangle inequality for √N, the safe reach and the sum box are the real proof. C 432–435 adds the entire outside w⁎w block. All other families vanish there. C 426, 442–454 widen each column by ω = 2⁻⁵⁹√length, each mixed product by ω times the other norm, and the square products by ω times the sum of both norms plus ω². C 534–538 supplies 2κξM and t = |k|². K 181–197 doubles the unequal cross terms, using 2tM−t²S since M already contains tS. I found no lost exterior term in the default branch.

### Balls, guesses, comparisons and nonfinite values

* C 18–46, 65–66, 191–201 use exact fractions, dyadic powers and Arb operations. The 1.5 and 0.5 constants are exact. C 187–188 is a floating glide guess checked by the phase test and the intended integer tests. C 270 rounds a midpoint to choose v. Line 272 charges the **entire** difference ball, so it need not trust the nearest-integer decision. The table at P 142 gives a nominal half-unit estimate. For valid signed copies the actual computation accounts for the rounding error even at a near tie.
* C 204–223 groups the exact finite tail by N and phase, using upper absolute values. For N beyond the second cutoff, cells anchored at the lattice points lie inside a ball enlarged by at most the sum of reciprocal basis lengths. The density of points is Ω/(2π)³. The envelope takes the decreasing exponential and Coulomb part at the inner radius and the absolute polynomial at the outer. For r > 45 the ratio is at most exp(−1.82)(47/46)⁵ < 1/2, so twice the first bound suffices. If the input cutoff exceeds the second one, the overlapping bound merely overcounts. This is a different tail from the residual outside K.
* C 495 treats finite binary64 coefficients as the exact definition of c. K 268–280 converts a midpoint to a proposed Cholesky factor only. If ‖m−LL⁎−slack I‖_F ≤ slack then m ≥ 0. K 360–372 uses arbitrary exact dyadics for X and T. The approximate eigenvalue at 381 may veto a proof or determine slack, but 383 still demands the full ball test. No outward rounding of those guesses is required. The default floor 3 is positive and passed consistently. The “free choices” comment at K 304 should require positive floor and positive mesh counts if exposed. For instance, a negative m for fcc could empty the loop. These options are not certificate data.
* C 43–46 and K 134–141 reject nonfinite inputs before maxima and roots. Taking the absolute upper endpoint before a square root on a known nonnegative target is conservative even if the ball straddles zero. Squaring uncertain signed data by multiplication may give a loose interval. It does not discard negative uncertainty. The required comparisons at C 215,280 and K 177,280,325,439,445 use Arb's definite order, not a negated failure test. Overlap alone does not prove an order. This assessment relies on the documented mathematical semantics of balls, not a local FLINT experiment. K 415 rejects nonfinite frame floats. A NaN `low` fails `low > 0`. Add explicit finite checks for density proposals and final balls, particularly before casting or extracting exponents.
* C 440–455 raises precision to 192 for assembling Gram balls. Reducing working precision later does not make a midpoint an enclosure. Subsequent operations must propagate the full balls, as the code does. K 32–39, 454–467 use lower and upper endpoints, binary mantissa and exponent, then rational floor for the lower decimal and ceiling for the upper, including negative values. K 428, 456–458, 481–485 and `difference.py` 61–72 use floats or shortened strings for diagnostics. The exact endpoint strings drive the subtraction. The small printed radii in the JSON are inadequate to reconstruct the proof independently.

### Density and its zero mode

**SOUND subject to the signed-data and range issues above, P 155–159, K 170–176, 202–263, 433, 443–453.** The orientation of the integrated r×r C is correct for the stored band rows. The factor √r converts Frobenius defect to trace norm, with ‖𝒰‖² bounded by 1+‖𝒰⁎𝒰−I‖_F. The remaining estimate comes from expanding the difference of two column products around rounded b. Spin doubles both terms. One must also charge rounding after every column autocorrelation. K 232 does so, adding 2 times the column count times 2⁻⁵⁷.

Reversing all three axes gives a correlation at G, not a convolution at a sum of occupied momenta. K 219–229 uses N ≤ 4 max N and the doubled box, so no support beyond that is lost. The group sum is divided by the order through the squared denominator at 252, after subtracting order times s and doubling only the density. The lattice is sorted. The prefix includes the origin in gd but not in pot.g. Thus `m-1` is correct for their common nonzero part. Keys are created even for zero differences, so c_K² counts **all** nonzero modes through 2K. K 253–255 adds s beyond that radius, where the trial density is zero. The printed charge at 257 is diagnostic. The exact surrogate charge is 2(n−q), not necessarily 2n. The true projector has charge 2n. No h₀ is evaluated.

## The difference and an independent ion calculation

**SOUND conditional on the electronic fractions.** `theorems.md` 266,296,322–331 gives Ω_f = 7.4³/4 = 101.306 and Ω_h = (√3/2)a²c = 202.612 because a² = 7.4²/2 and c²/a² = 8/3. There is one atom versus two. The per-atom volumes agree exactly, so c₀ cancels. With I in Ha per cell, the two Ry per atom ion terms are 2I_f and I_h. `ion_balls.py` 17–19, 47–55, 86–107 uses 2I/n, checks squared volumes and compares three split parameters, another fcc cell and a layer difference. Its internal difference at 102 is hcp **minus** fcc. `difference.py` 46–49 uses the individual ion ends, so it does not import that opposite sign. It divides only the electronic hcp cell energy by two, then uses f_low − h_high and f_high − h_low. The factor 10⁶ at 67 is correct. The layer formula at 63–71 has the expected selection rule and sign. Relative to ABC, AB has more equal-registry layers by the series q²/(1−q²)−q³/(1−q³). The nontrivial phase difference is 1−cos(2π/3) = 3/2. I did not certify the layer tail or the absent `chemcert.ewald` functions.

I recomputed the Ewald formula at `theorems.md` 324–325 with η = 2/5, from the primitive cells, using Python integers and fractions. My outward enclosures in Ry per atom are

| Ion term | Lower | Upper |
|---|---:|---:|
| 2I_f | −2.47830382384529819855 | −2.47830382384529819853 |
| I_h | −2.47820563283035701222 | −2.47820563283035701220 |

Details for reproducing this calculation follow.

1. Sum integer triples in [−12,12]³, retaining direct squared distances in (0,400] and reciprocal squared lengths in (0,40.96]. The smallest eigenvalues of the direct metrics are at least 13.69 and of the reciprocal metrics exceed 0.54. Even allowing a reduced site difference of 4/3 per component, the box suffices. For fcc use 13.69 times the sum of squared pair sums. For hcp use 27.38 times u²+v²−uv+8w²/3, with shifts 0 twice and ±(2/3,4/3,1/2) once each. The hcp reciprocal structure-factor square is (4,3,1,0,1,3) indexed by (4i+8j+3l) mod 6. I counted 320 and 620 direct terms and reciprocal multiplicity sums 458 and 1826, respectively.
2. I used interval endpoints in units 10⁻¹⁰⁰ with integer floor and ceiling, integer square roots, and π from 16 atan(1/5)−4 atan(1/239), 81 terms each with the next alternating term below a unit. For t ≤ 64 use terms j = 0…300 of (−t)ʲ/j! for exp(−t). For erfc(ηr)/r use 1/r minus 2η/√π times the series with the extra divisor 2j+1 at t = η²r². Both remainders are bounded by 64³⁰¹/301! < 5·10⁻⁷⁴. Subtract the self and background terms in Ha before multiplying by 2/n.
3. For each omitted unit shell starting at R use at most (4π/3)(R+1+D)³ times lattice density. Direct D ≤ 20, density ≤ 1/100, reciprocal D ≤ 5, density ≤ 1. Use erfc(x) ≤ exp(−x²), and |structure factor|² ≤ n². The two first shells start at 20 and 6.4, both with exponential exp(−64). Including conversion to Ry per atom the direct prefactor before the count is at most 8/20, the reciprocal one at most (16π/100)/6.4². Successive bounds decline by a ratio below 0.01 in both cases. I added 10⁻²⁰ Ry to the upper end for the two positive tails combined, well above the resulting bound.

From the JSON fractions alone the electronic difference in µRy is approximately [107.41807783712029, 107.45670502416607]. Adding my ions gives endpoints near **9.227062895934 and 9.265690082980**. Even using the wider printed T9a,b ends only as input numbers gives [9.227062895545…, 9.265690083482…]. Both round outward to **[9.22706, 9.26570]**. I also compared all four exact electronic fractions at JSON lines 11–12 with the README decimals directly. The rounding directions are correct. None of this proves that those four fractions enclose the electronic infima.

## What else the checker can miss

The checker tests inequalities for the quantities it constructs. It cannot establish by internal consistency that every constructed quantity implements (C). README 58–69 is especially misleading in light of the signed-star input.

| Error that may escape | Independent computation that would expose it |
|---|---|
| Hartree factor, cell volume, Ha/Ry, spin, atomic phases, kinetic metric or a zero-mode constant | Evaluate (C) for explicit normalised states from a Cartesian direct basis. Compare kinetic, external and Hartree terms separately, including individual modes and a uniform density. |
| Wrong v or s copies on a whole star, sign overflow, wrong tail count | Expand the two atomic phases and signed s with arbitrary-precision integers for every G. Sum the actual θ defects. Enumerate a larger independent lattice box and bound the rest. |
| Missing outside v∗𝒰, wrong sign of 2G·k, bad Gram rescaling or a shifted convolution | Apply H by direct sparse shifts on the full sum box at several generic k. Compare every component and the interior and exterior norms separately. Use exact schoolbook integer products for small data. |
| Bad wedge with the right volume, axis swap, incorrect Gauss weights or DCT endpoints | Clip against the Voronoi inequalities, check interior disjointness and moments on the full zone. Integrate Chebyshev products by rational moments and compare B₀, q, C and R. Test unequal degrees and high modes. |
| Omitted shell of P, wrong Schur sign, wrong mesh loss or wrong global μ | Rebuild the split with a larger search region. Compare with direct interval inertia or a separate Schur elimination and explicit cell diameters. Interior eigenvalue samples can refute a gap but cannot certify the continuum. |
| Wrong density rotation, missing 2K modes, loss of sign in an autocorrelation or int64 sums | Compute shift traces directly from C in rational arithmetic, then transform each star explicitly. Compare each coefficient before the scalar norm. Include odd hcp stars with zero V and a nonzero s tail beyond 2K. |
| Underestimated ball allowance, inward endpoint or edited record | Repeat with independent interval arithmetic and exact fractions, stress near-zero and halfway cases, and replay actual certificates. Check both directions without comparing only midpoints. |
| Common error in the old and new ion energy | Recompute direct and reciprocal Ewald sums with separate truncation bounds, or derive a separate layer sum. The older electronic overlap shares the ion dependency. |

`test_gaproute.py` 31–33, 58–73 uses `skip_gap=True`. Its Hartree switch changes only the h·s contribution to v at C 269. It does **not** consistently halve the h used for s² and the final distance. Thus this injection breaks the identity for the original functional. It does not by itself demonstrate a proof for a consistently rescaled functional. H3 failing on one doubled example would not imply that no band is negative. The comparison on five Gauss points per axis with tolerance 2·10⁻⁵ Ry is much coarser than either advertised width. It does not certify either end.

The direct-product test at 76–109 uses one point of the first wedge, some shared frame and potential data, and checks the square discrepancy. It does not run a complete checker with the exterior removed. Lines 129–136 try β = 1. The relevant excluded level for hcp is the **third**, not the second. Lines 139–161 detect a lost volume or a broken ordinary star, not the overflow shown above. Lines 164–183 are useful ordinary-size product and rounding tests. The arbitrary-column and s changes at 112–126 need not invalidate a proof. The independent evaluator itself was not supplied.

## Recomputed / only read

**Recomputed here with Python 3.12 standard library, single-core calculations.** I decoded the XZ, ZIP and NPY headers and byte planes using integer zigzag decoding. I independently enumerated the lattices, permuted Cartesian coordinates for fcc and used permutations of (i,j,−i−j) with planar and vertical signs for hcp. On odd vertical indices the character in this parametrisation is the product of the permutation sign and the two signs. The following are results for the **unedited small files**. The potential and Hartree entries are floating diagnostics from the formula, with unrounded V+h·s. The inner products are exact fractions.

| Quantity | fcc small | hcp small |
|---|---:|---:|
| nk, nq, r, β | 167, 554, 16, 51/1024 | 1664, 5392, 16, 51/1024 |
| Plane waves, nonzero-index potential modes, stars | 2229, 13634, 399 | 3417, 19866, 1063 |
| max abs(s_G) | 1.12061275 | 2.24114874 |
| ½ Σ h_G s_G² in Ry | 1.102382536938 | 2.204837505167 |
| Σ abs(V_G+h_G s_G) inside Q | 28.4257576616 | 35.1395084330 |
| Σ abs(V_G) from Q to radius 45 | 0.0810796518 | 0.3615814690 |
| First basis column norm squared | 36028796947437163/36028797018963968 | 36028797154633659/36028797018963968 |
| First two basis columns' inner product | −139003921/36028797018963968 | −30391411/36028797018963968 |

**Exact check of the crucial hcp cross term.** I converted every small hcp frame coefficient to an integer times 2⁻⁴⁶, checking exact representability. With the decoded 2⁻³⁴ basis I formed S₀ = 𝒰⁎𝒰 and the signed average L of the 12 matrices 𝒰⁎ shift(G) 𝒰 by direct overlaps, outside entries zero. For the single hcp wedge put F = c⁎ S₀ c − I, D = c⁎ L c. Then q = ⟨tr F²⟩ and x = 2⟨tr D(I−F)⟩. I formed these small matrix polynomials using TᵢTⱼ = (Tᵢ₊ⱼ+T_|ᵢ₋ⱼ|)/2 in each variable. For uniform t on [−1,1] the moments are zero for odd j and 1/(1−j²) for even j. In the first variable add half the two neighbouring moments to incorporate the weight 1+t. The exact products of the resulting moment matrices gave the following results, with q rounded for display.

    q ≈ 0.0000026721954130994796
    x = 20606881458563722346247375027023849839757343289016912399991778016148083152192863297820111878584411080043
        / 296728096587691135780051282035631554015101409709738004373537890740017763191821768486630475047720976384000

The independent floating Gauss calculation gave q ≈ 0.000002672195413099516 and x ≈ 0.0694470179788782. I also performed the edited-input diagnostics described above, the independent interval Ewald calculation, source and small-file hashes, rational endpoint comparisons and difference arithmetic.

**Geometry inferred from README 47–48**, independently enumerated without the large frames, gave (nk,nq) = (1898,2219) and (21571,26632). I got 86547 and 159571 plane waves, 109842 and 218952 potential modes, (P,J) = (982,30) and (1997,81), and c_K ≈ 9.63862396 and 9.52971324. Summing |V| beyond Q to the second radius gave about 1.79492·10⁻¹¹ and 2.35359·10⁻¹¹. The nominal half-unit budgets inside Q are 7.62·10⁻¹³ and 1.52·10⁻¹². These are consistent with the recorded τ values. I did not recompute the in-sphere rounding of the full certificates.

**Only read** the proof, checker and test implementations, maker, ion wrapper and record diagnostics. In particular, inspecting a line that calls Arb is not an execution of Arb. The independent numerical calculations above used my own arithmetic, not the trusted implementations.

## What I did not check

* Neither `numpy` nor `flint` imports under the available Python. I did not run `check.py`, the test suite, `difference.py`, or the adversarial edit through their actual libraries. I did not establish that the candidate passes the final ball, packed-product, BLAS and density checks. The predicted upper end must not be quoted as checker output.
* No full certificate was supplied. I did not reproduce the recorded B₀, R, q, a, gap margins or electronic endpoints from those inputs. The two small files cannot substitute. I did not audit library implementations or the original machine's floating-point environment.
* The independent evaluator, imported `chemcert.ewald` module and ion proof notes are absent. The flattened copy of `ion_balls.py` 14 also assumes a deeper directory tree. I checked the ion values from the stated formula, not that missing implementation. I did not audit the older electronic results, infer a minimiser, or draw conclusions about a different physical model.

**Bottom line.** I found a real arithmetic counterexample to a trusted intermediate assertion, a concrete candidate for a false accepted upper bound, and a separate failure of record authentication. I found no error in the central variational inequalities or in the conditional arithmetic leading to the printed difference. The supplied material does not independently establish the two narrow electronic enclosures.
