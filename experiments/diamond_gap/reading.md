# Independent reading of the diamond lower bound

## First pass, before opening the diamond sources or symmetry note

I opened only the general note, core.py and trial.xz. I saw the general note's conventions and the helium formulas in core. I did not find the byte sign convention in core. I used standard Python for decoding and my own C++ for the matrix and eigensolver. NumPy, SciPy and python-flint are all missing.

The compressed bytes have SHA-256 `985ce3e1c31cb6953818f9ea8f7ea4280d3bc10d13de56546609d0ba586111a8`. I decompressed XZ, opened ZIP, skipped the 10-byte prefix plus the little-endian header length at offsets 8–9 of each NPY member and read nq = 662, 509 triples of little-endian signed 64-bit integers and eight planes of 509 bytes. For index i I took u = Σ byte[509j+i] 256^j and inferred zigzag decoding, (u >> 1) XOR −(u & 1), divided by 2^56. The representative set agrees with direct enumeration through squared length 662. There are 17,932 nonzero vectors. The first six s are −1.704788845314, 0, −0.276235882123, 0.042952653244, 0.168541252871, 0.115456888884.

Write d = a(1,1,1)/8. For a signed permutation R taking the representative to m let F be the flipped output coordinates. To preserve the pair modulo fcc translations choose t = εd − Rd, ε = (−1)^|F|. Indeed 2t has an even number of half-cell components, so the opposite site maps correctly too. The selected coordinates D are F for even |F| and its complement otherwise. The translation has entries εa/4 there. Thus exp(−iG·t) = (−1)^(Σ_D |m_j|/2), meaning half the sum in the exponent. D has even size and the signs in D are uniform. This multiplies the representative coefficient. A zero coordinate allows either sign of that coordinate and forces a zero coefficient if the total is 2 mod 4. My expansion over permutations and all eight flips checks every repeated assignment. With s₀ = 8 the reconstructed Ωρ at (t,t,t)a for t = 0, 1/8, 1/4, 3/8 is 16.6778072, 0.00538523, 6.9138021, 1.5441815. Interpreting u directly instead gives about −12.08 at the atom. This is a sanity check, not a proof of positivity.

I get a = 6.74029403858 bohr, Ω = a³/4 = 76.5555245372, q = 2π/a = 0.932182672035. I used normalized plane waves and kinetic energy q²|m+k|² with k in cubic units. For difference G ≠ 0, z = |G|², w = r_loc² z, my convolution entry in Ry is

    (2/Ω){ Σ_{x=±d} exp(−iG·x) exp(−w/2)
             [−4πZ/z + (2π)^(3/2) r_loc³ (C1 + C2(3−w))]
             + 4πs_G/z }.

I set the diagonal local term to zero and s outside the file to zero. The screened Coulomb term comes from a Gaussian charge, the quadratic Gaussian from applying −Δ_G to the Gaussian transform. The factor 2 converts Ha to Ry. The density already counts both spins and sites. For each site I transformed the unit L² Gaussian (πb²)^(−3/4) exp(−|x|²/(2b²)), b = 0.30455321. My column is

    exp(−iG·x) (2πb²)^(3/2) exp(−b²|G+qk|²/2) / sqrt(Ω (πb²)^(3/2)).

I added 2h11 times the sum of the two complex outer products. The common k phase per site cancels. I formed the two conjugate contributions before taking real parts. I get v111 = 0.503192219629 and v220 = 0.368722897944.

These are floats in Ry. I used a sphere in m independent of k, squared radii 76 and 140 (725 and 1807 waves). I iterated eight vectors with diagonal preconditioning, rotating the span of the current vectors, corrections and previous search directions by Jacobi diagonalization. First five residual norms were below 3e−8. The shifts are larger cutoff minus smaller. This does not bound the infinite spectrum from below.

| k | 4 at 76 | 5 at 76 | 4 at 140 | 5 at 140 | shift 4 | shift 5 |
|---|---:|---:|---:|---:|---:|---:|
| Γ | 2.124915125 | 2.473347112 | 2.117622262 | 2.466547848 | -0.007292863 | -0.006799265 |
| X (1,0,0) | 1.614099303 | 2.315687902 | 1.608140850 | 2.313765272 | -0.005958453 | -0.001922630 |
| L (.5,.5,.5) | 1.903020008 | 2.660580962 | 1.895889817 | 2.654147972 | -0.007130191 | -0.006432990 |
| W (1,.5,0) | 1.415008259 | 2.769754823 | 1.410259905 | 2.763960111 | -0.004748354 | -0.005794713 |
| (.8125,0,0) | 1.638361466 | 2.292393370 | 1.632550748 | 2.290145682 | -0.005810718 | -0.002247688 |
| (.23,.14,.06) | 2.072115761 | 2.502547902 | 2.065034746 | 2.496060668 | -0.007081015 | -0.006487233 |
| (.48,.31,.19) | 1.910015271 | 2.579052413 | 1.903548591 | 2.573474711 | -0.006466681 | -0.005577702 |
| (.71,.41,.27) | 1.767877144 | 2.548565870 | 1.761700388 | 2.543901602 | -0.006176756 | -0.004664267 |
| (.85,.24,.11) | 1.631728304 | 2.411672490 | 1.626093557 | 2.408080935 | -0.005634747 | -0.003591554 |
| (.957,.32,.09) | 1.565920366 | 2.500021950 | 1.560709855 | 2.495189957 | -0.005210512 | -0.004831993 |

At 76, deleting the quadratic local Gaussian gives Γ (1.79838755, 2.19769197) and (.8125,0,0) (1.41627792, 2.17762624). Halving the ionic local sum gives (2.74752042, 2.74754336) and (1.91720847, 2.24730892). Deleting Hartree gives fifth levels 2.02194153 and 2.08696139. Halving nonlocal strength gives 2.12491512 and 1.89248875.

For the specified small-margin tetrahedron, the midpoint (.625,.0625,0) of the longest edge has all vertices at squared distance 5/256. The maximal variance is therefore exactly 5q²/256 = 0.01697196355550 Ry, attained on that edge. With the requested curvature constant the loss is 0.03196281526312 Ry. Static eigenvalues cannot test the loss.

End of first pass. I saved the above before reading further.

## Findings after opening the sources

| Item | Verdict | Finding |
|---|---|---|
| File and float comparison | SOUND | Zigzag confirmed. All twelve fourth and fifth levels in the README reproduce to its precision. |
| D1 | SOUND | The row character is common. The sine column also needs a column sign. |
| D2 | SOUND | Exactly 35 representatives are forced to zero. 222 survives. |
| D3 | SOUND | Two growth factors, two atoms, first omitted shell 663. |
| Infinite projector Gram | SOUND | The two by two subtraction retains the mixed entry. |
| Projector note §2 | SOUND | The positive curvature bound holds on the full space. Rounded mesh thresholds are sufficient only. |
| Projector note §5 | SOUND | Both Taylor bounds and both rounding allowances check out. |
| Local potential and transfer | SOUND | The working grid for v is 2⁻⁴⁰. The separate 2⁻⁵⁶ tolerance belongs to (W). |
| Lemma 7 and imported arithmetic | SOUND | All three uses of α are present. The test proves a lower bound for a Schur complement. |
| Geometry and symmetry | SOUND | The entire reciprocal torus is covered. Apply symmetry before the perturbation estimate. |
| Planted errors and test coverage | GAP | A false bound for the Gram matrix passes the numerical tolerance at the one tested block. I give a rejecting case. |
| Verdict and identity | SOUND | For the supplied command line program under its arithmetic assumptions. Neither a verdict helper nor a record authenticates a run. |
| README and symmetry note as worded | WRONG | Several test and format claims are too broad. Evenness by itself does not imply reality. None changes this lower bound. |
| Independent lower bound | SOUND | I checked cells 0 through 191, all four vertices each. The code at the end needs only the given trial and standard tools. |

**Conclusion.** I confirm λ₅ ≥ 2.2037 Ry for this trial, including the exact local potential, under the arithmetic assumptions below. My own check gives **at least 2.20505 Ry** even with the program's larger mesh allowance. No cell is left unchecked. I could not execute the supplied Python checker or pytest suite here. My result comes from different arithmetic. It does not certify the history of the recorded run, the energy calculation, λ₄, self-consistency or a material property.

### File and float comparison

I checked the supplied 4416 bytes against the record. In what follows q denotes the first-pass reciprocal scale, also called u in the project. I use h for the projector coefficient in Ry. The decoded little-endian int64 stream nq, all triples by rows, then the signed integers has digest `db8b983ebc3ef0e4cfbd29f6b330949a45712f22884347b6c7a65eac1bb2c8c1`. The actual order is squared length then lexicographic. The shuffle and inverse in gaproute/check.py agree with my inference. The high bit of the unsigned word is legitimate during decoding. The absolute size check comes after decoding.

I repeated my float calculation with the moving sphere q²|m+k|² < 60 Ry of float_levels.py. In this table k has the same units as in the first pass.

| k | 4 | 5 |
|---|---:|---:|
| Γ | 2.128511781 | 2.477841624 |
| .8125 X | 1.641110466 | 2.294943305 |
| X | 1.616479616 | 2.317642054 |
| L | 1.907183585 | 2.662952729 |
| W | 1.416517374 | 2.772897754 |
| K = (.75,.75,0) | 1.692845318 | 2.390981571 |

The change from the first table is consistent with the different waves. I compared to the printed levels and read the implementation, including the direction of its transpose. For the real-space map x ↦ T x + t the row frequency goes to mT with phase exp(+2πi m·t) in fractional coordinates. The search over quarter shifts includes a solution and the fcc test is exact on this small dyadic grid even with its allclose tolerance. The first solution suffices for valid data. Its setdefault would hide disagreement on a forbidden star in arbitrary arrays. It receives validated data here. The kinetic cutoff search box suffices for zone points. It is not an unrestricted large-k enumerator.

make_diamond.py converts reciprocal coordinates, pools the real parts after sign correction, sets forbidden means to zero, and rounds to the file grid. The atom and bond phases in small give 8 at zero and a bond contribution at 222. The generator checks a grid shape, near integrality and counts, but does not prove a one-to-one map, reality, normalization, small averaging errors or the quality of the source state. That is immaterial once the file defines the density. I did not have the proposed original state or its generator dependencies.

### D1

My translation and the note's translation can differ by sign and by whether indices are taken before or after the permutation. The inverse sign gives the same character since 2t is a translation. For general signed input use the **signed input components** affected by the operation. Subtracting twice their sum from σ gives σ−4e or −σ+4e, with e the half-sum on the even subset. This yields χ for cosine and δχ for sine, δ the parity of the number of flips. For inversion the sine changes sign even though χ = 1. The common sign refers to rows after allowing a fixed change of column basis. Neither column is a scalar density.

For a fixed operation χ is multiplicative under vector addition. It therefore factors out of every convolution term v_j v_{m−j}. It also gives the two diagonal phases on a matrix entry of v. Composition follows by tracking both sine and cosine, one always nonzero, with the δ factors multiplying. The radial kinetic factors are unchanged under simultaneous rotation of k and m. These are unitary conjugacies also on complex vectors. The sine column sign cancels in the outer product. My expansion checked duplicate images including zero coordinates, and the trial's 111, for example, goes to its negative at (−1,1,1). Changing just that sign violates the cosine equation. The code's integer table distinguishes zero, ±1 and ±1/√2 without doing arithmetic on irrational numbers.

### D2

A negative stabilizer sign forces zero. If c ≠ 0 there is none. If c = 0, equivalently σ = 2 mod 4, the sine equation makes the stabilizer sign δ. With no zero coordinate the nonzero product of the three coordinates forces δ = 1. With a zero one can flip it alone. Conversely with trivial stabilizer character the composition rule extends any value consistently. This proves necessity and sufficiency for scalars satisfying (S). There can be accidental zeros. The ionic structure factor has more zeros.

I counted 35 killed stars among 509. My file expansion would assign two opposite values at 200 if its stored integer were 1. Trial rejects that case and uses the full regenerated ordered table, including the zero slots for killed stars. It does not zero an invalid file silently. potential also insists on zero rounded v there and tables checks the corresponding whole squares. At 222 my ionic term vanishes but the Hartree term gives 5834263908 units of 2⁻⁴⁰. The square there is about 0.02683997277 Ry².

### D3

Here C1 + 3 C2 = −4.82847501 Ha. With the signs removed the bracket is A/n+B+Dn with nonnegative coefficients. Multiplication by (n+1)/n bounds its one-step growth, including Dn. For M = 2(2√n+1)², M(n)/n decreases, which supplies the second factor. The two in M counts possible third coordinates after fixing the first two. The other two multiplying M bounds the structure factor. Counting all integer triples overcounts harmlessly. With g = q²r_loc²/2 the ratio for the majorant is bounded by exp(−g)(1+1/n)². At 8000 it is below 0.948742. A single growth factor eventually fails for this majorant since the polynomial prefactor grows like n².

local_tail sums n₀+1 through 8000 inclusive and then starts the infinite estimate at 8001, using the ratio at 8000. There is no Hartree tail after 662. Summing independently from 663 through 2000 and using the same argument at 2000 gives less than 2.1500·10⁻¹⁰ Ry. The file reader ensures 3 ≤ nq < 8000. The lemma presumes nonnegative integer inner cutoff and positive integer split.

### Infinite projector Gram

In the atom basis, Poisson summation of the Gaussian correlations has a unit self term, own images and a cross sum over R ± 2d. The k phases have modulus one for every real k. A weighted Cauchy inequality bounds a displacement D by exp(−α|D|²/2) N(f)N(g). The same-site shell ja²/2 has at most 57j² points by its enclosing cube. In a cross shell (8j+3)a²/16 the odd triples have prescribed sum mod 4. At j = 0 there are four. Thereafter two odd coordinates give at most (√(8j+3)+1)² possibilities and the residue fixes the third sign. This is at most 16j+8. The code sums both geometric majorants and may minimize separately over weights. I get self error below 1.80·10⁻²² and cross error below 1.149·10⁻⁷ for p.

The unitary sum and i times difference transform preserves h. For atom Gram errors a,b on the diagonal and z off it, the new diagonals are (a+b)/2 ± Re z. The mixed error is bounded by |a−b|/2 + |Im z|. Thus gram_of_all_rows is a simultaneous enclosure. Real columns justify transpose. Subtracting the actual finite Gram at the same k leaves precisely R_Q*R_Q. Its largest eigenvalue times h equals the norm on Q, including arbitrarily remote rows, by the singular value identity. top_level tests positivity of level times identity minus the full matrix with ball pivots. A midpoint eigenvalue only starts the search. The off-diagonal is retained. There is no need for the omitted set itself to have point symmetry. Cell 32 below tests this distinction.

### Projector note §2

Use z = ξ·x about each site's own centre. Derivatives apply only to the radial transform in this gauge. Gaussian decay gives locally uniform ℓ² differentiation through order two by polynomial times Gaussian domination. Thus the argument covers every f, including components outside the finite block. In the basis of transforms of p,zp,z²p the second derivative has coefficient matrix h times entries (1,1) = 2, (0,2) = (2,0) = −1, numbering from zero. The odd derivatives contribute (−i)(+i). Rotating ξ rotates displacements too and leaves their lengths unchanged.

The real representation of the six-column Hermitian Gram doubles eigenvalues with multiplicity. The order in gram is real/imaginary, site, power. The integral is present only in the same real block at the same site. Each of the other parts is enclosed by the appropriate image bound. The four real copies of the derivative matrix have the right signs. Given G = LLᵀ, the nonzero eigenvalues of ZMZ* are those of LᵀML by exchanging factors, also for indefinite M. The tested upper level is positive and includes the zero spectrum. Both Cholesky steps demand strictly positive pivots. No bound from a finite sample enters. The diamond copy changes a, channels and norm routines without changing argon's module in place.

**Independent curvature proof.** This also removes any dependence of my check on reproducing the reported intermediate 1.76654291. Put Y = √2 z/b with b the projector radius and take p, Yp, (Y²−1)p/√2 at each site. They are orthonormal in continuous space. In these coordinates the coefficient matrix per site, divided by hb², is

    [ −1     0    −1/√2 ]
    [  0     1      0   ]
    [−1/√2   0      0   ].

Its upper eigenvalue is 1. For a displacement D put x = |D|²/(4b²) and t = √(2x). Completing the Gaussian square leaves exp(−x) times standard normal moments with the two arguments shifted by ±ξ·D/(√2 b). Taking absolute values gives the following entrywise bounds before the exponential.

    [ 1        t              t²/√2        ]
    [ t        1+t²           (2t+t³)/√2   ]
    [ t²/√2    (2t+t³)/√2     1+2t²+t⁴/2   ]

For x ≥ 22.9 the last row dominates in row sum. Its sum times exp(−x) is decreasing, below 1.60·10⁻⁷ at 22.9 and below 2.82·10⁻²³ at 61. The nearest cross x is 22.960038…, and the shell step a²/(8b²) exceeds 61 for both families. Each step reduces this majorant by at least a factor 10²⁴ since the polynomial grows by at most (11/3)² at a cross step and 4 at a self step, against exp(−61). With the counts above the absolute error row sum is below 6.5·10⁻⁷. Consequently Z*Z ≤ (1+6.5·10⁻⁷)I in this normalized basis. The form is bounded above by hb² times that factor, below 1.766540 Ry·bohr² for differentiation with respect to physical k in bohr⁻¹ (hb² = 1.766537770164…). This is a one-sided bound. Taking the absolute spectral norm of the indefinite coefficient matrix would lose it.

The corrected μ uses the same subspace for every vertex of each cell and counts repeated vertices. Intersecting that subspace with the lowest five eigenvectors gives the stated necessary condition. The values 0.1918, 0.0853 and 0.0480 are rounded **sufficient** allowances. Read “has to beat” literally as necessity and it is false. For example 0.04795 exceeds the actual m = 4 loss. The old float gap cannot decide the common-subspace condition.

### Projector note §5

The Taylor estimate is separate from the exact-projector gap proof. At W/2 every listed corner is at distance ρ = √5 q/4 and the closed ball contains the wedges. The remainder of exp(−iy) on the real line has modulus at most |y|ʲ/j!, j = d+1, by the integral remainder. Keep the site phase outside. On retained rows, extending the error vector to all rows for the norm estimate allows Poisson summation at the centre. Bound the cross term using 2|c₁c₂| ≤ ‖c‖². For checking the numbers I used

    S_j = (2j−1)!! (b²/2)^j,    weighted S_j = S_j (1−s)^(−j−3/2),
    α = s/(2b²),   s = 8/32,…,31/32.

Add the separately minimized self and cross bounds to S_j, multiply by h and by (ρʲ/j!)² to get A. With j = 0 this gives P*². At j = 12 the cross allowance alone is about 0.405063 S_j. In the omitted trace there are two columns. Multiplying Φ by exp(by) in the note's tail notation gives a decreasing function when the auxiliary b = 3/(2y₀) is below the squared projector radius. The Poisson sum of the remaining Gaussian supplies (π/b)^(3/2)(1+τ)/(2π)³ after volume cancellation. This gives B. The scalar bound uses δ² = A+B from disjoint row sets.

For the sharper T, pair ±G through 36. One shifted length is at least |G|, both at least |G|−k_max. Count both sites, divide the pair estimate by two per vector and add B(36). With a₀ = √A(2P*+√A), the block estimate is the larger eigenvalue of [[a₀,P*√T],[P*√T,T]]. Only the kept block changes on rounding when omitted rows stay zero. For ε = 10⁻¹⁰/16 set f(x) = x/(√(P*²+x)+P*). The allowed increments are f(ε)−δ and f(ε−P*²T/(ε−T))−√A, with T < ε. The code replaces the default tail argument bound when the original module was defined.

My decimal evaluation, with the same shell cut and independent equal-parity counts, gives the following e in Ry. These are values of the bounding formulas.

| d, K | scalar | block |
|---|---:|---:|
| 10, 27 | 5.03999e−11 | 4.90401e−12 |
| 10, 28 | 6.34952e−12 | 4.41534e−12 |
| 10, 29 | 4.42758e−12 | 4.41147e−12 |
| 11, 26 | 5.01946e−10 | 1.78857e−11 |
| 11, 27 | 5.02069e−11 | 1.66354e−12 |
| 11, 28 | 4.57170e−12 | 2.74313e−13 |

At (11,28) I count 28,475 waves and get room 1.92283…·10⁻¹³ and 6.91520…·10⁻¹³ Ry¹ᐟ². The quoted allowances round down safely. At (10,28) the scalar formula times 16 is about 1.01592·10⁻¹⁰. Smaller K cannot improve it since y₀^(3/2) exp(−r₀² y₀) decreases on the allowed range and so does its image factor. T is monotone by dropping nonnegative shells. Failure of an upper estimate to meet the target does not exclude the polynomial. A central second difference is a triangular average of second derivatives, and its maximizing vector need not be the one at the centre. Section 5 now distinguishes this from actual curvature. I could not check the sample histories or separate projector tests. The spherically shifted Gaussian overlap at zero k has further shells beyond the quoted four nearest terms, negligible at the displayed precision.

### Local potential and transfer

The first-pass transform agrees term for term with local. The units of its argument are important. n is dimensionless, q²n is physical squared reciprocal length, and the C2 multiplying 3−r_loc²q²n is in Ha. This C2 is unrelated to the curvature constant. There is one factor 2/Ω for the Ry transform of **one** ion, then a factor 2c for the pair. The Hartree factor 8π/(Ωq²n) is applied once to the file value. At 111 the two-ion term is +0.717881624459 Ry and screening brings it to +0.503192219629. No constant mode is added. For the nonlocal term the transform squared is 8π^(3/2)b³ exp(−b²|G+k|²), the real-column prefactor squared is 2/Ω, and H = 19.04568358 Ry. Neither a spin factor nor another factor for sites belongs in H.

The dictionary in potential handles the different orders of unique and file representatives. The multiplicity is 2 to the number of nonzero entries times 1, 3 or 6 distinct orders. The lattice enumeration includes zero, and only the nonzero entries consume file values. The exact potential w⁰ and the dyadic v have the same symmetry. Rounding once and copying with signs preserves it, including at ties. My 2⁴⁰v integers at 111, 220 and 311 are 553265696489, 405415113717 and 216036380134.

A convolution is a sum of unitary shifts times its coefficients. I find b = Σ|v| ≈ 33.80243220754892 Ry. The sum of the absolute differences on the sphere, plus 17932·2⁻⁵⁶ and the D3 bound, gives τ ≈ 3.995541539·10⁻⁹ Ry. This covers every Hermitian (W) with zero mean, error ≤ 2⁻⁵⁶ per nonzero inside coefficient and exact or zero individually outside. The density integers have no uncertainty. These are three distinct uses of precision. A potential rounded to 2⁻⁴⁰ need not itself be in (W). It is the comparison operator. A later energy program would still have to show its actual rounding belongs to (W).

### Lemma 7 and the imports

Here is my audit of the execution path. Let P denote the finite index set, R the two projector columns and u,w the finite and omitted components of a form vector. All statements below concern the dyadic potential. It is bounded. The kinetic form has the common weighted ℓ² domain and compact resolvent after bounded perturbation. The statements about real matrices extend to complex vectors by taking real and imaginary parts.

1. **Partition.** Argon.block uses diamond's self.u2. The floating cutoffs only select a set. For one cell take the minimum of the four exact integer squared numerators for each wave, with a common denominator squared. The order is J followed by I. The inner set is contained in the outer set. On I this minimum is a lower bound at every vertex. For unselected waves take the lesser of the exact minimum enumerated and (R_cut−5/4)² beyond the search radius by the triangle inequality. The vertex norm restriction is checked. This works for arbitrary subsets selected this way, even if a near-cutoff rounding changes inclusion. within just selects stored convolution entries in a box.
2. **Shift.** The code uses α = β′ + τ + (1+C₂/2)q²L_cubic in c, the I diagonal and the J diagonal. It subtracts it once in each. The r term does not use a shifted kinetic operator. At each vertex, expanding the nonnegative square of √η R_P* u + R_Q* w/√η gives the retained positive term (1−η)h R_P R_P* and cost r = (1/η−1)h‖R_Q* R_Q‖. There is no negative projector. rows recomputes the shifted lengths at that vertex and uses the phase of the unshifted wave. The code scales both real columns by √((1−η)h) before forming their product.
3. **Infinite Q.** What remains on Q is at least c = q²X_Q−b−α−r. Its only remaining mixed term is 2 Re⟨w,v_QP u⟩. Completing the square costs E/c where E = v_PQ v_QP. No infinite inverse or minimizer in the form domain is assumed. A strictly positive lower float for c makes this subtraction more conservative. The sign of E matters, and so does subtracting the entire matrix, including the I,J cross block.
4. **Every path.** For a difference d, squares takes the sum over the full finite support of v_j v_{d−j}, inserting zeros outside the box. That is the infinite convolution because this v has finite support. The rest of w⁰ is already charged through τ. leak subtracts precisely the intermediate indices in P by matrix multiplication. Repeated use of tables depends only on the same potential and sufficient reach. Twice the next integer above the largest |m| covers all differences. NaNs left at missing square entries are refused. D1 justifies the signed extension of the square. My direct 128-bit sums without star reduction give (v²)₀ ≈ 5.90570099379, (v²)_(1,−1,1) ≈ 3.25981914818. The square at 111 has the opposite sign.
5. **Finite test.** Write F = diag(kin_lower−α)+v_PP+(1−η)h R_P R_P*−E/c+TT*/2 with T extended by zeros on I. Positivity of F−sI_J implies A > 0 and W > sI on J by minimizing over I. In the lemma this corresponds to the exact X = A⁻¹B, so the residual penalty is zero. No inverse from a float solve is relied on. The returned positive lower bound for the full shifted matrix is also valid on its principal block A. The displayed margin s is a bound for W, not a uniform extra shift on I or Q.
6. **One subspace.** All four forms are built before subspace chooses one rounded T with four columns from the weakest vertex or the mean. The code passes that same array to all four vertex calls, with identical J, I and ordering. A shared corner is retested in each cell. Any rank loss would only reduce codimension. On T* f_J = 0 the lift vanishes, giving the required form bound. Recomputing T independently per vertex would invalidate this reasoning. Real T gives at most four complex constraints.

**Arithmetic.** I checked the imported general routines in their diamond use. The argon local formulas, star ordering from reduced coordinates, h Cholesky and five-column routines are bypassed. The geometric and arithmetic helpers have no one-site or phase assumption left after the real-column transformation.

* lattice uses an extra coordinate beyond the square root and filters equal parity exactly. With the command line limits and diamond's q, the block search radius is at most 19, denominators divide 4m ≤ 48, and the code checks 3((R_cut+2)den)² < 2⁵³. The separate row denominator divides that one. The potential coordinates are ≤ 89 in modulus. Even the auxiliary nk < 100000 enumeration has coordinates ≤ 317. Box offsets, counts and indices stay well inside int64. Some allowed sizes could exhaust memory.
* The v integers have magnitude < 2⁵² before sign multiplication. Conversion and power-of-two scaling are exact. For the convolution split, low lies in [−2²⁰,2²⁰−1] and |high| ≤ 2³¹. Shifts and recombination of the input fit. The checked maximum limb squared times the count bounds every partial dot by absolute summation. Conversion to Python integers precedes the large shifts on output. The matrix of v² has Frobenius error at most dimension times the largest scalar radius. Multiplication by a sign introduces no error.
* Under A1–A5, norm encloses a sum of squares using the dot error and division by 1−γ. The product error is bounded by γ‖A‖_F‖B‖_F plus the two linear and one quadratic radius terms. The scalar product uses the radius of its scalar as well. Addition charges the rounding of the computed sum. The tiny additive term in up covers the entry-count times underflow terms for these sizes. The few remaining positive operations lose much less than the relative headroom 2⁻⁴¹. In particular n times the already inflated square-table radius and halving the lift fit the stated uses. The small two-column dimension does not change this. Nearest conversion measures the actual ball discrepancy. above checks its direction and below negates the opposite bound.
* In positive, treat the triangular factor as an arbitrary finite guess. The residual for F−sI_J−shift I−LLᵀ is enclosed with the accumulated radii. The norm upper bound must be strictly below shift for a positive result. The final downward factor covers ordinary subtraction rounding, and close operands subtract exactly. A failed proposal can fall back to zero, which the zone verdict then rejects. An undecided interval comparison does not certify positivity. I found no need to trust a guessed eigenvalue, eigenvector or factorization for accuracy.

### Geometry and symmetry

Take a shortest translate of k by the equal-parity reciprocal lattice. Comparing with shifts ±2e_j and all signed (1,1,1) gives component bounds 1 and an absolute sum bound 3/2. Sort and reflect into x ≥ y ≥ z ≥ 0, x ≤ 1, x+y+z ≤ 3/2. Reciprocal shifts relabel the waves and multiply each site column by one constant phase, which cancels. Signed permutations act as in D1. The origin is fixed at the bond midpoint. Exactly 24 operations swap sites. If “glide” means a nontrivial translation modulo fcc at this origin, it is **36**, since only zero or three flips give the trivial character. At an atom the count and phases differ. Inversion about an atom is not used.

The two faces away from the origin are the triangle XUW and the quadrilateral LKWU split along LW. Joining them to O gives the three stated wedges. Equivalently the rational tiles check uses nonzero normals, containment, nonzero volumes and matching opposite interior facets. An interior segment from a covered point to an open uncovered ball can avoid all edges. Its first exit then lies inside a facet covered on both sides, impossible. Closedness covers the boundary. This proves coverage even without an independent volume argument. For subdivision, ordered cumulative coordinates 1 ≥ s₁ ≥ s₂ ≥ s₃ ≥ 0 give the wedge. Ordering fractional parts in each grid cube gives the Kuhn paths, respecting ties on the ordered boundaries. My regenerated 192 tetrahedra and 75 distinct points matched the record in order.

The variance is Σ_{i<j} t_i t_j |k_i−k_j|² and Σ_{i<j} t_i t_j ≤ 3/8. The path steps are mutually orthogonal in each wedge, with squared lengths (3/4,3/8,1/8) or (1,1/8,1/8) before subdivision. Every longest squared edge at m = 4 is 5/64 in cubic units. Thus L_cubic = 15/512 and q²L_cubic = 0.02545794533325 Ry. The charged loss is 0.04794422289467 Ry. No extra 1/2 belongs in the kinetic term. The 1/2 on C₂ comes from subtracting C₂|k|²‖f‖²/2 from the projector form to make it concave. Linear terms interpolate exactly. On the common subspace the vertex bounds therefore imply β′+τ throughout. A span of five eigenvectors below that value would intersect the subspace, impossible.

The midpoint-ball argument in the first pass actually applies to every path. The sharper loss is 0.03196281526312 Ry. I used the larger one for the main independent result. Symmetry extends the **dyadic** bound to every k first. Then apply the uniform norm perturbation for (W) at each k. A Hermitian perturbation supported at just one opposite pair can break point symmetry, so applying D1 directly to arbitrary w would leave a gap.

### Planted errors and a fourth test

My first-pass C2 and half-ionic mutations move v111 from 0.503192219629 to 0.572652497330 and 0.144251407400 respectively. The correctly rounded working integer divided by 2⁴⁰ agrees with the first value within 10⁻¹². The two changes move the levels visibly in the first table's basis. On the README's moving sphere they give Γ fourth levels 1.80357630 and 2.74764343, against 2.12851178. The correct two-ion formula reproduces all six k above. The source and the record's b agree with my reconstruction. The half-ionic test represents the **even part** of a single ion. Literally deleting one exponential also leaves an imaginary part. In particular deleting C2 at the original β′ need not result in a false success. With that altered model my finite fifth level at .8125 X is already below threshold. In fact the first-pass finite plane-wave estimate is a variational upper estimate for that modified operator up to numerical errors. The verdict does not validate the model constants.

Half the recorded loss is 0.02397211144734 Ry, below even the first-pass two-endpoint requirement. I also ran a diagnostic with vertex-dependent c using my Gram estimates and the record's nominal settings. At cell 136 the minimum guessed Schur level was 0.01294383, versus 0.01294387 in the record. With half loss I get 0.03713365. The 0.99 proposals differ by about 0.02395 Ry. This discriminates an erroneous shift **inside** the matrix computation from an error in merely printing the loss. The record's loss and its small margin both agree with the full charge.

**Fourth mutation.** I tried using the largest Euclidean row norm of the complementary Gram in place of its spectral norm, retaining a small allowance for image and arithmetic errors. In detail let [[a,x],[x,b]] = I−R_PᵀR_P. Try h(max(hypot(a,x),hypot(b,x))+2·10⁻⁷). The additive allowance exceeds the Euclidean row uncertainty from the image estimate. The mistake is using a bound on individual rows as an operator bound.

* At the norm test's k = (5/8,1/4,1/8), block |m|² ≤ 60, direct omitted summation gives about 0.37636368 Ry. The wrong result is about 0.37636738, inside the test window. At the limiting vertex of cell 136 the mixed entry vanishes to numerical precision. At its third vertex it is only 1.67·10⁻⁶. The test on cell 136's margin is far too loose to distinguish the change. The duplicated-column test would still see a missing direction of order one.
* At **cell 32, fourth vertex (11/16,9/16,1/4)** use the union of the four 60 Ry vertex sets, 622 waves. My (a,b,x) are (0.009472374771, 0.010346260695, −0.000409217516). The false bound is 0.19720949 Ry. The true two by two formula gives about 0.20013137 before image errors. Even allowing 2·1.16·10⁻⁷ per unit h in operator norm gives **more than 0.20012 Ry**. The corresponding r would be understated by about 0.094 Ry. A smaller r makes the form test easier. The cell has ample margin and the verdict does not test this inequality independently.
* Add this case to test_norm_of_the_rows_left_out. Demand the reported upper bound dominate a finite omitted sum through |m|² = 1500 using the complex site columns. Alternatively take the normalized top eigenvector of the displayed two by two matrix and test its Rayleigh quotient with the image allowance subtracted. This rejects the mutation. The supplied outer_norm is correct.

This is a numerical blind spot, subject to the distinction between a logic test and a checksum. Editing a hashed source without regenerating the record trips the checksum regardless of the mathematical change. I evaluated the mutation independently and did not run a modified pytest suite. Another untested risk is dropping τ from α. For this file a 4·10⁻⁹ shift is far inside the record comparison tolerance. A direct assertion on the three shifted terms would test that dependency.

### Verdict and identity

I found no supported command line route to a genuine PROVED result for missing cells, mixed input or an undecided required inequality under the stated assumptions. The reason depends on the call chain.

* limits checks m, η, cutoffs, β′ and curvature. Rational options are fractions, the printed fraction is authoritative. Nonfinite floating cutoffs fail the ordered test. Even an empty or undersized selected block cannot supply a fabricated positive comparison. Bad options can cause rejection or an exception. Decreasing C₂ below the proved requirement is refused. The geometry is checked before filtering.
* load reads once, hashes those bytes, disables pickle and checks duplicate decoded names. read_trial checks the exact field set, shapes, types, little endian, ranges, the regenerated star table, s magnitude and killed slots. largest handles the signed minimum as a Python integer. The used arrays are copied and marked read-only. Energy-only fields do not enter any operator. Wrong but valid density data define a new claim. There is no comparison against a pinned density digest in the CLI. There is no requirement that the trial be physical.
* One Diamond instance and one parameter set serve a run. No row is loaded from a record. Enumeration supplies the ids, each success follows four completed checks, failed rows take precedence, and every cell margin must be finite and positive. The sorted ids must equal the entire range, including multiplicities. Repeated --cells entries collapse to a set. A proper subset cannot succeed for the zone. Cell computations have no independently supplied T or stale cached cell results. A record path is written after the input is in memory and can overwrite the input if the paths coincide. That can destroy reproducibility without changing what was checked in memory.
* verdict alone would accept fabricated dictionaries containing just consecutive ids and positive margins. Its count and trial are arguments. It is not a verifier of records. I am judging the ordinary CLI, not arbitrary Python callers supplying callbacks, changing modules or manufacturing rows. Resource exhaustion, malformed archives and I/O failures need not yield orderly verdicts. A valid success means normal completion with the actual success return and matching statement. An isolated string in a log is not proof.

Within a fixed specification, the serialized density data determine w⁰ unambiguously. The digest is a practical identifier of those data, assuming equality of digests is used as evidence of equality of bytes. It is not a mathematical proof of identity. It binds neither the model constants, units, origin, sign convention, program version, β′ nor a particular w in (W). The same data can give different operators under different conventions. A join should fix the specification and compare the canonical arrays or their agreed digest and establish (W) for the potential actually used.

I matched the eleven recorded hashes to the files, the compressed and density hashes, all ids and corners, four vertices per row, positive recorded a, c and margins, and cell minima. I get 607–631 waves, 67–88 in J, minimum c ≈ 17.0931553 and the four smallest recorded margins 0.01281443, 0.02163453, 0.02248749, 0.02353784 at 136, 157, 156, 155. This checks consistency. A JSON record and hashes cannot establish the events of an earlier process.

### Claims to correct or qualify

These are the overstatements I found in addition to the distinctions above.

* **Symmetry note §1.** (S) gives evenness by inversion. To conclude reality also require Hermiticity or real coefficients. Multiplying a real nonzero symmetric potential by i preserves (S) and refutes the unqualified inference. The reader's v is real by construction. In §3 the displayed deterministic ε never depends on a choice. It is the operation sign carrying a representative to a killed member that can be ambiguous. “Exactly one v” needs the fixed model, cutoff, zero mode and a specified construction. (S) alone and the freedom in (W) do not specify one v. In §4 “is the largest eigenvalue” applies to the true Gram. The enclosing computation returns an upper level. D1–D3 in their intended setting survive.
* **README file format.** save is in check.py, not core.py. State the zigzag transform, plane order and sign decoding explicitly. “Refuses … integers of 2⁶² or more” applies to s. For example the filled fixture with an energy column encoding 2⁶² in u has the right byte shape and the reader never unshuffles u. It would be accepted. Only shift, shape, type and the stated finite-float checks apply there. The tests sample violations, not each possible range or malformed encoding. The energy data are irrelevant to this theorem.
* **README symmetry and testing.** The row sign needs the sine-column qualification of D1. check_signs tests the representative-to-member relations on the potential sphere. tables checks killed square values, then calls sign without rechecking every signed square coefficient. The exact operation tests check identities on the box. Actual square comparisons are sampled and use floating tolerances. The additive character test uses |m|² ≤ 40 for the two summands. The quadrature test integrates the short-range part and uses the known Coulomb transform. The projector comparison at nonzero arguments there is to the float formula. float_levels uses a translation-derived phase rule to spread s. Its “no sign rule” means it does not call the closed sign formula. The comparison tests use 25 Ry, four points, and selected images of one point. They do not check the whole 60 Ry table.
* **README planted errors.** The ion and exchanged-column descriptions are shorthand. The latter duplicates a real mixed column, not literally a swap in one complex site column. The test compares L with the edge formula and probes the **centroid**, not the largest variance. It compares the half-loss margin to a fresh honest run. The record comparison is separate. A verdict for a modified Hamiltonian cannot establish which Hamiltonian was intended. The tests for wrong local terms do not demonstrate PROVED at the published β′. The “above the lowest fifth level” description rests on float evidence in the README. Rejection alone would not establish it.
* **README numerical language.** “At most 2.1285” is false literally even in the stated float table, which rounds Γ to 2.12851. Write “about 2.12851 at the sampled points.” Treat 0.047944, b and τ in the summary as approximations, not outward bounds. The quoted worst cell is the worst certified W margin of this run. Nothing locates the actual band minimum there. A successful run uses four columns. The vertex routine itself allows fewer, as the proof permits.
* **Scope and reporting.** The last-line trichotomy presumes a completed run. The density history, other grids, past timings, sample maxima, predicted margins, prior readings and external data provenance are reports I could not verify with the given files. The program docstring's “no program reads it” should say the proof does not read a record. The tests do. The claims about a future energy half require separate checks. I found no other material overclaim in the two documents affecting this lower bound.

### Independent lower bound and error budget

I used the trial bytes directly. My programs import no project code and take no values from the record. The complete lower-bound calculation follows this section. It uses the same mathematical splitting but direct integer convolution, a fixed conservative c, a different curvature proof and a different positivity certificate. I used the larger 3/8 loss so the conclusion does not depend on the improvement in the mesh note.

| Cell | Vertices in units q/16 | Waves | J | Source of T | Smallest estimated shifted Schur level | Verified tests |
|---|---|---:|---:|---|---:|---|
| 0 | (0,0,0), (2,2,2), (3,3,0), (4,2,0) | 619 | 67 | mean | 0.08642020 | 4/4 |
| 136 | (8,0,0), (12,0,0), (12,1,1), (12,2,0) | 620 | 78 | vertex 1, counting from 0 | 0.01084754 | 4/4 |
| All 0–191 | 75 points | 607–631 | 67–88 | one choice per cell | minimum at 136 | 768/768 |

Both named cells and every other cell pass at **α = 2.253 Ry**, with an additional 0.003 on J. The estimates in the table do not enter the bound. I subtract 10⁻⁵ on the **whole** finite block to pay for numerical errors. Here are the details needed to audit that reserve.

1. **Scalar generation.** I assume the ordinary correctly rounded Python Decimal operations including exp and sqrt, precision 60, and the stated π within 10⁻⁵⁸ (also obtainable by 16 atan(1/5) − 4 atan(1/239) with alternating series). All lengths and charges start as exact decimals. For clarity, a much weaker absolute accuracy of 10⁻³⁵ suffices before rounding q², potential coefficients and row entries. One way to check that budget is to give π and each positive elementary result relative error 10⁻⁵⁷. Products and ratios of at most 100 such factors have error below 10⁻⁵⁴. The local bracket can be grouped as a sum of same-sign magnitudes using 4.82847501. Computing 3−w separately costs at most the absolute error of w plus rounding against 3+|w|. All exponent arguments in the generator have magnitude below 110. Their error is below 10⁻⁵⁰ and exp amplifies that to at most twice this in relative terms. All final summands before cancellation have magnitude below 10⁴. Even summing absolute errors over 10⁵ terms leaves less than 10⁻³⁵. No near-zero result needs a relative guarantee. The geometric denominator exceeds 0.04. I round to multiples of 2⁻⁴⁰, allowing 4.55·10⁻¹³ per scalar. The local operator error including (W) is below 9·10⁻⁹ by 17932 times this allowance plus 17932·2⁻⁵⁶ and the D3 tail. Use b_local < 33.803 Ry.
2. **Integers.** The mesh file uses exact sixteenths. The generator verifies all repeated density assignments. The dyadic v is even, and since its scalar formula uses the exact eighth-turn table, odd rounding under negation and equal squared arguments, it also has D1 symmetry. For each cell I enumerate through |m| ≤ 12. Beyond that q²(12−5/4)² > 60. The least omitted energy inside exceeds 59.999999 in the rounded test, hence X_Q > 59.99999 Ry after the q² error. All selected |m| < 10, so differences have length below 20. The v support has coordinates at most 25, making the largest convolution lookup at most 45. I evaluate v² on **all** equal-parity differences through radius 20, then subtract the block products directly. Fewer than 19000 signed products of magnitudes below 2⁴⁰ per factor fit in 128 bits (sum < 2⁹⁵). The resulting E is scaled by 2⁻⁸⁰. Conversion to double within one ulp suffices.
3. **Complement.** I use I−R_PᵀR_P, computed with the two real dyadic columns. For the full Gram each entry differs from I by < 1.16·10⁻⁷ as above. Alternatively the pure Gaussian gives a sum of exp(−x) with the same counts as my curvature proof. For at most 640 finite rows with entries below 0.2, each subtracted product sum has input error below 640(0.4·4.55·10⁻¹³+(4.55·10⁻¹³)²) < 1.2·10⁻¹⁰. Dot rounding and subtraction add less than 10⁻¹¹. The maximum diagonal plus absolute off-diagonal was 0.01142226174, checked below 0.01149. Even after both entry errors the true top eigenvalue is below 0.0115. This is the symmetric row **absolute sum** bound. Thus with η = 0.03,

       c > 59.99999 − 33.803 − 2.253 − (97/3)·19.04568358·0.0115
         > 16.8621 Ry.

   I used 16.8 at every vertex. The code also prints estimates of c and the unscaled eigenvalue for comparison. They are unused in the certificate.
4. **Matrix entries.** I assume conventional binary64 round-to-nearest arithmetic with gradual underflow, unit roundoff 2⁻⁵³, no reassociation and no contraction in the verifying loops. The kinetic multiplier is below 22001/256, hence its error is below 4.0·10⁻¹¹. Each nonlocal entry has error below 2·19.046·(0.4·4.55·10⁻¹³+(4.55·10⁻¹³)²) plus elementary rounding. E has checked magnitude below 10, v is exact, c is a fixed decimal, and α and both shifts are fixed decimals. Fewer than 40 roundings on quantities bounded in magnitude by 200 in the initial entry construction cost below 10⁻¹¹ including input constants. I allow **10⁻⁹ per entry** before elimination. The exact lift uses four chosen dyadic vectors with entries below 15. The factor 1/2 and the products of these 2⁻²⁰ multiples are exact.
5. **Positivity without an eigensolver assumption.** Order I first. Perform scalar right-looking Cholesky updates through I on the lower triangle. Add the four lift terms and subtract 0.003 on the remaining diagonal, then continue Cholesky. In exact arithmetic this is precisely elimination on the lifted, shifted matrix because the extra terms touch only J,J. The 10⁻⁵ shift was present from the beginning. The code checks every pivot before the square root and the sum of squared computed entries of every finished factor row. Minimum pre-root pivot was 0.35894306, largest row sum of squares 95.08803. The guards alone give true stored row norm squared < 201 by the ordinary dot bound. Thus for each entry Σ_k |L_ik L_jk| ≤ 201, including the last product.
6. **Backward error detail.** Reconstruct one entry from the computed factor. Undo the final division by multiplying the stored quotient by the pivot root, or undo a root by squaring it. This incurs at most two inverse rounding factors. Undo each prior rounded subtraction and each lift addition in reverse order. The absolute sum of product terms is ≤ 201, the absolute lift and J shift total ≤ 451. Each term in that reconstruction is multiplied by at most 2000 rounding or inverse rounding factors, including the rounding of a product. This follows by substituting old = new/(1+δ) + rounded_product at every update, with the opposite sign for additions. There are at most 640 updates, four additions, one shift and the terminal operation. The total change is bounded by (201+451)((1−2⁻⁵³)⁻²⁰⁰⁰−1) < 2·10⁻¹⁰ per entry. Subnormal additive errors below 2⁻¹⁰⁷⁴ per operation, even multiplied by a terminal root below 15, contribute less than 10⁻³⁰⁰. Decimal-to-binary shift rounding fits easily in the spare allowance. Using **2·10⁻⁹ per entry overall** gives spectral error ≤ 640·2·10⁻⁹ = 1.28·10⁻⁶ < 10⁻⁵. Therefore the target matrix before the 10⁻⁵ shift is strictly positive since the computed LLᵀ is positive semidefinite. The Jacobi iterations only choose T. No accuracy claim for them is required.

Consequently on each common subspace the full dyadic vertex form is at least 2.253 Ry per unit norm squared. Subtracting 0.047944223 Ry for the mesh and 0.000000009 Ry for the local potential leaves **2.205055768 Ry**, safely above 2.2037. Using the separately justified midpoint ball instead leaves at least 2.221037175 Ry. Neither calculation adds the 0.003 Schur margin to the infinite-space bound.

### Reproduction code

Save the two blocks as `prep.py` and `stand.cpp` in the working folder. The first writes `coeff` and `mesh`. Run with assertions enabled and use the success of all checks through the final summary. No project module or record is read. My final full C++ run took about 55 CPU seconds. With a single extra argument it only checks cells 0 and 136. With two arguments it runs the **diagnostic only** at those cells with variable c and two losses. The half-loss run supplies no lower bound.

```sh
python3 prep.py
g++ -O3 -std=c++17 -march=native -ffp-contract=off stand.cpp -o stand
./stand
```

```python
import io,zipfile,lzma,struct,math,itertools,hashlib,decimal
from decimal import Decimal as R
raw=open('experiments/diamond_gap/trial.xz','rb').read()
assert hashlib.sha256(raw).hexdigest()=='985ce3e1c31cb6953818f9ea8f7ea4280d3bc10d13de56546609d0ba586111a8'
z=zipfile.ZipFile(io.BytesIO(lzma.decompress(raw)))
def get(n):
    d=z.read(n+'.npy')
    return d[10+int.from_bytes(d[8:10],'little'):]
assert int.from_bytes(get('nq'),'little')==662
D={}
buf=get('s')
for i,r0 in enumerate(struct.iter_unpack('<qqq',get('stars'))):
    x=int.from_bytes(buf[i::509],'little')
    t=(x>>1)^-(x&1)
    for p in set(itertools.permutations(r0)):
        for e in itertools.product((1,-1),repeat=3):
            g=tuple(l*j for l,j in zip(p,e))
            y=sum(l for l,j in zip(p,e) if j==(-1)**(1+e.count(-1)))
            assert y%2==0
            val=t*(-1)**(y//2)
            assert D.setdefault(g,val)==val
assert len(D)==17932
decimal.getcontext().prec=60
pi=R('3.14159265358979323846264338327950288419716939937510582097494')
a=R('3.566810')/R('.529177210903')
u=2*pi/a
O=a**3/4
b=R('.30455321')
r=R('.34883045')
h=2*R('9.52284179')
U=2**40
sq=R(2).sqrt()
c=[R(1),sq/2,0,-sq/2,-1,-sq/2,0,sq/2]
def local(n):
 z=u*u*n; w=r*r*z
 return 2/O*(-w/2).exp()*(-16*pi/z+(2*pi)*(2*pi).sqrt()*r**3*(-R('8.51377110')+R('1.22843203')*(3-w)))
vs={}
t=0
for g,s in D.items():
 n=sum(x*x for x in g)
 x=2*c[sum(g)%8]*local(n)+8*pi*s/(2**56*O*u*u*n)
 vs[g]=round(x*U)
 t+=abs(x-R(vs[g])/U)+R(2)**-56
def layer(n):return 4*(2*R(n).sqrt()+1)**2*abs(local(n))
def ratio(n):return (-(r*u)**2/2).exp()*(1+R(1)/n)**2
tail=sum(layer(n) for n in range(663,2001))+layer(2001)/(1-ratio(2000))
print('tail',tail,'total',t+tail,'ratios',ratio(662),ratio(8000),'b',R(sum(map(abs,vs.values())))/U)
f=open('coeff','w')
print(round(u*u*U),len(vs),file=f)
for g,x in vs.items():print(*g,x,file=f)
for n in range(22001):
 y=(16*pi*pi.sqrt()*b**3/O).sqrt()*(-b*b*u*u*n/512).exp()
 print(round(y*U),round(y*sq/2*U),file=f)
f.close()
assert sum(map(abs,vs.values()))/U<33.803 and t+tail<R("9e-9")
cells=[]
for path in [[(2,2,2),(3,3,0),(4,2,0)],[(2,2,2),(4,1,1),(4,2,0)],[(4,0,0),(4,1,1),(4,2,0)]]:
 base=[(0,0,0)]+path
 for start in itertools.product(range(4),repeat=3):
  for perm in itertools.permutations(range(3)):
   seq=[list(start)]
   for i in perm:
    z=seq[-1][:];z[i]+=1;seq.append(z)
   if all(x>=y>=z for x,y,z in seq):
    cells.append([tuple(sum(t[i]*(base[i+1][j]-base[i][j]) for i in range(3)) for j in range(3)) for t in seq])
assert len(cells)==192
with open('mesh','w') as f:
 for t in cells:print(*sum(t,()),file=f)
print('max',max(sum((i-j)**2 for i,j in zip(x,y)) for t in cells for x in t for y in t))
print('points',len(set(sum(cells,[]))))
assert all(vs[tuple(-a for a in g)]==x for g,x in vs.items())
assert max(map(abs,vs.values()))<U

```

```cpp
#include<bits/stdc++.h>
using namespace std;
using K=array<double,3>; using G=array<int,3>; using V=vector<double>; using M=vector<V>;
double dot(const V&x,const V&y){double t=0; for(int i=0;i<x.size();i++)t+=x[i]*y[i];return t;}
void ax(V&x,double t,const V&y){for(int i=0;i<x.size();i++)x[i]+=t*y[i];}
M rot(M h){
 int n=h.size(); M R(n,V(n));for(int i=0;i<n;i++)R[i][i]=1;
 for(int t=0;t<40;t++){
 double big=0;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
 double d=h[i][j];if(abs(d)<1e-15)continue;big=max(big,abs(d));double v=(h[j][j]-h[i][i])/(2*d),u=copysign(1.,v)/(abs(v)+sqrt(1+v*v)),c=1/sqrt(1+u*u),s=c*u;
 auto turn=[&](double&x,double&y){double z=c*x-s*y;y=s*x+c*y;x=z;};
 for(int l=0;l<n;l++){turn(h[i][l],h[j][l]);turn(R[i][l],R[j][l]);}
 for(int l=0;l<n;l++)turn(h[l][i],h[l][j]);}
 if(!big)break;}
 for(int i=0;i<n;i++)R[i].push_back(h[i][i]);
 sort(R.begin(),R.end(),[](auto&x,auto&y){return x.back()<y.back();});return R;
}
vector<G> grid(int N){vector<G> g;for(int i=-20;i<=20;i++)for(int j=-20;j<=20;j++)for(int k=-20;k<=20;k++)if(!((i-j)&1)&&!((j-k)&1)&&i*i+j*j+k*k<=N)g.push_back({i,j,k});return g;}
using I=long long;using Z=__int128;
const double U=0x1p40,H=19.04568358;
I coef[101][101][101],rows[22001][2]; Z sqv[41][41][41];double u2;
int normi(G x,G k={}){int v=0;for(int i=0;i<3;i++){int t=x[i]*16+k[i];v+=t*t;}return v;}
G sub(G x,G y){for(int i=0;i<3;i++)x[i]-=y[i];return x;}
I val(G x){return coef[50+x[0]][50+x[1]][50+x[2]];}
Z& conv(G x){for(int i:x)assert(abs(i)<=20);return sqv[20+x[0]][20+x[1]][20+x[2]];}
void setup(){
 ifstream in("coeff");I d;int n;in>>d>>n;u2=d/U;vector<G> pts(n);
 for(auto&[x,y,z]:pts)in>>x>>y>>z>>coef[50+x][50+y][50+z];
 for(auto&x:rows)in>>x[0]>>x[1];assert(in);
 for(auto x:grid(400)){Z r=0;for(auto y:pts)r+=Z(val(y))*val(sub(x,y));conv(x)=r;}
 printf("sqv %.12g %.12g %.12g\n",double(conv({0,0,0}))/U/U,double(conv({1,-1,1}))/U/U,double(conv({2,2,2}))/U/U);
}
double piv=1e9,maxnorm=0;
bool reducepart(M&F,int lo,int hi){
 int n=F.size();
 for(int i=lo;i<hi;i++){
 if(!(F[i][i]>1e-6))return false;
 piv=min(piv,F[i][i]);
 double t=sqrt(F[i][i]);F[i][i]=t;
 for(int j=i+1;j<n;j++)F[j][i]/=t;
 for(int j=i+1;j<n;j++){
 double * __restrict__ dst=F[j].data();double x=dst[i];
 for(int k=i+1;k<=j;k++)dst[k]-=x*F[k][i];
 }}
 return true;
}
double gersh=0,maxq=0,minc=100,maxoff=0;
void verify(int id,vector<G>corn,double alpha,double s,bool match){
 vector<G> g;int l=0;vector<int>mins;int qmin=999999;
 for(int part:{0,1})for(auto x:grid(144)){
 int t=1000000;for(auto k:corn)t=min(t,normi(x,k));
 if(t*u2/256>=60){qmin=min(qmin,t);continue;}
 if((t*u2/256<15)!=part)continue;
 if(!part)l++;
 g.push_back(x);mins.push_back(t);}
 int n=g.size(),m=n-l;assert(n<=640&&qmin*u2/256>59.999999);
 vector<vector<I>> v(n,vector<I>(n));M E(n,V(n));
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)v[i][j]=val(sub(g[i],g[j]));
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
 Z e=conv(sub(g[i],g[j]));for(int k=0;k<n;k++)e-=Z(v[i][k])*v[j][k];
 E[i][j]=double(e)/U/U;assert(abs(E[i][j])<10);
 }
 vector<M> F,W;M mean(m,V(m));int which=0;double weak=1e6;
 for(auto k:corn){
 V C(n),S(n);int tab[]={2,1,0,-1,-2,-1,0,1};
 for(int i=0;i<n;i++){
 auto [x,y,z]=g[i];int a=(80+x+y+z)%8,t=normi(g[i],k);assert(t<=22000);
 auto p=[&](int j){return j?(j<0?-1.:1.)*rows[t][abs(j)==1]/U:0.;};
 C[i]=p(tab[a]);S[i]=p(tab[(a+6)%8]);assert(abs(C[i])<.2&&abs(S[i])<.2);
 }
 double aa=1-dot(C,C),bb=1-dot(S,S),ab=-dot(C,S);
 double qnorm=(aa+bb+sqrt((aa-bb)*(aa-bb)+4*ab*ab))/2;
 gersh=max(gersh,max(aa,bb)+abs(ab));maxq=max(maxq,qnorm);maxoff=max(maxoff,abs(ab));
 double c=qmin*u2/256-33.80243220755-alpha-H*(1/.03-1)*(qnorm+2.31e-7);
 minc=min(minc,c);
 assert(max(aa,bb)+abs(ab)<.01149);
 if(id==32)printf(" A %.10g B %.10g X %.10g",aa,bb,ab);
 if(id==136||id==0)printf(" v%d off %.9g norm %.9g c %.8g",int(W.size()),ab,qnorm,c);
 if(!match)c=16.8;
 M f(n,V(n));
 for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
 f[i][j]=v[i][j]/U-E[i][j]/c+.97*H*(C[i]*C[j]+S[i]*S[j]);
 if(i==j)f[i][j]+=(i<l?mins[i]:normi(g[i],k))*u2/256-alpha-.00001;
 }
 assert(reducepart(f,0,l));M w(m,V(m));
 for(int i=0;i<m;i++)for(int j=0;j<m;j++){w[i][j]=f[l+max(i,j)][l+min(i,j)];mean[i][j]+=w[i][j]*.25;}
 auto y=rot(w);if(y[4].back()<weak){weak=y[4].back();which=W.size();}
 F.push_back(move(f));W.push_back(w);
 }
 double best=-1e6;M T;int kind=-1;
 for(int a:{which,4}){
 M t=rot(a==4?mean:W[a]);t.resize(4);
 for(auto&x:t){x.pop_back();for(auto&y:x){y=round(y*sqrt(200.)*0x1p20)*0x1p-20;assert(abs(y)<15);}}
 double r=1e9;
 for(auto w:W){for(int i=0;i<m;i++)for(auto&x:t)ax(w[i],x[i]/2,x);r=min(r,rot(w)[0].back());}
 if(r>best){T=t;best=r;kind=a;}
 }
 printf("\n%d n%d J%d choice%d best%.10g ",id,n,m,kind,best);
 assert(T.size()==4);
 for(auto&f:F){
 for(int i=l;i<n;i++){
 for(int j=l;j<=i;j++)for(auto&x:T)f[i][j]+=x[i-l]*x[j-l]/2;
 f[i][i]-=s;}
 assert(reducepart(f,l,n));
 for(auto&x:f){double d=dot(x,x);assert(d<200);maxnorm=max(maxnorm,d);}
 printf("OK ");}
 puts("");fflush(stdout);
}
int main(int argc,char**argv){
 setup();ifstream in("mesh");
 for(int i=0;i<192;i++){
 vector<G>t(4);for(auto&[x,y,z]:t)in>>x>>y>>z;assert(in);
 if(argc>1&&i!=0&&i!=136)continue;
 if(argc>2)for(double loss:{.04794422289467,.023972111447335})verify(i,t,2.2037+loss+3.996e-9-.00001,0,true);
 else verify(i,t,2.253,.003,false);
 }
 printf("gersh %.12g ",gersh);printf("maxq %.12g minc %.12g off %.12g piv %.12g maxnorm %.12g\n",maxq,minc,maxoff,piv,maxnorm);
}

```
