# The gap route: narrow intervals for the helium crystals

*Status: sections 1 to 6 are paper proofs, to be read together with [`experiments/gaproute/`](../experiments/gaproute/), whose checker evaluates every number in them. The intervals are T10 of [`theorems.md`](theorems.md#10-the-gap-route-both-crystals-in-narrow-intervals); what they rest on, who read what, and what a hostile reading found is in [`experiments/gaproute/README.md`](../experiments/gaproute/README.md).*

This is a second way to enclose E(fcc) and E(hcp) of definition (C) in [`theorems.md`](theorems.md). Our older route compares a k-grid with the integral over the zone by analyticity in k. This one has no k-grid error: the trial frame is a polynomial in k, the zone integral of a polynomial is exact by Gauss quadrature, and a gap that holds at every k turns the residual of the frame into a lower bound.

**Where it comes from.** The route was found in a run that was given the definition (C) and none of our notes or programs. That run evaluated it in floating point. The statements below are its statements with the constants kept open, some steps changed so that rounding can be enclosed, and the proofs written out.

## 0. Notation

Λ, Λ\*, Ω, V_G, 𝓔, D(·,·) and the zone B are those of (C); ⨍ or ⟨·⟩ is the mean over k. N = n, the number of atoms: 1 for fcc, 2 for hcp. Energies are in Ry per primitive cell, electrons only. e_G is the normalised plane wave, so ⟨e_G, V e_G'⟩ = V_{G−G'}. For a density, f_G = ∫_cell f e^{−iG·x}. h_G = 8π/(Ω|G|²), and ‖f‖_h² = D(f,f) = Σ_{G≠0} h_G |f_G|². ‖·‖ is the operator norm, ‖·‖_F the Frobenius (Hilbert-Schmidt) norm.

Data chosen by the certificate, all exact dyadic numbers:

- *s*: real numbers s_G for 0 < |G| ≤ Q, with s_{−G} = s_G;
- 𝒰: r columns of real plane-wave coefficients on |G| ≤ K;
- c: for each wedge of the zone (section 4), an r × n matrix c(k) whose entries are polynomials in three cube coordinates. U(k) = 𝒰 c(k).

Chosen by the checker: real dyadic numbers v_G, 0 < |G| ≤ Q, with v_{−G} = v_G, near V_G + h_G s_G, and

    H(k) = |G+k|² δ_{GG'} + v_{G−G'}  on ℓ²(Λ*),        θ_G = V_G + h_G s_G − v_G  (all G ≠ 0),        τ ≥ Σ_{G≠0} |θ_G|.

For |G| > Q, s_G = v_G = 0 and θ_G = V_G. τ is finite because V_G falls like a Gaussian. At G = 0 we set v₀ = θ₀ = 0, as (C) sets V₀ = 0; no value is given to s₀.

**What is assumed of s and v.** Both are real and even in G. For V_G this holds because each crystal has an inversion centre at the origin. This is conjugate symmetry, x_{−G} = x̄_G, for real coefficients: it makes H(k) self-adjoint and s, v, θ real functions, and sections 1 to 3 use it. The symmetry of the crystal, v_{GT} = χ(G)v_G and s_{GT} = χ(G)s_G, is used in section 4 only. The checker tests both, for every G and every T, on s and on v, in integers that cannot wrap. **They are hypotheses of the theorems, not decoration:** with an s that breaks the second one, the numbers of section 3 need not bound E at all (the README has an example).

## 1. The energy identity

**Lemma 1.** For every state γ of finite kinetic energy

    𝓔(γ) = 2⟨Tr H γ_k⟩ − ½‖s‖_h² + ½‖ρ_γ − s‖_h² + ∫_cell θ ρ_γ,      |∫ θ ρ_γ| ≤ 2nτ.

*Proof.* Complete the square: ½D(ρ,ρ) = D(s,ρ) − ½D(s,s) + ½D(ρ−s,ρ−s), where D(s,ρ) = ∫ W ρ with W the function with Fourier coefficients h_G s_G. The potential terms add up to ∫(V+W)ρ = ∫ vρ + ∫ θρ, and ∫vρ = 2⟨Tr v γ_k⟩. Last, |θ(x)| ≤ τ, ρ ≥ 0 and ∫ρ = 2n. ∎

*The charge of s.* s_0 occurs nowhere: h has no G = 0 term, and θ₀ = 0. So the lemma holds for any s, with any charge, or none. A poor s costs width through ½‖ρ−s‖_h², never truth.

## 2. The block inequality

**Lemma 2.** Let H be self-adjoint, bounded below, with compact resolvent and levels λ₁ ≤ λ₂ ≤ …. Suppose λ_{n+1} ≥ β. Let Y have n orthonormal columns in the domain of H, with D := Y\*(β−H)Y positive definite. Then exactly n levels lie below β, and

    Σ_{i≤n} λ_i ≥ Tr Y*HY − Tr[ D⁻¹ Y*H(1−YY*)HY ].

*Proof.* Put A = β − H. By min-max, D > 0 on an n-dimensional space gives A at least n positive eigenvalues; λ_{n+1} ≥ β allows at most n. Call them a_i = β − λ_i, let Λ = diag(a₁…a_n), and let X be the n × n matrix of the components of Y along their eigenvectors. The other eigenvalues of A are ≤ 0, so

    0 < D = Y*AY ≤ X*ΛX,      Y*A²Y ≥ X*Λ²X.

The first makes X invertible and gives D⁻¹ ≥ (X\*ΛX)⁻¹. Therefore

    Tr D⁻¹Y*A²Y ≥ Tr D⁻¹X*Λ²X ≥ Tr (X*ΛX)⁻¹X*Λ²X = Tr X⁻¹Λ⁻¹(X*)⁻¹X*Λ²X = Tr Λ = nβ − Σλ_i.

Insert YY\* + (1−YY\*) between the two factors: Y\*A²Y = D² + Y\*A(1−YY\*)AY, and (1−YY\*)AY = −(1−YY\*)HY. So the left side is Tr D + Tr[D⁻¹Y\*H(1−YY\*)HY], with Tr D = nβ − Tr Y\*HY. ∎

For n = 1 this is Temple's inequality, λ₁ ≥ μ − (‖HY‖² − μ²)/(β − μ) with μ = Y\*HY.

**What is known.** For n > 1 the right side is the sum of the n right-definite Lehmann bounds with parameter β. Those bounds are β + 1/R with R the eigenvalues of the pencil (Y\*(H−β)Y, Y\*(H−β)²Y), as given for matrices by Beattie, *Variations of Ritz and Lehmann bounds*, arXiv:math/9805029, §2 (we read §§1–2), where the case of one vector is identified as Temple's inequality. The 1/R are the eigenvalues of −D⁻¹Y\*A²Y, so the sum is nβ − Tr D⁻¹Y\*A²Y. Grubišić, *On Temple-Kato like inequalities and applications*, arXiv:math/0511408 (we read §1), gives estimates for groups of Ritz values of positive definite operators by Schur complements. Cancès et al. (2020), *Guaranteed a posteriori bounds for eigenvalues and eigenvectors: multiplicities and clusters*, arXiv:2008.04140 (we read the abstract, §1 and the start of §2), bound the error of the sum of a cluster of eigenvalues, periodic Schrödinger operators in plane waves included. So Lemma 2 is a known kind of inequality; we claim nothing for it. We did not look for this combination with polynomial frames and exact zone integrals.

## 3. The two bounds

Write S = U\*U, F = S − 1, M = U\*HU, functions of k. Hypotheses, at **every** k of every wedge:

- **(H1)** λ_{n+1}(H(k)) ≥ β, with one number β > 0 for all k;
- **(H2)** ‖F‖ ≤ ε < 1;
- **(H3)** M ≤ −μ with μ > 0, and ‖M‖ ≤ m̄;
- **(H4)** the wedges with their weights represent the zone; v and s are real and even; and v_{GT} = χ(G)v_G, s_{GT} = χ(G)s_G for the matrices T and signs χ used for that (section 4).

Put δ = β + μ/(1+ε) and

    B₀ = 2⟨Tr[(1−F)M]⟩ − ½‖s‖_h²,     q = ⟨‖F‖_F²⟩,     R = ⟨‖HU − UM‖_F²⟩ = ⟨Tr U*H²U − Tr[(1−F)M²]⟩.

(U\*U = 1+F gives −2 Tr M² + Tr M(1+F)M for the terms with M.)

**Theorem A (lower end).** E(crystal) ≥ B₀ − 2m̄q/(1−ε) − 2R/(δ(1−ε)) − 2nτ.

*Proof.* Let γ be a state. By Lemma 1, 𝓔(γ) ≥ 2⟨Tr Hγ_k⟩ − ½‖s‖_h² − 2nτ. Let Y = U S^{−1/2}, possible by (H2). By (H3), Y\*HY = S^{−1/2}MS^{−1/2} ≤ −μS⁻¹ ≤ −μ/(1+ε), so D = β − Y\*HY ≥ δ > 0. The n Ritz values are negative, hence so are λ₁, …, λ_n, and λ_{n+1} ≥ β > 0. So 0 separates exactly n levels from the rest **at every k**, and for 0 ≤ γ_k ≤ 1, whatever its trace, Tr Hγ_k ≥ Σ_{i≤n} λ_i(k). (This is the "one μ for all k" that (C) asks for.) By Lemma 2 this is at least Tr Y\*HY − δ⁻¹‖(1−YY\*)HY‖_F².

For the second term, (1−YY\*)U = 0, so (1−YY\*)HY = (1−YY\*)(HU − UM)S^{−1/2}, whose square norm is at most ‖HU−UM‖_F²/(1−ε).

For the first, Tr Y\*HY = Tr S⁻¹M and S⁻¹ = 1 − F + F S⁻¹F, so it differs from Tr[(1−F)M] by Tr[F S⁻¹F M], which is at most m̄ Tr F S⁻¹F ≤ m̄‖F‖_F²/(1−ε) in absolute value. Take means, and the infimum over γ. ∎

**Theorem B (upper end).** Let σ be the density of 2⟨U(1−F)U\*⟩ after the symmetry average of section 4, and a ≥ ‖σ − s‖_h. Let c_K² = Σ_{0<|G|≤2K} h_G. Then

    E(crystal) ≤ B₀ + 2m̄q/(1−ε) + ½(a + 2c_K q)² + 2nτ.

*Proof.* The state is the projector P(k) = YY\* on each wedge, carried over the zone by the symmetries. It has trace n at every k. Its linear energy was estimated above. YY\* − U(1−F)U\* = U F S⁻¹F U\* is a positive operator with trace Tr F S⁻¹F S = ‖F‖_F², since S commutes with F. The coefficient at G of the density of 2X is twice the trace of X with a shift, so at most 2 Tr X for X ≥ 0. So ρ and σ, both without terms beyond |G| = 2K, differ by at most 2q in each coefficient, and by at most 2q c_K in ‖·‖_h. Lemma 1 finishes the proof. ∎

The upper end needs neither (H1) nor the sign in (H3).

## 4. Wedges and symmetry

**Lemma 3.** Let T be an integer matrix that preserves the metric, |GT| = |G| for G ∈ Λ\* in reduced coordinates, extended linearly to k. Let χ: Λ\* → {±1} be a homomorphism, and suppose v_{GT} = χ(G) v_G for all G. Then H(kT) is unitarily equivalent to H(k). If also s_{GT} = χ(G)s_G, and a state is carried from k to kT by this equivalence, the density coefficients of the image are ρ'_{GT} = χ(G)ρ_G.

*Proof.* Let (Wf)_{GT} = χ(G) f_G, unitary. The matrix of H(kT) at (GT, G'T) is |(G+k)T|² δ + v_{(G−G')T} = |G+k|² δ + χ(G)χ(G')v_{G−G'}, because χ(G−G') = χ(G)χ(G')^{−1}. That is the matrix of W H(k) W\*. For the density, ρ_G = 2Σ_{G'} γ_{G'+G,G'}, and the factors χ(G'+G)χ(G') = χ(G) come out of the sum. ∎

No property of the crystal is used beyond v_{GT} = χ(G)v_G and s_{GT} = χ(G)s_G, which the checker tests for the integers v_G and s_G, every G and every T. For fcc χ = 1 for the 48 matrices of the cube group. For hcp the point group has 24 elements; 12 have χ = 1 and 12 have χ(G) = (−1)^{g₃}, the factor of a glide or screw by half the height c. Reason: T maps the pair ±(⅓,⅔,¼) to itself, or to itself moved by (0,0,½), modulo integers.

For hcp there are stars, g₁−g₂ divisible by 3 and g₃ odd, where V_G = 0 because of the places of the atoms, but where no symmetry forbids a density: s_G and v_G are not 0 there. So the signs on a star are taken from χ, not from the structure factor. A star is set to 0 only if two operations with different signs map a vector to the same place.

By convexity nothing is lost, but we do not need that: the levels are equal by the lemma, and the trial state is *defined* on the other wedges by the lemma, so ⨍ over B is the weighted mean over the wedges, and the density is the mean over T of χ(G)σ_{GT}, with σ the mean over the wedges.

**Lemma 4 (fcc).** In units 2π/7.4 the zone is |x|,|y|,|z| ≤ 1, |x|+|y|+|z| ≤ 3/2. The part with x ≥ y ≥ z ≥ 0 is the union of the tetrahedra O L K W, O L U W, O X U W with X = (1,0,0), W = (1,½,0), L = (½,½,½), K = (¾,¾,0), U = (1,¼,¼). Their shares of the volume are 3/8, 3/8, 1/4.

*Proof.* The reciprocal lattice is body-centred, all n₁,n₂,n₃ even or all odd. The bisector planes of (±1,±1,±1) and (±2,0,0) give the inequalities. The body they bound has volume 4, the volume of a cell, so no other plane cuts it. The cube group maps the chamber x ≥ y ≥ z ≥ 0 to 48 chambers that fill space, so the wedge has volume 4/48 = 1/12. All vertices listed satisfy the inequalities of the wedge, which is convex. The volumes, |det|/6, are 1/32, 1/32, 1/48, with sum 1/12. Their interiors are disjoint. The linear form x − 2y + z vanishes at O, L, W and takes the values −¾, ¾, 1 at K, U, X, so it separates OLKW from the other two. The form −x + 2y + 2z vanishes at O, U, W and takes the values −1 and 3/2 at X and L, so it separates OXUW from OLUW. Disjoint interiors, inside the wedge, and the volume of the wedge: they fill it. ∎

**Lemma 5 (hcp).** The zone is a regular hexagon times [−π/c, π/c]. The hexagon is the union of 12 images of the triangle O, (½, 1/√12), (⅔, 0) in units 2π/a, under the group of the hexagon; the vertical reflection halves the height. So the prism over the triangle with height [0, π/c] represents the zone, with 24 images.

*Proof.* The hexagon is the Voronoi cell of the reciprocal plane lattice, with (½,1/√12) half of a shortest vector and (⅔,0) a corner. The mirror lines of the hexagon cut it into 12 such triangles. ∎

The checker recomputes the volumes: the sum over the wedges times the number of matrices T must equal one cell exactly, in rational numbers. That notices a wedge left out. It does not notice a wedge in the wrong place with the right volume, nor two that overlap by what is missing elsewhere. A separate program, [`wedges.py`](../experiments/gaproute/wedges.py), does, in integers and fractions. It tests that the matrices T are a group of integer matrices of determinant ±1 that preserve the metric, gives a separating form for every wedge and every image, moved by any reciprocal lattice vector, that could overlap, and tests that the volumes add up to one cell. Then the images fill the torus once (the proof is at the top of the file), and that is all the results use of Lemmas 4 and 5, which are a second proof. It reads the wedges and the matrices that the checker uses; the checker does not call it, a test does. That v and s have the symmetry is not its subject.

**Cube coordinates.** Tetrahedron O A B C: k = u[(1−v)A + v((1−w)B + wC)], with Jacobian proportional to 6u²v. Prism: k = u[(1−v)A + vB] + w(0,0,π/c), Jacobian 2u. k is of degree one in each of u, v, w.

## 5. The gap at every k

(H1) is proved for one wedge or for all of them at once, 𝒲 being a finite set of points whose convex hull contains them. For G ∈ Λ\* let x_G = |G|² + 2 min_{k∈𝒲} G·k. Then |G+k|² ≥ x_G + |k|² ≥ x_G on the hull, as G·k is linear in k. Let b = Σ_{G≠0}|v_G|, so ‖v‖ ≤ b and the same for each diagonal block.

Partition Λ\* = J ∪ I ∪ Q with x_G ≥ X_Q for G ∈ Q; P = J ∪ I is finite. Let c_Q = X_Q − b − β > 0. Let T be a real matrix with n columns on J.

**Lemma 6.** Put E = (v²)_{PP} − v_{PP}² (v² is the convolution square), and

    A = diag(x_G − β)_I + v_II − E_II/c_Q,      B = v_IJ − E_IJ/c_Q.

Suppose A ≥ a > 0. Let X be any real matrix of the shape of B, and

    W(k) = diag(|G+k|² − β)_J + v_JJ − E_JJ/c_Q + ½TT* − [X*B + B*X − X*AX] − ‖B − AX‖_F²/a.

If W(k) ≥ 0 at a point k of the hull, then λ_{n+1}(H(k)) ≥ β.

*Proof.* On the subspace {f: T\*f_J = 0}, of codimension at most n, we show ⟨f,(H−β)f⟩ ≥ 0; then min-max gives the claim. Add ½TT\*, which vanishes there. The block QQ of H − β is at least c_Q, so minimising over f_Q leaves on P at least the form H_PP − β − v_PQ v_QP/c_Q, and v_PQ v_QP = E. On I replace |G+k|² by the smaller x_G. Minimising over f_I leaves on J the form with − B\*A⁻¹B. With A⁻¹B = X + A⁻¹(B−AX) one has B\*A⁻¹B = X\*B + B\*X − X\*AX + (B−AX)\*A⁻¹(B−AX), and the last term is ≤ ‖B−AX‖_F²/a. ∎

**From points to all k.** W(k) = W(0) + diag(2G·k) + |k|². If k = Σ t_i k_i is a convex combination, then W(k) = Σ t_i W(k_i) − Σ t_i|k_i − k|². The last sum is ½Σ t_i t_j|k_i−k_j|², at most ½ℓ²(1 − 1/p) for p points at distances ≤ ℓ. So W(k_i) ≥ loss for all points of a mesh gives W ≥ 0 on its cells.

*The mesh.* Write the tetrahedron V₀V₁V₂V₃ as V₀ + x₁E₁ + x₂E₂ + x₃E₃ with E_i = V_i − V_{i−1} and 1 ≥ x₁ ≥ x₂ ≥ x₃ ≥ 0. The planes x_i ∈ ℤ/m and x_i − x_j ∈ ℤ/m cut it into tetrahedra with vertices at the points x ∈ (ℤ/m)³, all edges being (1/m)Σ_{i∈S}E_i for a nonempty S ⊂ {1,2,3} (Freudenthal's subdivision). So the loss is (3/8) max_S|Σ_{i∈S}E_i|²/m². For the prism, a triangle in the same way and m_z equal parts of the height: the variances add, and the loss is (1/3)max_S|Σ_{S}E_i|²/m² + (π/(2cm_z))².

On our cells, which have right angles, 1/4 is enough in place of 3/8 and 1/3: [proof and exact test](gap-route-mesh-loss.md). The programs use the larger constants.

## 6. What is evaluated, and where rounding enters

On a wedge, U, S and M are polynomials in the cube coordinates, and so are the integrands of B₀, q and R and of the matrix ⟨c(1−F)c\*⟩ behind σ. Only these are integrated by quadrature. The projector YY\*, S⁻¹ and the levels of H are not polynomials in k; they are bounded in section 3 and never integrated. If c has degrees (m₁,m₂,m₃), then S has 2m, M has 2m+2, and the integrands of B₀, q and R at most 6m+4 in each variable. With the Jacobian this is at most 6m+6, and Gauss quadrature with 3m+4 points, exact to degree 6m+7, gives the integrals over the wedge, not approximations of them.

**(H2), (H3).** The Chebyshev coefficients of S and M in the cube coordinates come from their values at 2m+3 Chebyshev points. ε = Σ‖F_j‖_F and m̄ = Σ‖M_j‖_F over the coefficients. For the sign of M, write each cube coordinate as (1+cos φ)/2 and take a grid of steps π/L in the three angles. For a fixed unit vector z, z\*M z is a trigonometric polynomial, whose second derivative in φ_i is at most L_i = Σ_j j_i²‖M_j‖_F. A function differs from its multilinear interpolant on a cell with sides h by at most (h²/8)ΣL_i, so M ≤ max over the grid + (π/L)²(ΣL_i)/8.

**The k-dependence.** (HU)(k) = [𝒰₀ + Σ_a z_a(k) g_a𝒰 + |k|²𝒰] c(k), with 𝒰₀ = |G|²𝒰 + v∗𝒰, g_a the integer coordinates of G, and z_a(k) such that 2k·G = Σ g_a z_a(k). So everything at any k follows from the Gram matrices of the columns 𝒰, g_a𝒰, 𝒰₀. v∗𝒰 is needed on **all** of |G| ≤ K+Q: the part outside |G| ≤ K is a piece of the residual.

| step | how | rounding error |
|---|---|---|
| v_G from V_G + h_G s_G | balls; rounded to 2⁻⁵⁶; one value per star, copied with χ | in τ: number of G times 2⁻⁵⁷, about 1e−12, plus the tail of V beyond Q, about 2e−11 |
| symmetry of v, s | Python integers, each value against the one value of its star | none |
| v∗𝒰, v∗v, b∗b | product of two packed integers (Kronecker substitution); the slots are wide enough by Cauchy-Schwarz, which is tested | none in the product. v∗v is kept exactly. Of v∗𝒰 and b∗b rounded values are kept: next row but one, and "The density" |
| columns 𝒰 | integers times 2^{e_j}·2⁻³⁴, e_j ≥ 0 chosen for each column (fewer bits where the state uses it less) | none: these rounded numbers are 𝒰 |
| v∗𝒰 rounded to 2⁻⁵⁸ | ball of radius ω = 2⁻⁵⁹√(number of G) in ℓ² for each column | about 2e−15 in each Gram entry with v∗𝒰, 1e−14 in R |
| Gram matrices | integers, in 21-bit pieces multiplied as binary64 matrices | none, by the bound below |
| κ = \|G\|²/integer, π, square roots, cosines | balls, 128 bits or more | below 1e−30 |
| Gauss nodes and weights, polynomials | balls | below 1e−25 |
| R = Tr U\*H²U − Tr[(1−F)M²] | difference of terms of order 1 in balls | radius from ω only; must be far below R |
| A ≥ a, W ≥ loss | approximate Cholesky factor L from any source, then A − a − LL\* in balls, whose norm must be below what is claimed | included |
| X in Lemma 6 | any numbers | none: the lemma holds for every X |
| σ | ⟨c(1−F)c\*⟩ ≈ ZZ\*, b ≈ 𝒰Z in integers, from any source | "The density" |

**The Gram matrices.** The entries are cut into signed pieces of size at most 2²⁰, and an inner product is summed in parts of at most 2¹³ terms. Every product of two pieces is an integer of size at most 2⁴⁰, and every partial sum of at most 2¹³ of them, in any order, is an integer of size at most 2⁴⁰·2¹³ = 2⁵³. Such integers are binary64 numbers, so no addition and no multiplication rounds, with fused operations or without. **This bound is the proof**, for a library that computes a matrix product by ordinary binary64 products and sums; one that uses another scheme (Strassen's, say) is not covered. The results are compared afterwards modulo 2⁶⁴ with a product by a random vector. That is a safeguard, not part of the proof: an error in an entry that is divisible by a high power of 2 is missed with a chance far above 2⁻⁶⁴ (one of 2⁶³ with chance ½).

**The density.** Let C = ⟨c(1−F)c\*⟩, Z a dyadic matrix (multiples of 2⁻⁶²) with C ≈ ZZ\*, and b a matrix of multiples of 2⁻⁴⁴ near 𝒰Z, b = 𝒰Z + e. A floating-point product proposes b; ‖e‖_F² is then computed from the exact integers 𝒰Z, so nothing is assumed about how b was found. The coefficients of the density of 2bb\* are exact integers. They differ from those of σ by at most

    η = 2‖𝒰‖²·√r‖C − ZZ*‖_F + 2(2‖b‖_F‖e‖_F + ‖e‖_F²)

each, because a shift has norm one and the trace norm of an r × r matrix is at most √r times its Frobenius norm. The products b∗b are kept rounded to 2⁻⁵⁶, one rounding for each column of b, so 2·(number of columns)·2⁻⁵⁷ is added to η. This changes ‖·‖_h by at most c_K η.

**The tail.** For |G| > Q sums of |V_G| are taken over all lattice points up to a second radius, and beyond it by the number of lattice points in shells, at most the volume of the shell widened by the diameter of a cell, divided by the volume of a cell. The shells are r+j ≤ |G| < r+j+1, j = 0, 1, …, with r ≥ 45. The bound of a shell is (number of points with |G| < r+j+1) × (largest |V_G|), where the exponential is taken at the inner and the polynomial at the outer radius. From one shell to the next the exponential falls by e^{−(2r+1)·0.02} ≤ e^{−1.82} < 0.17 and the other factors grow by less than (47/46)³(47/46)² < 1.12 (the term 1/|G|² falls), so the ratio is below ½ and the sum over all shells is at most twice the first.

**A second program for V_G, h_G and the tail.** An error in these passes the checker unseen. A program written from (C) without our code agrees with ours at every G that the two certificates use, and a sum up to |G| about 64 is below our bound of the tail, by 5e-11 of it or less [tested; [`experiments/gaproute_operator`](../experiments/gaproute_operator/README.md)]. Both start from the same text of (C) and the same two crystal settings, so an error there is not covered.

**A second program for the later rows.** The same risk is in the formulas that use these numbers. Another program, written from the definitions without our code, agrees with `check.py` on three small random inputs per crystal: S, M and N at points, the three integrals over each wedge and the zone, B₀, the symmetry with its signs, the density, a and c_K, the sets and blocks of section 5, W(k) at a few k, and the loss of the mesh, which is 1.2 to 1.5 times the exact maximum [tested; [`experiments/gaproute_steps`](../experiments/gaproute_steps/README.md)]. The wedges and the formula of W were given to it, so it does not cover an error there. The wedges are certified apart from it, by `wedges.py` (section 4). For the formula of W there is a test of our own on small matrices, against the operator: in exact fractions W is the minimum over f_I and f_Q where every estimate of Lemma 6 is an equality, and is never above it otherwise [tested; [`tests/test_gaproute_lemma6.py`](../tests/test_gaproute_lemma6.py)]. For the last step from these numbers to the two ends there is another: on chosen numbers, three sets per crystal, the ends of `check.py` agree with Theorems A and B in exact fractions [tested; [`tests/test_gaproute_ends.py`](../tests/test_gaproute_ends.py)]. Not covered by any of these are the proofs of the lemmas and theorems, and the sizes of the certificates.
