# The gap route beyond helium: more bands, nonlocal potentials

*Status: the propositions and lemmas are paper proofs. They were read a second time by one of us and by a model of another family; both had these proofs in hand, so neither reading is an independent derivation. The points they raised are corrected here. Lemma 7 was added after that. A model of another family then read it, with Lemma 6', without help from us ([reading](../experiments/gaproute_general/reading.md)). It found the proof of Lemma 7 sound, some hypotheses missing and two sentences about C₂ wrong. These are corrected here; the corrected text has not been read again. Lemmas 6' and 7 as they stand here are in Lean, except for the step to λ_{n+1} by min-max ([what is covered](lean.md#lemmas-6-and-7-a-nonlocal-potential)). The numbers for the crystals of section 4 are computed in floats or estimated, and none is a bound. For argon, C₂ and e are proved in [`gap-route-projectors.md`](gap-route-projectors.md).*

**Answer.** More bands cost nothing in the proof. A nonlocal potential needs two repairs and two bounds, e and C₂ (section 3). For fcc argon both are proved in [`gap-route-projectors.md`](gap-route-projectors.md); for other crystals they are not. When this was written, fcc argon was estimated at 5 CPU h. Since then it has been done, for the model of section 4: an interval of width at most 9.934e-9 Ry per cell in 1.78 CPU h, and a gap of at least 0.1304288 Ry for the operator of the trial density, not for a self-consistent minimiser ([T11](theorems.md#11-fcc-argon-by-the-gap-route), [`gaproute_bands`](../experiments/gaproute_bands/README.md)). The route stops at crystals with no indirect gap in this model, silicon for one.

| extension | what holds | what breaks | repair | cost |
|---|---|---|---|---|
| n bands, local V | Theorems A and B, all lemmas (proved) | level 0 as separator; programs that mix bands and atoms | one level ν for all k (Prop. 1, proved) | n·r² per Gauss point; H2 cell: 0.3 CPU h (estimated) |
| small gap g | everything, if g > 0 is indirect | nothing in the proof | smaller residual term (Prop. 2, proved) | width ∝ 1/g, mesh ∝ g^(−3/2), degrees ∝ 1/d_g in a two-band model (estimated) |
| separable V_nl | Theorems A and B, Lemmas 1 to 3, l = 1 too (proved) | exact quadrature | Taylor polynomials in k, shift 2ne (Prop. 3, proved); e ≤ 5.83·10⁻¹⁰ Ry for argon at d = 8, K_p = 27 ([proved](gap-route-projectors.md)); diamond: floats | about × 2.5 per Gauss point (estimated) |
| | | W(k) affine plus \|k\|²; Lemma 6 has no coupling through V_nl | raised threshold α and split blocks (Lemmas 6' and 7, proved); C₂ = 1.9124496 for argon, every k ([proved](gap-route-projectors.md)); diamond: floats | mesh loss × (1 + C₂/2), about 2 |

The model is definition (C) of [`theorems.md`](theorems.md), reduced Hartree-Fock without exchange and correlation, with projectors added where stated: nothing here is a statement about a real crystal. We read sections 0 to 6 of [`gap-route.md`](gap-route.md) again for this and found no error. Notation is from there.

## 1. More bands, local potential

Let n be the number of occupied bands, so 2n electrons per cell, and ν a real number. Put H_ν = H − ν, M_ν = U\*HU − νS. Hypotheses, at every k:

- **(H1ν)** λ_{n+1}(H(k)) ≥ ν + β with β > 0; **(H3ν)** M_ν ≤ −μ with μ > 0, and ‖M_ν‖ ≤ m̄; (H2), (H4) as before.

**Proposition 1 (proved).** With δ = β + μ/(1+ε), B₀ = 2νn + 2⟨Tr[(1−F)M_ν]⟩ − ½‖s‖_h² and R = ⟨‖HU − UX‖_F²⟩ for any matrix polynomial X(k), Theorems A and B hold as they stand. The number of electrons 2n need not be related to the number of atoms.

*Proof.* A state has ⟨Tr γ_k⟩ = n, so ⟨Tr Hγ_k⟩ = νn + ⟨Tr H_νγ_k⟩. Lemma 1 never uses the levels. Lemma 2 applied to H_ν with β asks for D = β − Y\*H_νY > 0, and Y\*H_νY = S^{−1/2}M_νS^{−1/2} ≤ −μS⁻¹ ≤ −μ/(1+ε). Now 0 separates exactly n levels of H_ν(k) from the rest at every k, so Tr H_νγ_k ≥ Σ_{i≤n}(λ_i − ν) for every 0 ≤ γ_k ≤ 1. Since (1−YY\*)U = 0, also (1−YY\*)HY = (1−YY\*)(HU − UX)S^{−1/2} for any X; Theorem A had X = M. The rest is unchanged. ∎

*Known from:* convexity with a residual over a gap is in Bordignon et al. (2025), arXiv:2409.11769, and one level for all orbitals with a cut series for S⁻¹ is in Mauri and Galli (1994), arXiv:cond-mat/9404089; see [the prior-art note](prior-art-gap-route.md#2-where-each-ingredient-is-known-from).

*This proof needs one number ν.* With ν(k) the first step gives ⟨ν(k) Tr γ_k⟩, and Tr γ_k may differ from n at single k. So it needs an indirect gap, not only a direct one, and a crystal without one stops here. In helium ν = 0 works by luck: v has mean 0, which is no natural zero. In diamond and argon the top occupied level is positive (section 4), so ν is needed. In section 5 of the old note, replace β by ν + β; b does not contain the constant.

**What counts bands, what depends on the sites.** Bands: the mean trace of a state, the shapes of the frame and of S, F, M and D, the terms 2νn, 2nτ and 2ne, the columns of T, and the codimension in Lemma 6, which is at most n. Sites: the structure factors in V and with them its tail, the signs and translations of the symmetry, and the copies of the projectors, one set per atom. In `check.py` bands and atoms are mixed: `2*cr.atoms*tau`, the shape of the frame, a closed formula for the eigenvalues of 2 × 2 matrices, and T built from the places of the atoms. These need code, not proof.

**Larger cells.** If one crystal is described by a cell repeated several times, with the same accuracy per band, then B₀, q, R and 2nτ grow in proportion to the cell and nothing is lost per atom. This is an observation about that case; the hypotheses do not say how q and R of two different crystals compare. ε and m̄ are sums of Frobenius norms of Chebyshev coefficients, at most √n times the sums of the operator norms of the same coefficients. How far those sums lie above the largest ‖F(k)‖ and ‖M_ν(k)‖ is another matter, which √n does not bound. m̄ only multiplies q; ε enters 1 − ε and δ. The term with c_K is quadratic in q.

One δ for all bands is wasteful, because the residual of a deep band is divided by the distance from the *top* band:

**Proposition 2 (proved).** Put Δ(k) = βS − M_ν and G(k) = (HU−UX)\*(HU−UX). In Theorem A the residual term 2R/(δ(1−ε)) may be replaced by 2⟨Tr Δ⁻¹G⟩; the terms 2m̄q/(1−ε) and 2nτ stay. If 0 < d ≤ Δ(k) ≤ d' for all k, then 2⟨Tr Δ⁻¹G⟩ ≤ 2⟨Tr[(d + d' − Δ)G]⟩/(dd'), and if X and H are polynomials in k this is the integral of a polynomial.

*Proof.* D = S^{−1/2}ΔS^{−1/2}, and the residual of Y is (1−YY\*)(HU−UX)S^{−1/2}. So the residual term of Lemma 2 is 2⟨Tr S^{1/2}Δ⁻¹S^{1/2}·S^{−1/2}G'S^{−1/2}⟩ = 2⟨Tr Δ⁻¹G'⟩ with 0 ≤ G' ≤ G. For x in [d, d'], (x−d)(d'−x) ≥ 0 gives 1/x ≤ (d + d' − x)/(dd'). ∎

*What it gains.* The new term lies between 2R/d' and 2R/d. As Δ ≥ δS ≥ δ(1−ε), d = δ(1−ε) is allowed, and then it is never above the old term and below it by a factor of at most d'/(δ(1−ε)). It comes near that factor only if R sits in deep bands.

## 2. The gap

Let g be the indirect gap and d_g the smallest direct gap of H. The scalings are estimates; the inequalities behind them are proved.

- **Width.** 2R/(δ(1−ε)) with δ ≤ g: at fixed R this bound grows like 1/g. (β ≤ inf λ_{n+1} − ν, and by min-max sup λ_n − ν ≤ −μ/(1+ε); equality is possible.) In the certificates β is far below λ_{n+1} and still δ ≈ 0.13 Ry. For the crystals below we take δ = g/2.
- **Mesh.** The loss ½(1−1/p)ℓ² must fit into the part of g that β leaves free. With this way of bounding the loss ℓ ∝ √g, and the number of points grows like g^{−3/2}. This is small: section 4 counts 6 to 126 points. (A rule of thumb. What the loss has to fit into is the margin of Lemma 7, with one subspace for all vertices of a cell; the gap g alone does not give it.)
- **Degrees.** This is where we expect a small gap to cost. In the two-band model with levels ±√((g/2)² + (pκ)²) the branch point is at κ = ig/(2p), so the degree for a given R grows like ln(1/R)/g. For a crystal we expect the same with d_g in place of g; that is an expectation from the model, not a theorem. The quadrature has (3m+4)³ points, so its cost would then grow like d_g^{−3}.

## 3. Nonlocal potential

Now H(k) = |G+k|² + v + V_nl(k), V_nl(k) = P(k)hP(k)\*, where P has one column per projector and atom, entries p_i(G+k) times e^{−iG·r_a} for the atom at r_a, and h is a real symmetric matrix that may be indefinite. (H4) now asks for the symmetry of V_nl as well.

**Domain.** v is a bounded self-adjoint operator that does not depend on k; so is V_nl(k) at each k. Let 𝒟 = {f : Σ_G(1+|G|²)|f_G|² < ∞}. It is the same for all k, because |G+k|² ≤ 2|G|² + 2|k|² and conversely. The form ⟨f,H(k)f⟩ := Σ|G+k|²|f_G|² + ⟨f,vf⟩ + ⟨f,V_nl(k)f⟩ is closed on 𝒟 and bounded below, and H(k) has compact resolvent. Expectations of H below are values of this form at f ∈ 𝒟, and a number next to an operator stands for that multiple of the identity.

**What survives (proved).** V_nl(k) is bounded, of finite rank, and its energy 2⟨Tr V_nlγ_k⟩ is linear in γ. So Lemma 1 (the square completes in ρ alone), Lemma 2, Proposition 1, Theorems A and B and the first bound of Proposition 2 hold with H the full operator, V_nl exact. What is lost is that the integrands are polynomials.

**Symmetry (proved under these hypotheses).** Let h be diagonal in the site and in m and independent of m, and let T, |GT| = |G|, permute equal atoms up to one translation t: (GT)·r_a = G·(r_{π(a)} + t) modulo 2π for all G and a. For an orthogonal T, Σ_m Y_lm(qT)Y_lm(q'T) = Σ_m Y_lm(q)Y_lm(q'); for l = 1 this is qT·q'T = q·q'. The radial parts depend on |q| only. So

    V_nl(kT)_{GT,G'T} = χ(G) χ̄(G') V_nl(k)_{GG'},      χ(G) = e^{−iG·t},

and Lemma 3 holds with this phase. χ is a sign for all G exactly if 2t is a lattice vector, and it must be the χ used for v and s. On a star where v and s vanish they do not show which χ is meant; t does. In fcc argon there is one atom, at the origin, so t = 0 and χ = 1, and in the GTH table h does not depend on m: the hypotheses hold. The *single* l = 1 columns are mixed by T; only their sum over m is symmetric, which is all that is used.

**What breaks 1: exact quadrature.** p_i(G+k) is a Gaussian times a polynomial, so neither M nor HU is a polynomial in k.

**Proposition 3 (proved).** Let Ṽ(k) be self-adjoint with ‖V_nl(k) − Ṽ(k)‖ ≤ e at every k (norms of operators on ℓ²), 𝓔̃ and Ẽ the functional and its infimum with Ṽ, and H̃ = H − V_nl + Ṽ. Then |E − Ẽ| ≤ 2ne, and λ_{n+1}(H̃) ≥ λ_{n+1}(H) − e.

*Proof.* |Tr(V_nl − Ṽ)γ_k| ≤ e Tr γ_k, whose mean is ne; the spin factor is 2. Take infima. The second part is Weyl's inequality. ∎

So (H1ν) for H̃ follows from λ_{n+1}(H) ≥ ν + β + e, which is what the mesh has to show with the exact H: β' = ν + β + e in Lemmas 6' and 7 is enough. The polynomial does not enter there.

*The polynomial.* On each wedge take P̃ = the Taylor polynomial of total degree d of p_i(G+k) at one point of the wedge, for |G| ≤ K_p, and 0 beyond. Ṽ = P̃hP̃\*. On the other wedges it is defined by symmetry; that it jumps between wedges is harmless, as nothing asks for continuity in k. With B ≥ ‖P(k)‖ and e_P ≥ ‖P(k) − P̃(k)‖ for all k of the wedge, e := ‖h‖(2Be_P + e_P²) will do.

*How e_P is to be found.* p_i is entire. On the complex line through the centre and k, Cauchy's estimate bounds the error of one entry by its largest modulus on a circle of radius R₀ times (r/R₀)^{d+1}/(1 − r/R₀), r < R₀ being the distance to k. The root of the sum of squares over rows |G| ≤ K_p and columns bounds the operator norm; the rows beyond K_p are summed by shells, as the tail of V is. This is one way, and we did not carry it out. The projector note bounds e for argon by another: Theorem 2 of [`gap-route-projectors.md`](gap-route-projectors.md) uses Taylor's remainder under the integral over x, and Poisson's formula for the sum over G.

*Degrees.* These are for each cube coordinate, with d ≥ 1. HU has degree at most m + 2d, M has 2m + 2d (m + 2 and 2m + 2 without projectors), and M needs 2m+2d+1 Chebyshev points, more than the old 2m+3. Take X of degree at most 2m + 2 in R (Proposition 1 allows any X). Then the integrands of B₀, q and R have degree at most max(6m+4, 2m+4d). For d ≤ m + 1 this is the old 6m + 4 and the old Gauss points do; otherwise m+2d+2 points do. The integrand of Proposition 2 has higher degree: (2m+b) + 2m + 2max(b,x), with b = max(2,2d) and x the degree of X. For x = 2m + 2 and d ≤ m + 1 that is 8m+2d+4, which with the Jacobian takes 4m+d+4 points in place of 3m+4. The estimates of section 4 do not use Proposition 2.

*Tail beyond Q.* Unchanged for v. For V_nl it is part of e.

**What breaks 2: the step from mesh points to all k.** In general W(k) is no longer affine plus |k|². (If P does not depend on k it still is, and C₂ = 0.) The polynomial is not needed here; curvature is enough.

**Lemma 6' (proved).** Let 𝒯 be a fixed subspace of codimension at most n, C₂ ≥ 0, and suppose that for every f ∈ 𝒯 ∩ 𝒟 the function ⟨f,V_nl(·)f⟩ is continuous on the cell and d²/dt² ⟨f, V_nl(k+tξ)f⟩ ≤ C₂|f|², |ξ| = 1, inside every segment of it. Let the cell be the convex hull of k_1, …, k_p and L ≥ Σt_i|k_i−k|² for every k = Σt_ik_i in it. If ⟨f,H(k_i)f⟩ ≥ (β' + (1 + C₂/2)L)|f|² for f ∈ 𝒯 ∩ 𝒟 and every i, then λ_{n+1}(H(k)) ≥ β' on the cell.

*Proof.* Let φ(k) = ⟨f,V_nl(k)f⟩ and ψ(k) = φ(k) − ½C₂|k|²|f|². ψ is concave inside every segment of the cell and, being continuous, up to its ends. So ψ(k) ≥ Σt_iψ(k_i), and since Σt_i|k_i|² − |k|² = Σt_i|k_i−k|² this is φ(k) ≥ Σt_iφ(k_i) − ½C₂L|f|². For the kinetic term Σt_i|G+k_i|² − |G+k|² = Σt_i|k_i−k|² exactly, and v does not depend on k. So ⟨f,H(k)f⟩ ≥ β'|f|² on 𝒯 ∩ 𝒟. If λ_{n+1}(H(k)) < β', the span of n + 1 lowest eigenvectors lies in 𝒟 and contains some f ≠ 0 of 𝒯, as 𝒯 has codimension at most n; for it the form is below β'|f|², a contradiction. ∎

*Known from:* gaps for all k from finitely many were proved by Hoang, Plum and Wieners (2009) in 2D and by Wang and Yang (2026), arXiv:2612.27284, in 3D with projectors; Itin (2026), arXiv:2611.32789, tests the corners of cubes with concavity and a Schur complement, in floats, which is near to Lemmas 6 and 7 ([compared step by step](reading-itin-2026.md)).

*Which C₂.* The bound on the second derivative is needed for f ∈ 𝒯 ∩ 𝒟, with all components of f, also those on I and Q; a bound for f on J alone is not enough. One may take C₂ equal to a uniform upper bound on ‖h‖(2‖P''‖‖P‖ + 2‖P'‖²) over the cell. This is one choice. A certificate need not bound these lattice sums: any proved bound on the second derivative will do. For argon the formula gives 22.41, which is 11.7 times too weak. Use Theorem 1 of the [projector note](gap-route-projectors.md#2-the-curvature) instead: **C₂ = 1.9124496**, proved for every k, every direction and every f.

**From blocks to the form.** Lemma 6' asks for a bound of the *form* on one subspace. Lemma 6 gives it from finite blocks, but without V_nl, which couples 𝒫 = J ∪ I to Q and enters the blocks of I. Notation of Lemma 6, with 𝒫 for its P: J, I and Q are disjoint and together contain every G, and 𝒫 = J ∪ I is finite, so Q is infinite; x_G ≤ |G+k_i|² at all vertices, x_G ≥ X_Q on Q, b ≥ ‖v_QQ‖. Write h = h₊ − h₋ with h₊, h₋ ≥ 0 and V± = P(k_i)h±P(k_i)\*. For numbers 0 < η < 1 and ζ > 0 put

    Z = (1−η)(V₊)_𝒫𝒫 − (1+ζ)(V₋)_𝒫𝒫,      r = (1/η − 1)‖(V₊)_QQ‖ + (1 + 1/ζ)‖(V₋)_QQ‖.

**Lemma 7 (proved).** Let α = β' + (1 + C₂/2)L, with L and C₂ ≥ 0 as in Lemma 6', for 𝒯 = {f : T\*f_J = 0}. For one cell fix J, I, Q and one real matrix T with n columns on J; its rank may be smaller than n. At each vertex k_i let c = X_Q − b − α − r > 0, E = (v²)_𝒫𝒫 − v_𝒫𝒫², and

    A = diag(x_G − α)_I + v_II + Z_II − E_II/c ≥ a > 0,      B = v_IJ + Z_IJ − E_IJ/c,
    W = diag(|G+k_i|² − α)_J + v_JJ + Z_JJ − E_JJ/c + ½TT* − [X*B + B*X − X*AX] − ‖B − AX‖_F²/a

for any matrix X. If W ≥ 0 at every vertex, then λ_{n+1}(H(k)) ≥ β' on the whole cell.

*Proof.* Let f ∈ 𝒟 with T\*f_J = 0, a subspace of codimension at most n, the same at every vertex. Write f = u + w, u on 𝒫 and w on Q. (1) From |√η x + y/√η|² ≥ 0 with x = V₊^{1/2}u, y = V₊^{1/2}w: ⟨f,V₊f⟩ ≥ (1−η)⟨u,V₊u⟩ − (1/η−1)⟨w,V₊w⟩. From |√ζ x − y/√ζ|² ≥ 0 with V₋: ⟨f,V₋f⟩ ≤ (1+ζ)⟨u,V₋u⟩ + (1+1/ζ)⟨w,V₋w⟩. Together ⟨f,V_nl f⟩ ≥ ⟨u,Zu⟩ − r|w|². (2) So ⟨f,(H(k_i)−α)f⟩ ≥ ⟨u,(|G+k_i|² + v_𝒫𝒫 + Z − α)u⟩ + 2 Re⟨w,v_Q𝒫u⟩ + c|w|². The only coupling left is v. Completing the square, 2 Re⟨w,v_Q𝒫u⟩ + c|w|² = c|w + v_Q𝒫u/c|² − |v_Q𝒫u|²/c ≥ −⟨u,Eu⟩/c. This holds for every w, on the infinite Q too: v_Q𝒫u is in ℓ² as v is bounded, and it need not be in 𝒟, because no minimiser is used. (3) On I replace |G+k_i|² by x_G and minimise over u_I as in Lemma 6: the form on J is at least W − ½TT\*, and ½TT\* vanishes on f_J. So ⟨f,H(k_i)f⟩ ≥ α|f|² for these f at every vertex, and Lemma 6' gives the claim. ∎

- *α stands everywhere,* in c too. "W(k_i) ≥ loss" with the unraised β', which was enough in Lemma 6 because there A and B did not depend on k, is not enough here. A margin of the Schur complement is not the same margin of the form: [[2,1],[1,1]] has Schur complement 2 − 1 = 1 and lowest eigenvalue 0.38. This example shows that the margins differ, not yet that a false β' would pass. The reading has a family of four waves that shows it. There λ₂(0) = 1/8, and the test with β' = 1/8 + 10⁻⁴ is refused, as it must be (W = −3.0·10⁻⁴). It is wrongly passed if β' replaces α in c alone, in the block of I alone or in that of J alone, or if E is left out (we repeated this in floats).
- *T, and so the subspace, may change from cell to cell,* a shared vertex being checked with each T. Within a cell one T is sufficient, not necessary: what the proof uses is one subspace of codimension at most n on which T\*f_J = 0 at every vertex, and T and 2T give the same. *Without a common subspace the conclusion can fail.* Example: free waves 0, ±1 on a line, n = 2, cell [−a, a] with 0 < a < ½, L = a². At each end the form is ≥ (1+a)² on the complement of the two lowest waves *of that end*, which would give β' = 1 + 2a. But λ₃(0) = 1.
- X, a, η, ζ may differ between vertices. The geometry of the old mesh stays; that its number of points is enough does not.

## 4. The crystals

All numbers here are floats of the model, at a modest cutoff, or estimates from them. The commands are in [`experiments/gaproute_general/`](../experiments/gaproute_general/README.md).

**Choice.** Only H, He, Li and Be have no projector in the GTH table we use ([screening](crystal-screening.md)), so every candidate from neon on is nonlocal. For (a) we take parallel H2 on hcp sites at half volume, *a model cell, not an observed structure*, and LiH as a case with a small gap. For (b) argon and diamond. Silicon has no indirect gap in this model (−0.05 Ry, [older note](nonlocal-scoping.md)): the route stops there.

| crystal | V, bohr³ | n | cutoff, Ry | top occupied | lowest empty | indirect gap | same at a lower cutoff |
|---|---|---|---|---|---|---|---|
| fcc He | 101.3 | 1 | 300 | −0.0832 | 0.6354 | 0.719 | |
| H2, half volume | 257.7 | 2 | 150 | 0.1844 | 0.4709 | 0.287 | 0.285 (60 Ry) |
| LiH | 115.0 | 2 | 100 | 0.7594 | 0.8140 | 0.055, direct at X | |
| fcc Ar | 253.0 | 4 | 60 | 0.5117 | 0.7743 | 0.263, direct at Γ | 0.262 (40 Ry) |
| diamond | 76.6 | 4 | 100 | 2.1188 | 2.3028 | 0.184 | 0.189 (60 Ry, coarser k-grid) |

The k-grid is 4³, for diamond 6³ (on 4³ its gap is 0.192, so the coarse grid matters at 0.01 Ry). For fcc helium the program gives −1.405695 Ry at 300 Ry; T10 has −1.4058218. The difference, 1.3·10⁻⁴ Ry, is the cutoff and the k-grid; at 170 Ry and a 2³ grid it is 1.6·10⁻². A test checks the energy at two cutoffs.

**What R needs.** Waves beyond K add to R exactly, as they are other rows of HU − UX. The r columns and the degrees act in the same rows, so their parts do not simply add: the sum of the two parts can be too small by a factor of up to 2. For the degrees, at the largest r tried:

| crystal | 6-4-4 | 8-6-4 | 10-8-6 | 12-10-8 | 14-12-10 |
|---|---|---|---|---|---|
| fcc He | 1.9e-7 | 1.1e-9 | 3.7e-10 | | |
| H2 | 8.0e-7 | 4.6e-7 | 9.5e-10 | | |
| Ar | 1.3e-6 | 1.0e-8 | 4.4e-10 | | |
| diamond | 5.3e-5 | 3.7e-6 | 2.3e-7 | 3.0e-8 | 7.5e-9 |
| LiH | 5.7e-5 | 3.1e-5 | 4.2e-6 | | |

(Part of R on |G| ≤ K, in Ry², with X = M. H2 has r = 140 at 10-8-6 and 100, with too few snapshots, before it.) Argon behaves like helium. Diamond and LiH need higher degrees, which is consistent with the expectation of section 2.

**Estimates for a full check.** Times are scaled, stage by stage (`costs.py`), from the 286 CPU s that the fcc check took when this was made. The same scaling predicts 817 s and 3.3 GB for hcp helium, which took 593 s and 2.56 GB. (Both were run again since, in 295 s and 604 s; the table is not rescaled for this.) The factor 2.5 per point for the projectors is an operation count, not a measurement. Mesh points are for the local proof, with C₂ in floats; for argon the proved C₂ rounds to the same 1.9 and leaves 18 points. The e of argon in the table, 2.1·10⁻¹⁰ Ry, is the Taylor part alone, the largest value in samples and not a bound. The proved bound, tail included, is 5.83·10⁻¹⁰ Ry at d = 8 and K_p = 27. For the checker we recommend d = 9 and K_p = 28, where 4ne is below 3.8·10⁻¹⁰ Ry ([proved](gap-route-projectors.md#3-the-taylor-polynomials)). The table keeps the inputs of `costs.py`; with the proved e at d = 8, 4ne is 9.4·10⁻⁹ Ry and would be a visible part of the width of the fine run, with the recommended pair it is not.

| crystal | K, waves | r | degrees | Taylor d, e | mesh points, C₂ | memory | CPU h | width per atom |
|---|---|---|---|---|---|---|---|---|
| (a) H2, half volume | 30, 117 000 | 100 | 10-8-6 | | 18 | 3.6 GB | 0.3 | 0.03 µRy |
| (a) LiH, *degrees extrapolated* | 30, 52 000 | 140 | 18-16-14 | | 126 | 2.2 GB | 4.6 | 0.14 µRy |
| (b) Ar | 21, 40 000 | 160 | 10-8-6 | 8, 2.1e-10 | 18, 1.9 | 1.2 GB | 4.8 | 0.02 µRy |
| (b) Ar, coarse | 18, 25 000 | 100 | 8-6-4 | 8, 2.1e-10 | 18, 1.9 | 0.6 GB | 1.2 | 2 µRy |
| (b) diamond | 24, 18 000 | 160 | 14-12-10 | 10, 2.1e-12 | 40, 1.8 | 0.6 GB | 13 | 0.10 µRy |

**What dominates:** n · r² · (number of Gauss points), the r × r forms at every quadrature point; for argon it is 98 % of the time. The number of columns r is the one to lower. The mesh costs little. The plane waves matter only for H2, in time and in memory.

For comparison, our older route was estimated at 40 CPU h for argon at a width of 10⁻³ Ry, and at 42 CPU h for this H2 cell ([direct strip](direct-strip.md), [screening](crystal-screening.md)).

**What the estimates leave out.** (i) The density is self-consistent at 60 to 150 Ry, while K = 21 for argon means 441 Ry; the trial density must be converged there first, in floats. (ii) The width counts 2R/δ, 4m̄q and 4ne, the last two being 2m̄q and 2ne at each end; the density term is taken as small, as in helium. (iii) 𝒫 is assumed to be 1000 to 2000 waves; for the crystals with projectors we used 331 and one T per cell, and left out the coupling to Q, that is E, b and r of Lemma 7.

## 5. Recommendation

**Build it, for fcc argon.** About 5 CPU h and 1.2 GB for a width near 0.02 µRy per atom, or 1 to 2 CPU h for 2 µRy, both estimates that could be wrong by a factor of 3. Order of work:

1. On paper: a bound of C₂ over a whole cell and of e over the wedge. Done for argon in [`gap-route-projectors.md`](gap-route-projectors.md), and neither stands against going on.
2. The checker: ν, n separate from the number of atoms, and Lemma 7. Test: it must give the hcp interval again.
3. The coarse argon run, then the fine one.

*Done since (added on 1 January 2027).* The coarse run took 0.74 CPU h for a width of at most 1.413e-6 Ry (1.4 µRy). The fine one took 1.78 CPU h and 3.46 GiB for a width of at most 9.934e-9 Ry (0.0099 µRy): less time and more memory than estimated. Nobody outside the team has read the fine run. The recommendation above is as it was before ([`gaproute_bands`](../experiments/gaproute_bands/README.md)).

Diamond second: the smaller basis does not help, as it needs higher degrees. H2 at half volume is the cheapest, but it is not an observed crystal; it is worth a run only as a test of ν and n in step 2. LiH is the local crystal to do if one without projectors is wanted, once its degrees have been measured and not extrapolated.

**What would change our mind.** A converged density that lowers argon's gap below about 0.15 Ry or raises r above 300. A proved C₂ more than ten times the float value, as the mesh grows with its power 3/2; for argon this is settled, the ratio is 1.0000001. A measured factor for the projectors above 10 in place of 2.5. Or an interest only in real argon: this model has no exchange and no correlation, so no width makes it an answer to that.

## Sources

Prior work on each step: [prior-art-gap-route.md](prior-art-gap-route.md). One small basis for all k, in which the kinetic part is a polynomial in k, is from Shirley (1996), cited through Hutchinson and Prendergast (2014), arXiv:1402.7366.

Parameters: the GTH-PADE table in the copy of PySCF, entries for C (q4) and Ar (q8), read there. The table goes back to Hartwigsen, Goedecker and Hutter, arXiv:cond-mat/9803286; the text we could extract stops before the carbon row. Diamond lattice: Paszkowicz et al. (2010), Acta Phys. Pol. A 117; read: the abstract and the data table. Addresses and values are in the [README](../experiments/gaproute_general/README.md).
