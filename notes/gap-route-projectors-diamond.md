# Two projector bounds for diamond by the gap route

*Status: the lemmas and theorems are paper proofs, written as changes to those of [`gap-route-projectors.md`](gap-route-projectors.md) ("the argon note"). Numbers marked "proved" follow from them and are evaluated in ball arithmetic. Samples are floats and serve as a test of the bounds. Nobody but us has read this note or its program.*

The argon proof carries over to several equal atoms per cell. Lattice sums between two atoms have no term at displacement 0, but they start at √3a/4 and depend on k through a phase, so they need their own bound (Lemma 1'). The rest is a second copy of each column. For diamond:

| number | bound (proved) | largest sample (float) | ratio |
|---|---|---|---|
| C₂, every k and every direction | 1.7665430 | 1.7665377 | 1.000003 |
| e at d = 11, \|G\| ≤ 28, Theorem 2 | 4.58·10⁻¹² Ry | 9.1·10⁻¹⁴ Ry | 50 |
| the same, Theorem 2' | 2.75·10⁻¹³ Ry | 9.1·10⁻¹⁴ Ry | 3.0 |

With n = 4 this gives 4ne ≤ 7.4·10⁻¹¹ Ry by Theorem 2 and 4.4·10⁻¹² Ry by Theorem 2'. Nothing here says that the gap is open, and nothing is a statement about real diamond.

## 1. Setting

Reduced Hartree-Fock with GTH-PADE carbon (q4); units Ry and bohr. a = 3.566810/0.529177210903 ≈ 6.7403, Ω = a³/4, u = 2π/a ≈ 0.9322, n = 4. The origin is the middle of a bond, and the atoms are at r₁ = (1,1,1)a/8 and r₂ = −r₁. The table has one s projector, p(x) = c·e^{−|x|²/2r₀²} with c > 0, ∫p² = 1, r₀ = 0.30455321, and h₀ = 2·9.52284179 > 0. It has no p projector ([source](../experiments/diamond_projectors/README.md)). So V_nl(k) = P(k)hP(k)\*, with h = h₀ times the 2 × 2 identity and

P(k)_{G,a} = Ω^{−1/2}F(G+k)e^{−iG·r_a}, F(q) = ∫p(x)e^{−iq·x}dx.

*Change 1, the phase.* e^{−iG·r_a} does not contain k. A derivative in k, or a Taylor polynomial in k, acts on F alone. So every moment below is about the atom's own position, and the same function z^jp serves both atoms. Writing e^{−i(G+k)·r_a} instead would give the same V_nl(k), since the factor e^{−ik·r_a} of each column cancels in PhP\* (h is diagonal in the site). But expanding that factor too would give another polynomial with a larger error; a test shows this.

As in the argon note N(f)² = ∫|f|²e^{2α|x|²}dx. Here any 0 < α < 1/(2r₀²) is allowed, and α may be chosen anew for each pair of functions.

**Lemma 1' (proved).** Let f, g be Schwartz functions with N(f), N(g) finite, and a ≠ b. For every k ∈ R³

|Ω⁻¹Σ_G conj f̂(G+k) ĝ(G+k) e^{iG·(r_a−r_b)}| ≤ σ'N(f)N(g), σ' = Σ_D e^{−α|D|²/2}, D = R + r_a − r_b,

and for diamond σ' ≤ e^{−3αa²/32}[4 + 16t/(1−t)² + 8t/(1−t)], t = e^{−αa²/4}. For a = b Lemma 1 of the argon note holds unchanged, with σ.

*Proof.* Poisson's formula turns the sum into Σ_D e^{iθ_D}∫conj f(x)g(x+D)dx, up to the sign of D, with real θ_D that depend on k. There is no D = 0. As |x|² + |x+D|² ≥ |D|²/2, each integral is at most e^{−α|D|²/2}N(f)N(g). For diamond D = (a/4)m with m odd in each coordinate and Σm_i ≡ 3 modulo 4 (or ≡ 1, for the other order of the atoms). An odd square is 1 modulo 8, so |D|² = (8j+3)a²/16, j = 0, 1, …. For j = 0 there are 4 such m. For j ≥ 1 two coordinates are odd numbers of size at most √(8j+3), at most √(8j+3)+1 values each; the third is then known up to sign, and the sum modulo 4 fixes the sign. So there are at most (√(8j+3)+1)² ≤ 16j+8. Sum over j. ∎

*Size.* For ‖P‖² at k = 0 the terms between the atoms add 4e^{−3a²/64r₀²} ≈ 4.3·10⁻¹⁰ (float). Lemma 1' gives at most 1.15·10⁻⁷ for every k (proved); the images of one atom give at most 1.8·10⁻²² (proved). For the functions z^{d+1}p of the Taylor remainder the terms between the atoms are no longer small: the bound is 0.23 of the integral at d = 10, 0.41 at d = 11 and 1.02 at d = 13 (proved). They are included everywhere.

## 2. The curvature

**Theorem 1 (proved).** C₂ = 1.7665430 satisfies d²/dt²⟨f,V_nl(k+tξ)f⟩ ≤ C₂|f|² for all k ∈ R³, all unit ξ and all f ∈ ℓ².

*Proof.* As in the argon note V'' = ZMZ\*, Z = (Z₀, Z₁, Z₂), where Z_j now has one column z^jp for each atom, and M is the argon block matrix times the identity over the sites. Rotating ξ to the z axis rotates the displacements D too, but both lemmas depend on D through |D| alone. *Change 2:* the entries of Z\*Z between two atoms are complex and depend on k, so the matrix cannot be made real. Use the real form X + iY ↦ (X, −Y; Y, X), which keeps products and has the same eigenvalues, each twice. Real and imaginary part of each entry of Z\*Z lie within σN N (one atom) or σ'N N (two atoms) of the integral (or of 0 between the atoms). This is one set of 12 × 12 real symmetric matrices for all k. Ball Cholesky, as for argon, gives λ_max(LᵀML) ≤ C₂ on all of it. ∎

For one atom without images λ_max is h₀r₀² = 1.76653773…, from the term 2P'hP'\*. So the second atom costs the bound 5.2·10⁻⁶.

*Mesh.* The Kuhn cells, L = (15/32)u²/m² and the count of points are those of the argon note, with the u of diamond. The loss in Lemma 6' is (1+C₂/2)L ≤ 0.7672/m² Ry (proved):

| m | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| points, 3·C(m+3,3) − 2·C(m+2,2) | 6 | 18 | 40 | 75 | 126 | 196 | 288 | 405 |
| loss, Ry | 0.7672 | 0.1918 | 0.0853 | 0.0480 | 0.0307 | 0.0214 | 0.0157 | 0.0120 |

*The margin needed.* Let μ be the smallest margin over the mesh points: a proved lower bound for level n+1 there, minus the number β that Lemma 6' must keep below that level at every k. The lemma applies if the loss is below μ, so the mesh is the least m with

m² > (1+C₂/2)(15/32)u²/μ, for which m ≥ √(0.7672/μ) is enough up to the case of equality.

So 18 points need μ > 0.1918 Ry, 40 points need μ > 0.0853, and 75 points μ > 0.0480. The general note has a gap of about 0.184 to 0.192 Ry (float). If that is right, 18 points leave no usable room, and 40 points need a little under half of it. Whether such a μ can be proved is not decided here.

## 3. The Taylor polynomials

The wedges and the centre W/2 are those of the argon note; ρ = (√5/4)u ≤ 0.5212 and k_max = (√5/2)u ≤ 1.043 bohr⁻¹. P̃(k)_{G,a} is the Taylor polynomial of Ω^{−1/2}F(G+k) of degree d about W/2, times e^{−iG·r_a}, for |G| ≤ K_p, and 0 beyond.

**Theorem 2 (proved).** Let S = ∫z^{2d+2}p² dx, N² = ∫z^{2d+2}p²e^{2α|x|²}dx, and

A = h₀(ρ^{d+1}/(d+1)!)²(S + (σ+σ')N²), P\*² = h₀(1 + (σ+σ')N₀²) with N₀ = N(p), B = 2h₀Φ(y₀)e^{by₀}(π/b)^{3/2}(1+τ)/(2π)³,

with Φ(y) = 8π^{3/2}r₀³e^{−r₀²y}, y₀ = (K_p−k_max)², b = 3/(2y₀) < r₀², K_p > k_max and τ as in the argon note. Then ‖Ph^{1/2}‖ ≤ P\* for all k, and for every k of the wedges ‖V_nl(k) − Ṽ(k)‖ ≤ e = δ(2P\* + δ), δ² = A + B.

*Proof.* The argon proof with two changes. *Change 3, kept rows:* for c ∈ C² the vector D₁c is a sum over the two atoms of c_aρ_d(κ·x)p about each one, and ρ_d ≤ its bound. Apply Lemma 1 to the two diagonal terms and Lemma 1' to the cross terms: |D₁c|² ≤ (S' + σN'²)|c|² + 2|c₁c₂|σ'N'², with S', N'² including (ρ^{d+1}/(d+1)!)². As 2|c₁c₂| ≤ |c|², this gives A. P\* is the same with the factor 1. The α may differ between σ and σ'. *Change 4, omitted rows:* the trace has two columns, hence the factor 2. The phases have modulus 1. Φ is a pure Gaussian, so Φ(y)e^{by} decreases for every y once b < r₀², and the other conditions of Lemma 2 drop out. ∎

**Theorem 2' (proved).** The argon statement holds with 2h₀Φ for its ‖h₀‖Φ₀ + ‖h₁‖Φ₁, with A, P\* and B from above, and with the sum over shells up to 36 in place of 32. Since Φ decreases everywhere, k_max < K_p < 36 is enough. ∎

**Results (proved)**, the same for the three wedges, at K_p = 36, where the tail is negligible:

| d | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|
| e, Ry | 6.3e-7 | 3.5e-8 | 1.8e-9 | 9.1e-11 | 4.5e-12 | 2.2e-13 | 1.0e-14 | 4.6e-16 |
| 4ne, Ry | 1.1e-5 | 5.5e-7 | 2.9e-8 | 1.5e-9 | 7.1e-11 | 3.4e-12 | 1.6e-13 | 7.3e-15 |

The value 2.1·10⁻¹² at d = 10 in the general note is a float for the Taylor part. The bound here is 2.1 times that, and our largest sample is 2.0·10⁻¹².

The smallest whole K_p at which each formula gives 4ne < 10⁻¹⁰ Ry (proved that it passes there; one step below, the formula fails, which says nothing about the error itself):

| d | Theorem 2: K_p, waves, 4ne | Theorem 2': K_p, waves, 4ne |
|---|---|---|
| 10 | 29, 31 283, 7.1e-11 | 27, 25 509, 7.9e-11 |
| 11 | 28, 28 475, 7.4e-11 | 27, 25 509, 2.7e-11 |
| 12 | 28, 28 475, 7.4e-11 | 27, 25 509, 2.5e-11 |

## 4. All k, and the symmetry

*Change 5, outside the zone.* For k = k' + G₀ the rows are relabelled by G₀. This now also multiplies column a by the constant phase e^{iG₀·r_a}, or its conjugate. It cancels in PhP\*, so e holds for every k, with the sphere |G + G₀| ≤ K_p as for argon.

*Change 6, the translation.* The hypothesis of the [general note](gap-route-general.md#3-nonlocal-potential) is (GT)·r_a = G·(r_{π(a)}+t) modulo 2π, and χ(G) = e^{−iG·t} is a sign for all G exactly if 2t is a lattice vector.

- *Origin at the middle of a bond (proved).* All 48 operations of the cube satisfy it, with t = 0 or a permutation of (0,1,1)a/4, modulo the lattice. Adding the hypothesis over both atoms, with r₁ + r₂ = 0, gives 2t ≡ 0. So χ = ±1 for all of them.
- *Origin at an atom (proved).* All 48 satisfy the hypothesis, but for 24 of them t is ±(1,1,1)a/4, 2t is not a lattice vector, and χ takes the values ±i too. Lemma 3 still holds with that phase, but code that stores a sign would be wrong.

(Both lists were enumerated in integers; the program prints the counts.) The h of the table is diagonal in the site, equal for both atoms, and l = 0 is the one channel, so the other hypotheses hold. χ must be the same one as for v and s. This is a condition on the certificate and is not checked here.

With the origin at the middle of the bond V_nl(k)_{GG'} = 2h₀Ω⁻¹F(G+k)F(G'+k)cos((G−G')·r₁) is real. The columns √2·F·cos(G·r₁) and √2·F·sin(G·r₁) are a unitary mix of the two atoms, constant in k and commuting with h. So a checker can use real columns, with the same C₂ and the same e.

## 5. Choice and samples

**(d, K_p) = (11, 28)**, 28 475 waves. Both theorems pass there: e ≤ 4.58·10⁻¹² and 4ne ≤ 7.4·10⁻¹¹ Ry by Theorem 2, e ≤ 2.75·10⁻¹³ and 4ne ≤ 4.4·10⁻¹² Ry by Theorem 2' (proved). Rounding of the coefficients is allowed up to η = 1.92·10⁻¹³ Ry^{1/2} with the scalar rule and 6.91·10⁻¹³ Ry^{1/2} with the block rule of the argon note (proved; η bounds ‖(P̃_rounded − P̃)h^{1/2}‖). If a checker uses Theorem 2' anyway, K_p = 27 is enough. d = 10 passes too, but with less room.

*Samples (floats).* [`samples.py`](../experiments/diamond_projectors/samples.py) evaluates F from its formula in q, with the phases, in 80 bits, and knows nothing of the lemmas. Seed 20270101.

| quantity | samples | bound / largest |
|---|---|---|
| C₂ | 30 random k and ξ: 1.76653769 to 1.76653770 | 1.000003 |
| ‖Ph^{1/2}‖² | k = 0 and 9 random k | 1 + 1.1·10⁻⁷ |
| e, d = 6, 8, 10, 11 without tail | the far corner and 2 random k per wedge | 1.96, 2.03, 2.20, 2.33 |
| e, (11, 28), (11, 27), (11, 22), (8, 20) | the same | Theorem 2: 50, 121, 93, 78; Theorem 2': 3.0, 4.0, 3.5, 3.3 |

Single random f give smaller values throughout. Theorem 2 is loose where the tail counts, because it treats the omitted rows as if they met the kept ones at full strength.

*Errors on purpose,* each caught by a test: the terms between the atoms left out of ‖P‖² (the bound falls below the sample at k = 0); both atoms at one site, which doubles ‖P‖² and the curvature; a wrong phase of one atom in P̃; the factor e^{−ik·r_a} expanded with F; the degree one too low; the tail left out. Leaving the terms between the atoms out of C₂ alone would not be caught by a sample: the true change is far below the width of the bound.

## What had to change in the argon proof

1. The phase: constant in k, so moments are about each atom's own position (section 1).
2. Lemma 1' for two atoms: no zero displacement, other lengths and counts, k in the phase, α free (section 1).
3. Theorem 1: a complex Gram matrix, handled by its real form; two copies of each column (section 2).
4. Theorem 2: σ + σ' for σ, from the 2 × 2 matrix over the sites (section 3).
5. Lemma 2 and Theorem 2': twice the trace; fewer conditions, as Φ is a pure Gaussian (section 3).
6. Outside the zone: a phase per atom that cancels (section 4).
7. Symmetry: t ≠ 0, and whether χ is a sign depends on the origin (section 4).

Unchanged: V'' = ZMZ\*, the Cholesky evaluation, wedges, centre, mesh, Poisson bound of the tail, the block argument of Theorem 2', and the rules for rounding. Lemmas 3 and 4 of the argon note (degrees and spheres that cannot work) were not carried over: for diamond no lower bound on d or K_p is proved.

## Sources

Those of the argon note and of [`gaproute_general`](../experiments/gaproute_general/README.md); the carbon entry as in the [README](../experiments/diamond_projectors/README.md) of the program.
