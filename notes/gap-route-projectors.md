# Two projector bounds for argon by the gap route

*Status: the lemmas and theorems are paper proofs. The numbers marked "proved" follow from them and are evaluated in ball arithmetic. The samples are floats and only test the bounds. A model of another family read an earlier version of this note without help from us ([reading](../experiments/gaproute_projectors/reading.md)). It found Theorems 1 and 2 and the numbers sound, some gaps, and one wrong sentence about K_p; these are corrected here, and section 6 says what it did not cover. Theorem 2' and Lemma 3 come from that reading. A second session of that model read the corrected text ([second reading](../experiments/gaproute_projectors/reading2.md)). It found Theorem 2', Lemma 3 and the numbers sound, one calculation wrong (the room for rounding), and two gaps; these are corrected here too. Lemma 4 and the block rule for rounding come from the second reading. We checked them and evaluated them in balls, but nobody else has read our text of them.*

Section 3 of [`gap-route-general.md`](gap-route-general.md) needs two numbers: the curvature C₂ of the nonlocal potential in Lemma 6', and the error e in Proposition 3, made when the projectors P in V_nl = PhP\* are replaced by their Taylor polynomials in k. (The approximation P̃hP̃\* has degree up to 2d in k. It is not the Taylor polynomial of V_nl.) Both are bounded here for fcc argon: C₂ for every k ∈ R³, e for every k of the three wedges of section 2.

*From the wedges to all k.* On a symmetry image of a wedge the approximation is the rotated piece; on a face shared by several images, any one of them. Then e holds in the whole zone. For k outside the zone, k = k' + G₀ with k' in it, the rows are relabelled by G₀, so the sphere is |G + G₀| ≤ K_p. One fixed sphere about G = 0 would fail there: at k = −G with |G| > K_p, row G holds the s projectors at zero momentum and would be left out.

| number | bound (proved) | largest sample (floats) | ratio |
|---|---|---|---|
| C₂, every k and every direction | 1.9124496 | 1.91244941 | 1.0000001 |
| e at d = 8, \|G\| ≤ 27 | 5.83·10⁻¹⁰ Ry | 2.06·10⁻¹⁰ Ry | 2.8 |

The smallest degree with 4ne < 10⁻⁸ Ry is **d = 8**. This is proved for the Taylor polynomials used here, about the middle of the edge OW: d = 8 passes, and Lemma 3 excludes d = 0 to 7 for every K_p. It says nothing about another centre or about other polynomials, a fitted one for example. Theorem 2 passes at d = 8 with the waves up to K_p = 27 bohr⁻¹, and Theorem 2' with those up to 25.

## 1. Setting

The model is reduced Hartree-Fock (definition (C) of [`theorems.md`](theorems.md), no exchange and no correlation) with GTH projectors; it is not real argon. Units are Ry and bohr, a = 10.04, Ω = a³/4, n = 4. V_nl(k) = P(k)hP(k)\*. The five columns are two s projectors and one p projector for m = x, y, z:

- s: r₀ = 0.31738081, h₀ = 2·(10.24948699, −2.16984522; −2.16984522, 5.60251627); p: r₁ = 0.35161921, h₁ = 2·4.97880101 for each m. No h joins different l or m. h > 0, with ‖h‖ ≤ 22.22.

Each projector is a real function on R³, a polynomial times a Gaussian: p_i(x) = c·Y_lm(x/|x|)|x|^{l+2(i−1)}e^{−|x|²/2r²}, with c > 0 and ∫p_i² = 1. Its column is P(k)_{G,i} = Ω^{−1/2}F_i(G+k), F_i(q) = ∫p_i(x)e^{−iq·x}dx. Up to a factor (−i)^l this is the usual formula in q; the factor cancels in PhP\*, as h joins equal l only.

*The signs matter.* c > 0 means that both s columns have a positive radial constant: they are positive multiples of e^{−|x|²/2r₀²} and |x|²e^{−|x|²/2r₀²}. ∫p_i² = 1 alone would leave the sign open. With the h listed above, changing the sign of one s column gives a different operator, the one with +2.16984522 off the diagonal of h₀. Its curvature bound is 2.4715426 in place of 1.9124496, both rounded up (computed with the same program, in a test).

For a Schwartz function f write N(f)² = ∫|f|²e^{2α|x|²}dx with α = 1/(4r₁²), and f̂(q) = ∫f(x)e^{−iq·x}dx. N(f) is finite for a polynomial times one of these Gaussians, since 2α < 1/r₁² < 1/r₀², and it stays finite if f is multiplied by a function of at most polynomial growth.

**Lemma 1 (proved).** Let f, g be Schwartz functions with N(f) and N(g) finite. For every k ∈ R³

|Ω⁻¹Σ_G conj f̂(G+k) ĝ(G+k) − ⟨f,g⟩| ≤ σN(f)N(g), σ = Σ_{R≠0} e^{−α|R|²/2} ≤ 57t(1+t)/(1−t)³, t = e^{−αa²/4}.

*Proof.* The correlation of f and g is a Schwartz function, so Poisson's formula applies. It turns the sum into Σ_R e^{iθ_R}∫conj f(x) g(x+R)dx with phases θ_R = ±k·R; R = 0 gives ⟨f,g⟩. For R ≠ 0, |x|² + |x+R|² ≥ |R|²/2. So the integral is at most e^{−α|R|²/2}∫|f|e^{α|x|²}|g(x+R)|e^{α|x+R|²}dx ≤ e^{−α|R|²/2}N(f)N(g). The vectors of the fcc lattice have |R|² = ja²/2, j = 1, 2, …. Their coordinates are integers times a/2, of size at most √(2j), so there are at most (2√(2j)+1)³ ≤ 57j² for each j. Finally Σj²t^j = t(1+t)/(1−t)³. ∎

For argon **σ ≤ 4.23·10⁻²¹**. This is why no search over k is needed: each lattice sum is within σN(f)N(g) of an integral that does not depend on k, and so within twice that of its value at any other k.

## 2. The curvature

**Theorem 1 (proved).** For j = 0, 1, 2 let Z_j(k) have the columns Ω^{−1/2}(z^jp_i)^(G+k), and let 𝒢 be the set of real symmetric 15 × 15 matrices whose entries differ from the integrals ⟨z^jp_i, z^{j'}p_{i'}⟩ by at most σN(z^jp_i)N(z^{j'}p_{i'}). Let M be the matrix of blocks M₁₁ = 2h, M₀₂ = M₂₀ = −h, all others 0. If λ_max(LᵀML) ≤ C₂ with C₂ ≥ 0 for every LLᵀ in 𝒢, then d²/dt²⟨f,V_nl(k+tξ)f⟩ ≤ C₂|f|² for all k ∈ R³, all unit ξ and all f ∈ ℓ².

*Proof.* Rotate the axes so that ξ is the z axis. V_nl keeps its form, because Σ_m is invariant ([symmetry](gap-route-general.md#3-nonlocal-potential)); the lattice is rotated too, but Lemma 1 used only the lengths |R|. A derivative along ξ multiplies p_i(x) by −iz. So P' = −iZ₁, P'' = −Z₂, and

V'' = 2P'hP'\* + P''hP\* + PhP''\* = 2Z₁hZ₁\* − Z₂hZ₀\* − Z₀hZ₂\* = ZMZ\*, Z = (Z₀, Z₁, Z₂).

The eigenvalues of ZMZ\* other than 0 are those of LᵀML with LLᵀ = Z\*Z. By Lemma 1 the entries of Z\*Z lie within the stated distance of the integrals. They are real after multiplying the columns of odd functions by i: F is real for an even function and imaginary for an odd one. M joins only functions of equal parity, so it does not change. ∎

*Evaluation.* The integrals are products of Γ functions. A ball Cholesky factorisation gives L for all of 𝒢 at once, and a second one proves that C₂ − LᵀML is positive definite; this also shows that LLᵀ is positive definite. The result is **C₂ = 1.9124496**.

*Compared with norms.* The formula ‖h‖(2‖P''‖‖P‖ + 2‖P'‖²) gives 22.41 with proved norms (‖P‖ ≤ 1.333, ‖P'‖ ≤ 0.4307, ‖P''‖ ≤ 0.2395; the product uses them before this rounding). That is 11.7 times the value above: it loses the sign of the terms with P'' and gives every column the largest h.

*Wedges.* In units of u = 2π/a the reciprocal vectors are the integer triples of equal parity. Up to signs and permutations of the coordinates a point of the zone has x ≥ y ≥ z ≥ 0, x ≤ 1 and x + y + z ≤ 3/2; the other reciprocal vectors have length √8 or more, and their planes lie outside. The corners of this region are

O = (0,0,0), X = (1,0,0), W = (1,½,0), K = (¾,¾,0), L = (½,½,½), U = (1,¼,¼).

A ray from O leaves it through the triangle XUW (x = 1) or the quadrilateral LKWU (x + y + z = 3/2). Cut the quadrilateral along LW and join the three triangles to O: this gives the wedges OLKW, OLUW and OXUW, which fill the region and have disjoint interiors. The corner farthest from O is W, so the largest |k| in the zone is k_max = (√5/2)u ≤ 0.6997 bohr⁻¹. All six corners lie at the same distance (√5/4)u from W/2.

*Mesh.* C₂ does not depend on the mesh. Each wedge is cut into m³ Kuhn cells. Write E₁, E₂, E₃ for the edge vectors of a wedge along the path through its corners in the order of its name, from O to W. The difference of two vertices of a cell is ±Σ_S E/m for a subset S of the three. The largest |Σ_S E|² is (5/4)u² in all three wedges, reached by the whole sum, which is OW, so L = (15/32)u²/m². The mesh points are 3·C(m+3,3) − 2·C(m+2,2), as the faces OLW and OUW are shared. Points that differ by a reciprocal vector are counted separately. With these cells the loss in Lemma 6' is (1+C₂/2)L (proved; L = ⅜ max_S|Σ_S E|²/m² is that of [`gap-route.md`](gap-route.md#5-the-gap-at-every-k)):

| m | cells | points | L, Ry | loss, Ry |
|---|---|---|---|---|
| 1 | 3 | 6 | 0.1836 | 0.3592 |
| 2 | 24 | 18 | 0.0459 | 0.0898 |
| 3 | 81 | 40 | 0.0204 | 0.0400 |
| 4 | 192 | 75 | 0.0115 | 0.0225 |
| 5 | 375 | 126 | 0.0074 | 0.0144 |
| 6 | 648 | 196 | 0.0051 | 0.0100 |

## 3. The Taylor polynomials

Fix a wedge and a point k₀, and put κ = k − k₀. P̃(k) is the Taylor polynomial of P in κ of total degree d for |G| ≤ K_p, and 0 beyond. Let ρ = max|κ| over the wedge and D = P − P̃. We take k₀ = W/2, the middle of the edge OW, in all three wedges. All corners are then at the distance ρ = (√5/4)u, **ρ ≤ 0.3499 bohr⁻¹**, and no centre does better, because every wedge contains OW, of length 2ρ.

**Theorem 2 (proved).** Let A be the largest eigenvalue, over l = 0 and l = 1, of h_l^{1/2}(S_l + σS_l^α)h_l^{1/2}, where S_l has the entries (ρ^{d+1}/(d+1)!)²∫z^{2d+2}p_ip_j dx, taken with m = z for l = 1, and S_l^α has the weight e^{2α|x|²} in the integral. Let B be the number of Lemma 2 below. Then for every k of the wedge, with δ² = A + B,

‖D(k)h^{1/2}‖ ≤ δ and ‖V_nl(k) − Ṽ(k)‖ ≤ e = δ(2‖Ph^{1/2}‖ + δ).

*Proof.* Here h > 0 is used. D = D₁ + D₂, the rows |G| ≤ K_p and the rest. They have orthogonal ranges, so ‖Dh^{1/2}‖² ≤ ‖D₁h^{1/2}‖² + ‖D₂h^{1/2}‖².

*D₁.* F_i(G+k₀+κ) is the integral of p_ie^{−i(G+k₀)·x}e^{−iκ·x}, and its terms of degree ≤ d in κ come from T_d(−iκ·x), the exponential series up to degree d. So the entries of column i of D₁ are Ω^{−1/2}f̂_i(G+k₀) with f_i(x) = ρ_d(κ·x)p_i(x), ρ_d(y) = e^{−iy} − T_d(−iy), and |ρ_d(y)| ≤ |y|^{d+1}/(d+1)!. Leaving out rows does not increase a norm, so take all G. For a vector c, apply Lemma 1 at the point k₀ to one function, the whole linear combination f = g = ρ_d(κ·x)Σc_ip_i, which is a Schwartz function with finite N. This gives |D₁c|² ≤ ‖f‖² + σN(f)². Both terms grow if |ρ_d(κ·x)| is replaced by its bound. Rotate κ to the z axis; then |D₁c|² ≤ c\*(S+σS^α)c, with S and S^α over all five columns. These have no entries between different l or m: z^{2d+2} and the weights are even in x, y and z, and s·p_m and p_m·p_{m'} are odd in some coordinate. (This separation into blocks holds for the integrals. The matrix D₁\*D₁ itself has entries between the blocks.) Among the p columns m = z has the largest integral, since ∫x²z^{2q}w ≤ ∫z^{2q+2}w for a radial weight w (Hölder). Put c = h^{1/2}c'.

*D₂* is Lemma 2. Last, V_nl − Ṽ = DhP\* + PhD\* − DhD\* and h ≥ 0. ∎

‖Ph^{1/2}‖ comes from the same formula with the factor 1 in place of z^{d+1}ρ^{d+1}/(d+1)!: **‖Ph^{1/2}‖ ≤ 4.579**. The largest eigenvalue of the 2 × 2 matrix comes from trace and determinant of S₀h₀. ‖P − P̃‖ ≤ e_P has the same proof without h.

**Lemma 2, the Gaussian tail (proved).** With k_max from section 2 let y₀ = (K_p − k_max)², b = 3/(2y₀), and x₀ = r₀²y₀. Suppose K_p > k_max, x₀ > 3, 2r₀²/(x₀−3) < r₀² − b and 1/y₀ < r₁² − b. Then for every k of the zone the rows |G| > K_p of Ph^{1/2} have norm² at most

B = (‖h₀‖Φ₀(y₀) + ‖h₁‖Φ₁(y₀))·e^{by₀}·(π/b)^{3/2}(1+τ)/(2π)³, τ = 57t(1+t)/(1−t)³, t = e^{−a²/(8b)},

Φ₀(y) = π^{5/2}(32r₀³/4π)(1 + (4/15)(3−r₀²y)²)e^{−r₀²y}, Φ₁(y) = π^{5/2}(64r₁⁵/3)(3/4π)y e^{−r₁²y}.

*Proof.* Φ_l(|q|²) is Σ|F_i(q)|² over the columns of channel l, from the formulas in q. The norm² is at most the trace, so at most Ω⁻¹Σ_{|G|>K_p}Σ_l‖h_l‖Φ_l(|G+k|²), and there |G+k|² ≥ y₀. Φ_l(y)e^{by} does not increase for y ≥ y₀: its logarithmic derivative is below 2r₀²/(r₀²y−3) − r₀² + b for l = 0 and equals 1/y − r₁² + b for l = 1. So Φ_l(|G+k|²) ≤ Φ_l(y₀)e^{by₀}e^{−b|G+k|²}. Sum the last factor over *all* G: by Poisson this is at most Ω(π/b)^{3/2}(2π)^{−3}Σ_Re^{−|R|²/4b}, and the count of Lemma 1 bounds the images by τ. ∎

**Results (proved)**, the same for the three wedges to four digits, at K_p = 32, where the tail is negligible:

| d | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 |
|---|---|---|---|---|---|---|---|---|
| e, Ry | 1.3e-4 | 6.4e-6 | 3.1e-7 | 1.4e-8 | 5.9e-10 | 2.4e-11 | 8.8e-13 | 1.2e-15 |
| e_P | 4.3e-6 | 2.3e-7 | 1.1e-8 | 4.8e-10 | 2.1e-11 | 8.1e-13 | 3.1e-14 | 3.9e-17 |
| 4ne, Ry | 2.0e-3 | 1.1e-4 | 5.0e-6 | 2.3e-7 | **9.3e-9** | 3.8e-10 | 1.5e-11 | 1.8e-14 |

**The sphere K_p with Theorem 2 (proved).** √B is 1.5·10⁻⁵ at K_p = 20, 5.3·10⁻⁹ at 24, 5.4·10⁻¹¹ at 26 and 3.5·10⁻¹³ at 28.

*B decreases with K_p wherever Lemma 2 applies (proved).* As by₀ = 3/2 is fixed, B is a constant times (1+τ)Σ_l‖h_l‖y₀^{3/2}Φ_l(y₀). The logarithmic derivative of y^{3/2}Φ_l(y) at y₀ is b + Φ_l'/Φ_l, which is negative by the conditions of Lemma 2, and these stay true for larger K_p. Also t = e^{−a²y₀/12} decreases, and τ with it. So the e of Theorem 2 decreases with K_p too, and a formula that fails at one K_p fails at every smaller one where Lemma 2 applies. The table has the smallest whole K_p at which Theorem 2, with B as in Lemma 2, gives 4ne < 10⁻⁸ Ry. The last column is the value of the formula one step below, computed in balls from both sides:

| d | K_p | waves | 4ne, Ry | formula at K_p − 1 |
|---|---|---|---|---|
| 8 | 27 | 84 283 | 9.4e-9 | 1.21e-8 |
| 9 or 10 | 26 | 75 089 | 7.8e-9 | 8.17e-8 |

With d = 9 and K_p = 28 (93 729 waves) it is 3.8·10⁻¹⁰ Ry. These are the needs of this formula, not of a checker: an upper bound above the target does not show that the error is above it. An earlier version of this note said that a checker needs K_p = 26 to 28; that was wrong, as Theorem 2' shows.

**Theorem 2' (proved).** Let H(y) = Ω⁻¹(‖h₀‖Φ₀(y) + ‖h₁‖Φ₁(y)), let c_n be the number of G with |G|² = nu², and let k_max + 1/r₁ < K_p < 32. Put

T = B(32) + ½Σ c_n[H((√n·u − k_max)²) + H(nu²)], summed over K_p < √n·u ≤ 32,

with B(32) from Lemma 2. Let A be as in Theorem 2, P\* ≥ ‖Ph^{1/2}‖ for all k, and a\* = √A(2P\* + √A). Then for every k of the wedge

‖V_nl(k) − Ṽ(k)‖ ≤ ½(a\* + T + √((a\*−T)² + 4P\*²T)).

*Proof.* As in Lemma 2 the omitted rows of Ph^{1/2} have norm² at most Σ_{|G|>K_p}H(|G+k|²). H(y) decreases for y ≥ (K_p−k_max)², the range used: with x = r₀²y, ((3−x)² + 15/4)e^{−x} decreases for every x; with x = r₁²y, xe^{−x} decreases for x > 1, and here x ≥ r₁²(K_p−k_max)² > 1. Take G and −G together. Both |G±k| are at least |G| − k_max, and one of them is at least |G|, because |G+k|² + |G−k|² ≥ 2|G|². So the pair adds at most H((|G|−k_max)²) + H(|G|²), and half of this for each G of a shell. The rows beyond 32 add at most B(32). Hence the norm² is at most T. Now write P₁, P₂ for the kept and the omitted rows of P, and D₁ for the kept rows of D. V_nl − Ṽ has the kept block D₁hP₁\* + P₁hD₁\* − D₁hD₁\*, of norm at most a\*; the omitted block P₂hP₂\*, of norm at most T; and between them P₁hP₂\*, of norm at most P\*√T. The norm of the whole is at most that of the 2 × 2 matrix of these three numbers, which is the right-hand side. ∎

At K_p = 25 (66 923 waves) this gives 4ne ≤ 9.98·10⁻⁹ Ry for d = 8 and 2.8·10⁻⁹ Ry for d = 9 (proved). At K_p = 24 and d = 8 this formula does not pass either. That is again a statement about a formula, not about the error at 24. The smallest possible K_p is not determined here; by Lemma 4 it is above 23.6.

**Lemma 3, degrees 0 to 7 (proved).** Take k₀ = W/2 and d ≤ 7. Then 4n‖V_nl(0) − Ṽ(0)‖ > 10⁻⁸ Ry for every K_p.

*Proof.* k = 0 lies in every wedge. Restrict V_nl(0) − Ṽ(0) to the waves G = u(i,j,l) with N = i² + j² + l² ≤ 64, and there to the vectors that are odd under l → −l. A restriction does not increase the norm. The segment from W/2 to 0 has z = 0, so on it the columns s, p_x and p_y are even in l and drop out; p_z stays. Let g = r₁²u² and C = 2gh₁(2√π r₁)³/Ω. The column p_z gives C·ffᵀ with f_G = l·e^{−gN/2}.

If K_p ≥ 8u, all these rows are kept, and the restriction is C(ffᵀ − vvᵀ), where v_G is the Taylor polynomial of degree d, at t = 1, of l·exp(−g|(i,j,l) + (1−t)(½,¼,0)|²/2) in t about t = 0. This matrix has at most two eigenvalues other than 0, with product −C²((f·f)(v·v) − (f·v)²), so its norm is at least C√((f·f)(v·v) − (f·v)²). In balls, 4n times this is at least

| d | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| lower bound, Ry | 8.1 | 0.36 | 0.045 | 2.1e-3 | 1.3e-4 | 6.0e-6 | 2.8e-7 | **1.2e-8** |

If K_p < 8u, the row (0,0,8) is left out. The diagonal entry of V_nl(0) − Ṽ(0) there is that of V_nl(0), at least 64Ce^{−64g}, and 4n times this is at least 0.34 Ry. ∎

**On the float value 2.1·10⁻¹⁰ in the general note.** It is the Taylor part at d = 8. The sphere there was K_p = 23.6, and the tail was left out on both sides and printed apart. With the tail, a sample at that sphere gives e ≥ 7.5·10⁻¹⁰ and 4ne ≥ 1.2·10⁻⁸ (floats, not proved); the bound of Theorem 2 there is e ≤ 1.2·10⁻⁷. Lemma 4 proves that 23.6 is too small.

**Lemma 4, the sphere of 23.6 (proved).** Let Ṽ be any matrix whose rows with 23.6 < |G| ≤ 25 are 0. Then 4n‖V_nl(W) − Ṽ‖ > 1.3·10⁻⁸ Ry.

*Proof.* Let Q keep these 10 690 rows and no others. Then ‖V_nl − Ṽ‖² ≥ ‖QV_nl‖² = ‖QPh(P\*P)hP\*Q\*‖. Let S and S^α have the entries ∫p_ip_j and ∫p_ip_je^{2α|x|²}, for the five columns, up to phases that cancel. Lemma 1 for linear combinations of the p_i gives P\*P ≥ S − σS^α. The two s functions have the product t = √(3/5), so the smallest eigenvalue of S is 1 − t, and σ·tr S^α < 10⁻¹⁶(1−t) (in balls). Hence P\*P ≥ (1−10⁻¹⁶)S. By Cauchy-Schwarz S ≥ bbᵀ with b = Sc/√(cᵀSc), for any vector c. With c = (−1, 2, 0, 0, 0) this is b = (2t−1, 2−t, 0, 0, 0)/√(5−4t). So ‖QV_nl‖² ≥ (1−10⁻¹⁶)|QPhb|², and

|QPhb|² = ((2√π r₀)³/Ω)·Σ e^{−x}[(h₀b)₁ + (2(3−x)/√15)(h₀b)₂]², x = r₀²|G+W|²,

summed over the rows of Q. In balls this gives ‖QV_nl‖ > 8.15·10⁻¹⁰ Ry, and 16 times the unrounded bound is above 1.3·10⁻⁸ Ry. ∎

Degree, centre and coefficients do not enter. So a checker that keeps a sphere |G| ≤ K_p and wants 4ne < 10⁻⁸ Ry at every k of a wedge needs more than the 56 233 waves of 23.6 (proved). At d = 8, 1.2 times as many are enough (K_p = 25, Theorem 2'); the recommended 28 has 1.7 times as many. The lemma does not decide the K_p between 23.6 and 25. It does not apply to other sets of waves, to another way of writing V_nl, or to another condition on the error.

**Rounding.** A checker has rounded coefficients in P̃. Let η ≥ ‖(P̃_rounded − P̃)h^{1/2}‖ for every k of the wedge; a bound of ‖P̃_rounded − P̃‖ without h must be multiplied by √‖h‖ first. There are two rules for the error of P̃_rounded hP̃_rounded\* (both proved).

- *Scalar rule:* e = (δ+η)(2‖Ph^{1/2}‖ + δ + η), with δ of Theorem 2. *Proof.* ‖(P − P̃_rounded)h^{1/2}‖ ≤ δ + η; then as in the last line of the proof of Theorem 2. ∎
- *Block rule,* if P̃_rounded too is 0 for |G| > K_p: in Theorem 2' put (√A+η)(2P\* + √A + η) for a\*. *Proof.* On the kept rows ‖(P − P̃_rounded)h^{1/2}‖ ≤ √A + η, which bounds the kept block. The other two blocks contain only the exact P and do not change. ∎

*The room.* Let ε = 10⁻⁸/(4n) = 6.25·10⁻¹⁰ Ry. The scalar rule gives e < ε if δ + η < ε/(√(P\*²+ε) + P\*). For the block rule let T < ε. A 2 × 2 matrix with the diagonal a, T and P\*√T off it has both eigenvalues below ε exactly if (ε−a)(ε−T) > P\*²T and a < ε. So the rule gives e < ε exactly if (√A+η)(2P\*+√A+η) < z = ε − P\*²T/(ε−T), that is, if √A + η < z/(√(P\*²+z) + P\*). In balls:

| d, K_p | rule | 4ne at η = 0, Ry | passes for η up to |
|---|---|---|---|
| 8, 25 | scalar | 8.23e-8 | fails at η = 0 |
| 8, 25 | scalar, with T for B | 1.07e-8 | fails at η = 0 |
| 8, 25 | block | 9.98e-9 | 2.22·10⁻¹³ |
| 9, 28 | scalar | 3.8e-10 | 6.57·10⁻¹¹ |

An earlier version of this note gave the scalar rule together with a room of 2·10⁻¹³ at d = 8 and K_p = 25. That was wrong: the scalar rule fails there with exact coefficients. The failure is one of the rule and does not show that a rounded polynomial is too far off.

*Not covered.* η is the distance between two polynomials that are both evaluated exactly. How the coefficients are formed, the evaluation of the polynomial in floats, the rounding of h, and the matrix product P̃hP̃\* all need their own bounds. No table of coefficients exists yet, so η has not been computed.

## 4. Tests

[`samples.py`](../experiments/gaproute_projectors/README.md) evaluates the same quantities in 80-bit floats from the formulas in q, with no part of the proof (tested, not proved).

- **C₂:** 30 random pairs k, ξ, the largest second difference over all f: 1.9124494121 to 1.9124494122. The bound is 1.0000001 times the largest. A second difference is a mean of second derivatives, and leaving out waves restricts f, so a valid bound must lie above. At 60 random f the largest value is 1.18, ratio 1.6.
- **e:** the farthest corner and two random k in each wedge, the norm over all f, and one random f for each k.

| d, K_p | 4, 32 | 6, 32 | 8, 32 | 10, 32 | 12, 32 | 8, 27 | 8, 23.6 | 12, 24 | 12, 20 |
|---|---|---|---|---|---|---|---|---|---|
| bound / largest sample | 2.8 | 2.8 | 2.8 | 2.9 | 2.9 | 2.8 | 152 | 138 | 123 |

These ratios belong to these samples and are not bounds. In them the Taylor part loses a factor below 3 and the tail a factor of 123 to 152 (the last three columns). Other corners give other numbers: with its own program the reader found 139 at W for (8, 23.6), and 112 at W for (12, 20). Lemma 2 takes a trace, moves every row to the smallest radius and sums the images; how much each step loses was not measured. Two units more in K_p reduce √B by a factor of 41 to 153 between K_p = 20 and 28; that is read off the values in `record.json`.

**Errors on purpose**, each found by comparing with the samples: the sign of the P'hP'\* term (the bound falls below a sample); the sign of the P'' terms (it gives a larger number, so it is not a false bound, but the ratio shows it); the tail left out; the polynomial of degree 7 against the bound for 8; the sign of one s column (section 1), which moves C₂ to 2.4715426.

## 5. Decision

The general note says that a proved C₂ above ten times the float value would change our mind. **The ratio is 1.0000001**, so it does not. The mesh of the estimate stays as it was: 18 points at m = 2 cost 0.090 Ry of the gap of 0.263 Ry (the gap is a float, and it does not decide whether 18 points suffice; the vertex tests of Lemma 7 do, with one subspace per cell). The formula with three norms would have given a ratio of 11.7, above the threshold, so the checker should use Theorem 1. For e, d = 8 is enough for 4ne < 10⁻⁸ Ry, with K_p = 27 by Theorem 2 or 25 by Theorem 2'. We recommend d = 9 and K_p = 28 for the margin: 4ne is then below 3.8·10⁻¹⁰ Ry, far below the estimated width of 2·10⁻⁸ Ry, by the simpler formula and with room for rounding (6.57·10⁻¹¹, against 2.22·10⁻¹³ at d = 8 and K_p = 25). The larger sphere adds rows to P̃, not columns or Gauss points. The higher degree can add Gauss points: for the degrees 10-8-6 of the general note, m + 2d + 2 points in the last coordinate go from 24 to 26, and the other two coordinates stay, so there are 8 % more. We estimate that both change little in the 5 CPU h; this was not measured. So neither bound stands against building the argon checker, and we recommend to build it. What stays open are the other conditions named in the general note: a converged density, r, and the measured cost of the projectors. The two bounds do not prove a gap for argon; that takes the vertex tests of Lemma 7. *Added on 1 January 2027:* the checker has been built, and those tests have been made for the operator of one trial density. Its fifth level is at least 0.642345 Ry at every k and its gap at least 0.1304288 Ry; no gap is shown for a self-consistent minimiser ([T11](theorems.md#11-fcc-argon-by-the-gap-route)).

## 6. The readings

On 31 December 2026 two sessions of gpt-6.3-astra (effort high) read this note in a clean room. Their reports are kept unchanged. The [README](../experiments/gaproute_projectors/README.md#the-first-reading) lists each finding and what was done.

**The first** ([`reading.md`](../experiments/gaproute_projectors/reading.md)) read this note, the general note and `bounds.py`, as they were before any correction.

- *What it did:* checked every proof; computed curvature and error directly in long double from the formulas in q; proved C₂ = 1.9124496 and the error tables again with its own interval arithmetic in integers; tried 216 combinations of changed parameters and found no violation.
- *What it did not cover:* it read `bounds.py` and did not run it, as python-flint was not installed there. It did not run `samples.py` or repeat its random points. It did not check where the parameters come from, nor anything about the density, the cost, or a gap of argon.

**The second** ([`reading2.md`](../experiments/gaproute_projectors/reading2.md)) read the corrected note, `bounds.py` and `record.json`.

- *What it did:* computed the error directly at seven k for four pairs (d, K_p), before it read the proofs; checked Theorem 2', Lemma 3, the wedges, the rounding rule and the program; got the numbers of `record.json` again with its own interval arithmetic in integers; compared the bounds with direct norms for 512 combinations of changed parameters and found no violation.
- *What it did not cover:* it could not run `bounds.py` either, for the same reason. Its tests with changed parameters are floats and enclose nothing. It was told not to judge Lemma 1, Theorem 1, Theorem 2 and Lemma 2 again. It did not check the general note, `samples.py`, the origin of the parameters, the density, the cost, or a gap. It has not seen the present text.

## Sources

Parameters and formulas in q: Hartwigsen, Goedecker and Hutter (1998), arXiv:cond-mat/9803286, as used in [`rhfnonlocal/estimate.py`](../experiments/rhfnonlocal/estimate.py); a test compares the two. The proofs use Poisson's formula, the Cauchy-Schwarz and Hölder inequalities and nothing else from outside. Others have bounded such projectors before: Wang and Yang (2026), arXiv:2612.27284, over cubes of k by a mean-value form, and Bordignon et al. (2025), arXiv:2409.11769, remark 4.1, by the largest projection coefficient; we found no published bound on the second derivative in k ([prior-art note](prior-art-gap-route.md)).
