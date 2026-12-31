# Two projector bounds for argon by the gap route

*Status: the lemma and the two theorems are paper proofs, not yet read by a second reader. The numbers marked "proved" follow from them and are evaluated in ball arithmetic. The samples are floats and only test the bounds.*

Section 3 of [`gap-route-general.md`](gap-route-general.md) leaves two numbers open: the curvature C₂ of the nonlocal potential in Lemma 6', and the error e of its Taylor polynomials in Proposition 3. Both are bounded here for fcc argon: C₂ for every k, e for every k of the three wedges, and so for all k by symmetry.

| number | bound (proved) | largest sample (floats) | ratio |
|---|---|---|---|
| C₂, every k and every direction | 1.9124496 | 1.91244941 | 1.0000001 |
| e at d = 8, \|G\| ≤ 27 | 5.83·10⁻¹⁰ Ry | 2.06·10⁻¹⁰ Ry | 2.8 |

The smallest degree with 4ne < 10⁻⁸ Ry is **d = 8**, with the waves up to K_p = 27 bohr⁻¹.

## 1. Setting

The model is reduced Hartree-Fock (definition (C) of [`theorems.md`](theorems.md), no exchange and no correlation) with GTH projectors; it is not real argon. Units are Ry and bohr, a = 10.04, Ω = a³/4, n = 4. V_nl(k) = P(k)hP(k)\*. The five columns are two s projectors and one p projector for m = x, y, z:

- s: r₀ = 0.31738081, h₀ = 2·(10.24948699, −2.16984522; −2.16984522, 5.60251627); p: r₁ = 0.35161921, h₁ = 2·4.97880101 for each m. No h joins different l or m. h > 0, with ‖h‖ ≤ 22.22.

Each projector is a real function on R³, a polynomial times a Gaussian: p_i(x) = c·Y_lm(x/|x|)|x|^{l+2(i−1)}e^{−|x|²/2r²}, with ∫p_i² = 1. Its column is P(k)_{G,i} = Ω^{−1/2}F_i(G+k), F_i(q) = ∫p_i(x)e^{−iq·x}dx. Up to a factor (−i)^l this is the usual formula in q; the factor cancels in PhP\*, as h joins equal l only.

For a polynomial times one of these Gaussians, f, write N(f)² = ∫|f|²e^{2α|x|²}dx with α = 1/(4r₁²). This is finite, since 2α < 1/r₁² < 1/r₀².

**Lemma 1 (proved).** Let f, g be two such functions and f̂(G+k) their Fourier transforms, as above. For every k ∈ R³

|Ω⁻¹Σ_G conj f̂(G+k) ĝ(G+k) − ⟨f,g⟩| ≤ σN(f)N(g), σ = Σ_{R≠0} e^{−α|R|²/2} ≤ 57t(1+t)/(1−t)³, t = e^{−αa²/4}.

*Proof.* Poisson's formula turns the sum into Σ_R e^{iθ_R}∫conj f(x) g(x+R)dx with phases θ_R = ±k·R; R = 0 gives ⟨f,g⟩. For R ≠ 0, |x|² + |x+R|² ≥ |R|²/2. So the integral is at most e^{−α|R|²/2}∫|f|e^{α|x|²}|g(x+R)|e^{α|x+R|²}dx ≤ e^{−α|R|²/2}N(f)N(g). The vectors of the fcc lattice have |R|² = ja²/2, j = 1, 2, …. Their coordinates are integers times a/2, of size at most √(2j), so there are at most (2√(2j)+1)³ ≤ 57j² for each j. Finally Σj²t^j = t(1+t)/(1−t)³. ∎

For argon **σ ≤ 4.23·10⁻²¹**. This is why no search over k is needed: the lattice sums do not depend on k, up to σ.

## 2. The curvature

**Theorem 1 (proved).** For j = 0, 1, 2 let Z_j(k) have the columns Ω^{−1/2}(z^jp_i)^(G+k), and let 𝒢 be the set of real symmetric 15 × 15 matrices whose entries differ from the integrals ⟨z^jp_i, z^{j'}p_{i'}⟩ by at most σN(z^jp_i)N(z^{j'}p_{i'}). Let M be the matrix of blocks M₁₁ = 2h, M₀₂ = M₂₀ = −h, all others 0. If λ_max(LᵀML) ≤ C₂ with C₂ ≥ 0 for every LLᵀ in 𝒢, then d²/dt²⟨f,V_nl(k+tξ)f⟩ ≤ C₂|f|² for all k ∈ R³, all unit ξ and all f.

*Proof.* Rotate the axes so that ξ is the z axis. V_nl keeps its form, because Σ_m is invariant ([symmetry](gap-route-general.md#3-nonlocal-potential)); the lattice is rotated too, but Lemma 1 used only the lengths |R|. A derivative along ξ multiplies p_i(x) by −iz. So P' = −iZ₁, P'' = −Z₂, and

V'' = 2P'hP'\* + P''hP\* + PhP''\* = 2Z₁hZ₁\* − Z₂hZ₀\* − Z₀hZ₂\* = ZMZ\*, Z = (Z₀, Z₁, Z₂).

The eigenvalues of ZMZ\* other than 0 are those of LᵀML with LLᵀ = Z\*Z. By Lemma 1 the entries of Z\*Z lie within the stated distance of the integrals. They are real after multiplying the columns of odd functions by i: F is real for an even function and imaginary for an odd one. M joins only functions of equal parity, so it does not change. ∎

*Evaluation.* The integrals are products of Γ functions. A ball Cholesky factorisation gives L for all of 𝒢 at once, and a second one proves that C₂ − LᵀML is positive definite; this also shows that LLᵀ is positive definite. The result is **C₂ = 1.9124496**.

*Compared with norms.* The formula ‖h‖(2‖P''‖‖P‖ + 2‖P'‖²) gives 22.41 with proved norms (‖P‖ ≤ 1.333, ‖P'‖ ≤ 0.4308, ‖P''‖ ≤ 0.2396). That is 11.7 times the value above: it loses the sign of the terms with P'' and gives every column the largest h.

*Mesh.* C₂ does not depend on the mesh. With m³ Kuhn cells per wedge, the loss in Lemma 6' is (1+C₂/2)L (proved; L = ⅜ max_S|Σ_S E|²/m² as in [`gap-route.md`](gap-route.md#5-the-gap-at-every-k)):

| m | cells | points | L, Ry | loss, Ry |
|---|---|---|---|---|
| 1 | 3 | 6 | 0.1836 | 0.3592 |
| 2 | 24 | 18 | 0.0459 | 0.0898 |
| 3 | 81 | 40 | 0.0204 | 0.0400 |
| 4 | 192 | 75 | 0.0115 | 0.0225 |
| 5 | 375 | 126 | 0.0074 | 0.0144 |
| 6 | 648 | 196 | 0.0051 | 0.0100 |

## 3. The Taylor polynomials

Fix a wedge and a point k₀, and put κ = k − k₀. P̃(k) is the Taylor polynomial of P in κ of total degree d for |G| ≤ K_p, and 0 beyond. Let ρ = max|κ| over the wedge and D = P − P̃. As k₀ we take the centroid or the midpoint of an edge, whichever gives the smaller ρ; **ρ ≤ 0.3500 bohr⁻¹** in all three wedges.

**Theorem 2 (proved).** Let A be the largest eigenvalue, over l = 0 and l = 1, of h_l^{1/2}(S_l + σS_l^α)h_l^{1/2}, where S_l has the entries (ρ^{d+1}/(d+1)!)²∫z^{2d+2}p_ip_j dx, taken with m = z for l = 1, and S_l^α has the weight e^{2α|x|²} in the integral. Let B be the number of Lemma 2 below. Then for every k of the wedge, with δ² = A + B,

‖D(k)h^{1/2}‖ ≤ δ and ‖V_nl(k) − Ṽ(k)‖ ≤ e = δ(2‖Ph^{1/2}‖ + δ).

*Proof.* D = D₁ + D₂, the rows |G| ≤ K_p and the rest. They have orthogonal ranges, so ‖Dh^{1/2}‖² ≤ ‖D₁h^{1/2}‖² + ‖D₂h^{1/2}‖².

*D₁.* F_i(G+k₀+κ) is the integral of p_ie^{−i(G+k₀)·x}e^{−iκ·x}, and its terms of degree ≤ d in κ come from T_d(−iκ·x), the exponential series up to degree d. So the entries of column i of D₁ are Ω^{−1/2}f̂_i(G+k₀) with f_i(x) = ρ_d(κ·x)p_i(x), ρ_d(y) = e^{−iy} − T_d(−iy), and |ρ_d(y)| ≤ |y|^{d+1}/(d+1)!. Leaving out rows does not increase a norm, so take all G. For a vector c, Lemma 1 at the point k₀ with f = g = ρ_d(κ·x)Σc_ip_i gives |D₁c|² ≤ ‖f‖² + σN(f)². (f is not a polynomial times a Gaussian, but the proof of Lemma 1 uses only the decay.) Both terms grow if |ρ_d(κ·x)| is replaced by its bound. Rotate κ to the z axis; then |D₁c|² ≤ c\*(S+σS^α)c, with S and S^α over all five columns. These have no entries between different l or m: z^{2d+2} and the weights are even in x, y and z, and s·p_m and p_m·p_{m'} are odd in some coordinate. Among the p columns m = z has the largest integral, since ∫x²z^{2q}w ≤ ∫z^{2q+2}w for a radial weight w (Hölder). Put c = h^{1/2}c'.

*D₂* is Lemma 2. Last, V_nl − Ṽ = DhP\* + PhD\* − DhD\* and h ≥ 0. ∎

‖Ph^{1/2}‖ comes from the same formula with the factor 1 in place of z^{d+1}ρ^{d+1}/(d+1)!: **‖Ph^{1/2}‖ ≤ 4.579**. The largest eigenvalue of the 2 × 2 matrix comes from trace and determinant of S₀h₀. ‖P − P̃‖ ≤ e_P has the same proof without h.

**Lemma 2, the Gaussian tail (proved).** Let k_max = 2π√5/(2a) be the largest |k| in the zone, y₀ = (K_p − k_max)², b = 3/(2y₀), and x₀ = r₀²y₀. Suppose K_p > k_max, x₀ > 3, 2r₀²/(x₀−3) < r₀² − b and 1/y₀ < r₁² − b. Then for every k of the zone the rows |G| > K_p of Ph^{1/2} have norm² at most

B = (‖h₀‖Φ₀(y₀) + ‖h₁‖Φ₁(y₀))·e^{by₀}·(π/b)^{3/2}(1+τ)/(2π)³, τ = 57t(1+t)/(1−t)³, t = e^{−a²/(8b)},

Φ₀(y) = π^{5/2}(32r₀³/4π)(1 + (4/15)(3−r₀²y)²)e^{−r₀²y}, Φ₁(y) = π^{5/2}(64r₁⁵/3)(3/4π)y e^{−r₁²y}.

*Proof.* Φ_l(|q|²) is Σ|F_i(q)|² over the columns of channel l, from the formulas in q. The norm² is at most the trace, so at most Ω⁻¹Σ_{|G|>K_p}Σ_l‖h_l‖Φ_l(|G+k|²), and there |G+k|² ≥ y₀. Φ_l(y)e^{by} does not increase for y ≥ y₀: its logarithmic derivative is below 2r₀²/(r₀²y−3) − r₀² + b for l = 0 and equals 1/y − r₁² + b for l = 1. So Φ_l(|G+k|²) ≤ Φ_l(y₀)e^{by₀}e^{−b|G+k|²}. Sum the last factor over *all* G: by Poisson this is at most Ω(π/b)^{3/2}(2π)^{−3}Σ_Re^{−|R|²/4b}, and the count of Lemma 1 bounds the images by τ. ∎

**Results (proved)**, the same for the three wedges to four digits, at K_p = 32, where the tail is negligible:

| d | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 |
|---|---|---|---|---|---|---|---|---|
| e, Ry | 1.3e-4 | 6.4e-6 | 3.1e-7 | 1.4e-8 | 5.9e-10 | 2.4e-11 | 8.8e-13 | 1.2e-15 |
| e_P | 4.3e-6 | 2.3e-7 | 1.1e-8 | 4.8e-10 | 2.1e-11 | 8.1e-13 | 3.1e-14 | 3.9e-17 |
| 4ne, Ry | 2.0e-3 | 1.1e-4 | 5.0e-6 | 2.3e-7 | **9.3e-9** | 3.8e-10 | 1.5e-11 | 1.8e-14 |

The sphere K_p (proved): √B is 1.5·10⁻⁵ at K_p = 20, 5.3·10⁻⁹ at 24, 5.4·10⁻¹¹ at 26 and 3.5·10⁻¹³ at 28. Among whole K_p, 4ne < 10⁻⁸ Ry needs:

| d | K_p | waves | 4ne, Ry |
|---|---|---|---|
| 8 | 27 | 84 283 | 9.4e-9 |
| 9 or 10 | 26 | 75 089 | 7.8e-9 |

With d = 9 and K_p = 28 (93 729 waves) it is 3.8·10⁻¹⁰ Ry.

**On the float value 2.1·10⁻¹⁰ in the general note.** It is the Taylor part at d = 8. The sphere there was K_p = 23.6, and the tail was left out on both sides and printed apart. With the tail, a sample at that sphere gives e ≥ 7.5·10⁻¹⁰ and 4ne ≥ 1.2·10⁻⁸ (floats); our bound there is e ≤ 1.2·10⁻⁷. A checker therefore needs K_p = 26 to 28, 1.3 to 1.7 times the waves of 23.6 (75 089 to 93 729 against 56 233).

**Not covered.** A checker has rounded coefficients in P̃. The norm of that rounding must be added to δ.

## 4. Tests

[`samples.py`](../experiments/gaproute_projectors/README.md) evaluates the same quantities in 80-bit floats from the formulas in q, with no part of the proof (tested, not proved).

- **C₂:** 30 random pairs k, ξ, the largest second difference over all f: 1.9124494121 to 1.9124494122. The bound is 1.0000001 times the largest. A second difference is a mean of second derivatives, and leaving out waves restricts f, so a valid bound must lie above. At 60 random f the largest value is 1.18, ratio 1.6.
- **e:** the farthest corner and two random k in each wedge, the norm over all f, and one random f for each k.

| d, K_p | 4, 32 | 6, 32 | 8, 32 | 10, 32 | 12, 32 | 8, 27 | 8, 23.6 | 12, 24 | 12, 20 |
|---|---|---|---|---|---|---|---|---|---|
| bound / largest sample | 2.8 | 2.8 | 2.8 | 2.9 | 2.9 | 2.8 | 152 | 138 | 123 |

The Taylor part loses a factor below 3. The tail loses 120 to 150, because it takes a trace and replaces a sum by an integral over all space; two units more in K_p pay for it.

**Errors on purpose**, each found by comparing with the samples: the sign of the P'hP'\* term (the bound falls below a sample); the sign of the P'' terms (it gives a larger number, so it is not a false bound, but the ratio shows it); the tail left out; the polynomial of degree 7 against the bound for 8.

## 5. Decision

The general note says that a proved C₂ above ten times the float value would change our mind. **The ratio is 1.0000001**, so it does not. The mesh of the estimate stays as it was: 18 points at m = 2 cost 0.090 Ry of the gap of 0.263 Ry (the gap is a float). The formula with three norms would have given a ratio of 11.7, above the threshold, so the checker should use Theorem 1. For e, d = 8 is enough for 4ne < 10⁻⁸ Ry, with K_p = 27 in place of 23.6; we recommend d = 9 and K_p = 28, which brings 4ne to 3.8·10⁻¹⁰ Ry, far below the estimated width of 2·10⁻⁸ Ry. The larger sphere adds rows to P̃, not columns or Gauss points, and we estimate that it changes little in the 5 CPU h; this was not measured. So neither bound stands against building the argon checker, and we recommend to build it. Two things stay open: a second reading of these proofs, and the other conditions named in the general note (a converged density, r, and the measured cost of the projectors).

## Sources

Parameters and formulas in q: Hartwigsen, Goedecker and Hutter (1998), arXiv:cond-mat/9803286, as used in [`rhfnonlocal/estimate.py`](../experiments/rhfnonlocal/estimate.py); a test compares the two. The proofs use Poisson's formula, the Cauchy-Schwarz and Hölder inequalities and nothing else from outside.
